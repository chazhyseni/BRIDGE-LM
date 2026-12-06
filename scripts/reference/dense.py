"""Train reference detectors that read genomic context on the region benchmark of ``regions.py``.

    python scripts/reference/dense.py --encoder borzoi --bench BENCH --out DETECTORS
    python scripts/reference/dense.py --encoder generator-v2-1.2b+borzoi --bench BENCH --out DETECTORS

A dense encoder embeds every region of the benchmark once. The embedding of a
500 bp window is the mean of the bins that overlap it, and a linear probe is
trained on those vectors exactly as ``bridge train`` trains a window detector
(validation species rat, test species mouse, thresholds for sequence in which
1% of the windows are positive). The saved detector is a dense detector that
averages the bins within 500 bp around each bin before the probe
(``pool_bins``), so ``bridge scan`` scores a genome one chunk at a time.

A combined encoder (``WINDOW+DENSE``) puts the window encoder's embedding of
the window in front of that vector; its detector stays a window detector.

Window embeddings are kept in ``BENCH/embeddings/ENCODER.npy`` (one row per
line of ``windows.tsv``) and reused when present.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

from bridge import datasets
from bridge.encoders import DenseEncoder, build_encoder
from bridge.encoders.combined import ContextEncoder, InPlace
from bridge.train import train_window_probe

REGION, PAD, WINDOW = 114_688, 524_288, 500
FEATURES = ("promoter", "open_chromatin", "enhancer", "openness")
csv.field_size_limit(10**9)


def read_windows(bench: Path) -> tuple[list[str], list[str]]:
    with open(bench / "windows.tsv") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return [row["name"] for row in rows], [row["sequence"] for row in rows]


def embed_windows(encoder: DenseEncoder, bench: Path, names: list[str]) -> np.ndarray:
    """One forward pass per region; a window is the mean of the bins that overlap it."""
    if encoder.core_length < REGION or encoder.input_length > PAD:
        raise SystemExit(f"error: {encoder.name} needs a core of at least {REGION} bp and at most {PAD} bp of input")
    by_region: dict[str, list[tuple[int, int, int]]] = defaultdict(list)
    for row, name in enumerate(names):
        region, span = name.rsplit(":", 1)
        start, end = map(int, span.split("-"))
        by_region[region].append((row, start, end))
    out = np.zeros((len(names), encoder.dim), dtype=np.float32)
    offset = (encoder.core_length - REGION) // 2  # the region is centred in the core
    first = (PAD - encoder.input_length) // 2
    done = 0
    with gzip.open(bench / "padded.fa.gz", "rt") as handle:
        while header := handle.readline():
            sequence = handle.readline().strip()
            windows = by_region.get(header[1:].strip())
            if not windows:
                continue
            bins = encoder.embed_chunks([sequence[first:first + encoder.input_length]])[0]
            for row, start, end in windows:
                lo, hi = (offset + start) // encoder.bin_size, math.ceil((offset + end) / encoder.bin_size)
                out[row] = bins[lo:hi].mean(axis=0)
            done += 1
            if done % 250 == 0:
                print(f"{encoder.name}: {done} of {len(by_region)} regions", file=sys.stderr)
    if done != len(by_region):
        raise SystemExit("error: padded.fa.gz lacks some regions of windows.tsv")
    return out


def training_table(bench: Path, feature: str) -> datasets.Table:
    """Positives of the feature plus the windows drawn uniformly from the regions; rat validates, mouse tests."""
    targets = ["openness"] if feature == "openness" else []
    matched = datasets.read_table(bench / "tables" / f"{feature}.tsv", targets=targets)
    uniform = datasets.read_table(bench / "tables" / f"{feature}.genomic.tsv", targets=targets)
    positives = matched.subset([i for i, label in enumerate(matched.labels) if label != "background"])
    table, _ = datasets.deduplicate(datasets.concat([positives, uniform]), by_targets=bool(targets))
    table.splits = datasets.species_splits(table, ["rat"], ["mouse"])
    return table


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--encoder", required=True, help="a dense or a combined encoder: borzoi, kmer+borzoi, ...")
    parser.add_argument("--bench", type=Path, required=True, help="output directory of regions.py")
    parser.add_argument("--out", type=Path, required=True, help="directory for the detectors (FEATURE-ENCODER)")
    parser.add_argument("--features", nargs="+", choices=FEATURES, default=list(FEATURES))
    parser.add_argument("--device", help="device for the encoder (default: cuda if available)")
    parser.add_argument("--bootstrap", type=int, default=1000)
    args = parser.parse_args(argv)
    # AlphaGenome uses the central half of its input: 262,144 bp give a core that holds a region
    spec = {"encoder": args.encoder, "input_length": 262_144} if args.encoder == "alphagenome" else args.encoder
    encoder = build_encoder(spec, device=args.device)
    combined = isinstance(encoder, ContextEncoder)
    parts = [encoder.window, encoder.dense] if combined else [encoder]
    if not isinstance(parts[-1], DenseEncoder):
        raise SystemExit(f"error: {args.encoder} is a window encoder; train it with `bridge train --data`")
    names, sequences = read_windows(args.bench)
    blocks = []
    for part in parts:
        cache = args.bench / "embeddings" / f"{part.name}.npy"
        if cache.exists():
            block = np.load(cache)
        else:
            block = embed_windows(part, args.bench, names) if isinstance(part, DenseEncoder) else part.embed(sequences)
            cache.parent.mkdir(exist_ok=True)
            np.save(cache, block)
        if len(block) != len(sequences):
            raise SystemExit(f"error: {cache} does not match windows.tsv")
        blocks.append(block)
    adapter = InPlace(encoder, dict(zip(sequences, np.hstack(blocks))))
    for feature in args.features:
        table = training_table(args.bench, feature)
        if feature == "openness":
            probe = train_window_probe(adapter, table, ["openness"], n_boot=args.bootstrap, task="regression")
        else:
            probe = train_window_probe(adapter, table, ["background", feature], n_boot=args.bootstrap, prevalence=0.01)
        if not combined:  # a dense detector: the probe reads the bins averaged over a window around each bin
            del probe.meta["window"], probe.meta["window_range"]
            probe.meta.update(mode="dense", input_length=encoder.input_length, core_length=encoder.core_length,
                              bin_size=encoder.bin_size, pool_bins=round(WINDOW / encoder.bin_size),
                              pooled_window=WINDOW)
        probe.save(args.out / f"{feature}-{args.encoder}")
        print(f"saved {args.out / f'{feature}-{args.encoder}'}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
