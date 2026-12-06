"""Training of dense detectors from a genome plus element intervals or signal tracks."""

from __future__ import annotations

import logging
from typing import Any, Callable, Sequence

import numpy as np

from .encoders import DenseEncoder, KmerBinEncoder, KmerEncoder, encoder_info
from .genome import (
    Genome,
    fetch_chunk,
    label_bins,
    label_bins_multilabel,
    pool_bins,
    spans_by_chromosome,
    usable_bins,
)
from .intervals import Interval
from .probe import Probe
from .signal import TRANSFORMS, SignalTrack
from .train import SPLITS, digest, finish, fit_task

logger = logging.getLogger(__name__)
BASELINE_CONTEXT = 64  # bp of flanking sequence given to the k-mer baseline of a dense bin

#: ``(chromosome, core_start, core_sequence) -> (targets, usable, positive)``; ``positive`` is ``None`` for regression.
BinTargets = Callable[[str, int, str], "tuple[np.ndarray, np.ndarray, np.ndarray | None]"]


def class_targets(encoder: DenseEncoder, genome: Genome, class_spans: Sequence[dict[str, list[tuple[int, int]]]],
                  multilabel: bool = False, max_n_fraction: float = 0.1) -> BinTargets:
    """Bin labels from per-class element spans."""
    def targets(chrom: str, core_start: int, core: str):
        spans = [by_chrom.get(chrom, []) for by_chrom in class_spans]
        args = (genome.lengths[chrom], core_start, encoder.n_bins, encoder.bin_size, spans, core)
        if multilabel:
            labels = label_bins_multilabel(*args, max_n_fraction=max_n_fraction)
            return labels, (labels >= 0).any(axis=1), (labels == 1).any(axis=1)
        labels = label_bins(*args, max_n_fraction=max_n_fraction)
        return labels, labels >= 0, labels > 0

    return targets


def signal_targets(encoder: DenseEncoder, genome: Genome, signals: Sequence[SignalTrack], transform: str,
                   max_n_fraction: float = 0.1) -> BinTargets:
    """Transformed mean signal per bin; unusable bins are ``nan``."""
    function = TRANSFORMS[transform]

    def targets(chrom: str, core_start: int, core: str):
        usable = usable_bins(genome.lengths[chrom], core_start, encoder.n_bins, encoder.bin_size, core, max_n_fraction)
        values = np.stack([function(track.bin_means(chrom, core_start, encoder.n_bins, encoder.bin_size))
                           for track in signals], axis=1)
        values[~usable] = np.nan
        return values, usable, None

    return targets


def collect_bins(encoder: DenseEncoder, genome: Genome, targets: BinTargets, chromosomes: Sequence[str],
                 rng: np.random.Generator, max_chunks: int | None, background_ratio: float | None,
                 max_bins_per_chunk: int | None, baseline: bool,
                 pool: int = 1) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, int]:
    """Embed the bins of ``chromosomes`` and pair them with their targets.

    With ``background_ratio`` the bins without any positive label are
    subsampled, per chunk, to that multiple of the positive bins
    (classification training). Otherwise, with ``max_bins_per_chunk`` every
    usable bin is kept with the same probability,
    ``max_bins_per_chunk / n_bins``, which preserves the genomic distribution
    of the targets in expectation (evaluation, and regression training).
    With ``pool`` above one, the embedding of a bin is the mean over that many
    bins centred on it.
    """
    chunks = [(chrom, start) for chrom in chromosomes for start in range(0, genome.lengths[chrom], encoder.core_length)]
    if max_chunks is not None and len(chunks) > max_chunks:
        chunks = [chunks[i] for i in sorted(rng.choice(len(chunks), size=max_chunks, replace=False))]
    reference = KmerEncoder() if baseline else None
    xs, ts, ks = [], [], []
    for chrom, core_start in chunks:
        chunk = fetch_chunk(genome, chrom, core_start, encoder.input_length, encoder.flank)
        core = chunk[encoder.flank : encoder.flank + encoder.core_length]
        values, usable, positive = targets(chrom, core_start, core)
        keep = np.flatnonzero(usable)
        if background_ratio is not None and positive is not None:
            wanted, background = keep[positive[keep]], keep[~positive[keep]]
            quota = max(16, int(round(background_ratio * len(wanted))))
            if len(background) > quota:
                background = rng.choice(background, size=quota, replace=False)
            keep = np.sort(np.concatenate([wanted, background]))
        elif max_bins_per_chunk is not None and max_bins_per_chunk < encoder.n_bins:
            keep = keep[rng.random(len(keep)) < max_bins_per_chunk / encoder.n_bins]
        if not len(keep):
            continue
        embeddings = pool_bins(encoder.embed_chunks([chunk])[0], pool)
        xs.append(embeddings[keep])
        ts.append(values[keep])
        if reference is not None:
            starts = core_start + keep * encoder.bin_size
            ks.append(reference.embed([
                genome.fetch(chrom, int(s) - BASELINE_CONTEXT, int(s) + encoder.bin_size + BASELINE_CONTEXT)
                for s in starts
            ]))
    if not xs:
        raise ValueError(f"no usable bins on chromosomes {list(chromosomes)}")
    return np.concatenate(xs), np.concatenate(ts), (np.concatenate(ks) if ks else None), len(chunks)


def train_dense_probe(encoder: DenseEncoder, genome: Genome, elements: dict[str, list[Interval]],
                      chromosomes: dict[str, Sequence[str]], background: str = "background",
                      max_chunks: dict[str, int | None] | None = None, background_ratio: float = 10.0,
                      eval_bins_per_chunk: int = 2048, n_boot: int = 200, seed: int = 0,
                      screen_recall: float = 0.95, baseline: bool = True, multilabel: bool = False,
                      signals: dict[str, SignalTrack] | None = None, transform: str = "log1p",
                      train_bins_per_chunk: int = 512, pool: int = 1) -> Probe:
    """Train and evaluate a dense detector.

    Give per-class ``elements`` for a classifier (mutually exclusive classes,
    or independent labels with ``multilabel``), or ``signals`` for a
    regression detector that predicts the transformed mean signal of each bin.
    ``chromosomes`` maps ``train``/``val``/``test`` to disjoint chromosome
    lists. Validation and test bins keep the genomic distribution, so the
    reported metrics reflect scanning conditions. ``pool`` averages the
    embeddings of that many neighbouring bins before the probe, in training
    and when the detector scans.
    """
    encoder_info(encoder.name)  # the saved detector must be able to rebuild its encoder
    seen: set[str] = set()
    for split in SPLITS:
        names = list(chromosomes.get(split, ()))
        if not names:
            raise ValueError(f"no chromosomes assigned to the {split} split")
        missing = [c for c in names if c not in genome.lengths]
        if missing:
            raise ValueError(f"chromosomes not in the genome: {missing}")
        if seen & set(names):
            raise ValueError("a chromosome may belong to one split only")
        seen |= set(names)
    if pool < 1:
        raise ValueError("pool must be at least one bin")
    if bool(elements) == bool(signals):
        raise ValueError("give either element intervals (classification) or signal tracks (regression)")
    baseline = baseline and not isinstance(encoder, KmerBinEncoder)
    meta: dict[str, Any] = {}
    if signals:
        if transform not in TRANSFORMS:
            raise ValueError(f"unknown transform {transform!r}; choose from {sorted(TRANSFORMS)}")
        task, classes = "regression", sorted(signals)
        targets = signal_targets(encoder, genome, [signals[name] for name in classes], transform)
        meta.update(signals={name: signals[name].path.name for name in classes}, transform=transform)
    else:
        if background in elements:
            raise ValueError(f"{background!r} is reserved for the background class")
        task, classes = ("multilabel" if multilabel else "multiclass"), [background, *sorted(elements)]
        targets = class_targets(encoder, genome, [spans_by_chromosome(elements[name]) for name in classes[1:]],
                                multilabel)
        meta.update(training_background_ratio=background_ratio, elements_sha256={
            name: digest(sorted(f"{iv.chrom}:{iv.start}-{iv.end}" for iv in ivs), [name] * len(ivs))
            for name, ivs in elements.items()})
    rng = np.random.default_rng(seed)
    max_chunks = max_chunks or {}
    x, t, kmer, n_chunks = {}, {}, {}, {}
    for split in SPLITS:
        training = split == "train"
        x[split], t[split], k, n_chunks[split] = collect_bins(
            encoder, genome, targets, chromosomes[split], rng, max_chunks.get(split),
            background_ratio if training and task != "regression" else None,
            train_bins_per_chunk if training else eval_bins_per_chunk, baseline, pool)
        if k is not None:
            kmer[split] = k
        logger.info("%s: %d bins from %d chunks", split, len(t[split]), n_chunks[split])
    probe = fit_task(task, x, t, classes, screen_recall)
    meta.update({
        "mode": "dense",
        "encoder": encoder.spec(),
        "bin_size": encoder.bin_size,
        "pool_bins": pool,
        "input_length": encoder.input_length,
        "core_length": encoder.core_length,
        "chromosomes": {split: list(chromosomes[split]) for split in SPLITS},
        "chunks": n_chunks,
        "genome": genome.path.name,
        "genome_sha256": digest(list(genome.lengths), list(genome.lengths.values())),
    })
    return finish(probe, x, t, kmer or None, meta, n_boot, seed)
