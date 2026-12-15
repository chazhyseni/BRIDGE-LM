"""Score installed bundled detectors on every evaluation tile, without refitting.

Usage: shipped_job.py DATA DETECTOR[,DETECTOR...] SPECIES[,SPECIES...]
       --genomes manifest.json --out OUTPUT [--device cuda] [--local]
Manifest: {"species": "genomes/species.fa"}; paths relative to DATA or absolute.
Optional --output-class NAME selects one output of a multi-output detector.
Upload destination: BRIDGE_BENCH_REPO dataset, lattice_out/SPECIES/shipped_NAME.*.
Window detectors use the package scan path with stride 500, no screening and
full-chromosome context. This is a window probability, not the default scan's
125 bp overlapping-window average. Low-quality windows remain NaN, not zero.
Dense detectors have no 500 bp window probability: their output is the mean
of finite native scan-bin scores overlapping a tile, explicitly recorded.
No autocast or encoder-option overrides are applied.
"""

import argparse
import csv
import gc
import hashlib
import importlib.metadata
import inspect
import json
import os
import platform
import time
from pathlib import Path

import numpy as np

from bridge import Detector
from bridge.detectors import bundled
from bridge.genome import Genome, pool_bins
from bridge.scan import ScanConfig, Usable, scan_sequence

TILE = 500


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for part in iter(lambda: handle.read(8 << 20), b""):
            h.update(part)
    return h.hexdigest()


def scan_windows(detector, chromosome, chrom, entries, scores, column, batch):
    """Consecutive tiles form a stride-500 scan; the track has one row per tile."""
    config = ScanConfig(stride=TILE, batch_windows=batch)
    cursor = 0
    while cursor < len(entries):
        end = cursor + 1
        while (end < len(entries) and end - cursor < batch
               and entries[end][1] == entries[end - 1][1] + TILE):
            end += 1
        group = entries[cursor:end]
        lo, hi = group[0][1], group[-1][1] + TILE
        result = scan_sequence(detector, chromosome[lo:hi], chrom, offset=lo,
                               config=config, context=chromosome)
        track, = result.tracks
        if track.start != lo or track.bin_size != TILE or len(track.scores) != len(group):
            raise RuntimeError("scan track no longer has one row per evaluation tile")
        scores[[row for row, _ in group]] = track.scores[:, column]
        cursor = end


def scan_dense(detector, chromosome, entries, scores, column):
    """Exact full-chromosome native scan bins, computing only cores touching tiles.

    dense_track has no context argument, so calling it on a cropped block
    would silently move its chunk lattice. These are its native operations,
    anchored at chromosome zero, including pooling and the per-bin N mask.
    """
    encoder = detector.encoder
    n_total = len(chromosome) // encoder.bin_size
    pool = int(detector.probe.meta.get("pool_bins", 1))
    cache = {}

    def core(index):
        if index not in cache:
            if len(cache) >= 2:
                del cache[next(iter(cache))]
            first = index * encoder.n_bins
            count = min(encoder.n_bins, n_total - first)
            embedding = pool_bins(encoder.embed_chunks([
                encoder.chunk(chromosome, index * encoder.core_length)])[0], pool)
            values = detector.probe.scores(embedding[:count])[:, column]
            sequence = chromosome[first * encoder.bin_size:(first + count) * encoder.bin_size]
            valid = Usable(sequence, 0.1)(np.arange(count) * encoder.bin_size, encoder.bin_size)
            values[~valid] = np.nan
            cache[index] = values
        return cache[index]

    for row, start in entries:
        lo = start // encoder.bin_size
        hi = min((start + TILE + encoder.bin_size - 1) // encoder.bin_size, n_total)
        pieces = []
        for index in range(lo // encoder.n_bins, (hi - 1) // encoder.n_bins + 1):
            first = index * encoder.n_bins
            pieces.append(core(index)[max(0, lo - first):hi - first])
        values = np.concatenate(pieces)
        finite = np.isfinite(values)
        if finite.any():
            scores[row] = values[finite].mean()


def save_array(path, value):
    temporary = path.with_suffix(".npy.tmp")
    with temporary.open("wb") as handle:
        np.save(handle, value, allow_pickle=False)
    temporary.replace(path)


def ranking_metrics(truth, values):
    """Tie-aware AP and prevalence-matched top share, as in leval and ltop."""
    order = np.argsort(-values, kind="stable")
    y, s = truth[order], values[order]
    ends = np.flatnonzero(np.r_[s[1:] != s[:-1], True])
    hits = np.cumsum(y)[ends]
    taken = (ends + 1).astype(float)
    gain = np.diff(np.r_[0, hits])
    ap = float((gain * hits / taken).sum() / hits[-1])
    n = hits[-1]
    group = int(np.searchsorted(taken, n))
    h0, t0 = (hits[group - 1], taken[group - 1]) if group else (0.0, 0.0)
    top = float((h0 + (n - t0) / (taken[group] - t0) * (hits[group] - h0)) / n)
    return {"ap": ap, "top_share": top}


def reference_agreement(data, species, feature, tiles, candidate):
    """Compare exact scan output with stored ft2c on the identical finite tiles."""
    from scipy.stats import spearmanr

    relative = Path("lattice_out") / species / f"ft2c_{feature}.npy"
    path = data / relative
    if not path.is_file():
        path = data / "hub" / relative
    baseline = np.load(path, allow_pickle=False)
    provenance = json.loads(path.with_suffix(".json").read_text())
    if provenance["fold"] != "all" or baseline.shape != candidate.shape:
        raise ValueError(f"{path}: expected the all-species detector on the same tile table")
    common = np.isfinite(candidate) & np.isfinite(baseline)
    difference = np.abs(candidate[common].astype(float) - baseline[common].astype(float))
    result = {
        "reference_sha256": sha256(path), "reference_receipt": provenance,
        "common_finite": int(common.sum()), "candidate_only_finite": int((np.isfinite(candidate) & ~common).sum()),
        "reference_only_finite": int((np.isfinite(baseline) & ~common).sum()),
        "max_abs_difference": float(difference.max()), "median_abs_difference": float(np.median(difference)),
        "spearman": float(spearmanr(candidate[common], baseline[common]).statistic), "metrics": {},
    }
    quality = np.array([float(t["n_frac"]) <= 0.1 for t in tiles])
    distal = np.array([min(int(t["dist_epd"]), int(t["dist_annot"])) > 1000 for t in tiles])
    targets = {}
    if feature == "promoter":
        for key in ("tss", "tss_all"):
            if key in tiles[0]:
                labels = np.array([t[key] for t in tiles])
                targets[key] = labels == "pos", quality & ~np.isin(labels, ["near", "out"])
    elif feature == "open_chromatin":
        labels = np.array([t["open"] for t in tiles])
        targets["open"] = labels == "pos", quality & (labels != "out")
        targets["open_distal"] = labels == "pos", quality & (labels != "out") & distal
    else:
        labels_path = data / "lattice" / species / "enh.npz"
        if labels_path.exists():
            with np.load(labels_path, allow_pickle=False) as z:
                positive = z["n_ctx"] >= 2
                clean = (z["n_all"] == 0) & (z["best_bp"] == 0) & ~z["long"]
                if "dels_bp" in z:
                    positive = z["dels_bp"] >= 250
                    clean = (z["dels_bp"] == 0) & (z["ccre_other_bp"] == 0)
                targets["enh_distal"] = positive, quality & (positive | clean) & distal
        else:
            result["unmeasured"] = "enhancer candidate labels unavailable for this species"
    for target, (truth, allowed) in targets.items():
        use = common & allowed
        if not truth[use].any():
            result["metrics"][target] = {"unmeasured": "no positive labels on the shared tiles"}
            continue
        result["metrics"][target] = {
            "tiles": int(use.sum()), "positive": int(truth[use].sum()),
            "scan": ranking_metrics(truth[use], candidate[use]),
            "stored_ft2c": ranking_metrics(truth[use], baseline[use]),
        }
    return result


def precision_receipt(encoder):
    """Record actual loaded parameter dtypes without changing package defaults."""
    out = {}
    for key in ("window", "dense"):
        part = getattr(encoder, key, None)
        if part is not None:
            out[key] = precision_receipt(part)
    model = getattr(encoder, "_model", None)
    if model is not None and hasattr(model, "parameters"):
        out["parameter_dtypes"] = sorted({str(p.dtype) for p in model.parameters()})
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("detectors")
    parser.add_argument("species")
    parser.add_argument("--genomes", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--device", default="cuda")
    parser.add_argument("--output-class")
    parser.add_argument("--batch-windows", type=int, default=1024)
    parser.add_argument("--local", action="store_true")
    args = parser.parse_args()
    if args.batch_windows < 1:
        parser.error("--batch-windows must be positive")
    distribution = importlib.metadata.distribution("bridge-lm")
    origin = json.loads(distribution.read_text("direct_url.json") or "{}")
    if origin.get("dir_info", {}).get("editable"):
        parser.error("install the release wheel, not an editable checkout")
    names = args.detectors.split(",")
    available = bundled()
    installed_root = Path(distribution.locate_file("bridge/detectors")).resolve()
    if any(directory.parent.resolve() != installed_root for directory in available.values()):
        parser.error("a source checkout is shadowing the installed wheel")
    if any(name not in available for name in names):
        parser.error("every detector must be an installed bundled name")
    repo = None if args.local else os.environ["BRIDGE_BENCH_REPO"]
    if repo and not os.environ.get("BENCH_INPUT_REVISION"):
        parser.error("uploads require BENCH_INPUT_REVISION, the input dataset commit")
    api = None
    if repo:
        from huggingface_hub import HfApi
        api = HfApi()
    manifest = json.loads(args.genomes.read_text())
    genome_hashes = {}
    for name in names:
        detector = Detector.load(name, device=args.device)
        if detector.mode == "window" and detector.window != TILE:
            raise ValueError(f"{name} is not a {TILE} bp window detector")
        outputs = detector.probe.outputs
        output = args.output_class or (outputs[0] if len(outputs) == 1 else None)
        if output not in outputs:
            raise ValueError(f"{name}: select --output-class from {outputs}")
        column = detector.probe.classes.index(output)
        artifact = {p.name: sha256(p) for p in sorted(available[name].iterdir()) if p.is_file()}
        for species in args.species.split(","):
            started = time.perf_counter()
            tile_path = args.data / "lattice" / species / "tiles.tsv"
            with tile_path.open() as handle:
                tiles = list(csv.DictReader(handle, delimiter="\t"))
            path = Path(manifest[species])
            if not path.is_absolute():
                path = args.data / path
            if path not in genome_hashes:
                genome_hashes[path] = sha256(path)
            genome = Genome(path)
            groups = {}
            try:
                for row, tile in enumerate(tiles):
                    chrom, start, end = tile["chrom"], int(tile["start"]), int(tile["end"])
                    if start < 0 or end - start != TILE or end > genome.lengths[chrom]:
                        raise ValueError(f"invalid genomic tile at row {row}: {tile}")
                    groups.setdefault(chrom, []).append((row, start))
                scores = np.full(len(tiles), np.nan, dtype=np.float32)
                for chrom, entries in groups.items():
                    entries.sort(key=lambda entry: entry[1])
                    chromosome = genome.fetch(chrom, 0, genome.lengths[chrom])
                    if detector.mode == "window":
                        scan_windows(detector, chromosome, chrom, entries, scores, column, args.batch_windows)
                    else:
                        scan_dense(detector, chromosome, entries, scores, column)
                    print("CHROMOSOME", name, species, chrom, len(entries), flush=True)
                    # ContextEncoder retains its latest chromosome until its next embed call.
                    del chromosome
            finally:
                genome.close()
            panels = detector.probe.meta.get("species", {})
            if species in panels.get("train", []):
                relation = "in training panel; not held out"
            elif species in panels.get("val", []):
                relation = "validation species; not independent"
            elif species in panels.get("test", []):
                relation = "test species in detector metadata; not a new independent test"
            else:
                relation = "absent from detector training, validation and test panels"
            destination = args.out / "lattice_out" / species
            destination.mkdir(parents=True, exist_ok=True)
            output_path = destination / f"shipped_{name}.npy"
            save_array(output_path, scores)
            receipt = {
                "detector": name, "artifact_sha256": artifact,
                "package_version": distribution.version,
                "wheel_archive": origin.get("archive_info"),
                "actual_model_precision": precision_receipt(detector.encoder),
                "scan_source_sha256": sha256(inspect.getfile(scan_sequence)),
                "script_sha256": sha256(__file__), "python": platform.python_version(),
                "numpy": np.__version__, "device": args.device,
                "species": species, "output_class": output, "task": detector.probe.task,
                "tiles": len(tiles), "finite": int(np.isfinite(scores).sum()),
                "tile_sha256": sha256(tile_path), "genome_sha256": genome_hashes[path],
                "dataset_revision": os.environ.get("BENCH_INPUT_REVISION"),
                "encoder": detector.encoder.spec(), "panels": panels, "panel_relation": relation,
                "mode": detector.mode, "stride": TILE, "max_n_fraction": 0.1,
                "screen": None, "autocast": False, "batch_windows": args.batch_windows,
                "score_definition": ("stride-500 scan track probability/value per window" if detector.mode == "window"
                                     else "mean finite native chromosome scan-bin scores touching each tile"),
                "score_sha256": sha256(output_path), "seconds": time.perf_counter() - started,
            }
            if name.endswith("-generator-ft"):
                feature = name.removesuffix("-generator-ft")
                receipt["stored_ft2c_agreement"] = reference_agreement(
                    args.data, species, feature, tiles, scores)
            output_path.with_suffix(".json").write_text(json.dumps(receipt, indent=2) + "\n")
            if api:
                api.upload_folder(repo_id=repo, repo_type="dataset", folder_path=str(destination),
                                  path_in_repo=f"lattice_out/{species}", allow_patterns=[f"shipped_{name}.*"])
            print("SCORED", name, species, json.dumps(receipt), flush=True)
        del detector
        gc.collect()
        if args.device.startswith("cuda"):
            import torch
            torch.cuda.empty_cache()


if __name__ == "__main__":
    main()
