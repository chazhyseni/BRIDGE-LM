"""Training tables of 500 bp tiles drawn from whole genomes under the label rules of the lattice (docs/protocol.md).

Positives are tiles that meet the rule of a target; negatives are drawn uniformly from the tiles the rule
calls negative. HARD optionally matches part of the negative sample to the positives' G+C distribution.
Tiles the rule leaves out are never used, nor are the padded lattice blocks of the species.
usage: train_tiles.py KIND SPECIES [DIR]   KIND: reference | epd | grass | layout (DIR = species directory)
   ->  train2/parts/FEATURE.SPECIES.tsv (sequence, label, group, species, name), train2/parts/SPECIES.KIND.json
env: POSITIVES (per species and feature, default 4000), NEGATIVES (per positive, default 4),
     OPEN_SUPPORT (layout: samples that must agree, default 2), TSS_MIN (layout: least expression of a start cluster),
     ATLAS (layout: directory of per-context enhancer BED files, checked against the accessibility labels),
     DISTAL (comma-separated features restricted to tiles >1 kb from known starts; enhancer always is),
     HARD (negative fraction matched in 0.02 G+C bins over unambiguous bases, default 0),
     OUT_DIR (parts directory, default BRIDGE_BENCH/train2/parts).
Missing start annotations leave all tiles eligible. A short matched bin contributes all its available tiles;
uniform negatives fill the shortfall, and the requested and actual matched counts are reported.
"""

import json
import os
import sys
import zlib
from pathlib import Path

import numpy as np
import tilelab as T

from bridge.sequence import n_fraction

P, RATIO = int(os.environ.get("POSITIVES", 4000)), int(os.environ.get("NEGATIVES", 4))
FEATURES = {"promoter": "tss", "open_chromatin": "open", "enhancer": "enh"}
DISTAL = set(filter(None, os.environ.get("DISTAL", "").split(",")))
HARD = float(os.environ.get("HARD", 0))
OUT = Path(os.environ.get("OUT_DIR", T.BENCH / "train2/parts"))
if DISTAL - FEATURES.keys():
    raise ValueError(f"Unknown DISTAL features: {sorted(DISTAL - FEATURES.keys())}")
if not 0 <= HARD <= 1:
    raise ValueError("HARD must be between 0 and 1")
if P < 1 or RATIO < 0:
    raise ValueError("POSITIVES must be positive and NEGATIVES must be nonnegative")


def candidates(src, distal=DISTAL):
    """Per feature: (chromosome index, start) of every positive and every negative tile outside the lattice."""
    found = {f: ([], []) for f in FEATURES}
    for ci, chrom in enumerate(src.chroms):
        lab = T.labels(src, chrom)
        for feature, key in FEATURES.items():
            if key not in lab:
                continue
            pos, use = lab[key]
            keep = lab["free"] & use
            if feature == "enhancer" or feature in distal:
                keep &= lab["distal"]
            for part, mask in zip(found[feature], (keep & pos, keep & ~pos)):
                rows = np.flatnonzero(mask)
                part.append(np.stack([np.full(len(rows), ci), lab["start"][rows]], axis=1))
    return {
        f: (np.concatenate(p), np.concatenate(n))
        for f, (p, n) in found.items()
        if p and sum(map(len, p)) and sum(map(len, n))
    }


def draw(src, tiles, n, rng):
    """Up to n tiles in random order with their sequences; tiles with more than 10% N are passed over."""
    if n <= 0:
        return []
    rows = []
    for i in rng.permutation(len(tiles)):
        chrom, start = src.chroms[tiles[i, 0]], int(tiles[i, 1])
        seq = src.genome.fetch(chrom, start, start + T.TILE)
        if len(seq) == T.TILE and n_fraction(seq) <= 0.1:
            rows.append((seq, chrom, f"{chrom}:{start}-{start + T.TILE}"))
            if len(rows) == n:
                break
    return rows


def composition(src):
    """G+C bin of every 500 bp tile, or -1 for tiles with more than 10% ambiguous bases."""
    result = []
    for chrom in src.chroms:
        n = src.genome.lengths[chrom] // T.TILE
        bins = np.full(n, -1, dtype=np.int8)
        for lo in range(0, n, 4096):
            hi = min(lo + 4096, n)
            bases = np.frombuffer(src.genome.fetch(chrom, lo * T.TILE, hi * T.TILE).encode(), dtype="S1")
            bases = bases.reshape(-1, T.TILE)
            gc = ((bases == b"G") | (bases == b"C")).sum(axis=1)
            ambiguous = (bases == b"N").sum(axis=1)
            valid = ambiguous <= T.TILE * 0.1
            bins[lo:hi][valid] = np.minimum(50, gc[valid] * 50 // (T.TILE - ambiguous[valid]))
        result.append(bins)
    return result


def draw_negatives(src, tiles, positives, n, rng, hard=HARD, profile=None):
    """Sample matched negatives without replacement, then fill the remaining slots uniformly."""
    matched_n = int(n * hard)
    if not matched_n or not positives:
        rows = draw(src, tiles, n, rng)
        return rows, ["uniform"] * len(rows), []
    if profile is None:
        profile = composition(src)
    negative_bins = np.empty(len(tiles), dtype=np.int8)
    for ci, bins in enumerate(profile):
        rows = np.flatnonzero(tiles[:, 0] == ci)
        negative_bins[rows] = bins[tiles[rows, 1] // T.TILE]
    selected, shortages = [], []
    available = negative_bins >= 0
    n = min(n, int(available.sum()))
    matched_n = int(n * hard)
    positive_bins = np.array([
        min(50, (row[0].count("G") + row[0].count("C")) * 50 // (T.TILE - row[0].count("N")))
        for row in positives
    ])
    counts = np.bincount(positive_bins, minlength=51)
    exact = counts * (matched_n / len(positives))
    quota = np.floor(exact).astype(int)
    order = np.argsort(-(exact - quota), kind="stable")
    quota[order[:matched_n - int(quota.sum())]] += 1
    for gc_bin in np.flatnonzero(quota):
        pool = np.flatnonzero(negative_bins == gc_bin)
        wanted = int(quota[gc_bin])
        chosen = rng.choice(pool, size=min(wanted, len(pool)), replace=False)
        selected.extend(chosen.tolist())
        available[chosen] = False
        if len(pool) < wanted:
            shortages.append({
                "gc_bin": int(gc_bin), "requested": wanted, "available": len(pool), "sampled": len(chosen)
            })
    matched_count = len(selected)
    pool = np.flatnonzero(available)
    selected.extend(rng.choice(pool, size=min(n - matched_count, len(pool)), replace=False).tolist())
    rows = []
    for index in selected:
        ci, start = map(int, tiles[index])
        chrom = src.chroms[ci]
        seq = src.genome.fetch(chrom, start, start + T.TILE)
        rows.append((seq, chrom, f"{chrom}:{start}-{start + T.TILE}"))
    provenance = ["matched"] * matched_count + ["uniform"] * (len(rows) - matched_count)
    order = rng.permutation(len(rows))
    return [rows[i] for i in order], [provenance[i] for i in order], shortages


def build(src, kind, species, out=OUT, positives=P, ratio=RATIO, distal=DISTAL, hard=HARD,
          features=None, negative_cap=None, profile=None):
    """Write per-feature parts and sampling receipts for one species."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    report = {"species": species, "kind": kind, "note": src.note, "chromosomes": len(src.chroms), "features": {}}
    has_starts = any(len(v) for points in (src.tss, src.annot) if points for v in points.values())
    for k, (feature, (pos, neg)) in enumerate(candidates(src, distal).items()):
        if features is not None and feature not in features:
            continue
        rng = np.random.default_rng([20261209, zlib.crc32(species.encode()), k])
        p = draw(src, pos, positives, rng)
        n = ratio * len(p) if negative_cap is None else negative_cap
        q, sampling, shortages = draw_negatives(src, neg, p, n, rng, hard, profile)
        with open(out / f"{feature}.{species}.tsv", "w") as fh:
            fh.write("sequence\tlabel\tgroup\tspecies\tname\n")
            for label, rows in ((feature, p), ("background", q)):
                for seq, chrom, name in rows:
                    fh.write(f"{seq}\t{label}\t{chrom}\t{species}\t{name}\n")
        report["features"][feature] = {
            "positive_tiles": len(pos),
            "negative_tiles": len(neg),
            "share_positive": round(len(pos) / (len(pos) + len(neg)), 5),
            "sampled_positive": len(p),
            "sampled_negative": len(q),
        }
        if distal or hard:
            report["features"][feature].update({
                "distal_requested": feature == "enhancer" or feature in distal,
                "start_sites_available": has_starts,
                "distal_policy": "known starts excluded" if has_starts else "no start sites; all tiles retained",
                "matched_requested": int(len(q) * hard),
                "matched_sampled": sampling.count("matched"),
                "uniform_sampled": sampling.count("uniform"),
                "short_bins": shortages,
            })
            with open(out / f"sampling.{feature}.{species}.tsv", "w") as fh:
                fh.write("name\tsampling\n")
                for row, method in zip(q, sampling):
                    fh.write(f"{row[2]}\t{method}\n")
        print(species, feature, report["features"][feature], flush=True)
    (out / f"{species}.{kind}.json").write_text(json.dumps(report, indent=1))
    return report


def main(kind, species, directory=None):
    if kind == "layout":
        low = float(os.environ.get("TSS_MIN", 0))
        src = T.layout(
            directory,
            species,
            open_support=int(os.environ.get("OPEN_SUPPORT", 2)),
            tss_filter=(lambda r: float(r[4]) >= low) if low else None,
        )
        if os.environ.get("ATLAS"):
            T.add_atlas(src, os.environ["ATLAS"])
    else:
        src = {"reference": T.reference, "epd": T.epd_only, "grass": T.grass}[kind](species)
    if species == "budding_yeast":
        src.exclude = {}  # its lattice is the whole genome; it is scored only by models that did not see it
    build(src, kind, species)


if __name__ == "__main__":
    main(*sys.argv[1:4])
