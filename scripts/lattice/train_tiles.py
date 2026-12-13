"""Training tables of 500 bp tiles drawn from whole genomes under the label rules of the lattice (docs/protocol.md).

Positives are tiles that meet the rule of a target; negatives are drawn uniformly from the tiles the rule
calls negative, so they have the genome's own make-up. Tiles the rule leaves out are never used, nor are the
padded lattice blocks of the species.
usage: train_tiles.py KIND SPECIES [DIR]   KIND: reference | epd | grass | layout (DIR = species directory)
   ->  train2/parts/FEATURE.SPECIES.tsv (sequence, label, group, species, name), train2/parts/SPECIES.KIND.json
env: POSITIVES (per species and feature, default 4000), NEGATIVES (per positive, default 4),
     OPEN_SUPPORT (layout: samples that must agree, default 2), TSS_MIN (layout: least expression of a start cluster),
     ATLAS (layout: directory of per-context enhancer BED files, checked against the accessibility labels)
"""

import json
import os
import sys
import zlib

import numpy as np
import tilelab as T

from bridge.sequence import n_fraction

P, RATIO = int(os.environ.get("POSITIVES", 4000)), int(os.environ.get("NEGATIVES", 4))
FEATURES = {"promoter": "tss", "open_chromatin": "open", "enhancer": "enh"}
OUT = T.BENCH / "train2/parts"


def candidates(src):
    """Per feature: (chromosome index, start) of every positive and every negative tile outside the lattice."""
    found = {f: ([], []) for f in FEATURES}
    for ci, chrom in enumerate(src.chroms):
        lab = T.labels(src, chrom)
        for feature, key in FEATURES.items():
            if key not in lab:
                continue
            pos, use = lab[key]
            keep = lab["free"] & use
            if feature == "enhancer":  # the enhancer target is scored on distal tiles, and trained on them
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
    rows = []
    for i in rng.permutation(len(tiles)):
        chrom, start = src.chroms[tiles[i, 0]], int(tiles[i, 1])
        seq = src.genome.fetch(chrom, start, start + T.TILE)
        if len(seq) == T.TILE and n_fraction(seq) <= 0.1:
            rows.append((seq, chrom, f"{chrom}:{start}-{start + T.TILE}"))
            if len(rows) == n:
                break
    return rows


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
    OUT.mkdir(parents=True, exist_ok=True)
    report = {"species": species, "kind": kind, "note": src.note, "chromosomes": len(src.chroms), "features": {}}
    for k, (feature, (pos, neg)) in enumerate(candidates(src).items()):
        rng = np.random.default_rng([20261209, zlib.crc32(species.encode()), k])
        p = draw(src, pos, P, rng)
        q = draw(src, neg, RATIO * len(p), rng)
        with open(OUT / f"{feature}.{species}.tsv", "w") as fh:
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
        print(species, feature, report["features"][feature], flush=True)
    (OUT / f"{species}.{kind}.json").write_text(json.dumps(report, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
