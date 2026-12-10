"""Scores of Borzoi-based probes on the part of the human and mouse lattices that Borzoi did not train on.

Borzoi split hg38 and mm10 into eight folds; every released replicate trained on folds 0, 1, 2, 5, 6 and 7,
validated on fold 4 and tested on fold 3 (calico/borzoi download_models.sh: f3c0..f3c3; borzoi-paper
model/train.sh). `data/sequences_{human,mouse}.bed.gz` of that repository lists the 196,608 bp scored centre of
every training sequence with its fold; the input reaches 163,840 bp further on each side.

A tile is held out when it lies wholly inside a fold-3 centre and touches no input of a training fold.
usage: lborzoi.py FOLDS_DIR -> lattice/borzoi_heldout.json, table on stdout
FOLDS_DIR holds sequences_human.bed.gz and sequences_mouse.bed.gz.
"""

import csv
import gzip
import json
import sys
from pathlib import Path

import leval as L
import lres
import numpy as np

FLANK = (524288 - 196608) // 2
TRAIN, TEST = {"fold0", "fold1", "fold2", "fold5", "fold6", "fold7"}, "fold3"
TARGETS = ("tss", "open_distal", "enh_distal")
PAIR = ("probe l13+borzoi", "fine-tuned, tile tables")
METHODS = ("fine-tuned, tile tables", "probe l13", "probe borzoi", "probe l13+borzoi", "G+C")


def merged(spans):
    out = []
    for a, b in sorted(spans):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return np.array(out, dtype=np.int64).reshape(-1, 2)


def folds(path):
    """Per chromosome: merged fold-3 centres, and merged inputs of the training folds."""
    test, train = {}, {}
    with gzip.open(path, "rt") as handle:
        for chrom, start, end, fold in csv.reader(handle, delimiter="\t"):
            start, end = int(start), int(end)
            if fold == TEST:
                test.setdefault(chrom, []).append((start, end))
            elif fold in TRAIN:
                train.setdefault(chrom, []).append((start - FLANK, end + FLANK))
    return {c: merged(v) for c, v in test.items()}, {c: merged(v) for c, v in train.items()}


def free_intervals(species, directory):
    """Per chromosome: the parts of the fold-3 centres that no input of a training fold reaches."""
    test, train = folds(Path(directory) / f"sequences_{species}.bed.gz")
    out = {}
    for chrom, spans in test.items():
        for a, b in spans:
            cur = a
            for x, y in train.get(chrom, ()):
                if y <= cur or x >= b:
                    continue
                if x > cur:
                    out.setdefault(chrom, []).append((int(cur), int(x)))
                cur = max(cur, y)
            if cur < b:
                out.setdefault(chrom, []).append((int(cur), int(b)))
    return out


def inside(spans, start, end):
    """Tiles [start, end) that lie wholly inside one span."""
    if not len(spans):
        return np.zeros(len(start), dtype=bool)
    i = np.searchsorted(spans[:, 0], start, side="right") - 1
    return (i >= 0) & (end <= spans[np.maximum(i, 0), 1])


def touching(spans, start, end):
    """Tiles [start, end) that overlap any span."""
    if not len(spans):
        return np.zeros(len(start), dtype=bool)
    i = np.searchsorted(spans[:, 1], start, side="right")  # first span that ends after the tile starts
    return (i < len(spans)) & (spans[np.minimum(i, len(spans) - 1), 0] < end)


def held_out(species, directory):
    test, train = folds(Path(directory) / f"sequences_{L.EXTRA.get(species, species)}.bed.gz")
    rows = list(csv.DictReader(open(L.ROOT / species / "tiles.tsv"), delimiter="\t"))
    chrom = np.array([r["chrom"] for r in rows])
    start = np.array([int(r["start"]) for r in rows])
    end = np.array([int(r["end"]) for r in rows])
    keep = np.zeros(len(rows), dtype=bool)
    none = np.empty((0, 2), dtype=np.int64)
    for c in np.unique(chrom):
        m = chrom == c
        keep[m] = inside(test.get(c, none), start[m], end[m]) & ~touching(train.get(c, none), start[m], end[m])
    return keep


if __name__ == "__main__":
    out = {}
    for sp in ("human", "mouse", *L.EXTRA):  # the further mouse lattice lies wholly in held-out regions
        if not (L.ROOT / sp).exists():
            continue
        lat = L.Lattice(sp)
        keep = held_out(sp, sys.argv[1])
        R = L.resamples(lat, 1000)
        out[sp] = {
            "tiles": int(lat.n),
            "held_out_tiles": int(keep.sum()),
            "blocks": int(len(np.unique(lat.block[keep]))),
        }
        print(f"{sp}: {keep.sum()} of {lat.n} tiles held out, in {out[sp]['blocks']} of {len(lat.blocks)} blocks")
        for target in TARGETS:
            every = lres.methods(lat, target)
            for name in METHODS:
                row = {}
                for part, mask in (("all", np.ones(lat.n, dtype=bool)), ("held_out", keep)):
                    score = np.where(mask, every[name].astype(float), np.nan)  # Scored drops tiles without a score
                    sc = L.Scored(lat, target, score)
                    lo, hi = L.interval(sc.boot(R))
                    row[part] = {
                        "ap": sc.ap(),
                        "lo": lo,
                        "hi": hi,
                        "prevalence": sc.prevalence,
                        "npos": sc.npos,
                        "n": sc.n,
                    }
                out[sp][f"{target}|{name}"] = row
                a, h = row["all"], row["held_out"]
                print(
                    f"  {target:12s} {name:26s} all {a['ap']:.3f} [{a['lo']:.3f},{a['hi']:.3f}] n+ {a['npos']:5d}"
                    f"   held out {h['ap']:.3f} [{h['lo']:.3f},{h['hi']:.3f}] n+ {h['npos']:4d}"
                )
            for part, mask in (("all", np.ones(lat.n, dtype=bool)), ("held_out", keep)):
                pair = [L.Scored(lat, target, np.where(mask, every[m].astype(float), np.nan)) for m in PAIR]
                d = pair[0].boot(R) - pair[1].boot(R)
                lo, hi = L.interval(d)
                out[sp][f"{target}|difference|{part}"] = {"d": pair[0].ap() - pair[1].ap(), "lo": lo, "hi": hi}
                print(
                    f"  {target:12s} {PAIR[0]} - {PAIR[1]}, {part}: "
                    f"{pair[0].ap() - pair[1].ap():+.3f} [{lo:+.3f},{hi:+.3f}]"
                )
    json.dump(out, open(L.ROOT / "borzoi_heldout.json", "w"), indent=1)
