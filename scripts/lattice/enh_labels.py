"""Enhancer-candidate labels for the lattice tiles from EnhancerAtlas 3.0 per-context consensus files
(and ENCODE Registry V4 distal enhancer-like elements for human and mouse).
usage: enh_labels.py [SPECIES...] -> lattice/SPECIES/enh.npz (n_ctx, best_bp, long, dels_bp), enh_labels.json"""

import csv
import gzip
import json
import subprocess
import sys
import tempfile

import leval as L
import numpy as np

EA = L.BENCH / "datasets/ea3"
SRC = L.ROOT / "src"
REF = L.BENCH / "datasets/ccre4"
CODE = {
    "human": "hs",
    "mouse": "mm",
    "rat": "rn",
    "zebrafish": "dr",
    "fly": "dm",
    "worm": "ce",
    "arabidopsis": "at",
    "budding_yeast": "sc",
    "cattle": "bt",
}
CHAIN = {"rat": "rn7ToRn6.over.chain.gz"}  # atlas build differs from the lattice build
ATH = {
    "chr1": "NC_003070.9",
    "chr2": "NC_003071.7",
    "chr3": "NC_003074.8",
    "chr4": "NC_003075.7",
    "chr5": "NC_003076.8",
}
MAXLEN, MIN_BP, MIN_TILES, MIN_FOLD = 5000, 250, 30, 2.0


def read_bed(path, species, chain=None):
    rows = []
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", errors="ignore") as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) < 3 or not f[1].isdigit():
                continue
            rows.append((f[0], int(f[1]), int(f[2])))
    if chain:
        with tempfile.TemporaryDirectory() as d:
            a, b, u = f"{d}/a.bed", f"{d}/b.bed", f"{d}/u.bed"
            open(a, "w").write("".join(f"{c}\t{s}\t{e}\n" for c, s, e in rows if e > s))
            subprocess.run(["liftOver", "-minMatch=0.9", a, str(SRC / chain), b, u], check=True, capture_output=True)
            lifted = [(c, int(s), int(e)) for c, s, e in (x.split("\t")[:3] for x in open(b))]
        return lifted, len(rows) - len(lifted)
    if species == "arabidopsis":
        rows = [(ATH.get(c, c), s, e) for c, s, e in rows]
    return rows, 0


class Tiles:
    def __init__(self, species):
        rows = list(csv.DictReader(open(L.ROOT / species / "tiles.tsv"), delimiter="\t"))
        self.chrom = np.array([r["chrom"] for r in rows])
        self.s = np.array([int(r["start"]) for r in rows])
        self.e = np.array([int(r["end"]) for r in rows])
        self.n = len(rows)
        self.idx = {c: np.flatnonzero(self.chrom == c) for c in np.unique(self.chrom)}

    def cover(self, rows):
        """Bases of every tile covered by the union of the intervals."""
        out = np.zeros(self.n, dtype=np.int32)
        by = {}
        for c, s, e in rows:
            if c in self.idx and e > s:
                by.setdefault(c, []).append((s, e))
        for c, iv in by.items():
            iv.sort()
            merged = [list(iv[0])]
            for s, e in iv[1:]:
                if s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            a = np.array([m[0] for m in merged])
            ln = np.array([m[1] - m[0] for m in merged])
            pre = np.concatenate([[0], np.cumsum(ln)])

            def below(x):
                i = np.searchsorted(a, x, side="right") - 1
                ok = i >= 0
                i = np.maximum(i, 0)
                return np.where(ok, pre[i] + np.clip(x - a[i], 0, ln[i]), 0)

            t = self.idx[c]
            out[t] = below(self.e[t]) - below(self.s[t])
        return out


def build(name):
    species = L.EXTRA.get(name, name)  # a further lattice of a species is labelled from that species' files
    t = Tiles(name)
    files = sorted((EA / CODE[species]).glob("*.bed"))
    n_ctx = np.zeros(t.n, dtype=np.int16)
    n_all = np.zeros(t.n, dtype=np.int16)
    best = np.zeros(t.n, dtype=np.int32)
    long = np.zeros(t.n, dtype=bool)
    rep = {"contexts": len(files), "per_context": {}}
    lat = L.Lattice(name)
    op, use = lat.y["open"], lat.use["open"]
    base = float(op[use].mean())
    for f in files:
        rows, lost = read_bed(f, species, CHAIN.get(species))
        short = [r for r in rows if r[2] - r[1] <= MAXLEN]
        big = [r for r in rows if r[2] - r[1] > MAXLEN]
        c = t.cover(short)
        hit = c >= MIN_BP
        k = int(hit[use].sum())
        fold = float(op[use][hit[use]].mean() / base) if k else 0.0
        keep = k >= MIN_TILES and fold >= MIN_FOLD  # context check fixed before any model was scored on these labels
        n_all += hit
        best = np.maximum(best, c)
        if keep:
            n_ctx += hit
        if big:
            long |= t.cover(big) > 0
        rep["per_context"][f.stem] = {
            "intervals": len(rows),
            "over_5kb": len(big),
            "lost_in_liftover": lost,
            "tiles_ge250": int(hit.sum()),
            "scored_tiles": k,
            "open_fold": round(fold, 2),
            "kept": bool(keep),
        }
    rep["contexts_kept"] = sum(v["kept"] for v in rep["per_context"].values())
    out = {"n_ctx": n_ctx, "n_all": n_all, "best_bp": best, "long": long}
    if species in ("human", "mouse"):
        path = REF / ("GRCh38-cCREs.bed" if species == "human" else "mm10-cCREs.bed")
        dels, other = [], []
        for line in open(path):
            f = line.rstrip("\n").split("\t")
            (dels if f[5].startswith("dELS") else other).append((f[0], int(f[1]), int(f[2])))
        out["dels_bp"] = t.cover(dels)
        out["ccre_other_bp"] = t.cover(other)
        rep["dels_tiles_ge250"] = int((out["dels_bp"] >= MIN_BP).sum())
    np.savez_compressed(L.ROOT / name / "enh.npz", **out)
    rep.update(
        tiles=t.n,
        pos_2ctx=int((n_ctx >= 2).sum()),
        pos_1ctx=int((n_ctx == 1).sum()),
        untouched=int(((best == 0) & ~long).sum()),
        long_tiles=int(long.sum()),
    )
    return rep


if __name__ == "__main__":
    path = L.ROOT / "enh_labels.json"
    allrep = json.load(open(path)) if path.exists() else {}
    for sp in sys.argv[1:] or list(CODE):
        r = build(sp)
        allrep[sp] = r
        print(sp, {k: v for k, v in r.items() if k != "per_context"}, flush=True)
    json.dump(allrep, open(path, "w"), indent=1)
