"""Gene geometry from predicted gene models (Helixer GFF3 on the padded blocks): per-tile features and the
accuracy of predicted 5' ends against mapped start sites.
usage: genegeo.py [SPECIES...] -> lattice/SPECIES/geo.npz, genegeo.json"""

import csv
import gzip
import json
import sys

import leval as L
import numpy as np

HUB = L.BENCH / "hub/lattice/genepred/helixer"
NAMES = ["d5", "signed5", "d_cds", "genic", "cds", "utr5", "intron", "d_gene", "genes_100kb"]


def read_gff(species):
    blocks = {r["block"]: r for r in csv.DictReader(open(L.ROOT / species / "blocks.tsv"), delimiter="\t")}
    genes, parts = [], {"CDS": [], "five_prime_UTR": [], "exon": []}
    path = HUB / f"{species}.gff3"
    path = path if path.exists() else HUB / f"{species}.gff3.gz"
    with gzip.open(path, "rt") if path.suffix == ".gz" else open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            k = f[0].rsplit(".b", 1)[1]
            b = blocks[k]
            off = int(b["pad_start"])
            s, e = int(f[3]) - 1 + off, int(f[4]) + off
            if f[2] == "gene":
                genes.append((b["chrom"], s, e, f[6], "partial=true" in f[8]))
            elif f[2] in parts:
                parts[f[2]].append((b["chrom"], s, e, f[6]))
    return genes, parts


def by_chrom(items, key):
    d = {}
    for it in items:
        d.setdefault(it[0], []).append(key(it))
    return {c: np.array(sorted(v)) for c, v in d.items()}


def gap(a, s, e):
    if a is None or not len(a):
        return np.full(len(s), 10**9)
    i = np.searchsorted(a, s)
    left = np.where(i > 0, s - a[np.maximum(i - 1, 0)], 10**9)
    right = np.where(i < len(a), a[np.minimum(i, len(a) - 1)] - (e - 1), 10**9)
    return np.maximum(np.minimum(left, right), 0)


def cover(spans, chrom, s, e):
    """Bases of each tile [s, e) covered by the union of spans on chrom (tiles sorted or not)."""
    iv = sorted((a, b) for c, a, b, *_ in spans if c == chrom)
    out = np.zeros(len(s), dtype=np.int32)
    if not iv:
        return out
    lo, hi = int(s.min()), int(e.max())
    mask = np.zeros(hi - lo + 1, dtype=np.int8)
    for a, b in iv:
        a, b = max(a, lo), min(b, hi)
        if b > a:
            mask[a - lo : b - lo] = 1
    c = np.concatenate([[0], np.cumsum(mask)])
    return (c[e - lo] - c[s - lo]).astype(np.int32)


def features(species):
    genes, parts = read_gff(species)
    rows = list(csv.DictReader(open(L.ROOT / species / "tiles.tsv"), delimiter="\t"))
    chrom = np.array([r["chrom"] for r in rows])
    s = np.array([int(r["start"]) for r in rows])
    e = np.array([int(r["end"]) for r in rows])
    X = np.zeros((len(rows), len(NAMES)), dtype=np.float32)
    five = [(c, a if st == "+" else b - 1, st) for c, a, b, st, _ in genes]
    cds_start = {}
    for c, a, b, st in parts["CDS"]:
        cds_start.setdefault(c, []).append(
            a if st == "+" else b - 1
        )  # every CDS segment end facing 5'; nearest suffices as a proximity cue
    for c in np.unique(chrom):
        m = chrom == c
        sc, ec = s[m], e[m]
        mid = (sc + ec) // 2
        f5 = sorted((p, st) for cc, p, st in five if cc == c)
        pos = np.array([p for p, _ in f5])
        strand = np.array([1 if st == "+" else -1 for _, st in f5])
        X[m, 0] = gap(pos, sc, ec)
        if len(pos):
            i = np.clip(np.searchsorted(pos, mid), 1, len(pos) - 1) if len(pos) > 1 else np.zeros(len(mid), dtype=int)
            j = np.where(np.abs(pos[np.maximum(i - 1, 0)] - mid) <= np.abs(pos[i] - mid), np.maximum(i - 1, 0), i)
            X[m, 1] = (mid - pos[j]) * strand[j]
        X[m, 2] = gap(np.array(sorted(cds_start.get(c, []))), sc, ec)
        body = [(cc, a, b) for cc, a, b, _, _ in genes if cc == c]
        g = cover(body, c, sc, ec)
        ex = cover(parts["exon"], c, sc, ec)
        X[m, 3] = g / 500
        X[m, 4] = cover(parts["CDS"], c, sc, ec) / 500
        X[m, 5] = cover(parts["five_prime_UTR"], c, sc, ec) / 500
        X[m, 6] = np.maximum(g - ex, 0) / 500
        ends = np.array(sorted([a for _, a, b in body] + [b for _, a, b in body]))
        X[m, 7] = np.where(g > 0, 0, gap(ends, sc, ec))
        starts = np.array(sorted(a for _, a, b in body))
        X[m, 8] = np.searchsorted(starts, mid + 50000) - np.searchsorted(starts, mid - 50000) if len(starts) else 0
    return X, genes, five


def start_accuracy(species, five, lat_rows):
    """Reference start sites inside block cores against predicted 5' ends, and the reverse."""
    blocks = list(csv.DictReader(open(L.ROOT / species / "blocks.tsv"), delimiter="\t"))
    core = {}
    for b in blocks:
        core.setdefault(b["chrom"], []).append((int(b["start"]), int(b["end"])))

    def inside(c, p):
        return any(a <= p < b for a, b in core.get(c, ()))

    pred = by_chrom([f for f in five if inside(f[0], f[1])], lambda f: f[1])
    return pred, inside


if __name__ == "__main__":
    out = {}
    for sp in sys.argv[1:] or L.SPECIES:
        if not ((HUB / f"{sp}.gff3").exists() or (HUB / f"{sp}.gff3.gz").exists()):
            print("no GFF", sp)
            continue
        X, genes, five = features(sp)
        np.savez_compressed(L.ROOT / sp / "geo.npz", X=X, names=np.array(NAMES))
        lat = L.Lattice(sp)
        n_part = sum(g[4] for g in genes)
        # tile-level view of start accuracy: reference-start tiles whose nearest predicted 5' end lies within d
        tss = lat.y["tss"] & lat.ok
        d = X[:, 0]
        da = lat.dist_annot
        row = {"genes": len(genes), "partial": int(n_part), "tss_tiles": int(tss.sum())}
        for cut in (0, 250, 500, 1000):
            row[f"tss_within_{cut}_pred"] = float((d[tss] <= cut).mean())
            row[f"tss_within_{cut}_annot"] = float((da[tss] <= cut).mean())
        ptile = (d == 0) & lat.ok
        atile = (da == 0) & lat.ok
        row["pred_tiles"] = int(ptile.sum())
        row["pred_tiles_with_tss_within_250"] = float((lat.dist_epd[ptile] <= 250).mean())
        row["annot_tiles"] = int(atile.sum())
        row["annot_tiles_with_tss_within_250"] = float((lat.dist_epd[atile] <= 250).mean())
        out[sp] = row
        print(sp, json.dumps(row), flush=True)
    path = L.ROOT / "genegeo.json"
    prev = json.load(open(path)) if path.exists() else {}
    prev.update(out)
    json.dump(prev, open(path, "w"), indent=1)
