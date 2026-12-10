"""Gene geometry from predicted gene models (Helixer GFF3 on the padded blocks): per-tile features and the
accuracy of predicted 5' ends against mapped start sites.
usage: genegeo.py [SPECIES...] -> lattice/SPECIES/geo.npz, genegeo.json
env: TOOL=augustus reads hub/lattice/genepred/augustus/SPECIES.gtf (AUGUSTUS on the same padded blocks) through
     the reader of `bridge combine` and writes geo.augustus.npz and genegeo.augustus.json"""

import csv
import gzip
import json
import os
import sys

import leval as L
import numpy as np

from bridge.genes import GENE_FEATURES as NAMES
from bridge.genes import read_gene_models, tile_features

TOOL = os.environ.get("TOOL", "helixer")
HUB = L.BENCH / "hub/lattice/genepred" / TOOL
SUFFIX = "" if TOOL == "helixer" else f".{TOOL}"


def read_other(species):
    """Gene models of another tool, read as `bridge combine` reads them, moved from block to genome coordinates."""
    blocks = {r["block"]: r for r in csv.DictReader(open(L.ROOT / species / "blocks.tsv"), delimiter="\t")}

    def place(row):
        b = blocks[row[0].rsplit(".b", 1)[1]]
        return (b["chrom"], row[1] + int(b["pad_start"]), row[2] + int(b["pad_start"]), row[3])

    genes, parts = read_gene_models(HUB / f"{species}.gtf")
    return [(*place(g), False) for g in genes], {k: [place(r) for r in v] for k, v in parts.items()}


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


def features(species):
    """Per-tile gene features of bridge.genes, the code a scan with `bridge combine` runs."""
    genes, parts = read_gff(species) if TOOL == "helixer" else read_other(species)
    rows = list(csv.DictReader(open(L.ROOT / species / "tiles.tsv"), delimiter="\t"))
    chrom = np.array([r["chrom"] for r in rows])
    s = np.array([int(r["start"]) for r in rows])
    e = np.array([int(r["end"]) for r in rows])
    X = tile_features([g[:4] for g in genes], parts, chrom, s, e)
    five = [(c, a if st == "+" else b - 1, st) for c, a, b, st, _ in genes]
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
        if not any((HUB / f"{sp}{ext}").exists() for ext in (".gff3", ".gff3.gz", ".gtf")):
            print("no GFF", sp)
            continue
        X, genes, five = features(sp)
        np.savez_compressed(L.ROOT / sp / f"geo{SUFFIX}.npz", X=X, names=np.array(NAMES))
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
    path = L.ROOT / f"genegeo{SUFFIX}.json"
    prev = json.load(open(path)) if path.exists() else {}
    prev.update(out)
    json.dump(prev, open(path, "w"), indent=1)
