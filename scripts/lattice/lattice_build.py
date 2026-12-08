"""Test lattice of docs/protocol.md: random 1 Mb blocks cut into 500 bp tiles, labelled by the reference annotations.
usage: lattice_build.py SPECIES   (writes lattice/SPECIES/{tiles.tsv,blocks.tsv,blocks.fa.gz,report.json})"""

import gzip
import json
import os
import sys
from bisect import bisect_right
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reference"))
import build
import sources

from bridge.genome import coverage_mask

ROOT = Path(os.environ.get("BRIDGE_BENCH", "bench")) / "lattice"
CACHE = Path(os.environ.get("BRIDGE_REF", "ref"))
SRC = ROOT / "src"
TILE, BLOCK, FLANK, SEED = 500, 1_000_000, 200_000, 20261208
CHAIN = {"zebrafish": "danRer7ToDanRer11.over.chain.gz", "worm": "ce6ToCe11.over.chain.gz"}
species = sys.argv[1]
OUT = ROOT / species
OUT.mkdir(parents=True, exist_ok=True)


def lift_points(chain_path, sites):
    """Map (chrom, pos, strand) through a UCSC chain; first (highest-scoring) chain that aligns the base wins."""
    chains = {}
    with gzip.open(chain_path, "rt") as fh:
        cur = None
        for line in fh:
            f = line.split()
            if not f:
                continue
            if f[0] == "chain":
                cur = {
                    "t0": int(f[5]),
                    "t1": int(f[6]),
                    "q": f[7],
                    "qsize": int(f[8]),
                    "qstrand": f[9],
                    "ts": [],
                    "qs": [],
                    "sz": [],
                }
                chains.setdefault(f[2], []).append(cur)
                t, q = int(f[5]), int(f[10])
            else:
                size = int(f[0])
                cur["ts"].append(t)
                cur["qs"].append(q)
                cur["sz"].append(size)
                t += size + (int(f[1]) if len(f) > 1 else 0)
                q += size + (int(f[2]) if len(f) > 2 else 0)
    out, lost = [], 0
    for chrom, pos, strand in sites:
        hit = None
        for c in chains.get(chrom, ()):
            if not c["t0"] <= pos < c["t1"]:
                continue
            i = bisect_right(c["ts"], pos) - 1
            if i >= 0 and pos < c["ts"][i] + c["sz"][i]:
                q = c["qs"][i] + pos - c["ts"][i]
                hit = (
                    (c["q"], q, strand)
                    if c["qstrand"] == "+"
                    else (c["q"], c["qsize"] - 1 - q, "-" if strand == "+" else "+")
                )
                break
        if hit:
            out.append(hit)
        else:
            lost += 1
    return out, lost


def annotated_starts(assembly):
    """(chrom, pos, strand) of annotated transcript starts; yeast has coding starts only."""
    out = set()
    if assembly == "TAIR10":
        for line in gzip.open(ROOT.parent / "baselines/ath.gff.gz", "rt"):
            f = line.split("\t")
            if not line.startswith("#") and f[2] in ("mRNA", "transcript", "lnc_RNA"):
                out.add((f[0], int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1, f[6]))
        return sorted(out), "RefSeq annotation of TAIR10.1 (mRNA, transcript, lnc_RNA)"
    path, cols = (
        (SRC / "sgdGene.txt.gz", "SGD genes (coding starts; no untranslated regions annotated)")
        if assembly == "sacCer3"
        else (CACHE / f"refgene/{assembly}.txt.gz", "RefSeq transcripts (UCSC refGene)")
    )
    for line in gzip.open(path, "rt"):
        f = line.split("\t")
        out.add((f[2], int(f[4]) if f[3] == "+" else int(f[5]) - 1, f[3]))
    return sorted(out), cols


b = build.Builder(
    CACHE, json.loads((Path(__file__).resolve().parents[1] / "reference/panels.json").read_text()), 2000, 0
)
b.load(species)
g, assembly = b.genome, b.assembly
chroms = sorted(c for c in g.lengths if build.canonical(c))
size = sum(g.lengths[c] for c in chroms)
epd = sources.epd_tss(species, CACHE)
epd_assembly = sources.EPD[species][2]
lost = 0
if epd_assembly != assembly:
    epd, lost = lift_points(SRC / CHAIN[species], epd)
epd = sorted({(c, p, s) for c, p, s in epd if c in set(chroms)})
ann, ann_source = annotated_starts(assembly)
ann = [a for a in ann if a[0] in set(chroms)]


def index(sites):
    d = {}
    for c, p, _ in sites:
        d.setdefault(c, []).append(p)
    return {c: np.array(sorted(v)) for c, v in d.items()}


EPD, ANN = index(epd), index(ann)


def gap(idx, chrom, s, e):
    """Distance from the interval [s, e) to the nearest site; 0 when a site lies inside."""
    a = idx.get(chrom)
    if a is None or not len(a):
        return np.full(len(s), 10**9)
    i = np.searchsorted(a, s)
    left = np.where(i > 0, s - a[np.maximum(i - 1, 0)], 10**9)
    right = np.where(i < len(a), a[np.minimum(i, len(a) - 1)] - (e - 1), 10**9)
    return np.maximum(np.minimum(left, right), 0)


rng = np.random.default_rng([SEED, sorted(sources.CLADES).index(species)])
if species == "budding_yeast":
    blocks = [(c, 0, g.lengths[c] // TILE * TILE) for c in chroms]
    flank = 0
else:
    n_blocks, flank, blocks, tries = (45 if size > 500e6 else 20), FLANK, [], 0
    usable = [c for c in chroms if g.lengths[c] >= BLOCK]
    w = np.array([g.lengths[c] - BLOCK + 1 for c in usable], dtype=float)
    while len(blocks) < n_blocks:
        tries += 1
        assert tries < 100000
        c = usable[rng.choice(len(usable), p=w / w.sum())]
        s = int(rng.integers(0, g.lengths[c] - BLOCK + 1)) // TILE * TILE
        if any(c == c2 and s < e2 + 2 * FLANK and s + BLOCK > s2 - 2 * FLANK for c2, s2, e2 in blocks):
            continue  # padded blocks stay disjoint
        if g.fetch(c, s, s + BLOCK).upper().count("N") > BLOCK // 2:
            continue
        blocks.append((c, s, s + BLOCK))
    blocks.sort()
rows, fa = [], gzip.open(OUT / "blocks.fa.gz", "wt", compresslevel=4)
with open(OUT / "blocks.tsv", "w") as bt:
    bt.write("block\tchrom\tstart\tend\tpad_start\tpad_end\n")
    for k, (c, s, e) in enumerate(blocks):
        ps, pe = max(0, s - flank), min(g.lengths[c], e + flank)
        seq = str(g._fasta[c][ps:pe])  # raw: lower case marks repeats
        bt.write(f"{k}\t{c}\t{s}\t{e}\t{ps}\t{pe}\n")
        fa.write(f">{species}.b{k} {c}:{ps}-{pe} block {s}-{e}\n{seq}\n")
        core = np.frombuffer(seq[s - ps : e - ps].encode(), dtype=np.uint8).reshape(-1, TILE)
        up = core & 0xDF
        n = (up == ord("N")).mean(1)
        gc = ((up == ord("G")) | (up == ord("C"))).sum(1) / np.maximum((up != ord("N")).sum(1), 1)
        masked = (core >= ord("a")).mean(1)
        depth = np.zeros(e - s, dtype=np.int16)
        for items in b.open.samples.values():
            if items.get(c):
                depth += coverage_mask(items[c], s, e)
        open_bp = (depth >= b.open_support).reshape(-1, TILE).sum(1)
        any_bp = (depth >= 1).reshape(-1, TILE).sum(1)
        ts = np.arange(s, e, TILE)
        te = ts + TILE
        d_epd, d_ann = gap(EPD, c, ts, te), gap(ANN, c, ts, te)
        for i in range(len(ts)):
            tss = "pos" if d_epd[i] == 0 else "near" if d_epd[i] <= 250 else "neg"
            op = "pos" if open_bp[i] >= 250 else "out" if any_bp[i] > 0 else "neg"
            rows.append(
                (
                    species,
                    k,
                    c,
                    int(ts[i]),
                    int(te[i]),
                    round(float(n[i]), 3),
                    round(float(gc[i]), 3),
                    round(float(masked[i]), 3),
                    tss,
                    op,
                    int(open_bp[i]),
                    int(min(d_epd[i], 10**9)),
                    int(min(d_ann[i], 10**9)),
                )
            )
fa.close()
with open(OUT / "tiles.tsv", "w") as fh:
    fh.write("species\tblock\tchrom\tstart\tend\tn_frac\tgc\tmasked\ttss\topen\topen_bp\tdist_epd\tdist_annot\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
R = np.array(
    [(r[5] <= 0.1, r[8] == "pos", r[8] == "near", r[9] == "pos", r[9] == "out", min(r[11], r[12]) > 1000) for r in rows]
)
ok = R[:, 0]
rep = {
    "species": species,
    "assembly": assembly,
    "genome_bp": size,
    "blocks": len(blocks),
    "tiles": len(rows),
    "tiles_scored": int(ok.sum()),
    "epd": {"assembly": epd_assembly, "sites_on_chromosomes": len(epd), "lost_in_liftover": lost},
    "annotated_starts": {"source": ann_source, "n": len(ann)},
    "accessibility": {"samples": len(b.open), "support_required": b.open_support},
    "tss": {"pos": int((ok & R[:, 1]).sum()), "near": int((ok & R[:, 2]).sum())},
    "open": {
        "pos": int((ok & R[:, 3]).sum()),
        "left_out": int((ok & R[:, 4]).sum()),
        "pos_distal": int((ok & R[:, 3] & R[:, 5]).sum()),
        "distal_tiles": int((ok & R[:, 5]).sum()),
    },
}
(OUT / "report.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep))
