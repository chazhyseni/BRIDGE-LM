"""Tile labels on whole chromosomes: the rules of docs/protocol.md, for the lattice and for training tables.

A `Source` holds what is known about one species: start sites, annotated starts, accessible regions per
sample, enhancer candidates. `labels(src, chrom)` applies the rules to every 500 bp tile of a chromosome.
Species come from three places: the reference annotations of scripts/reference (`reference`, `epd_only`,
`grass`) and directories in the layout of `layout` (genome.fa, chroms.txt, tss.bed, annot_tss.bed, open/*.bed).
"""

from __future__ import annotations

import gzip
import json
import os
import sys
from bisect import bisect_right
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "reference"))
import build
import sources

from bridge.genome import Genome

BENCH = Path(os.environ.get("BRIDGE_BENCH", "bench"))
ROOT = BENCH / "lattice"
CACHE = Path(os.environ.get("BRIDGE_REF", "ref"))
SRC = ROOT / "src"
TILE, MIN_BP, NEAR, DISTAL, MAXLEN = 500, 250, 250, 1000, 5000
CHAIN = {"zebrafish": "danRer7ToDanRer11.over.chain.gz", "worm": "ce6ToCe11.over.chain.gz"}
EMPTY = (np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64))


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
        for line in gzip.open(BENCH / "baselines/ath.gff.gz", "rt"):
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


# ---- interval arithmetic on one chromosome: spans are (starts, ends) arrays, sorted and disjoint ----
def merged(intervals):
    iv = sorted((int(s), int(e)) for s, e in intervals if e > s)
    if not iv:
        return EMPTY
    a, b = [iv[0][0]], [iv[0][1]]
    for s, e in iv[1:]:
        if s <= b[-1]:
            b[-1] = max(b[-1], e)
        else:
            a.append(s)
            b.append(e)
    return np.array(a, dtype=np.int64), np.array(b, dtype=np.int64)


def cover(spans, s, e):
    """Bases of every tile [s, e) inside the spans."""
    a, b = spans
    if not len(a):
        return np.zeros(len(s), dtype=np.int64)
    ln = b - a
    pre = np.concatenate([[0], np.cumsum(ln)])

    def below(x):
        i = np.searchsorted(a, x, side="right") - 1
        ok = i >= 0
        i = np.maximum(i, 0)
        return np.where(ok, pre[i] + np.clip(x - a[i], 0, ln[i]), 0)

    return below(e) - below(s)


def at_least(samples, k):
    """Spans covered by k or more of the samples (each a spans pair)."""
    samples = [x for x in samples if len(x[0])]
    if len(samples) < k:
        return EMPTY
    pos = np.concatenate([x[0] for x in samples] + [x[1] for x in samples])
    step = np.concatenate([np.ones(sum(len(x[0]) for x in samples)), -np.ones(sum(len(x[1]) for x in samples))])
    order = np.lexsort((-step, pos))  # at one position openings come first, so touching spans join
    pos, depth = pos[order], np.cumsum(step[order])
    inside = depth >= k
    up = np.flatnonzero(inside & ~np.r_[False, inside[:-1]])
    down = np.flatnonzero(~inside & np.r_[False, inside[:-1]])
    return merged(zip(pos[up], pos[down]))


def gap(points, s, e):
    """Distance from each tile [s, e) to the nearest point; 0 when a point lies inside."""
    if points is None or not len(points):
        return np.full(len(s), 10**9)
    i = np.searchsorted(points, s)
    left = np.where(i > 0, s - points[np.maximum(i - 1, 0)], 10**9)
    right = np.where(i < len(points), points[np.minimum(i, len(points) - 1)] - (e - 1), 10**9)
    return np.maximum(np.minimum(left, right), 0)


def by_chrom(rows):
    out = {}
    for c, s, e in rows:
        out.setdefault(c, []).append((s, e))
    return out


def point_index(sites, chroms):
    d = {}
    for c, p, *_ in sites:
        if c in chroms:
            d.setdefault(c, []).append(p)
    return {c: np.array(sorted(set(v)), dtype=np.int64) for c, v in d.items()}


@dataclass
class Source:
    species: str
    genome: Genome
    chroms: list
    tss: dict | None = None  # chrom -> sorted positions of reference start sites
    tss_weak: dict | None = None  # chrom -> positions of every measured start cluster, reference or not
    annot: dict | None = None  # chrom -> sorted positions of annotated transcript starts
    open: list | None = None  # one {chrom: [(s, e)]} per sample
    open_support: int = 2
    atlas: dict | None = None  # context -> (kept, {chrom: [(s, e)]}): enhancer candidates per context
    registry: tuple | None = None  # ({chrom: [(s, e)]} distal enhancer-like, {chrom: [...]} other elements)
    exclude: dict = field(default_factory=dict)  # chrom -> [(s, e)] kept out of training tables
    note: dict = field(default_factory=dict)


def labels(src, chrom):
    """Per tile of `chrom`: start, and for each target a positive mask and a mask of tiles that are scored."""
    n = src.genome.lengths[chrom] // TILE
    s = np.arange(n, dtype=np.int64) * TILE
    e = s + TILE
    out = {"start": s}
    d_tss = gap((src.tss or {}).get(chrom), s, e)
    d_ann = gap((src.annot or {}).get(chrom), s, e)
    out["distal"] = np.minimum(d_tss, d_ann) > DISTAL
    free = np.ones(n, dtype=bool)
    if src.exclude.get(chrom):
        free = cover(merged(src.exclude[chrom]), s, e) == 0
    out["free"] = free
    if src.tss is not None:
        use = (d_tss == 0) | (d_tss > NEAR)
        if src.tss_weak is not None:  # a tile with a measured start that is not a reference start is left out
            use &= (d_tss == 0) | (gap(src.tss_weak.get(chrom), s, e) > 0)
        out["tss"] = d_tss == 0, use
    if src.open is not None:
        per = [merged(x.get(chrom, ())) for x in src.open]
        pos = cover(at_least(per, src.open_support), s, e) >= MIN_BP
        out["open"] = pos, pos | (cover(at_least(per, 1), s, e) == 0)
    if src.registry is not None:
        pos = cover(merged(src.registry[0].get(chrom, ())), s, e) >= MIN_BP
        touched = cover(merged(src.registry[0].get(chrom, []) + src.registry[1].get(chrom, [])), s, e) > 0
        out["enh"] = pos, pos | ~touched
    elif src.atlas is not None:
        n_ctx, touched = np.zeros(n, dtype=np.int32), np.zeros(n, dtype=bool)
        for kept, iv in src.atlas.values():
            rows = iv.get(chrom, ())
            c = cover(merged((a, b) for a, b in rows if b - a <= MAXLEN), s, e)
            touched |= (c > 0) | (cover(merged((a, b) for a, b in rows if b - a > MAXLEN), s, e) > 0)
            if kept:
                n_ctx += c >= MIN_BP
        pos = n_ctx >= 2
        out["enh"] = pos, pos | ~touched
    return out


# ---- species sources ----
def reference(species, enhancers=True):
    """A development species, from the annotations of scripts/reference (as the lattice uses them)."""
    b = build.Builder(
        CACHE, json.loads((Path(__file__).resolve().parents[1] / "reference/panels.json").read_text()), 2000, 0
    )
    b.load(species)
    g = b.genome
    chroms = sorted(c for c in g.lengths if build.canonical(c))
    epd, lost = sources.epd_tss(species, CACHE), 0
    if sources.EPD[species][2] != b.assembly:
        epd, lost = lift_points(SRC / CHAIN[species], epd)
    ann, ann_source = annotated_starts(b.assembly)
    src = Source(
        species,
        g,
        chroms,
        tss=point_index(epd, set(chroms)),
        annot=point_index(ann, set(chroms)),
        open=list(b.open.samples.values()),
        open_support=b.open_support,
        note={"assembly": b.assembly, "epd_lost_in_liftover": lost, "annotated_starts": ann_source},
    )
    blocks = ROOT / species / "blocks.tsv"
    if blocks.exists():
        rows = [x.split("\t") for x in blocks.read_text().splitlines()[1:]]
        src.exclude = by_chrom((r[1], int(r[4]), int(r[5])) for r in rows)
    if enhancers and species != "budding_yeast":
        import enh_labels

        if species in ("human", "mouse"):
            path = enh_labels.REF / ("GRCh38-cCREs.bed" if species == "human" else "mm10-cCREs.bed")
            dels, other = [], []
            for line in open(path):
                f = line.rstrip("\n").split("\t")
                (dels if f[5].startswith("dELS") else other).append((f[0], int(f[1]), int(f[2])))
            src.registry = (by_chrom(dels), by_chrom(other))
        else:
            kept = json.load(open(ROOT / "enh_labels.json"))[species]["per_context"]
            src.atlas = {}
            for f in sorted((enh_labels.EA / enh_labels.CODE[species]).glob("*.bed")):
                rows, _ = enh_labels.read_bed(f, species, enh_labels.CHAIN.get(species))
                src.atlas[f.stem] = (kept[f.stem]["kept"], by_chrom(rows))
    return src


def epd_only(species):
    """A species with EPDnew start sites and no chromatin data."""
    assembly = sources.EPD[species][2]
    g = Genome(sources.genome_fasta(assembly, CACHE))
    epd = sources.epd_tss(species, CACHE)
    chroms = sorted({c for c, _, _ in epd if c in g.lengths and build.canonical(c)})
    return Source(species, g, chroms, tss=point_index(epd, set(chroms)), note={"assembly": assembly})


def grass(species):
    """One of the four grasses of scripts/reference/grasses.py (PlantDeepSEA accessible regions)."""
    import grasses

    code, assembly, n, url, md5 = grasses.CONFIG[species]
    sources.GENOMES[assembly] = url
    g = Genome(sources.genome_fasta(assembly, CACHE))
    mapping = grasses.chromosome_map(code, n, g)
    samples, _ = grasses.archive_peaks(code, g, mapping, md5, CACHE)
    chroms = sorted({mapping[c] for c in mapping if c.startswith("chr") and c[3:].isdigit()})
    per = [by_chrom((mapping[c], s, e) for c, s, e in peaks) for peaks in samples.values()]
    return Source(species, g, chroms, open=per, open_support=2, note={"assembly": assembly, "samples": len(per)})


def measured_starts(path):
    """The file of measured start clusters: tss_supported.bed (replicate-supported subset) if present."""
    path = Path(path)
    return path / "tss_supported.bed" if (path / "tss_supported.bed").exists() else path / "tss.bed"


def layout(path, species=None, open_support=2, tss_filter=None):
    """A species directory: genome.fa, chroms.txt, and any of tss.bed, annot_tss.bed, open/*.bed."""
    path = Path(path)
    g = Genome(path / "genome.fa")
    chroms = [c for c in (path / "chroms.txt").read_text().split() if c in g.lengths]

    def bed(p):
        return [x.split("\t") for x in p.read_text().splitlines() if x and not x.startswith(("#", "track"))]

    src = Source(species or path.name, g, chroms, open_support=open_support)
    starts = path / "tss_ref.bed" if (path / "tss_ref.bed").exists() else path / "tss.bed"  # tss_reference.py
    if starts.exists():
        rows = bed(starts)
        src.note["tss_file"] = starts.name
        if tss_filter:
            rows = [r for r in rows if tss_filter(r)]
        src.tss = point_index(((r[0], int(r[1])) for r in rows), set(chroms))
        if starts.name == "tss_ref.bed":
            src.tss_weak = point_index(((r[0], int(r[1])) for r in bed(measured_starts(path))), set(chroms))
        src.note["tss"] = sum(len(v) for v in src.tss.values())
    if (path / "annot_tss.bed").exists():
        src.annot = point_index(((r[0], int(r[1])) for r in bed(path / "annot_tss.bed")), set(chroms))
    files = sorted((path / "open").glob("*.bed")) if (path / "open").is_dir() else []
    if files:
        src.open = [by_chrom((r[0], int(r[1]), int(r[2])) for r in bed(f)) for f in files]
        src.note["open_samples"] = [f.stem for f in files]
    return src


def add_atlas(src, directory, min_tiles=30, min_fold=2.0):
    """Enhancer candidates per context from a directory of BED files, with the context check of docs/protocol.md:
    a context is kept if at least `min_tiles` scored tiles lie in its intervals and those tiles are accessible
    at least `min_fold` times as often as tiles in general. Needs accessibility labels in `src`."""
    open_labels = {c: labels(src, c)["open"] for c in src.chroms}
    base = sum(int((p & u).sum()) for p, u in open_labels.values()) / sum(int(u.sum()) for _, u in open_labels.values())
    src.atlas, report = {}, {}
    for f in sorted(Path(directory).glob("*.bed")):
        rows = []
        for line in open(f, errors="ignore"):
            x = line.split("\t")
            if len(x) >= 3 and x[1].isdigit():
                rows.append((x[0], int(x[1]), int(x[2])))
        iv, k, hit_open = by_chrom(rows), 0, 0
        for c in src.chroms:
            n = src.genome.lengths[c] // TILE
            s0 = np.arange(n, dtype=np.int64) * TILE
            hit = cover(merged((a, b) for a, b in iv.get(c, ()) if b - a <= MAXLEN), s0, s0 + TILE) >= MIN_BP
            pos, use = open_labels[c]
            k += int((hit & use).sum())
            hit_open += int((hit & use & pos).sum())
        fold = hit_open / k / base if k else 0.0
        kept = k >= min_tiles and fold >= min_fold
        src.atlas[f.stem] = (kept, iv)
        report[f.stem] = {"intervals": len(rows), "scored_tiles": k, "open_fold": round(fold, 2), "kept": kept}
    src.note["atlas"] = {
        "contexts": len(report),
        "kept": sum(v["kept"] for v in report.values()),
        "per_context": report,
    }
    return src
