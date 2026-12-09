"""Gene models as evidence: where a 500 bp tile lies relative to genes.

A gene model places a transcript's 5' end, its coding sequence and its introns on the genome. A promoter lies
at a 5' end, and distal elements lie away from them, so the position of a tile among the gene models of its
chromosome is evidence about what the tile is. The gene models can be predicted from the assembly alone
(Helixer writes the GFF3 read here) or come from an existing annotation.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .sequence import _open_text

FAR = 10**9
GENE_FEATURES = ["d5", "signed5", "d_cds", "genic", "cds", "utr5", "intron", "d_gene", "genes_100kb"]
"""Per tile: distance to the nearest gene 5' end; the same signed along that gene's strand; distance to the
nearest 5'-facing end of a coding segment; the tile's share inside a gene, coding sequence, 5' UTR and intron;
distance to the nearest gene for tiles outside every gene; the number of genes that start within 50 kb."""
PARTS = ("CDS", "five_prime_UTR", "exon")
TRANSCRIPTS = ("mRNA", "transcript", "lnc_RNA")


def read_gene_models(path: str | Path) -> tuple[list[tuple], dict[str, list[tuple]]]:
    """Genes and their parts from a GFF3 file, as ``(chromosome, start, end, strand)`` with 0-based starts.

    ``gene`` rows give the gene bodies; ``CDS``, ``five_prime_UTR`` and ``exon`` rows give the parts.
    Rows without a strand are left out: every gene column depends on which end of a gene is its 5' end.
    """
    genes: list[tuple] = []
    parts: dict[str, list[tuple]] = {name: [] for name in PARTS}
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9:
                raise ValueError(f"{path}: expected 9 tab-separated GFF3 columns, found {len(f)}")
            if f[6] not in ("+", "-"):
                continue
            row = (f[0], int(f[3]) - 1, int(f[4]), f[6])
            if f[2] == "gene":
                genes.append(row)
            elif f[2] in parts:
                parts[f[2]].append(row)
    if not genes:
        raise ValueError(f"{path}: no 'gene' rows with a strand; a GFF3 file of gene models is expected")
    return genes, parts


def read_transcript_starts(path: str | Path) -> dict[str, np.ndarray]:
    """Sorted 5' ends (0-based) of the transcripts of a GFF3 or GTF annotation, per chromosome."""
    found: dict[str, set[int]] = {}
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9:
                raise ValueError(f"{path}: expected 9 tab-separated GFF3/GTF columns, found {len(f)}")
            if f[2] in TRANSCRIPTS and f[6] in ("+", "-"):
                found.setdefault(f[0], set()).add(int(f[3]) - 1 if f[6] == "+" else int(f[4]) - 1)
    if not found:
        raise ValueError(f"{path}: no transcript rows with a strand ({', '.join(TRANSCRIPTS)})")
    return {chrom: np.array(sorted(points), dtype=np.int64) for chrom, points in found.items()}


def start_distance(starts: dict[str, np.ndarray], chrom: np.ndarray, start: np.ndarray, end: np.ndarray) -> np.ndarray:
    """Distance from each tile to the nearest transcript start of its chromosome; 0 if one lies inside."""
    out = np.full(len(start), FAR, dtype=np.int64)
    for c in np.unique(chrom):
        m = chrom == c
        out[m] = _gap(starts.get(c, np.empty(0, dtype=np.int64)), start[m], end[m])
    return out


def _gap(points: np.ndarray, start: np.ndarray, end: np.ndarray) -> np.ndarray:
    """Distance from each tile [start, end) to the nearest of the sorted points; 0 if one lies inside."""
    if not len(points):
        return np.full(len(start), FAR)
    i = np.searchsorted(points, start)
    left = np.where(i > 0, start - points[np.maximum(i - 1, 0)], FAR)
    right = np.where(i < len(points), points[np.minimum(i, len(points) - 1)] - (end - 1), FAR)
    return np.maximum(np.minimum(left, right), 0)


def _cover(spans: list[tuple[int, int]], start: np.ndarray, end: np.ndarray) -> np.ndarray:
    """Bases of each tile [start, end) inside the union of the spans."""
    if not spans or not len(start):
        return np.zeros(len(start), dtype=np.int32)
    merged: list[list[int]] = []
    for a, b in sorted(spans):
        if merged and a <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    lo, hi = np.array(merged, dtype=np.int64).T
    before = np.concatenate([[0], np.cumsum(hi - lo)])  # covered bases left of each merged span

    def covered(x: np.ndarray) -> np.ndarray:  # covered bases in [0, x)
        i = np.searchsorted(lo, x, side="right")
        last = np.maximum(i - 1, 0)
        return before[last] + np.where(i > 0, np.clip(x - lo[last], 0, hi[last] - lo[last]), 0)

    return (covered(end) - covered(start)).astype(np.int32)


def tile_features(
    genes: list[tuple], parts: dict[str, list[tuple]], chrom: np.ndarray, start: np.ndarray, end: np.ndarray
) -> np.ndarray:
    """One row of ``GENE_FEATURES`` per tile; tiles are given as arrays of chromosome, start and end."""
    X = np.zeros((len(start), len(GENE_FEATURES)), dtype=np.float32)
    width = np.maximum(end - start, 1)

    def grouped(rows: list[tuple]) -> dict[str, list[tuple]]:
        out: dict[str, list[tuple]] = {}
        for c, a, b, strand in rows:
            out.setdefault(c, []).append((a, b, strand))
        return out

    gene_rows, part_rows = grouped(genes), {name: grouped(rows) for name, rows in parts.items()}
    for c in np.unique(chrom):
        m = chrom == c
        s, e = start[m], end[m]
        mid = (s + e) // 2
        here = gene_rows.get(c, [])
        ends5 = sorted((a if strand == "+" else b - 1, strand) for a, b, strand in here)
        pos = np.array([p for p, _ in ends5], dtype=np.int64)
        sign = np.array([1 if strand == "+" else -1 for _, strand in ends5])
        X[m, 0] = _gap(pos, s, e)
        if len(pos):
            i = np.clip(np.searchsorted(pos, mid), 1, len(pos) - 1) if len(pos) > 1 else np.zeros(len(mid), dtype=int)
            before = np.maximum(i - 1, 0)
            j = np.where(np.abs(pos[before] - mid) <= np.abs(pos[i] - mid), before, i)
            X[m, 1] = (mid - pos[j]) * sign[j]
        cds = part_rows["CDS"].get(c, [])
        X[m, 2] = _gap(np.array(sorted(a if strand == "+" else b - 1 for a, b, strand in cds), dtype=np.int64), s, e)
        body = [(a, b) for a, b, _ in here]
        inside = _cover(body, s, e)
        exons = [(a, b) for a, b, _ in part_rows["exon"].get(c, [])]
        exon = _cover(exons, s, e)
        if body:  # a gene given without exons has no known introns: only genes that hold an exon count
            a0, b0 = np.array(body, dtype=np.int64).T
            split = [body[k] for k in np.flatnonzero(_cover(exons, a0, b0) > 0)]
        else:
            split = []
        X[m, 3] = inside / width[m]
        X[m, 4] = _cover([(a, b) for a, b, _ in cds], s, e) / width[m]
        X[m, 5] = _cover([(a, b) for a, b, _ in part_rows["five_prime_UTR"].get(c, [])], s, e) / width[m]
        X[m, 6] = np.maximum(_cover(split, s, e) - exon, 0) / width[m]
        # A gene's right boundary is the base after its last one. The bundled combiners were trained on this
        # column as it is, so the convention is part of their input.
        bounds = np.array(sorted([a for a, _ in body] + [b for _, b in body]), dtype=np.int64)
        X[m, 7] = np.where(inside > 0, 0, _gap(bounds, s, e))
        starts = np.array(sorted(a for a, _ in body), dtype=np.int64)
        X[m, 8] = np.searchsorted(starts, mid + 50000) - np.searchsorted(starts, mid - 50000) if len(starts) else 0
    return X
