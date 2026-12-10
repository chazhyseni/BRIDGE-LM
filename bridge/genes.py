"""Gene models as evidence: where a 500 bp tile lies relative to genes.

A gene model places a transcript's 5' end, its coding sequence and its introns on the genome. A promoter lies
at a 5' end, and distal elements lie away from them, so the position of a tile among the gene models of its
chromosome is evidence about what the tile is. The gene models can be predicted from the assembly alone
(Helixer writes the GFF3 the bundled combiner was trained on; GFF3 and GTF of other tools are read too) or
come from an existing annotation.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from .sequence import _open_text

FAR = 10**9
GENE_FEATURES = ["d5", "signed5", "d_cds", "genic", "cds", "utr5", "intron", "d_gene", "genes_100kb"]
"""Per tile: distance to the nearest gene 5' end; the same signed along that gene's strand; distance to the
nearest 5'-facing end of a coding segment; the tile's share inside a gene, coding sequence, 5' UTR and intron;
distance to the nearest gene for tiles outside every gene; the number of genes that start within 50 kb."""
PARTS = ("CDS", "five_prime_UTR", "exon")
TRANSCRIPTS = ("mRNA", "transcript", "lnc_RNA", "noncoding_transcript")
UTR5 = ("five_prime_UTR", "five_prime_utr", "5'-UTR", "5UTR")
UTR_OTHER = ("three_prime_UTR", "three_prime_utr", "3'-UTR", "3UTR", "UTR")
_GTF_ATTRIBUTE = re.compile(r'(\w+) "([^"]*)"')


class _Transcript:
    """Rows of one transcript: ``kind`` -> [(chromosome, start, end)], 0-based half-open."""

    def __init__(self) -> None:
        self.gene: str | None = None
        self.span: tuple | None = None  # (chromosome, start, end, strand) of the transcript's own row
        self.parts: dict[str, list[tuple]] = {"exon": [], "CDS": [], "utr5": [], "utr": []}
        self.stops: list[tuple] = []  # stop_codon rows, joined to the coding segments by ``close``
        self.strand: str | None = None
        self.direct = False  # its parts are attached to the gene row itself
        self.named = False  # its own row has a transcript type

    def add(self, kind: str, chrom: str, start: int, end: int, strand: str) -> None:
        (self.stops if kind == "stop" else self.parts[kind]).append((chrom, start, end))
        self.strand = self.strand or (strand if strand in ("+", "-") else None)

    def close(self) -> None:
        """Make the stop codon part of the coding sequence, once. Files differ: the coding segments of Ensembl
        GTF end before the stop codon, those of AUGUSTUS and BRAKER contain it."""
        for chrom, start, end in self.stops:
            coding = self.parts["CDS"]
            if any(c == chrom and a <= start and end <= b for c, a, b in coding):
                continue
            touching = [i for i, (c, a, b) in enumerate(coding) if c == chrom and (b == start or a == end)]
            if touching:
                c, a, b = coding[touching[0]]
                coding[touching[0]] = (c, min(a, start), max(b, end))
            else:  # a stop codon on its own exon
                coding.append((chrom, start, end))
        self.stops = []

    def extent(self) -> tuple | None:
        rows = [r for rows in self.parts.values() for r in rows]
        if self.span is not None:
            return self.span
        if not rows or self.strand is None:
            return None
        return (rows[0][0], min(r[1] for r in rows), max(r[2] for r in rows), self.strand)

    def exons(self) -> list[tuple]:
        """Exon rows; where a file gives none, the coding and untranslated segments, which are the known exons."""
        return self.parts["exon"] or self.parts["CDS"] + self.parts["utr5"] + self.parts["utr"]

    def utr5(self, strand: str) -> list[tuple]:
        """Exonic sequence upstream of the first coding base, in the transcript's direction. None without CDS."""
        if not self.parts["CDS"]:
            return []
        if strand == "+":
            first = min(r[1] for r in self.parts["CDS"])
            return [(c, a, min(b, first)) for c, a, b in self.exons() if a < first]
        first = max(r[2] for r in self.parts["CDS"])
        return [(c, max(a, first), b) for c, a, b in self.exons() if b > first]


def _parse(path: str | Path) -> tuple[dict[str, tuple], dict[str, _Transcript], bool]:
    """Gene rows by identifier, transcripts by identifier, and whether the file states 5' UTRs itself.

    Reads GFF3 (``ID``/``Parent``), GTF (``gene_id``/``transcript_id``) and the AUGUSTUS form of GTF, in which
    gene and transcript rows carry a bare identifier. A feature becomes a transcript by having exon, CDS or UTR
    rows; its gene is the ``gene`` row it points to. Transcripts of other gene-level features (``ncRNA_gene``,
    ``pseudogene``) are left out, as those features are.
    """
    genes: dict[str, tuple] = {}
    transcripts: dict[str, _Transcript] = {}
    other: dict[str, list[str]] = {}  # identifier of any other feature -> its parents
    explicit_utr5 = False
    with _open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith(("##FASTA", ">")):
                break
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 9:
                raise ValueError(f"{path}, line {number}: expected 9 tab-separated GFF3/GTF columns, found {len(f)}")
            kind, strand, text = f[2], f[6], f[8].strip()
            try:
                chrom, start, end = f[0], int(f[3]) - 1, int(f[4])
            except ValueError:
                raise ValueError(f"{path}, line {number}: start and end must be integers") from None
            if end <= start:
                continue
            gtf = 'gene_id "' in text or 'transcript_id "' in text
            gff3 = not gtf and "=" in text
            if gtf:
                pairs = dict(_GTF_ATTRIBUTE.findall(text))
                ident = pairs.get("gene_id") if kind == "gene" else pairs.get("transcript_id")
                if ident is None and kind in TRANSCRIPTS:
                    ident = f"line {number}"  # a transcript row without transcript_id still marks a start
                parents = [pairs["transcript_id"]] if pairs.get("transcript_id") else []
                gene_of = pairs.get("gene_id")
            elif gff3:
                pairs = dict(item.split("=", 1) for item in text.split(";") if "=" in item)
                ident, gene_of = pairs.get("ID"), None
                parents = [p for p in pairs.get("Parent", "").split(",") if p]
            else:  # AUGUSTUS: gene and transcript rows hold the identifier alone
                ident, parents, gene_of = text.rstrip(";") or None, [], None
                if kind != "gene" and ident:
                    parents = [ident]
            if kind == "gene":
                if strand in ("+", "-") and ident:
                    known = genes.get(ident)
                    genes[ident] = (chrom, min(start, known[1]), max(end, known[2]), strand) if known else (
                        chrom, start, end, strand)
                elif ident:
                    other[ident] = []
                continue
            part = "exon" if kind == "exon" else "CDS" if kind == "CDS" else "stop" if kind == "stop_codon" else (
                "utr5" if kind in UTR5 else "utr" if kind in UTR_OTHER else None)
            if part is None:  # a transcript row, or a feature this module does not use
                if not ident:
                    continue
                if gff3:
                    other[ident] = parents
                elif kind not in TRANSCRIPTS:  # GTF: a row is a transcript by its type
                    continue
                if strand in ("+", "-"):
                    t = transcripts.setdefault(ident, _Transcript())
                    t.span, t.strand, t.named = (chrom, start, end, strand), strand, kind in TRANSCRIPTS
                    t.gene = t.gene or gene_of
                continue
            explicit_utr5 = explicit_utr5 or part == "utr5"
            for parent in parents:
                t = transcripts.setdefault(parent, _Transcript())
                t.add(part, chrom, start, end, strand)
                t.gene = t.gene or gene_of
    for ident, t in transcripts.items():  # GFF3: the gene of a transcript is the gene row it points to
        t.close()
        t.direct = ident in genes  # parts attached to the gene row itself, not to a transcript
        if t.gene is None:
            parents = other.get(ident)
            if ident in genes:  # parts attached to the gene row itself
                t.gene = ident
            elif parents is None or not parents:
                t.gene = ident  # no gene row at all: the transcript stands for its gene
            else:
                t.gene = next((p for p in parents if p in genes), None)
    used = {ident: t for ident, t in transcripts.items() if t.named or any(t.parts.values())}
    return genes, used, explicit_utr5


def read_gene_models(path: str | Path) -> tuple[list[tuple], dict[str, list[tuple]]]:
    """Genes and their parts from a GFF3 or GTF file, as ``(chromosome, start, end, strand)`` with 0-based starts.

    One transcript stands for each gene, the one with the longest coding sequence, as a gene predictor writes
    one. The gene's span is that transcript's, and its exons, coding segments and 5' UTR are the parts. The 5'
    UTR is taken from the file if the file states 5' UTRs, and otherwise is the exonic sequence upstream of the
    transcript's first coding base. A gene row without transcripts keeps its own span. Genes without a strand
    are left out: every gene column depends on which end of a gene is its 5' end.
    """
    rows, transcripts, explicit_utr5 = _parse(path)
    by_gene: dict[str, list[_Transcript]] = {}
    for t in transcripts.values():
        if t.gene is not None and any(t.parts.values()):
            by_gene.setdefault(t.gene, []).append(t)
    genes: list[tuple] = []
    parts: dict[str, list[tuple]] = {name: [] for name in PARTS}

    def length(segments: list[tuple]) -> int:
        return sum(b - a for _, a, b in segments)

    for ident in list(rows) + [g for g in by_gene if g not in rows]:
        mine = by_gene.get(ident, [])
        gene = rows.get(ident)
        if not mine:
            if gene is not None:
                genes.append(gene)
            continue
        # The span, like the parts, is that of the chosen transcript: another isoform that begins further
        # upstream must not move the gene's 5' end away from the 5' UTR and coding start reported with it.
        chosen = max(mine, key=lambda t: (length(t.parts["CDS"]), length(t.exons())))
        # Parts attached to the gene row itself are no transcript of their own: the gene row is their span.
        extent = None if gene is not None and chosen.direct else chosen.extent()
        if extent is None and gene is None:
            continue
        strand = gene[3] if gene is not None else extent[3]
        genes.append((extent[0], extent[1], extent[2], strand) if extent is not None else gene)
        parts["CDS"] += [(c, a, b, strand) for c, a, b in chosen.parts["CDS"]]
        parts["exon"] += [(c, a, b, strand) for c, a, b in chosen.exons()]
        utr5 = chosen.parts["utr5"] if explicit_utr5 else chosen.utr5(strand)
        parts["five_prime_UTR"] += [(c, a, b, strand) for c, a, b in utr5 if b > a]
    if not genes:
        raise ValueError(f"{path}: no gene with a strand; a GFF3 or GTF file of gene models is expected")
    return genes, parts


def read_stranded_starts(path: str | Path) -> list[tuple]:
    """The 5' end of every transcript of a GFF3 or GTF annotation, as ``(chromosome, position, strand)``."""
    _, transcripts, _ = _parse(path)
    found = set()
    for t in transcripts.values():
        extent = t.extent()
        if extent is not None:
            chrom, start, end, strand = extent
            found.add((chrom, start if strand == "+" else end - 1, strand))
    if not found:
        raise ValueError(f"{path}: no transcript with a strand")
    return sorted(found)


def read_transcript_starts(path: str | Path) -> dict[str, np.ndarray]:
    """Sorted 5' ends (0-based) of the transcripts of a GFF3 or GTF annotation, per chromosome."""
    found: dict[str, set[int]] = {}
    for chrom, position, _ in read_stranded_starts(path):
        found.setdefault(chrom, set()).add(position)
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
