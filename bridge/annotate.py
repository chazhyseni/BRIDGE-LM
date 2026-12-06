"""Gene context for called elements: nearest annotated transcription start site.

Nearest-gene assignment is a description of genomic position, not a claim
about regulation: distal elements frequently act on genes other than the
nearest one.
"""

from __future__ import annotations

import re
from bisect import bisect_left
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable
from urllib.parse import unquote

from .scan import Element
from .sequence import _open_text


@dataclass(frozen=True)
class TSS:
    chrom: str
    position: int  # 0-based
    strand: str
    gene: str


def _attribute(attributes: str, keys: tuple[str, ...]) -> str:
    """First of ``keys`` present in a GTF (``key "value";``) or GFF3 (``key=value;``) attribute column."""
    for key in keys:
        match = re.search(rf'(?:^|;)\s*{key}([ =])"?([^";]+)"?', attributes)
        if match:
            value = match.group(2).strip()
            return unquote(value) if match.group(1) == "=" else value  # GFF3 percent-encodes reserved characters
    return ""


def read_tss(path: str | Path, feature: str = "gene") -> dict[str, list[TSS]]:
    """Transcription start sites of ``feature`` records in a GTF or GFF3 file, sorted per chromosome."""
    by_chrom: dict[str, list[TSS]] = {}
    with _open_text(path) as handle:
        for lineno, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break  # GFF3 files may end with the sequences themselves
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9:
                raise ValueError(f"{path}:{lineno}: expected 9 tab-separated GTF/GFF columns")
            if fields[2] != feature:
                continue
            try:
                chrom, start, end, strand = fields[0], int(fields[3]), int(fields[4]), fields[6]
            except ValueError as exc:
                raise ValueError(f"{path}:{lineno}: non-numeric coordinates") from exc
            if start < 1 or end < start:
                raise ValueError(f"{path}:{lineno}: invalid 1-based interval {start}-{end}")
            position = end - 1 if strand == "-" else start - 1
            gene = _attribute(fields[8], ("gene_name", "Name", "gene_id", "ID")) or f"{chrom}:{position}"
            by_chrom.setdefault(chrom, []).append(TSS(chrom, position, strand, gene))
    if not by_chrom:
        raise ValueError(f"{path}: no {feature!r} records found")
    for sites in by_chrom.values():
        sites.sort(key=lambda t: t.position)
    return by_chrom


def annotate_nearest_tss(elements: Iterable[Element], tss: dict[str, list[TSS]]) -> None:
    """Record the nearest TSS of each element in ``element.annotations``.

    ``tss_distance`` is 0 when the TSS lies inside the element; otherwise it is
    the distance from the nearer element edge, negative when the element is
    upstream of the TSS with respect to the gene's strand.
    """
    positions = {chrom: [t.position for t in sites] for chrom, sites in tss.items()}
    for element in elements:
        sites = tss.get(element.chrom)
        if not sites:
            continue
        i = bisect_left(positions[element.chrom], element.start)
        best: tuple[int, TSS] | None = None
        for candidate in sites[max(0, i - 1) : i + 1]:
            if element.start <= candidate.position < element.end:
                offset = 0
            elif candidate.position < element.start:
                offset = element.start - candidate.position  # element lies to the right of the TSS
            else:
                offset = candidate.position - (element.end - 1)
                offset = -offset  # element lies to the left of the TSS
            if best is None or abs(offset) < abs(best[0]):
                best = (offset, candidate)
        assert best is not None
        offset, site = best
        element.annotations["nearest_gene"] = site.gene
        element.annotations["tss_distance"] = -offset if site.strand == "-" else offset
