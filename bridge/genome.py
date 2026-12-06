"""Indexed genome access and construction of labelled training material from
a genome plus BED annotations."""

from __future__ import annotations

from bisect import bisect_left
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

from .intervals import Interval, by_chromosome, merge_spans
from .sequence import gc_fraction, n_fraction, normalize, soft_masked


class Genome:
    """Random access to an indexed FASTA file (``.fai`` is created if missing)."""

    def __init__(self, path: str | Path) -> None:
        import pyfaidx

        self.path = Path(path)
        if not self.path.is_file():
            raise FileNotFoundError(f"genome FASTA not found: {path}")
        try:
            self._fasta = pyfaidx.Fasta(str(path), as_raw=True)  # case is kept: lower-case marks masked repeats
        except (pyfaidx.FastaIndexingError, pyfaidx.IndexNotFoundError, pyfaidx.FastaNotFoundError) as exc:
            raise ValueError(f"{path}: cannot index FASTA ({exc})") from exc
        self.lengths: dict[str, int] = {name: len(self._fasta[name]) for name in self._fasta.keys()}

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """Sequence of ``[start, end)``; positions outside the chromosome are ``N``."""
        if chrom not in self.lengths:
            raise KeyError(f"chromosome {chrom!r} is not in {self.path}")
        if end <= start:
            raise ValueError("end must be greater than start")
        length = self.lengths[chrom]
        lo, hi = min(max(start, 0), length), min(max(end, 0), length)
        body = normalize(self._fasta[chrom][lo:hi]) if hi > lo else ""
        left = max(0, min(end, 0) - start)
        right = max(0, end - max(start, length))
        return "N" * left + body + "N" * right

    def soft_masked(self, chrom: str, start: int, end: int) -> np.ndarray:
        """Which bases of ``[start, end)`` are lower-case (soft-masked) in the FASTA; none outside the chromosome."""
        length = self.lengths[chrom]
        lo, hi = min(max(start, 0), length), min(max(end, 0), length)
        mask = np.zeros(end - start, dtype=bool)
        if hi > lo:
            mask[lo - start : hi - start] = soft_masked(self._fasta[chrom][lo:hi])
        return mask

    def close(self) -> None:
        self._fasta.close()


def spans_by_chromosome(intervals: Iterable[Interval], flank: int = 0) -> dict[str, list[tuple[int, int]]]:
    """Merged ``(start, end)`` spans per chromosome, each widened by ``flank``."""
    return {
        chrom: merge_spans([(max(0, iv.start - flank), iv.end + flank) for iv in ivs])
        for chrom, ivs in by_chromosome(intervals).items()
    }


def overlaps_any(spans: Sequence[tuple[int, int]], start: int, end: int) -> bool:
    """Whether ``[start, end)`` intersects any of the sorted, merged ``spans``."""
    i = bisect_left(spans, (start, start))
    if i < len(spans) and spans[i][0] < end:
        return True
    return i > 0 and spans[i - 1][1] > start


def coverage_mask(spans: Sequence[tuple[int, int]], start: int, end: int) -> np.ndarray:
    """Boolean per-base mask of ``[start, end)`` covered by sorted, merged ``spans``."""
    mask = np.zeros(end - start, dtype=bool)
    i = max(0, bisect_left(spans, (start, start)) - 1)
    while i < len(spans) and spans[i][0] < end:
        lo, hi = max(spans[i][0], start), min(spans[i][1], end)
        if hi > lo:
            mask[lo - start : hi - start] = True
        i += 1
    return mask


@dataclass
class WindowRow:
    """One labelled training window."""

    sequence: str
    label: str
    group: str
    name: str


def element_windows(genome: Genome, elements: Iterable[Interval], label: str, window: int,
                    max_n_fraction: float = 0.1) -> list[WindowRow]:
    """Fixed-size windows centred on each element's midpoint.

    Windows that extend past a chromosome end or exceed ``max_n_fraction`` are
    dropped rather than padded.
    """
    rows: list[WindowRow] = []
    for iv in elements:
        start = (iv.start + iv.end) // 2 - window // 2
        if iv.chrom not in genome.lengths or start < 0 or start + window > genome.lengths[iv.chrom]:
            continue
        seq = genome.fetch(iv.chrom, start, start + window)
        if n_fraction(seq) <= max_n_fraction:
            rows.append(WindowRow(seq, label, iv.chrom, f"{iv.chrom}:{start}-{start + window}"))
    return rows


def sample_background(genome: Genome, exclude: dict[str, list[tuple[int, int]]], window: int,
                      gc_targets: Sequence[float], ratio: float, rng: np.random.Generator,
                      chromosomes: Sequence[str] | None = None, gc_bin: float = 0.05, max_n_fraction: float = 0.1,
                      max_attempts_factor: int = 400, label: str = "background",
                      match_gc: bool = True) -> tuple[list[WindowRow], int]:
    """Sample background windows whose GC distribution matches ``gc_targets``.

    Candidate windows are drawn uniformly from the genome, rejected if they
    touch an excluded span, and accepted only while their GC bin still has
    quota (``ratio`` times the number of positives in that bin). Without
    ``match_gc`` there is one quota for all windows, so the background is a
    uniform sample of the sequence outside the excluded spans. Returns the
    rows and the number of windows that could not be found.
    """
    chroms = [c for c in (chromosomes or genome.lengths) if genome.lengths.get(c, 0) >= window]
    if not chroms:
        raise ValueError("no chromosome is long enough for the requested window")
    n_bins = int(round(1 / gc_bin)) if match_gc else 1
    targets = np.asarray([g for g in gc_targets if np.isfinite(g)])
    quota = np.rint(np.bincount(np.minimum((targets / gc_bin).astype(int), n_bins - 1), minlength=n_bins) * ratio)
    quota = quota.astype(int)
    wanted = int(quota.sum())
    weights = np.array([genome.lengths[c] - window + 1 for c in chroms], dtype=float)
    weights /= weights.sum()
    rows: list[WindowRow] = []
    attempts = 0
    while quota.sum() > 0 and attempts < max_attempts_factor * max(wanted, 1):
        attempts += 1
        chrom = chroms[int(rng.choice(len(chroms), p=weights))]
        start = int(rng.integers(0, genome.lengths[chrom] - window + 1))
        if overlaps_any(exclude.get(chrom, ()), start, start + window):
            continue
        seq = genome.fetch(chrom, start, start + window)
        if n_fraction(seq) > max_n_fraction:
            continue
        gc_index = min(int(gc_fraction(seq) / gc_bin), n_bins - 1) if match_gc else 0
        if quota[gc_index] == 0:
            continue
        quota[gc_index] -= 1
        rows.append(WindowRow(seq, label, chrom, f"{chrom}:{start}-{start + window}"))
    return rows, int(quota.sum())


def usable_bins(chrom_length: int, core_start: int, n_bins: int, bin_size: int, core_sequence: str,
                max_n_fraction: float = 0.1) -> np.ndarray:
    """Boolean mask of the bins that lie inside the chromosome and are not rich in ``N``."""
    bases = np.frombuffer(core_sequence.encode("ascii"), dtype=np.uint8).reshape(n_bins, bin_size)
    bin_end = core_start + (np.arange(n_bins) + 1) * bin_size
    return ((bases == ord("N")).mean(axis=1) <= max_n_fraction) & (bin_end <= chrom_length) & (bin_end - bin_size >= 0)


def bin_coverage(class_spans: Sequence[Sequence[tuple[int, int]]], core_start: int, n_bins: int,
                 bin_size: int) -> np.ndarray:
    """``(n_bins, n_classes)`` fraction of each bin covered by each class's merged spans."""
    core_length = n_bins * bin_size
    return np.stack([coverage_mask(spans, core_start, core_start + core_length).reshape(n_bins, bin_size).mean(axis=1)
                     for spans in class_spans], axis=1)


def label_bins(chrom_length: int, core_start: int, n_bins: int, bin_size: int,
               class_spans: Sequence[Sequence[tuple[int, int]]], core_sequence: str,
               min_overlap: float = 0.5, max_n_fraction: float = 0.1) -> np.ndarray:
    """Integer label per bin of one dense-encoder core region (mutually exclusive classes).

    ``class_spans[k]`` holds the merged spans of positive class ``k + 1`` on
    this chromosome. A bin is assigned to the class covering at least
    ``min_overlap`` of it (the one covering most, if several do), to
    background (0) if no element touches it, and to ``-1`` (excluded from
    training and evaluation) when it is partially covered, runs past the
    chromosome end or is rich in ``N``.
    """
    fraction = bin_coverage(class_spans, core_start, n_bins, bin_size)
    labels = np.zeros(n_bins, dtype=np.int64)
    best = np.zeros(n_bins)
    for index in range(fraction.shape[1]):
        better = (fraction[:, index] >= min_overlap) & (fraction[:, index] > best)
        labels[better] = index + 1
        best[better] = fraction[better, index]
    labels[(fraction > 0).any(axis=1) & (labels == 0)] = -1
    labels[~usable_bins(chrom_length, core_start, n_bins, bin_size, core_sequence, max_n_fraction)] = -1
    return labels


def label_bins_multilabel(chrom_length: int, core_start: int, n_bins: int, bin_size: int,
                          class_spans: Sequence[Sequence[tuple[int, int]]], core_sequence: str,
                          min_overlap: float = 0.5, max_n_fraction: float = 0.1) -> np.ndarray:
    """``(n_bins, n_labels)`` labels for classes that may overlap.

    Each label is decided on its own: 1 when the class covers at least
    ``min_overlap`` of the bin, 0 when it does not touch the bin and -1
    (ignored for that label) when it covers less. Bins outside the chromosome
    or rich in ``N`` are -1 for every label.
    """
    fraction = bin_coverage(class_spans, core_start, n_bins, bin_size)
    labels = np.where(fraction >= min_overlap, 1, np.where(fraction > 0, -1, 0)).astype(np.int8)
    labels[~usable_bins(chrom_length, core_start, n_bins, bin_size, core_sequence, max_n_fraction)] = -1
    return labels


def pool_bins(embeddings: np.ndarray, width: int) -> np.ndarray:
    """Average each bin with its neighbours: ``width`` bins centred on it, fewer at the ends of the chunk."""
    if width <= 1:
        return embeddings
    n = len(embeddings)
    total = np.concatenate([np.zeros((1, embeddings.shape[1])), np.cumsum(embeddings, axis=0, dtype=np.float64)])
    lo = np.clip(np.arange(n) - (width - 1) // 2, 0, n)
    hi = np.clip(np.arange(n) + width // 2 + 1, 0, n)
    return ((total[hi] - total[lo]) / (hi - lo)[:, None]).astype(np.float32)


def fetch_chunk(genome: Genome, chrom: str, core_start: int, input_length: int, flank: int) -> str:
    """The ``input_length`` bp chunk whose core begins at ``core_start`` (``N``-padded at chromosome ends)."""
    return genome.fetch(chrom, core_start - flank, core_start - flank + input_length)
