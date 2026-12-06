"""Genomic intervals (0-based, half-open, as in BED) and BED I/O."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

from .sequence import _open_text


@dataclass(frozen=True)
class Interval:
    """A 0-based half-open interval ``[start, end)`` on ``chrom``."""

    chrom: str
    start: int
    end: int
    name: str = "."
    score: float = 0.0
    strand: str = "."

    def __post_init__(self) -> None:
        if self.start < 0 or self.end <= self.start:
            raise ValueError(f"invalid interval {self.chrom}:{self.start}-{self.end}")

    def __len__(self) -> int:
        return self.end - self.start

    def overlap(self, other: Interval) -> int:
        """Number of shared bases (0 if on different chromosomes)."""
        if self.chrom != other.chrom:
            return 0
        return max(0, min(self.end, other.end) - max(self.start, other.start))


def by_chromosome(intervals: Iterable[Interval]) -> dict[str, list[Interval]]:
    """Group intervals by chromosome, each list sorted by ``(start, end)``."""
    grouped: dict[str, list[Interval]] = defaultdict(list)
    for iv in intervals:
        grouped[iv.chrom].append(iv)
    for ivs in grouped.values():
        ivs.sort(key=lambda iv: (iv.start, iv.end))
    return dict(grouped)


def merge_spans(spans: Sequence[tuple[int, int]], gap: int = 0) -> list[tuple[int, int]]:
    """Merge ``(start, end)`` spans that overlap or lie within ``gap`` bases."""
    merged: list[tuple[int, int]] = []
    for start, end in sorted(spans):
        if merged and start <= merged[-1][1] + gap:
            if end > merged[-1][1]:
                merged[-1] = (merged[-1][0], end)
        else:
            merged.append((start, end))
    return merged


def covered_bases(intervals: Iterable[Interval]) -> int:
    """Total number of distinct bases covered by ``intervals``."""
    total = 0
    for ivs in by_chromosome(intervals).values():
        total += sum(e - s for s, e in merge_spans([(iv.start, iv.end) for iv in ivs]))
    return total


def read_bed(path: str | Path) -> list[Interval]:
    """Read a BED file (3+ columns). Header, comment and blank lines are skipped."""
    intervals: list[Interval] = []
    with _open_text(path) as handle:
        for lineno, line in enumerate(handle, 1):
            line = line.rstrip("\n")
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t") if "\t" in line else line.split()
            try:
                chrom, start, end = fields[0], int(fields[1]), int(fields[2])
                score = 0.0
                if len(fields) > 4 and fields[4] not in (".", ""):
                    score = float(fields[4])
                intervals.append(
                    Interval(
                        chrom,
                        start,
                        end,
                        name=fields[3] if len(fields) > 3 else ".",
                        score=score,
                        strand=fields[5] if len(fields) > 5 else ".",
                    )
                )
            except (IndexError, ValueError) as exc:
                raise ValueError(f"{path}:{lineno}: malformed BED line: {exc}") from exc
    return intervals


def write_bed(path: str | Path, intervals: Iterable[Interval]) -> None:
    """Write intervals as BED6."""
    with _open_text(path, "wt") as handle:
        for iv in intervals:
            handle.write(f"{iv.chrom}\t{iv.start}\t{iv.end}\t{iv.name}\t{iv.score:g}\t{iv.strand}\n")
