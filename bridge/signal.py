"""Quantitative genome tracks (bigWig or bedGraph) as regression targets.

Positions without a value count as zero, which is how coverage tracks are
normally interpreted.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .sequence import _open_text


def _log1p(values):
    values = np.asarray(values, dtype=np.float64)
    if np.any(values < 0):
        raise ValueError("the log1p transform needs a non-negative signal, but this track has negative values; "
                         "use the asinh transform or none")
    return np.log1p(values)


TRANSFORMS = {
    "none": lambda values: values,
    "log1p": _log1p,
    "asinh": np.arcsinh,
}


class SignalTrack:
    """Mean signal over arbitrary intervals of one track."""

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        if not self.path.is_file():
            raise FileNotFoundError(f"signal track not found: {path}")
        self._bigwig = None
        self._runs: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        if self.path.suffix.lower() in (".bw", ".bigwig"):
            try:
                import pyBigWig
            except ImportError:
                raise ImportError("reading bigWig files needs the 'signal' extra: pip install 'bridge-lm[signal]'") \
                    from None
            self._bigwig = pyBigWig.open(str(self.path))
            if self._bigwig is None or not self._bigwig.isBigWig():
                raise ValueError(f"{path}: not a bigWig file")
            self.lengths = dict(self._bigwig.chroms())
        else:
            self._read_bedgraph()

    def _read_bedgraph(self) -> None:
        rows: dict[str, list[tuple[int, int, float]]] = {}
        with _open_text(self.path) as handle:
            for lineno, line in enumerate(handle, 1):
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                fields = line.split()
                try:
                    start, end, value = int(fields[1]), int(fields[2]), float(fields[3])
                except (IndexError, ValueError):
                    raise ValueError(f"{self.path}:{lineno}: expected 'chrom start end value'") from None
                if start < 0 or end <= start or not np.isfinite(value):
                    raise ValueError(f"{self.path}:{lineno}: invalid interval or value")
                rows.setdefault(fields[0], []).append((start, end, value))
        if not rows:
            raise ValueError(f"{self.path}: no bedGraph records")
        for chrom, records in rows.items():
            records.sort()
            starts = np.array([r[0] for r in records], dtype=np.int64)
            ends = np.array([r[1] for r in records], dtype=np.int64)
            if np.any(starts[1:] < ends[:-1]):
                raise ValueError(f"{self.path}: overlapping bedGraph intervals on {chrom}")
            # Integral of the signal up to the end of each interval.
            area = np.concatenate([[0.0], np.cumsum((ends - starts) * np.array([r[2] for r in records]))])
            self._runs[chrom] = (starts, ends, area)
        self.lengths = {chrom: int(ends[-1]) for chrom, (_, ends, _) in self._runs.items()}

    def _integral(self, chrom: str, positions: np.ndarray) -> np.ndarray:
        """Integral of the signal over ``[0, position)`` for each position."""
        starts, ends, area = self._runs[chrom]
        index = np.searchsorted(starts, positions, side="right") - 1  # last interval starting at or before position
        inside = np.clip(positions - starts[np.maximum(index, 0)], 0, (ends - starts)[np.maximum(index, 0)])
        density = np.diff(area)[np.maximum(index, 0)] / (ends - starts)[np.maximum(index, 0)]
        return np.where(index >= 0, area[np.maximum(index, 0)] + inside * density, 0.0)

    def bin_means(self, chrom: str, start: int, n_bins: int, bin_size: int) -> np.ndarray:
        """Mean signal of ``n_bins`` consecutive bins starting at ``start`` (may run past either chromosome end)."""
        edges = start + np.arange(n_bins + 1, dtype=np.int64) * bin_size
        if self._bigwig is None:
            if chrom not in self._runs:
                return np.zeros(n_bins)
            return np.diff(self._integral(chrom, np.maximum(edges, 0))) / bin_size
        if chrom not in self.lengths:
            return np.zeros(n_bins)
        values = np.zeros(n_bins * bin_size)
        lo, hi = max(start, 0), min(int(edges[-1]), self.lengths[chrom])
        if hi > lo:
            found = np.atleast_1d(np.nan_to_num(self._bigwig.values(chrom, lo, hi, numpy=True), nan=0.0))
            if len(found) == hi - lo:  # a track without any interval returns nothing: all positions stay zero
                values[lo - start : hi - start] = found
        return values.reshape(n_bins, bin_size).mean(axis=1)

    def mean(self, chrom: str, start: int, end: int) -> float:
        return float(self.bin_means(chrom, start, 1, end - start)[0])

    def close(self) -> None:
        if self._bigwig is not None:
            self._bigwig.close()
