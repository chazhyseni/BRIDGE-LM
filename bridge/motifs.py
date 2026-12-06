"""Position weight matrix scanning for descriptive annotation of called elements.

Motif hits never enter a detector's score; they are reported alongside it.
Matrices are read from MEME or JASPAR files (for example the JASPAR CORE
collection), converted to log-odds against a background, and thresholded at a
p-value computed from the matrix's score distribution.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

import numpy as np

from .sequence import _open_text, encode_bases

UNIFORM = (0.25, 0.25, 0.25, 0.25)
_GRANULARITY = 0.01  # log-odds resolution used for p-value computation


@dataclass(frozen=True)
class Motif:
    """A named matrix of per-position base probabilities, shape ``(length, 4)`` in ACGT order."""

    name: str
    probabilities: np.ndarray

    def __len__(self) -> int:
        return self.probabilities.shape[0]

    def log_odds(self, background: Sequence[float] = UNIFORM, pseudocount: float = 0.01) -> np.ndarray:
        """Log2 odds against ``background`` after mixing in ``pseudocount`` of background."""
        bg = np.asarray(background, dtype=float)
        p = (self.probabilities + pseudocount * bg) / (1 + pseudocount)
        return np.log2(p / bg)


@dataclass(frozen=True)
class MotifHit:
    name: str
    start: int
    end: int
    strand: str
    score: float


def _normalise(name: str, rows: list[list[float]], path: Path) -> Motif:
    matrix = np.asarray(rows, dtype=float)
    if matrix.ndim != 2 or matrix.shape[1] != 4 or matrix.shape[0] == 0:
        raise ValueError(f"{path}: motif {name!r} is not an N x 4 matrix")
    if not np.isfinite(matrix).all() or (matrix < 0).any() or (matrix.sum(axis=1) <= 0).any():
        raise ValueError(f"{path}: motif {name!r} has invalid counts")
    return Motif(name, matrix / matrix.sum(axis=1, keepdims=True))


def read_motifs(path: str | Path) -> list[Motif]:
    """Read motifs from a MEME (``letter-probability matrix``) or JASPAR (``>ID NAME`` + ``A [ ... ]``) file."""
    path = Path(path)
    with _open_text(path) as handle:
        lines = [line.strip() for line in handle]
    motifs: list[Motif] = []
    if any(line.startswith("MOTIF") for line in lines):
        name, rows, reading, width = "", [], False, None

        def finish() -> None:
            if width is not None and len(rows) != width:
                raise ValueError(f"{path}: motif {name!r} declares w={width} but has {len(rows)} matrix rows")
            if rows:
                motifs.append(_normalise(name, rows, path))

        for line in lines:
            if line.startswith("MOTIF"):
                finish()
                fields = line.split()
                name = fields[2] if len(fields) > 2 else fields[1] if len(fields) > 1 else ""
                rows, reading, width = [], False, None
            elif line.startswith("letter-probability matrix"):
                declared = re.search(r"\bw=\s*(\d+)", line)
                reading, width = True, int(declared.group(1)) if declared else None
            elif reading and line:
                fields = line.split()
                if len(fields) == 4 and all(re.fullmatch(r"[-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?", f) for f in fields):
                    rows.append([float(f) for f in fields])
                elif width is not None and len(rows) < width:
                    raise ValueError(f"{path}: motif {name!r} has a malformed matrix row: {line!r}")
                else:
                    reading = False
            elif reading and (width is None or len(rows) >= width):
                reading = False
        finish()
    else:
        name, by_base = "", {}
        for line in lines + [">end"]:
            if line.startswith(">"):
                if by_base:
                    if set(by_base) != set("ACGT"):
                        raise ValueError(f"{path}: motif {name!r} must have rows A, C, G and T")
                    motifs.append(_normalise(name, np.array([by_base[b] for b in "ACGT"]).T.tolist(), path))
                fields = line[1:].split()
                name = fields[1] if len(fields) > 1 else fields[0] if fields else ""
                by_base = {}
            elif line:
                match = re.match(r"([ACGT])\s*\[?([^\]]*)\]?", line)
                if not match:
                    raise ValueError(f"{path}: cannot parse JASPAR line {line!r}")
                by_base[match.group(1)] = [float(x) for x in match.group(2).split()]
    if not motifs:
        raise ValueError(f"{path}: no motifs found")
    return motifs


def score_threshold(log_odds: np.ndarray, pvalue: float, background: Sequence[float] = UNIFORM) -> float:
    """Smallest score whose probability of being reached under ``background`` is at most ``pvalue``.

    The score distribution is computed by dynamic programming on scores
    rounded up to a 0.01-bit grid, so the returned threshold is never more
    permissive than requested.
    """
    if not 0 < pvalue < 1:
        raise ValueError("pvalue must be in (0, 1)")
    grid = np.ceil(log_odds / _GRANULARITY).astype(np.int64)
    low = int(grid.min(axis=1).sum())
    high = int(grid.max(axis=1).sum())
    dist = np.zeros(high - low + 1)
    dist[0] = 1.0
    for row in grid:
        row_min = int(row.min())
        new = np.zeros_like(dist)
        for base in range(4):
            step = int(row[base]) - row_min
            new[step:] += dist[: len(dist) - step] * background[base]
        dist = new
    tail = np.cumsum(dist[::-1])[::-1]  # P(score >= value)
    ok = np.flatnonzero(tail <= pvalue)
    if not ok.size:
        return float("inf")
    return float((ok[0] + low) * _GRANULARITY)


def _scores(codes: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    """Log-odds score of ``matrix`` at every position; windows containing ``N`` score ``-inf``."""
    n = len(codes) - matrix.shape[0] + 1
    if n <= 0:
        return np.zeros(0)
    padded = np.column_stack([matrix, np.full(matrix.shape[0], -np.inf)])
    total = np.zeros(n)
    for j in range(matrix.shape[0]):
        total += padded[j, codes[j : j + n]]
    return total


def scan_motifs(sequence: str, motifs: Sequence[Motif], pvalue: float = 1e-4,
                background: Sequence[float] = UNIFORM, offset: int = 0) -> list[MotifHit]:
    """All matches of ``motifs`` on both strands of ``sequence`` at per-position p-value ``pvalue``."""
    codes = encode_bases(sequence).astype(np.int64)
    hits: list[MotifHit] = []
    for motif in motifs:
        # The reverse strand is scanned with the reverse-complemented motif read on the given strand,
        # scored and thresholded against the same background.
        reverse = Motif(motif.name, motif.probabilities[::-1, ::-1])
        for strand, oriented in (("+", motif), ("-", reverse)):
            matrix = oriented.log_odds(background)
            cutoff = score_threshold(matrix, pvalue, background)
            if not np.isfinite(cutoff):
                continue
            scores = _scores(codes, matrix)
            for position in np.flatnonzero(scores >= cutoff):
                hits.append(MotifHit(motif.name, offset + int(position), offset + int(position) + len(motif),
                                     strand, float(scores[position])))
    hits.sort(key=lambda h: (h.start, h.name, h.strand))
    return hits
