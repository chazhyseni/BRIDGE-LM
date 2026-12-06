"""A window encoder joined with the genomic context read by a dense encoder."""

from __future__ import annotations

from collections import defaultdict
from typing import Any, Callable, Sequence

import numpy as np

from .base import DenseEncoder, Encoder, WindowEncoder


class ContextEncoder(WindowEncoder):
    """The embedding of a window by a window encoder, followed by the mean of the bins of a dense encoder over it.

    The window encoder reads the window alone; the dense encoder reads it
    where it lies, with the flanks of its chunk. The two vectors are
    concatenated. Windows therefore have to be embedded in place, with
    :meth:`embed_at`; :meth:`embed` has no context to give and refuses.
    """

    needs_context = True

    def __init__(self, window: WindowEncoder, dense: DenseEncoder) -> None:
        if window.needs_context:
            raise ValueError("the window part of a combined encoder must be a plain window encoder")
        self.window, self.dense = window, dense
        self.name = f"{window.name}+{dense.name}"
        self.max_length = window.max_length
        self._sequence: str | None = None
        self._prefix: dict[int, np.ndarray] = {}

    @property
    def dim(self) -> int:
        return self.window.dim + self.dense.dim

    def spec(self) -> dict[str, Any]:
        return {"encoder": self.name, "parts": [self.window.spec(), self.dense.spec()]}

    def _embed(self, sequences: list[str]) -> np.ndarray:
        raise ValueError(f"{self.name} reads each window inside its chromosome: it scores genomes with "
                         "`bridge scan` and cannot embed sequences on their own")

    def embed(self, sequences: Sequence[str]) -> np.ndarray:
        return self._embed(list(sequences))

    def _core(self, sequence: str, index: int) -> np.ndarray:
        """Prefix sums over the bins of core ``index`` of ``sequence`` (``n_bins + 1`` rows); two cores are kept."""
        if self._sequence is not sequence:
            self._sequence, self._prefix = sequence, {}
        if index not in self._prefix:
            if len(self._prefix) > 1:
                del self._prefix[next(iter(self._prefix))]
            bins = self.dense.embed_chunks([self.dense.chunk(sequence, index * self.dense.core_length)])[0]
            self._prefix[index] = np.concatenate([np.zeros((1, self.dense.dim)), np.cumsum(bins, axis=0, dtype=float)])
        return self._prefix[index]

    def context(self, sequence: str, starts: Sequence[int], window: int) -> np.ndarray:
        """Mean of the dense bins that overlap each window."""
        dense = self.dense
        if window > dense.core_length:
            raise ValueError(f"windows of {window} bp exceed the {dense.core_length} bp core of {dense.name}")
        starts = np.asarray(starts, dtype=np.int64)
        lo, hi = starts // dense.bin_size, -(-(starts + window) // dense.bin_size)
        core = lo // dense.n_bins
        out = np.zeros((len(starts), dense.dim), dtype=np.float32)
        for index in np.unique(core).tolist():
            rows = np.flatnonzero(core == index)
            a, b = lo[rows] - index * dense.n_bins, hi[rows] - index * dense.n_bins
            prefix = self._core(sequence, index)
            total = prefix[np.minimum(b, dense.n_bins)] - prefix[a]
            over = b > dense.n_bins  # the window runs into the next core
            if over.any():
                total[over] += self._core(sequence, index + 1)[b[over] - dense.n_bins]
            out[rows] = total / (b - a)[:, None]
        return out

    def embed_at(self, sequence: str, starts: Sequence[int], window: int) -> np.ndarray:
        own = self.window.embed_at(sequence, starts, window)
        return np.ascontiguousarray(np.hstack([own, self.context(sequence, starts, window)]), dtype=np.float32)


class InPlace(WindowEncoder):
    """Window vectors that were computed where the windows lie, served by sequence.

    The window trainers embed sequences; an encoder that needs more than the
    sequence (genomic context, or one pass over a region) embeds the windows
    of a table beforehand and is trained through this stand-in, which
    describes itself as the encoder it stands for.
    """

    cacheable = False  # the vectors belong to positions, which the sequences alone do not identify

    def __init__(self, encoder: Encoder, vectors: dict[str, np.ndarray]) -> None:
        self.encoder, self.vectors, self.name = encoder, vectors, encoder.name

    @property
    def dim(self) -> int:
        return self.encoder.dim

    def spec(self) -> dict[str, Any]:
        return self.encoder.spec()

    def _embed(self, sequences: list[str]) -> np.ndarray:
        missing = [sequence for sequence in sequences if sequence not in self.vectors]
        if missing:
            raise ValueError(f"{len(missing)} window(s) were not embedded in place for {self.name}")
        return np.stack([self.vectors[sequence] for sequence in sequences])


def embed_in_place(encoder: WindowEncoder, names: Sequence[str], sequences: Sequence[str],
                   chromosome: Callable[[str], str]) -> InPlace:
    """Embed windows named ``CHROM:START-END`` where they lie; ``chromosome(name)`` returns a whole sequence."""
    placed: dict[tuple[str, int], list[tuple[int, int]]] = defaultdict(list)
    for row, name in enumerate(names):
        chrom, _, span = name.rpartition(":")
        start, _, end = span.partition("-")
        if not (chrom and start.isdigit() and end.isdigit() and int(start) < int(end)):
            raise ValueError(f"window {name!r} has no position CHROM:START-END")
        placed[chrom, int(end) - int(start)].append((int(start), row))
    vectors: dict[str, np.ndarray] = {}
    for (chrom, length), windows in sorted(placed.items()):
        whole = chromosome(chrom)
        windows.sort()
        for start, row in windows:
            if start + length > len(whole) or whole[start : start + length] != sequences[row]:
                raise ValueError(f"window {names[row]} is not the sequence at that position of the genome")
        for lo in range(0, len(windows), 1024):
            batch = windows[lo : lo + 1024]
            embedded = encoder.embed_at(whole, [start for start, _ in batch], length)
            vectors.update((sequences[row], vector) for (_, row), vector in zip(batch, embedded))
    return InPlace(encoder, vectors)
