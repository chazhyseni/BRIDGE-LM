"""Encoder interfaces.

An encoder is a frozen feature extractor. Two interfaces exist because modern
genomic models are used in two different ways:

* :class:`WindowEncoder` maps each short DNA window to one pooled vector. A
  genome is scanned with overlapping windows.
* :class:`DenseEncoder` reads one long chunk and returns one vector per
  fixed-size bin of its central region, so every bin is embedded with tens to
  hundreds of kilobases of flanking context in a single forward pass.
"""

from __future__ import annotations

import hashlib
import json
import os
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from ..sequence import reverse_complement


class Encoder(ABC):
    """Common behaviour of all encoders."""

    #: Registry name; set by :func:`bridge.encoders.build_encoder`.
    name: str = ""
    #: ``"window"`` or ``"dense"``.
    mode: str = ""
    #: Average the embeddings of each sequence and of its reverse complement.
    rc_average: bool = False
    #: The embedding is identical for a sequence and its reverse complement by construction.
    strand_invariant: bool = False

    @property
    @abstractmethod
    def dim(self) -> int:
        """Embedding dimensionality."""

    def options(self) -> dict[str, Any]:
        """Non-default construction options to record in :meth:`spec`."""
        return {}

    def spec(self) -> dict[str, Any]:
        """JSON-serialisable description sufficient to rebuild the encoder."""
        return {"encoder": self.name, "rc_average": self.rc_average, **self.options()}

    def fingerprint(self) -> str:
        """Stable identifier of the encoder configuration."""
        return hashlib.sha256(json.dumps(self.spec(), sort_keys=True).encode()).hexdigest()[:16]


class WindowEncoder(Encoder):
    """Maps each sequence to a single pooled ``float32`` vector."""

    mode = "window"
    #: Longest sequence (bp) the encoder accepts, or ``None`` if unbounded.
    max_length: int | None = None
    #: The embedding of a window depends on the sequence around it; such an encoder embeds with :meth:`embed_at` only.
    needs_context: bool = False
    #: The embedding depends on the sequence alone, so it may be cached on disk by sequence.
    cacheable: bool = True
    #: Bases on each side of a window that the encoder reads with it. :meth:`embed` takes sequences that already
    #: include them; :meth:`embed_at` adds them from the sequence the window lies in.
    flank: int = 0

    @abstractmethod
    def _embed(self, sequences: list[str]) -> np.ndarray:
        """Embed normalised sequences (given strand only)."""

    def embed(self, sequences: Sequence[str]) -> np.ndarray:
        """Return an ``(n, dim)`` float32 array for normalised sequences."""
        seqs = list(sequences)
        if not seqs:
            return np.zeros((0, self.dim), dtype=np.float32)
        if any(not s for s in seqs):
            raise ValueError("cannot embed an empty sequence")
        if self.max_length is not None and max(map(len, seqs)) > self.max_length:
            raise ValueError(
                f"sequence of {max(map(len, seqs))} bp exceeds the {self.name} limit of {self.max_length} bp"
            )
        out = np.asarray(self._embed(seqs), dtype=np.float32)
        if self.rc_average:
            out = 0.5 * (out + np.asarray(self._embed([reverse_complement(s) for s in seqs]), dtype=np.float32))
        return np.ascontiguousarray(out, dtype=np.float32)

    def embed_at(self, sequence: str, starts: Sequence[int], window: int) -> np.ndarray:
        """Embed the ``window`` bp windows of ``sequence`` that begin at ``starts``, each with its flanks."""
        flank = self.flank  # a flank is cut short where the sequence ends
        return self.embed([sequence[max(0, start - flank) : start + window + flank] for start in starts])


class DenseEncoder(Encoder):
    """Maps a long chunk to one vector per bin of its central ``core_length``.

    A chunk is exactly ``input_length`` bp. The returned bins tile the central
    ``core_length`` bp; the remaining ``(input_length - core_length) / 2`` bp
    on each side are context only.
    """

    mode = "dense"
    input_length: int = 0
    core_length: int = 0
    bin_size: int = 0

    @property
    def flank(self) -> int:
        """Context (bp) on each side of the core."""
        return (self.input_length - self.core_length) // 2

    @property
    def n_bins(self) -> int:
        return self.core_length // self.bin_size

    def chunk(self, sequence: str, core_start: int) -> str:
        """The input whose core begins at ``core_start`` of ``sequence``, ``N``-padded past its ends."""
        lo, hi = core_start - self.flank, core_start - self.flank + self.input_length
        return "N" * max(0, -lo) + sequence[max(lo, 0) : min(hi, len(sequence))] + "N" * max(0, hi - len(sequence))

    def _check_geometry(self) -> None:
        if not (0 < self.bin_size <= self.core_length <= self.input_length):
            raise ValueError("dense encoder geometry requires 0 < bin_size <= core_length <= input_length")
        if self.core_length % self.bin_size or (self.input_length - self.core_length) % 2:
            raise ValueError("core_length must be a multiple of bin_size and flanks must be symmetric")

    @abstractmethod
    def _embed_chunks(self, chunks: list[str]) -> np.ndarray:
        """Embed chunks of exactly ``input_length`` bp (given strand only)."""

    def embed_chunks(self, chunks: Sequence[str]) -> np.ndarray:
        """Return an ``(n, n_bins, dim)`` float32 array, bins in forward-strand order."""
        seqs = list(chunks)
        if not seqs:
            return np.zeros((0, self.n_bins, self.dim), dtype=np.float32)
        if any(len(s) != self.input_length for s in seqs):
            raise ValueError(f"{self.name} chunks must be exactly {self.input_length} bp")
        out = np.asarray(self._embed_chunks(seqs), dtype=np.float32)
        if self.rc_average:
            rc = np.asarray(self._embed_chunks([reverse_complement(s) for s in seqs]), dtype=np.float32)
            out = 0.5 * (out + rc[:, ::-1])
        if out.shape != (len(seqs), self.n_bins, self.dim):
            raise RuntimeError(f"{self.name} returned embeddings of shape {out.shape}")
        return np.ascontiguousarray(out, dtype=np.float32)


def batches_by_budget(lengths: Sequence[int], budget: int) -> list[list[int]]:
    """Group indices, sorted by length, so that ``n_items * max_length <= budget``."""
    order = sorted(range(len(lengths)), key=lengths.__getitem__)
    batches: list[list[int]] = []
    current: list[int] = []
    for i in order:
        if current and (len(current) + 1) * lengths[i] > budget:
            batches.append(current)
            current = []
        current.append(i)
    if current:
        batches.append(current)
    return batches


def batches_by_equal_length(lengths: Sequence[int], budget: int) -> list[list[int]]:
    """Group indices of identical length so that ``n_items * length <= budget``."""
    groups: dict[int, list[int]] = {}
    for i, length in enumerate(lengths):
        groups.setdefault(length, []).append(i)
    batches: list[list[int]] = []
    for length, indices in groups.items():
        step = max(1, budget // max(length, 1))
        batches.extend(indices[lo : lo + step] for lo in range(0, len(indices), step))
    return batches


_EDGE = 4 << 20


def checkpoint_identity(path: str | Path) -> str:
    """Identifier of a local checkpoint file or directory.

    A SHA-256 over the relative name and size of every file and the first and last 4 MiB of each: enough to tell
    one set of weights from another without reading tens of gigabytes on every load.
    """
    root = Path(path)
    files = [root] if root.is_file() else sorted(p for p in root.rglob("*") if p.is_file())
    if not files:
        raise FileNotFoundError(f"{path}: no checkpoint file")
    digest = hashlib.sha256()
    for file in files:
        size = file.stat().st_size
        name = file.relative_to(root).as_posix() if file != root else ""  # a single file may be renamed
        digest.update(f"{name}\0{size}\0".encode())
        with open(file, "rb") as handle:
            digest.update(handle.read(_EDGE))
            if size > 2 * _EDGE:
                handle.seek(size - _EDGE)
                digest.update(handle.read(_EDGE))
    return digest.hexdigest()[:32]


def local_checkpoint(path: str, expected: str | None, variable: str) -> tuple[str, str]:
    """The local checkpoint to load and its identifier.

    A detector records the path and identifier of the weights it was trained on. On another machine the
    environment variable ``variable`` names where the same weights are; weights with another identifier are
    refused, because a probe is only valid on the embeddings of the weights it was fitted on.
    """
    chosen = os.environ.get(variable) or path
    if not Path(chosen).exists():
        raise FileNotFoundError(f"checkpoint {chosen} does not exist; set {variable} to where these weights are")
    found = checkpoint_identity(chosen)
    if expected is not None and found != expected:
        raise ValueError(f"{chosen} is not the checkpoint this detector was trained on ({found} != {expected})")
    return chosen, found

