"""k-mer composition encoders.

They need no model weights and are strand-symmetric by construction. Every
foundation-model probe in BRIDGE-LM is reported against them, because sequence
composition alone explains much of what frozen genomic models achieve on
regulatory classification tasks.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from ..sequence import encode_bases
from .base import DenseEncoder, WindowEncoder


class _KmerSpectrum:
    """Canonical k-mer counting shared by the window and dense encoders."""

    def __init__(self, k: int) -> None:
        if not isinstance(k, int) or not 1 <= k <= 8:
            raise ValueError("k must be an integer between 1 and 8")
        self.k = k
        self.powers = 4 ** np.arange(k - 1, -1, -1, dtype=np.int64)
        idx = np.arange(4**k, dtype=np.int64)
        digits = (idx[:, None] // self.powers) % 4
        rc_idx = ((3 - digits[:, ::-1]) * self.powers).sum(axis=1)
        uniq, self.feature_of = np.unique(np.minimum(idx, rc_idx), return_inverse=True)
        self.dim = int(len(uniq))

    def features_per_position(self, sequence: str) -> np.ndarray:
        """Feature index of the k-mer starting at each position (``-1`` if it contains ``N``)."""
        codes = encode_bases(sequence).astype(np.int64)
        n = len(codes) - self.k + 1
        if n <= 0:
            return np.zeros(0, dtype=np.int64)
        index = np.zeros(n, dtype=np.int64)
        for j in range(self.k):
            index += codes[j : j + n] * self.powers[j]
        ambiguous = np.convolve(codes == 4, np.ones(self.k, dtype=np.int64), mode="valid") > 0
        features = np.where(ambiguous, 0, index)
        features = self.feature_of[features]
        features[ambiguous] = -1
        return features

    def frequencies(self, features: np.ndarray) -> np.ndarray:
        """Normalised canonical k-mer frequencies from per-position feature indices."""
        features = features[features >= 0]
        if not features.size:
            return np.zeros(self.dim, dtype=np.float32)
        counts = np.bincount(features, minlength=self.dim)
        return (counts / counts.sum()).astype(np.float32)


class KmerEncoder(WindowEncoder):
    """Canonical k-mer frequency spectrum of each window."""

    name = "kmer"
    strand_invariant = True

    def __init__(self, k: int = 6) -> None:
        self._spectrum = _KmerSpectrum(k)

    @property
    def dim(self) -> int:
        return self._spectrum.dim

    def options(self) -> dict[str, Any]:
        return {"k": self._spectrum.k}

    def _embed(self, sequences: list[str]) -> np.ndarray:
        out = np.zeros((len(sequences), self.dim), dtype=np.float32)
        for row, seq in enumerate(sequences):
            out[row] = self._spectrum.frequencies(self._spectrum.features_per_position(seq))
        return out


class KmerBinEncoder(DenseEncoder):
    """Canonical k-mer spectrum of each bin plus ``context`` bp on either side.

    The composition-only counterpart of a long-context dense encoder: it sees
    the same bins but none of the distal sequence.
    """

    name = "kmer-bins"
    strand_invariant = True

    def __init__(self, k: int = 6, bin_size: int = 128, context: int = 64, core_length: int = 32768) -> None:
        self._spectrum = _KmerSpectrum(k)
        if not all(isinstance(value, int) for value in (bin_size, context, core_length)):
            raise ValueError("bin_size, context and core_length must be integers")
        if context < 0:
            raise ValueError("context must be non-negative")
        if bin_size + 2 * context < k:
            raise ValueError("bin_size + 2 * context must be at least k")
        self.bin_size = bin_size
        self.context = context
        self.core_length = core_length
        self.input_length = core_length + 2 * context
        self._check_geometry()

    @property
    def dim(self) -> int:
        return self._spectrum.dim

    def options(self) -> dict[str, Any]:
        return {
            "k": self._spectrum.k,
            "bin_size": self.bin_size,
            "context": self.context,
            "core_length": self.core_length,
        }

    def _embed_chunks(self, chunks: list[str]) -> np.ndarray:
        k = self._spectrum.k
        span = self.bin_size + 2 * self.context
        out = np.zeros((len(chunks), self.n_bins, self.dim), dtype=np.float32)
        for row, chunk in enumerate(chunks):
            features = self._spectrum.features_per_position(chunk)
            for b in range(self.n_bins):
                start = b * self.bin_size
                out[row, b] = self._spectrum.frequencies(features[start : start + span - k + 1])
        return out
