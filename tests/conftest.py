from __future__ import annotations

import numpy as np
import pytest

from bridge.encoders.base import DenseEncoder, WindowEncoder
from bridge.probe import Probe


class GCEncoder(WindowEncoder):
    """Two-dimensional embedding: (GC fraction, 1). Deterministic and trivially interpretable."""

    name = "gc"

    @property
    def dim(self) -> int:
        return 2

    def _embed(self, sequences):
        return np.array([[(s.count("G") + s.count("C")) / len(s), 1.0] for s in sequences], dtype=np.float32)


class GCBinEncoder(DenseEncoder):
    """Per-bin GC fraction with context flanks that do not influence the output."""

    name = "gc-bins"
    input_length, core_length, bin_size = 96, 64, 8

    @property
    def dim(self) -> int:
        return 2

    def _embed_chunks(self, chunks):
        out = np.zeros((len(chunks), self.n_bins, 2), dtype=np.float32)
        for row, chunk in enumerate(chunks):
            core = chunk[self.flank : self.flank + self.core_length]
            for b in range(self.n_bins):
                piece = core[b * self.bin_size : (b + 1) * self.bin_size]
                out[row, b] = [(piece.count("G") + piece.count("C")) / self.bin_size, 1.0]
        return out


def gc_probe(window=None, mode="window"):
    """Probe whose positive probability is sigmoid(20 * (gc - 0.5))."""
    meta = {"mode": mode}
    if window:
        meta["window"] = window
    return Probe(
        classes=["background", "element"],
        mean=np.zeros(2),
        scale=np.ones(2),
        coef=np.array([[20.0, 0.0]]),
        intercept=np.array([-10.0]),
        thresholds={"element": {"call": 0.9, "screen": 0.5}},
        meta=meta,
    )


@pytest.fixture
def rng():
    return np.random.default_rng(0)
