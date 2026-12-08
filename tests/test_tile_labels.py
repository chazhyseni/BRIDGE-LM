"""Interval arithmetic behind the tile labels (scripts/lattice/tilelab.py), against per-base counting."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "lattice"))
import tilelab as T  # noqa: E402

LENGTH = 5000


def random_intervals(rng, n):
    starts = rng.integers(0, LENGTH - 10, n)
    return [(int(s), int(min(LENGTH, s + rng.integers(1, 400)))) for s in starts]


def depth(samples):
    out = np.zeros(LENGTH, dtype=int)
    for intervals in samples:
        mask = np.zeros(LENGTH, dtype=bool)
        for s, e in intervals:
            mask[s:e] = True
        out += mask
    return out


@pytest.mark.parametrize("seed", range(5))
def test_cover_and_support_match_base_counts(seed):
    rng = np.random.default_rng(seed)
    samples = [random_intervals(rng, int(rng.integers(0, 12))) for _ in range(4)]
    starts = np.arange(0, LENGTH, T.TILE)
    per_base = depth(samples)
    for k in (1, 2, 3):
        spans = T.at_least([T.merged(x) for x in samples], k)
        expected = (per_base >= k).reshape(-1, T.TILE).sum(1)
        assert (T.cover(spans, starts, starts + T.TILE) == expected).all(), k


def test_touching_intervals_of_two_samples_count_once_each():
    spans = T.at_least([T.merged([(0, 100)]), T.merged([(100, 200)])], 1)
    assert list(zip(*spans)) == [(0, 200)]
    assert not len(T.at_least([T.merged([(0, 100)]), T.merged([(100, 200)])], 2)[0])


def test_gap_is_zero_inside_and_counts_from_the_tile_edge():
    points = np.array([120, 1400])
    starts = np.array([0, 500, 1000, 1500])
    assert list(T.gap(points, starts, starts + T.TILE)) == [0, 380, 0, 100]
    assert (T.gap(None, starts, starts + T.TILE) == 10**9).all()


def test_labels_apply_the_protocol_rules():
    class FakeGenome:
        lengths = {"c": 3000}

    src = T.Source(
        "x",
        FakeGenome(),
        ["c"],
        tss={"c": np.array([700])},
        annot={"c": np.array([2900])},
        open=[{"c": [(0, 300), (1000, 1100)]}, {"c": [(40, 400)]}],
        open_support=2,
        exclude={"c": [(2500, 3000)]},
    )
    lab = T.labels(src, "c")
    assert list(lab["tss"][0]) == [False, True, False, False, False, False]
    assert list(lab["tss"][1]) == [False, True, True, True, True, True]  # 201 bp away: left out; 300 bp: scored
    assert list(lab["open"][0]) == [True, False, False, False, False, False]  # 260 bp open in both samples
    assert list(lab["open"][1]) == [True, True, False, True, True, True]  # one sample only: left out
    assert list(lab["distal"]) == [False, False, False, False, False, False]
    assert list(lab["free"]) == [True, True, True, True, True, False]
