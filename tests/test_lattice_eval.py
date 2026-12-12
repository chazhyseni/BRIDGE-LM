"""Scoring of the lattice experiments (scripts/lattice/leval.py): tied scores are one threshold."""

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "lattice"))
import ldistal  # noqa: E402
import leval  # noqa: E402


def lattice(y, block):
    return SimpleNamespace(y={"t": y}, use={"t": np.ones(len(y), dtype=bool)}, block=block, blocks=np.unique(block))


def tied_case(seed, n=400):
    rng = np.random.default_rng(seed)
    y = rng.random(n) < 0.2
    score = np.round(rng.normal(size=n) + y, 1)  # one decimal: many ties, some across labels
    return y, score, rng.integers(0, 8, n)


def test_constant_scores_do_not_depend_on_order():
    for y in (np.array([True, False]), np.array([False, True])):
        scored = leval.Scored(lattice(y, np.array([0, 1])), "t", np.zeros(2))
        assert scored.ap() == pytest.approx(0.5)


@pytest.mark.parametrize("seed", range(5))
def test_ap_matches_threshold_definition(seed):
    y, score, block = tied_case(seed)
    assert leval.Scored(lattice(y, block), "t", score).ap() == pytest.approx(average_precision_score(y, score))


@pytest.mark.parametrize("seed", range(5))
def test_auroc_counts_a_tie_across_labels_as_half(seed):
    y, score, block = tied_case(seed)
    assert leval.Scored(lattice(y, block), "t", score).point()["auroc"] == pytest.approx(roc_auc_score(y, score))


@pytest.mark.parametrize("seed", range(5))
def test_measures_are_invariant_to_the_order_of_tied_tiles(seed):
    y, score, block = tied_case(seed)
    first = leval.Scored(lattice(y, block), "t", score).point()
    order = np.random.default_rng(100 + seed).permutation(len(y))
    second = leval.Scored(lattice(y[order], block[order]), "t", score[order]).point()
    for key in ("ap", "recall_p50", "top1000", "auroc"):
        assert first[key] == pytest.approx(second[key]), key


@pytest.mark.parametrize("seed", range(3))
def test_block_resample_equals_weighted_ap(seed):
    y, score, block = tied_case(seed)
    lat = lattice(y, block)
    counts = np.random.default_rng(seed).integers(0, 4, (6, len(lat.blocks)))
    counts[:, 0] = 1  # keep every resample non-empty
    boot = leval.Scored(lat, "t", score).boot(counts)
    for row, value in zip(counts, boot):
        weight = row[np.searchsorted(lat.blocks, block)]
        assert value == pytest.approx(average_precision_score(y, score, sample_weight=weight))


def test_top_precision_splits_a_tie_at_the_cut():
    y = np.array([True, True, False, False, True, False])
    score = np.array([3.0, 2.0, 2.0, 2.0, 2.0, 1.0])
    scored = leval.Scored(lattice(y, np.zeros(6, dtype=int)), "t", score)
    # top 3 = the first tile and two of the four tied ones, half of which are positive
    assert leval.top_precision(scored.ys, scored.ends, k=3) == pytest.approx((1 + 2 * 0.5) / 3)


@pytest.mark.parametrize("seed", range(5))
def test_top_windows_do_not_depend_on_the_order_of_tied_tiles(seed):
    y, score, block = tied_case(seed, n=2000)
    rng = np.random.default_rng(200 + seed)
    n_ctx = np.where(y, rng.integers(2, 9, len(y)), 0)
    other = y | (rng.random(len(y)) < 0.2)  # tiles that another reference labels

    def measures(order):
        lat = SimpleNamespace(
            y={"enh_distal": y[order], "open": other[order]},
            use={"enh_distal": np.ones(len(y), dtype=bool)},
            block=block[order],
            blocks=np.unique(block),
        )
        r = ldistal.reading(lat, "enh_distal", score[order])
        found = [b["found"] for b in ldistal.by_contexts(lat, score[order], n_ctx[order])]
        return [r["top_labelled"], r["top_any"]] + found

    first = measures(np.arange(len(y)))
    assert len(first) == 5 and 0 < first[0] < first[1] < 1
    assert measures(rng.permutation(len(y))) == pytest.approx(first)


def test_top_windows_split_a_tie_at_the_cut():
    y = np.array([True, True, False, False])
    lat = SimpleNamespace(y={"t": y}, use={"t": np.ones(4, dtype=bool)}, block=np.zeros(4, int), blocks=np.array([0]))
    share, n = ldistal.top(lat, "t", np.array([3.0, 1.0, 1.0, 1.0]))
    assert n == 2 and share.tolist() == pytest.approx([1, 1 / 3, 1 / 3, 1 / 3])
    assert ldistal.reading(lat, "t", np.array([3.0, 1.0, 1.0, 1.0]))["top_labelled"] == pytest.approx((1 + 1 / 3) / 2)
