from __future__ import annotations

import hashlib
import json

import numpy as np
import pytest

from bridge.intervals import Interval
from bridge.metrics import (
    auprc,
    auroc,
    bootstrap_ci,
    classification_report,
    interval_metrics,
    paired_delta,
    threshold_metrics,
)
from bridge.probe import Probe, fit_probe, select_thresholds


def _blobs(rng, n, centres, dim=5):
    x = np.concatenate([rng.normal(c, 1.0, size=(n, dim)) for c in centres])
    y = np.repeat(np.arange(len(centres)), n)
    return x, y


def test_fit_probe_matches_sklearn_and_round_trips(tmp_path, rng):
    from sklearn.linear_model import LogisticRegression

    x_train, y_train = _blobs(rng, 200, [0.0, 1.5])
    x_val, y_val = _blobs(rng, 100, [0.0, 1.5])
    probe = fit_probe(x_train, y_train, x_val, y_val, ["background", "element"], regularization=(1.0,))
    z = (x_train - x_train.mean(0)) / x_train.std(0)
    reference = LogisticRegression(C=1.0, max_iter=2000).fit(z, y_train)
    expected = reference.predict_proba((x_val - x_train.mean(0)) / x_train.std(0))
    np.testing.assert_allclose(probe.predict_proba(x_val), expected, atol=1e-8)

    probe.meta["encoder"] = {"encoder": "kmer"}
    probe.save(tmp_path / "model")
    loaded = Probe.load(tmp_path / "model")
    np.testing.assert_array_equal(loaded.predict_proba(x_val), probe.predict_proba(x_val))
    assert loaded.classes == probe.classes and loaded.thresholds == probe.thresholds
    assert loaded.meta["encoder"] == {"encoder": "kmer"}
    assert set(p.name for p in (tmp_path / "model").iterdir()) == {"probe.npz", "probe.json"}
    json.loads((tmp_path / "model" / "probe.json").read_text())


def test_multiclass_probe_probabilities(rng):
    x_train, y_train = _blobs(rng, 150, [0.0, 3.0, -3.0])
    x_val, y_val = _blobs(rng, 80, [0.0, 3.0, -3.0])
    probe = fit_probe(x_train, y_train, x_val, y_val, ["background", "enhancer", "promoter"])
    proba = probe.predict_proba(x_val)
    np.testing.assert_allclose(proba.sum(axis=1), 1.0)
    assert (proba.argmax(axis=1) == y_val).mean() > 0.95
    assert set(probe.thresholds) == {"enhancer", "promoter"}
    assert probe.coef.shape == (3, 5)


def test_fit_probe_rejects_bad_input(rng):
    x, y = _blobs(rng, 20, [0.0, 1.0])
    with pytest.raises(ValueError, match="validation split has no examples of: element"):
        fit_probe(x, y, x[:20], y[:20], ["background", "element"])
    bad = x.copy()
    bad[0, 0] = np.nan
    with pytest.raises(ValueError, match="non-finite"):
        fit_probe(bad, y, x, y, ["background", "element"])
    with pytest.raises(ValueError):
        fit_probe(x, y, x, y, ["background"])


def test_probe_load_rejects_missing_or_inconsistent_files(tmp_path, rng):
    with pytest.raises(FileNotFoundError, match="not a BRIDGE-LM probe"):
        Probe.load(tmp_path)
    x, y = _blobs(rng, 30, [0.0, 2.0])
    probe = fit_probe(x, y, x, y, ["background", "element"])
    probe.save(tmp_path)
    np.savez(tmp_path / "probe.npz", mean=probe.mean[:2], scale=probe.scale, coef=probe.coef, intercept=probe.intercept)
    with pytest.raises(ValueError, match="inconsistent"):
        Probe.load(tmp_path)


def test_predict_proba_checks_dimension(rng):
    x, y = _blobs(rng, 30, [0.0, 2.0])
    probe = fit_probe(x, y, x, y, ["background", "element"])
    with pytest.raises(ValueError, match="expected embeddings"):
        probe.predict_proba(x[:, :3])


def test_select_thresholds_are_optimal_by_brute_force(rng):
    truth = rng.random(300) < 0.3
    score = np.round(np.clip(truth * 0.3 + rng.random(300) * 0.7, 0, 1), 2)  # ties included
    chosen = select_thresholds(truth, score, screen_recall=0.9)
    candidates = np.unique(score)
    f1 = [threshold_metrics(truth, score, t)["f1"] for t in candidates]
    assert threshold_metrics(truth, score, chosen["call"])["f1"] == pytest.approx(max(f1))
    recall = lambda t: threshold_metrics(truth, score, t)["recall"]  # noqa: E731
    assert recall(chosen["screen"]) >= 0.9 and chosen["screen"] <= chosen["call"]
    accepted = min(t for t in candidates if t >= chosen["screen"])
    higher = [t for t in candidates if t > accepted]
    assert chosen["screen"] == chosen["call"] or recall(min(higher)) < 0.9
    assert chosen["call"] not in candidates  # placed between validation scores


def test_select_thresholds_with_adjacent_floats_keeps_the_optimum():
    truth = np.array([False, True])
    score = np.array([0.5, np.nextafter(0.5, 1)])
    chosen = select_thresholds(truth, score)
    assert threshold_metrics(truth, score, chosen["call"])["f1"] == 1.0


def test_select_thresholds_on_separable_scores_sit_in_the_gap():
    truth = np.array([0, 0, 0, 1, 1, 1], bool)
    score = np.array([0.01, 0.02, 0.10, 0.90, 0.98, 0.99])
    chosen = select_thresholds(truth, score)
    assert chosen == {"call": pytest.approx(0.5), "screen": pytest.approx(0.5)}
    with pytest.raises(ValueError):
        select_thresholds(np.ones(5, bool), np.arange(5.0))


def test_ranking_and_threshold_metrics():
    y = np.array([0, 0, 1, 1], bool)
    score = np.array([0.1, 0.4, 0.35, 0.8])
    assert auroc(y, score) == pytest.approx(0.75)
    assert auprc(y, score) == pytest.approx(0.8333333)
    assert np.isnan(auroc(np.ones(3, bool), np.arange(3.0)))
    m = threshold_metrics(y, score, 0.4)
    assert (m["precision"], m["recall"], m["f1"]) == (0.5, 0.5, 0.5)
    assert m["mcc"] == pytest.approx(0.0)
    assert np.isnan(threshold_metrics(y, score, 0.9)["precision"])


def test_bootstrap_interval_brackets_the_mean(rng):
    values = rng.normal(5.0, 1.0, 400)
    lo, hi = bootstrap_ci(lambda i: float(values[i].mean()), len(values), n_boot=300, seed=1)
    assert lo < values.mean() < hi and hi - lo < 0.5
    assert np.isnan(bootstrap_ci(lambda i: 0.0, 10, n_boot=0)[0])


def test_classification_report_and_paired_delta(rng):
    y = np.repeat([0, 1], 200)
    good = np.clip(y * 0.6 + rng.random(400) * 0.4, 0, 1)
    noise = rng.random(400)
    proba = np.column_stack([1 - good, good])
    report = classification_report(y, proba, ["background", "element"], {"element": {"call": 0.5}}, n_boot=50)
    entry = report["classes"]["element"]
    assert entry["auroc"] == pytest.approx(1.0) and entry["prevalence"] == 0.5 and entry["n_positive"] == 200
    assert entry["auroc_ci95"][0] <= entry["auroc"] <= entry["auroc_ci95"][1]
    assert "background" not in report["classes"]
    delta = paired_delta(y.astype(bool), noise, good, auprc, n_boot=100)
    assert delta["delta"] > 0.3 and delta["ci95"][0] > 0
    same = paired_delta(y.astype(bool), good, good, auprc, n_boot=20)
    assert same == {"delta": 0.0, "ci95": [0.0, 0.0]}


def test_interval_metrics_hand_computed():
    truth = [Interval("chr1", 100, 200), Interval("chr1", 300, 400), Interval("chr2", 0, 100)]
    pred = [
        Interval("chr1", 110, 210),  # matches truth 1 (90 bp shared)
        Interval("chr1", 390, 500),  # 10 bp shared with truth 2: below 50% of the shorter
        Interval("chr3", 0, 50),  # no reference on this chromosome
    ]
    m = interval_metrics(pred, truth, min_overlap=0.5)
    assert (m["n_predicted"], m["n_reference"]) == (3, 3)
    assert m["element_precision"] == pytest.approx(1 / 3)
    assert m["element_recall"] == pytest.approx(1 / 3)
    assert m["element_f1"] == pytest.approx(1 / 3)
    assert m["bp_precision"] == pytest.approx(100 / 260)
    assert m["bp_recall"] == pytest.approx(100 / 300)
    assert m["bp_jaccard"] == pytest.approx(100 / 460)
    assert (m["median_start_error"], m["median_end_error"]) == (10.0, 10.0)
    loose = interval_metrics(pred, truth, min_overlap=0.1)
    assert loose["element_recall"] == pytest.approx(2 / 3)


def test_interval_metrics_with_nested_reference_and_empty_input():
    truth = [Interval("c", 0, 1000), Interval("c", 10, 20), Interval("c", 500, 520)]
    pred = [Interval("c", 505, 515)]
    m = interval_metrics(pred, truth, min_overlap=0.5)
    assert m["element_precision"] == 1.0 and m["element_recall"] == pytest.approx(2 / 3)
    empty = interval_metrics([], truth)
    assert np.isnan(empty["element_precision"]) and empty["element_recall"] == 0.0
    with pytest.raises(ValueError):
        interval_metrics(pred, truth, min_overlap=0)


def test_probe_metadata_keeps_lists_of_numbers_on_one_line(tmp_path):
    from bridge import serialize
    from bridge.detectors import bundled

    tricky = {"a": ["x, y", "p[0]", "{b}"], "b": [[1, 2], [3]], "c": [], "d": [1.5, None, True, "s"], "e": {"f": [1]}}
    text = serialize.dumps(tricky, indent=2, inline_lists=True)
    assert json.loads(text) == tricky and '"d": [1.5, null, true, "s"]' in text and "[1, 2]" in text
    probe = Probe(["background", "hit"], np.zeros(3), np.ones(3), np.ones((1, 3)), np.zeros(1),
                  {"hit": {"call": 0.5, "screen": 0.1}}, {"curve": list(range(200)), "note": "a, [b]"})
    probe.save(tmp_path / "p")
    saved = (tmp_path / "p" / "probe.json").read_text()
    assert len(saved.splitlines()) < 20 and Probe.load(tmp_path / "p").meta["curve"] == list(range(200))
    tuned = 0
    for directory in bundled().values():  # the shipped detectors stay readable and loadable
        assert len((directory / "probe.json").read_text().splitlines()) < 500
        shipped = Probe.load(directory)
        assert shipped.mean.size > 0 and shipped.meta["use_for"]
        adapter = shipped.meta["encoder"].get("adapter")
        if adapter:  # a fine-tuned detector ships the weights its metrics were measured with
            digest = hashlib.sha256((directory / adapter).read_bytes()).hexdigest()
            assert digest == shipped.meta["encoder"]["adapter_sha256"]
            tuned += 1
    assert tuned == 3


def test_adapting_a_probe_shifts_it_towards_a_few_new_labels(rng):
    from bridge.adapt import _shift, adapt_probe

    def sample(n, direction):
        x = rng.normal(size=(n, 40))
        return x, (x @ direction + rng.normal(scale=0.5, size=n) > 1.0).astype(int)

    old, new = np.eye(40)[0], (np.eye(40)[0] + np.eye(40)[1]) / np.sqrt(2)  # the new genome uses a second feature too
    base = fit_probe(*sample(2000, old), *sample(500, old), ["background", "element"])
    x_test, y_test = sample(4000, new)

    def quality(probe):
        return auroc(y_test == 1, probe.predict_proba(x_test)[:, 1])

    few = (*sample(60, new), *sample(60, new))
    adapted, fresh = adapt_probe(base, *few), fit_probe(*few, ["background", "element"])
    record = adapted.meta["adaptation"]
    assert record["folds"] == 5 and record["chosen"] in ("0.001", "0.01", "0.1", "1")
    assert quality(adapted) > max(quality(base), quality(fresh)) + 0.02
    assert set(record["cross_validated_log_loss"]) == {"0", "0.0001", "0.001", "0.01", "0.1", "1", "fresh C=0.01",
                                                       "fresh C=0.1", "fresh C=1", "fresh C=10"}
    assert (adapted.mean == base.mean).all() and set(adapted.thresholds["element"]) == {"call", "screen"}
    assert adapted.meta["validation_curve"]["element"]["negatives"] == int((few[3] == 0).sum())
    # nothing to keep from a detector of an unrelated signal: the probe fitted on the new labels alone wins
    unrelated = fit_probe(*sample(2000, np.eye(40)[7]), *sample(500, np.eye(40)[7]), ["background", "element"])
    many = (*sample(3000, new), *sample(800, new))
    replaced = adapt_probe(unrelated, *many)
    chosen = replaced.meta["adaptation"]["chosen"]  # the loosest tie to the old weights, or none
    assert (chosen == "1" or chosen.startswith("fresh")) and quality(replaced) > 0.9 > quality(unrelated)
    # a strength of zero keeps the direction of the weights (the ranking); a larger one moves them further
    z, y = (few[0] - base.mean) / base.scale, few[1] == 1
    kept, intercept = _shift(z, y, base.coef[0], float(base.intercept[0]), 0.0)
    factor = kept[0] / base.coef[0, 0]
    assert 0.05 <= factor <= 1 and np.allclose(kept, factor * base.coef[0]) and intercept != base.intercept[0]
    easy = np.r_[np.full(10, 3.0), np.full(30, -3.0)][:, None] * base.coef[0] / (base.coef[0] @ base.coef[0])
    grown, _ = _shift(easy, np.arange(40) < 10, base.coef[0], 0.0, 0.0)  # separable: the length must not blow up
    assert np.allclose(grown, base.coef[0])
    moved = [np.linalg.norm(_shift(z, y, kept, intercept, s)[0] - kept) for s in (1e-4, 1e-2)]
    assert 0 < moved[0] < moved[1]
    with pytest.raises(ValueError, match="one positive class"):
        adapt_probe(Probe(["a", "b", "c"], base.mean, base.scale, np.zeros((3, 40)), np.zeros(3), {}), *few)
    with pytest.raises(ValueError, match="validation split needs examples"):
        adapt_probe(base, few[0], few[1], few[2], np.zeros(60, dtype=int))
