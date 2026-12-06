"""Evaluation metrics for window/bin classification and for called intervals."""

from __future__ import annotations

from bisect import bisect_left
from typing import Any, Callable, Iterable, Sequence

import numpy as np
from sklearn.metrics import average_precision_score, matthews_corrcoef, roc_auc_score

from .intervals import Interval, by_chromosome, merge_spans


def _safe(metric: Callable[[np.ndarray, np.ndarray], float], y: np.ndarray, score: np.ndarray) -> float:
    """Ranking metric, or ``nan`` when only one class is present."""
    if y.min() == y.max():
        return float("nan")
    return float(metric(y, score))


def auroc(y: np.ndarray, score: np.ndarray) -> float:
    return _safe(roc_auc_score, y, score)


def auprc(y: np.ndarray, score: np.ndarray) -> float:
    return _safe(average_precision_score, y, score)


def mcc_at(y: np.ndarray, score: np.ndarray, threshold: float) -> float:
    return float(matthews_corrcoef(y, score >= threshold))


def expected_precision(recall: float, false_positives: int, negatives: int, prevalence: float) -> float:
    """Precision expected when a fraction ``prevalence`` of examples is positive.

    The false-positive rate is estimated as ``(false_positives + 0.5) /
    (negatives + 1)``, so that no false positive among few negatives is not
    read as a rate of zero.
    """
    hits = prevalence * recall
    false_alarms = (1 - prevalence) * (false_positives + 0.5) / (negatives + 1)
    return float(hits / (hits + false_alarms)) if hits + false_alarms > 0 else float("nan")


def precision_range(recall: float, false_positives: int, negatives: int, prevalence: float,
                    level: float = 0.95) -> list[float]:
    """Range of :func:`expected_precision` that the number of negatives leaves open.

    The false-positive rate behind an expected precision is a count out of
    ``negatives``; its Jeffreys interval is carried through to the precision.
    A few false positives among a thousand negatives leave the rate, and with
    it the precision at a low prevalence, uncertain several-fold. The recall
    is taken as given.
    """
    from scipy.stats import beta

    hits = prevalence * recall
    rates = beta.ppf([1 - (1 - level) / 2, (1 - level) / 2], false_positives + 0.5, negatives - false_positives + 0.5)
    return [float(hits / (hits + (1 - prevalence) * rate)) if hits > 0 else float("nan") for rate in rates]


def average_precision_at(y: np.ndarray, score: np.ndarray, prevalence: float) -> float:
    """Average precision when a fraction ``prevalence`` of the examples is positive.

    Positives and negatives are reweighted to that balance, so the value does
    not depend on how many negatives a test set happens to hold and can be
    read at the density of a feature in a genome. Unlike a single operating
    point it uses every negative. Examples with tied scores share a threshold.
    """
    y = np.asarray(y, dtype=bool)
    if not len(y) or y.min() == y.max():
        return float("nan")
    order = np.argsort(-np.asarray(score, dtype=float), kind="stable")
    ranked, truth = np.asarray(score, dtype=float)[order], y[order]
    cuts = np.flatnonzero(np.r_[ranked[1:] != ranked[:-1], True])
    recall = np.cumsum(truth)[cuts] / truth.sum()
    false_rate = np.cumsum(~truth)[cuts] / (~truth).sum()
    precision = prevalence * recall / np.maximum(prevalence * recall + (1 - prevalence) * false_rate, 1e-300)
    return float(np.sum(np.diff(np.r_[0.0, recall]) * precision))


def top_fraction_point(y: np.ndarray, score: np.ndarray, prevalence: float) -> dict[str, Any]:
    """Recall and expected precision when the top-scoring fraction ``prevalence`` of sequence is called.

    The examples are weighted so that a fraction ``prevalence`` of them is
    positive, and the threshold is the score above which that same fraction of
    the weighted examples lies. Such a threshold is found from the scores of
    the scanned sequence alone (``bridge scan --call-fraction``), so this
    operating point does not depend on thresholds carried over from other data.
    ``top_false_positives`` of ``top_negatives`` negatives lie above it; the
    expected precision is computed from that count, and
    ``top_expected_precision_range`` is what it leaves open
    (:func:`precision_range`).
    """
    y = np.asarray(y, dtype=bool)
    order = np.argsort(-np.asarray(score, dtype=float), kind="stable")
    ranked, truth = np.asarray(score, dtype=float)[order], y[order]
    tp, fp = np.cumsum(truth), np.cumsum(~truth)
    positives, negatives = int(tp[-1]), int(fp[-1])
    cuts = np.flatnonzero(np.r_[ranked[1:] != ranked[:-1], True])  # a threshold cannot split tied scores
    called = prevalence * (tp[cuts] / positives) + (1 - prevalence) * (fp[cuts] / negatives)
    # the tolerance keeps a cut that reaches the fraction exactly from being missed through rounding
    at = cuts[min(int(np.searchsorted(called, prevalence * (1 - 1e-9), side="left")), len(cuts) - 1)]
    recall = float(tp[at] / positives)
    return {"top_threshold": float(ranked[at]), "top_recall": recall,
            "top_expected_precision": expected_precision(recall, int(fp[at]), negatives, prevalence),
            "top_expected_precision_range": precision_range(recall, int(fp[at]), negatives, prevalence),
            "top_false_positives": int(fp[at]), "top_negatives": negatives}


def threshold_metrics(y: np.ndarray, score: np.ndarray, threshold: float,
                      prevalence: float | None = None) -> dict[str, float]:
    """Precision, recall, F1, MCC and false-positive rate of ``score >= threshold`` against boolean ``y``.

    With ``prevalence``, also the precision expected at that class balance.
    """
    y = np.asarray(y, dtype=bool)
    pred = np.asarray(score) >= threshold
    tp = int(np.sum(pred & y))
    fp = int(np.sum(pred & ~y))
    fn = int(np.sum(~pred & y))
    negatives = int(np.sum(~y))
    precision = tp / (tp + fp) if tp + fp else float("nan")
    recall = tp / (tp + fn) if tp + fn else float("nan")
    f1 = 2 * tp / (2 * tp + fp + fn) if 2 * tp + fp + fn else float("nan")
    out = {
        "threshold": float(threshold),
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "mcc": float(matthews_corrcoef(y, pred)),
        "false_positive_rate": fp / negatives if negatives else float("nan"),
    }
    if prevalence is not None and tp + fn and negatives:
        out["expected_precision"] = expected_precision(recall, fp, negatives, prevalence)
    return out


def bootstrap_ci(statistic: Callable[[np.ndarray], float], n: int, n_boot: int = 1000, seed: int = 0,
                 level: float = 0.95) -> tuple[float, float]:
    """Percentile bootstrap interval of ``statistic(indices)`` over ``n`` resampled items."""
    if n_boot <= 0 or n == 0:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    values = np.array([statistic(rng.integers(0, n, size=n)) for _ in range(n_boot)], dtype=float)
    values = values[np.isfinite(values)]
    if not values.size:
        return float("nan"), float("nan")
    lo, hi = np.quantile(values, [(1 - level) / 2, 1 - (1 - level) / 2])
    return float(lo), float(hi)


def _label_entry(truth: np.ndarray, score: np.ndarray, threshold: float | None, n_boot: int,
                 seed: int, prevalence: float | None = None) -> dict[str, Any]:
    n = len(truth)
    entry: dict[str, Any] = {
        "n": int(n),
        "n_positive": int(truth.sum()),
        "prevalence": float(truth.mean()) if n else float("nan"),
        "auroc": auroc(truth, score) if n else float("nan"),
        "auprc": auprc(truth, score) if n else float("nan"),
        "brier": float(np.mean((score - truth) ** 2)) if n else float("nan"),
    }
    if n_boot > 0:
        entry["auroc_ci95"] = list(bootstrap_ci(lambda i: auroc(truth[i], score[i]), n, n_boot, seed))
        entry["auprc_ci95"] = list(bootstrap_ci(lambda i: auprc(truth[i], score[i]), n, n_boot, seed))
    if threshold is not None and n:
        entry.update(threshold_metrics(truth, score, threshold, prevalence))
    if prevalence is not None and truth.any() and not truth.all():
        entry["average_precision_at_prevalence"] = average_precision_at(truth, score, prevalence)
        entry.update(top_fraction_point(truth, score, prevalence))
    return entry


def classification_report(y: np.ndarray, proba: np.ndarray, classes: Sequence[str],
                          thresholds: dict[str, dict[str, float]], n_boot: int = 1000, seed: int = 0,
                          prevalence: float | None = None) -> dict[str, Any]:
    """One-vs-rest metrics for every non-background class or label (index 0 is background).

    ``y`` is a vector of class indices (mutually exclusive classes) or an
    ``(n, n_labels)`` matrix of 1/0/-1 (independent labels; -1 rows are left
    out for that label). With ``n_boot > 0``, ``auroc`` and ``auprc`` come with
    95% bootstrap intervals. Threshold metrics use each class's ``call``
    threshold, which must have been chosen on data other than the data
    evaluated here. With ``prevalence`` they include the precision expected
    when that fraction of examples is positive, the average precision at that
    balance (:func:`average_precision_at`) and the ``top_*`` entries of
    :func:`top_fraction_point`.
    """
    y = np.asarray(y)
    report: dict[str, Any] = {"n": int(len(y)), "classes": {}}
    if y.ndim == 1:
        report["accuracy"] = float(np.mean(proba.argmax(axis=1) == y)) if len(y) else float("nan")
    for index, name in enumerate(classes):
        if index == 0:
            continue
        known = np.ones(len(y), dtype=bool) if y.ndim == 1 else y[:, index - 1] >= 0
        truth = (y == index)[known] if y.ndim == 1 else y[known, index - 1] == 1
        threshold = thresholds[name]["call"] if name in thresholds else None
        report["classes"][name] = _label_entry(truth, proba[known, index], threshold, n_boot, seed, prevalence)
    return report


def pearson(t: np.ndarray, pred: np.ndarray) -> float:
    """Pearson correlation, or ``nan`` when either side is constant."""
    if len(t) < 2 or np.ptp(t) == 0 or np.ptp(pred) == 0:
        return float("nan")
    return float(np.corrcoef(t, pred)[0, 1])


def spearman(t: np.ndarray, pred: np.ndarray) -> float:
    from scipy.stats import rankdata

    return pearson(rankdata(t), rankdata(pred)) if len(t) >= 2 else float("nan")


def regression_report(t: np.ndarray, pred: np.ndarray, names: Sequence[str], n_boot: int = 1000,
                      seed: int = 0) -> dict[str, Any]:
    """Per-target agreement between measured (``t``, ``nan`` = missing) and predicted values."""
    t, pred = np.asarray(t, dtype=np.float64), np.asarray(pred, dtype=np.float64)
    report: dict[str, Any] = {"n": int(len(t)), "targets": {}}
    for index, name in enumerate(names):
        known = np.isfinite(t[:, index])
        truth, value = t[known, index], pred[known, index]
        n = len(truth)
        variance = float(np.sum((truth - truth.mean()) ** 2)) if n else 0.0
        entry: dict[str, Any] = {
            "n": int(n),
            "pearson": pearson(truth, value),
            "spearman": spearman(truth, value),
            "r2": 1.0 - float(np.sum((truth - value) ** 2)) / variance if variance > 0 else float("nan"),
            "rmse": float(np.sqrt(np.mean((truth - value) ** 2))) if n else float("nan"),
        }
        if n_boot > 0:
            entry["pearson_ci95"] = list(bootstrap_ci(lambda i: pearson(truth[i], value[i]), n, n_boot, seed))
        report["targets"][name] = entry
    return report


def paired_delta(y: np.ndarray, score_a: np.ndarray, score_b: np.ndarray,
                 metric: Callable[[np.ndarray, np.ndarray], float] = auprc, n_boot: int = 1000,
                 seed: int = 0) -> dict[str, Any]:
    """``metric(b) - metric(a)`` with a paired bootstrap 95% interval.

    Both score vectors are resampled with the same indices, so the interval
    reflects the difference between two models on the same examples.
    """
    y = np.asarray(y)
    delta = metric(y, score_b) - metric(y, score_a)
    lo, hi = bootstrap_ci(lambda i: metric(y[i], score_b[i]) - metric(y[i], score_a[i]), len(y), n_boot, seed)
    return {"delta": float(delta), "ci95": [lo, hi]}


def _matches(pred: Sequence[Interval], truth: Sequence[Interval], min_overlap: float):
    """Yield ``(pred_index, truth_index, overlap)`` for pairs meeting the overlap criterion.

    Both lists must be sorted by start and lie on one chromosome.
    """
    starts = [t.start for t in truth]
    running_max_end: list[int] = []
    best = -1
    for t in truth:
        best = max(best, t.end)
        running_max_end.append(best)
    for pi, p in enumerate(pred):
        hi = bisect_left(starts, p.end)
        lo = bisect_left(running_max_end, p.start + 1, 0, hi)
        for ti in range(lo, hi):
            t = truth[ti]
            shared = min(p.end, t.end) - max(p.start, t.start)
            if shared > 0 and shared >= min_overlap * min(len(p), len(t)):
                yield pi, ti, shared


def unmatched(pred: Iterable[Interval], truth: Iterable[Interval], min_overlap: float = 0.5) -> list[Interval]:
    """The predictions that match no reference element (matching as in :func:`interval_metrics`)."""
    pred_by, truth_by = by_chromosome(pred), by_chromosome(truth)
    left: list[Interval] = []
    for chrom, p in pred_by.items():
        hit = {pi for pi, _, _ in _matches(p, truth_by.get(chrom, []), min_overlap)}
        left += [iv for index, iv in enumerate(p) if index not in hit]
    return left


def interval_metrics(pred: Iterable[Interval], truth: Iterable[Interval], min_overlap: float = 0.5) -> dict[str, Any]:
    """Element- and base-level agreement between predicted and reference intervals.

    A prediction and a reference element match when they share at least
    ``min_overlap`` of the shorter of the two. Element precision is the
    fraction of predictions matching any reference element; element recall is
    the fraction of reference elements matched by any prediction. Boundary
    errors are reported for each recovered reference element against its
    best-overlapping prediction.
    """
    if not 0 < min_overlap <= 1:
        raise ValueError("min_overlap must be in (0, 1]")
    pred_by, truth_by = by_chromosome(pred), by_chromosome(truth)
    n_pred = sum(map(len, pred_by.values()))
    n_truth = sum(map(len, truth_by.values()))
    pred_hit = truth_hit = 0
    start_err: list[int] = []
    end_err: list[int] = []
    bp_pred = bp_truth = bp_both = 0
    for chrom in set(pred_by) | set(truth_by):
        p, t = pred_by.get(chrom, []), truth_by.get(chrom, [])
        matched_p: set[int] = set()
        best_for_t: dict[int, tuple[int, int]] = {}
        for pi, ti, shared in _matches(p, t, min_overlap):
            matched_p.add(pi)
            if ti not in best_for_t or shared > best_for_t[ti][1]:
                best_for_t[ti] = (pi, shared)
        pred_hit += len(matched_p)
        truth_hit += len(best_for_t)
        for ti, (pi, _) in best_for_t.items():
            start_err.append(abs(p[pi].start - t[ti].start))
            end_err.append(abs(p[pi].end - t[ti].end))
        p_spans = merge_spans([(iv.start, iv.end) for iv in p])
        t_spans = merge_spans([(iv.start, iv.end) for iv in t])
        bp_pred += sum(e - s for s, e in p_spans)
        bp_truth += sum(e - s for s, e in t_spans)
        i = j = 0
        while i < len(p_spans) and j < len(t_spans):
            bp_both += max(0, min(p_spans[i][1], t_spans[j][1]) - max(p_spans[i][0], t_spans[j][0]))
            if p_spans[i][1] < t_spans[j][1]:
                i += 1
            else:
                j += 1
    precision = pred_hit / n_pred if n_pred else float("nan")
    recall = truth_hit / n_truth if n_truth else float("nan")
    f1 = 2 * precision * recall / (precision + recall) if n_pred and n_truth and precision + recall > 0 else (
        0.0 if n_pred and n_truth else float("nan"))
    union = bp_pred + bp_truth - bp_both
    return {
        "min_overlap": min_overlap,
        "n_predicted": n_pred,
        "n_reference": n_truth,
        "element_precision": precision,
        "element_recall": recall,
        "element_f1": f1,
        "bp_precision": bp_both / bp_pred if bp_pred else float("nan"),
        "bp_recall": bp_both / bp_truth if bp_truth else float("nan"),
        "bp_jaccard": bp_both / union if union else float("nan"),
        "median_start_error": float(np.median(start_err)) if start_err else float("nan"),
        "median_end_error": float(np.median(end_err)) if end_err else float("nan"),
    }
