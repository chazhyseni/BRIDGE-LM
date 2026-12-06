"""Linear probes: the trained component of every BRIDGE-LM detector.

A probe is a regularised linear model on standardised frozen embeddings. Three
tasks share one representation:

* ``multiclass``: mutually exclusive classes, one of them background
  (multinomial logistic regression);
* ``multilabel``: independent yes/no outputs, so one window or bin can carry
  several labels (one logistic regression per label);
* ``regression``: one real-valued output per target (ridge regression).

A probe is stored as plain arrays plus JSON metadata, so loading a probe never
unpickles code and prediction needs only NumPy.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from . import serialize
from .metrics import expected_precision

FORMAT_VERSION = 1
ARRAYS_FILE = "probe.npz"
META_FILE = "probe.json"
TASKS = ("multiclass", "multilabel", "regression")


def _sigmoid(logits: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(logits, -500, 500)))


@dataclass
class Probe:
    """Standardisation, linear weights, decision thresholds and provenance.

    ``classes`` lists the background class followed by the positive classes or
    labels; for a regression probe it lists the target names.
    """

    classes: list[str]
    mean: np.ndarray
    scale: np.ndarray
    coef: np.ndarray
    intercept: np.ndarray
    thresholds: dict[str, dict[str, float]]
    meta: dict[str, Any] = field(default_factory=dict)
    task: str = "multiclass"

    @property
    def is_regression(self) -> bool:
        return self.task == "regression"

    @property
    def outputs(self) -> list[str]:
        """Names of the predicted quantities: positive classes, labels or regression targets."""
        return list(self.classes) if self.is_regression else self.classes[1:]

    @property
    def positive_classes(self) -> list[str]:
        """Every class except the background class at index 0 (classification probes)."""
        if self.is_regression:
            raise ValueError("a regression probe has no classes")
        return self.classes[1:]

    def _linear(self, embeddings: np.ndarray) -> np.ndarray:
        x = np.asarray(embeddings, dtype=np.float64)
        if x.ndim != 2 or x.shape[1] != self.mean.shape[0]:
            raise ValueError(f"expected embeddings of shape (n, {self.mean.shape[0]}), got {x.shape}")
        return ((x - self.mean) / self.scale) @ self.coef.T + self.intercept

    def predict_proba(self, embeddings: np.ndarray) -> np.ndarray:
        """Probabilities ``(n, n_classes)`` for ``(n, dim)`` embeddings.

        Column 0 is the background class. For a multilabel probe the label
        columns are independent and column 0 is one minus the largest of them.
        """
        if self.is_regression:
            raise ValueError("a regression probe predicts values, not probabilities; use predict()")
        logits = self._linear(embeddings)
        if self.task == "multilabel" or logits.shape[1] == 1:
            positive = _sigmoid(logits)
            return np.column_stack([1.0 - positive.max(axis=1), positive])
        logits -= logits.max(axis=1, keepdims=True)
        exp = np.exp(logits)
        return exp / exp.sum(axis=1, keepdims=True)

    def predict(self, embeddings: np.ndarray) -> np.ndarray:
        """Predicted values ``(n, n_targets)`` of a regression probe."""
        if not self.is_regression:
            raise ValueError("predict() is for regression probes; use predict_proba()")
        return self._linear(embeddings)

    def scores(self, embeddings: np.ndarray) -> np.ndarray:
        """One column per entry of ``classes``: probabilities, or predicted values for regression."""
        return self.predict(embeddings) if self.is_regression else self.predict_proba(embeddings)

    def operating_points(self, prevalence: float) -> dict[str, dict[str, float]]:
        """Per class, the threshold suited to sequence in which ``prevalence`` of the windows are positive."""
        curves = self.meta.get("validation_curve")
        if not curves:
            raise ValueError("this detector stores no validation curve, so thresholds cannot be adapted to a "
                             "prevalence; set them with explicit thresholds instead")
        return {name: operating_point(curves[name], prevalence) for name in self.positive_classes}

    def save(self, directory: str | Path) -> None:
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        np.savez(directory / ARRAYS_FILE, mean=self.mean, scale=self.scale, coef=self.coef, intercept=self.intercept)
        payload = {"format": FORMAT_VERSION, "task": self.task, "classes": self.classes,
                   "thresholds": self.thresholds, **self.meta}
        (directory / META_FILE).write_text(
            serialize.dumps(payload, indent=2, sort_keys=True, inline_lists=True) + "\n")

    @classmethod
    def load(cls, directory: str | Path) -> Probe:
        directory = Path(directory)
        try:
            payload = json.loads((directory / META_FILE).read_text())
            arrays = np.load(directory / ARRAYS_FILE, allow_pickle=False)
        except FileNotFoundError as exc:
            raise FileNotFoundError(f"{directory} is not a BRIDGE-LM probe directory ({exc.filename} missing)") from exc
        if payload.get("format") != FORMAT_VERSION:
            raise ValueError(f"unsupported probe format {payload.get('format')!r} in {directory}")
        payload.pop("format")
        task = payload.pop("task", "multiclass")
        if task not in TASKS:
            raise ValueError(f"unknown probe task {task!r} in {directory}")
        classes = list(payload.pop("classes"))
        probe = cls(
            classes=classes,
            mean=arrays["mean"],
            scale=arrays["scale"],
            coef=arrays["coef"],
            intercept=arrays["intercept"],
            thresholds=payload.pop("thresholds"),
            meta=payload,
            task=task,
        )
        rows = {"multiclass": 1 if len(classes) == 2 else len(classes), "multilabel": len(classes) - 1,
                "regression": len(classes)}[task]
        if (probe.coef.shape != (rows, probe.mean.shape[0]) or probe.scale.shape != probe.mean.shape
                or probe.intercept.shape != (rows,)):
            raise ValueError(f"inconsistent probe arrays in {directory}")
        return probe


def select_thresholds(truth: np.ndarray, score: np.ndarray, screen_recall: float = 0.95) -> dict[str, float]:
    """Choose decision thresholds for one class from held-out scores.

    ``call`` maximises F1. ``screen`` is the highest threshold that still
    recovers ``screen_recall`` of the positives and is used when the probe acts
    as a cheap first-pass filter. Each threshold is placed midway between the
    lowest score it accepts and the highest score it rejects, so that it does
    not sit on top of a validation example.
    """
    truth = np.asarray(truth, dtype=bool)
    score = np.asarray(score, dtype=float)
    n_pos = int(truth.sum())
    if n_pos == 0 or n_pos == len(truth):
        raise ValueError("threshold selection needs both positive and negative examples")
    order = np.argsort(-score, kind="stable")
    sorted_score, sorted_truth = score[order], truth[order]
    tp = np.cumsum(sorted_truth)
    rank = np.arange(1, len(score) + 1)
    # Evaluate only at the last occurrence of each distinct score.
    last = np.r_[sorted_score[1:] != sorted_score[:-1], True]
    tp, rank, cut = tp[last], rank[last], sorted_score[last]

    def between(lowest_accepted: int) -> float:
        accepted = float(cut[lowest_accepted])
        if lowest_accepted + 1 == len(cut):
            return accepted
        rejected = float(cut[lowest_accepted + 1])
        middle = (accepted + rejected) / 2
        return middle if rejected < middle <= accepted else accepted  # adjacent floats have no midpoint

    f1 = 2 * tp / (rank + n_pos)
    best = np.flatnonzero(f1 >= f1.max() - 1e-12)
    call = between(int(best[len(best) // 2]))
    screen = between(int(np.argmax(tp / n_pos >= screen_recall)))
    return {"call": call, "screen": min(screen, call)}


def validation_curve(truth: np.ndarray, score: np.ndarray, points: int = 200) -> dict[str, Any]:
    """Recall and false-positive counts of ``score >= threshold`` at thresholds spanning the positive scores.

    Stored with a classifier so that a decision threshold can later be chosen
    for the class balance of the sequence that is actually scanned.
    """
    truth = np.asarray(truth, dtype=bool)
    positive, negative = np.sort(np.asarray(score)[truth]), np.sort(np.asarray(score)[~truth])
    cuts = np.unique(positive[np.linspace(0, len(positive) - 1, min(points, len(positive))).round().astype(int)])
    return {
        "threshold": cuts.tolist(),
        "recall": (1 - np.searchsorted(positive, cuts, side="left") / len(positive)).tolist(),
        "false_positives": (len(negative) - np.searchsorted(negative, cuts, side="left")).tolist(),
        "negatives": int(len(negative)),
    }


def operating_point(curve: dict[str, Any], prevalence: float) -> dict[str, float]:
    """Threshold of ``curve`` with the highest expected F1 when a fraction ``prevalence`` of examples is positive.

    The expected precision follows from the recall and the false-positive
    rate measured on validation data; it holds only if the validation
    negatives resemble the sequence that will be scanned.
    """
    if not 0 < prevalence < 1:
        raise ValueError("prevalence must lie strictly between 0 and 1")
    recall = np.asarray(curve["recall"], dtype=float)
    precision = np.array([expected_precision(r, fp, curve["negatives"], prevalence)
                          for r, fp in zip(recall, curve["false_positives"])])
    f1 = 2 * precision * recall / np.maximum(precision + recall, 1e-300)
    best = int(np.flatnonzero(f1 >= f1.max() - 1e-12)[-1])  # the strictest threshold among ties
    return {"threshold": float(curve["threshold"][best]), "expected_recall": float(recall[best]),
            "expected_precision": float(precision[best]), "prevalence": float(prevalence)}


def _calibrate(probe: Probe, name: str, truth: np.ndarray, score: np.ndarray, screen_recall: float,
               prevalence: float | None) -> None:
    probe.thresholds[name] = select_thresholds(truth, score, screen_recall)
    curve = validation_curve(truth, score)
    probe.meta.setdefault("validation_curve", {})[name] = curve
    if prevalence is not None:
        probe.meta["prevalence"] = float(prevalence)
        call = operating_point(curve, prevalence)["threshold"]
        probe.thresholds[name] = {"call": call, "screen": min(probe.thresholds[name]["screen"], call)}


def _standardise(x_train: np.ndarray, x_val: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    x_train = np.asarray(x_train, dtype=np.float64)
    x_val = np.asarray(x_val, dtype=np.float64)
    if not (np.isfinite(x_train).all() and np.isfinite(x_val).all()):
        raise ValueError("embeddings contain non-finite values")
    mean = x_train.mean(axis=0)
    scale = x_train.std(axis=0)
    scale[scale < 1e-12] = 1.0
    return mean, scale, (x_train - mean) / scale, (x_val - mean) / scale


def fit_probe(x_train: np.ndarray, y_train: np.ndarray, x_val: np.ndarray, y_val: np.ndarray, classes: Sequence[str],
              regularization: Sequence[float] = (0.01, 0.1, 1.0, 10.0), screen_recall: float = 0.95,
              max_iter: int = 2000, prevalence: float | None = None) -> Probe:
    """Fit a multiclass probe on the training split and tune it on the validation split.

    Labels are integer class indices with 0 denoting background. The inverse
    regularisation strength is chosen by validation log loss; the decision
    thresholds of every positive class are chosen on the same validation
    split: by default the F1-optimal one for the validation class balance,
    with ``prevalence`` the one with the highest expected F1 when that
    fraction of examples is positive. Test data must not be passed here.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import log_loss

    classes = list(classes)
    y_train, y_val = np.asarray(y_train), np.asarray(y_val)
    labels = np.arange(len(classes))
    if len(classes) < 2:
        raise ValueError("a probe needs a background class and at least one positive class")
    for name, y in (("training", y_train), ("validation", y_val)):
        missing = [classes[i] for i in labels if not np.any(y == i)]
        if missing:
            raise ValueError(f"the {name} split has no examples of: {', '.join(missing)}")
    mean, scale, z_train, z_val = _standardise(x_train, x_val)

    best: tuple[float, float, Any] | None = None
    for c in regularization:
        model = LogisticRegression(C=c, max_iter=max_iter)
        model.fit(z_train, y_train)
        loss = float(log_loss(y_val, model.predict_proba(z_val), labels=labels))
        if best is None or loss < best[0]:
            best = (loss, float(c), model)
    assert best is not None
    loss, c, model = best

    probe = Probe(
        classes=classes,
        mean=mean,
        scale=scale,
        coef=np.asarray(model.coef_, dtype=np.float64),
        intercept=np.asarray(model.intercept_, dtype=np.float64),
        thresholds={},
        meta={"regularization_C": c, "validation_log_loss": loss},
    )
    proba = probe.predict_proba(x_val)
    for index in labels[1:]:
        _calibrate(probe, classes[index], y_val == index, proba[:, index], screen_recall, prevalence)
    return probe


def probe_from_head(classes: Sequence[str], coef: np.ndarray, intercept: np.ndarray, x_val: np.ndarray,
                    y_val: np.ndarray, task: str = "multiclass", screen_recall: float = 0.95,
                    prevalence: float | None = None) -> Probe:
    """A probe whose weights were trained elsewhere: the output layer of a fine-tuned encoder.

    ``coef`` is ``(n_outputs, dim)`` and applies to the embeddings as they
    are, one logistic output per positive class or label. Only the decision
    thresholds are chosen here, on the validation split, as in
    :func:`fit_probe`.
    """
    coef, intercept = np.atleast_2d(np.asarray(coef, dtype=np.float64)), np.atleast_1d(intercept).astype(np.float64)
    classes, y_val = list(classes), np.asarray(y_val)
    if task not in ("multiclass", "multilabel") or coef.shape[0] != len(classes) - 1 or (
            task == "multiclass" and len(classes) != 2):
        raise ValueError("a trained output layer serves one positive class, or independent labels")
    probe = Probe(classes, np.zeros(coef.shape[1]), np.ones(coef.shape[1]), coef, intercept, {}, {}, task=task)
    proba = probe.predict_proba(x_val)
    for index, name in enumerate(classes[1:], start=1):
        column = y_val[:, index - 1] if task == "multilabel" else (y_val == index).astype(int)
        known = column >= 0
        truth = column[known] == 1
        _calibrate(probe, name, truth, proba[known, index], screen_recall, prevalence)
    return probe


def fit_multilabel_probe(x_train: np.ndarray, y_train: np.ndarray, x_val: np.ndarray, y_val: np.ndarray,
                         classes: Sequence[str], regularization: Sequence[float] = (0.01, 0.1, 1.0, 10.0),
                         screen_recall: float = 0.95, max_iter: int = 2000,
                         prevalence: float | None = None) -> Probe:
    """Fit one independent logistic regression per label.

    ``y_train`` and ``y_val`` are ``(n, n_labels)`` matrices holding 1 (the
    example carries the label), 0 (it does not) or -1 (unknown; the example is
    ignored for that label). ``classes`` is the background name followed by
    the label names. Regularisation and thresholds are chosen per label on the
    validation split.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import log_loss

    classes = list(classes)
    names = classes[1:]
    y_train, y_val = np.asarray(y_train), np.asarray(y_val)
    if not names or y_train.ndim != 2 or y_train.shape[1] != len(names) or y_val.shape[1:] != (len(names),):
        raise ValueError("multilabel targets must be (n, n_labels) matrices matching the label names")
    mean, scale, z_train, z_val = _standardise(x_train, x_val)
    coef, intercept, chosen, losses = [], [], {}, {}
    rows: list[tuple[np.ndarray, np.ndarray]] = []
    for index, name in enumerate(names):
        train, val = y_train[:, index] >= 0, y_val[:, index] >= 0
        for split, y in (("training", y_train[train, index]), ("validation", y_val[val, index])):
            if not (np.any(y == 1) and np.any(y == 0)):
                raise ValueError(f"the {split} split needs examples with and without the label {name!r}")
        best: tuple[float, float, Any] | None = None
        for c in regularization:
            model = LogisticRegression(C=c, max_iter=max_iter)
            model.fit(z_train[train], y_train[train, index])
            loss = float(log_loss(y_val[val, index], model.predict_proba(z_val[val])[:, 1], labels=[0, 1]))
            if best is None or loss < best[0]:
                best = (loss, float(c), model)
        assert best is not None
        losses[name], chosen[name] = best[0], best[1]
        coef.append(best[2].coef_[0])
        intercept.append(best[2].intercept_[0])
        rows.append((val, y_val[:, index] == 1))
    probe = Probe(classes, mean, scale, np.asarray(coef, dtype=np.float64), np.asarray(intercept, dtype=np.float64),
                  {}, {"regularization_C": chosen, "validation_log_loss": losses}, task="multilabel")
    proba = probe.predict_proba(x_val)
    for index, (name, (val, truth)) in enumerate(zip(names, rows), start=1):
        _calibrate(probe, name, truth[val], proba[val, index], screen_recall, prevalence)
    return probe


def fit_regression_probe(x_train: np.ndarray, t_train: np.ndarray, x_val: np.ndarray, t_val: np.ndarray,
                         names: Sequence[str],
                         penalties: Sequence[float] = (1.0, 10.0, 100.0, 1e3, 1e4, 1e5)) -> Probe:
    """Fit one ridge regression per target.

    ``t_train`` and ``t_val`` are ``(n, n_targets)`` matrices; ``nan`` marks a
    missing value, and the example is ignored for that target. The ridge
    penalty of each target is chosen by validation mean squared error.
    """
    from sklearn.linear_model import Ridge

    names = list(names)
    t_train, t_val = np.asarray(t_train, dtype=np.float64), np.asarray(t_val, dtype=np.float64)
    if not names or t_train.ndim != 2 or t_train.shape[1] != len(names) or t_val.shape[1:] != (len(names),):
        raise ValueError("regression targets must be (n, n_targets) matrices matching the target names")
    if np.isinf(t_train).any() or np.isinf(t_val).any():
        raise ValueError("regression targets contain infinite values")
    mean, scale, z_train, z_val = _standardise(x_train, x_val)
    coef, intercept, chosen, errors = [], [], {}, {}
    for index, name in enumerate(names):
        train, val = np.isfinite(t_train[:, index]), np.isfinite(t_val[:, index])
        if train.sum() < 2 or val.sum() < 2 or np.ptp(t_train[train, index]) == 0:
            raise ValueError(f"target {name!r} needs at least two distinct training values and two validation values")
        best: tuple[float, float, Any] | None = None
        for penalty in penalties:
            model = Ridge(alpha=penalty)
            model.fit(z_train[train], t_train[train, index])
            error = float(np.mean((model.predict(z_val[val]) - t_val[val, index]) ** 2))
            if best is None or error < best[0]:
                best = (error, float(penalty), model)
        assert best is not None
        errors[name], chosen[name] = best[0], best[1]
        coef.append(best[2].coef_)
        intercept.append(best[2].intercept_)
    return Probe(names, mean, scale, np.asarray(coef, dtype=np.float64), np.asarray(intercept, dtype=np.float64), {},
                 {"ridge_penalty": chosen, "validation_mse": errors}, task="regression")
