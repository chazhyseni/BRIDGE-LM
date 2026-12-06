"""Adapting a detector to labelled windows of a genome it was not trained on.

A detector trained on other species carries what transfers between genomes;
a few labelled windows of the new genome carry what does not. Fitting an
ordinary probe on the few windows alone discards the first, and applying the
detector unchanged ignores the second. Here the detector's weights are the
starting point and the centre of the penalty of a logistic regression on the
new windows, and cross-validation decides how far to move from them.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np

from .probe import Probe, _calibrate, _sigmoid, _standardise, fit_probe


def _shift(z: np.ndarray, y: np.ndarray, w0: np.ndarray, b0: float, strength: float) -> tuple[np.ndarray, float]:
    """Minimise ``sum logloss(z w + b) + ||w - w0||^2 / (2 strength)`` over ``w`` and ``b``.

    With a strength of 0 the direction of ``w0`` is kept and only its length
    and the intercept are fitted. The length may shrink to a twentieth but not
    grow: a few windows that ``w0`` happens to separate would otherwise
    inflate it until the probabilities saturate at 0 and 1 and no longer rank
    anything.
    """
    from scipy.optimize import minimize

    sign = np.where(y, -1.0, 1.0)
    if not strength:
        along = z @ w0

        def rescale(theta: np.ndarray) -> tuple[float, np.ndarray]:
            margin = sign * (theta[0] * along + theta[1])
            slope = sign * _sigmoid(margin)  # derivative of log(1 + exp(margin)) with respect to the logit
            return np.logaddexp(0.0, margin).sum(), np.array([slope @ along, slope.sum()])

        factor, intercept = minimize(rescale, np.array([1.0, b0]), jac=True, method="L-BFGS-B",
                                     bounds=[(0.05, 1.0), (None, None)]).x
        return factor * w0, float(intercept)

    def objective(theta: np.ndarray) -> tuple[float, np.ndarray]:
        margin = sign * (z @ (w0 + theta[:-1]) + theta[-1])
        slope = sign * _sigmoid(margin)
        return (np.logaddexp(0.0, margin).sum() + theta[:-1] @ theta[:-1] / (2 * strength),
                np.r_[z.T @ slope + theta[:-1] / strength, slope.sum()])

    theta = minimize(objective, np.r_[np.zeros(len(w0)), b0], jac=True, method="L-BFGS-B", options={"maxiter": 500}).x
    return w0 + theta[:-1], float(theta[-1])


def adapt_probe(base: Probe, x_train: np.ndarray, y_train: np.ndarray, x_val: np.ndarray, y_val: np.ndarray,
                strengths: Sequence[float] = (1e-4, 1e-3, 1e-2, 1e-1, 1.0),
                regularization: Sequence[float] = (0.01, 0.1, 1.0, 10.0), screen_recall: float = 0.95,
                prevalence: float | None = None, seed: int = 0) -> Probe:
    """Adapt a detector of one positive class to labelled windows of a genome it was not trained on.

    The weights are refitted on the training split with a penalty on their
    distance from the weights of ``base`` rather than from zero, so that a
    few dozen labelled windows shift a detector trained on other species
    instead of replacing it. The candidates are ``base`` recalibrated (the
    length of its weight vector and its intercept refitted, its ranking of
    windows unchanged: ``"0"``), one fit per penalty strength around the
    recalibrated weights (weak to strong departure), and an ordinary probe on
    the new windows alone per value of ``regularization`` (``"fresh C=..."``).
    Their log loss is cross-validated over the training and validation
    windows together, and of the candidates that are not worse than the best
    one by more than one standard error of the paired difference, the one
    that departs least from ``base`` is chosen (the order above): a handful
    of windows cannot overturn a detector trained on thousands, a few hundred
    can. It is fitted on the training split, and its thresholds are chosen on
    the validation split as in :func:`fit_probe`. Recalibrating first keeps a
    detector that ranks the new windows well from being discarded because its
    probabilities are off.
    """
    from sklearn.linear_model import LogisticRegression

    if base.task != "multiclass" or len(base.classes) != 2:
        raise ValueError("only a detector of one positive class can be adapted")
    y_train, y_val = np.asarray(y_train) == 1, np.asarray(y_val) == 1
    for name, y in (("training", y_train), ("validation", y_val)):
        if y.all() or not y.any():
            raise ValueError(f"the {name} split needs examples of {base.classes[0]} and of {base.classes[1]}")
    x_train, x_val = np.asarray(x_train, dtype=np.float64), np.asarray(x_val, dtype=np.float64)
    if not (np.isfinite(x_train).all() and np.isfinite(x_val).all()):
        raise ValueError("embeddings contain non-finite values")
    w0, b0 = base.coef[0], float(base.intercept[0])

    def shifted(x: np.ndarray, y: np.ndarray) -> dict[str, tuple[np.ndarray, float]]:
        z = (x - base.mean) / base.scale
        fits = {"0": _shift(z, y, w0, b0, 0.0)}
        fits.update({f"{strength:g}": _shift(z, y, *fits["0"], strength) for strength in strengths})
        return fits

    def loss(y: np.ndarray, logit: np.ndarray) -> np.ndarray:
        return np.logaddexp(0.0, np.where(y, -1.0, 1.0) * logit)

    x, y = np.vstack([x_train, x_val]), np.r_[y_train, y_val]
    n_folds = int(min(5, y.sum(), (~y).sum()))
    fold = np.empty(len(y), dtype=int)  # stratified: each class dealt round the folds in random order
    rng = np.random.default_rng(seed)
    for rows in (np.flatnonzero(y), np.flatnonzero(~y)):
        fold[rng.permutation(rows)] = np.arange(len(rows)) % n_folds
    names = ["0", *(f"{strength:g}" for strength in strengths), *(f"fresh C={c:g}" for c in sorted(regularization))]
    each = {name: np.empty(len(y)) for name in names}  # the loss of every window when it was held out
    for held in range(n_folds):
        rest, out = fold != held, fold == held
        z_out = (x[out] - base.mean) / base.scale
        for name, (w, b) in shifted(x[rest], y[rest]).items():
            each[name][out] = loss(y[out], z_out @ w + b)
        mean, scale, z_rest, z_own = _standardise(x[rest], x[out])
        for c in regularization:
            model = LogisticRegression(C=c, max_iter=2000).fit(z_rest, y[rest])
            each[f"fresh C={c:g}"][out] = loss(y[out], model.decision_function(z_own))
    losses = {name: float(each[name].mean()) for name in names}
    best = each[min(losses, key=losses.get)]
    chosen = next(name for name in names
                  if (each[name] - best).mean() <= (each[name] - best).std() / np.sqrt(len(y)))
    if chosen.startswith("fresh"):
        probe = fit_probe(x_train, y_train.astype(int), x_val, y_val.astype(int), base.classes,
                          regularization=(float(chosen.split("=")[1]),), screen_recall=screen_recall,
                          prevalence=prevalence)
    else:
        w, b = shifted(x_train, y_train)[chosen]
        probe = Probe(list(base.classes), base.mean, base.scale, w[None], np.array([b]), {}, {})
        _calibrate(probe, base.classes[1], y_val, probe.predict_proba(x_val)[:, 1], screen_recall, prevalence)
    probe.meta["adaptation"] = {"chosen": chosen, "cross_validated_log_loss": losses, "folds": n_folds}
    return probe
