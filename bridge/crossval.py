"""Leave-one-group-out evaluation of window detectors.

The question it answers is the one that matters for a genome without
annotations: how well does a detector trained on some species (or clades,
or any other grouping) work on a group it has never seen? Every group is held
out once; a second group is set aside to tune regularisation and thresholds,
and the probe is trained on all remaining groups.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Sequence

import numpy as np

from .datasets import Table
from .encoders import KmerEncoder, WindowEncoder, embed_cached
from .train import SPLITS, compare_with_kmer, fit_task, table_targets, task_report

SUMMARY_METRICS = {"classes": ("auroc", "auprc", "recall", "expected_precision", "top_recall",
                               "top_expected_precision", "average_precision_at_prevalence"),
                   "targets": ("pearson", "spearman")}


def _fold(task: str, classes: Sequence[str], x: np.ndarray, t: np.ndarray, kmer: np.ndarray | None,
          rows: dict[str, np.ndarray], n_boot: int, seed: int, prevalence: float | None) -> dict[str, Any]:
    xf = {split: x[rows[split]] for split in SPLITS}
    tf = {split: t[rows[split]] for split in SPLITS}
    try:
        probe = fit_task(task, xf, tf, classes, prevalence=prevalence)
    except ValueError as exc:  # for example a group without any example of one class
        return {"skipped": str(exc)}
    scores = probe.scores(xf["test"])
    entry = task_report(probe, tf["test"], scores, n_boot, seed)
    if kmer is not None:
        try:
            entry["baseline"] = compare_with_kmer(probe, {split: kmer[rows[split]] for split in SPLITS}, xf, tf,
                                                  scores, n_boot, seed, joint=False)
        except ValueError as exc:
            entry["baseline"] = {"skipped": str(exc)}
    return entry


def _summary(folds: dict[str, dict[str, Any]], key: str) -> dict[str, Any]:
    """Unweighted mean, minimum and maximum of each metric over the held-out groups."""
    out: dict[str, Any] = {}
    names = sorted({name for fold in folds.values() for name in fold.get(key, {})})
    for name in names:
        entry: dict[str, Any] = {}
        for metric in SUMMARY_METRICS[key]:
            values = np.array([fold[key][name].get(metric, np.nan) for fold in folds.values()
                               if name in fold.get(key, {})], dtype=float)
            values = values[np.isfinite(values)]
            if values.size:
                entry[metric] = {"mean": float(values.mean()), "min": float(values.min()), "max": float(values.max()),
                                 "groups": int(values.size)}
        label = "pearson" if key == "targets" else "auprc"
        deltas = np.array([fold["baseline"][key][name][f"encoder_minus_kmer_{label}"]["delta"]
                           for fold in folds.values() if name in fold.get("baseline", {}).get(key, {})], dtype=float)
        deltas = deltas[np.isfinite(deltas)]
        if deltas.size:
            entry[f"encoder_minus_kmer_{label}"] = {"mean": float(deltas.mean()),
                                                    "groups_where_encoder_is_better": int((deltas > 0).sum()),
                                                    "groups": int(deltas.size)}
        out[name] = entry
    return out


def _tunable(t: np.ndarray, task: str, n_classes: int) -> bool:
    """Whether a group holds what is needed to choose regularisation and thresholds for every output."""
    if task == "regression":
        return bool(np.all(np.isfinite(t).sum(axis=0) >= 2))
    if task == "multilabel":
        return bool(np.all((t == 1).any(axis=0) & (t == 0).any(axis=0)))
    return len(np.unique(t)) == n_classes


def cross_validate(encoder: WindowEncoder, table: Table, classes: Sequence[str], task: str = "multiclass",
                   by: str = "species", cache_dir: str | Path | None = None, n_boot: int = 200, seed: int = 0,
                   baseline: bool = True, jobs: int = 1, prevalence: float | None = None) -> dict[str, Any]:
    """Hold out each group of ``table`` in turn and evaluate a probe trained on the others.

    With ``prevalence`` the thresholds are chosen on the validation group for
    that fraction of positives, and each fold reports the recall and the
    precision expected at that prevalence in the held-out group.

    ``by`` is ``"species"`` or ``"group"``. The validation group of a fold is
    the next group in sorted order that is not held out and in which every
    output can be tuned (both outcomes of every label, or two values of every
    target, are known). At least three groups are needed. Groups for which a
    fold cannot be fitted or scored are reported as skipped rather than
    aborting the run.
    """
    column = table.species if by == "species" else table.groups
    if column is None:
        raise ValueError(f"the table has no '{by}' column to hold out by")
    labels = np.asarray(column)
    groups = sorted(set(column))
    if len(groups) < 3:
        raise ValueError(f"leave-one-{by}-out needs at least three distinct values, found {groups}")
    x = embed_cached(encoder, table.sequences, cache_dir)
    if prevalence is not None and task == "regression":
        raise ValueError("a prevalence applies to classifiers, not to regression")
    if prevalence is not None and not 0 < prevalence < 1:
        raise ValueError("prevalence must lie strictly between 0 and 1")
    t = table_targets(table, classes, task)
    kmer = KmerEncoder().embed(table.sequences) if baseline and not isinstance(encoder, KmerEncoder) else None
    plans = []
    tunable = {group: _tunable(t[labels == group], task, len(classes)) for group in groups}
    for position, held_out in enumerate(groups):
        others = [g for g in groups if g != held_out]
        order = others[position % len(others):] + others[: position % len(others)]
        validation = next((g for g in order if tunable[g]), order[0])
        rows = {"test": np.flatnonzero(labels == held_out), "val": np.flatnonzero(labels == validation),
                "train": np.flatnonzero((labels != held_out) & (labels != validation))}
        plans.append((held_out, validation, rows))

    def run(plan):
        return _fold(task, classes, x, t, kmer, plan[2], n_boot, seed, prevalence)

    if jobs > 1:
        from joblib import Parallel, delayed

        results = Parallel(n_jobs=jobs, prefer="threads")(delayed(run)(plan) for plan in plans)
    else:
        results = [run(plan) for plan in plans]
    folds = {held_out: {"validation_group": validation, "n_train": int(len(rows["train"])), **result}
             for (held_out, validation, rows), result in zip(plans, results)}
    key = "targets" if task == "regression" else "classes"
    return {"held_out_by": by, "task": task, "encoder": encoder.spec(), "rows": int(len(table)),
            "prevalence": prevalence,
            "groups": groups, "summary": _summary(folds, key), "folds": folds}
