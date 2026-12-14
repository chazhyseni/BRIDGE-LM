"""Training of detectors and their comparison with the composition baseline.

Every detector trained on a learned encoder is evaluated on the held-out test
split next to (i) a k-mer probe fitted on the same examples and (ii) a probe
on k-mer features concatenated with the encoder embedding. The paired
differences answer the question that matters before deploying a foundation
model: does it add anything to sequence composition on this task?

Targets come in three forms, matching the probe tasks: a vector of class
indices (``multiclass``), an ``(n, n_labels)`` matrix of 1/0/-1
(``multilabel``) and an ``(n, n_targets)`` matrix of values with ``nan`` for
missing (``regression``).
"""

from __future__ import annotations

import hashlib
import logging
from importlib import metadata
from pathlib import Path
from typing import Any, Iterator, Sequence

import numpy as np

from .adapt import adapt_probe
from .datasets import Table, encode_labels, encode_multilabel, leakage
from .encoders import KmerEncoder, WindowEncoder, embed_cached, encoder_info
from .metrics import auprc, auroc, classification_report, paired_delta, pearson, regression_report
from .probe import Probe, fit_multilabel_probe, fit_probe, fit_regression_probe, probe_from_head

logger = logging.getLogger(__name__)
SPLITS = ("train", "val", "test")


def versions() -> dict[str, str]:
    out = {}
    for package in ("bridge-lm", "numpy", "scikit-learn", "torch", "transformers"):
        try:
            out[package] = metadata.version(package)
        except metadata.PackageNotFoundError:
            continue
    return out


def digest(sequences: Sequence[str], labels: Sequence[Any]) -> str:
    sha = hashlib.sha256()
    for seq, label in zip(sequences, labels):
        sha.update(f"{seq}\t{label}\n".encode())
    return sha.hexdigest()


def fit_task(task: str, x: dict[str, np.ndarray], t: dict[str, np.ndarray], classes: Sequence[str],
             screen_recall: float = 0.95, prevalence: float | None = None) -> Probe:
    """Fit the probe of ``task`` on the training split and tune it on the validation split."""
    if task == "regression":
        if prevalence is not None:
            raise ValueError("a prevalence applies to classifiers, not to regression detectors")
        return fit_regression_probe(x["train"], t["train"], x["val"], t["val"], classes)
    fit = fit_multilabel_probe if task == "multilabel" else fit_probe
    return fit(x["train"], t["train"], x["val"], t["val"], classes, screen_recall=screen_recall,
               prevalence=prevalence)


def task_report(probe: Probe, t: np.ndarray, scores: np.ndarray, n_boot: int, seed: int) -> dict[str, Any]:
    if probe.is_regression:
        return regression_report(t, scores, probe.classes, n_boot, seed)
    return classification_report(t, scores, probe.classes, probe.thresholds, n_boot, seed,
                                 probe.meta.get("prevalence"))


def output_columns(probe: Probe, t: np.ndarray) -> Iterator[tuple[int, str, np.ndarray, np.ndarray]]:
    """For every output: its score column, name, the rows with a known target, and the target of those rows."""
    for position, name in enumerate(probe.outputs):
        if probe.is_regression:
            known = np.isfinite(t[:, position])
            yield position, name, known, t[known, position]
        elif t.ndim == 1:
            yield position + 1, name, np.ones(len(t), dtype=bool), t == position + 1
        else:
            known = t[:, position] >= 0
            yield position + 1, name, known, t[known, position] == 1


def example_counts(probe: Probe, t: np.ndarray) -> dict[str, int]:
    if not probe.is_regression and t.ndim == 1:
        return {name: int(np.sum(t == i)) for i, name in enumerate(probe.classes)}
    counts = {"rows": int(len(t))}
    for _, name, known, truth in output_columns(probe, t):
        counts[name] = int(known.sum()) if probe.is_regression else int(truth.sum())
    return counts


def compare_with_kmer(probe: Probe, kmer: dict[str, np.ndarray], x: dict[str, np.ndarray], t: dict[str, np.ndarray],
                      scores_test: np.ndarray, n_boot: int, seed: int, joint: bool = True) -> dict[str, Any]:
    """Test-set comparison of the encoder probe with a k-mer probe and, with ``joint``, a k-mer+encoder probe."""
    kmer_test = fit_task(probe.task, kmer, t, probe.classes).scores(kmer["test"])
    both_test = None
    if joint:
        both = {split: np.hstack([kmer[split], x[split]]) for split in SPLITS}
        both_test = fit_task(probe.task, both, t, probe.classes).scores(both["test"])
    key = "targets" if probe.is_regression else "classes"
    metric, label = (pearson, "pearson") if probe.is_regression else (auprc, "auprc")
    out: dict[str, Any] = {"features": "canonical 6-mer frequencies", key: {}}
    for column, name, known, truth in output_columns(probe, t["test"]):
        if not known.any():  # an output without any known test value has nothing to compare
            continue
        ours, base = scores_test[known, column], kmer_test[known, column]
        entry = {f"kmer_{label}": metric(truth, base)}
        if not probe.is_regression:
            entry["kmer_auroc"] = auroc(truth, base)
        entry[f"encoder_minus_kmer_{label}"] = paired_delta(truth, base, ours, metric, n_boot, seed)
        if both_test is not None:
            entry[f"kmer_plus_encoder_minus_kmer_{label}"] = paired_delta(truth, base, both_test[known, column],
                                                                        metric, n_boot, seed)
        out[key][name] = entry
    return out


def finish(probe: Probe, x: dict[str, np.ndarray], t: dict[str, np.ndarray], kmer: dict[str, np.ndarray] | None,
           meta: dict[str, Any], n_boot: int, seed: int) -> Probe:
    """Attach held-out metrics, the baseline comparison and provenance to a fitted probe."""
    scores_test = probe.scores(x["test"])
    metrics: dict[str, Any] = {
        "validation": task_report(probe, t["val"], probe.scores(x["val"]), 0, seed),
        "test": task_report(probe, t["test"], scores_test, n_boot, seed),
    }
    if kmer is not None:
        metrics["baseline"] = compare_with_kmer(probe, kmer, x, t, scores_test, n_boot, seed)
    probe.meta.update(meta)
    probe.meta["metrics"] = metrics
    probe.meta["examples"] = {split: example_counts(probe, t[split]) for split in SPLITS}
    probe.meta["versions"] = versions()
    probe.meta["seed"] = seed
    return probe


def table_targets(table: Table, classes: Sequence[str], task: str) -> np.ndarray:
    """Targets of a window table in the form ``task`` expects."""
    if task == "regression":
        if table.targets is None or table.target_names != list(classes):
            raise ValueError(f"the table does not provide the numeric target columns {list(classes)}")
        return table.targets
    return encode_multilabel(table.labels, classes) if task == "multilabel" else encode_labels(table.labels, classes)


def shared_groups(table: Table) -> int | None:
    """Number of groups that occur in more than one split (``None`` without a group column)."""
    if table.groups is None or table.splits is None:
        return None
    owners: dict[str, set[str]] = {}
    for group, split in zip(table.groups, table.splits):
        owners.setdefault(group, set()).add(split)
    return sum(1 for splits_of_group in owners.values() if len(splits_of_group) > 1)


def train_window_probe(encoder: WindowEncoder, table: Table, classes: Sequence[str],
                       cache_dir: str | Path | None = None, n_boot: int = 1000, seed: int = 0,
                       screen_recall: float = 0.95, baseline: bool = True, task: str = "multiclass",
                       prevalence: float | None = None, start: Probe | None = None,
                       head: tuple[np.ndarray, np.ndarray] | None = None) -> Probe:
    """Train and evaluate a window detector from a table with train/val/test splits.

    ``classes`` is the background class followed by the positive classes or
    labels, or the target column names for ``task="regression"``. With
    ``prevalence`` the call thresholds are chosen for sequence in which that
    fraction of windows is positive, instead of for the class balance of the
    validation split; this assumes the table's background windows resemble
    the sequence that will be scanned. With ``start``, a detector of the same
    encoder and classes, the probe is adapted from it (:func:`adapt_probe`)
    instead of being fitted from nothing. With ``head``, the weights and
    intercepts of an output layer trained together with the encoder, these
    are the probe and only its thresholds are chosen here.
    """
    encoder_info(encoder.name)  # the saved detector must be able to rebuild its encoder
    if table.splits is None:
        raise ValueError("the table needs a train/val/test split assignment")
    parts = {split: table.split(split) for split in SPLITS}
    for split, part in parts.items():
        if not len(part):
            raise ValueError(f"the {split} split is empty")
    shared = shared_groups(table)
    if shared:
        logger.warning("%d group(s) occur in more than one split; the test split is not group-held-out", shared)
    lengths = np.array([len(s) for s in parts["train"].sequences])
    window = int(np.median(lengths)) - 2 * encoder.flank  # the table's sequences include the flanks
    if window < 1:
        raise ValueError(f"training windows of {int(np.median(lengths))} bp leave nothing between two flanks of "
                         f"{encoder.flank} bp; the table needs windows of the scanned length plus both flanks")
    if lengths.min() != lengths.max():
        logger.warning("training windows vary in length (%d-%d bp); scanning will use %d bp windows",
                       lengths.min(), lengths.max(), window)
    t = {split: table_targets(part, classes, task) for split, part in parts.items()}
    # an output layer trained with the encoder needs no training embeddings, unless the baseline is joined to them
    needed = [split for split in SPLITS if split != "train" or head is None or baseline]
    x = {split: embed_cached(encoder, parts[split].sequences, cache_dir) for split in needed}
    if head is not None:
        probe = probe_from_head(classes, *head, x["val"], t["val"], task, screen_recall, prevalence)
    elif start is None:
        probe = fit_task(task, x, t, classes, screen_recall, prevalence)
    else:
        if task != "multiclass" or list(classes) != start.classes or start.meta.get("encoder") != encoder.spec():
            raise ValueError("a detector is adapted with its own encoder to tables of its own two classes "
                             f"({', '.join(start.classes)})")
        n_positive = int(np.sum(t["train"] == 1) + np.sum(t["val"] == 1))
        if n_positive < 30:  # measured on held-out species: 8 labelled elements moved precision by -0.08 to +0.07
            logger.warning("%d labelled %s windows are few to adapt a detector with; about 30 or more were needed "
                           "for a consistent gain", n_positive, classes[1])
        probe = adapt_probe(start, x["train"], t["train"], x["val"], t["val"], screen_recall=screen_recall,
                            prevalence=prevalence, seed=seed)
        probe.meta["adaptation"]["from"] = {key: start.meta[key] for key in ("data_sha256", "species")
                                            if key in start.meta}

    kmer = None
    if baseline and not isinstance(encoder, KmerEncoder):
        reference = KmerEncoder()
        kmer = {split: reference.embed(part.sequences) for split, part in parts.items()}
    meta: dict[str, Any] = {
        "mode": "window",
        "encoder": encoder.spec(),
        "window": window,
        "window_range": [int(lengths.min()), int(lengths.max())] if not encoder.flank else [window, window],
        "data_sha256": {split: digest(part.sequences, part.labels if task != "regression" else t[split].tolist())
                        for split, part in parts.items()},
        "leakage": {
            "val_in_train": leakage(parts["train"].sequences, parts["val"].sequences),
            "test_in_train": leakage(parts["train"].sequences, parts["test"].sequences),
            "test_in_val": leakage(parts["val"].sequences, parts["test"].sequences),
        },
        "grouped_split": shared == 0,
        "groups_shared_between_splits": shared,
    }
    if encoder.flank:  # the training rows hold each window with its flanks
        meta["input_range"] = [int(lengths.min()), int(lengths.max())]
    if table.species is not None:
        meta["species"] = {split: sorted(set(part.species or [])) for split, part in parts.items()}
    return finish(probe, x, t, kmer, meta, n_boot, seed)
