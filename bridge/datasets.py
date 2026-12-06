"""Labelled window tables: reading, de-duplication, splitting and leakage checks.

A table is a CSV or TSV file with a header and the columns ``sequence`` and
``label``. Optional columns: ``group`` (for example chromosome or homology
cluster), ``species``, ``split`` (``train``/``val``/``test``) and ``name``. A
label may list several labels separated by ``|`` (a multilabel table). A
regression table carries numeric target columns instead of, or next to, the
label.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

from .sequence import _open_text, normalize, reverse_complement

SPLITS = ("train", "val", "test")
LABEL_SEPARATOR = "|"
UNKNOWN_PREFIX = "?"
_MISSING = {"", "na", "nan", "none", "null", "."}
_SPLIT_ALIASES = {"dev": "val", "valid": "val", "validation": "val", "training": "train", "testing": "test"}


_MAX_FIELD = 2**31 - 1  # long-context encoders take windows far beyond the csv module's 128 kb default


def _checked(handle: Iterable[str], path: Path) -> Iterable[str]:
    """Yield lines, turning decoding problems into errors that name the file."""
    try:
        yield from handle
    except (UnicodeDecodeError, OSError) as exc:
        raise ValueError(f"{path}: cannot read table ({exc})") from exc


@dataclass
class Table:
    """Labelled windows with optional grouping, species, split assignment and numeric targets."""

    sequences: list[str]
    labels: list[str]
    groups: list[str] | None = None
    splits: list[str] | None = None
    names: list[str] = field(default_factory=list)
    species: list[str] | None = None
    targets: np.ndarray | None = None  # (n, n_targets); nan marks a missing value
    target_names: list[str] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.sequences)

    def subset(self, indices: Iterable[int]) -> Table:
        idx = list(indices)

        def take(column):
            return [column[i] for i in idx] if column is not None else None

        return Table(take(self.sequences), take(self.labels), take(self.groups), take(self.splits),
                     take(self.names) if self.names else [], take(self.species),
                     self.targets[idx] if self.targets is not None else None, list(self.target_names))

    def split(self, name: str) -> Table:
        if self.splits is None:
            raise ValueError("the table has no split assignment")
        return self.subset(i for i, s in enumerate(self.splits) if s == name)


def read_table(path: str | Path, background: str = "background", positive: str = "element",
               split: str | None = None, targets: Sequence[str] = ()) -> Table:
    """Read a labelled table.

    Numeric labels ``0`` and ``1`` are renamed to ``background`` and
    ``positive``. ``split`` assigns every row of this file to one split.
    ``targets`` names numeric columns to read as regression targets; the
    ``label`` column is then optional.
    """
    path = Path(path)
    delimiter = "\t" if path.name.replace(".gz", "").endswith((".tsv", ".tab", ".txt")) else ","
    csv.field_size_limit(_MAX_FIELD)
    with _open_text(path) as handle:
        reader = csv.DictReader(_checked(handle, path), delimiter=delimiter)
        fields = set(reader.fieldnames or [])
        required = {"sequence", *targets} if targets else {"sequence", "label"}
        if not required <= fields:
            raise ValueError(f"{path}: expected a header with the columns {sorted(required)}, found {sorted(fields)}")
        table = Table([], [], [] if "group" in fields else None, [] if ("split" in fields or split) else None,
                      species=[] if "species" in fields else None, target_names=list(targets))
        values: list[list[float]] = []
        rows = iter(enumerate(reader, 2))
        while True:
            try:
                lineno, row = next(rows)
            except StopIteration:
                break
            except csv.Error as exc:
                raise ValueError(f"{path}: malformed table ({exc})") from exc
            try:
                seq = normalize(row["sequence"] or "")
            except ValueError as exc:
                raise ValueError(f"{path}:{lineno}: {exc}") from exc
            if not seq:
                raise ValueError(f"{path}:{lineno}: empty sequence")
            label = (row.get("label") or "").strip()
            if not label and not targets:
                raise ValueError(f"{path}:{lineno}: empty label")
            if targets:
                try:
                    values.append([float("nan") if (row[t] or "").strip().lower() in _MISSING else float(row[t])
                                   for t in targets])
                except ValueError as exc:
                    raise ValueError(f"{path}:{lineno}: target columns must be numeric ({exc})") from exc
            table.sequences.append(seq)
            table.labels.append({"0": background, "1": positive}.get(label, label))
            if table.groups is not None:
                table.groups.append((row.get("group") or "").strip())
            if table.species is not None:
                table.species.append((row.get("species") or "").strip())
            if table.splits is not None:
                value = split or (row.get("split") or "").strip().lower()
                value = _SPLIT_ALIASES.get(value, value)
                if value not in SPLITS:
                    raise ValueError(f"{path}:{lineno}: split must be one of {SPLITS}, got {value!r}")
                table.splits.append(value)
            table.names.append((row.get("name") or "").strip())
    if not len(table):
        raise ValueError(f"{path}: no rows")
    if not any(table.names):
        table.names = []
    if targets:
        table.targets = np.asarray(values, dtype=np.float64)
        if np.isinf(table.targets).any():
            raise ValueError(f"{path}: target columns contain infinite values")
    return table


def concat(tables: Sequence[Table]) -> Table:
    """Concatenate tables. A group, species or split column must be in all of the tables or in none; window
    names are kept when every table has them."""
    def shared(column: str) -> list | None:
        present = [getattr(t, column) is not None for t in tables]
        if any(present) and not all(present):
            raise ValueError(f"some tables have a '{column.rstrip('s')}' column and others do not; "
                             "merging them would drop it")
        return [] if all(present) else None

    same_targets = all(t.targets is not None and t.target_names == tables[0].target_names for t in tables)
    out = Table([], [], shared("groups"), shared("splits"), species=shared("species"),
                target_names=list(tables[0].target_names) if same_targets else [])
    for t in tables:
        out.sequences += t.sequences
        out.labels += t.labels
        out.names += t.names if all(table.names for table in tables) else []
        for column in ("groups", "splits", "species"):
            if getattr(out, column) is not None:
                getattr(out, column).extend(getattr(t, column))
    if same_targets:
        out.targets = np.concatenate([t.targets for t in tables])
    return out


def write_table(path: str | Path, table: Table) -> None:
    optional = [("group", table.groups), ("species", table.species), ("split", table.splits),
                ("name", table.names or None)]
    columns = ["sequence", "label"] + [name for name, column in optional if column is not None] + table.target_names
    with _open_text(path, "wt") as handle:
        writer = csv.writer(handle, delimiter="\t" if str(path).replace(".gz", "").endswith(".tsv") else ",",
                            lineterminator="\n")
        writer.writerow(columns)
        for i in range(len(table)):
            row = [table.sequences[i], table.labels[i]] + [column[i] for _, column in optional if column is not None]
            if table.targets is not None:
                row += ["" if np.isnan(v) else repr(float(v)) for v in table.targets[i]]
            writer.writerow(row)


def strand_key(sequence: str) -> str:
    """Strand-independent identity of a sequence."""
    rc = reverse_complement(sequence)
    return sequence if sequence <= rc else rc


def deduplicate(table: Table, by_targets: bool = False) -> tuple[Table, dict[str, int]]:
    """Remove repeated sequences, treating a sequence and its reverse complement as equal.

    The first occurrence is kept. Sequences that occur with more than one label
    are removed entirely, since their label is not a function of the sequence.
    Labels are compared as sets (``a|b`` equals ``b|a``). With ``by_targets``
    (regression tables) the numeric targets are compared instead of the labels.
    """
    first: dict[str, int] = {}
    labels: dict[str, set[Any]] = {}
    for i, seq in enumerate(table.sequences):
        key = strand_key(seq)
        first.setdefault(key, i)
        if by_targets and table.targets is not None:
            value: Any = tuple(None if np.isnan(v) else float(v) for v in table.targets[i])
        else:
            value = tuple(tuple(sorted(part)) for part in label_parts(table.labels[i]))
        labels.setdefault(key, set()).add(value)
    keep = sorted(i for key, i in first.items() if len(labels[key]) == 1)
    conflicting = sum(1 for key in first if len(labels[key]) > 1)
    report = {
        "input": len(table),
        "kept": len(keep),
        "duplicates_removed": len(table) - len(first),
        "conflicting_label_sequences_removed": conflicting,
    }
    return table.subset(keep), report


def assign_splits(table: Table, fractions: tuple[float, float, float] = (0.7, 0.15, 0.15), seed: int = 0) -> list[str]:
    """Assign rows to train/val/test.

    With groups, whole groups are assigned so that no group spans two splits
    (largest groups first, each to the split furthest below its target size,
    and every split receives at least one group).
    Without groups the assignment is random and stratified by label.
    """
    if abs(sum(fractions) - 1) > 1e-9 or min(fractions) <= 0:
        raise ValueError("split fractions must be positive and sum to 1")
    rng = np.random.default_rng(seed)
    n = len(table)
    splits = [""] * n
    if table.groups is not None:
        members: dict[str, list[int]] = {}
        for i, group in enumerate(table.groups):
            members.setdefault(group, []).append(i)
        if len(members) < 3:
            raise ValueError("group-wise splitting needs at least three distinct groups")
        order = sorted(members, key=lambda g: (-len(members[g]), rng.random()))
        filled = [0, 0, 0]
        for position, group in enumerate(order):
            deficit = [fractions[k] - filled[k] / n for k in range(3)]
            empty = [k for k in range(3) if filled[k] == 0]
            if len(order) - position <= len(empty):  # the remaining groups are needed to populate empty splits
                deficit = [deficit[k] if k in empty else -np.inf for k in range(3)]
            target = int(np.argmax(deficit))
            for i in members[group]:
                splits[i] = SPLITS[target]
            filled[target] += len(members[group])
        return splits
    by_label: dict[str, list[int]] = {}
    for i, label in enumerate(table.labels):
        by_label.setdefault(label, []).append(i)
    for indices in by_label.values():
        indices = [indices[j] for j in rng.permutation(len(indices))]
        n_train = int(round(fractions[0] * len(indices)))
        n_val = int(round(fractions[1] * len(indices)))
        for position, i in enumerate(indices):
            splits[i] = "train" if position < n_train else "val" if position < n_train + n_val else "test"
    return splits


def species_splits(table: Table, val: Sequence[str], test: Sequence[str]) -> list[str]:
    """Assign whole species to validation and test; every other species trains."""
    if table.species is None:
        raise ValueError("the table has no 'species' column")
    val, test = set(val), set(test)
    present = set(table.species)
    if not val or not test or val & test:
        raise ValueError("give disjoint, non-empty validation and test species")
    if (val | test) - present:
        raise ValueError(f"species not in the table: {sorted((val | test) - present)} (present: {sorted(present)})")
    if not present - val - test:
        raise ValueError("no species is left for training")
    return ["val" if s in val else "test" if s in test else "train" for s in table.species]


def leakage(train: Sequence[str], other: Sequence[str]) -> int:
    """Number of sequences in ``other`` that also occur (on either strand) in ``train``."""
    seen = {strand_key(seq) for seq in train}
    return sum(1 for seq in other if strand_key(seq) in seen)


def label_parts(label: str) -> tuple[list[str], list[str]]:
    """Labels a row carries and labels marked unknown: ``a|?b`` carries ``a`` and says nothing about ``b``."""
    parts = [part.strip() for part in label.split(LABEL_SEPARATOR) if part.strip()]
    return ([p for p in parts if not p.startswith(UNKNOWN_PREFIX)],
            [p[len(UNKNOWN_PREFIX):].strip() for p in parts if p.startswith(UNKNOWN_PREFIX)])


def label_names(label: str) -> list[str]:
    """The individual labels one row carries (``a|b`` carries two)."""
    return label_parts(label)[0]


def is_multilabel(labels: Iterable[str]) -> bool:
    return any(LABEL_SEPARATOR in label or label.startswith(UNKNOWN_PREFIX) for label in labels)


def encode_labels(labels: Sequence[str], classes: Sequence[str]) -> np.ndarray:
    """Map label names to class indices (mutually exclusive classes)."""
    index = {name: i for i, name in enumerate(classes)}
    unknown = sorted(set(labels) - set(index))
    if unknown:
        hint = "; rows with several labels need a multilabel detector" if is_multilabel(unknown) else ""
        raise ValueError(f"labels not among the probe classes {list(classes)}: {unknown}{hint}")
    return np.array([index[label] for label in labels], dtype=np.int64)


def encode_multilabel(labels: Sequence[str], classes: Sequence[str]) -> np.ndarray:
    """``(n, n_labels)`` matrix of 1 (carried), 0 (not carried) and -1 (``?label``: unknown).

    ``classes[0]`` is the background name, which stands for "none of the labels".
    """
    index = {name: i for i, name in enumerate(classes[1:])}
    out = np.zeros((len(labels), len(index)), dtype=np.int8)
    for row, label in enumerate(labels):
        names, unknown = label_parts(label)
        if classes[0] in names:
            if len(names) > 1:
                raise ValueError(f"a row cannot be both {classes[0]!r} and something else: {label!r}")
            names = []
        elif not names and not unknown:
            raise ValueError(f"labels not among the probe classes {list(classes)}: {[label]}")
        foreign = sorted((set(names) | set(unknown)) - set(index))
        if foreign:
            raise ValueError(f"labels not among the probe classes {list(classes)}: {foreign}")
        if set(names) & set(unknown):
            raise ValueError(f"a label cannot be both carried and unknown: {label!r}")
        out[row, [index[name] for name in names]] = 1
        out[row, [index[name] for name in unknown]] = -1
    return out


def class_order(labels: Iterable[str], background: str, require_background: bool = True) -> list[str]:
    """Class list with the background class first and the rest sorted.

    Mutually exclusive classes need background examples. Independent labels do
    not: there ``background`` only names "none of the labels".
    """
    present = {name for label in labels for name in label_names(label)}
    if require_background and background not in present:
        raise ValueError(f"no rows carry the background label {background!r}; labels present: {sorted(present)}")
    return [background, *sorted(present - {background})]
