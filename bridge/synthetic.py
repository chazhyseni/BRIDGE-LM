"""Synthetic data with a known answer.

Background is random DNA; "elements" are stretches densely seeded with a small
set of motifs. The data carries no biology. It exists so that an installation,
an encoder or a full train-scan-evaluate cycle can be verified end to end
against ground truth without downloading anything.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .datasets import Table
from .intervals import Interval
from .sequence import write_fasta

MOTIFS = ("TGACTCA", "CACGTG", "GGGCGG", "TATAAA")


def random_dna(length: int, rng: np.random.Generator) -> str:
    return "".join(np.array(list("ACGT"))[rng.integers(0, 4, size=length)])


def plant(sequence: str, rng: np.random.Generator, spacing: int = 20) -> str:
    """Overwrite ``sequence`` with a motif roughly every ``spacing`` bp."""
    chars = list(sequence)
    position = int(rng.integers(0, spacing))
    while position < len(chars):
        motif = MOTIFS[int(rng.integers(len(MOTIFS)))]
        if position + len(motif) <= len(chars):
            chars[position : position + len(motif)] = motif
        position += len(motif) + int(rng.integers(spacing // 2, spacing * 3 // 2 + 1))
    return "".join(chars)


def window_table(n_per_class: int = 300, window: int = 240, seed: int = 0, label: str = "element") -> Table:
    """A balanced table of planted and background windows with train/val/test splits."""
    rng = np.random.default_rng(seed)
    sequences, labels, splits = [], [], []
    for i in range(2 * n_per_class):
        positive = i % 2 == 0
        seq = random_dna(window, rng)
        sequences.append(plant(seq, rng) if positive else seq)
        labels.append(label if positive else "background")
        fraction = (i // 2) / n_per_class
        splits.append("train" if fraction < 0.6 else "val" if fraction < 0.8 else "test")
    return Table(sequences, labels, None, splits)


def genome(lengths: dict[str, int], element_length: int = 320, spacing: int = 8000, seed: int = 0,
           label: str = "element") -> tuple[dict[str, str], list[Interval]]:
    """Random chromosomes with planted elements every ``spacing`` bp (jittered); returns sequences and truth."""
    rng = np.random.default_rng(seed)
    sequences: dict[str, str] = {}
    truth: list[Interval] = []
    for chrom, length in lengths.items():
        seq = random_dna(length, rng)
        start = spacing // 2
        while start + element_length < length - spacing // 4:
            seq = seq[:start] + plant(seq[start : start + element_length], rng) + seq[start + element_length :]
            truth.append(Interval(chrom, start, start + element_length, label))
            start += spacing + int(rng.integers(-spacing // 8, spacing // 8 + 1))
        sequences[chrom] = seq
    return sequences, truth


def write_genome(path: str | Path, sequences: dict[str, str]) -> None:
    write_fasta(path, sequences.items())
