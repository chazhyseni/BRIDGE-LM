"""DNA sequence primitives: normalisation, reverse complement, composition,
dinucleotide-preserving shuffling and FASTA I/O."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import Iterable, Iterator, TextIO

import numpy as np

BASES = "ACGT"
_IUPAC_AMBIGUOUS = "RYSWKMBDHVNU"
_NORMALISE = str.maketrans(_IUPAC_AMBIGUOUS + _IUPAC_AMBIGUOUS.lower() + "acgt", "N" * 24 + "ACGT")
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
_VALID = frozenset("ACGTN")

# Byte -> base code lookup: A=0, C=1, G=2, T=3, everything else=4.
_CODE_LUT = np.full(256, 4, dtype=np.uint8)
for _i, _b in enumerate(BASES):
    _CODE_LUT[ord(_b)] = _i


def normalize(sequence: str) -> str:
    """Return ``sequence`` upper-cased over the alphabet ``ACGTN``.

    IUPAC ambiguity codes (and ``U``) become ``N``; whitespace is removed.
    Any other character raises ``ValueError`` rather than being silently
    scored.
    """
    seq = "".join(sequence.split()).translate(_NORMALISE)
    invalid = set(seq) - _VALID
    if invalid:
        raise ValueError(f"invalid nucleotide characters: {sorted(invalid)!r}")
    return seq


def reverse_complement(sequence: str) -> str:
    """Reverse complement of a normalised sequence."""
    return sequence.translate(_COMPLEMENT)[::-1]


def encode_bases(sequence: str) -> np.ndarray:
    """Encode a normalised sequence as uint8 codes (A=0, C=1, G=2, T=3, N=4)."""
    return _CODE_LUT[np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)]


def gc_fraction(sequence: str) -> float:
    """G+C fraction over unambiguous bases (``nan`` if there are none)."""
    gc = sequence.count("G") + sequence.count("C")
    at = sequence.count("A") + sequence.count("T")
    return gc / (gc + at) if gc + at else float("nan")


def n_fraction(sequence: str) -> float:
    """Fraction of ambiguous (``N``) positions."""
    return sequence.count("N") / len(sequence) if sequence else 1.0


def dinucleotide_shuffle(sequence: str, rng: np.random.Generator) -> str:
    """Shuffle ``sequence`` while exactly preserving its dinucleotide counts.

    Implements the Altschul-Erickson algorithm: a uniformly random Eulerian
    walk through the dinucleotide multigraph. The first and last characters
    are preserved. Mononucleotide shuffles destroy CpG and other dinucleotide
    structure and make negatives trivially separable; this control does not.
    """
    if len(sequence) < 3:
        return sequence
    successors: dict[str, list[str]] = {}
    for a, b in zip(sequence, sequence[1:]):
        successors.setdefault(a, []).append(b)
    last = sequence[-1]
    vertices = [v for v in successors if v != last]

    # One "exit" (last-used) edge per vertex, forming a random arborescence
    # rooted at `last`. Wilson's loop-erased random walk samples it with
    # probability proportional to the edge multiplicities, which is the
    # distribution the Altschul-Erickson procedure requires, without the
    # unbounded retries of rejection sampling on low-complexity sequences.
    exits: dict[str, str] = {}
    in_tree = {last}
    for v in vertices:
        node = v
        while node not in in_tree:
            exits[node] = successors[node][rng.integers(len(successors[node]))]
            node = exits[node]
        node = v
        while node not in in_tree:
            in_tree.add(node)
            node = exits[node]

    order: dict[str, list[str]] = {}
    for v, succ in successors.items():
        succ = list(succ)
        if v in exits:
            succ.remove(exits[v])
        perm = rng.permutation(len(succ))
        order[v] = [succ[i] for i in perm]
        if v in exits:
            order[v].append(exits[v])

    out = [sequence[0]]
    cursor = dict.fromkeys(order, 0)
    node = sequence[0]
    for _ in range(len(sequence) - 1):
        nxt = order[node][cursor[node]]
        cursor[node] += 1
        out.append(nxt)
        node = nxt
    return "".join(out)


def _open_text(path: str | Path, mode: str = "rt") -> TextIO:
    path = Path(path)
    if path.suffix == ".gz":
        return gzip.open(path, mode)  # type: ignore[return-value]
    return open(path, mode)


def soft_masked(raw: str) -> np.ndarray:
    """Which bases of a FASTA sequence are lower-case, the convention for repeats found by a repeat masker."""
    return np.frombuffer(raw.encode("ascii", "replace"), dtype=np.uint8) >= ord("a")


def read_fasta(path: str | Path, masks: bool = False) -> Iterator[tuple]:
    """Yield ``(name, normalised_sequence)`` for each record of a FASTA file.

    The record name is the header up to the first whitespace. ``.gz`` files
    are read transparently. With ``masks`` each record is
    ``(name, normalised_sequence, soft_masked)``, the last a boolean array
    that marks the lower-case bases.
    """
    def record(name: str, chunks: list[str]) -> tuple:
        raw = "".join("".join(chunks).split())
        return (name, normalize(raw), soft_masked(raw)) if masks else (name, normalize(raw))

    name: str | None = None
    chunks: list[str] = []
    with _open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield record(name, chunks)
                fields = line[1:].split()
                if not fields:
                    raise ValueError(f"{path}: FASTA record with an empty header")
                name = fields[0]
                chunks = []
            elif name is None:
                raise ValueError(f"{path}: sequence data before the first FASTA header")
            else:
                chunks.append(line)
    if name is not None:
        yield record(name, chunks)


def write_fasta(path: str | Path, records: Iterable[tuple[str, str]], width: int = 80) -> None:
    """Write ``(name, sequence)`` records as FASTA."""
    with _open_text(path, "wt") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            for i in range(0, len(seq), width):
                handle.write(seq[i : i + width] + "\n")
