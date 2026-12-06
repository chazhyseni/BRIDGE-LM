from __future__ import annotations

from collections import Counter

import numpy as np
import pytest

from bridge.intervals import Interval, covered_bases, merge_spans, read_bed, write_bed
from bridge.sequence import (
    dinucleotide_shuffle,
    encode_bases,
    gc_fraction,
    n_fraction,
    normalize,
    read_fasta,
    reverse_complement,
    write_fasta,
)


def test_normalize_maps_case_and_ambiguity_codes():
    assert normalize("acgtRYn u\n") == "ACGTNNNN"


def test_normalize_rejects_non_nucleotides():
    with pytest.raises(ValueError):
        normalize("ACGT*")
    with pytest.raises(ValueError):
        normalize("ACGE")


def test_reverse_complement_is_an_involution():
    seq = "AACGTNGGT"
    assert reverse_complement(seq) == "ACCNACGTT"
    assert reverse_complement(reverse_complement(seq)) == seq


def test_composition_helpers():
    assert encode_bases("ACGTN").tolist() == [0, 1, 2, 3, 4]
    assert gc_fraction("GGCCAATTNN") == 0.5
    assert np.isnan(gc_fraction("NNN"))
    assert n_fraction("ACNN") == 0.5


def _dinucleotides(seq):
    return Counter(seq[i : i + 2] for i in range(len(seq) - 1))


def test_dinucleotide_shuffle_preserves_dinucleotide_counts(rng):
    seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, 400)])
    shuffled = dinucleotide_shuffle(seq, rng)
    assert shuffled != seq
    assert len(shuffled) == len(seq)
    assert shuffled[0] == seq[0] and shuffled[-1] == seq[-1]
    assert _dinucleotides(shuffled) == _dinucleotides(seq)


def test_dinucleotide_shuffle_is_fast_on_low_complexity_and_unbiased(rng):
    blocks = "A" * 1000 + "C" * 1000 + "G" * 1000 + "T" * 1000
    assert dinucleotide_shuffle(blocks, rng) == blocks  # the only arrangement with these dinucleotides
    # "ACAGATA" has exactly six dinucleotide-preserving arrangements; all must be equally likely.
    counts = Counter(dinucleotide_shuffle("ACAGATA", rng) for _ in range(3000))
    assert len(counts) == 6 and all(_dinucleotides(s) == _dinucleotides("ACAGATA") for s in counts)
    assert min(counts.values()) > 400


def test_dinucleotide_shuffle_handles_degenerate_input(rng):
    assert dinucleotide_shuffle("A", rng) == "A"
    assert dinucleotide_shuffle("AAAAAA", rng) == "AAAAAA"
    out = dinucleotide_shuffle("ACGTNNACGTACGGT", rng)
    assert Counter(out) == Counter("ACGTNNACGTACGGT")


def test_fasta_round_trip_including_gzip(tmp_path):
    records = [("chr1", "ACGT" * 50), ("chr2", "NNACGT")]
    for name in ("a.fa", "a.fa.gz"):
        write_fasta(tmp_path / name, records, width=7)
        assert list(read_fasta(tmp_path / name)) == records


def test_fasta_header_uses_first_token_and_rejects_headerless_data(tmp_path):
    path = tmp_path / "x.fa"
    path.write_text(">seq1 some description\nacgt\nRY\n")
    assert list(read_fasta(path)) == [("seq1", "ACGTNN")]
    path.write_text("ACGT\n>late\nAC\n")
    with pytest.raises(ValueError):
        list(read_fasta(path))


def test_interval_validation_and_overlap():
    with pytest.raises(ValueError):
        Interval("chr1", 5, 5)
    a, b = Interval("chr1", 0, 10), Interval("chr1", 6, 20)
    assert a.overlap(b) == 4 and len(b) == 14
    assert a.overlap(Interval("chr2", 0, 10)) == 0


def test_merge_spans_and_covered_bases():
    assert merge_spans([(10, 20), (0, 5), (18, 30), (40, 50)]) == [(0, 5), (10, 30), (40, 50)]
    assert merge_spans([(0, 5), (8, 10)], gap=3) == [(0, 10)]
    assert merge_spans([(0, 5), (9, 10)], gap=3) == [(0, 5), (9, 10)]
    assert covered_bases([Interval("c", 0, 10), Interval("c", 5, 15), Interval("d", 0, 1)]) == 16


def test_bed_round_trip_and_errors(tmp_path):
    path = tmp_path / "x.bed"
    intervals = [Interval("chr1", 0, 10, "enhancer", 5.0, "+"), Interval("chr2", 3, 4)]
    write_bed(path, intervals)
    assert read_bed(path) == intervals
    path.write_text("track name=x\n# comment\nchr1 5 9\n")
    assert read_bed(path) == [Interval("chr1", 5, 9)]
    path.write_text("chr1\t9\t5\n")
    with pytest.raises(ValueError, match="x.bed:1"):
        read_bed(path)
