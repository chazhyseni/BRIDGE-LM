from __future__ import annotations

import numpy as np
import pytest

from bridge import datasets
from bridge.genome import (
    Genome,
    coverage_mask,
    element_windows,
    fetch_chunk,
    label_bins,
    overlaps_any,
    sample_background,
    spans_by_chromosome,
)
from bridge.intervals import Interval
from bridge.sequence import gc_fraction, reverse_complement, write_fasta
from bridge.synthetic import random_dna


def test_read_table_formats_labels_and_splits(tmp_path):
    path = tmp_path / "t.csv"
    path.write_text("sequence,label,group,split\nacgt,1,chr1,train\nGGCC,0,chr2,dev\nTTAA,promoter,chr3,test\n")
    table = datasets.read_table(path, positive="enhancer")
    assert table.sequences == ["ACGT", "GGCC", "TTAA"]
    assert table.labels == ["enhancer", "background", "promoter"]
    assert table.groups == ["chr1", "chr2", "chr3"] and table.splits == ["train", "val", "test"]
    assert table.split("val").sequences == ["GGCC"]
    tsv = tmp_path / "t.tsv"
    tsv.write_text("sequence\tlabel\nACGT\t1\n")
    forced = datasets.read_table(tsv, split="test")
    assert forced.splits == ["test"] and forced.groups is None


@pytest.mark.parametrize("content, message", [
    ("seq,label\nACGT,1\n", "sequence"),
    ("sequence,label\nAC!T,1\n", "t.csv:2"),
    ("sequence,label\n,1\n", "empty sequence"),
    ("sequence,label\nACGT,\n", "empty label"),
    ("sequence,label,split\nACGT,1,holdout\n", "split must be"),
    ("sequence,label\n", "no rows"),
])
def test_read_table_reports_malformed_input(tmp_path, content, message):
    path = tmp_path / "t.csv"
    path.write_text(content)
    with pytest.raises(ValueError, match=message):
        datasets.read_table(path)


def test_write_table_round_trip(tmp_path):
    table = datasets.Table(["ACGT", "GGGG"], ["element", "background"], ["a", "b"], ["train", "test"], ["x", "y"])
    datasets.write_table(tmp_path / "out.csv.gz", table)
    back = datasets.read_table(tmp_path / "out.csv.gz")
    assert (back.sequences, back.labels, back.groups, back.splits, back.names) == (
        table.sequences, table.labels, table.groups, table.splits, table.names)


def test_deduplicate_is_strand_aware_and_drops_label_conflicts():
    seq = "AACGTTGCA"
    table = datasets.Table(
        [seq, reverse_complement(seq), "CCCCGGAT", "CCCCGGAT", "TTTTTTTA"],
        ["element", "element", "element", "background", "background"],
    )
    out, report = datasets.deduplicate(table)
    assert out.sequences == [seq, "TTTTTTTA"]
    assert report == {"input": 5, "kept": 2, "duplicates_removed": 2, "conflicting_label_sequences_removed": 1}
    assert datasets.leakage([seq], [reverse_complement(seq), "ACGTACGA"]) == 1


def test_group_split_keeps_groups_intact_and_random_split_is_stratified(rng):
    groups = [f"chr{i}" for i in rng.integers(0, 12, 600)]
    table = datasets.Table(["A"] * 600, ["element"] * 300 + ["background"] * 300, groups)
    splits = datasets.assign_splits(table, seed=1)
    owner = {}
    for group, split in zip(groups, splits):
        assert owner.setdefault(group, split) == split
    assert set(splits) == {"train", "val", "test"}
    assert 0.5 < splits.count("train") / 600 < 0.85

    plain = datasets.Table(["A"] * 200, ["element"] * 100 + ["background"] * 100)
    splits = datasets.assign_splits(plain, (0.6, 0.2, 0.2), seed=0)
    for label_slice in (slice(0, 100), slice(100, 200)):
        assert [splits[label_slice].count(s) for s in ("train", "val", "test")] == [60, 20, 20]
    with pytest.raises(ValueError):
        datasets.assign_splits(datasets.Table(["A"] * 4, ["x"] * 4, ["g1", "g1", "g2", "g2"]))
    for n_groups in (3, 4, 5):  # every split is populated even with very few groups
        n = 2 * n_groups
        few = datasets.Table(["A"] * n, ["x"] * n, [f"g{i // 2}" for i in range(n)])
        assert set(datasets.assign_splits(few)) == {"train", "val", "test"}
    with pytest.raises(ValueError):
        datasets.assign_splits(plain, (0.5, 0.5, 0.5))


def test_label_encoding_and_class_order():
    assert datasets.class_order(["p", "background", "e", "p"], "background") == ["background", "e", "p"]
    with pytest.raises(ValueError, match="background"):
        datasets.class_order(["p", "e"], "background")
    assert datasets.encode_labels(["e", "background"], ["background", "e"]).tolist() == [1, 0]
    with pytest.raises(ValueError, match="not among"):
        datasets.encode_labels(["zzz"], ["background", "e"])


@pytest.fixture
def genome(tmp_path, rng):
    sequences = {"chr1": random_dna(5000, rng), "chr2": "N" * 200 + random_dna(2800, rng), "tiny": "ACGT"}
    write_fasta(tmp_path / "g.fa", sequences.items())
    g = Genome(tmp_path / "g.fa")
    g.sequences = sequences
    yield g
    g.close()


def test_genome_fetch_pads_outside_the_chromosome(genome):
    seq = genome.sequences["chr1"]
    assert genome.lengths == {"chr1": 5000, "chr2": 3000, "tiny": 4}
    assert genome.fetch("chr1", 10, 50) == seq[10:50]
    assert genome.fetch("chr1", -5, 5) == "N" * 5 + seq[:5]
    assert genome.fetch("chr1", 4995, 5010) == seq[4995:] + "N" * 10
    assert genome.fetch("chr1", -20, -10) == "N" * 10
    assert genome.fetch("chr1", 6000, 6007) == "N" * 7
    assert genome.fetch("tiny", -3, 9) == "NNNACGTNNNNN"
    with pytest.raises(KeyError):
        genome.fetch("chrX", 0, 10)
    with pytest.raises(ValueError):
        genome.fetch("chr1", 10, 10)
    assert fetch_chunk(genome, "chr1", 0, 100, 20) == "N" * 20 + seq[:80]


def test_span_queries():
    spans = spans_by_chromosome([Interval("c", 100, 200), Interval("c", 150, 300), Interval("c", 500, 600)], flank=10)
    assert spans == {"c": [(90, 310), (490, 610)]}
    s = spans["c"]
    assert overlaps_any(s, 300, 320) and overlaps_any(s, 0, 91) and overlaps_any(s, 400, 2000)
    assert not overlaps_any(s, 310, 490) and not overlaps_any(s, 0, 90) and not overlaps_any(s, 610, 700)
    mask = coverage_mask(s, 300, 500)
    assert mask.sum() == 20 and mask[:10].all() and mask[-10:].all()


def test_element_windows_are_centred_and_skip_edges(genome):
    elements = [Interval("chr1", 1000, 1100), Interval("chr1", 0, 40), Interval("chr2", 150, 250), Interval("x", 0, 9)]
    rows = element_windows(genome, elements, "enhancer", window=200)
    assert [r.name for r in rows] == ["chr1:950-1150"]  # edge window dropped, N-rich window dropped
    assert rows[0].sequence == genome.sequences["chr1"][950:1150] and rows[0].group == "chr1"


def test_background_sampling_avoids_elements_and_matches_gc(genome, rng):
    elements = [Interval("chr1", s, s + 200) for s in range(500, 4500, 800)]
    positives = element_windows(genome, elements, "e", window=200)
    exclude = spans_by_chromosome(elements, flank=200)
    targets = [gc_fraction(r.sequence) for r in positives]
    rows, missing = sample_background(genome, exclude, 200, targets, ratio=2.0, rng=rng, chromosomes=["chr1"])
    assert len(rows) + missing == 2 * len(positives) and missing == 0
    for row in rows:
        start = int(row.name.split(":")[1].split("-")[0])
        assert not overlaps_any(exclude["chr1"], start, start + 200)
        assert row.sequence == genome.sequences["chr1"][start : start + 200] and row.label == "background"
    bins = lambda values: np.bincount((np.array(values) / 0.05).astype(int), minlength=20)  # noqa: E731
    np.testing.assert_array_equal(bins([gc_fraction(r.sequence) for r in rows]), 2 * bins(targets))
    with pytest.raises(ValueError):
        sample_background(genome, {}, 200, targets, 1.0, rng, chromosomes=["tiny"])


def test_background_sampling_reports_unmatchable_windows(genome, rng):
    rows, missing = sample_background(genome, {}, 200, [0.99, 0.99], 1.0, rng, chromosomes=["chr1"],
                                      max_attempts_factor=20)
    assert rows == [] and missing == 2
    # without G+C matching the same request is met by a uniform sample of the sequence outside the excluded spans
    exclude = {"chr1": [(0, 2000)]}
    rows, missing = sample_background(genome, exclude, 200, [0.99, 0.99, 0.2], 2.0, rng, chromosomes=["chr1"],
                                      match_gc=False)
    assert len(rows) == 6 and missing == 0
    assert all(int(row.name.split(":")[1].split("-")[0]) >= 2000 for row in rows)


def test_label_bins_rules():
    spans = [[(16, 40)], [(60, 64)]]  # class 1 and class 2
    core = "A" * 40 + "N" * 8 + "A" * 32
    labels = label_bins(1000, 0, 10, 8, spans, core)
    #  bins: 0-8 bg, 8-16 bg, 16-24/24-32/32-40 class 1, 40-48 N-rich, 48-56 bg, 56-64 half class 2, 64+ bg
    assert labels.tolist() == [0, 0, 1, 1, 1, -1, 0, 2, 0, 0]
    partial = label_bins(1000, 0, 2, 8, [[(6, 9)]], "A" * 16)
    assert partial.tolist() == [-1, -1]
    past_end = label_bins(20, 8, 2, 8, [[]], "A" * 12 + "N" * 4)
    assert past_end.tolist() == [0, -1]
