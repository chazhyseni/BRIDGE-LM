"""Multilabel and regression probes, species-held-out evaluation and signal tracks."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest
from conftest import GCBinEncoder, GCEncoder

from bridge import datasets, synthetic
from bridge.cli import main
from bridge.crossval import cross_validate
from bridge.datasets import Table
from bridge.encoders import build_encoder
from bridge.genome import label_bins_multilabel
from bridge.intervals import Interval, write_bed
from bridge.metrics import classification_report, pearson, regression_report, spearman
from bridge.probe import Probe, fit_multilabel_probe, fit_regression_probe
from bridge.scan import Detector, ScanConfig, Track, call_elements, scan_sequence
from bridge.signal import SignalTrack


def run(capsys, *argv):
    code = main([str(a) for a in argv])
    captured = capsys.readouterr()
    return code, captured.out, captured.err


def gc(sequence: str) -> float:
    return (sequence.count("G") + sequence.count("C")) / len(sequence)


def biased_dna(length: int, gc_content: float, rng) -> str:
    p = [(1 - gc_content) / 2, gc_content / 2, gc_content / 2, (1 - gc_content) / 2]
    return "".join(np.array(list("ACGT"))[rng.choice(4, size=length, p=p)])


def two_feature_rows(n: int, rng, window: int = 240):
    """Windows with two independent properties: planted motifs ("motif") and high G+C ("rich")."""
    sequences, labels = [], []
    for i in range(n):
        motif, rich = bool(i % 2), bool((i // 2) % 2)
        seq = biased_dna(window, 0.62 if rich else 0.38, rng)
        sequences.append(synthetic.plant(seq, rng) if motif else seq)
        labels.append("|".join(name for name, on in (("motif", motif), ("rich", rich)) if on) or "background")
    return sequences, labels


def test_multilabel_probe_fits_independent_labels_and_ignores_unknown(rng):
    x = rng.normal(size=(600, 5))
    y = np.column_stack([x[:, 0] > 0, x[:, 1] > 0.5]).astype(np.int8)
    y_train = y[:400].copy()
    flipped = y_train[:60, 0].copy()
    y_train[:60, 0] = -1  # unknown rows must not be used for label 0 ...
    probe = fit_multilabel_probe(x[:400], y_train, x[400:], y[400:], ["background", "a", "b"])
    assert probe.task == "multilabel" and probe.coef.shape == (2, 5) and set(probe.thresholds) == {"a", "b"}
    proba = probe.predict_proba(x[400:])
    assert proba.shape == (200, 3) and np.allclose(proba[:, 0], 1 - proba[:, 1:].max(axis=1))
    assert np.mean((proba[:, 1] > 0.5) == y[400:, 0]) > 0.95 and np.mean((proba[:, 2] > 0.5) == y[400:, 1]) > 0.95
    poisoned = y_train.copy()
    poisoned[:60, 0] = 1 - flipped  # ... whereas wrong labels in those rows would change the fit
    other = fit_multilabel_probe(x[:400], poisoned, x[400:], y[400:], ["background", "a", "b"])
    assert not np.allclose(other.coef[0], probe.coef[0]) and np.allclose(other.coef[1], probe.coef[1])
    with pytest.raises(ValueError, match="with and without"):
        fit_multilabel_probe(x[:400], np.ones((400, 2), dtype=np.int8), x[400:], y[400:], ["background", "a", "b"])


def test_regression_probe_recovers_a_linear_target_and_round_trips(rng, tmp_path):
    x = rng.normal(size=(500, 6))
    t = np.column_stack([2 * x[:, 0] - x[:, 3] + 1.5, x[:, 1] + 0.1 * rng.normal(size=500)])
    t[:40, 1] = np.nan
    probe = fit_regression_probe(x[:350], t[:350], x[350:], t[350:], ["u", "v"])
    pred = probe.predict(x[350:])
    assert pred.shape == (150, 2) and np.allclose(pred[:, 0], t[350:, 0], atol=0.05)
    assert pearson(t[350:, 1], pred[:, 1]) > 0.98
    with pytest.raises(ValueError, match="predict"):
        probe.predict_proba(x)
    probe.save(tmp_path / "m")
    loaded = Probe.load(tmp_path / "m")
    assert loaded.task == "regression" and loaded.outputs == ["u", "v"]
    assert np.allclose(loaded.predict(x), probe.predict(x))
    payload = json.loads((tmp_path / "m" / "probe.json").read_text())
    payload["task"] = "ranking"
    (tmp_path / "m" / "probe.json").write_text(json.dumps(payload))
    with pytest.raises(ValueError, match="unknown probe task"):
        Probe.load(tmp_path / "m")
    with pytest.raises(ValueError, match="two distinct"):
        fit_regression_probe(x[:350], np.zeros((350, 1)), x[350:], t[350:, :1], ["u"])


def test_reports_for_label_matrices_and_regression(rng):
    y = np.array([[1, 0], [0, 1], [1, -1], [0, -1], [1, 1], [0, 0]], dtype=np.int8)
    proba = np.array([[0.1, 0.9, 0.2], [0.2, 0.1, 0.8], [0.1, 0.8, 0.5], [0.3, 0.3, 0.5], [0.0, 0.7, 0.9],
                      [0.6, 0.2, 0.4]])
    report = classification_report(y, proba, ["background", "a", "b"], {"a": {"call": 0.5}}, n_boot=0)
    assert "accuracy" not in report
    assert report["classes"]["a"]["n"] == 6 and report["classes"]["a"]["auroc"] == 1.0
    assert report["classes"]["a"]["recall"] == 1.0 and report["classes"]["b"]["n"] == 4
    assert report["classes"]["b"]["n_positive"] == 2 and "precision" not in report["classes"]["b"]

    t = np.column_stack([np.arange(10.0), np.r_[np.arange(8.0), np.nan, np.nan]])
    pred = np.column_stack([2 * np.arange(10.0) + 1, np.arange(10.0)[::-1]])
    out = regression_report(t, pred, ["up", "down"], n_boot=20)["targets"]
    assert out["up"]["pearson"] == pytest.approx(1) and out["up"]["spearman"] == pytest.approx(1)
    assert out["up"]["r2"] < 0 and out["down"]["n"] == 8 and out["down"]["pearson"] == pytest.approx(-1)
    assert len(out["up"]["pearson_ci95"]) == 2
    assert np.isnan(pearson(np.ones(5), np.arange(5.0))) and np.isnan(spearman(np.arange(1.0), np.arange(1.0)))


def test_tables_carry_species_targets_and_multiple_labels(tmp_path):
    table = Table(["ACGTAC", "TTGACA", "GGGCCC", "ATATAT"], ["a|b", "background", "b", "a"],
                  ["s1:c1", "s1:c2", "s2:c1", "s2:c1"], ["train", "val", "test", "train"],
                  species=["s1", "s1", "s2", "s2"],
                  targets=np.array([[1.5, np.nan], [0.0, 2.0], [3.0, 1.0], [2.0, 0.5]]), target_names=["x", "y"])
    datasets.write_table(tmp_path / "t.tsv", table)
    back = datasets.read_table(tmp_path / "t.tsv", targets=["x", "y"])
    assert back.labels == table.labels and back.species == table.species and back.splits == table.splits
    assert np.array_equal(back.targets, table.targets, equal_nan=True) and back.target_names == ["x", "y"]
    assert datasets.read_table(tmp_path / "t.tsv").targets is None
    assert datasets.class_order(back.labels, "background") == ["background", "a", "b"]
    assert datasets.is_multilabel(back.labels)
    encoded = datasets.encode_multilabel(back.labels, ["background", "a", "b"])
    assert encoded.tolist() == [[1, 1], [0, 0], [0, 1], [1, 0]]
    with pytest.raises(ValueError, match="multilabel"):
        datasets.encode_labels(back.labels, ["background", "a", "b"])
    with pytest.raises(ValueError, match="cannot be both"):
        datasets.encode_multilabel(["background|a"], ["background", "a"])
    with pytest.raises(ValueError, match="not among"):
        datasets.encode_multilabel(["c"], ["background", "a"])
    unknown = datasets.encode_multilabel(["a|?b", "?a", "background|?b", "b"], ["background", "a", "b"])
    assert unknown.tolist() == [[1, -1], [-1, 0], [0, -1], [0, 1]] and datasets.is_multilabel(["?a"])
    assert datasets.class_order(["a|?b", "background"], "background") == ["background", "a"]
    with pytest.raises(ValueError, match="both carried and unknown"):
        datasets.encode_multilabel(["a|?a"], ["background", "a"])
    both = datasets.concat([back, back.subset([0, 2])])
    assert len(both) == 6 and both.species[-1] == "s2" and both.targets.shape == (6, 2)
    with pytest.raises(ValueError, match="no species is left"):
        datasets.species_splits(back, ["s1"], ["s2"])
    three = datasets.concat([back, Table(["CCCAAA"], ["a"], ["s3:c1"], ["train"], species=["s3"],
                                         targets=np.array([[1.0, 1.0]]), target_names=["x", "y"])])
    assert datasets.species_splits(three, ["s1"], ["s2"]) == ["val", "val", "test", "test", "train"]
    with pytest.raises(ValueError, match="not in the table"):
        datasets.species_splits(three, ["s1"], ["s9"])
    repeated = Table(["AACG", "AACG", "TTTT", "GGGA", "TCCC"], ["a|b", "b|a", "a", "a", "a|?b"])
    same, report = datasets.deduplicate(repeated)
    assert same.labels == ["a|b", "a"] and report["duplicates_removed"] == 2  # TCCC is GGGA on the other strand
    assert report["conflicting_label_sequences_removed"] == 1
    measured = Table(["AACG", "AACG", "TTTT", "TTTT", "GGGA", "GGGA"], ["x", "y", "", "", "", ""],
                     targets=np.array([[1.0], [1.0], [np.nan], [np.nan], [1.0], [2.0]]), target_names=["t"])
    kept, report = datasets.deduplicate(measured, by_targets=True)
    assert kept.sequences == ["AACG", "TTTT"] and report["conflicting_label_sequences_removed"] == 1
    assert datasets.class_order(["a", "a|b"], "background", require_background=False) == ["background", "a", "b"]
    bad = tmp_path / "bad.csv"
    bad.write_text("sequence,label,x\nACGT,a,high\n")
    with pytest.raises(ValueError, match="numeric"):
        datasets.read_table(bad, targets=["x"])


def test_bedgraph_bin_means_match_a_per_base_reference(tmp_path, rng):
    path = tmp_path / "s.bedgraph"
    truth = np.zeros(400)
    lines, position = ["track type=bedGraph"], 0
    while position < 380:
        start = position + int(rng.integers(0, 12))
        end = min(start + int(rng.integers(1, 30)), 400)
        value = round(float(rng.uniform(0, 9)), 3)
        truth[start:end] = value
        lines.append(f"c\t{start}\t{end}\t{value}")
        position = end
    path.write_text("\n".join(lines) + "\n")
    track = SignalTrack(path)
    for _ in range(200):
        start, size, n = int(rng.integers(-30, 380)), int(rng.integers(1, 40)), int(rng.integers(1, 6))
        padded = np.concatenate([np.zeros(200), truth, np.zeros(400)])[start + 200 : start + 200 + n * size]
        assert np.allclose(track.bin_means("c", start, n, size), padded.reshape(n, size).mean(axis=1))
    assert track.bin_means("other", 0, 3, 10).tolist() == [0, 0, 0] and track.mean("c", 0, 400) == pytest.approx(
        truth.mean())
    from bridge.signal import TRANSFORMS

    assert TRANSFORMS["log1p"](np.array([0.0, np.e - 1])).tolist() == pytest.approx([0, 1])
    with pytest.raises(ValueError, match="non-negative"):
        TRANSFORMS["log1p"](np.array([1.0, -0.5]))
    overlapping = tmp_path / "o.bedgraph"
    overlapping.write_text("c\t0\t10\t1\nc\t5\t12\t2\n")
    with pytest.raises(ValueError, match="overlapping"):
        SignalTrack(overlapping)


def test_bigwig_and_bedgraph_agree(tmp_path, rng):
    pyBigWig = pytest.importorskip("pyBigWig")
    starts = np.arange(0, 1000, 50)
    values = rng.uniform(0, 5, size=len(starts)).round(3)
    keep = rng.random(len(starts)) > 0.3  # leave gaps: positions without data count as zero
    bigwig = pyBigWig.open(str(tmp_path / "s.bw"), "w")
    bigwig.addHeader([("c", 1200)])
    bigwig.addEntries(["c"] * int(keep.sum()), starts[keep].tolist(), ends=(starts[keep] + 50).tolist(),
                      values=values[keep].tolist())
    bigwig.close()
    (tmp_path / "s.bedgraph").write_text(
        "".join(f"c\t{s}\t{s + 50}\t{v}\n" for s, v in zip(starts[keep], values[keep])))
    empty = pyBigWig.open(str(tmp_path / "empty.bw"), "w")
    empty.addHeader([("c", 1200)])
    empty.close()
    assert SignalTrack(tmp_path / "empty.bw").bin_means("c", 0, 3, 10).tolist() == [0, 0, 0]
    a, b = SignalTrack(tmp_path / "s.bw"), SignalTrack(tmp_path / "s.bedgraph")
    for start, n, size in ((0, 10, 100), (-64, 8, 32), (990, 4, 128), (25, 30, 7)):
        assert np.allclose(a.bin_means("c", start, n, size), b.bin_means("c", start, n, size), atol=1e-5)
    a.close()


def test_multilabel_bins_and_overlapping_calls():
    labels = label_bins_multilabel(10_000, 0, 6, 10, [[(0, 30)], [(15, 45)]], "A" * 60)
    assert labels.tolist() == [[1, 0], [1, 1], [1, 1], [0, 1], [0, 1], [0, 0]]
    partial = label_bins_multilabel(10_000, 0, 2, 10, [[(0, 3)], [(0, 10)]], "A" * 20)
    assert partial.tolist() == [[-1, 1], [0, 0]]
    assert label_bins_multilabel(15, 0, 2, 10, [[(0, 10)]], "A" * 10 + "N" * 10).tolist() == [[1], [-1]]

    probe = Probe(["background", "a", "b"], np.zeros(2), np.ones(2), np.zeros((2, 2)), np.zeros(2),
                  {"a": {"call": 0.5, "screen": 0.5}, "b": {"call": 0.5, "screen": 0.5}}, {}, task="multilabel")
    scores = np.array([[0.1, 0.9, 0.8], [0.1, 0.9, 0.2], [0.4, 0.6, 0.7], [0.9, 0.1, 0.1]])
    calls = call_elements(Track(0, 40, 10, scores), probe, "c", {"a": 0.5, "b": 0.5}, 1, 0)
    assert sorted((e.label, e.start, e.end) for e in calls) == [("a", 0, 30), ("b", 0, 10), ("b", 20, 30)]
    probe.task = "multiclass"  # the same scores with competing classes: one label per bin
    calls = call_elements(Track(0, 40, 10, scores), probe, "c", {"a": 0.5, "b": 0.5}, 1, 0)
    assert sorted((e.label, e.start, e.end) for e in calls) == [("a", 0, 20), ("b", 20, 30)]


def test_regression_scans_return_tracks_and_no_elements(rng):
    probe = Probe(["gc"], np.zeros(2), np.ones(2), np.array([[1.0, 0.0]]), np.zeros(1), {},
                  {"mode": "window", "window": 40}, task="regression")
    sequence = biased_dna(100, 0.3, rng) + biased_dna(100, 0.7, rng)
    result = scan_sequence(Detector(GCEncoder(), probe), sequence, "c", config=ScanConfig(stride=20))
    track = result.tracks[0]
    assert result.elements == [] and track.support is None and track.scores.shape == (10, 1)
    assert track.scores[0, 0] == pytest.approx(gc(sequence[:40]))  # the first bin lies in one window only
    assert track.scores[5, 0] == pytest.approx(np.mean([gc(sequence[80:120]), gc(sequence[100:140])]))
    with pytest.raises(ValueError, match="no thresholds"):
        scan_sequence(Detector(GCEncoder(), probe), sequence, "c", config=ScanConfig(thresholds={"gc": 0.5}))
    with pytest.raises(ValueError, match="screening"):
        scan_sequence(Detector(GCEncoder(), probe), sequence, "c", screen=Detector(GCEncoder(), probe))
    dense = Probe(["gc"], np.zeros(2), np.ones(2), np.array([[1.0, 0.0]]), np.zeros(1), {}, {"mode": "dense"},
                  task="regression")
    result = scan_sequence(Detector(GCBinEncoder(), dense), sequence, "c")
    assert result.elements == [] and result.tracks[0].scores[:, 0] == pytest.approx(
        [gc(sequence[i : i + 8]) for i in range(0, 200, 8)])


def species_table(rng, n_species: int = 4, per_species: int = 120) -> Table:
    sequences, labels, species = [], [], []
    for index in range(n_species):
        seqs, labs = two_feature_rows(per_species, rng)
        sequences += seqs
        labels += labs
        species += [f"species{index}"] * per_species
    return Table(sequences, labels, None, None, species=species)


def test_leave_one_species_out_reports_every_species(rng):
    table = species_table(rng)
    encoder = build_encoder("kmer")
    report = cross_validate(encoder, table, ["background", "motif", "rich"], "multilabel", n_boot=0, jobs=2)
    assert report["groups"] == [f"species{i}" for i in range(4)] and set(report["folds"]) == set(report["groups"])
    for held_out, fold in report["folds"].items():
        assert fold["validation_group"] != held_out and fold["n"] == 120 and fold["n_train"] == 240
        assert fold["classes"]["rich"]["auroc"] > 0.95 and fold["classes"]["motif"]["auroc"] > 0.9
    assert report["summary"]["rich"]["auroc"]["groups"] == 4 and report["summary"]["rich"]["auroc"]["min"] > 0.95
    gc_report = cross_validate(GCEncoder(), table, ["background", "motif", "rich"], "multilabel", n_boot=0)
    rich = gc_report["summary"]["rich"]  # a learned encoder is compared with the k-mer baseline in every fold
    assert rich["encoder_minus_kmer_auprc"]["groups"] == 4 and gc_report["summary"]["motif"]["auroc"]["mean"] < 0.7
    # a label that is unknown in one species is not scored there, and that species is not used for tuning
    table.labels = [("?rich|motif" if "motif" in lab else "?rich") if sp == "species1" else lab
                    for lab, sp in zip(table.labels, table.species)]
    partial = cross_validate(encoder, table, ["background", "motif", "rich"], "multilabel", n_boot=20)
    assert partial["folds"]["species0"]["validation_group"] == "species2"
    assert partial["folds"]["species1"]["classes"]["rich"]["n"] == 0
    assert partial["summary"]["rich"]["auroc"]["groups"] == 3 and partial["summary"]["motif"]["auroc"]["groups"] == 4
    gc_partial = cross_validate(GCEncoder(), table, ["background", "motif", "rich"], "multilabel", n_boot=20)
    assert gc_partial["summary"]["rich"]["encoder_minus_kmer_auprc"]["groups"] == 3
    assert gc_partial["summary"]["motif"]["encoder_minus_kmer_auprc"]["groups"] == 4  # other labels keep theirs
    assert "rich" not in gc_partial["folds"]["species1"]["baseline"]["classes"]
    table.species = ["a"] * 240 + ["b"] * 240
    with pytest.raises(ValueError, match="at least three"):
        cross_validate(encoder, table, ["background", "motif", "rich"], "multilabel")
    table.species = None
    with pytest.raises(ValueError, match="no 'species' column"):
        cross_validate(encoder, table, ["background", "motif", "rich"], "multilabel")


def test_command_line_multilabel_regression_and_species(tmp_path, capsys, rng):
    table = species_table(rng)
    table.targets = np.array([[gc(s)] for s in table.sequences])
    table.target_names = ["gc"]
    datasets.write_table(tmp_path / "t.csv", table)

    code, out, _ = run(capsys, "crossval", "--encoder", "kmer", "--data", tmp_path / "t.csv", "--bootstrap", 0,
                       "--json", tmp_path / "cv.json")
    summary = json.loads(out)["summary"]
    assert code == 0 and summary["rich"]["auroc"]["mean"] > 0.95
    assert json.loads((tmp_path / "cv.json").read_text())["task"] == "multilabel"

    every = Table(table.sequences, [lab if lab != "background" else "motif" for lab in table.labels], None, None,
                  species=table.species)  # no row is negative for every label: fine for independent labels
    datasets.write_table(tmp_path / "every.csv", every)
    code, out, _ = run(capsys, "train", "--encoder", "kmer", "--data", tmp_path / "every.csv", "--multilabel", "--out",
                       tmp_path / "every", "--val-species", "species2", "--test-species", "species3", "--bootstrap", 0)
    assert code == 0 and json.loads(out)["metrics"]["test"]["classes"]["rich"]["auroc"] > 0.95

    code, out, _ = run(capsys, "train", "--encoder", "kmer", "--data", tmp_path / "t.csv", "--out", tmp_path / "ml",
                       "--val-species", "species2", "--test-species", "species3", "--bootstrap", 20)
    trained = json.loads(out)
    assert code == 0 and trained["task"] == "multilabel" and trained["examples"]["test"]["rows"] == 120
    probe = Probe.load(tmp_path / "ml")
    assert probe.meta["species"] == {"train": ["species0", "species1"], "val": ["species2"], "test": ["species3"]}
    code, out, _ = run(capsys, "evaluate", "--model", tmp_path / "ml", "--data", tmp_path / "t.csv", "--bootstrap", 0)
    report = json.loads(out)
    assert code == 0 and set(report["by_species"]) == {f"species{i}" for i in range(4)}
    assert report["by_species"]["species3"]["classes"]["rich"]["auroc"] > 0.95

    repeated = datasets.concat([table.subset(range(4)), table.subset(range(4))])
    repeated.species = ["x"] * 4 + ["y"] * 4  # evaluation keeps every row, repeated sequences included
    datasets.write_table(tmp_path / "repeated.csv", repeated)
    code, out, _ = run(capsys, "evaluate", "--model", tmp_path / "ml", "--data", tmp_path / "repeated.csv",
                       "--bootstrap", 0)
    assert code == 0 and json.loads(out)["n"] == 8 and json.loads(out)["by_species"]["y"]["n"] == 4
    with pytest.raises(ValueError, match="'split' column"):
        datasets.concat([Table(["ACGT"], ["a"], splits=["test"]), Table(["ACGA"], ["a"])])

    code, out, _ = run(capsys, "train", "--encoder", "kmer", "--data", tmp_path / "t.csv", "--out", tmp_path / "reg",
                       "--targets", "gc", "--val-species", "species2", "--test-species", "species3", "--bootstrap", 20)
    trained = json.loads(out)
    assert code == 0 and trained["task"] == "regression"
    assert trained["metrics"]["test"]["targets"]["gc"]["pearson"] > 0.99
    planted = biased_dna(2000, 0.3, rng) + biased_dna(2000, 0.7, rng)
    synthetic.write_genome(tmp_path / "q.fa", {"q": planted})
    code, out, _ = run(capsys, "scan", "--model", tmp_path / "reg", "--fasta", tmp_path / "q.fa", "--out",
                       tmp_path / "scan")
    result = json.loads(out)
    assert code == 0 and result["task"] == "regression" and result["elements"] == 0
    assert sorted(p.name for p in tmp_path.glob("scan.*")) == ["scan.gc.bedgraph", "scan.json"]
    rows = [line.split("\t") for line in (tmp_path / "scan.gc.bedgraph").read_text().splitlines()]
    low = np.mean([float(r[3]) for r in rows if int(r[2]) <= 1800])
    high = np.mean([float(r[3]) for r in rows if int(r[1]) >= 2200])
    assert low == pytest.approx(0.3, abs=0.05) and high == pytest.approx(0.7, abs=0.05)

    code, out, _ = run(capsys, "scan", "--model", tmp_path / "ml", "--fasta", tmp_path / "q.fa", "--out",
                       tmp_path / "labels", "--formats", "bed")
    assert code == 0 and set(json.loads(out)["by_label"]) <= {"motif", "rich"}
    calls = [line.split("\t") for line in (tmp_path / "labels.bed").read_text().splitlines()]
    rich = sum(int(c[2]) - max(int(c[1]), 2000) for c in calls if c[3] == "rich" and int(c[2]) > 2000)
    assert rich > 1500 and not any(c[3] == "rich" and int(c[2]) <= 1800 for c in calls)


def test_command_line_dense_multilabel_and_signal_regression(tmp_path, capsys, rng):
    lengths = {"chr1": 70_000, "chr2": 40_000, "chr3": 40_000}
    sequences, truth = synthetic.genome(lengths, element_length=640, spacing=5000, seed=5)
    rich = []
    for chrom in lengths:  # a second, overlapping class: G+C-rich stretches starting inside every other element
        seq = list(sequences[chrom])
        for iv in [iv for iv in truth if iv.chrom == chrom][::2]:
            start = iv.start + 320
            seq[start : start + 640] = biased_dna(640, 0.75, rng)
            rich.append(Interval(chrom, start, start + 640, "rich"))
        sequences[chrom] = "".join(seq)
    synthetic.write_genome(tmp_path / "g.fa", sequences)
    write_bed(tmp_path / "rich.bed", rich)
    write_bed(tmp_path / "motif.bed", truth)
    with open(tmp_path / "gc.bedgraph", "w") as handle:
        for chrom, seq in sequences.items():
            for start in range(0, len(seq) - 63, 64):
                handle.write(f"{chrom}\t{start}\t{start + 64}\t{10 * gc(seq[start : start + 64]):.3f}\n")
    splits = ["--train-chroms", "chr1", "--val-chroms", "chr2", "--test-chroms", "chr3"]

    code, out, _ = run(capsys, "train", "--encoder", "kmer-bins", "--genome", tmp_path / "g.fa", "--elements",
                       f"rich={tmp_path / 'rich.bed'}", "--elements", f"motif={tmp_path / 'motif.bed'}",
                       "--multilabel", "--out", tmp_path / "dense-ml", "--bootstrap", 20, *splits)
    trained = json.loads(out)
    assert code == 0 and trained["task"] == "multilabel"
    assert trained["metrics"]["test"]["classes"]["rich"]["auroc"] > 0.95
    assert trained["metrics"]["test"]["classes"]["motif"]["auroc"] > 0.9
    synthetic.write_genome(tmp_path / "chr3.fa", {"chr3": sequences["chr3"]})
    code, out, _ = run(capsys, "scan", "--model", tmp_path / "dense-ml", "--fasta", tmp_path / "chr3.fa", "--out",
                       tmp_path / "calls", "--formats", "bed")
    assert code == 0 and set(json.loads(out)["by_label"]) == {"motif", "rich"}
    calls = [line.split("\t") for line in (tmp_path / "calls.bed").read_text().splitlines()]
    spans = {label: [(int(c[1]), int(c[2])) for c in calls if c[3] == label] for label in ("motif", "rich")}
    overlapping = sum(1 for a in spans["motif"] for b in spans["rich"] if min(a[1], b[1]) - max(a[0], b[0]) >= 128)
    assert overlapping >= 2  # both labels are called on the shared part of an element

    code, out, _ = run(capsys, "train", "--encoder", "kmer-bins", "--genome", tmp_path / "g.fa", "--signal",
                       f"gc={tmp_path / 'gc.bedgraph'}", "--transform", "none", "--out", tmp_path / "dense-reg",
                       "--encoder-option", "k=3", "--encoder-option", "context=0", "--bootstrap", 20, *splits)
    trained = json.loads(out)
    assert code == 0 and trained["task"] == "regression"
    assert trained["metrics"]["test"]["targets"]["gc"]["pearson"] > 0.95
    assert Probe.load(tmp_path / "dense-reg").meta["signals"] == {"gc": "gc.bedgraph"}
    with pytest.raises(SystemExit, match="either"):
        main([str(a) for a in ("train", "--encoder", "kmer-bins", "--genome", tmp_path / "g.fa", "--elements",
                               f"rich={tmp_path / 'rich.bed'}", "--signal", f"gc={tmp_path / 'gc.bedgraph'}", "--out",
                               tmp_path / "x", *splits)])


def test_make_dataset_adds_species_overlapping_labels_and_signal(tmp_path, capsys):
    sequences, truth = synthetic.genome({"chr1": 30_000, "chr2": 30_000, "chr3": 30_000}, element_length=320,
                                        spacing=3000, seed=2)
    synthetic.write_genome(tmp_path / "g.fa", sequences)
    write_bed(tmp_path / "a.bed", truth)
    write_bed(tmp_path / "b.bed", [Interval(iv.chrom, iv.start + 100, iv.end + 100, "b") for iv in truth[::2]])
    (tmp_path / "s.bedgraph").write_text("".join(f"{iv.chrom}\t{iv.start}\t{iv.end}\t8\n" for iv in truth))
    code, out, _ = run(capsys, "make-dataset", "--genome", tmp_path / "g.fa", "--elements", f"a={tmp_path / 'a.bed'}",
                       "--elements", f"b={tmp_path / 'b.bed'}", "--window", 200, "--multilabel", "--species", "demo",
                       "--signal", f"cov={tmp_path / 's.bedgraph'}", "--transform", "none", "--out", tmp_path / "t.csv")
    summary = json.loads(out)
    assert code == 0 and summary["targets"] == {"columns": ["cov"], "transform": "none"}
    table = datasets.read_table(tmp_path / "t.csv", targets=["cov"])
    assert set(table.species) == {"demo"} and all(g.startswith("demo:chr") for g in table.groups)
    assert {"a|b", "a", "background"} <= set(table.labels) and "b" not in table.labels  # b always lies on an a
    by_label = {label: table.targets[[i for i, x in enumerate(table.labels) if x == label], 0] for label in
                ("a", "background")}
    assert by_label["a"].min() > 4 and by_label["background"].max() == 0
    with pytest.raises(SystemExit, match="shuffled"):
        main([str(a) for a in ("make-dataset", "--genome", tmp_path / "g.fa", "--elements", f"a={tmp_path / 'a.bed'}",
                               "--window", 200, "--negatives", "shuffle", "--signal", f"cov={tmp_path / 's.bedgraph'}",
                               "--out", tmp_path / "u.csv")])


def test_bundled_detectors_resolve_by_name(tmp_path, capsys, monkeypatch):
    import bridge.detectors as detectors

    table = synthetic.window_table(n_per_class=60, window=120)
    code, _, _ = run(capsys, "train", "--encoder", "kmer", "--data", _write(tmp_path / "t.csv", table), "--out",
                     tmp_path / "shipped" / "demo", "--bootstrap", 0)
    assert code == 0
    monkeypatch.setattr(detectors, "bundled", lambda: {"demo": tmp_path / "shipped" / "demo"})
    monkeypatch.setattr("bridge.commands.bundled", detectors.bundled)
    assert detectors.resolve("demo") == tmp_path / "shipped" / "demo"
    assert Detector.load("demo").probe.classes == ["background", "element"]
    code, out, _ = run(capsys, "detectors")
    assert code == 0 and out.splitlines()[1].split()[:3] == ["demo", "multiclass", "element"]
    code, out, _ = run(capsys, "info", "--model", "demo")
    assert code == 0 and json.loads(out)["task"] == "multiclass"
    with pytest.raises(FileNotFoundError, match="bundled detector"):
        detectors.resolve("missing")


def test_bundled_fine_tuned_detectors_scan_500_bp_windows_with_their_flanks():
    import bridge.detectors as detectors

    tuned = {name: path for name, path in detectors.bundled().items() if name.endswith("-generator-ft")}
    assert len(tuned) == 3
    for path in tuned.values():
        meta = json.loads((path / "probe.json").read_text())
        assert meta["window"] == 500 and meta["encoder"]["flank"] == 500  # what a combiner and a scan rely on
    # the script that reproduces them asks `bridge finetune` for the same
    job = (Path(__file__).parent.parent / "scripts" / "lattice" / "ft2_job.py").read_text()
    assert 'cmd += ["--encoder-option", f"flank={FLANK}"]' in job and '"FLANK", 500' in job


def _write(path, table):
    datasets.write_table(path, table)
    return path



def test_dense_reference_script_gives_each_window_the_mean_of_its_bins(tmp_path, rng):
    import gzip
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "reference_dense", Path(__file__).resolve().parents[1] / "scripts" / "reference" / "dense.py")
    dense = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(dense)
    dense.REGION, dense.PAD = 48, 112  # a 48 bp region centred in the 64 bp core and in a 112 bp record
    record = "".join(np.array(list("ACGT"))[rng.integers(0, 4, 112)])
    with gzip.open(tmp_path / "padded.fa.gz", "wt") as handle:
        handle.write(f">unused\n{record[::-1]}\n>r1\n{record}\n")
    encoder = GCBinEncoder()  # 8 bp bins; embedding = (G+C fraction of the bin, 1)
    out = dense.embed_windows(encoder, tmp_path, ["r1:0-16", "r1:20-44"])
    region = record[32:80]
    assert out.shape == (2, 2) and out[0, 0] == pytest.approx(gc(region[0:16]))
    assert out[1, 0] == pytest.approx(gc(region[16:48]))  # bins overlapping 20-44 span 16-48
    adapter = dense.InPlace(encoder, {"ACGT": out[0], "TTTT": out[1]})
    np.testing.assert_array_equal(adapter.embed(["TTTT", "ACGT"]), out[::-1])
    assert adapter.name == "gc-bins" and adapter.spec() == encoder.spec() and adapter.mode == "window"
    with pytest.raises(SystemExit, match="lacks some regions"):
        dense.embed_windows(encoder, tmp_path, ["missing:0-16"])
