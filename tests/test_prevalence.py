"""Thresholds chosen for the class balance of the sequence that is scanned."""

from __future__ import annotations

import json

import numpy as np
import pytest
from conftest import GCBinEncoder, GCEncoder, gc_probe
from test_tasks import biased_dna, gc, run, species_table

from bridge import datasets, synthetic
from bridge.cli import main
from bridge.probe import Probe


def test_thresholds_follow_the_expected_prevalence(rng, tmp_path, capsys):
    from bridge.metrics import expected_precision, threshold_metrics
    from bridge.probe import fit_probe, operating_point, validation_curve

    # ten positives scoring 0.1 .. 1.0 and 1,000 negatives of which 5 score 0.55 and 50 score 0.25
    truth = np.r_[np.ones(10, dtype=bool), np.zeros(1000, dtype=bool)]
    score = np.r_[np.arange(1, 11) / 10, np.full(5, 0.55), np.full(50, 0.25), np.zeros(945)]
    curve = validation_curve(truth, score)
    assert curve["negatives"] == 1000 and curve["threshold"] == pytest.approx(np.arange(1, 11) / 10)
    assert curve["recall"] == pytest.approx(np.arange(10, 0, -1) / 10)
    assert curve["false_positives"] == [55, 55, 5, 5, 5, 0, 0, 0, 0, 0]
    assert expected_precision(0.5, 0, 1000, 0.01) == pytest.approx(0.005 / (0.005 + 0.99 * 0.5 / 1001))
    balanced, rare = operating_point(curve, 0.5), operating_point(curve, 0.001)
    assert balanced["threshold"] == pytest.approx(0.1) and balanced["expected_recall"] == pytest.approx(1.0)
    assert rare["threshold"] == pytest.approx(0.6) and rare["expected_recall"] == pytest.approx(0.5)
    assert rare["expected_precision"] == pytest.approx(expected_precision(0.5, 0, 1000, 0.001))
    with pytest.raises(ValueError, match="between 0 and 1"):
        operating_point(curve, 1.0)
    measured = threshold_metrics(truth, score, 0.3, prevalence=0.001)
    assert measured["false_positive_rate"] == pytest.approx(0.005)
    assert measured["expected_precision"] == pytest.approx(expected_precision(0.8, 5, 1000, 0.001))

    x = np.r_[rng.normal(1.0, 1.0, size=(300, 1)), rng.normal(-1.0, 1.0, size=(3000, 1))]
    y = np.r_[np.ones(300, dtype=int), np.zeros(3000, dtype=int)]
    default = fit_probe(x, y, x, y, ["background", "hit"])
    rare = fit_probe(x, y, x, y, ["background", "hit"], prevalence=0.001)
    assert rare.thresholds["hit"]["call"] > default.thresholds["hit"]["call"]
    assert rare.thresholds["hit"]["screen"] <= rare.thresholds["hit"]["call"] and rare.meta["prevalence"] == 0.001
    rare.save(tmp_path / "rare")
    loaded = Probe.load(tmp_path / "rare")
    assert loaded.operating_points(0.001)["hit"]["threshold"] == pytest.approx(rare.thresholds["hit"]["call"])
    assert loaded.operating_points(0.2)["hit"]["threshold"] < rare.thresholds["hit"]["call"]
    with pytest.raises(ValueError, match="no validation curve"):
        Probe(["background", "hit"], np.zeros(1), np.ones(1), np.ones((1, 1)), np.zeros(1), {},
              {}).operating_points(0.1)

    table = species_table(rng)
    datasets.write_table(tmp_path / "t.csv", table)
    datasets.write_table(tmp_path / "r.csv", datasets.Table(
        table.sequences, table.labels, species=table.species, target_names=["gc"],
        targets=np.array([[gc(seq)] for seq in table.sequences])))
    code, out, _ = run(capsys, "train", "--encoder", "kmer", "--data", tmp_path / "t.csv", "--out", tmp_path / "m",
                       "--val-species", "species2", "--test-species", "species3", "--bootstrap", 0,
                       "--prevalence", 0.01)
    trained = json.loads(out)
    assert code == 0 and 0 < trained["metrics"]["test"]["classes"]["rich"]["expected_precision"] <= 1
    assert Probe.load(tmp_path / "m").meta["prevalence"] == 0.01
    synthetic.write_genome(tmp_path / "q.fa", {"q": biased_dna(1500, 0.3, rng) + biased_dna(1500, 0.7, rng)})
    code, out, _ = run(capsys, "scan", "--model", tmp_path / "m", "--fasta", tmp_path / "q.fa", "--out",
                       tmp_path / "calls", "--formats", "bed", "--prevalence", 0.3)
    points = json.loads(out)["operating_points"]
    assert code == 0 and set(points) == {"motif", "rich"} and points["rich"]["prevalence"] == 0.3
    code, out, _ = run(capsys, "crossval", "--encoder", "kmer", "--data", tmp_path / "t.csv", "--bootstrap", 0,
                       "--prevalence", 0.01)
    report = json.loads(out)
    assert code == 0 and report["prevalence"] == 0.01
    assert report["summary"]["rich"]["expected_precision"]["groups"] == 4
    assert 0 < report["summary"]["rich"]["top_expected_precision"]["mean"] <= 1
    for bad in (["--prevalence", "0"], ["--prevalence", "0.01", "--targets", "gc"]):  # refused, not skipped per fold
        code, _, err = run(capsys, "crossval", "--encoder", "kmer", "--data", tmp_path / "r.csv", "--bootstrap", 0,
                           *bad)
        assert code == 2 and ("between 0 and 1" in err or "not to regression" in err)
    with pytest.raises(SystemExit, match="--prevalence"):
        main(["train", "--encoder", "kmer-bins", "--genome", "g.fa", "--elements", "a=a.bed", "--train-chroms", "1",
              "--val-chroms", "2", "--test-chroms", "3", "--out", str(tmp_path / "d"), "--prevalence", "0.1"])


def test_top_fraction_operating_point():
    from bridge.metrics import expected_precision, top_fraction_point

    # 10 positives scoring 0.1 .. 1.0; of 1,000 negatives, 5 score 0.95 and the rest 0. Weighted to a prevalence of
    # 1%, a positive is 0.1% of the sequence and the five negatives 0.495%: the top 1% ends at the sixth positive.
    truth = np.r_[np.ones(10, dtype=bool), np.zeros(1000, dtype=bool)]
    score = np.r_[np.arange(1, 11) / 10, np.full(5, 0.95), np.zeros(995)]
    point = top_fraction_point(truth, score, 0.01)
    assert (point["top_false_positives"], point["top_negatives"]) == (5, 1000)
    low, high = point["top_expected_precision_range"]  # 5 false positives of 1000 leave the rate open about 5-fold
    assert low < point["top_expected_precision"] < high and 3 < (1 / low - 1) / (1 / high - 1) < 8
    many = top_fraction_point(np.repeat(truth, 100), np.repeat(score, 100), 0.01)["top_expected_precision_range"]
    assert low < many[0] < many[1] < high
    assert point["top_threshold"] == pytest.approx(0.5) and point["top_recall"] == pytest.approx(0.6)
    assert point["top_expected_precision"] == pytest.approx(expected_precision(0.6, 5, 1000, 0.01))
    perfect = top_fraction_point(truth, np.r_[np.ones(10), np.zeros(1000)], 0.01)
    assert perfect["top_recall"] == 1.0 and perfect["top_expected_precision"] > 0.95
    useless = top_fraction_point(truth, np.zeros(1010), 0.01)  # one tie, which a threshold cannot split
    assert useless["top_recall"] == 1.0 and useless["top_expected_precision"] == pytest.approx(0.01, abs=1e-4)
    # 0.01 * 29 / 29 falls just short of 0.01 in floating point; the cut that reaches the fraction exactly must hold
    exact = top_fraction_point(np.r_[np.ones(29, dtype=bool), np.zeros(1000, dtype=bool)],
                               np.r_[np.ones(29), np.zeros(1000)], 0.01)
    assert exact["top_threshold"] == 1.0 and exact["top_expected_precision"] > 0.9


def test_call_fraction_calibrates_thresholds_on_the_scanned_sequence(rng, tmp_path, capsys, monkeypatch):
    from types import SimpleNamespace

    from bridge import commands
    from bridge.calibration import calibrate_thresholds
    from bridge.scan import Detector

    table = species_table(rng)
    datasets.write_table(tmp_path / "t.csv", table)
    code, _, _ = run(capsys, "train", "--encoder", "kmer", "--data", tmp_path / "t.csv", "--out", tmp_path / "m",
                     "--val-species", "species2", "--test-species", "species3", "--bootstrap", 0)
    assert code == 0
    detector = Detector.load(tmp_path / "m")
    # a genome much richer in G+C than the training data: the stored threshold would call most of it
    genome = {f"chr{i}": biased_dna(24000, 0.62, rng) for i in range(3)}
    genome["short"] = biased_dna(100, 0.5, rng)  # shorter than a window: contributes nothing
    synthetic.write_genome(tmp_path / "q.fa", genome)
    thresholds, sampled = calibrate_thresholds(detector, genome.values(), 0.05)
    assert sampled == 300 and set(thresholds) == {"motif", "rich"}
    windows = [seq[s : s + 240] for seq in genome.values() for s in range(0, len(seq) - 239, 240)]
    scores = detector.probe.scores(detector.encoder.embed(windows))
    for name, cut in thresholds.items():
        assert np.mean(scores[:, detector.probe.classes.index(name)] > cut) == pytest.approx(0.05, abs=0.01)
    few, n = calibrate_thresholds(detector, genome.values(), 0.05, n_windows=50)
    assert n == 50 and few == calibrate_thresholds(detector, genome.values(), 0.05, n_windows=50)[0]
    with pytest.raises(ValueError, match="between 0 and 1"):
        calibrate_thresholds(detector, genome.values(), 0.0)
    with pytest.raises(ValueError, match="no window"):
        calibrate_thresholds(detector, ["ACGT" * 10], 0.05)
    with pytest.raises(ValueError, match="classifiers only"):
        calibrate_thresholds(SimpleNamespace(mode="window", probe=SimpleNamespace(is_regression=True)),
                             genome.values(), 0.05)
    dense = Detector(GCBinEncoder(), gc_probe(mode="dense"))  # 8 bp bins, 64 bp cores
    dense.probe.meta["pool_bins"] = 3
    chroms = [biased_dna(6400, 0.4, rng), "N" * 640, biased_dna(3203, 0.6, rng)]
    cut, n_bins = calibrate_thresholds(dense, chroms, 0.1)
    assert n_bins == 64 * 8 and cut == calibrate_thresholds(dense, chroms, 0.1)[0]
    cut, n_bins = calibrate_thresholds(dense, chroms, 0.1, n_chunks=1000)
    assert n_bins == 800 + 400  # every bin without N, the three trailing bases excluded
    from bridge.scan import ScanConfig, dense_track

    scores = np.concatenate([dense_track(dense, seq, 0, ScanConfig())[0].scores[:, 1] for seq in chroms])
    assert np.nanmean(scores[~np.isnan(scores)] > cut["element"]) == pytest.approx(0.1, abs=0.03)
    with pytest.raises(ValueError, match="no bin"):
        calibrate_thresholds(dense, ["N" * 640], 0.1)
    from bridge.encoders.combined import ContextEncoder

    combined = Detector(ContextEncoder(GCEncoder(), GCBinEncoder()), gc_probe(window=16))
    combined.probe.mean, combined.probe.scale = np.zeros(4), np.ones(4)
    combined.probe.coef = np.array([[10.0, 0.0, 10.0, 0.0]])
    cut, n = calibrate_thresholds(combined, chroms, 0.1, n_chunks=1000)
    placed = [(seq, np.arange(0, len(seq) - 15, 16)) for seq in (chroms[0], chroms[2])]
    scores = np.vstack([combined.probe.scores(combined.encoder.embed_at(seq, starts, 16)) for seq, starts in placed])
    assert n == len(scores) == 400 + 200 and cut["element"] == pytest.approx(np.quantile(scores[:, 1], 0.9))
    cut, n = calibrate_thresholds(combined, chroms, 0.1, n_chunks=5)
    assert n == 5 * 4  # five cores of four windows
    assert cut == calibrate_thresholds(combined, chroms, 0.1, n_chunks=5)[0]
    # a region is calibrated with the bins of its chromosome: 16 bp windows from 104, those inside one 64 bp core
    cut, n = calibrate_thresholds(combined, [(chroms[0][104:1000], chroms[0], 104)], 0.1)
    starts = np.array([s for s in range(104, 985, 16) if s // 64 == (s + 15) // 64])
    scores = combined.probe.scores(combined.encoder.embed_at(chroms[0], starts, 16))
    assert n == len(starts) and cut["element"] == pytest.approx(np.quantile(scores[:, 1], 0.9))
    # stretches of one chromosome that share a core are one candidate: two cores, both sampled
    stretches = [(chroms[0][a:b], chroms[0], a) for a, b in ((0, 16), (32, 48), (64, 128))]
    assert calibrate_thresholds(combined, stretches, 0.1, n_chunks=2)[1] == 1 + 1 + 4
    assert {calibrate_thresholds(combined, stretches, 0.1, n_chunks=1, seed=s)[1] for s in range(8)} == {2, 4}
    with pytest.raises(ValueError, match="no window"):
        calibrate_thresholds(combined, ["N" * 640], 0.1)

    code, out, _ = run(capsys, "scan", "--model", tmp_path / "m", "--fasta", tmp_path / "q.fa", "--out",
                       tmp_path / "stored", "--formats", "bed")
    assert code == 0
    seeds = []
    monkeypatch.setattr(commands, "calibrate_thresholds",
                        lambda *args, seed=0, **kw: seeds.append(seed) or calibrate_thresholds(*args, seed=seed, **kw))
    code, out, _ = run(capsys, "scan", "--model", tmp_path / "m", "--fasta", tmp_path / "q.fa", "--out",
                       tmp_path / "calibrated", "--formats", "bed,json", "--call-fraction", 0.05, "--seed", 7)
    calibrated = json.loads(out)
    assert code == 0 and seeds == [7]
    assert calibrated["calibration"] == {"call_fraction": 0.05, "windows_sampled": 300}
    assert calibrated["thresholds"] == pytest.approx(thresholds)
    saved = json.loads((tmp_path / "calibrated.json").read_text())["stats"]
    assert saved["thresholds"] == calibrated["thresholds"] and saved["calibration"] == calibrated["calibration"]
    called = {}
    for name in ("stored", "calibrated"):
        rows = map(str.split, (tmp_path / f"{name}.bed").read_text().splitlines())
        called[name] = sum(int(row[2]) - int(row[1]) for row in rows if row[3] == "rich")
    assert 0 < called["calibrated"] < 0.15 * 72000 < 0.5 * 72000 < called["stored"]
    code, out, _ = run(capsys, "scan", "--model", tmp_path / "m", "--fasta", tmp_path / "q.fa", "--out",
                       tmp_path / "over", "--formats", "bed", "--call-fraction", 0.05, "--threshold", "rich=1.0")
    assert json.loads(out)["by_label"].get("rich", 0) == 0  # an explicit threshold still wins
    code, out, _ = run(capsys, "scan", "--model", tmp_path / "m", "--fasta", tmp_path / "q.fa", "--out",
                       tmp_path / "over", "--formats", "bed", "--prevalence", 0.3, "--threshold", "rich=1.0")
    overridden = json.loads(out)  # the operating point of an overridden class is not reported as if it applied
    assert set(overridden["operating_points"]) == {"motif"} and overridden["thresholds"]["rich"] == 1.0
    assert overridden["thresholds"]["motif"] == overridden["operating_points"]["motif"]["threshold"]
    with pytest.raises(SystemExit, match="not both"):
        main(["scan", "--model", str(tmp_path / "m"), "--fasta", str(tmp_path / "q.fa"), "--out",
              str(tmp_path / "x"), "--prevalence", "0.1", "--call-fraction", "0.1"])


def test_average_precision_at_a_stated_prevalence(rng):
    from sklearn.metrics import average_precision_score

    from bridge.metrics import average_precision_at, classification_report

    truth = rng.random(4000) < 0.2
    score = np.round(rng.normal(truth * 1.5, 1.0), 1)  # rounded: ties
    assert average_precision_at(truth, score, truth.mean()) == pytest.approx(average_precision_score(truth, score))
    # the value does not depend on the number of negatives in the test set, only on the stated balance
    keep = np.r_[np.flatnonzero(truth), np.repeat(np.flatnonzero(~truth), 7)]
    rare = average_precision_at(truth, score, 0.01)
    assert average_precision_at(truth[keep], score[keep], 0.01) == pytest.approx(rare)
    assert rare < average_precision_at(truth, score, 0.2) < 1
    assert average_precision_at(truth, truth.astype(float), 0.001) == pytest.approx(1.0)
    assert average_precision_at(truth, np.zeros(4000), 0.03) == pytest.approx(0.03)
    assert np.isnan(average_precision_at(np.ones(5, dtype=bool), np.arange(5.0), 0.1))
    proba = np.c_[1 - score / 10, score / 10]
    report = classification_report(truth.astype(int), proba, ["background", "x"], {}, n_boot=0, prevalence=0.01)
    assert report["classes"]["x"]["average_precision_at_prevalence"] == pytest.approx(rare)
