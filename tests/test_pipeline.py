"""End-to-end runs on synthetic data through the public command line and HTTP API."""

from __future__ import annotations

import json

import numpy as np
import pytest

from bridge import synthetic
from bridge.cli import main
from bridge.datasets import read_table
from bridge.intervals import read_bed, write_bed
from bridge.probe import Probe
from bridge.scan import Detector
from bridge.validation import validate_encoder


def run(capsys, *argv):
    code = main([str(a) for a in argv])
    captured = capsys.readouterr()
    return code, captured.out, captured.err


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    root = tmp_path_factory.mktemp("project")
    lengths = {"chr1": 60_000, "chr2": 60_000, "chr3": 40_000, "chr4": 40_000}
    sequences, truth = synthetic.genome(lengths, element_length=320, spacing=4000, seed=3)
    synthetic.write_genome(root / "genome.fa", sequences)
    write_bed(root / "elements.bed", truth)
    write_bed(root / "test_truth.bed", [iv for iv in truth if iv.chrom == "chr4"])
    synthetic.write_genome(root / "chr4.fa", {"chr4": sequences["chr4"]})
    return root


def test_window_workflow(project, capsys):
    table = project / "windows.csv"
    code, out, _ = run(capsys, "make-dataset", "--genome", project / "genome.fa", "--elements",
                       f"element={project / 'elements.bed'}", "--window", 240, "--out", table,
                       "--val-chroms", "chr3", "--test-chroms", "chr4")
    assert code == 0
    summary = json.loads(out)
    train_rows = summary["rows"]["train"]
    # planted elements are GC-richer than random background, so a few windows may stay unmatched
    assert summary["background_windows_not_gc_matched"] <= 3
    assert train_rows["element"] >= train_rows["background"] >= train_rows["element"] - 3 > 20
    rows = read_table(table)
    assert {g for g, s in zip(rows.groups, rows.splits) if s == "test"} == {"chr4"}

    model = project / "window-model"
    code, out, _ = run(capsys, "train", "--encoder", "kmer", "--data", table, "--out", model, "--bootstrap", 50)
    assert code == 0
    trained = json.loads(out)
    assert trained["metrics"]["test"]["classes"]["element"]["auroc"] > 0.95
    probe = Probe.load(model)
    assert probe.meta["mode"] == "window" and probe.meta["window"] == 240 and probe.meta["grouped_split"]
    assert probe.meta["leakage"] == {"val_in_train": 0, "test_in_train": 0, "test_in_val": 0}
    assert "baseline" not in probe.meta["metrics"]  # the k-mer encoder is the baseline

    code, out, _ = run(capsys, "evaluate", "--model", model, "--data", table, "--split", "test", "--bootstrap", 20)
    assert code == 0
    assert json.loads(out)["classes"]["element"]["auroc"] == pytest.approx(
        trained["metrics"]["test"]["classes"]["element"]["auroc"])

    code, out, _ = run(capsys, "info", "--model", model)
    assert code == 0 and json.loads(out)["encoder"]["encoder"] == "kmer"

    (project / "motifs.jaspar").write_text(">M1 AP1\nA [0 0 10 0 0 0 10]\nC [0 0 0 10 0 10 0]\n"
                                           "G [0 10 0 0 0 0 0]\nT [10 0 0 0 10 0 0]\n")
    (project / "genes.gtf").write_text('chr4\ts\tgene\t101\t900\t.\t+\t.\tgene_id "G1";\n')
    prefix = project / "calls" / "chr4"
    code, out, _ = run(capsys, "scan", "--model", model, "--fasta", project / "chr4.fa", "--out", prefix,
                       "--stride", 60, "--bedgraph", "--motifs", project / "motifs.jaspar", "--genes",
                       project / "genes.gtf")
    assert code == 0
    report = json.loads(out)
    assert report["elements"] > 0 and report["bases"] == 40_000
    assert report["called_fraction"] == {"element": sum(c.end - c.start for c in read_bed(f"{prefix}.bed")) / 40_000}
    assert 0 < report["called_fraction"]["element"] < 0.25
    calls = read_bed(f"{prefix}.bed")
    assert len(calls) == report["elements"] and all(c.name == "element" for c in calls)
    payload = json.loads(open(f"{prefix}.json").read())
    assert payload["elements"][0]["nearest_gene"] == "G1"
    assert any(e["motif_counts"].get("AP1", 0) > 0 for e in payload["elements"])
    header = open(f"{prefix}.tsv").readline().split("\t")
    assert header[:4] == ["chrom", "start", "end", "label"]
    assert all(len(line.rstrip("\n").split("\t")) == 6 for line in open(f"{prefix}.bed"))  # standard BED
    peaks = [line.rstrip("\n").split("\t") for line in open(f"{prefix}.narrowPeak")]
    assert len(peaks) == len(calls) and all(len(p) == 10 and p[7:9] == ["-1", "-1"] for p in peaks)
    by_start = {e["start"]: e for e in payload["elements"]}
    for p in peaks:  # the summit is an offset inside the interval, and the signal the peak probability
        element = by_start[int(p[1])]
        assert 0 <= int(p[9]) < int(p[2]) - int(p[1]) and int(p[1]) + int(p[9]) == element["summit"]
        assert float(p[6]) == pytest.approx(element["score"], abs=1e-4) and int(p[4]) == round(1000 * element["score"])
    bedgraph = [line.split("\t") for line in open(f"{prefix}.element.bedgraph")]
    assert all(0 <= float(row[3]) <= 1 and int(row[1]) < int(row[2]) for row in bedgraph)
    assert all(int(a[2]) <= int(b[1]) for a, b in zip(bedgraph, bedgraph[1:]))

    code, out, _ = run(capsys, "evaluate-calls", "--pred", f"{prefix}.bed", "--truth", project / "test_truth.bed",
                       "--min-overlap", 0.25)
    agreement = json.loads(out)
    assert code == 0 and agreement["element_recall"] > 0.8 and agreement["element_precision"] > 0.8
    # calls outside an incomplete reference are looked up in further annotations, in the order given
    half = read_bed(project / "test_truth.bed")
    write_bed(project / "half_a.bed", half[::2])
    write_bed(project / "half_b.bed", half[1::2])
    code, out, _ = run(capsys, "evaluate-calls", "--pred", f"{prefix}.bed", "--truth", project / "half_a.bed",
                       "--min-overlap", 0.25, "--also", f"other={project / 'half_b.bed'}",
                       "--also", f"again={project / 'test_truth.bed'}")
    partial = json.loads(out)
    outside = partial["calls_outside_reference"]
    matched = round(partial["element_precision"] * partial["n_predicted"])
    assert outside["again"] == 0 and matched + outside["other"] + outside["unexplained"] == partial["n_predicted"]
    assert matched + outside["other"] == round(agreement["element_precision"] * agreement["n_predicted"])

    regions = project / "regions.bed"
    regions.write_text("chr4\t0\t20000\n")
    code, out, _ = run(capsys, "scan", "--model", model, "--fasta", project / "genome.fa", "--regions", regions,
                       "--out", project / "calls" / "region", "--formats", "bed", "--screen", model, "--stride", 60)
    assert code == 0 and json.loads(out)["bases"] == 20_000
    subset = read_bed(project / "calls" / "region.bed")
    assert subset and all(c.end <= 20_000 for c in subset)
    assert {(c.start, c.end) for c in subset} <= {(c.start, c.end) for c in calls}

    # the detector adapted to labelled windows (here its own): same encoder, weights shifted or kept
    adapted = project / "adapted-model"
    code, out, _ = run(capsys, "train", "--start-from", model, "--data", table, "--out", adapted, "--bootstrap", 0)
    assert code == 0 and json.loads(out)["metrics"]["test"]["classes"]["element"]["auroc"] > 0.95
    meta = Probe.load(adapted).meta
    assert meta["encoder"] == probe.meta["encoder"]
    assert meta["adaptation"]["from"]["data_sha256"] == probe.meta["data_sha256"]
    assert meta["adaptation"]["chosen"] in meta["adaptation"]["cross_validated_log_loss"]
    with pytest.raises(SystemExit, match="takes the encoder of the detector"):
        main(["train", "--start-from", str(model), "--encoder", "gc", "--data", str(table), "--out", str(adapted)])
    with pytest.raises(SystemExit, match="give --encoder, or --start-from"):
        main(["train", "--data", str(table), "--out", str(adapted)])

    # a soft-masked (lower-case) stretch is left uncalled on request, from a FASTA file or from regions of a genome
    first = calls[0]
    from bridge.sequence import read_fasta
    (_, sequence), = read_fasta(project / "chr4.fa")
    lo, hi = max(first.start - 300, 0), first.end + 300
    (project / "masked.fa").write_text(">chr4\n" + sequence[:lo] + sequence[lo:hi].lower() + sequence[hi:] + "\n")
    for extra in ((), ("--regions", regions), ("--call-fraction", 0.05)):
        code, out, _ = run(capsys, "scan", "--model", model, "--fasta", project / "masked.fa", "--out",
                           project / "calls" / "masked", "--formats", "bed", "--stride", 60,
                           "--max-masked-fraction", 0.5, *extra)
        report = json.loads(out)
        scanned = 20_000 if extra and extra[0] == "--regions" else 40_000
        assert code == 0 and report["bases"] == scanned and report["soft_masked"] == {
            "max_masked_fraction": 0.5, "fraction_of_bases": (min(hi, scanned) - min(lo, scanned)) / scanned}
        kept = read_bed(project / "calls" / "masked.bed")
        assert kept and not any(c.start < hi and lo < c.end for c in kept)
    code, out, _ = run(capsys, "scan", "--model", model, "--fasta", project / "masked.fa", "--out",
                       project / "calls" / "unmasked", "--formats", "bed", "--stride", 60)
    assert {(c.start, c.end) for c in read_bed(project / "calls" / "unmasked.bed")} == {(c.start, c.end) for c in calls}


def test_dense_workflow(project, capsys):
    model = project / "dense-model"
    code, out, _ = run(capsys, "train", "--encoder", "kmer-bins", "--encoder-option", "bin_size=64",
                       "--encoder-option", "core_length=8192", "--genome", project / "genome.fa", "--elements",
                       f"element={project / 'elements.bed'}", "--train-chroms", "chr1,chr2", "--val-chroms", "chr3",
                       "--test-chroms", "chr4", "--out", model, "--bootstrap", 20)
    assert code == 0
    trained = json.loads(out)
    test = trained["metrics"]["test"]["classes"]["element"]
    assert test["auroc"] > 0.95 and test["prevalence"] < 0.15  # evaluation keeps the genomic class balance
    probe = Probe.load(model)
    assert probe.meta["mode"] == "dense" and probe.meta["bin_size"] == 64
    assert probe.meta["encoder"]["core_length"] == 8192
    detector = Detector.load(model)
    assert detector.encoder.bin_size == 64

    prefix = project / "calls" / "dense"
    code, out, _ = run(capsys, "scan", "--model", model, "--fasta", project / "chr4.fa", "--out", prefix,
                       "--formats", "bed")
    assert code == 0
    code, out, _ = run(capsys, "evaluate-calls", "--pred", f"{prefix}.bed", "--truth", project / "test_truth.bed",
                       "--min-overlap", 0.25)
    agreement = json.loads(out)
    assert agreement["element_recall"] > 0.8 and agreement["element_precision"] > 0.8

    pooled = project / "dense-pooled"
    code, out, _ = run(capsys, "train", "--encoder", "kmer-bins", "--encoder-option", "bin_size=64",
                       "--encoder-option", "core_length=8192", "--genome", project / "genome.fa", "--elements",
                       f"element={project / 'elements.bed'}", "--train-chroms", "chr1,chr2", "--val-chroms", "chr3",
                       "--test-chroms", "chr4", "--pool-bp", 200, "--out", pooled, "--bootstrap", 20)
    assert code == 0 and Probe.load(pooled).meta["pool_bins"] == 3
    assert json.loads(out)["metrics"]["test"]["classes"]["element"]["auroc"] > 0.9
    with pytest.raises(SystemExit, match="does not take --pool-bp"):
        main(["train", "--encoder", "kmer", "--data", str(project / "windows.csv"), "--pool-bp", "200", "--out",
              str(project / "nope")])


def test_combined_workflow(project, capsys):
    table, model = project / "placed.csv", project / "combined-model"
    args = ("--genome", project / "genome.fa", "--elements", f"element={project / 'elements.bed'}", "--window", 240,
            "--val-chroms", "chr3", "--test-chroms", "chr4")
    assert run(capsys, "make-dataset", *args, "--out", table)[0] == 0
    train = ("train", "--encoder", "kmer+kmer-bins", "--data", table, "--out", model, "--bootstrap", 20)
    with pytest.raises(SystemExit, match="give --genome"):
        run(capsys, *train)
    code, out, _ = run(capsys, *train, "--genome", project / "genome.fa")
    assert code == 0 and json.loads(out)["metrics"]["test"]["classes"]["element"]["auroc"] > 0.95
    probe = Probe.load(model)
    assert probe.meta["mode"] == "window" and probe.meta["window"] == 240
    assert [part["encoder"] for part in probe.meta["encoder"]["parts"]] == ["kmer", "kmer-bins"]
    code, out, _ = run(capsys, "crossval", "--encoder", "kmer+kmer-bins", "--data", table, "--by", "group",
                       "--genome", project / "genome.fa", "--bootstrap", 0, "--no-baseline")
    assert code == 0 and json.loads(out)["summary"]["element"]["auroc"]["min"] > 0.9

    code, out, _ = run(capsys, "scan", "--model", model, "--fasta", project / "chr4.fa", "--out", project / "whole")
    assert code == 0 and json.loads(out)["elements"] > 3
    (project / "region.bed").write_text("chr4\t9600\t30000\n")  # starts on the lattice of 60 bp strides
    code, out, _ = run(capsys, "scan", "--model", model, "--fasta", project / "genome.fa", "--regions",
                       project / "region.bed", "--out", project / "part", "--call-fraction", 0.05)
    summary = json.loads(out)
    assert code == 0 and summary["calibration"]["windows_sampled"] == 85 and summary["elements"] > 0
    assert run(capsys, "scan", "--model", model, "--fasta", project / "genome.fa", "--regions",
               project / "region.bed", "--out", project / "part")[0] == 0
    inside = [(iv.start, iv.end) for iv in read_bed(project / "whole.bed") if 10_000 <= iv.start and iv.end <= 29_600]
    assert inside and inside == [(iv.start, iv.end) for iv in read_bed(project / "part.bed")
                                 if 10_000 <= iv.start and iv.end <= 29_600]
    code, _, err = run(capsys, "evaluate", "--model", model, "--data", table)
    assert code != 0 and "inside its chromosome" in err
    shuffled = project / "shuffled.csv"
    assert run(capsys, "make-dataset", *args, "--negatives", "shuffle", "--out", shuffled)[0] == 0
    code, _, err = run(capsys, *train[:4], shuffled, *train[5:], "--genome", project / "genome.fa")
    assert code != 0 and "has no position" in err
    uniform = project / "uniform.csv"
    code, out, _ = run(capsys, "make-dataset", *args, "--negatives", "uniform", "--ratio", "2", "--out", uniform)
    summary = json.loads(out)
    assert code == 0 and summary["background_windows_not_gc_matched"] == 0
    counts = {label: sum(split[label] for split in summary["rows"].values()) for label in ("background", "element")}
    assert summary["negatives"] == "uniform" and counts["background"] == 2 * counts["element"] > 0


def test_cli_reports_usage_errors(project, capsys, tmp_path):
    code, out, _ = run(capsys, "encoders")
    assert code == 0 and "kmer" in out and "weights licence" in out
    code, _, err = run(capsys, "train", "--encoder", "nope", "--data", "x.csv", "--out", tmp_path / "m")
    assert code == 2 and "unknown encoder" in err
    code, _, err = run(capsys, "info", "--model", tmp_path)
    assert code == 2 and "not a BRIDGE-LM probe" in err
    with pytest.raises(SystemExit, match="dense encoder"):
        main(["train", "--encoder", "kmer-bins", "--out", str(tmp_path / "m")])
    with pytest.raises(SystemExit, match="NAME=VALUE"):
        main(["make-dataset", "--genome", str(project / "genome.fa"), "--elements", "elements.bed", "--window",
              "100", "--out", str(tmp_path / "t.csv")])
    with pytest.raises(SystemExit):
        main([])


def test_stdout_carries_only_the_result(monkeypatch, capsys):
    from bridge import commands

    def noisy(args):
        print("chatter from third-party model code")
        commands.emit({"ok": True})
        return 0

    monkeypatch.setattr(commands, "cmd_encoders", noisy)
    code, out, err = run(capsys, "encoders")
    assert code == 0 and json.loads(out) == {"ok": True} and "chatter" in err


def test_shuffled_negatives_are_flagged(project, capsys, tmp_path):
    code, out, _ = run(capsys, "make-dataset", "--genome", project / "genome.fa", "--elements",
                       f"element={project / 'elements.bed'}", "--window", 240, "--out", tmp_path / "s.csv",
                       "--negatives", "shuffle")
    assert code == 0 and "control experiment" in json.loads(out)["warning"]


def test_validate_command_and_report(capsys, tmp_path):
    code, _, err = run(capsys, "validate", "kmer", "kmer-bins", "kmer+kmer-bins", "--json", tmp_path / "report.json")
    assert code == 0 and "kmer: PASS" in err and "kmer-bins: PASS" in err and "kmer+kmer-bins: PASS" in err
    reports = json.loads((tmp_path / "report.json").read_text())
    assert [r["passed"] for r in reports] == [True, True, True]
    assert {c["check"] for c in reports[2]["checks"]} >= {"order_independent", "joins_its_parts", "probe_auroc",
                                                          "scan_recall"}
    assert {c["check"] for c in reports[0]["checks"]} >= {"shape", "deterministic", "batch_independent",
                                                          "strand_invariant", "probe_auroc", "scan_recall"}
    failed = validate_encoder("no-such-encoder")
    assert not failed["passed"] and "unknown encoder" in failed["checks"][0]["detail"]


def test_http_api(project):
    fastapi = pytest.importorskip("fastapi")
    pytest.importorskip("httpx")
    from fastapi.testclient import TestClient

    from bridge.server import create_app

    table = synthetic.window_table(n_per_class=120, window=240, seed=5)
    from bridge.encoders import build_encoder
    from bridge.train import train_window_probe

    encoder = build_encoder("kmer")
    detector = Detector(encoder, train_window_probe(encoder, table, ["background", "element"], n_boot=10))
    client = TestClient(create_app(detector, max_bases=30_000))
    assert fastapi and client.get("/health").json()["status"] == "ok"
    info = client.get("/v1/model").json()
    assert info["classes"] == ["background", "element"] and info["window"] == 240 and info["mode"] == "window"

    sequences, truth = synthetic.genome({"s": 20_000}, spacing=4000, seed=9)
    response = client.post("/v1/scan", json={"sequence": sequences["s"].lower(), "name": "s", "stride": 60})
    assert response.status_code == 200
    body = response.json()
    assert body["stats"]["length"] == 20_000 and len(body["elements"]) >= len(truth) - 1
    assert all(e["chrom"] == "s" and e["label"] == "element" for e in body["elements"])
    assert client.post("/v1/scan", json={"sequence": "ACGT" * 10_000}).status_code == 413
    assert client.post("/v1/scan", json={"sequence": "ACGT!"}).status_code == 422
    assert client.post("/v1/scan", json={"sequence": sequences["s"], "stride": 500}).status_code == 422
    assert client.post("/v1/scan", json={"sequence": ""}).status_code == 422


def test_dense_training_keeps_bins_of_a_short_terminal_chunk(tmp_path):
    from bridge.encoders import KmerBinEncoder
    from bridge.genome import Genome
    from bridge.train_dense import class_targets, collect_bins

    synthetic.write_genome(tmp_path / "g.fa", {"c": "A" * 168})
    genome = Genome(tmp_path / "g.fa")
    encoder = KmerBinEncoder(k=1, bin_size=8, context=0, core_length=160)

    targets = class_targets(encoder, genome, [{"c": [(160, 168)]}])
    x, y, _, _ = collect_bins(encoder, genome, targets, ["c"], np.random.default_rng(0), None, None, None,
                              baseline=False)
    genome.close()
    assert len(y) == 21 and y.tolist() == [0] * 20 + [1]
