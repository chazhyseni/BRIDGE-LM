"""Input validation, strict output formats and error reporting."""

from __future__ import annotations

import json

import numpy as np
import pytest
from conftest import GCEncoder, gc_probe

from bridge import datasets, synthetic
from bridge.annotate import read_tss
from bridge.cli import main
from bridge.encoders import KmerEncoder, build_encoder
from bridge.intervals import write_bed
from bridge.metrics import classification_report
from bridge.motifs import Motif, read_motifs, scan_motifs
from bridge.output import element_record
from bridge.probe import Probe
from bridge.scan import Detector, Element, ScanConfig, scan_sequence
from bridge.serialize import dumps, to_jsonable
from bridge.train import train_window_probe


def _strict(text):
    def reject(constant):
        raise AssertionError(f"non-standard JSON constant {constant}")

    return json.loads(text, parse_constant=reject)


def test_encoder_options_are_validated():
    with pytest.raises(ValueError, match="no option"):
        build_encoder({"encoder": "kmer", "kk": 3})
    with pytest.raises(ValueError, match="integer"):
        build_encoder({"encoder": "kmer", "k": "2.5"})
    with pytest.raises(ValueError, match="strand-invariant"):
        build_encoder({"encoder": "kmer", "rc_average": True})
    with pytest.raises(ValueError, match="true or false"):
        build_encoder({"encoder": "kmer", "rc_average": "yes"})
    with pytest.raises(ValueError, match="integers"):
        build_encoder({"encoder": "kmer-bins", "bin_size": "big"})


def test_directly_constructed_kmer_encoder_round_trips_and_unregistered_encoders_cannot_be_saved():
    encoder = KmerEncoder(3)
    assert build_encoder(encoder.spec()).spec() == encoder.spec()
    table = synthetic.window_table(n_per_class=30, window=60)
    with pytest.raises(ValueError, match="unknown encoder"):
        train_window_probe(GCEncoder(), table, ["background", "element"], n_boot=0)


def test_json_output_is_strict(tmp_path):
    report = classification_report(np.array([0, 1]), np.array([[0.9, 0.1], [0.1, 0.9]]), ["background", "element"],
                                   {"element": {"call": 0.5}}, n_boot=0)
    assert "auroc_ci95" not in report["classes"]["element"]
    assert to_jsonable({"a": np.float32("nan"), "b": [np.int64(3), float("inf")], "c": np.bool_(True)}) == {
        "a": None, "b": [3, None], "c": True}
    _strict(dumps(report))
    record = element_record(Element("c", np.int64(0), np.int64(10), "e", np.float32(0.75), float("nan"), 5,
                                    {"motif_counts": {"M": np.int64(2)}}))
    assert _strict(json.dumps(record, allow_nan=False))["mean_score"] is None

    table = synthetic.window_table(n_per_class=40, window=60)
    probe = train_window_probe(build_encoder("kmer"), table, ["background", "element"], n_boot=5)
    probe.meta["metrics"]["extra"] = float("nan")
    probe.save(tmp_path)
    _strict((tmp_path / "probe.json").read_text())
    assert Probe.load(tmp_path).meta["metrics"]["extra"] is None


def test_scan_rejects_invalid_parameters():
    detector = Detector(GCEncoder(), gc_probe(window=20))
    for bad in (float("nan"), float("inf"), -1, 1.1):
        with pytest.raises(ValueError, match="probability"):
            scan_sequence(detector, "ACGT" * 20, "c", config=ScanConfig(thresholds={"element": bad}))
    with pytest.raises(ValueError, match="max_n_fraction"):
        scan_sequence(detector, "ACGT" * 20, "c", config=ScanConfig(max_n_fraction=-1))
    with pytest.raises(ValueError, match="merge_gap"):
        scan_sequence(detector, "ACGT" * 20, "c", config=ScanConfig(merge_gap=-5))


def test_tables_accept_very_long_sequences(tmp_path):
    path = tmp_path / "long.csv"
    path.write_text("sequence,label\n" + "A" * 200_000 + ",1\n")
    assert len(datasets.read_table(path).sequences[0]) == 200_000


def test_truncated_or_malformed_meme_matrices_are_rejected(tmp_path):
    path = tmp_path / "m.meme"
    path.write_text("MOTIF x\nletter-probability matrix: alength= 4 w= 3\n1 0 0 0\n0 1 0 0\n")
    with pytest.raises(ValueError, match="declares w=3"):
        read_motifs(path)
    path.write_text("MOTIF x\nletter-probability matrix: alength= 4 w= 2\n1 0 0 0\n0 one 0 0\n")
    with pytest.raises(ValueError, match="malformed matrix row"):
        read_motifs(path)
    path.write_text("MOTIF x\nletter-probability matrix: alength= 4 w= 2\n1 0 0 0\n\n0 1 0 0\nURL none\n")
    assert len(read_motifs(path)[0]) == 2


def test_reverse_strand_hits_respect_the_background():
    motif = Motif("A", np.array([[1.0, 0.0, 0.0, 0.0]]))
    skewed = [0.01, 0.01, 0.01, 0.97]
    assert [(h.start, h.strand) for h in scan_motifs("AT", [motif], 0.02, skewed)] == [(0, "+")]
    uniform = [(h.start, h.strand) for h in scan_motifs("AT", [motif], 0.3)]
    assert uniform == [(0, "+"), (1, "-")]


def test_gff3_sequence_section_and_escaped_attributes(tmp_path):
    path = tmp_path / "a.gff3"
    path.write_text("c\tx\tgene\t1\t10\t.\t+\t.\tID=g;Name=Alpha%3BBeta\n##FASTA\n>c\nACGT\n")
    assert read_tss(path)["c"][0].gene == "Alpha;Beta"


@pytest.fixture(scope="module")
def small_project(tmp_path_factory):
    root = tmp_path_factory.mktemp("small")
    sequences, truth = synthetic.genome({"chr1": 30_000, "chr2": 20_000, "chr3": 20_000}, spacing=3000, seed=11)
    synthetic.write_genome(root / "genome.fa", sequences)
    write_bed(root / "elements.bed", truth)
    table = synthetic.window_table(n_per_class=80, window=240, seed=2)
    datasets.write_table(root / "windows.csv", table)
    assert main(["train", "--encoder", "kmer", "--data", str(root / "windows.csv"), "--out", str(root / "model"),
                 "--bootstrap", "5"]) == 0
    return root


def _fails(capsys, *argv):
    """Run the CLI expecting a clean error (no traceback); return the message."""
    try:
        code = main([str(a) for a in argv])
    except SystemExit as exc:
        code, message = 2, str(exc)
    else:
        message = capsys.readouterr().err
    capsys.readouterr()
    assert code == 2 and message.startswith("error:"), (code, message)
    return message


def test_cli_reports_bad_input_without_tracebacks(small_project, capsys, tmp_path):
    root = small_project
    out = tmp_path / "out"
    assert "not found" in _fails(capsys, "make-dataset", "--genome", "/nonexistent.fa", "--elements",
                                 f"e={root / 'elements.bed'}", "--window", 120, "--out", out)
    _fails(capsys, "evaluate-calls", "--pred", root, "--truth", root / "elements.bed")
    assert "integer" in _fails(capsys, "train", "--encoder", "kmer", "--encoder-option", "k=2.5", "--data",
                               root / "windows.csv", "--out", out)
    assert "own command-line option" in _fails(capsys, "train", "--encoder", "kmer", "--encoder-option",
                                               "device=cpu", "--data", root / "windows.csv", "--out", out)
    assert "not both" in _fails(capsys, "train", "--encoder", "kmer", "--data", root / "windows.csv", "--train",
                                root / "windows.csv", "--out", out)
    assert "given twice" in _fails(capsys, "make-dataset", "--genome", root / "genome.fa", "--elements",
                                   f"e={root / 'elements.bed'}", "--elements", f"e={root / 'elements.bed'}",
                                   "--window", 120, "--out", out)
    assert "probability" in _fails(capsys, "scan", "--model", root / "model", "--fasta", root / "genome.fa",
                                   "--out", out, "--threshold", "element=nan")
    assert "unknown output format" in _fails(capsys, "scan", "--model", root / "model", "--fasta",
                                             root / "genome.fa", "--out", out, "--formats", "bed,xlsx")
    regions = tmp_path / "r.bed"
    regions.write_text("chrUn\t0\t100\n")
    assert "absent" in _fails(capsys, "scan", "--model", root / "model", "--fasta", root / "genome.fa", "--out", out,
                              "--regions", regions)
    assert not out.exists()


def test_overlapping_regions_are_scanned_once(small_project, capsys, tmp_path):
    root = small_project
    regions = tmp_path / "r.bed"
    regions.write_text("chr1\t10000\t20000\nchr1\t0\t12000\nchr1\t5000\t9000\n")
    assert main(["scan", "--model", str(root / "model"), "--fasta", str(root / "genome.fa"), "--regions",
                 str(regions), "--out", str(tmp_path / "merged"), "--stride", "60", "--bedgraph"]) == 0
    assert json.loads(capsys.readouterr().out)["bases"] == 20_000
    rows = [line.split("\t") for line in open(tmp_path / "merged.element.bedgraph")]
    assert all(int(a[2]) <= int(b[1]) for a, b in zip(rows, rows[1:]))  # sorted, non-overlapping


def test_shuffle_ratio_is_honoured(small_project, capsys, tmp_path):
    root = small_project
    counts = {}
    for ratio in ("0", "1", "2.5"):
        assert main(["make-dataset", "--genome", str(root / "genome.fa"), "--elements",
                     f"element={root / 'elements.bed'}", "--window", "240", "--negatives", "shuffle", "--ratio",
                     ratio, "--out", str(tmp_path / f"s{ratio}.csv")]) == 0
        rows = json.loads(capsys.readouterr().out)["rows"]
        counts[ratio] = (sum(r.get("element", 0) for r in rows.values()),
                         sum(r.get("background", 0) for r in rows.values()))
    n = counts["1"][0]
    assert counts["0"][1] == 0 and counts["1"][1] == n and counts["2.5"][1] == round(2.5 * n)


def test_http_api_validates_scan_requests(small_project):
    pytest.importorskip("fastapi")
    pytest.importorskip("httpx")
    from fastapi.testclient import TestClient

    from bridge.server import create_app

    client = TestClient(create_app(Detector.load(small_project / "model")))
    sequence = "ACGT" * 200
    assert client.post("/v1/scan", json={"sequence": " \n\t"}).status_code == 422
    for bad in (-1, 1.1):
        assert client.post("/v1/scan", json={"sequence": sequence, "thresholds": {"element": bad}}).status_code == 422
    assert client.post("/v1/scan", json={"sequence": sequence, "min_support": 0}).status_code == 422
    _strict(client.get("/v1/model").text)
    assert client.post("/v1/scan", json={"sequence": sequence}).status_code == 200


def test_summit_lies_in_a_bin_that_attains_the_peak():
    from bridge.scan import Track, call_elements

    track = Track(0, 30, 10, np.array([[0.1, 0.9], [0.9, 0.1], [0.1, 0.9]]))
    call = call_elements(track, gc_probe(), "c", {"element": 0.5}, min_length=1, merge_gap=10)[0]
    assert (call.start, call.end, call.score, call.summit) == (0, 30, 0.9, 5)
    plateau = Track(0, 40, 10, np.array([[0.5, 0.5], [0.1, 0.9], [0.1, 0.9], [0.4, 0.6]]))
    assert call_elements(plateau, gc_probe(), "c", {"element": 0.5}, 1, 0)[0].summit == 20


def test_stride_is_validated_whatever_the_sequence_length():
    detector = Detector(GCEncoder(), gc_probe(window=60))
    for sequence in ("ACGT" * 10, "ACGT" * 25):
        for stride in (0, -1, 1000):
            with pytest.raises(ValueError, match="stride"):
                scan_sequence(detector, sequence, "c", config=ScanConfig(stride=stride))


def test_tsv_rows_keep_their_columns_when_names_contain_whitespace(tmp_path):
    import io

    from bridge.output import TSV_COLUMNS, write_bed, write_narrowpeak, write_tsv

    element = Element("chr 1", 0, 10, "e", 0.9, 0.8, 5, {"nearest_gene": "Alpha\tBeta\nGamma", "tss_distance": 3})
    handle = io.StringIO()
    write_tsv(handle, [element])
    rows = handle.getvalue().rstrip("\n").split("\n")
    assert len(rows) == 2 and all(len(row.split("\t")) == len(TSV_COLUMNS) for row in rows)
    assert "Alpha Beta Gamma" in rows[1]
    handle = io.StringIO()
    write_bed(handle, [element])
    assert len(handle.getvalue().rstrip("\n").split("\t")) == 6
    handle = io.StringIO()
    write_narrowpeak(handle, [element])
    assert handle.getvalue().rstrip("\n").split("\t")[4:] == ["900", ".", "0.9000", "-1", "-1", "5"]


def test_nonfinite_motif_entries_and_bad_annotation_intervals_are_rejected(tmp_path):
    motif = tmp_path / "m.jaspar"
    motif.write_text(">M1 x\nA [ nan 1 ]\nC [ 1 1 ]\nG [ 1 1 ]\nT [ 1 1 ]\n")
    with pytest.raises(ValueError, match="invalid counts"):
        read_motifs(motif)
    gtf = tmp_path / "g.gtf"
    for start, end in ((0, 10), (20, 10)):
        gtf.write_text(f'c\ts\tgene\t{start}\t{end}\t.\t+\t.\tgene_id "G";\n')
        with pytest.raises(ValueError, match="g.gtf:1"):
            read_tss(gtf)


def test_grouped_split_flag_reflects_actual_separation():
    table = synthetic.window_table(n_per_class=40, window=60)
    encoder = build_encoder("kmer")
    table.groups = ["chr1"] * len(table)
    leaky = train_window_probe(encoder, table, ["background", "element"], n_boot=0)
    assert leaky.meta["grouped_split"] is False and leaky.meta["groups_shared_between_splits"] == 1
    table.groups = list(table.splits)
    assert train_window_probe(encoder, table, ["background", "element"], n_boot=0).meta["grouped_split"] is True
    table.groups = None
    assert train_window_probe(encoder, table, ["background", "element"], n_boot=0).meta["grouped_split"] is False


def test_embedding_cache_uses_a_private_temporary_file(tmp_path, monkeypatch):
    from bridge.encoders import embed_cached

    written = []
    original = np.save
    monkeypatch.setattr(np, "save", lambda path, *a, **k: (written.append(str(path)), original(path, *a, **k))[1])
    encoder = build_encoder("kmer")
    embed_cached(encoder, ["ACGTACGT"], tmp_path)
    embed_cached(encoder, ["ACGTACGA"], tmp_path)
    assert len(set(written)) == 2 and not list(tmp_path.glob("*.tmp.npy"))
    assert len(list(tmp_path.glob("kmer-*.npy"))) == 2


def test_cli_rejects_more_bad_input(small_project, capsys, tmp_path):
    import gzip

    root = small_project
    out = tmp_path / "out"
    assert "does not take --genome" in _fails(capsys, "train", "--encoder", "kmer", "--data", root / "windows.csv",
                                              "--genome", "/nonexistent.fa", "--out", out)
    assert "does not take --data" in _fails(capsys, "train", "--encoder", "kmer-bins", "--data",
                                            root / "windows.csv", "--genome", root / "genome.fa", "--out", out)
    assert "finite" in _fails(capsys, "make-dataset", "--genome", root / "genome.fa", "--elements",
                              f"e={root / 'elements.bed'}", "--window", 120, "--negatives", "shuffle", "--ratio",
                              "inf", "--out", out)
    truncated = tmp_path / "t.fa.gz"
    truncated.write_bytes(gzip.compress(b">s\n" + b"ACGT" * 5000)[:-12])
    _fails(capsys, "scan", "--model", root / "model", "--fasta", truncated, "--out", out)
    assert not out.exists()


def test_http_api_answers_nonfinite_numbers_with_a_client_error(small_project):
    pytest.importorskip("fastapi")
    pytest.importorskip("httpx")
    from fastapi.testclient import TestClient

    from bridge.server import create_app

    client = TestClient(create_app(Detector.load(small_project / "model")))
    for body in ('{"sequence": "ACGT", "min_support": NaN}', '{"sequence": "ACGT", "stride": Infinity}',
                 '{"sequence": "ACGTACGT", "thresholds": {"element": NaN}}'):
        response = client.post("/v1/scan", content=body, headers={"content-type": "application/json"})
        assert response.status_code == 422, body
        _strict(response.text)
