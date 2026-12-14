"""Fine-tuning with low-rank adapters, on a toy language model (needs PyTorch; no downloads)."""

from __future__ import annotations

import json
import shutil

import numpy as np
import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("transformers")

from bridge import datasets  # noqa: E402
from bridge.cli import main  # noqa: E402
from bridge.encoders import REGISTRY, EncoderInfo, build_encoder  # noqa: E402
from bridge.encoders.adapter import LoRA, add_adapters, merge, take_adapters  # noqa: E402
from bridge.encoders.lm import TokenLMEncoder  # noqa: E402
from bridge.finetune import finetune  # noqa: E402
from bridge.metrics import auroc  # noqa: E402
from bridge.probe import Probe  # noqa: E402
from bridge.scan import Detector, scan_sequence  # noqa: E402


class Block(torch.nn.Module):
    def __init__(self, dim):
        super().__init__()
        self.q_proj, self.k_proj, self.v_proj, self.o_proj = (torch.nn.Linear(dim, dim) for _ in range(4))
        self.up_proj = torch.nn.Linear(dim, dim)

    def forward(self, h, mask):
        scores = self.q_proj(h) @ self.k_proj(h).transpose(1, 2) / h.shape[-1] ** 0.5
        scores = scores.masked_fill(mask[:, None, :] == 0, -1e4)
        h = h + self.o_proj(torch.softmax(scores, dim=-1) @ self.v_proj(h))
        return h + torch.tanh(self.up_proj(h))


class ToyModel(torch.nn.Module):
    def __init__(self, dim=24):
        super().__init__()
        self.embed = torch.nn.Embedding(6, dim)
        self.position = torch.nn.Embedding(128, dim)
        self.blocks = torch.nn.ModuleList([Block(dim), Block(dim)])

    def forward(self, ids, mask):
        h = self.embed(ids) + self.position(torch.arange(ids.shape[1], device=ids.device))
        for block in self.blocks:
            h = block(h, mask)
        return h


class ToyEncoder(TokenLMEncoder):
    """A two-block attention model over single bases with fixed random weights."""

    def _load(self):
        torch.manual_seed(1)
        self._model = ToyModel().to(self.device).eval()
        self._dim, self._pad_id = 24, 5

    def _tokenize(self, sequences):
        return [["ACGTN".index(base) for base in seq] for seq in sequences]

    def _hidden(self, ids, mask):
        return self._model(ids, mask)


def toy(device=None, rc_average=False, model="toy", pooling="mean", adapter=None, adapter_sha256=None, flank=0):
    return ToyEncoder(model, None, rc_average=rc_average, device="cpu", pooling=pooling, adapter=adapter,
                      adapter_sha256=adapter_sha256, flank=flank)


@pytest.fixture
def registered(monkeypatch):
    monkeypatch.setitem(REGISTRY, "toy-lm", EncoderInfo("toy-lm", "window", "toy", "MIT", "torch", False, toy))


def spaced_pairs(n, rng, length=40):
    """Positives carry a G exactly 7 bases after a C somewhere; composition is the same in both classes."""
    sequences, labels = [], []
    for index in range(n):
        bases = list(rng.choice(list("AT"), length))
        at = int(rng.integers(0, length - 8))
        bases[at] = "C"
        elsewhere = [p for p in range(length) if abs(p - at) != 7 and p != at]
        bases[at + 7 if index % 2 else int(rng.choice(elsewhere))] = "G"
        sequences.append("".join(bases))
        labels.append(index % 2)
    return sequences, np.array(labels)


def test_adapter_algebra_and_merge():
    encoder = toy()
    ids, mask = torch.randint(0, 4, (3, 20)), torch.ones(3, 20, dtype=torch.long)
    released = encoder._model(ids, mask)
    trainable = add_adapters(encoder._model, rank=4, alpha=8.0, dropout=0.0)
    assert len(trainable) == 2 * 4 * 2 and all(p.requires_grad for p in trainable)
    assert not any(p.requires_grad for name, p in encoder._model.named_parameters() if ".base." in name)
    assert torch.allclose(encoder._model(ids, mask), released)  # B starts at zero
    with torch.no_grad():
        for parameter in trainable[1::2]:
            parameter.normal_(std=0.1)
    adapted = encoder._model(ids, mask)
    assert not torch.allclose(adapted, released, atol=1e-3)
    arrays = take_adapters(encoder._model)
    assert len(arrays) == 16 and not any(isinstance(m, LoRA) for m in encoder._model.modules())
    assert torch.allclose(encoder._model(ids, mask), released)
    merge(encoder._model, arrays)
    assert torch.allclose(encoder._model(ids, mask), adapted, atol=2e-2)  # the file stores half precision
    with pytest.raises(ValueError, match="does not fit"):
        merge(encoder._model, {f"blocks.9.q_proj|{part}": arrays[f"blocks.0.q_proj|{part}"] for part in "ab"})
    with pytest.raises(ValueError, match="no attention projections"):
        add_adapters(torch.nn.Sequential(torch.nn.Linear(3, 3)))


def test_finetuning_learns_what_a_frozen_probe_cannot(rng):
    from bridge.probe import fit_probe

    train, val, test = (spaced_pairs(n, rng) for n in (600, 200, 400))
    encoder = toy()
    frozen = fit_probe(encoder.embed(train[0]), train[1], encoder.embed(val[0]), val[1], ["background", "pair"])
    before = auroc(test[1] == 1, frozen.predict_proba(encoder.embed(test[0]))[:, 1])
    untouched = encoder.embed(test[0][:5])
    arrays, coef, intercept, record = finetune(encoder, train[0], train[1][:, None], epochs=30, batch_size=32,
                                               rank=8, lr=5e-3, head_lr=5e-3, seed=0)
    assert record["steps"] == 30 * 19 and record["last_loss"] < record["first_loss"] - 0.1
    assert np.array_equal(encoder.embed(test[0][:5]), untouched) and not encoder.adapter  # left as it was
    merge(encoder._model, arrays)
    after = auroc(test[1] == 1, encoder.embed(test[0]) @ coef[0] + intercept[0])
    assert before < 0.65 and after > before + 0.2, (before, after)
    with pytest.raises(ValueError, match="one row per sequence"):
        finetune(toy(), train[0], train[1])
    with pytest.raises(ValueError, match="with and without every label"):
        finetune(toy(), train[0][:8], np.zeros((8, 1)))
    # a run of ten steps, and rows whose label is unknown: they are left out, not turned into an empty batch
    few = np.where(np.arange(40) < 20, train[1][:40], -1)[:, None]
    short = finetune(toy(), train[0][:40], few, epochs=1, batch_size=2, rank=2)[3]
    assert short["steps"] == 10 and short["windows"] == 20 and np.isfinite(short["last_loss"])
    assert not {"validation", "validation_windows", "best_step", "adapt"}.intersection(short)


def test_registered_language_models_take_the_adapter_a_detector_names():
    import inspect

    for name in ("generator-v2-1.2b", "nt-v2-500m", "gena-lm-large-t2t"):  # whatever `bridge finetune` accepts
        assert {"adapter", "adapter_sha256", "flank"} <= set(inspect.signature(REGISTRY[name].factory).parameters)
    with pytest.raises(ValueError, match="cannot carry a fine-tuning adapter"):
        build_encoder({"encoder": "hyenadna-tiny-1k", "adapter": "adapter.npz"})
    with pytest.raises(ValueError, match="cannot read flanks"):
        build_encoder({"encoder": "hyenadna-tiny-1k", "flank": 100})


def test_selection_restores_the_best_adapter_and_head(rng, monkeypatch):
    import bridge.finetune as ft

    train, val = (spaced_pairs(n, rng) for n in (40, 20))
    evaluate = ft._validate
    snapshots = []

    def descending_ap(encoder, head, sequences, targets, batch_size):
        losses, ap = evaluate(encoder, head, sequences, targets, batch_size)
        assert np.isfinite(losses).all() and ((np.array(ap) >= 0) & (np.array(ap) <= 1)).all()
        snapshots.append((
            {name: value.detach().cpu().clone() for name, value in encoder._model.named_parameters()
             if value.requires_grad},
            head.weight.detach().cpu().numpy().copy(), head.bias.detach().cpu().numpy().copy(), tuple(sequences),
        ))
        return losses, [1.0 / len(snapshots)]

    monkeypatch.setattr(ft, "_validate", descending_ap)
    encoder = toy(rc_average=True)
    arrays, coef, intercept, record = finetune(
        encoder, train[0], train[1][:, None], epochs=2, batch_size=8, rank=4, alpha=12, dropout=0,
        select_best=True, validation=(val[0], val[1][:, None]))
    assert [row["step"] for row in record["validation"]] == [3, 5, 8, 10]
    assert [row["epoch"] for row in record["validation"]] == [0.6, 1.0, 1.6, 2.0]
    assert all(np.isfinite(row["training_loss"]) for row in record["validation"])
    assert record["best_step"] == 3 and record["validation_windows"] == 20
    assert all(snapshot[3] == snapshots[0][3] for snapshot in snapshots)
    np.testing.assert_array_equal(coef, snapshots[0][1])
    np.testing.assert_array_equal(intercept, snapshots[0][2])
    assert not np.array_equal(coef, snapshots[-1][1])
    for path in {key.rpartition("|")[0] for key in arrays}:
        np.testing.assert_array_equal(arrays[f"{path}|a"], (snapshots[0][0][f"{path}.a"] * 3).numpy().astype("f2"))
        np.testing.assert_array_equal(arrays[f"{path}|b"], snapshots[0][0][f"{path}.b"].numpy().astype("f2"))


def test_validation_sample_is_fixed_capped_and_has_both_classes():
    from bridge.finetune import _validation_sample

    sequences = [str(i) for i in range(5000)]
    targets = np.zeros((5000, 2), dtype=np.float32)
    targets[-1, 0], targets[-2, 1] = 1, 1
    targets[:20, 1] = -1
    sampled, wanted = _validation_sample(sequences, targets, 2, 17)
    assert len(sampled) == 4000 and len(set(sampled)) == 4000
    assert ((wanted == 1).any(axis=0) & (wanted == 0).any(axis=0)).all()
    again, labels = _validation_sample(sequences, targets, 2, 17)
    assert sampled == again
    np.testing.assert_array_equal(wanted, labels)
    assert sampled != _validation_sample(sequences, targets, 2, 18)[0]
    with pytest.raises(ValueError, match="validation"):
        _validation_sample(sequences, np.zeros((5000, 2)), 2, 17)
    with pytest.raises(ValueError, match="validation"):
        finetune(toy(), ["ACGT", "TGCA"], np.array([[0], [1]]), select_best=True)


def test_validation_scores_each_output_without_unknown_labels(rng):
    from bridge.finetune import _validate
    from bridge.metrics import auprc

    sequences, labels = spaced_pairs(12, rng)
    targets = np.column_stack((labels, 1 - labels)).astype(np.float32)
    targets[:4, 1] = -1
    encoder = toy(rc_average=True)
    head = torch.nn.Linear(encoder.dim, 2)
    with torch.no_grad():
        logits = head(torch.from_numpy(encoder.embed(sequences))).numpy()
    losses, ap = _validate(encoder, head, sequences, targets, 4)
    for col in range(2):
        known = targets[:, col] >= 0
        expected = torch.nn.functional.binary_cross_entropy_with_logits(
            torch.from_numpy(logits[known, col]), torch.from_numpy(targets[known, col]))
        assert losses[col] == pytest.approx(expected.item())
        assert ap[col] == pytest.approx(auprc(targets[known, col], logits[known, col]))


@pytest.mark.parametrize("adapt", ["attention", "all"])
def test_finetune_command_writes_a_detector_with_its_adapter(registered, rng, tmp_path, capsys, adapt):
    rows = [spaced_pairs(n, rng) for n in (400, 150, 150)]
    table = datasets.Table([s for seqs, _ in rows for s in seqs],
                           [("pair" if y else "background") for _, labels in rows for y in labels], None,
                           [split for split, (seqs, _) in zip(("train", "val", "test"), rows) for _ in seqs])
    datasets.write_table(tmp_path / "t.csv", table)
    out = tmp_path / "detector"
    code = main(["finetune", "--encoder", "toy-lm", "--data", str(tmp_path / "t.csv"), "--out", str(out), "--epochs",
                 "10", "--rank", "8", "--alpha", "24", "--adapt", adapt, "--select-best",
                 "--learning-rate", "0.01", "--bootstrap", "0", "--device", "cpu"])
    report = json.loads(capsys.readouterr().out)
    assert code == 0 and report["finetune"]["rank"] == 8 and (out / "adapter.npz").is_file()
    assert report["finetune"]["last_loss"] < report["finetune"]["first_loss"]  # what it learns is tested above
    probe = Probe.load(out)
    spec = probe.meta["encoder"]
    assert spec["adapter"] == "adapter.npz" and len(spec["adapter_sha256"]) == 64 and probe.meta["finetune"]["steps"]
    record = probe.meta["finetune"]
    assert record["alpha"] == 24 and len(record["validation"]) == 20
    best = max(record["validation"], key=lambda row: np.mean(row["validation_ap"]))
    assert record["best_step"] == best["step"]
    with np.load(out / "adapter.npz") as arrays:
        assert any("up_proj" in path for path in arrays) == (adapt == "all")
    assert (probe.mean == 0).all() and (probe.scale == 1).all() and set(probe.thresholds["pair"]) == {"call", "screen"}
    # the directory is the detector: moved elsewhere it loads its adapter and scores as when it was trained
    shutil.copytree(out, tmp_path / "moved")
    detector = Detector.load(tmp_path / "moved", device="cpu")
    assert detector.encoder.spec() == spec
    original = Detector.load(out, device="cpu")
    np.testing.assert_array_equal(detector.probe.predict_proba(detector.encoder.embed(rows[2][0])),
                                  original.probe.predict_proba(original.encoder.embed(rows[2][0])))
    scores = detector.probe.predict_proba(detector.encoder.embed(rows[2][0]))[:, 1]
    assert auroc(rows[2][1] == 1, scores) == pytest.approx(report["metrics"]["test"]["classes"]["pair"]["auroc"])
    plain = build_encoder("toy-lm").embed(rows[2][0][:3])
    assert not np.allclose(plain, detector.encoder.embed(rows[2][0][:3]), atol=1e-3)
    result = scan_sequence(detector, "".join(rows[2][0][:20]), "c")
    assert result.stats["windows"] > 0
    with pytest.raises(ValueError, match="has no adapter yet"):
        finetune(detector.encoder, rows[0][0], rows[0][1][:, None])
    # adapting it to a few more labels keeps the fine-tuned weights with the new detector
    assert main(["train", "--start-from", str(out), "--data", str(tmp_path / "t.csv"), "--out",
                 str(tmp_path / "adapted"), "--bootstrap", "0", "--no-baseline", "--device", "cpu"]) == 0
    capsys.readouterr()
    assert Detector.load(tmp_path / "adapted", device="cpu").encoder.spec() == spec
    shutil.copytree(out, tmp_path / "same")  # adapted in place: the adapter is already where it belongs
    assert main(["train", "--start-from", str(tmp_path / "same"), "--data", str(tmp_path / "t.csv"), "--out",
                 str(tmp_path / "same"), "--bootstrap", "0", "--no-baseline", "--device", "cpu"]) == 0
    # a probe trained on the fine-tuned encoder is a detector of its own and gets the adapter too
    assert main(["train", "--encoder", "toy-lm", "--encoder-option", f"adapter={out / 'adapter.npz'}", "--data",
                 str(tmp_path / "t.csv"), "--out", str(tmp_path / "probed"), "--bootstrap", "0", "--no-baseline",
                 "--device", "cpu"]) == 0
    capsys.readouterr()
    assert Detector.load(tmp_path / "probed", device="cpu").encoder.spec()["adapter_sha256"] == spec["adapter_sha256"]
    # a different adapter file is refused, a missing one is named
    (tmp_path / "moved" / "adapter.npz").write_bytes((out / "adapter.npz").read_bytes()[:-1] + b"x")
    with pytest.raises(ValueError, match="SHA-256 differs"):
        Detector.load(tmp_path / "moved", device="cpu")
    (tmp_path / "moved" / "adapter.npz").unlink()
    with pytest.raises(FileNotFoundError, match="adapter file not found"):
        Detector.load(tmp_path / "moved", device="cpu")
    with pytest.raises(SystemExit, match="not a language-model encoder"):
        main(["finetune", "--encoder", "kmer", "--data", str(tmp_path / "t.csv"), "--out", str(out)])


def test_an_interrupted_finetune_resumes_at_the_evaluation(registered, rng, tmp_path, capsys, monkeypatch):
    import bridge.finetune as ft

    rows = [spaced_pairs(n, rng) for n in (200, 100, 100)]
    table = datasets.Table([s for seqs, _ in rows for s in seqs],
                           [("pair" if y else "background") for _, labels in rows for y in labels], None,
                           [split for split, (seqs, _) in zip(("train", "val", "test"), rows) for _ in seqs])
    datasets.write_table(tmp_path / "t.csv", table)
    out = tmp_path / "detector"
    command = ["finetune", "--encoder", "toy-lm", "--data", str(tmp_path / "t.csv"), "--out", str(out), "--epochs",
               "3", "--rank", "4", "--learning-rate", "0.01", "--bootstrap", "0", "--device", "cpu"]

    def stop(*args, **kwargs):
        raise KeyboardInterrupt

    evaluate = ft.train_window_probe
    monkeypatch.setattr(ft, "train_window_probe", stop)  # the run is cut off after training, during evaluation
    with pytest.raises(KeyboardInterrupt):
        main(command)
    assert (out / ft.STATE_FILE).is_file() and (out / "adapter.npz").is_file() and not (out / "probe.json").exists()
    adapter = (out / "adapter.npz").read_bytes()
    monkeypatch.setattr(ft, "train_window_probe", evaluate)
    train = ft.finetune
    monkeypatch.setattr(ft, "finetune", stop)  # the same command again must not train
    capsys.readouterr()
    assert main(command) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["finetune"]["steps"] and (out / "adapter.npz").read_bytes() == adapter
    assert not (out / ft.STATE_FILE).exists() and Probe.load(out).meta["finetune"] == report["finetune"]
    # a different request does not reuse what an earlier run left
    monkeypatch.setattr(ft, "train_window_probe", stop)
    monkeypatch.setattr(ft, "finetune", train)
    with pytest.raises(KeyboardInterrupt):
        main(command)
    monkeypatch.setattr(ft, "finetune", stop)
    monkeypatch.setattr(ft, "train_window_probe", evaluate)
    with pytest.raises(KeyboardInterrupt):
        main(command[:-6] + ["--learning-rate", "0.02", "--bootstrap", "0", "--device", "cpu"])


def test_a_detector_reads_the_flanks_of_each_window_it_scans(registered, rng, tmp_path, capsys):
    # the label of a 20 bp window depends on the 10 bp before it: readable only with the flank
    def windows(n):
        sequences, labels = [], []
        for index in range(n):
            bases = list(rng.choice(list("AT"), 40))
            if index % 2:
                bases[3:7] = "GGCC"
            sequences.append("".join(bases))
            labels.append("marked" if index % 2 else "background")
        return sequences, labels

    rows = [windows(n) for n in (300, 100, 100)]
    table = datasets.Table([s for seqs, _ in rows for s in seqs], [y for _, labels in rows for y in labels], None,
                           [split for split, (seqs, _) in zip(("train", "val", "test"), rows) for _ in seqs])
    datasets.write_table(tmp_path / "t.csv", table)
    out = tmp_path / "detector"
    assert main(["finetune", "--encoder", "toy-lm", "--encoder-option", "flank=10", "--data", str(tmp_path / "t.csv"),
                 "--out", str(out), "--epochs", "10", "--rank", "8", "--learning-rate", "0.01", "--bootstrap", "0",
                 "--device", "cpu"]) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["metrics"]["test"]["classes"]["marked"]["auroc"] > 0.95
    detector = Detector.load(out, device="cpu")
    assert detector.window == 20 and detector.encoder.flank == 10 and detector.encoder.spec()["flank"] == 10
    # in a scan, a window is embedded with the bases on both sides of it, fewer where the sequence ends
    chromosome = "".join(rows[2][0][:6])
    encoder = detector.encoder
    np.testing.assert_allclose(encoder.embed_at(chromosome, [50, 0, 220], 20),
                               encoder.embed([chromosome[40:80], chromosome[:30], chromosome[210:]]), atol=1e-6)
    # the windows that begin 10 bp into each 40 bp piece see what their label was drawn from
    scores = detector.probe.predict_proba(encoder.embed_at(chromosome, [10 + 40 * i for i in range(6)], 20))[:, 1]
    assert ((scores > 0.5) == np.array([y == "marked" for y in rows[2][1][:6]])).all()
    # the detector file records the scanned window, not the training rows with their flanks
    meta = json.loads((out / "probe.json").read_text())
    assert meta["window"] == 20 and meta["window_range"] == [20, 20] and meta["input_range"] == [40, 40]
    assert meta["encoder"]["flank"] == 10
    # an ordinary scan of a FASTA file scores 20 bp windows, each read with its flanks from the chromosome
    (tmp_path / "c.fa").write_text(f">c\n{chromosome}\n")
    assert main(["scan", "--model", str(out), "--fasta", str(tmp_path / "c.fa"), "--out", str(tmp_path / "scan"),
                 "--stride", "20", "--bedgraph", "--device", "cpu"]) == 0
    assert json.loads(capsys.readouterr().out)["bases"] == 240
    track = np.zeros(12)
    for line in open(tmp_path / "scan.marked.bedgraph"):
        _, start, end, value = line.split()
        track[int(start) // 20 : int(end) // 20] = float(value)
    expected = detector.probe.predict_proba(encoder.embed_at(chromosome, list(range(0, 240, 20)), 20))[:, 1]
    np.testing.assert_allclose(track, expected, atol=1e-4)
    result = scan_sequence(detector, chromosome, "c")
    assert result.stats["windows"] > 0
    # thresholds for a region are calibrated on windows with the flanks a scan of the region gives them
    from bridge.calibration import calibrate_thresholds

    region = (chromosome[50:70], chromosome, 50, None)  # one window, the core of a marked piece
    cut = calibrate_thresholds(detector, [region], 0.5)[0]["marked"]
    in_place = detector.probe.predict_proba(encoder.embed_at(chromosome, [50], 20))[0, 1]
    alone = detector.probe.predict_proba(encoder.embed([chromosome[50:70]]))[0, 1]
    assert cut == pytest.approx(in_place, abs=1e-6) and abs(in_place - alone) > 0.1
    assert main(["train", "--encoder", "toy-lm", "--encoder-option", "flank=20", "--data", str(tmp_path / "t.csv"),
                 "--out", str(tmp_path / "none"), "--bootstrap", "0", "--no-baseline", "--device", "cpu"]) != 0
    assert "leave nothing between two flanks" in capsys.readouterr().err
    with pytest.raises(ValueError, match="flank must be"):
        toy(flank=-1)
