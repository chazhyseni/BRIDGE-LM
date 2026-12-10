from __future__ import annotations

import numpy as np
import pytest
from conftest import GCBinEncoder, GCEncoder

from bridge.encoders import REGISTRY, KmerBinEncoder, KmerEncoder, build_encoder, embed_cached
from bridge.encoders.base import batches_by_budget, batches_by_equal_length
from bridge.sequence import reverse_complement
from bridge.synthetic import random_dna


def test_kmer_spectrum_is_a_strand_invariant_distribution(rng):
    encoder = KmerEncoder(k=4)
    seqs = [random_dna(200, rng) for _ in range(5)]
    emb = encoder.embed(seqs)
    assert emb.shape == (5, encoder.dim) and emb.dtype == np.float32
    assert encoder.dim == 136  # (4^4 + 4^2) / 2 canonical 4-mers
    np.testing.assert_allclose(emb.sum(axis=1), 1.0, rtol=1e-5)
    np.testing.assert_allclose(emb, encoder.embed([reverse_complement(s) for s in seqs]), atol=1e-7)


def test_kmer_counts_are_exact():
    encoder = KmerEncoder(k=1)
    assert encoder.dim == 2  # A/T and C/G
    np.testing.assert_allclose(encoder.embed(["AAAC", "GGNN"]), [[0.75, 0.25], [0.0, 1.0]])


def test_kmer_ignores_kmers_containing_n():
    encoder = KmerEncoder(k=3)
    np.testing.assert_allclose(encoder.embed(["ACGNACG"]), encoder.embed(["ACG"]))
    assert not encoder.embed(["NNNN"]).any()


def test_window_encoder_rejects_empty_and_over_long_sequences():
    encoder = GCEncoder()
    assert encoder.embed([]).shape == (0, 2)
    with pytest.raises(ValueError):
        encoder.embed([""])
    encoder.max_length = 4
    with pytest.raises(ValueError, match="exceeds"):
        encoder.embed(["ACGTA"])


def test_rc_average_averages_both_strands():
    class FirstBase(GCEncoder):
        def _embed(self, sequences):
            return np.array([[float(s[0] == "A"), 1.0] for s in sequences], dtype=np.float32)

    encoder = FirstBase()
    encoder.rc_average = True
    np.testing.assert_allclose(encoder.embed(["ACGG", "ACGT"]), [[0.5, 1.0], [1.0, 1.0]])


def test_kmer_bin_encoder_matches_window_encoder_on_each_bin(rng):
    encoder = KmerBinEncoder(k=3, bin_size=16, context=8, core_length=64)
    assert (encoder.input_length, encoder.flank, encoder.n_bins) == (80, 8, 4)
    chunk = random_dna(encoder.input_length, rng)
    dense = encoder.embed_chunks([chunk])[0]
    reference = KmerEncoder(k=3).embed([chunk[b * 16 : b * 16 + 32] for b in range(4)])
    np.testing.assert_allclose(dense, reference, atol=1e-7)
    with pytest.raises(ValueError, match="exactly"):
        encoder.embed_chunks([chunk[:-1]])


def test_dense_rc_average_restores_forward_bin_order(rng):
    encoder = GCBinEncoder()
    chunk = random_dna(encoder.input_length, rng)
    plain = encoder.embed_chunks([chunk])
    encoder.rc_average = True
    np.testing.assert_allclose(encoder.embed_chunks([chunk]), plain, atol=1e-6)  # GC is strand-symmetric


def test_dense_geometry_is_validated():
    with pytest.raises(ValueError):
        KmerBinEncoder(bin_size=100, core_length=250)
    with pytest.raises(ValueError, match="at least k"):
        KmerBinEncoder(k=6, bin_size=1, context=0, core_length=16)


def test_batching_helpers_respect_the_budget():
    lengths = [5, 50, 7, 49, 6, 200]
    for batch in batches_by_budget(lengths, budget=100):
        assert len(batch) == 1 or len(batch) * max(lengths[i] for i in batch) <= 100
    assert sorted(i for b in batches_by_budget(lengths, 100) for i in b) == list(range(6))
    equal = batches_by_equal_length([4, 4, 4, 9, 4], budget=8)
    assert all(len({[4, 4, 4, 9, 4][i] for i in b}) == 1 for b in equal)
    assert sorted(i for b in equal for i in b) == list(range(5))
    assert max(len(b) for b in equal) == 2


def test_registry_builds_and_round_trips_specs():
    assert {"kmer", "kmer-bins"} <= set(REGISTRY)
    encoder = build_encoder({"encoder": "kmer", "k": 5})
    assert encoder.name == "kmer" and encoder.spec() == {"encoder": "kmer", "rc_average": False, "k": 5}
    rebuilt = build_encoder(encoder.spec())
    assert rebuilt.spec() == encoder.spec() and rebuilt.fingerprint() == encoder.fingerprint()
    dense = build_encoder({"encoder": "kmer-bins", "bin_size": 32, "core_length": 320})
    assert build_encoder(dense.spec()).spec() == dense.spec()
    with pytest.raises(ValueError, match="unknown encoder"):
        build_encoder("no-such-model")


def test_registry_entries_are_complete():
    for info in REGISTRY.values():
        assert info.mode in ("window", "dense")
        assert info.summary and info.license and info.requires


def test_embed_cached_reuses_and_keys_on_content(tmp_path, rng):
    calls = []

    class Counting(GCEncoder):
        def _embed(self, sequences):
            calls.append(len(sequences))
            return super()._embed(sequences)

    encoder = Counting()
    seqs = [random_dna(30, rng) for _ in range(4)]
    first = embed_cached(encoder, seqs, tmp_path)
    second = embed_cached(encoder, seqs, tmp_path)
    np.testing.assert_array_equal(first, second)
    assert calls == [4]
    embed_cached(encoder, seqs[:3], tmp_path)
    assert calls == [4, 3]


def test_combined_encoder_joins_a_window_with_the_dense_bins_over_it(rng):
    from bridge.encoders import encoder_info
    from bridge.encoders.combined import ContextEncoder

    sequence = random_dna(300, rng)
    encoder = ContextEncoder(GCEncoder(), GCBinEncoder())  # 8 bp bins in 64 bp cores
    starts = [0, 13, 50, 60, 120, 276]  # windows inside a core, across two cores, and over the clipped last bin
    out = encoder.embed_at(sequence, starts, 24)
    assert out.shape == (6, 4) and out.dtype == np.float32 and encoder.dim == 4 and encoder.name == "gc+gc-bins"
    for row, start in zip(out, starts):
        lo, hi = start // 8 * 8, -(-(start + 24) // 8) * 8
        window, bins = sequence[start : start + 24], sequence[lo:hi]
        expected = [(window.count("G") + window.count("C")) / 24, 1, (bins.count("G") + bins.count("C")) / (hi - lo), 1]
        np.testing.assert_allclose(row, expected, rtol=1e-6)
    np.testing.assert_allclose(encoder.embed_at(sequence, starts[::-1], 24), out[::-1])  # any order, cores recomputed
    assert encoder.spec() == {"encoder": "gc+gc-bins", "parts": [GCEncoder().spec(), GCBinEncoder().spec()]}
    with pytest.raises(ValueError, match="inside its chromosome"):
        encoder.embed([sequence])
    with pytest.raises(ValueError, match="exceed the 64 bp core"):
        encoder.embed_at(sequence, [0], 65)
    with pytest.raises(ValueError, match="plain window encoder"):
        ContextEncoder(encoder, GCBinEncoder())

    built = build_encoder("kmer+kmer-bins")
    assert built.name == "kmer+kmer-bins" and built.needs_context and built.dim == built.window.dim + built.dense.dim
    assert build_encoder(built.spec()).fingerprint() == built.fingerprint()
    info = encoder_info("kmer+kmer-bins")
    assert info.mode == "window" and not info.gpu_required and "kmer+kmer-bins" not in REGISTRY
    for bad in ("kmer+kmer", "kmer-bins+kmer", "kmer+kmer-bins+kmer-bins", "kmer+nope"):
        with pytest.raises(ValueError, match="WINDOW\\+DENSE"):
            encoder_info(bad)
    with pytest.raises(ValueError, match="must be kmer and kmer-bins"):
        build_encoder({"encoder": "kmer+kmer-bins", "parts": ["kmer-bins", "kmer"]})


def test_windows_embedded_in_place_are_checked_and_never_cached_by_sequence(rng, tmp_path):
    from bridge.encoders.combined import ContextEncoder, embed_in_place

    encoder = ContextEncoder(GCEncoder(), GCBinEncoder())
    genome = {"c": "A" * 16 + "G" * 16, "d": "A" * 32}
    placed = embed_in_place(encoder, ["c:0-8", "d:8-20"], ["A" * 8, "A" * 12], genome.__getitem__)
    np.testing.assert_allclose(placed.embed(["A" * 12, "A" * 8]), [[0, 1, 0, 1], [0, 1, 0, 1]])
    assert placed.name == "gc+gc-bins" and placed.spec() == encoder.spec() and not placed.cacheable
    # the same sequence at another place has another vector, so a cache keyed by sequence must not serve it
    np.testing.assert_allclose(embed_cached(placed, ["A" * 8], tmp_path), [[0, 1, 0, 1]])
    moved = embed_in_place(encoder, ["c:12-20"], ["AAAAGGGG"], genome.__getitem__)
    again = embed_in_place(encoder, ["e:0-8"], ["AAAAGGGG"], {"e": "AAAAGGGG" + "G" * 8}.__getitem__)
    np.testing.assert_allclose(embed_cached(moved, ["AAAAGGGG"], tmp_path), [[0.5, 1, 0.5, 1]])
    np.testing.assert_allclose(embed_cached(again, ["AAAAGGGG"], tmp_path), [[0.5, 1, 0.5, 1]])
    assert not list(tmp_path.iterdir())
    with pytest.raises(ValueError, match="were not embedded in place"):
        placed.embed(["ACGT"])
    for name, sequence in (("c:0-16", "AAAA"), ("c:24-40", "G" * 8), ("c:0-8", "C" * 8)):
        with pytest.raises(ValueError, match="not the sequence at that position"):
            embed_in_place(encoder, [name], [sequence], genome.__getitem__)
    for name in ("c", "c:8", "c:8-8", ":0-8", "c:x-8", "c:0-8:shuffled1"):
        with pytest.raises(ValueError, match="has no position"):
            embed_in_place(encoder, [name], ["A" * 8], genome.__getitem__)


def test_a_detector_reloads_the_local_checkpoint_it_was_trained_on(tmp_path, monkeypatch):
    """Evo 2 with a stand-in for its package: the saved encoder names its weights and refuses others."""
    import sys
    import types

    from bridge.encoders import lm
    from bridge.encoders.base import checkpoint_identity

    class FakeEvo2:
        def __init__(self, model, local_path=None):
            self.loaded = local_path

    monkeypatch.setitem(sys.modules, "evo2", types.SimpleNamespace(Evo2=FakeEvo2))
    cuda = types.SimpleNamespace(is_available=lambda: True)
    monkeypatch.setattr(lm, "require_torch", lambda: types.SimpleNamespace(cuda=cuda))
    monkeypatch.setattr(lm.Evo2Encoder, "_run", lambda self, sequences: np.zeros((len(sequences), 4), np.float32))
    first, second = tmp_path / "a.pt", tmp_path / "b.pt"
    first.write_bytes(b"weights of the first checkpoint")
    second.write_bytes(b"weights of another checkpoint!!")  # same size, other content
    assert checkpoint_identity(first) != checkpoint_identity(second)

    encoder = build_encoder({"encoder": "evo2-7b", "local_path": str(first)})
    spec = encoder.spec()
    assert spec["local_path"] == str(first) and spec["checkpoint_id"] == checkpoint_identity(first)
    assert build_encoder(spec)._evo.loaded == str(first)  # what Detector.load does with the saved specification
    assert "local_path" not in build_encoder("evo2-7b").spec()  # weights fetched by the package: nothing recorded

    with pytest.raises(ValueError, match="not the checkpoint"):
        build_encoder({**spec, "local_path": str(second)})
    moved = tmp_path / "elsewhere.pt"
    first.rename(moved)
    with pytest.raises(FileNotFoundError, match="BRIDGE_EVO2_CHECKPOINT"):
        build_encoder(spec)
    monkeypatch.setenv("BRIDGE_EVO2_CHECKPOINT", str(moved))  # the same weights on another machine
    assert build_encoder(spec)._evo.loaded == str(moved)
    monkeypatch.setenv("BRIDGE_EVO2_CHECKPOINT", str(second))
    with pytest.raises(ValueError, match="not the checkpoint"):
        build_encoder(spec)
    with pytest.raises(ValueError, match="path is missing"):
        build_encoder({"encoder": "evo2-7b", "checkpoint_id": spec["checkpoint_id"]})



def test_alphagenome_reloads_the_local_checkpoint_it_was_trained_on(tmp_path, monkeypatch):
    """AlphaGenome with stand-ins for JAX and its package: a checkpoint directory is named, reloaded and checked."""
    import sys
    import types

    from bridge.encoders.base import checkpoint_identity

    class FakeModel:
        _params = _state = None

        def __init__(self, source):
            self.source = source

        def _trunk_apply_fn(self, params, state, one_hot, organism):
            bins = np.full((1, one_hot.shape[1] // 128, 3072), float(organism[0]), np.float32)
            return types.SimpleNamespace(embeddings_128bp=bins)

    dna_model = types.SimpleNamespace(create=FakeModel, create_from_huggingface=lambda name: FakeModel("hub:" + name))
    monkeypatch.setitem(sys.modules, "jax", types.SimpleNamespace(jit=lambda f: f))
    monkeypatch.setitem(sys.modules, "alphagenome_research", types.SimpleNamespace())
    monkeypatch.setitem(sys.modules, "alphagenome_research.model", types.SimpleNamespace(dna_model=dna_model))
    first, second = tmp_path / "a", tmp_path / "b"
    for directory, content in ((first, b"weights of the first"), (second, b"weights of another!!")):  # equal sizes
        directory.mkdir()
        (directory / "params.npz").write_bytes(content)
    assert checkpoint_identity(first) != checkpoint_identity(second)

    options = {"encoder": "alphagenome", "input_length": 16_384, "organism": "mouse"}
    encoder = build_encoder({**options, "checkpoint_path": str(first)})
    spec = encoder.spec()
    assert spec["checkpoint_path"] == str(first) and spec["checkpoint_id"] == checkpoint_identity(first)
    assert build_encoder(spec)._model.source == str(first)
    hub = build_encoder(options)
    assert hub._model.source == "hub:all_folds" and "checkpoint_path" not in hub.spec()
    bins = encoder.embed_chunks(["ACGT" * 4096])
    assert bins.shape == (1, 64, 3072) and float(bins.min()) == 1.0  # the central half; organism index of mouse

    with pytest.raises(ValueError, match="not the checkpoint"):
        build_encoder({**spec, "checkpoint_path": str(second)})
    moved = tmp_path / "elsewhere"
    first.rename(moved)
    with pytest.raises(FileNotFoundError, match="BRIDGE_ALPHAGENOME_CHECKPOINT"):
        build_encoder(spec)
    monkeypatch.setenv("BRIDGE_ALPHAGENOME_CHECKPOINT", str(moved))
    assert build_encoder(spec)._model.source == str(moved)
    with pytest.raises(ValueError, match="path is missing"):
        build_encoder({**options, "checkpoint_id": spec["checkpoint_id"]})
