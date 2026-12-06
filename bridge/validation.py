"""Self-test of an encoder inside BRIDGE-LM.

``validate_encoder`` checks the contract every encoder must honour (shape,
finiteness, determinism, independence from batch composition, strand
behaviour) and then runs a complete train-scan-evaluate cycle on synthetic
data with known planted elements. It verifies that the software and the
encoder integration work on the current machine; it says nothing about
accuracy on real genomes.
"""

from __future__ import annotations

import tempfile
import time
from pathlib import Path
from typing import Any

import numpy as np

from . import synthetic
from .datasets import Table
from .encoders import DenseEncoder, Encoder, WindowEncoder, build_encoder
from .encoders.combined import ContextEncoder, embed_in_place
from .genome import Genome
from .metrics import interval_metrics
from .scan import Detector, ScanConfig, scan_sequence
from .sequence import reverse_complement
from .train import train_window_probe
from .train_dense import train_dense_probe

MIN_COSINE = 0.999
MIN_AUROC = 0.8
MIN_RECALL = 0.5


def _cosine(a: np.ndarray, b: np.ndarray) -> float:
    """Smallest row-wise cosine similarity between two ``(n, dim)`` arrays."""
    a, b = a.reshape(-1, a.shape[-1]).astype(np.float64), b.reshape(-1, b.shape[-1]).astype(np.float64)
    norm = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    return float(np.min(np.sum(a * b, axis=1) / np.where(norm > 0, norm, 1.0)))


class _Report:
    def __init__(self) -> None:
        self.checks: list[dict[str, Any]] = []

    def add(self, name: str, passed: bool, detail: str = "") -> None:
        self.checks.append({"check": name, "passed": bool(passed), "detail": detail})


def _window_contract(encoder: WindowEncoder, report: _Report, rng: np.random.Generator) -> None:
    seqs = [synthetic.random_dna(240, rng) for _ in range(6)]
    first = encoder.embed(seqs)
    report.add("shape", first.shape == (6, encoder.dim) and first.dtype == np.float32, str(first.shape))
    report.add("finite", bool(np.isfinite(first).all()))
    report.add("non_degenerate", bool(np.ptp(first, axis=0).max() > 0), "embeddings differ between sequences")
    report.add("deterministic", _cosine(first, encoder.embed(seqs)) >= MIN_COSINE)
    mixed = [seqs[0][:120], seqs[1], seqs[2] + seqs[3][:120]]
    together = encoder.embed(mixed)
    alone = np.concatenate([encoder.embed([s]) for s in mixed])
    similarity = _cosine(together, alone)
    report.add("batch_independent", similarity >= MIN_COSINE, f"min cosine {similarity:.6f}")
    if encoder.rc_average or encoder.strand_invariant:
        similarity = _cosine(first, encoder.embed([reverse_complement(s) for s in seqs]))
        report.add("strand_invariant", similarity >= MIN_COSINE, f"min cosine {similarity:.6f}")
    with_n = seqs[0][:100] + "N" * 12 + seqs[0][112:]
    report.add("tolerates_N", bool(np.isfinite(encoder.embed([with_n])).all()))


def _window_cycle(encoder: WindowEncoder, report: _Report, seed: int) -> dict[str, Any]:
    table = synthetic.window_table(n_per_class=200, window=240, seed=seed)
    probe = train_window_probe(encoder, table, ["background", "element"], n_boot=50, seed=seed)
    test = probe.meta["metrics"]["test"]["classes"]["element"]
    report.add("probe_auroc", test["auroc"] >= MIN_AUROC, f"synthetic test AUROC {test['auroc']:.3f}")
    sequences, truth = synthetic.genome({"synthetic": 24_000}, element_length=320, spacing=4000, seed=seed + 1)
    result = scan_sequence(Detector(encoder, probe), sequences["synthetic"], "synthetic", config=ScanConfig(stride=60))
    agreement = interval_metrics([_interval(e) for e in result.elements], truth, min_overlap=0.25)
    report.add("scan_recall", agreement["element_recall"] >= MIN_RECALL,
               f"{agreement['element_recall']:.2f} of {len(truth)} planted elements recovered")
    return {"synthetic_test": test, "synthetic_scan": agreement, "scan_stats": result.stats,
            "baseline": probe.meta["metrics"].get("baseline")}


def _interval(element):
    from .intervals import Interval

    return Interval(element.chrom, element.start, element.end, element.label)


def _dense_contract(encoder: DenseEncoder, report: _Report, rng: np.random.Generator) -> None:
    chunk = synthetic.random_dna(encoder.input_length, rng)
    first = encoder.embed_chunks([chunk])
    report.add("shape", first.shape == (1, encoder.n_bins, encoder.dim) and first.dtype == np.float32, str(first.shape))
    report.add("finite", bool(np.isfinite(first).all()))
    report.add("non_degenerate", bool(np.ptp(first[0], axis=0).max() > 0), "embeddings differ between bins")
    report.add("deterministic", _cosine(first, encoder.embed_chunks([chunk])) >= MIN_COSINE)
    # Strand averaging must give bin-aligned, strand-independent embeddings for any dense encoder.
    original = encoder.rc_average
    encoder.rc_average = True
    try:
        averaged = encoder.embed_chunks([chunk])
        flipped = encoder.embed_chunks([reverse_complement(chunk)])[:, ::-1]
    finally:
        encoder.rc_average = original
    similarity = _cosine(averaged, flipped)
    report.add("rc_average_strand_invariant", similarity >= MIN_COSINE, f"min cosine {similarity:.6f}")
    padded = "N" * encoder.flank + chunk[encoder.flank :]
    report.add("tolerates_N", bool(np.isfinite(encoder.embed_chunks([padded])).all()))


def _dense_cycle(encoder: DenseEncoder, report: _Report, seed: int, workdir: Path) -> dict[str, Any]:
    core = encoder.core_length
    element_length = max(320, 4 * encoder.bin_size)
    spacing = max(4096, core // 24)
    lengths = {"train": 3 * core, "val": core, "test": core}
    sequences, truth = synthetic.genome(lengths, element_length=element_length, spacing=spacing, seed=seed)
    fasta = workdir / "synthetic.fa"
    synthetic.write_genome(fasta, sequences)
    genome = Genome(fasta)
    try:
        probe = train_dense_probe(encoder, genome, {"element": truth},
                                  {"train": ["train"], "val": ["val"], "test": ["test"]}, n_boot=50, seed=seed)
    finally:
        genome.close()
    test = probe.meta["metrics"]["test"]["classes"]["element"]
    report.add("probe_auroc", test["auroc"] >= MIN_AUROC, f"synthetic test AUROC {test['auroc']:.3f}")
    result = scan_sequence(Detector(encoder, probe), sequences["test"], "test")
    reference = [iv for iv in truth if iv.chrom == "test"]
    agreement = interval_metrics([_interval(e) for e in result.elements], reference, min_overlap=0.25)
    report.add("scan_recall", agreement["element_recall"] >= MIN_RECALL,
               f"{agreement['element_recall']:.2f} of {len(reference)} planted elements recovered")
    return {"synthetic_test": test, "synthetic_scan": agreement, "scan_stats": result.stats,
            "baseline": probe.meta["metrics"].get("baseline")}


def _context_contract(encoder: ContextEncoder, report: _Report, rng: np.random.Generator) -> None:
    dense, window = encoder.dense, 240
    sequence = synthetic.random_dna(dense.core_length + 4 * window, rng)
    starts = np.array([0, 3 * window + 7, dense.core_length - window // 2, dense.core_length + window])
    first = encoder.embed_at(sequence, starts, window)
    report.add("shape", first.shape == (4, encoder.dim) and first.dtype == np.float32, str(first.shape))
    report.add("finite", bool(np.isfinite(first).all()))
    report.add("non_degenerate", bool(np.ptp(first, axis=0).max() > 0), "embeddings differ between windows")
    again = sequence[:1] + sequence[1:]  # an equal sequence in a new object: nothing is reused
    report.add("deterministic", _cosine(first, encoder.embed_at(again, starts, window)) >= MIN_COSINE)
    similarity = _cosine(first[::-1], encoder.embed_at(again, starts[::-1], window))
    report.add("order_independent", similarity >= MIN_COSINE, f"min cosine {similarity:.6f}")
    own = encoder.window.embed([sequence[s : s + window] for s in starts])
    bins = dense.embed_chunks([dense.chunk(sequence, 0)])[0]
    lo, hi = starts[1] // dense.bin_size, -(-(starts[1] + window) // dense.bin_size)
    expected = bins[lo:hi].mean(axis=0)  # the dense part of the second window, which lies in the first core
    similarity = min(_cosine(first[:, : own.shape[1]], own), _cosine(first[1:2, own.shape[1] :], expected[None]))
    report.add("joins_its_parts", similarity >= MIN_COSINE, f"min cosine {similarity:.6f}")
    with_n = sequence[:100] + "N" * 12 + sequence[112:]
    report.add("tolerates_N", bool(np.isfinite(encoder.embed_at(with_n, starts[:1], window)).all()))


def _context_cycle(encoder: ContextEncoder, report: _Report, seed: int) -> dict[str, Any]:
    core, window = encoder.dense.core_length, 240
    unit = core * -(-98_304 // core)  # whole cores, about 100 kb or more
    lengths = {"train": 2 * unit, "val": unit, "test": unit}
    sequences, truth = synthetic.genome(lengths, element_length=320, spacing=max(4096, core // 24), seed=seed)
    rng = np.random.default_rng(seed)
    rows = []
    for element in truth:  # a window on each planted element and one between it and the next
        between = element.end + int(rng.integers(400, 1200))
        for start, label in ((element.start + 40, "element"), (between, "background")):
            if start + window <= lengths[element.chrom]:
                rows.append((sequences[element.chrom][start : start + window], label, element.chrom,
                             f"{element.chrom}:{start}-{start + window}"))
    table = Table([r[0] for r in rows], [r[1] for r in rows], [r[2] for r in rows], [r[2] for r in rows],
                  [r[3] for r in rows])
    placed = embed_in_place(encoder, table.names, table.sequences, sequences.__getitem__)
    probe = train_window_probe(placed, table, ["background", "element"], n_boot=50, seed=seed)
    test = probe.meta["metrics"]["test"]["classes"]["element"]
    report.add("probe_auroc", test["auroc"] >= MIN_AUROC, f"synthetic test AUROC {test['auroc']:.3f}")
    lo = unit // 2 // 60 * 60  # a stretch of the test chromosome, scanned with the chromosome as context
    result = scan_sequence(Detector(encoder, probe), sequences["test"][lo : lo + 24_000], "test", lo,
                           config=ScanConfig(stride=60), context=sequences["test"])
    reference = [iv for iv in truth if iv.chrom == "test" and lo <= iv.start and iv.end <= lo + 24_000]
    agreement = interval_metrics([_interval(e) for e in result.elements], reference, min_overlap=0.25)
    report.add("scan_recall", agreement["element_recall"] >= MIN_RECALL,
               f"{agreement['element_recall']:.2f} of {len(reference)} planted elements recovered")
    return {"synthetic_test": test, "synthetic_scan": agreement, "scan_stats": result.stats,
            "baseline": probe.meta["metrics"].get("baseline")}


def validate_encoder(name: str | Encoder, device: str | None = None, seed: int = 0) -> dict[str, Any]:
    """Run the contract checks and the synthetic end-to-end cycle for one encoder."""
    started = time.time()
    report = _Report()
    out: dict[str, Any] = {"encoder": name if isinstance(name, str) else name.name}
    try:
        encoder = build_encoder(name, device=device) if isinstance(name, str) else name
        out.update(mode=encoder.mode, dim=encoder.dim, spec=encoder.spec(),
                   load_seconds=round(time.time() - started, 1))
        rng = np.random.default_rng(seed)
        if isinstance(encoder, ContextEncoder):
            _context_contract(encoder, report, rng)
            out["results"] = _context_cycle(encoder, report, seed)
        elif isinstance(encoder, WindowEncoder):
            _window_contract(encoder, report, rng)
            out["results"] = _window_cycle(encoder, report, seed)
        else:
            assert isinstance(encoder, DenseEncoder)
            out.update(input_length=encoder.input_length, core_length=encoder.core_length, bin_size=encoder.bin_size)
            _dense_contract(encoder, report, rng)
            with tempfile.TemporaryDirectory() as tmp:
                out["results"] = _dense_cycle(encoder, report, seed, Path(tmp))
    except Exception as exc:  # report the failure instead of aborting a multi-encoder run
        report.add("completed", False, f"{type(exc).__name__}: {exc}")
    out["checks"] = report.checks
    out["passed"] = bool(report.checks) and all(check["passed"] for check in report.checks)
    out["seconds"] = round(time.time() - started, 1)
    return out
