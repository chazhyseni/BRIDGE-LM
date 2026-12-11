"""Call thresholds estimated from the sequence that is scanned (``bridge scan --call-fraction``)."""

from __future__ import annotations

from typing import Any, Iterable

import numpy as np

from .encoders import DenseEncoder
from .genome import pool_bins
from .scan import Detector, Usable


def _stretch(item: Any) -> tuple[str, str | None, int, np.ndarray | None]:
    """A scanned stretch as ``(sequence, chromosome or None, offset in it, soft mask or None)``."""
    if isinstance(item, str):
        return item, None, 0, None
    sequence, context, offset, *rest = item
    return sequence, context, offset, rest[0] if rest else None


def _calibrate_dense(detector: Detector, sequences: Iterable[Any], fraction: float, max_n_fraction: float,
                     n_chunks: int, rng: np.random.Generator, max_masked: float | None) -> tuple[dict[str, float], int]:
    """As :func:`calibrate_thresholds`, on the bins of a uniform sample of at most ``n_chunks`` chunks."""
    encoder, probe = detector.encoder, detector.probe
    assert isinstance(encoder, DenseEncoder)
    pool = int(probe.meta.get("pool_bins", 1))
    keys, sample = np.zeros(0), []
    for sequence, _, _, masked in map(_stretch, sequences):
        n_total = len(sequence) // encoder.bin_size
        if not n_total:
            continue
        valid = Usable(sequence, max_n_fraction, masked, max_masked)(np.arange(n_total) * encoder.bin_size,
                                                                     encoder.bin_size)
        starts = np.arange(0, n_total * encoder.bin_size, encoder.core_length)
        drawn = rng.random(len(starts))
        first = starts // encoder.bin_size
        usable = np.array([valid[i : i + encoder.n_bins].any() for i in first])
        merged = np.concatenate([keys, drawn[usable]])
        keep = np.argsort(merged, kind="stable")[:n_chunks]
        new = np.flatnonzero(usable)  # only chunks that enter the sample are cut out
        sample = [sample[i] if i < len(keys) else
                  (encoder.chunk(sequence, int(starts[new[i - len(keys)]])),
                   valid[first[new[i - len(keys)]] : first[new[i - len(keys)]] + encoder.n_bins]) for i in keep]
        keys = merged[keep]
    if not sample:
        raise ValueError("no bin without too many N or masked bases to calibrate on")
    scores = np.vstack([probe.scores(pool_bins(encoder.embed_chunks([chunk])[0], pool)[: len(valid)][valid])
                        for chunk, valid in sample])
    cut = np.quantile(scores, 1 - fraction, axis=0)
    return {name: float(cut[probe.classes.index(name)]) for name in probe.positive_classes}, len(scores)


def _calibrate_in_context(detector: Detector, sequences: Iterable[Any], fraction: float, max_n_fraction: float,
                          n_chunks: int, rng: np.random.Generator,
                          max_masked: float | None) -> tuple[dict[str, float], int]:
    """As :func:`calibrate_thresholds`, for an encoder that reads the chromosome around a window.

    The non-overlapping windows inside a uniform sample of at most
    ``n_chunks`` cores of its dense part are scored, so that the dense part
    runs once per sampled core.
    """
    encoder, probe, window = detector.encoder, detector.probe, detector.window
    core = encoder.dense.core_length
    keys: dict[tuple[int, int], float] = {}  # one draw per core of a chromosome, however many stretches fall in it
    sample: dict[tuple[int, int], tuple[str, list[np.ndarray]]] = {}
    previous, serial = None, 0
    for sequence, context, offset, masked in map(_stretch, sequences):
        context = sequence if context is None else context
        serial += context is not previous  # stretches of one chromosome arrive together
        previous = context
        local = np.arange(0, len(sequence) - window + 1, window)
        if not len(local):
            continue
        starts = offset + local[Usable(sequence, max_n_fraction, masked, max_masked)(local, window)]
        starts = starts[starts // core == (starts + window - 1) // core]  # windows that lie within one core
        for index in np.unique(starts // core).tolist():
            ident = (serial, index)
            keys.setdefault(ident, float(rng.random()))
            if ident in sample or len(sample) < n_chunks or keys[ident] < max(keys[other] for other in sample):
                sample.setdefault(ident, (context, []))[1].append(starts[starts // core == index])
                if len(sample) > n_chunks:
                    del sample[max(sample, key=keys.__getitem__)]
    if not sample:
        raise ValueError(f"no window of {window} bp without too many N or masked bases to calibrate on")
    scores = np.vstack([probe.scores(encoder.embed_at(context, np.concatenate(starts), window))
                        for context, starts in sample.values()])
    cut = np.quantile(scores, 1 - fraction, axis=0)
    return {name: float(cut[probe.classes.index(name)]) for name in probe.positive_classes}, len(scores)


def calibrate_thresholds(detector: Detector, sequences: Iterable[Any], fraction: float, max_n_fraction: float = 0.1,
                         n_windows: int = 20000, seed: int = 0, n_chunks: int = 64,
                         max_masked_fraction: float | None = None) -> tuple[dict[str, float], int]:
    """Thresholds that a fraction ``fraction`` of the windows of ``sequences`` exceeds, per class.

    An item of ``sequences`` is a sequence, or ``(sequence, chromosome,
    offset)`` for a stretch that begins at ``offset`` of its chromosome
    (``None`` if the encoder does not read it), optionally followed by the
    soft mask of the stretch. With ``max_masked_fraction`` the windows that a
    scan would skip as masked are left out here too, so the fraction refers
    to the windows that can be called.

    A uniform sample of at most ``n_windows`` non-overlapping windows is
    scored, and the threshold of a class is the ``1 - fraction`` quantile of
    its probability. No labels are needed, so the thresholds follow the score
    distribution of the genome being scanned instead of that of the species
    the detector was validated on. Among mutually exclusive classes a window
    is still called only for its best-scoring class, so each class is called
    in at most that fraction of the windows. A dense detector is calibrated
    on the bins of at most ``n_chunks`` chunks drawn the same way, and a
    detector that reads genomic context on the windows of as many cores
    (:func:`_calibrate_in_context`). Returns the thresholds and the sample
    size (windows, or bins).
    """
    probe = detector.probe
    if probe.is_regression:
        raise ValueError("a call fraction applies to classifiers only")
    if not 0 < fraction < 1:
        raise ValueError("the call fraction must lie strictly between 0 and 1")
    rng = np.random.default_rng(seed)
    if detector.mode == "dense":
        return _calibrate_dense(detector, sequences, fraction, max_n_fraction, n_chunks, rng, max_masked_fraction)
    if detector.encoder.needs_context:
        return _calibrate_in_context(detector, sequences, fraction, max_n_fraction, n_chunks, rng,
                                     max_masked_fraction)
    window, flank = detector.window, detector.encoder.flank
    keys, sample = np.zeros(0), []
    for sequence, context, offset, masked in map(_stretch, sequences):
        source, shift = (sequence, 0) if context is None else (context, offset)  # flanks come from the chromosome
        starts = np.arange(0, len(sequence) - window + 1, window)
        if not len(starts):
            continue
        starts = starts[Usable(sequence, max_n_fraction, masked, max_masked_fraction)(starts, window)] + shift
        drawn = rng.random(len(starts))
        if len(keys) == n_windows:  # only windows that would enter the sample are cut out
            starts, drawn = starts[drawn < keys.max()], drawn[drawn < keys.max()]
        merged = np.concatenate([keys, drawn])
        pool = sample + [source[max(0, s - flank) : s + window + flank] for s in starts]
        keep = np.argsort(merged, kind="stable")[:n_windows]
        keys, sample = merged[keep], [pool[i] for i in keep]
    if not sample:
        raise ValueError(f"no window of {window} bp without too many N or masked bases to calibrate on")
    scores = np.vstack([probe.scores(detector.encoder.embed(sample[lo : lo + 512]))
                        for lo in range(0, len(sample), 512)])
    cut = np.quantile(scores, 1 - fraction, axis=0)
    return {name: float(cut[probe.classes.index(name)]) for name in probe.positive_classes}, len(sample)
