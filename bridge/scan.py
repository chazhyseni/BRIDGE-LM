"""Genome scanning: score tracks from a detector and element calling.

A :class:`Detector` pairs a frozen encoder with the probe trained on it. A
scan turns a sequence into a per-bin probability track and then into called
elements:

* window detectors classify overlapping windows. A bin's score is the mean
  probability of the windows covering it and its support is the fraction of
  those windows that were classified positive; a bin is called when its
  support reaches ``min_support``. Window-level thresholds are therefore
  applied to windows, the unit they were tuned on, never to averaged scores;
* dense detectors embed long chunks once and classify every output bin.

Classes of a multiclass detector compete for each bin; the labels of a
multilabel detector are called independently, so their elements may overlap.
A regression detector yields a track of predicted values and no elements.

An optional screening detector can restrict where a (more expensive) window
detector is run.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from .detectors import resolve
from .encoders import DenseEncoder, Encoder, WindowEncoder, build_encoder
from .genome import pool_bins
from .intervals import merge_spans
from .probe import Probe
from .sequence import encode_bases

logger = logging.getLogger(__name__)


def encoder_spec(probe: Probe, directory: str | Path) -> dict[str, Any]:
    """The encoder of a saved detector; a fine-tuning adapter is a file in the detector's directory."""
    def placed(spec: dict[str, Any]) -> dict[str, Any]:
        spec = dict(spec)
        if "adapter" in spec:
            spec["adapter"] = str(Path(directory) / spec["adapter"])
        if "parts" in spec:
            spec["parts"] = [placed(part) for part in spec["parts"]]
        return spec

    return placed(probe.meta["encoder"])


def adapter_files(spec: dict[str, Any]) -> list[str]:
    """The adapter files an encoder specification names, those of the parts of a combined encoder included."""
    own = [spec["adapter"]] if spec.get("adapter") else []
    return own + [path for part in spec.get("parts", []) for path in adapter_files(part)]


@dataclass
class Detector:
    """An encoder together with the probe trained on its embeddings."""

    encoder: Encoder
    probe: Probe

    @classmethod
    def load(cls, directory: str | Path, device: str | None = None) -> Detector:
        """Load a detector from a directory, or a bundled detector by name."""
        probe = Probe.load(resolve(directory))
        if "encoder" not in probe.meta:
            raise ValueError(f"{directory}: probe metadata does not name an encoder")
        detector = cls(build_encoder(encoder_spec(probe, resolve(directory)), device=device), probe)
        detector.check()
        return detector

    def check(self) -> None:
        if self.encoder.dim != self.probe.mean.shape[0]:
            raise ValueError(
                f"probe expects {self.probe.mean.shape[0]}-dimensional embeddings but encoder "
                f"{self.encoder.name} produces {self.encoder.dim}"
            )
        if self.probe.meta.get("mode", self.encoder.mode) != self.encoder.mode:
            raise ValueError("probe and encoder disagree on window/dense mode")

    @property
    def mode(self) -> str:
        return self.encoder.mode

    @property
    def window(self) -> int:
        """Window length (bp) the probe was trained on (window mode)."""
        return int(self.probe.meta["window"])


@dataclass
class ScanConfig:
    """Scan parameters; ``None`` means "derive from the detector"."""

    stride: int | None = None
    min_length: int | None = None
    merge_gap: int | None = None
    max_n_fraction: float = 0.1
    max_masked_fraction: float | None = None  # with a soft mask: skip windows/bins masked by more than this
    min_support: float = 0.5
    thresholds: dict[str, float] = field(default_factory=dict)
    batch_windows: int = 1024


@dataclass
class Track:
    """Per-bin scores, one column per entry of the probe's ``classes``; unscored bins are ``nan``.

    The scores are class probabilities, or predicted values for a regression
    detector. ``support`` (window classifiers only) holds, per positive class, the
    fraction of windows covering the bin that were classified as that class.
    ``votes`` and ``skipped`` (screened scans only) are the integer vote counts
    per positive class and the number of covering windows that were not
    embedded.
    """

    start: int
    end: int
    bin_size: int
    scores: np.ndarray  # (n_bins, n_classes)
    support: np.ndarray | None = None  # (n_bins, n_classes - 1)
    votes: np.ndarray | None = None  # (n_bins, n_classes - 1), int
    skipped: np.ndarray | None = None  # (n_bins,), int


@dataclass
class Element:
    """A called element in 0-based half-open coordinates."""

    chrom: str
    start: int
    end: int
    label: str
    score: float
    mean_score: float
    summit: int
    annotations: dict[str, Any] = field(default_factory=dict)


@dataclass
class ScanResult:
    elements: list[Element]
    tracks: list[Track]
    stats: dict[str, Any]


class Usable:
    """Which windows or bins of a sequence are scored: those with few ``N`` and, if asked, not mostly soft-masked.

    ``masked`` marks the soft-masked (lower-case) bases of ``sequence``. It is
    used only with a ``max_masked_fraction``: a window is then skipped like one
    full of ``N`` when more than that fraction of it is masked.
    """

    def __init__(self, sequence: str, max_n_fraction: float, masked: np.ndarray | None = None,
                 max_masked_fraction: float | None = None) -> None:
        self.max_n_fraction, self.max_masked_fraction = max_n_fraction, max_masked_fraction
        self._n = np.concatenate([[0], np.cumsum(encode_bases(sequence) == 4)])
        self._masked = None
        if masked is not None and max_masked_fraction is not None:
            if len(masked) != len(sequence):
                raise ValueError("the soft mask and the sequence differ in length")
            self._masked = np.concatenate([[0], np.cumsum(masked)])

    def __call__(self, starts: Any, width: int) -> np.ndarray:
        starts = np.asarray(starts, dtype=np.int64)
        usable = (self._n[starts + width] - self._n[starts]) / width <= self.max_n_fraction
        if self._masked is not None:
            usable &= (self._masked[starts + width] - self._masked[starts]) / width <= self.max_masked_fraction
        return usable


def _votes(proba: np.ndarray, thresholds: np.ndarray, exclusive: bool) -> np.ndarray:
    """Per-window classification over the positive classes (all zero for background).

    Exclusive classes give a one-hot vote for the most probable class; independent labels each vote on their own.
    """
    positive = proba[:, 1:]
    if not exclusive:
        return (positive >= thresholds).astype(float)
    winner = positive.argmax(axis=1)
    votes = np.zeros_like(positive)
    rows = np.arange(len(positive))
    votes[rows, winner] = positive[rows, winner] >= thresholds[winner]
    return votes


def default_stride(window: int) -> int:
    return max(1, window // 4)


def _stride(config: ScanConfig, window: int) -> int:
    stride = default_stride(window) if config.stride is None else config.stride
    if not 1 <= stride <= window:
        raise ValueError(f"stride ({stride}) must be between 1 and the window length ({window})")
    return stride


def window_starts(length: int, window: int, stride: int) -> np.ndarray:
    """Window start positions for a sequence longer than ``window``: every ``stride`` bp, plus a final
    window ending at the sequence end when the regular windows do not reach it."""
    starts = np.arange((length - window) // stride + 1, dtype=np.int64) * stride
    if (length - window) % stride:
        starts = np.append(starts, length - window)
    return starts


def _bin_sums(values: np.ndarray, length: int, window: int, stride: int) -> np.ndarray:
    """Sum per-window rows over the windows that contain each stride-sized bin entirely.

    ``values`` has one row per window of :func:`window_starts`. The last bin is
    clipped at the sequence end.
    """
    n_regular = (length - window) // stride + 1
    per_window = window // stride
    bins = np.arange(-(-length // stride))
    csum = np.concatenate([np.zeros((1, values.shape[1])), np.cumsum(values[:n_regular], axis=0)])
    total = csum[np.clip(bins + 1, 0, n_regular)] - csum[np.clip(bins - per_window + 1, 0, n_regular)]
    if len(values) > n_regular:  # the final window covers every bin that starts at or after its own start
        total[-(-(length - window) // stride):] += values[-1]
    elif length % stride:  # a clipped last bin lies inside the last regular window only
        total[-1] += values[n_regular - 1]
    return total


def window_track(detector: Detector, sequence: str, offset: int, config: ScanConfig, thresholds: dict[str, float],
                 keep_spans: list[tuple[int, int]] | None = None, context: str | None = None,
                 masked: np.ndarray | None = None) -> tuple[Track, int]:
    """Classify overlapping windows of ``sequence``.

    ``context`` is the chromosome in which ``sequence`` begins at ``offset``,
    for an encoder that reads the sequence around a window. ``masked`` marks
    its soft-masked bases (see :class:`Usable`).

    ``thresholds`` holds the window-level probability threshold of each
    positive class. With ``keep_spans`` (sorted, merged spans in sequence
    coordinates) only windows overlapping a span are embedded; the others stay
    on the window lattice and count as background votes, so restricting a scan
    can remove calls but cannot create them. Returns the track and the number
    of windows embedded.
    """
    encoder, probe = detector.encoder, detector.probe
    assert isinstance(encoder, WindowEncoder)
    length, window = len(sequence), detector.window
    n_classes = len(probe.classes)
    voting, exclusive = not probe.is_regression, probe.task == "multiclass"
    cut = np.array([thresholds[name] for name in probe.positive_classes]) if voting else np.zeros(0)
    usable = Usable(sequence, config.max_n_fraction, masked, config.max_masked_fraction)
    stride = _stride(config, window)
    source, shift = (sequence, 0) if context is None else (context, offset)

    def votes_of(scores: np.ndarray) -> np.ndarray:
        return _votes(scores, cut, exclusive) if voting else np.zeros((len(scores), 0))

    if length <= window:
        scores = np.full((1, n_classes), np.nan)
        support = np.full((1, len(cut)), np.nan)
        embedded = 0
        if usable([0], length)[0]:
            support[:] = 0.0
            if keep_spans is None or keep_spans:
                scores[:] = probe.scores(encoder.embed_at(source, [shift], length))
                support[:] = votes_of(scores)
                embedded = 1
        return Track(offset, offset + length, length, scores, support if voting else None), embedded

    starts = window_starts(length, window, stride)
    valid = usable(starts, window)
    scored = valid
    if keep_spans is not None and not keep_spans:
        scored = np.zeros_like(valid)
    elif keep_spans is not None:
        span_start = np.array([s for s, _ in keep_spans], dtype=np.int64)
        span_end = np.array([e for _, e in keep_spans], dtype=np.int64)
        # A window overlaps a span iff the last span starting before the window's end reaches past its start.
        last = np.searchsorted(span_start, starts + window, side="left") - 1
        scored = valid & (last >= 0) & (span_end[np.maximum(last, 0)] > starts)
    proba = np.zeros((len(starts), n_classes))
    todo = np.flatnonzero(scored)
    for lo in range(0, len(todo), config.batch_windows):
        index = todo[lo : lo + config.batch_windows]
        proba[index] = probe.scores(encoder.embed_at(source, starts[index] + shift, window))

    votes = votes_of(proba) * scored[:, None]
    total = _bin_sums(np.hstack([proba, votes, scored[:, None], valid[:, None]]), length, window, stride)
    n_scored, n_valid = total[:, -2:-1], total[:, -1:]
    with np.errstate(invalid="ignore", divide="ignore"):
        scores = np.where(n_scored > 0, total[:, :n_classes] / n_scored, np.nan)
        support = np.where(n_valid > 0, total[:, n_classes:-2] / n_valid, np.nan)
    votes = skipped = None
    if keep_spans is not None:  # exact counts: label stability under screening is decided on integers
        votes = np.rint(total[:, n_classes:-2]).astype(np.int64)
        skipped = np.rint(n_valid - n_scored).astype(np.int64)[:, 0]
    track = Track(offset, offset + length, stride, scores, support if voting else None, votes, skipped)
    return track, int(scored.sum())


def dense_track(detector: Detector, sequence: str, offset: int, config: ScanConfig,
                masked: np.ndarray | None = None) -> tuple[Track, int]:
    """Score ``sequence`` chunk by chunk with a dense encoder. Returns the track and the number of chunks."""
    encoder = detector.encoder
    assert isinstance(encoder, DenseEncoder)
    length, bin_size = len(sequence), encoder.bin_size
    n_classes = len(detector.probe.classes)
    pool = int(detector.probe.meta.get("pool_bins", 1))
    n_total = length // bin_size
    scores = np.full((max(n_total, 0), n_classes), np.nan)
    if n_total == 0:
        return Track(offset, offset + length, bin_size, scores), 0
    valid = Usable(sequence, config.max_n_fraction, masked, config.max_masked_fraction)(
        np.arange(n_total) * bin_size, bin_size)
    chunks = 0
    for core_start in range(0, n_total * bin_size, encoder.core_length):
        first = core_start // bin_size
        last = min(first + encoder.n_bins, n_total)
        if not valid[first:last].any():
            continue
        embeddings = pool_bins(encoder.embed_chunks([encoder.chunk(sequence, core_start)])[0], pool)
        scores[first:last] = detector.probe.scores(embeddings[: last - first])
        chunks += 1
    scores[~valid] = np.nan
    return Track(offset, offset + n_total * bin_size, bin_size, scores), chunks


def _runs(mask: np.ndarray) -> list[tuple[int, int]]:
    """Half-open index runs of ``True`` values."""
    edges = np.diff(np.concatenate([[0], mask.astype(np.int8), [0]]))
    return list(zip(np.flatnonzero(edges == 1).tolist(), np.flatnonzero(edges == -1).tolist()))


def call_elements(track: Track, probe: Probe, chrom: str, thresholds: dict[str, float], min_length: int,
                  merge_gap: int, min_support: float = 0.5) -> list[Element]:
    """Call elements from a classification track.

    Without window support (dense detectors) a bin belongs to the positive
    class with the highest probability if that probability reaches the class
    threshold. With window support a bin belongs to the class with the highest
    support if at least ``min_support`` of its covering windows voted for it;
    in a screened scan the class must also remain the winner however the
    skipped windows would have voted, so that screening never changes a label.
    The labels of a multilabel probe do not compete: each is called wherever
    it reaches its own threshold or support.
    Runs of such bins closer than ``merge_gap`` are merged; elements shorter
    than ``min_length`` are dropped. ``score`` is the highest bin probability
    in the element and ``summit`` the centre of the (leftmost) highest-scoring
    bin or plateau of bins.
    """
    scores = track.scores
    positive = np.where(np.isnan(scores[:, 1:]), -np.inf, scores[:, 1:])
    if track.support is None:
        strength = positive
        cut = [thresholds[name] for name in probe.positive_classes]
    else:
        strength = np.where(np.isnan(track.support) | (track.support <= 0), -np.inf, track.support)
        cut = [min_support] * len(probe.positive_classes)
    exclusive = probe.task == "multiclass"
    winner = strength.argmax(axis=1)
    elements: list[Element] = []
    for k, name in enumerate(probe.positive_classes):
        column = positive[:, k]
        mask = strength[:, k] >= cut[k]
        if exclusive:
            mask &= winner == k
        if exclusive and track.skipped is not None and strength.shape[1] > 1:
            # A rival could have gained at most the skipped votes; ties go to the lower class index.
            rivals = track.votes + track.skipped[:, None]
            lowest = np.iinfo(np.int64).min
            before = rivals[:, :k].max(axis=1, initial=lowest)
            after = rivals[:, k + 1 :].max(axis=1, initial=lowest)
            mask &= (before < track.votes[:, k]) & (after <= track.votes[:, k])
        spans = [(track.start + a * track.bin_size, min(track.start + b * track.bin_size, track.end))
                 for a, b in _runs(mask)]
        for start, end in merge_spans(spans, gap=merge_gap):
            if end - start < min_length:
                continue
            a = (start - track.start) // track.bin_size
            b = -(-(end - track.start) // track.bin_size)
            values = column[a:b]
            finite = values[np.isfinite(values)]
            top = float(finite.max())
            first = int(np.argmax(values == top))  # leftmost maximum; extend over its contiguous plateau
            last = first
            while last + 1 < len(values) and values[last + 1] == top:
                last += 1
            peak_start = track.start + (a + first) * track.bin_size
            peak_end = min(track.start + (a + last + 1) * track.bin_size, track.end)
            summit = min(max((peak_start + peak_end) // 2, start), end - 1)
            elements.append(Element(chrom, start, end, name, top, float(finite.mean()), summit))
    elements.sort(key=lambda e: (e.start, e.end, e.label))
    return elements


def resolve_thresholds(probe: Probe, overrides: dict[str, float], kind: str = "call") -> dict[str, float]:
    """Per-class thresholds from the probe, replaced by any user overrides (none for a regression probe)."""
    if probe.is_regression:
        if overrides:
            raise ValueError("a regression detector has no thresholds")
        return {}
    unknown = set(overrides) - set(probe.positive_classes)
    if unknown:
        raise ValueError(f"threshold given for unknown classes: {sorted(unknown)}")
    for name, value in overrides.items():
        if not 0 <= float(value) <= 1:  # also rejects nan
            raise ValueError(f"threshold for {name} must be a probability between 0 and 1, got {value}")
    return {name: float(overrides.get(name, probe.thresholds[name][kind])) for name in probe.positive_classes}


def scan_sequence(detector: Detector, sequence: str, chrom: str, offset: int = 0, screen: Detector | None = None,
                  config: ScanConfig | None = None, context: str | None = None,
                  masked: np.ndarray | None = None) -> ScanResult:
    """Scan one normalised sequence and call elements.

    ``offset`` is added to all reported coordinates. ``screen`` is an optional
    window detector: only windows that overlap a region where the screen
    classified a window as positive (at its ``screen`` threshold) are embedded
    by ``detector``. The remaining windows count as background, so screening
    reduces cost and can only remove calls. A regression detector returns
    its track of predicted values and no elements. ``context`` is the
    chromosome that holds ``sequence`` at ``offset``; a detector whose
    encoder reads the surroundings of a window takes them from it.
    ``masked`` marks the soft-masked bases of ``sequence``; with
    ``config.max_masked_fraction`` windows and bins masked beyond that
    fraction are neither scored nor called, like stretches of ``N``.
    """
    config = config or ScanConfig()
    if not 0 < config.min_support <= 1:
        raise ValueError("min_support must be in (0, 1]")
    if not 0 <= config.max_n_fraction <= 1:
        raise ValueError("max_n_fraction must be in [0, 1]")
    if config.max_masked_fraction is not None and not 0 <= config.max_masked_fraction <= 1:
        raise ValueError("max_masked_fraction must be in [0, 1]")
    if config.max_masked_fraction is not None and masked is None:
        raise ValueError("max_masked_fraction needs the soft mask of the sequence")
    for name in ("min_length", "merge_gap"):
        if getattr(config, name) is not None and getattr(config, name) < 0:
            raise ValueError(f"{name} must not be negative")
    if not sequence:
        return ScanResult([], [], {"length": 0})
    thresholds = resolve_thresholds(detector.probe, config.thresholds)
    stats: dict[str, Any] = {"length": len(sequence), "mode": detector.mode}

    if detector.mode == "dense":
        if screen is not None:
            raise ValueError("screening applies to window detectors only; dense detectors scan every chunk")
        track, chunks = dense_track(detector, sequence, offset, config, masked)
        tracks = [track]
        stats["chunks"] = chunks
        default_bin = track.bin_size
    else:
        keep = None
        if screen is not None:
            if screen.mode != "window" or screen.probe.is_regression or detector.probe.is_regression:
                raise ValueError("screening needs window classifiers for both the screen and the detector")
            if screen.encoder.needs_context:
                raise ValueError(f"{screen.encoder.name} reads genomic context and cannot serve as a screen")
            screen_config = ScanConfig(max_n_fraction=config.max_n_fraction, batch_windows=config.batch_windows,
                                       max_masked_fraction=config.max_masked_fraction)
            screen_track, n_screen = window_track(screen, sequence, 0, screen_config,
                                                  resolve_thresholds(screen.probe, {}, kind="screen"), masked=masked)
            assert screen_track.support is not None
            hit = np.nan_to_num(screen_track.support, nan=0.0).max(axis=1) > 0
            keep = merge_spans([(a * screen_track.bin_size, min(len(sequence), b * screen_track.bin_size))
                                for a, b in _runs(hit)])
            stats["screen_windows"] = n_screen
            stats["screen_fraction_passed"] = sum(b - a for a, b in keep) / len(sequence)
        track, n_windows = window_track(detector, sequence, offset, config, thresholds, keep, context, masked)
        tracks = [track]
        stats["windows"] = n_windows
        default_bin = track.bin_size

    min_length = config.min_length if config.min_length is not None else (
        default_bin if detector.mode == "dense" else max(default_bin, detector.window // 4))
    merge_gap = config.merge_gap if config.merge_gap is not None else default_bin
    elements: list[Element] = []
    if not detector.probe.is_regression:
        for track in tracks:
            elements.extend(call_elements(track, detector.probe, chrom, thresholds, min_length, merge_gap,
                                          config.min_support))
    stats["elements"] = len(elements)
    if config.max_masked_fraction is not None:
        stats["soft_masked"] = float(np.mean(masked))
    return ScanResult(elements, tracks, stats)
