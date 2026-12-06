from __future__ import annotations

import numpy as np
import pytest
from conftest import GCBinEncoder, GCEncoder, gc_probe

from bridge.probe import Probe
from bridge.scan import Detector, ScanConfig, Track, call_elements, dense_track, scan_sequence, window_track


def _p(gc):
    return 1 / (1 + np.exp(-20 * (gc - 0.5)))


def _gc(seq):
    return (seq.count("G") + seq.count("C")) / len(seq)


def test_window_track_is_the_mean_of_covering_windows(rng):
    seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, 103)])
    detector = Detector(GCEncoder(), gc_probe(window=20))
    track, n = window_track(detector, seq, 1000, ScanConfig(stride=5), {"element": 0.5})
    starts = list(range(0, 84, 5)) + [83]  # regular windows plus the tail window at L - w
    assert n == len(starts)
    assert (track.start, track.end, track.bin_size, len(track.scores)) == (1000, 1103, 5, 21)
    probabilities = {s: _p(_gc(seq[s : s + 20])) for s in starts}
    for b in range(21):
        lo, hi = b * 5, min(b * 5 + 5, 103)
        covering = [p for s, p in probabilities.items() if s <= lo and s + 20 >= hi]
        assert covering, b
        assert track.scores[b, 1] == pytest.approx(np.mean(covering))
        assert track.scores[b].sum() == pytest.approx(1.0)
        assert track.support[b, 0] == pytest.approx(np.mean([p >= 0.5 for p in covering]))


def test_window_track_skips_n_rich_windows_and_handles_short_input():
    detector = Detector(GCEncoder(), gc_probe(window=20))
    seq = "G" * 40 + "N" * 40 + "G" * 40
    cut = {"element": 0.9}
    track, n = window_track(detector, seq, 0, ScanConfig(stride=10, max_n_fraction=0.1), cut)
    assert n == 6  # windows at 0, 10, 20 and 80, 90, 100; the window at 20 has 0 N
    assert np.isnan(track.scores[4:8, 1]).all() and not np.isnan(track.scores[:4, 1]).any()
    assert np.isnan(track.support[4:8, 0]).all() and (track.support[:4, 0] == 1).all()
    short, n = window_track(detector, "GGGGGCCCCC", 7, ScanConfig(), cut)
    assert n == 1 and (short.start, short.end, short.bin_size) == (7, 17, 10)
    assert short.scores[0, 1] == pytest.approx(_p(1.0)) and short.support[0, 0] == 1
    unscored, n = window_track(detector, "GGGGNNCCCC", 0, ScanConfig(), cut)
    assert n == 0 and np.isnan(unscored.scores).all() and np.isnan(unscored.support).all()
    with pytest.raises(ValueError, match="between 1 and the window"):
        window_track(detector, "A" * 50, 0, ScanConfig(stride=21), cut)


def _reference_track(seq, window, stride, keep=None):
    """Brute force: a window contributes to a bin when it contains the (clipped) bin entirely."""
    length = len(seq)
    starts = list(range(0, length - window + 1, stride))
    if (length - window) % stride:
        starts.append(length - window)
    scores, support = [], []
    for lo in range(0, length, stride):
        hi = min(lo + stride, length)
        covering = [s for s in starts if s <= lo and s + window >= hi and "N" not in seq[s : s + window]]
        scored = [s for s in covering if keep is None or any(s < e and s + window > b for b, e in keep)]
        probabilities = [_p(_gc(seq[s : s + window])) for s in scored]
        scores.append(np.mean(probabilities) if scored else np.nan)
        support.append(sum(p >= 0.6 for p in probabilities) / len(covering) if covering else np.nan)
    return np.array(scores), np.array(support)


def test_window_track_matches_brute_force_for_any_geometry(rng):
    for _ in range(150):
        window = int(rng.integers(4, 30))
        stride = int(rng.integers(1, window + 1))
        length = int(rng.integers(window + 1, 140))
        seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, length)])
        if rng.random() < 0.4:
            at = int(rng.integers(0, length - 3))
            seq = seq[:at] + "NNN" + seq[at + 3 :]
        keep = None
        if rng.random() < 0.5:
            a = int(rng.integers(0, length))
            b = int(rng.integers(a + 1, length + 1))
            keep = [(a, b)]
        detector = Detector(GCEncoder(), gc_probe(window=window))
        config = ScanConfig(stride=stride, max_n_fraction=0.0)
        track, _ = window_track(detector, seq, 0, config, {"element": 0.6}, keep)
        scores, support = _reference_track(seq, window, stride, keep)
        np.testing.assert_allclose(track.scores[:, 1], scores, rtol=1e-6, err_msg=f"{window} {stride} {length}")
        np.testing.assert_allclose(track.support[:, 0], support, rtol=1e-6, err_msg=f"{window} {stride} {length}")
        assert not np.isnan(track.support).any() or "N" in seq


def test_default_stride_works_for_windows_not_divisible_by_four():
    detector = Detector(GCEncoder(), gc_probe(window=25))
    seq = "AT" * 100 + "GC" * 40 + "AT" * 100
    result = scan_sequence(detector, seq, "c")
    assert result.tracks[0].bin_size == 6
    assert len(result.elements) == 1 and abs(result.elements[0].start - 200) <= 6


def test_dense_track_tiles_chunks_without_edge_effects(rng):
    encoder = GCBinEncoder()
    detector = Detector(encoder, gc_probe(mode="dense"))
    seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, 205)])
    track, chunks = dense_track(detector, seq, 50, ScanConfig())
    assert chunks == 4 and (track.start, track.end, track.bin_size) == (50, 250, 8)
    expected = [_p(_gc(seq[b * 8 : b * 8 + 8])) for b in range(25)]
    np.testing.assert_allclose(track.scores[:, 1], expected, rtol=1e-6)
    masked, _ = dense_track(detector, "N" * 64 + seq[64:], 0, ScanConfig())
    assert np.isnan(masked.scores[:8]).all() and not np.isnan(masked.scores[8:]).any()
    tiny, chunks = dense_track(detector, "ACG", 0, ScanConfig())
    assert chunks == 0 and tiny.scores.shape == (0, 2)


def test_pooled_dense_detector_averages_neighbouring_bins(rng):
    from bridge.genome import pool_bins

    x = rng.normal(size=(6, 2)).astype(np.float32)
    assert pool_bins(x, 1) is x
    np.testing.assert_allclose(pool_bins(x, 3)[[0, 2, 5]], [x[:2].mean(0), x[1:4].mean(0), x[4:].mean(0)], rtol=1e-5)
    np.testing.assert_allclose(pool_bins(x, 4)[2], x[1:5].mean(0), rtol=1e-5)  # an even width leans downstream
    detector = Detector(GCBinEncoder(), gc_probe(mode="dense"))
    detector.probe.meta["pool_bins"] = 3
    seq = "".join(np.array(list("ACGT"))[rng.integers(0, 4, 64)])
    track, _ = dense_track(detector, seq, 0, ScanConfig())
    gc = [_gc(seq[b * 8 : b * 8 + 8]) for b in range(8)]
    np.testing.assert_allclose(track.scores[3, 1], _p(np.mean(gc[2:5])), rtol=1e-6)
    np.testing.assert_allclose(track.scores[0, 1], _p(np.mean(gc[:2])), rtol=1e-6)


def _track(values, bin_size=10, start=0, second=None):
    values = np.asarray(values, dtype=float)
    columns = [1 - values, values] if second is None else [np.zeros_like(values), values, np.asarray(second, float)]
    return Track(start, start + len(values) * bin_size, bin_size, np.column_stack(columns))


def test_call_elements_thresholds_merges_and_filters():
    probe = gc_probe()
    track = _track([0.1, 0.95, 0.99, 0.2, 0.97, 0.1, 0.1, 0.1, 0.92, np.nan, 0.99, 0.99], start=100)
    calls = call_elements(track, probe, "chr1", {"element": 0.9}, min_length=20, merge_gap=10)
    assert [(e.start, e.end) for e in calls] == [(110, 150), (180, 220)]  # a one-bin unscored gap is bridged
    first = calls[0]
    assert (first.chrom, first.label, first.score, first.summit) == ("chr1", "element", 0.99, 125)
    assert first.mean_score == pytest.approx(np.mean([0.95, 0.99, 0.2, 0.97]))
    assert call_elements(track, probe, "chr1", {"element": 0.9}, min_length=10, merge_gap=0)[0].end == 130
    assert call_elements(track, probe, "chr1", {"element": 0.999}, 10, 10) == []


def test_summit_of_a_clipped_terminal_bin_is_its_centre():
    track = Track(0, 14, 10, np.array([[0.9, 0.1], [0.02, 0.98]]))
    call = call_elements(track, gc_probe(), "c", {"element": 0.9}, min_length=1, merge_gap=0)[0]
    assert (call.start, call.end, call.summit) == (10, 14, 12)


def test_call_elements_uses_window_support_when_present():
    probe = gc_probe()
    track = _track([0.2, 0.6, 0.97, 0.97, 0.6, 0.2])
    track.support = np.array([[0.0], [0.25], [0.5], [1.0], [0.75], [np.nan]])
    calls = call_elements(track, probe, "c", {"element": 0.9}, min_length=10, merge_gap=0)
    assert [(e.start, e.end, e.score) for e in calls] == [(20, 50, 0.97)]  # support, not the mean score, decides
    strict = call_elements(track, probe, "c", {"element": 0.9}, min_length=10, merge_gap=0, min_support=1.0)
    assert [(e.start, e.end) for e in strict] == [(30, 40)]


def test_call_elements_assigns_each_bin_to_the_strongest_class():
    probe = Probe(["background", "a", "b"], np.zeros(1), np.ones(1), np.zeros((3, 1)), np.zeros(3),
                  {"a": {"call": 0.5, "screen": 0.2}, "b": {"call": 0.5, "screen": 0.2}})
    track = _track([0.9, 0.9, 0.6, 0.1], second=[0.05, 0.05, 0.7, 0.8])
    calls = call_elements(track, probe, "c", {"a": 0.5, "b": 0.5}, min_length=10, merge_gap=0)
    assert [(e.label, e.start, e.end) for e in calls] == [("a", 0, 20), ("b", 20, 40)]


def test_scan_sequence_finds_gc_islands_with_offsets():
    detector = Detector(GCEncoder(), gc_probe(window=20))
    seq = "AT" * 100 + "GC" * 30 + "AT" * 100 + "GC" * 30 + "AT" * 50
    result = scan_sequence(detector, seq, "chrZ", offset=5000, config=ScanConfig(stride=5))
    assert [(e.start, e.end) for e in result.elements] == [(5200, 5260), (5460, 5520)]
    assert result.stats["elements"] == 2 and result.stats["mode"] == "window"
    assert all(e.chrom == "chrZ" and 0.9 < e.score <= 1 and e.start <= e.summit < e.end for e in result.elements)
    stricter = scan_sequence(detector, seq, "chrZ", config=ScanConfig(stride=5, min_length=100))
    assert stricter.elements == []
    with pytest.raises(ValueError, match="unknown classes"):
        scan_sequence(detector, seq, "c", config=ScanConfig(thresholds={"nope": 0.5}))
    assert scan_sequence(detector, "", "c").elements == []
    with pytest.raises(ValueError, match="min_support"):
        scan_sequence(detector, seq, "c", config=ScanConfig(min_support=0))


def test_screen_restricts_the_main_scan_without_changing_calls():
    main = Detector(GCEncoder(), gc_probe(window=20))
    screen = Detector(GCEncoder(), gc_probe(window=20))
    seq = "AT" * 400 + "GC" * 30 + "AT" * 400
    full = scan_sequence(main, seq, "c", config=ScanConfig(stride=5))
    screened = scan_sequence(main, seq, "c", screen=screen, config=ScanConfig(stride=5))
    assert [(e.start, e.end) for e in screened.elements] == [(e.start, e.end) for e in full.elements] == [(800, 860)]
    assert screened.stats["windows"] < full.stats["windows"] / 5
    assert 0 < screened.stats["screen_fraction_passed"] < 0.2
    nothing = scan_sequence(main, "AT" * 200, "c", screen=screen, config=ScanConfig(stride=5))
    assert nothing.elements == [] and nothing.stats["windows"] == 0


def test_screening_never_creates_calls(rng):
    """Screened calls must lie inside calls of the unscreened scan, whatever the screen selects."""
    for _ in range(60):
        blocks = ["".join(np.array(list("AG"))[(rng.random(int(rng.integers(5, 40))) < rng.random()).astype(int)])
                  for _ in range(8)]
        seq = "".join(blocks)
        main = Detector(GCEncoder(), gc_probe(window=20))
        screen = Detector(GCEncoder(), gc_probe(window=int(rng.integers(8, 16))))
        config = ScanConfig(stride=5, min_length=5, merge_gap=0)
        full = scan_sequence(main, seq, "c", config=config)
        screened = scan_sequence(main, seq, "c", screen=screen, config=config)
        covered = np.zeros(len(seq), dtype=bool)
        for e in full.elements:
            covered[e.start : e.end] = True
        assert all(covered[e.start : e.end].all() for e in screened.elements)


def _three_class_gc_probe(window, slope=20.0, offset=10.0):
    """Classes: background, then two classes with logits ``-offset + slope * gc`` and its negative."""
    return Probe(["background", "rich", "poor"], np.zeros(2), np.ones(2),
                 np.array([[0.0, 0.0], [slope, 0.0], [-slope, 0.0]]), np.array([-100.0, -offset, offset]),
                 {"rich": {"call": 0.5, "screen": 0.5}, "poor": {"call": 0.5, "screen": 0.5}},
                 {"mode": "window", "window": window})


@pytest.mark.parametrize("slope,offset,screen_slope", [(20.0, 11.0, -20.0), (-20.0, -10.0, 20.0), (20.0, 9.0, 20.0)])
def test_screening_never_changes_a_multiclass_label(rng, slope, offset, screen_slope):
    main = Detector(GCEncoder(), _three_class_gc_probe(6, slope, offset))
    screen_probe = gc_probe(window=2)
    screen_probe.coef = np.array([[screen_slope, 0.0]])
    screen_probe.intercept = np.array([-screen_slope / 2])
    screen_probe.thresholds["element"]["screen"] = 0.99
    screen = Detector(GCEncoder(), screen_probe)
    letters = np.array(list("AG"))
    sequences = ["GGAGAGAAA", "AAAAAGGGGGG"]
    sequences += ["".join(letters[rng.integers(0, 2, int(rng.integers(8, 40)))]) for _ in range(120)]
    changed = 0
    for stride in (1, 2, 3):
        config = ScanConfig(stride=stride, min_length=1, merge_gap=0)
        for seq in sequences:
            labels = {}
            for e in scan_sequence(main, seq, "c", config=config).elements:
                for position in range(e.start, e.end):
                    labels[position] = e.label
            screened = scan_sequence(main, seq, "c", screen=screen, config=config).elements
            covered = sum(e.end - e.start for e in screened)
            changed += covered != len(labels)
            for e in screened:
                assert all(labels.get(position) == e.label for position in range(e.start, e.end)), (seq, stride)
    assert changed  # the screen does remove calls, so the comparison is not vacuous


def test_dense_scan_and_mode_checks():
    dense = Detector(GCBinEncoder(), gc_probe(mode="dense"))
    seq = "AT" * 60 + "GC" * 20 + "AT" * 60
    result = scan_sequence(dense, seq, "c")
    assert [(e.start, e.end) for e in result.elements] == [(120, 160)]
    with pytest.raises(ValueError, match="window detectors only"):
        scan_sequence(dense, seq, "c", screen=Detector(GCEncoder(), gc_probe(window=20)))
    with pytest.raises(ValueError, match="disagree"):
        Detector(GCEncoder(), gc_probe(mode="dense")).check()
    wrong_dim = gc_probe(window=20)
    wrong_dim.mean = np.zeros(3)
    with pytest.raises(ValueError, match="dimensional"):
        Detector(GCEncoder(), wrong_dim).check()


def test_combined_detector_scores_a_region_with_the_context_of_its_chromosome(rng):
    from bridge.encoders.combined import ContextEncoder

    probe = Probe(classes=["background", "element"], mean=np.zeros(4), scale=np.ones(4),
                  coef=np.array([[5.0, 0.0, 15.0, 0.0]]), intercept=np.array([-10.0]),
                  thresholds={"element": {"call": 0.5, "screen": 0.5}}, meta={"mode": "window", "window": 24})
    detector = Detector(ContextEncoder(GCEncoder(), GCBinEncoder()), probe)
    sequence = "".join(np.array(list("ACGT"))[rng.integers(0, 4, 400)])
    config = ScanConfig(stride=6)
    whole = scan_sequence(detector, sequence, "c", config=config).tracks[0]
    # a region that starts on the window lattice (102 = 17 * 6) but between two of the 8 bp bins
    region = sequence[102:300]
    placed = scan_sequence(detector, region, "c", 102, config=config, context=sequence)
    track = placed.tracks[0]
    assert (track.start, track.end, placed.stats["windows"]) == (102, 300, 30)
    inner = slice(3, 30)  # bins covered by the same four windows in both scans
    np.testing.assert_allclose(track.scores[inner], whole.scores[20:47], rtol=1e-6)
    alone = scan_sequence(detector, region, "c", 102, config=config).tracks[0]
    assert np.abs(alone.scores[inner] - track.scores[inner]).max() > 1e-3  # without it the bins are cut elsewhere
    short = scan_sequence(detector, sequence[102:120], "c", 102, config=config, context=sequence).tracks[0]
    expected = probe.scores(detector.encoder.embed_at(sequence, [102], 18))
    np.testing.assert_allclose(short.scores, expected, rtol=1e-6)
    with pytest.raises(ValueError, match="cannot serve as a screen"):
        scan_sequence(Detector(GCEncoder(), gc_probe(window=24)), sequence, "c", screen=detector)


def test_soft_masked_sequence_is_left_unscored_when_asked(tmp_path):
    from bridge.calibration import calibrate_thresholds
    from bridge.genome import Genome
    from bridge.sequence import read_fasta

    seq = "A" * 40 + "G" * 40 + "A" * 40 + "G" * 40 + "A" * 40
    masked = np.zeros(len(seq), dtype=bool)
    masked[30:90] = True  # the first island is a repeat
    detector = Detector(GCEncoder(), gc_probe(window=20))

    def islands(result):
        return [sum(e.start < hi and lo < e.end for e in result.elements) for lo, hi in ((40, 80), (120, 160))]

    plain = scan_sequence(detector, seq, "c", config=ScanConfig(stride=5))
    assert islands(plain) == [1, 1] and "soft_masked" not in plain.stats
    ignored = scan_sequence(detector, seq, "c", config=ScanConfig(stride=5), masked=masked)  # needs the option
    assert [(e.start, e.end) for e in ignored.elements] == [(e.start, e.end) for e in plain.elements]
    skip = ScanConfig(stride=5, max_masked_fraction=0.5)
    skipped = scan_sequence(detector, seq, "c", config=skip, masked=masked)
    assert islands(skipped) == [0, 1] and skipped.stats["soft_masked"] == pytest.approx(0.3)
    assert skipped.stats["windows"] < plain.stats["windows"]
    assert np.isnan(skipped.tracks[0].scores[8:16]).all()  # bins 40-80 are covered by masked windows only
    lenient = scan_sequence(detector, seq, "c", config=ScanConfig(stride=5, max_masked_fraction=1.0), masked=masked)
    assert islands(lenient) == [1, 1]
    dense = Detector(GCBinEncoder(), gc_probe(mode="dense"))
    assert islands(scan_sequence(dense, seq, "c")) == [1, 1]
    assert islands(scan_sequence(dense, seq, "c", config=ScanConfig(max_masked_fraction=0.5), masked=masked)) == [0, 1]
    with pytest.raises(ValueError, match="needs the soft mask"):
        scan_sequence(detector, seq, "c", config=ScanConfig(max_masked_fraction=0.5))
    with pytest.raises(ValueError, match="differ in length"):
        scan_sequence(detector, seq, "c", config=ScanConfig(max_masked_fraction=0.5), masked=masked[:10])
    with pytest.raises(ValueError, match=r"max_masked_fraction must be in \[0, 1\]"):
        scan_sequence(detector, seq, "c", config=ScanConfig(max_masked_fraction=1.5), masked=masked)

    # the call fraction then refers to the windows that can be called
    assert calibrate_thresholds(detector, [seq], 0.2)[1] == 10
    cut, n = calibrate_thresholds(detector, [(seq, None, 0, masked)], 0.2, max_masked_fraction=0.5)
    assert n == 8 and cut["element"] <= calibrate_thresholds(detector, [seq], 0.2)[0]["element"]
    assert calibrate_thresholds(dense, [(seq, None, 0, masked)], 0.2, max_masked_fraction=0.5)[1] == 25 - 7

    # lower case in a FASTA file is the mask, whichever way the file is read
    raw = seq[:30] + seq[30:90].lower() + seq[90:]
    (tmp_path / "g.fa").write_text(">c\n" + raw[:100] + "\n" + raw[100:] + "\n")
    (name, read, mask), = read_fasta(tmp_path / "g.fa", masks=True)
    assert (name, read) == ("c", seq) and (mask == masked).all()
    (tmp_path / "spaced.fa").write_text(">c\n" + raw[:50] + " " + raw[50:100] + "\n" + raw[100:] + "\n")
    (_, read, mask), = read_fasta(tmp_path / "spaced.fa", masks=True)  # blanks inside a line are not bases
    assert read == seq and (mask == masked).all()
    assert list(read_fasta(tmp_path / "g.fa")) == [("c", seq)]
    genome = Genome(tmp_path / "g.fa")
    assert genome.fetch("c", 20, 100) == seq[20:100] and (genome.soft_masked("c", 20, 100) == masked[20:100]).all()
    assert genome.soft_masked("c", 190, 210).tolist() == [False] * 20
