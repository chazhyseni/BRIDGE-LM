"""Writers for scan results: BED, narrowPeak, TSV, JSON and bedGraph."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, Sequence, TextIO

import numpy as np

from . import serialize
from .scan import Element, Track

TSV_COLUMNS = ("chrom", "start", "end", "label", "score", "mean_score", "summit", "length", "nearest_gene",
               "tss_distance", "motifs")


def element_record(element: Element) -> dict:
    """JSON-serialisable representation of an element."""
    record = {
        "chrom": element.chrom,
        "start": element.start,
        "end": element.end,
        "label": element.label,
        "score": round(element.score, 6),
        "mean_score": round(element.mean_score, 6),
        "summit": element.summit,
        "length": element.end - element.start,
    }
    record.update(element.annotations)
    return serialize.to_jsonable(record)


def _field(value: object) -> str:
    """Text for one tab-separated field; whitespace that would break the row structure becomes a space."""
    return "" if value is None else " ".join(str(value).split()) if isinstance(value, str) else str(value)


def write_bed(handle: TextIO, elements: Iterable[Element]) -> None:
    """Standard six-column BED: the score is the peak probability scaled to 0-1000, the strand is unset."""
    for e in elements:
        handle.write(f"{_field(e.chrom)}\t{e.start}\t{e.end}\t{_field(e.label)}\t{int(round(1000 * e.score))}\t.\n")


def write_narrowpeak(handle: TextIO, elements: Iterable[Element]) -> None:
    """ENCODE narrowPeak (BED6+4): signalValue is the peak probability and ``peak`` the summit's offset from the start.

    The format's pValue and qValue columns are -1, its value for "not used": a probability is neither.
    """
    for e in elements:
        handle.write(
            f"{_field(e.chrom)}\t{e.start}\t{e.end}\t{_field(e.label)}\t{int(round(1000 * e.score))}\t.\t"
            f"{e.score:.4f}\t-1\t-1\t{e.summit - e.start}\n"
        )


def write_tsv(handle: TextIO, elements: Iterable[Element]) -> None:
    handle.write("\t".join(TSV_COLUMNS) + "\n")
    for e in elements:
        record = element_record(e)
        motifs = record.get("motif_counts") or {}
        record["motifs"] = ",".join(f"{name}:{count}" for name, count in motifs.items())
        handle.write("\t".join(_field(record.get(c)) for c in TSV_COLUMNS) + "\n")


def write_json(handle: TextIO, elements: Iterable[Element], stats: dict) -> None:
    serialize.dump({"stats": stats, "elements": [element_record(e) for e in elements]}, handle, indent=2)


def track_runs(chrom_track: Track, column: int) -> list[tuple[int, int, float]]:
    """``(start, end, value)`` runs of one score column; equal consecutive bins are merged, unscored bins omitted."""
    track, values = chrom_track, chrom_track.scores[:, column]
    runs: list[tuple[int, int, float]] = []
    run_start = None
    for i in range(len(values) + 1):
        value = values[i] if i < len(values) else np.nan
        if run_start is not None and (i == len(values) or np.isnan(value) or value != values[run_start]):
            runs.append((track.start + run_start * track.bin_size, min(track.start + i * track.bin_size, track.end),
                         float(values[run_start])))
            run_start = None
        if run_start is None and i < len(values) and not np.isnan(value):
            run_start = i
    return runs


def write_bedgraph(path: str | Path, chrom_tracks: Sequence[tuple[str, Track]], column: int) -> None:
    """One score column (a class probability or a predicted value) as a bedGraph track."""
    with open(path, "w") as handle:
        for chrom, track in chrom_tracks:
            for start, end, value in track_runs(track, column):
                handle.write(f"{chrom}\t{start}\t{end}\t{value:.6g}\n")
