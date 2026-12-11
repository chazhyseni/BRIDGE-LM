"""Combine evidence of different kinds into one score per tile of a genome.

A *tile* is one of the non-overlapping 500 bp windows that cover a chromosome. Each tile is described by
columns of different origin: the probabilities of the fine-tuned detectors, sequence descriptors (G+C, CpG
observed/expected, share of soft-masked bases) and, if gene models are given, its position among them
(``bridge.genes``). Every column is added a second time as its rank within the genome, which needs no label
and makes genomes comparable. A *combiner* is an ensemble of gradient-boosted trees over these columns,
trained on species in which the elements have been mapped; it is stored as plain arrays and evaluated with
NumPy.
"""

from __future__ import annotations

import contextlib
import json
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Iterator, Sequence

import numpy as np
from scipy.stats import rankdata

from .genes import GENE_FEATURES, read_gene_models, read_stranded_starts, start_distance, tile_features
from .sequence import read_fasta

TILE = 500
MAX_N = 0.1
DESCRIPTORS = ("G+C", "CpG o/e", "masked")
META_FILE, TREE_FILE = "combiner.json", "trees.npz"
NODE_FIELDS = ("feature", "threshold", "missing_left", "left", "right", "value", "leaf")


def cpg_oe(sequences: Sequence[str]) -> np.ndarray:
    """CpG observed/expected per sequence: count(CG) * length / (count(C) * count(G))."""
    out = np.zeros(len(sequences), dtype=np.float32)
    for i, s in enumerate(sequences):
        s = s.upper()
        c, g = s.count("C"), s.count("G")
        out[i] = s.count("CG") * len(s) / (c * g) if c and g else 0.0
    return out


@dataclass
class Trees:
    """Gradient-boosted trees as arrays: the nodes of all trees in one table, each tree entered at its root."""

    feature: np.ndarray
    threshold: np.ndarray
    missing_left: np.ndarray
    left: np.ndarray
    right: np.ndarray
    value: np.ndarray
    leaf: np.ndarray
    roots: np.ndarray
    baseline: float

    @classmethod
    def from_sklearn(cls, model: Any) -> Trees:
        """Export a fitted binary ``HistGradientBoostingClassifier`` trained on numeric columns."""
        columns: dict[str, list[np.ndarray]] = {name: [] for name in NODE_FIELDS}
        roots, offset = [], 0
        for (predictor,) in model._predictors:
            nodes = predictor.nodes
            if nodes["is_categorical"].any():
                raise ValueError("categorical splits are not supported")
            roots.append(offset)
            columns["feature"].append(nodes["feature_idx"].astype(np.int32))
            columns["threshold"].append(nodes["num_threshold"].astype(np.float64))
            columns["missing_left"].append(nodes["missing_go_to_left"].astype(bool))
            columns["left"].append(nodes["left"].astype(np.int64) + offset)
            columns["right"].append(nodes["right"].astype(np.int64) + offset)
            columns["value"].append(nodes["value"].astype(np.float64))
            columns["leaf"].append(nodes["is_leaf"].astype(bool))
            offset += len(nodes)
        joined = {name: np.concatenate(parts) for name, parts in columns.items()}
        baseline = float(np.ravel(model._baseline_prediction)[0])
        return cls(roots=np.array(roots, dtype=np.int64), baseline=baseline, **joined)

    def probability(self, X: np.ndarray, step: int = 200_000) -> np.ndarray:
        """Probability of the positive class for every row of X; NaN follows the direction stored in the tree."""
        out = np.empty(len(X), dtype=np.float64)
        for a in range(0, len(X), step):
            x = np.asarray(X[a : a + step], dtype=np.float64)
            rows = np.arange(len(x))
            raw = np.full(len(x), self.baseline)
            for root in self.roots:
                node = np.full(len(x), root, dtype=np.int64)
                active = rows
                while len(active):
                    n = node[active]
                    v = x[active, self.feature[n]]
                    go_left = np.where(np.isnan(v), self.missing_left[n], v <= self.threshold[n])
                    node[active] = np.where(go_left, self.left[n], self.right[n])
                    active = active[~self.leaf[node[active]]]
                raw += self.value[node]
            out[a : a + step] = 1.0 / (1.0 + np.exp(-raw))
        return out


@dataclass
class Combiner:
    """Tree ensembles (one per training seed, averaged) over named columns and their within-genome ranks."""

    columns: list[str]
    ensembles: list[Trees]
    meta: dict[str, Any]

    @property
    def names(self) -> list[str]:
        return self.columns + [c + " (rank)" for c in self.columns]

    def matrix(self, table: dict[str, np.ndarray]) -> np.ndarray:
        """The columns of the table in training order, followed by their ranks within this genome."""
        missing = [c for c in self.columns if c not in table]
        if missing:
            raise ValueError(f"combiner needs columns that were not given: {', '.join(missing)}")
        X = np.stack([np.asarray(table[c], dtype=np.float32) for c in self.columns], axis=1)
        return np.concatenate([X, ranks(X)], axis=1)

    def predict(self, table: dict[str, np.ndarray]) -> np.ndarray:
        X = self.matrix(table)
        return np.mean([t.probability(X) for t in self.ensembles], axis=0).astype(np.float32)

    def save(self, directory: str | Path) -> None:
        directory = Path(directory)
        directory.mkdir(parents=True, exist_ok=True)
        arrays = {
            f"{name}.{k}": getattr(t, name) for k, t in enumerate(self.ensembles) for name in (*NODE_FIELDS, "roots")
        }
        np.savez_compressed(directory / TREE_FILE, **arrays)
        meta = {**self.meta, "columns": self.columns, "baselines": [t.baseline for t in self.ensembles]}
        (directory / META_FILE).write_text(json.dumps(meta, indent=1) + "\n")

    @classmethod
    def load(cls, directory: str | Path) -> Combiner:
        directory = resolve(directory)
        meta = json.loads((directory / META_FILE).read_text())
        with np.load(directory / TREE_FILE, allow_pickle=False) as z:
            ensembles = [
                Trees(baseline=b, **{name: z[f"{name}.{k}"] for name in (*NODE_FIELDS, "roots")})
                for k, b in enumerate(meta["baselines"])
            ]
        return cls(list(meta["columns"]), ensembles, meta)


def ranks(X: np.ndarray) -> np.ndarray:
    """Each column as its rank among the finite values of the column, scaled to (0, 1]; NaN stays NaN."""
    R = np.full(X.shape, np.nan, dtype=np.float32)
    for j in range(X.shape[1]):
        ok = np.isfinite(X[:, j])
        if ok.any():
            R[ok, j] = rankdata(X[ok, j]) / ok.sum()
    return R


def bundled() -> dict[str, Path]:
    """Name and location of every combiner shipped with the package."""
    root = Path(__file__).resolve().parent / "combiners"
    return {p.name: p for p in sorted(root.iterdir()) if (p / META_FILE).is_file()} if root.is_dir() else {}


def resolve(combiner: str | Path) -> Path:
    path = Path(combiner)
    if path.is_dir():
        return path
    names = bundled()
    if str(combiner) in names:
        return names[str(combiner)]
    raise FileNotFoundError(f"{combiner}: neither a combiner directory nor a bundled combiner ({', '.join(names)})")


@dataclass
class Tiles:
    """The tiles of a genome that are scored, with one array per column."""

    chrom: np.ndarray
    start: np.ndarray
    table: dict[str, np.ndarray]
    starts: list[tuple] = field(default_factory=list)  # (chromosome, position, strand) of gene or transcript starts

    @property
    def end(self) -> np.ndarray:
        return self.start + TILE


def _chromosome_tiles(
    fasta: str | Path, whole: bool = False
) -> Iterator[tuple[str, np.ndarray, list[str] | str, np.ndarray]]:
    """Per chromosome: name, tile starts, tile sequences and soft-masked share, for tiles with at most 10% N.
    With `whole`, the chromosome's sequence in place of the tile sequences."""
    for name, sequence, mask in read_fasta(fasta, masks=True):
        n = len(sequence) // TILE
        if not n:
            continue
        codes = np.frombuffer(sequence[: n * TILE].encode("ascii"), dtype=np.uint8).reshape(n, TILE)
        keep = np.flatnonzero((codes == ord("N")).mean(1) <= MAX_N)
        starts = keep * TILE
        masked = mask[: n * TILE].reshape(n, TILE).mean(1)[keep]
        yield name, starts, sequence if whole else [sequence[s : s + TILE] for s in starts], masked


def describe(fasta: str | Path) -> Tiles:
    """Tile a genome and compute the sequence descriptors of every tile."""
    chrom, start, gc, cpg, masked = [], [], [], [], []
    for name, starts, sequences, mask in _chromosome_tiles(fasta):
        chrom.append(np.full(len(starts), name))
        start.append(starts)
        codes = np.frombuffer("".join(sequences).encode("ascii"), dtype=np.uint8).reshape(len(sequences), TILE)
        strong = ((codes == ord("G")) | (codes == ord("C"))).sum(1)
        gc.append(strong / np.maximum((codes != ord("N")).sum(1), 1))
        cpg.append(cpg_oe(sequences))
        masked.append(mask)
    if not sum(len(s) for s in start):
        raise ValueError(f"{fasta}: no {TILE} bp tile with at most {MAX_N:.0%} N; nothing to score")
    table = {
        "G+C": np.round(np.concatenate(gc), 3).astype(np.float32),
        "CpG o/e": np.concatenate(cpg),
        "masked": np.round(np.concatenate(masked), 3).astype(np.float32),
    }
    return Tiles(np.concatenate(chrom), np.concatenate(start), table)


def detector_scores(detector: Any, fasta: str | Path, feature: str, batch_size: int = 2048) -> np.ndarray:
    """Probability of ``feature`` for every scored tile of the genome, in the order of ``describe``."""
    if detector.mode != "window" or detector.window != TILE:
        raise ValueError(f"a combiner needs window detectors trained on {TILE} bp windows")
    column = detector.probe.classes.index(feature)
    device = str(getattr(detector.encoder, "device", "cpu"))
    half: Any = contextlib.nullcontext()
    if device.startswith("cuda"):  # the fine-tuned detectors were trained and measured under bfloat16 autocast
        import torch

        half = torch.autocast("cuda", dtype=torch.bfloat16)
    parts = []
    with half:
        for _, starts, sequence, _ in _chromosome_tiles(fasta, whole=True):
            for i in range(0, len(starts), batch_size):  # a detector that reads flanks takes them from the chromosome
                embedded = detector.encoder.embed_at(sequence, starts[i : i + batch_size], TILE)
                parts.append(detector.probe.predict_proba(embedded)[:, column].astype(np.float32))
    return np.concatenate(parts)


def _check_names(path: str | Path, named: set[str], tiles: Tiles, what: str) -> None:
    """Compare sequence names of gene models and genome: an error if none match, a warning if some do not."""
    known = set(np.unique(tiles.chrom))
    if not named & known:
        raise ValueError(f"{path}: no {what} lies on a sequence of the FASTA file; do the sequence names match?")
    absent = sorted(named - known)
    if absent:
        shown = ", ".join(absent[:5]) + (" ..." if len(absent) > 5 else "")
        warnings.warn(
            f"{path}: {len(absent)} sequence name(s) with {what}s have no scored tile in the FASTA file ({shown}); "
            f"tiles of a sequence named differently in the two files get no {what}",
            stacklevel=3,
        )


def add_gene_columns(tiles: Tiles, gff: str | Path) -> None:
    """Add the gene-model columns (``bridge.genes.GENE_FEATURES``) from a GFF3 file of gene models."""
    genes, parts = read_gene_models(gff)
    _check_names(gff, {g[0] for g in genes}, tiles, "gene")
    tiles.starts += [(c, a if strand == "+" else b - 1, strand) for c, a, b, strand in genes]
    X = tile_features(genes, parts, tiles.chrom, tiles.start, tiles.end)
    for k, name in enumerate(GENE_FEATURES):
        tiles.table[f"gene {name}"] = X[:, k]


def add_annotation_column(tiles: Tiles, annotation: str | Path) -> None:
    """Add the distance of every tile to the nearest annotated transcript start (GFF3 or GTF)."""
    stranded = read_stranded_starts(annotation)
    tiles.starts += stranded
    starts: dict[str, np.ndarray] = {}
    for chrom in sorted({s[0] for s in stranded}):
        starts[chrom] = np.unique([p for c, p, _ in stranded if c == chrom]).astype(np.int64)
    _check_names(annotation, set(starts), tiles, "transcript")
    tiles.table["annotated start distance"] = start_distance(starts, tiles.chrom, tiles.start, tiles.end)


def call_strands(calls: Sequence[tuple], starts: Sequence[tuple]) -> list[str]:
    """Strand of the gene or transcript starts that lie inside each call; ``.`` if there is none or both strands."""
    by_chrom: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for chrom in {s[0] for s in starts}:
        rows = sorted((p, strand) for c, p, strand in starts if c == chrom)
        by_chrom[chrom] = (np.array([p for p, _ in rows], dtype=np.int64), np.array([s for _, s in rows]))
    out = []
    for chrom, start, end, *_ in calls:
        position, strand = by_chrom.get(chrom, (np.empty(0, dtype=np.int64), np.empty(0, dtype=str)))
        inside = set(strand[np.searchsorted(position, start) : np.searchsorted(position, end)])
        out.append(inside.pop() if len(inside) == 1 else ".")
    return out


def top_tiles(tiles: Tiles, score: np.ndarray, fraction: float) -> tuple[list[tuple[str, int, int, float]], float]:
    """The highest-scoring ``fraction`` of tiles, neighbours merged: (chromosome, start, end, highest score)."""
    if not 0 < fraction < 1:
        raise ValueError("the fraction of tiles to call must lie between 0 and 1")
    threshold = float(np.quantile(score, 1 - fraction))
    out: list[tuple[str, int, int, float]] = []
    for i in np.flatnonzero(score >= threshold):
        c, s, v = str(tiles.chrom[i]), int(tiles.start[i]), float(score[i])
        if out and out[-1][0] == c and out[-1][2] == s:
            out[-1] = (c, out[-1][1], s + TILE, max(out[-1][3], v))
        else:
            out.append((c, s, s + TILE, v))
    return out, threshold


def run(
    fasta: str | Path,
    out: str | Path,
    combiners: Sequence[str | Path],
    genes: str | Path | None = None,
    annotation: str | Path | None = None,
    call_fraction: float = 0.01,
    device: str | None = None,
    batch_size: int = 2048,
) -> dict[str, Any]:
    """Score every tile of a genome with each combiner and write the scores and the highest-scoring tiles.

    Writes ``tiles.tsv.gz`` (every tile with its columns and combined scores), and per combiner target
    ``TARGET.bedgraph`` (score track) and ``TARGET.bed`` (the top ``call_fraction`` of tiles, neighbours merged;
    the fifth column is the highest score of the interval on the BED scale of 0 to 1000, and the sixth, for start
    sites, the strand of the gene or transcript starts inside the interval).
    """
    import gzip

    from .scan import Detector

    if not 0 < call_fraction < 1:
        raise ValueError("the fraction of tiles to call must lie between 0 and 1")
    loaded = [Combiner.load(c) for c in combiners]
    targets = [c.meta["target"] for c in loaded]
    if len(set(targets)) < len(targets):
        raise ValueError(f"two combiners score the same target ({', '.join(targets)}); run them separately")
    needed: dict[str, tuple[str, str]] = {}
    for c in loaded:
        for column, (name, feature) in c.meta.get("detectors", {}).items():
            if column in c.columns:
                if needed.setdefault(column, (name, feature)) != (name, feature):
                    raise ValueError(
                        f"the combiners take the column {column!r} from different detectors; run them separately"
                    )
    tiles = describe(fasta)
    if genes is not None:
        add_gene_columns(tiles, genes)
    if annotation is not None:
        add_annotation_column(tiles, annotation)
    for column, (name, feature) in needed.items():
        detector = Detector.load(name, device=device)
        tiles.table[column] = detector_scores(detector, fasta, feature, batch_size)
        del detector
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    scores, summary = {}, {"tiles": int(len(tiles.start)), "tile_bp": TILE, "call_fraction": call_fraction}
    for c in loaded:
        target = c.meta["target"]
        scores[target] = score = c.predict(tiles.table)
        calls, threshold = top_tiles(tiles, score, call_fraction)
        # A start site has a direction, which the gene models give; other targets have none.
        strands = call_strands(calls, tiles.starts) if target == "tss" else ["."] * len(calls)
        with open(out / f"{target}.bed", "w") as handle:
            for (chrom, start, end, value), strand in zip(calls, strands):
                handle.write(f"{chrom}\t{start}\t{end}\t{target}\t{round(1000 * value)}\t{strand}\n")
        with open(out / f"{target}.bedgraph", "w") as handle:
            for chrom, start, value in zip(tiles.chrom, tiles.start, score):
                handle.write(f"{chrom}\t{start}\t{start + TILE}\t{value:.4f}\n")
        summary[target] = {"combiner": c.meta.get("name"), "calls": len(calls), "threshold": threshold}
    columns = list(tiles.table)
    with gzip.open(out / "tiles.tsv.gz", "wt") as handle:
        handle.write("\t".join(["chrom", "start", "end", *scores, *columns]) + "\n")
        for i in range(len(tiles.start)):
            values = [f"{scores[t][i]:.4f}" for t in scores] + [f"{tiles.table[c][i]:.4g}" for c in columns]
            handle.write(f"{tiles.chrom[i]}\t{tiles.start[i]}\t{tiles.start[i] + TILE}\t" + "\t".join(values) + "\n")
    (out / "combine.json").write_text(json.dumps(summary, indent=1) + "\n")
    return summary
