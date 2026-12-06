"""Build the multi-species reference tables from public annotations.

    python scripts/reference/build.py --cache CACHE --out TABLES

Every table holds 500 bp genomic windows with ``species`` and ``group``
(clade) columns, so that detectors can be evaluated on species and clades
they were not trained on:

promoter         window centred on an EPDnew transcription start site
open_chromatin   central 200 bp at least half covered by an accessibility
                 peak in enough samples of the species' panel
openness         the fraction of panel samples in which the window is open
enhancer         open, distal to every annotated transcription start site and
                 carrying H3K27ac (zebrafish: an active-enhancer chromatin state)
regulatory       promoter, open_chromatin and enhancer as overlapping labels;
                 ``?label`` marks windows where a label cannot be decided

Every table comes with two kinds of windows that lack the feature, both real
sequence of the same genome: ``FEATURE.tsv`` holds as many windows as
positives with the same G+C distribution (the hard comparison), and
``FEATURE.genomic.tsv`` holds windows drawn uniformly from the genome (what a
genome scan mostly sees). For ``openness`` and ``regulatory`` the uniformly
drawn windows carry whatever value or labels the annotations give them.
Genomes (22 GB unpacked) and annotations are downloaded into the cache
on first use.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from bisect import bisect_left
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sources  # noqa: E402

from bridge import datasets  # noqa: E402
from bridge.genome import (  # noqa: E402
    Genome,
    WindowRow,
    coverage_mask,
    element_windows,
    overlaps_any,
    sample_background,
)
from bridge.intervals import Interval, merge_spans  # noqa: E402
from bridge.sequence import gc_fraction, n_fraction  # noqa: E402

WINDOW, CORE, MIN_COVER = 500, 200, 100
PANEL = {"ATAC-Seq": 24, "H3K27ac": 16}
GENOMIC = {"promoter": 3, "open_chromatin": 3, "enhancer": 3, "openness": 2, "regulatory": 2}  # per positive window
TSS_DISTANCE = {"dm6": 1000, "ce11": 1000}  # compact genomes; 2000 bp elsewhere
FEATURES = ("promoter", "open_chromatin", "openness", "enhancer", "regulatory")
LABELS = ("promoter", "open_chromatin", "enhancer")


def canonical(chrom: str) -> bool:
    """Assembled nuclear chromosomes: no unplaced scaffolds, alternative haplotypes or organelles."""
    return bool(re.fullmatch(r"chr[0-9A-Za-z]+|NC_[0-9.]+", chrom)) and chrom not in ("chrM", "chrMT", "chrMito")


def spans(intervals, flank: int = 0) -> dict[str, list[tuple[int, int]]]:
    grouped: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end in intervals:
        grouped.setdefault(chrom, []).append((max(0, start - flank), end + flank))
    return {chrom: merge_spans(sorted(items)) for chrom, items in grouped.items()}


def union(*parts: dict[str, list[tuple[int, int]]]) -> dict[str, list[tuple[int, int]]]:
    return spans((chrom, s, e) for part in parts for chrom, items in part.items() for s, e in items)


def points(sites) -> dict[str, list[int]]:
    grouped: dict[str, set[int]] = {}
    for chrom, position in sites:
        grouped.setdefault(chrom, set()).add(position)
    return {chrom: sorted(items) for chrom, items in grouped.items()}


def nearest(index: dict[str, list[int]], chrom: str, position: int) -> float:
    items = index.get(chrom, [])
    i = bisect_left(items, position)
    return min((abs(items[j] - position) for j in (i - 1, i) if 0 <= j < len(items)), default=float("inf"))


def loci(summits, window: int) -> list[tuple[str, int]]:
    """One centre per cluster of summits (chained within 100 bp), centres at least one window apart."""
    out: list[tuple[str, int]] = []
    cluster: list[tuple[str, int]] = []
    for item in [*sorted(set(summits)), ("", 0)]:
        if cluster and (item[0] != cluster[0][0] or item[1] - cluster[-1][1] > 100):
            chrom, centre = cluster[len(cluster) // 2]
            if not out or out[-1][0] != chrom or centre - out[-1][1] >= window:
                out.append((chrom, centre))
            cluster = []
        cluster.append(item)
    return out


def pick(items: list, n: int, rng: np.random.Generator) -> list:
    if len(items) <= n:
        return list(items)
    return [items[i] for i in sorted(rng.choice(len(items), size=n, replace=False))]


class Marks:
    """Peaks of several samples; a window is supported by the samples whose peaks cover enough of it."""

    def __init__(self, samples: dict[str, list]) -> None:
        self.samples = {name: spans((p[0], p[1], p[2]) for p in peaks) for name, peaks in samples.items()}

    def __len__(self) -> int:
        return len(self.samples)

    def support(self, chrom: str, start: int, end: int, min_bp: int = MIN_COVER) -> int:
        count = 0
        for sample in self.samples.values():
            items = sample.get(chrom)
            if items and overlaps_any(items, start, end) and coverage_mask(items, start, end).sum() >= min_bp:
                count += 1
        return count

    def union(self, flank: int = 0) -> dict[str, list[tuple[int, int]]]:
        return spans(((chrom, s, e) for sample in self.samples.values() for chrom, items in sample.items()
                      for s, e in items), flank)


class Builder:
    """Loads the annotations of one species at a time and cuts windows from its genome."""

    def __init__(self, cache: Path, panels: dict[str, list[str]], per_species: int, seed: int) -> None:
        self.cache, self.panels, self.n, self.seed = cache, panels, per_species, seed
        self._order: dict | None = None
        self.stats: dict[str, dict] = {"promoter": {}, "chromatin": {}}
        self.genome: Genome | None = None

    def panel(self, assembly: str, antigen: str) -> dict[str, list]:
        key = f"{assembly}:{antigen}"
        if key in self.panels:
            return {e: sources.chip_atlas_peaks(assembly, e, self.cache) for e in self.panels[key]}
        if self._order is None:
            wanted = {(a, "ATAC-Seq") for a in sources.MIN_PEAKS} | {(a, "H3K27ac") for a in sources.MIN_PEAKS
                                                                    if sources.MIN_PEAKS[a][1]}
            self._order = sources.chip_atlas_candidates(self.cache, wanted, self.seed)
        minimum = sources.MIN_PEAKS[assembly][0 if antigen == "ATAC-Seq" else 1]
        chosen: dict[str, list] = {}
        for experiment in self._order[(assembly, antigen)]:
            try:
                peaks = sources.chip_atlas_peaks(assembly, experiment, self.cache)
            except sources.Missing:
                continue
            if len(peaks) >= minimum:
                chosen[experiment] = peaks
            if len(chosen) == PANEL[antigen]:
                break
        self.panels[key] = sorted(chosen)
        return chosen

    def load(self, species: str) -> None:
        """Chromatin annotations of ``species``: accessibility, enhancer marks and start sites."""
        self.species, self.assembly = species, sources.CHROMATIN[species]
        self.open_genome(self.assembly)
        self.rng = np.random.default_rng([self.seed, sorted(sources.CLADES).index(species)])
        self.uniform = np.random.default_rng([self.seed, 1000 + sorted(sources.CLADES).index(species)])
        self.enhancer_marks, self.enhancer_support = None, 2
        if species == "zebrafish":
            stages = sources.danio_code(self.cache)
            self.open, self.open_support = Marks(stages), 1
            summits = [(c, (s + e) // 2) for peaks in stages.values() for c, s, e, _ in peaks]
            self.enhancer_marks = Marks({k: [p for p in v if p[3] == "5_EnhA1"] for k, v in stages.items()})
            self.enhancer_support = 1
        elif species == "arabidopsis":
            samples = sources.plant_deepsea_arabidopsis(self.cache)
            self.open, self.open_support = Marks(samples), 2
            summits = [(c, (s + e) // 2) for peaks in samples.values() for c, s, e in peaks]
        else:
            panel = self.panel(self.assembly, "ATAC-Seq")
            self.open, self.open_support = Marks(panel), 2
            summits = [(p[0], p[3]) for peaks in panel.values() for p in peaks]
            if sources.MIN_PEAKS[self.assembly][1]:
                self.enhancer_marks = Marks(self.panel(self.assembly, "H3K27ac"))
        self.chroms = sorted({c for c, _ in summits if canonical(c) and c in self.genome.lengths})
        centres = pick(loci([s for s in summits if s[0] in set(self.chroms)], WINDOW), 25 * self.n, self.rng)
        support = [self.open.support(c, p - CORE // 2, p + CORE // 2) for c, p in centres]
        self.candidates = list(zip(centres, support))
        self.epd = points((c, p) for c, p, _ in sources.epd_tss(species, self.cache)) \
            if sources.EPD[species][2] == self.assembly else None
        sites = [(c, p) for c, items in (self.epd or {}).items() for p in items]
        if self.assembly in sources.REFGENE_ASSEMBLIES:
            sites += sources.refgene_tss(self.assembly, self.cache)
        self.tss = points(sites)
        distance = TSS_DISTANCE.get(self.assembly, 2000)
        self.near_tss = spans(((c, p, p + 1) for c, items in self.tss.items() for p in items), distance)
        self.open_union = self.open.union()
        self.enhancer_union = self.enhancer_marks.union() if self.enhancer_marks else {}
        extra = spans(sources.ccre(self.assembly, self.cache)) if self.assembly in sources.CCRE else {}
        self.unmarked = union(self.open.union(CORE // 2), spans(self._flat(self.enhancer_union), CORE // 2), extra)
        self.enhancers = [(centre, s) for centre, s in self.candidates if self._enhancer(*centre, s) == 1]
        self.stats["chromatin"][species] = {
            "assembly": self.assembly, "accessibility_samples": len(self.open),
            "enhancer_mark_samples": len(self.enhancer_marks or ()), "candidate_loci": len(self.candidates),
            "enhancer_loci": len(self.enhancers)}

    def open_genome(self, assembly: str) -> Genome:
        if self.genome is not None:
            self.genome.close()
        self.genome = Genome(sources.genome_fasta(assembly, self.cache))
        return self.genome

    @staticmethod
    def _flat(index):
        return ((chrom, s, e) for chrom, items in index.items() for s, e in items)

    def _enhancer(self, chrom: str, position: int, support: int) -> int:
        """1 = distal open region with the enhancer mark, 0 = no mark in any sample, -1 = undecided."""
        lo, hi = position - WINDOW // 2, position + WINDOW // 2
        if not overlaps_any(self.enhancer_union.get(chrom, ()), lo, hi):
            return 0
        distal = not overlaps_any(self.near_tss.get(chrom, ()), position, position + 1)
        marked = self.enhancer_marks.support(chrom, lo, hi) >= self.enhancer_support
        return 1 if support >= 1 and marked and distal else -1

    def rows(self, centres, label: str) -> list:
        return element_windows(self.genome, [Interval(c, p, p + 1) for c, p in centres], label, WINDOW)

    def background(self, exclude, like: list, chroms=None) -> list:
        found, unmatched = sample_background(self.genome, exclude, WINDOW, [gc_fraction(r.sequence) for r in like],
                                             1.0, self.rng, chromosomes=chroms or self.chroms)
        self.unmatched = unmatched
        return found

    def genomic(self, feature: str, exclude=None, chroms=None) -> list:
        """Windows drawn uniformly from the chromosomes, skipping ``exclude`` and N-rich sequence."""
        chroms = [c for c in chroms or self.chroms if self.genome.lengths[c] > WINDOW]
        weights = np.array([self.genome.lengths[c] - WINDOW for c in chroms], dtype=float)
        weights /= weights.sum()
        rows: list = []
        for _ in range(200 * GENOMIC[feature] * self.n):
            if len(rows) == GENOMIC[feature] * self.n:
                break
            chrom = chroms[int(self.uniform.choice(len(chroms), p=weights))]
            start = int(self.uniform.integers(0, self.genome.lengths[chrom] - WINDOW + 1))
            if exclude is not None and overlaps_any(exclude.get(chrom, ()), start, start + WINDOW):
                continue
            sequence = self.genome.fetch(chrom, start, start + WINDOW)
            if n_fraction(sequence) <= 0.1:
                rows.append(WindowRow(sequence, "background", chrom, f"{chrom}:{start}-{start + WINDOW}"))
        return rows

    # ---- one table at a time; each returns (rows, targets or None) for the table and its genomic companion ----
    def promoter(self, species: str):
        assembly = sources.EPD[species][2]
        genome = self.open_genome(assembly)
        self.rng = np.random.default_rng([self.seed, 100 + sorted(sources.CLADES).index(species)])
        self.uniform = np.random.default_rng([self.seed, 1100 + sorted(sources.CLADES).index(species)])
        sites = [s for s in sources.epd_tss(species, self.cache) if canonical(s[0]) and s[0] in genome.lengths]
        chosen = pick(sorted(set(sites)), self.n, self.rng)
        initiator = np.mean([genome.fetch(c, p - 1, p + 1) in ("CA", "CG", "TA", "TG") if strand == "+" else
                             genome.fetch(c, p, p + 2) in ("CA", "CG", "TA", "TG") for c, p, strand in chosen])
        positives = self.rows([(c, p) for c, p, _ in chosen], "promoter")
        exclude = spans(((c, p, p + 1) for c, p, _ in sites), WINDOW)
        chroms = sorted({s[0] for s in sites})
        negatives = self.background(exclude, positives, chroms)
        self.stats["promoter"][species] = {
            "assembly": assembly, "epd_promoters": len(sites), "pyrimidine_purine_at_start": round(float(initiator), 3)}
        return (positives + negatives, None), (self.genomic("promoter", exclude, chroms), None)

    def open_chromatin(self, species: str):
        positives = self.rows(pick([c for c, s in self.candidates if s >= self.open_support], self.n, self.rng),
                              "open_chromatin")
        return (positives + self.background(self.unmarked, positives), None), \
            (self.genomic("open_chromatin", self.unmarked), None)

    def openness(self, species: str):
        chosen = pick(self.candidates, self.n, self.rng)
        fraction = {f"{c}:{p - WINDOW // 2}-{p + WINDOW // 2}": s / len(self.open) for (c, p), s in chosen}
        measured = self.rows([c for c, _ in chosen], "accessible_somewhere")
        closed = self.background(self.unmarked, measured)
        anywhere = self.genomic("openness")
        values = [self.open.support(chrom, mid - CORE // 2, mid + CORE // 2) / len(self.open)
                  for chrom, mid in map(self.centre, anywhere)]
        return (measured + closed, [fraction[r.name] for r in measured] + [0.0] * len(closed)), (anywhere, values)

    @staticmethod
    def centre(row) -> tuple[str, int]:
        chrom, span = row.name.rsplit(":", 1)
        return chrom, int(span.split("-")[0]) + WINDOW // 2

    def enhancer(self, species: str):
        positives = self.rows(pick([c for c, _ in self.enhancers], self.n, self.rng), "enhancer")
        unmarked = spans(self._flat(self.enhancer_union), CORE // 2)  # open or near a gene, but without the mark
        return (positives + self.background(union(self.unmarked, self.near_tss), positives), None), \
            (self.genomic("enhancer", unmarked), None)

    def regulatory(self, species: str):
        half = self.n // 2
        promoters = [(c, p) for c in self.chroms for p in (self.epd or {}).get(c, [])]
        centres: dict[str, list[int]] = {}
        chosen = []
        for group in (pick(promoters, half, self.rng),
                      pick([c for c, s in self.candidates if s >= self.open_support], half, self.rng),
                      pick([c for c, _ in self.enhancers], half, self.rng)):
            for chrom, position in group:  # windows from different sources must not overlap by more than half
                if nearest(centres, chrom, position) >= WINDOW // 2:
                    centres.setdefault(chrom, []).append(position)
                    centres[chrom].sort()
                    chosen.append((chrom, position))
        marked = self.rows(chosen, "")
        rows = marked + self.background(union(self.unmarked, self.near_tss), marked)
        anywhere = self.genomic("regulatory")
        for row in rows + anywhere:
            row.label = self.label(*self.centre(row))
        return (rows, None), (anywhere, None)

    def label(self, chrom: str, position: int) -> str:
        """``a|b|?c``: labels the window carries and labels that cannot be decided for it."""
        lo, hi = position - WINDOW // 2, position + WINDOW // 2
        support = self.open.support(chrom, position - CORE // 2, position + CORE // 2)
        state = {"open_chromatin": 1 if support >= self.open_support else
                 -1 if overlaps_any(self.open_union.get(chrom, ()), lo, hi) else 0}
        if self.epd is None:
            state["promoter"] = -1
        else:
            validated, annotated = nearest(self.epd, chrom, position), nearest(self.tss, chrom, position)
            state["promoter"] = 1 if validated <= CORE // 2 else -1 if validated <= WINDOW or annotated <= WINDOW // 2 \
                else 0
        if self.enhancer_marks is None:
            state["enhancer"] = -1
        else:
            state["enhancer"] = 0 if state["promoter"] == 1 else self._enhancer(chrom, position, support)
        parts = [name for name in LABELS if state[name] == 1] + [f"?{name}" for name in LABELS if state[name] == -1]
        return "|".join(parts) or "background"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cache", type=Path, required=True, help="directory for downloaded genomes and annotations")
    parser.add_argument("--out", type=Path, required=True, help="directory for the tables and manifest.json")
    parser.add_argument("--features", nargs="+", choices=FEATURES, default=list(FEATURES))
    parser.add_argument("--species", nargs="+", choices=sorted(sources.CLADES), default=sorted(sources.CLADES))
    parser.add_argument("--per-species", type=int, default=2000, help="positive windows per species and table")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--panels", type=Path, default=Path(__file__).with_name("panels.json"),
                        help="ChIP-Atlas experiments per assembly; panels that are missing are chosen and added")
    args = parser.parse_args(argv)
    panels = json.loads(args.panels.read_text()) if args.panels.exists() else {}
    builder = Builder(args.cache, panels, args.per_species, args.seed)
    names = [name for feature in args.features for name in (feature, f"{feature}.genomic")]
    tables: dict[str, list] = {name: [] for name in names}
    counts: dict[str, dict] = {name: {} for name in names}

    def add(feature: str, species: str) -> None:
        for name, (rows, targets) in zip((feature, f"{feature}.genomic"), getattr(builder, feature)(species)):
            targets = targets if targets is not None else [None] * len(rows)
            tables[name] += [(row, species, target) for row, target in zip(rows, targets)]
            labels = [row.label for row in rows]
            counts[name][species] = {label: labels.count(label) for label in sorted(set(labels))}
            if name == feature:
                counts[name][species]["background_windows_not_gc_matched"] = builder.unmatched
            print(f"{name:23s} {species:14s} {len(rows)} windows", file=sys.stderr)

    for species in args.species:
        if "promoter" in args.features:
            add("promoter", species)
        if species in sources.CHROMATIN and set(args.features) - {"promoter"}:
            builder.load(species)
            for feature in args.features:
                if feature == "promoter" or (feature == "enhancer" and len(builder.enhancers) < 200):
                    continue
                add(feature, species)
    args.out.mkdir(parents=True, exist_ok=True)
    for name, entries in tables.items():
        rows = [entry[0] for entry in entries]
        table = datasets.Table([r.sequence for r in rows], [r.label for r in rows],
                               [sources.CLADES[entry[1]] for entry in entries], None, [r.name for r in rows],
                               species=[entry[1] for entry in entries])
        if name.startswith("openness"):
            table.targets, table.target_names = np.array([[entry[2]] for entry in entries], dtype=float), ["openness"]
        datasets.write_table(args.out / f"{name}.tsv", table)
    args.panels.write_text(json.dumps(builder.panels, indent=1, sort_keys=True) + "\n")
    manifest = {"window": WINDOW, "core": CORE, "per_species": args.per_species, "seed": args.seed,
                "rows": counts, "species": builder.stats, "panels": builder.panels, "downloads": sources.downloads}
    (args.out / "manifest.json").write_text(json.dumps(manifest, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
