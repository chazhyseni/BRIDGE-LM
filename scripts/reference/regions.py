"""Build the region benchmark: the reference tables restricted to random regions of every genome.

    python scripts/reference/regions.py --cache CACHE --out BENCH

The tables of ``build.py`` draw windows from whole genomes, so nearly every
window of a large genome sits in a different part of it. A long-context
encoder would then need one forward pass per window. Here every assembly
contributes up to 500 random regions of 114,688 bp (the whole genome when it
is smaller), and the rules of ``build.py`` are applied to those regions only:
the builder runs unchanged on a genome made of the regions, with every
annotation moved into region coordinates. A dense encoder embeds each region
once (``dense.py``); window encoders embed the same windows.

Written to ``BENCH``: ``tables/FEATURE.tsv`` and ``tables/FEATURE.genomic.tsv``
as in ``build.py`` (window names are ``REGION:START-END``), ``windows.tsv``
(every distinct window once), ``regions.json`` (assembly, chromosome and start
of each region), ``genomes/ASSEMBLY.fa`` (the regions) and ``padded.fa.gz``
(each region centred in 524,288 bp of its chromosome, the context of the
longest encoder).
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build  # noqa: E402
import sources  # noqa: E402

from bridge import datasets  # noqa: E402
from bridge.genome import Genome  # noqa: E402
from bridge.sequence import n_fraction  # noqa: E402

REGION, PAD, MARGIN = 114_688, 524_288, 5_000
TARGET_PROMOTERS, MIN_REGIONS, MAX_REGIONS, OTHER_REGIONS = 400, 150, 500, 300
FEATURES = ("promoter", "open_chromatin", "enhancer", "openness")
ANNOTATIONS = ("genome_fasta", "epd_tss", "refgene_tss", "ccre", "chip_atlas_peaks", "danio_code",
               "plant_deepsea_arabidopsis")


def choose_regions(cache: Path, out: Path, seed: int) -> dict[str, dict[str, list[tuple[int, str]]]]:
    """Pick the regions of every assembly and write them; returns assembly -> chromosome -> [(start, name)]."""
    assemblies = sorted(set(sources.CHROMATIN.values()) | {entry[2] for entry in sources.EPD.values()})
    epd_species = {entry[2]: species for species, entry in sources.EPD.items()}
    rng = np.random.default_rng(seed)
    regions: dict[str, dict[str, list[tuple[int, str]]]] = {}
    index: dict[str, list] = {}
    (out / "genomes").mkdir(parents=True, exist_ok=True)
    with gzip.open(out / "padded.fa.gz", "wt", compresslevel=4) as padded:
        for number, assembly in enumerate(assemblies):
            genome = Genome(sources.genome_fasta(assembly, cache))
            chroms = [c for c in genome.lengths if build.canonical(c)]
            wanted = OTHER_REGIONS
            if assembly in epd_species:  # enough sequence to hold about TARGET_PROMOTERS annotated promoters
                sites = sum(1 for site in sources.epd_tss(epd_species[assembly], cache) if site[0] in set(chroms))
                total = sum(genome.lengths[c] for c in chroms)
                wanted = int(np.ceil(TARGET_PROMOTERS * total / max(sites, 1) / REGION))
            wanted = min(max(wanted, MIN_REGIONS), MAX_REGIONS)
            tiles = [(c, s) for c in chroms for s in range(0, genome.lengths[c] - REGION + 1, REGION)]
            chosen: list[tuple[str, int]] = []
            for i in rng.permutation(len(tiles)):
                chrom, start = tiles[i]
                if n_fraction(genome.fetch(chrom, start, start + REGION)) <= 0.02:
                    chosen.append((chrom, start))
                if len(chosen) == wanted:
                    break
            regions[assembly] = defaultdict(list)
            with open(out / "genomes" / f"{assembly}.fa", "w") as mini:
                for k, (chrom, start) in enumerate(sorted(chosen)):
                    # names that `build.canonical` accepts and that are unique across assemblies
                    name = f"{chrom}r{k}a{number}" if chrom.startswith("chr") else f"{chrom}.{k}"
                    regions[assembly][chrom].append((start, name))
                    index[name] = [assembly, chrom, start]
                    sequence = genome.fetch(chrom, start, start + REGION)
                    mini.write(f">{name}\n" + "\n".join(sequence[i:i + 80] for i in range(0, REGION, 80)) + "\n")
                    centre = start + REGION // 2
                    padded.write(f">{name}\n{genome.fetch(chrom, centre - PAD // 2, centre + PAD // 2)}\n")
            genome.close()
            print(f"{assembly}: {len(chosen)} of {len(tiles)} regions", file=sys.stderr)
    (out / "regions.json").write_text(json.dumps(index))
    return regions


def redirect_sources(regions: dict[str, dict[str, list[tuple[int, str]]]], out: Path) -> None:
    """Make ``sources`` serve the region genomes, with annotations in region coordinates.

    Annotations up to ``MARGIN`` bp outside a region are kept (with negative
    or over-length coordinates), so that distances to features just outside
    the region are still seen.
    """
    real = {name: getattr(sources, name) for name in ANNOTATIONS}

    def move(assembly: str, items, positions=(1, 2)) -> list[tuple]:
        moved = []
        for item in items:
            lo, hi = item[positions[0]], item[positions[-1]]
            for start, name in regions[assembly].get(item[0], ()):
                if hi > start - MARGIN and lo < start + REGION + MARGIN:
                    shifted = list(item)
                    shifted[0] = name
                    for p in positions:
                        shifted[p] = item[p] - start
                    moved.append(tuple(shifted))
        return moved

    arabidopsis = sources.CHROMATIN["arabidopsis"]
    sources.genome_fasta = lambda assembly, cache: out / "genomes" / f"{assembly}.fa"
    sources.epd_tss = lambda species, cache: move(sources.EPD[species][2], real["epd_tss"](species, cache), (1,))
    sources.refgene_tss = lambda assembly, cache: move(assembly, real["refgene_tss"](assembly, cache), (1,))
    sources.ccre = lambda assembly, cache: move(assembly, real["ccre"](assembly, cache))
    sources.chip_atlas_peaks = lambda assembly, experiment, cache: move(
        assembly, real["chip_atlas_peaks"](assembly, experiment, cache), (1, 2, 3))
    sources.danio_code = lambda cache: {k: move("danRer11", v) for k, v in real["danio_code"](cache).items()}
    sources.plant_deepsea_arabidopsis = lambda cache: {
        k: move(arabidopsis, v) for k, v in real["plant_deepsea_arabidopsis"](cache).items()}


def promoter(builder: build.Builder, species: str):
    """As ``Builder.promoter``, with background from every region, not only regions that hold a start site."""
    genome = builder.open_genome(sources.EPD[species][2])
    order = sorted(sources.CLADES).index(species)
    builder.rng = np.random.default_rng([builder.seed, 100 + order])
    builder.uniform = np.random.default_rng([builder.seed, 1100 + order])
    sites = sources.epd_tss(species, builder.cache)
    inside = sorted({site for site in sites if build.WINDOW // 2 <= site[1] < REGION - build.WINDOW // 2})
    positives = builder.rows([(c, p) for c, p, _ in build.pick(inside, builder.n, builder.rng)], "promoter")
    exclude = build.spans(((c, p, p + 1) for c, p, _ in sites), build.WINDOW)
    chroms = sorted(genome.lengths)
    return (positives + builder.background(exclude, positives, chroms), None), \
        (builder.genomic("promoter", exclude, chroms), None)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cache", type=Path, required=True, help="directory for downloaded genomes and annotations")
    parser.add_argument("--out", type=Path, required=True, help="directory for the benchmark")
    parser.add_argument("--per-species", type=int, default=500, help="positive windows per species and table")
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--region-seed", type=int, default=7)
    parser.add_argument("--panels", type=Path, default=Path(__file__).with_name("panels.json"))
    args = parser.parse_args(argv)
    redirect_sources(choose_regions(args.cache, args.out, args.region_seed), args.out)
    builder = build.Builder(args.cache, json.loads(args.panels.read_text()), args.per_species, args.seed)
    tables: dict[str, list] = {name: [] for feature in FEATURES for name in (feature, f"{feature}.genomic")}
    counts: dict[str, dict] = defaultdict(dict)
    half = build.WINDOW // 2
    for species in sorted(sources.CLADES):
        steps = [("promoter", promoter(builder, species))]
        if species in sources.CHROMATIN:
            builder.load(species)  # a locus whose window would leave its region (it lies in the margin) is no candidate
            builder.candidates = [(c, n) for c, n in builder.candidates if half <= c[1] <= REGION - half]
            builder.enhancers = [(c, n) for c, n in builder.candidates if builder._enhancer(*c, n) == 1]
            steps += [(feature, getattr(builder, feature)(species)) for feature in FEATURES[1:]
                      if feature != "enhancer" or len(builder.enhancers) >= 100]
        for feature, pair in steps:
            for name, (rows, targets) in zip((feature, f"{feature}.genomic"), pair):
                targets = targets if targets is not None else [None] * len(rows)
                tables[name] += [(row, species, target) for row, target in zip(rows, targets)]
                labels = [row.label for row in rows]
                counts[name][species] = {label: labels.count(label) for label in sorted(set(labels))}
                print(f"{name:23s} {species:14s} {len(rows)} windows", file=sys.stderr)
    (args.out / "tables").mkdir(exist_ok=True)
    windows: dict[str, str] = {}
    for name, entries in tables.items():
        rows = [entry[0] for entry in entries]
        table = datasets.Table([r.sequence for r in rows], [r.label for r in rows],
                               [sources.CLADES[entry[1]] for entry in entries], None, [r.name for r in rows],
                               species=[entry[1] for entry in entries])
        if name.startswith("openness"):
            table.targets, table.target_names = np.array([[entry[2]] for entry in entries], dtype=float), ["openness"]
        datasets.write_table(args.out / "tables" / f"{name}.tsv", table)
        for row in rows:
            windows.setdefault(row.sequence, row.name)
    with open(args.out / "windows.tsv", "w") as handle:
        handle.write("name\tsequence\n" + "".join(f"{name}\t{sequence}\n" for sequence, name in windows.items()))
    (args.out / "manifest.json").write_text(json.dumps(
        {"region": REGION, "per_species": args.per_species, "seed": args.seed, "region_seed": args.region_seed,
         "rows": counts}, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
