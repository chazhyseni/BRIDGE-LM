"""Build open-chromatin window tables for four grasses from PlantDeepSEA.

    python scripts/reference/grasses.py --cache CACHE --out OUT

Peaks: PlantDeepSEA, Zhao et al. 2021, doi:10.1093/nar/gkab383.
Genomes: Ensembl Plants maize B73 RefGen_v4, Brachypodium distachyon v3.0,
Setaria italica v2.0 and Sorghum bicolor NCBIv3.
Window definitions match the Arabidopsis open-chromatin table of build.py.
Positives are drawn from 300 random 114,688 bp regions per species: up to
500 positives, 500 G+C-matched and 1,500 uniform background windows per species.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import zipfile
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build  # noqa: E402
import sources  # noqa: E402

from bridge import datasets  # noqa: E402
from bridge.genome import Genome  # noqa: E402
from bridge.sequence import gc_fraction, n_fraction  # noqa: E402

REGION, MARGIN, N = 114_688, 5_000, 500
BASE = "https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants"
CONFIG = {
    "brachypodium": ("bd", "Brachypodium_distachyon_v3.0", 5,
        f"{BASE}/release-51/fasta/brachypodium_distachyon/dna/"
        "Brachypodium_distachyon.Brachypodium_distachyon_v3.0.dna_sm.toplevel.fa.gz",
        "65f414641ab15da80a11466688a39b41"),
    "maize": ("zm", "B73_RefGen_v4", 10,
        f"{BASE}/release-48/fasta/zea_mays/dna/Zea_mays.B73_RefGen_v4.dna_sm.toplevel.fa.gz",
        "e1a6ce2c053080782fefba9591ba4f6c"),
    "setaria": ("si", "Setaria_italica_v2.0", 9,
        f"{BASE}/release-51/fasta/setaria_italica/dna/"
        "Setaria_italica.Setaria_italica_v2.0.dna_sm.toplevel.fa.gz",
        "3590549766b54e04deaac12dc22bf235"),
    "sorghum": ("sb", "Sorghum_bicolor_NCBIv3", 10,
        f"{BASE}/release-51/fasta/sorghum_bicolor/dna/"
        "Sorghum_bicolor.Sorghum_bicolor_NCBIv3.dna_sm.toplevel.fa.gz",
        "a2bbe89f118c91a6fa32c4cddee6bfed"),
}


def digest(path: Path, algorithm: str = "sha256") -> str:
    h = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def receipt(path: Path, root: Path, url: str | None = None) -> dict:
    result = {"path": str(path.relative_to(root)), "bytes": path.stat().st_size, "sha256": digest(path)}
    if url:
        result["url"] = url
    return result


def read_rows(path: Path) -> list[dict]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def chromosome_map(code: str, n: int, genome: Genome) -> dict[str, str]:
    names = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX"] if code == "si" else \
        [str(i) for i in range(1, n + 1)]
    mapping = {f"chr{i:02}": name for i, name in enumerate(names, 1)}
    if code == "bd":
        mapping.update({"chr01_centromere_containing_Bradi1g41430": "Bd1_centromere_containing_Bradi1g41430",
                        "scaffold_12": "KZ622971"})
    if code == "sb":
        mapping.update((name, name) for name in genome.lengths if name.startswith("super_"))
    return mapping


def archive_peaks(code, genome, mapping, expected_md5, cache):
    path = cache / "plantdeepsea" / f"{code}.zip"
    url = sources.PLANT_DEEPSEA.replace("ar.zip", f"{code}.zip")
    if not path.exists():
        sources.fetch(url, path)
    assert digest(path, "md5") == expected_md5, path
    samples, ends, counts = defaultdict(list), {}, Counter()
    with zipfile.ZipFile(path) as archive:
        manifest = next(p for p in archive.namelist() if p.endswith(".genome"))
        declared = {f[0]: int(f[1]) for f in
                    (line.split() for line in archive.read(manifest).decode().splitlines())}
        for chrom, length in declared.items():
            assert genome.lengths[mapping[chrom]] == length, (code, chrom, length)
        features = archive.read(f"{code}/distinct_features.txt").decode().splitlines()
        with archive.open(f"{code}/sorted_{code}.bed") as handle:
            for raw in handle:
                chrom, start, end, sample = raw.decode().split()
                start, end = int(start), int(end)
                target = mapping[chrom]
                assert 0 <= start < end <= genome.lengths[target], (code, chrom, start, end)
                ends[chrom] = max(ends.get(chrom, 0), end)
                counts[chrom] += 1
                if chrom in declared:  # same nuclear-only exclusion as the Arabidopsis source
                    samples[sample].append((chrom, start, end))
        assert set(features) == set(samples), (code, features, samples.keys())
    checks = {c: {"fasta_name": mapping[c], "length": genome.lengths[mapping[c]],
                  "max_peak_end": end, "end_fraction": end / genome.lengths[mapping[c]],
                  "peaks": counts[c], "used": c in declared} for c, end in ends.items()}
    info = {"archive": receipt(path, cache, url), "archive_md5": expected_md5,
            "bed_member": f"{code}/sorted_{code}.bed", "samples": len(samples),
            "sample_peak_counts": {s: len(p) for s, p in samples.items()},
            "chromosomes": checks, "excluded_noncanonical_peaks": sum(counts[c] for c in counts if c not in declared)}
    return dict(samples), info


def choose_regions(species, code, assembly, genome, mapping, rng, region_index, out):
    chroms = sorted(c for c in mapping if c.startswith("chr") and c[3:].isdigit())
    tiles = [(c, s) for c in chroms
             for s in range(0, genome.lengths[mapping[c]] - REGION + 1, REGION)]
    chosen = []
    for i in rng.permutation(len(tiles)):
        c, s = tiles[i]
        if n_fraction(genome.fetch(mapping[c], s, s + REGION)) <= 0.02:
            chosen.append((c, s))
        if len(chosen) == 300:
            break
    regions = defaultdict(list)
    path = out / "genomes" / f"{assembly}.fa"
    with path.open("w") as handle:
        for k, (c, s) in enumerate(sorted(chosen)):
            record = f"{c}r{k}p{code}"
            assert build.canonical(record)
            regions[c].append((s, record))
            region_index[record] = [assembly, mapping[c], s, species, c]
            seq = genome.fetch(mapping[c], s, s + REGION)
            handle.write(f">{record}\n" + "\n".join(seq[i:i + 80] for i in range(0, REGION, 80)) + "\n")
    return dict(regions), path, {"regions": len(chosen), "candidate_tiles": len(tiles), "requested_regions": 300}


def translate(samples, regions):
    """Move peaks into regions, retaining strict overlap with the +/-5,000 bp margin."""
    moved = {}
    starts = {c: [s for s, _ in rows] for c, rows in regions.items()}
    for sample, peaks in samples.items():
        out = []
        for chrom, lo, hi in peaks:
            rows = regions.get(chrom, ())
            positions = starts.get(chrom, ())
            left = bisect_right(positions, lo - REGION - MARGIN)
            right = bisect_left(positions, hi + MARGIN)
            out.extend((record, lo - s, hi - s) for s, record in rows[left:right])
        moved[sample] = out
    return moved


class PlantBuilder(build.Builder):
    """Use the unchanged Arabidopsis branch and RNG namespace for each grass panel."""

    def __init__(self, cache, assembly, path, samples):
        super().__init__(cache, {}, N, 0)
        self.input_assembly, self.input_path, self.input_samples = assembly, path, samples

    def open_genome(self, assembly):
        if self.genome is not None:
            self.genome.close()
        self.genome = Genome(self.input_path)
        return self.genome

    def load_plant(self, species):
        original_assembly = sources.CHROMATIN["arabidopsis"]
        original_reader = sources.plant_deepsea_arabidopsis
        try:
            sources.CHROMATIN["arabidopsis"] = self.input_assembly
            sources.plant_deepsea_arabidopsis = lambda cache: self.input_samples
            super().load("arabidopsis")
        finally:
            sources.CHROMATIN["arabidopsis"] = original_assembly
            sources.plant_deepsea_arabidopsis = original_reader
        self.species = species
        self.candidates = [(c, s) for c, s in self.candidates if 250 <= c[1] <= REGION - 250]


def composition(rows):
    by_label = defaultdict(list)
    for row in rows:
        by_label[row["label"]].append(row["sequence"])
    return {label: {"rows": len(seqs), "lengths": dict(Counter(map(len, seqs))),
                    "n_fraction": sum(s.count("N") for s in seqs) / sum(map(len, seqs)),
                    "mean_gc_fraction_non_N": float(np.mean([gc_fraction(s) for s in seqs])),
                    "max_window_n_fraction": max(map(n_fraction, seqs))}
            for label, seqs in by_label.items()}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cache", type=Path, required=True, help="directory for downloaded genomes and annotations")
    parser.add_argument("--out", type=Path, required=True, help="directory for tables, region genomes and report.json")
    args = parser.parse_args(argv)
    cache, out = args.cache, args.out
    (out / "genomes").mkdir(parents=True, exist_ok=True)
    sources.GENOMES.update({assembly: url for _, assembly, _, url, _ in CONFIG.values()})
    index, report = {}, {"sources": ["https://doi.org/10.1093/nar/gkab383",
                                    "https://xielab.hzau.edu.cn/PlantDeepSEA/download/"], "species": {}}
    tables = {"open_chromatin": [], "open_chromatin.genomic": []}
    region_rng, loci = np.random.default_rng(7), []
    for species, (code, assembly, n, url, md5) in CONFIG.items():
        path = sources.genome_fasta(assembly, cache)
        genome = Genome(path)
        mapping = chromosome_map(code, n, genome)
        samples, info = archive_peaks(code, genome, mapping, md5, cache)
        info["assembly"], info["genome"] = assembly, receipt(path, cache, url)
        packed = path.with_suffix(".fa.gz")
        if packed.exists():
            info["compressed_genome"] = receipt(packed, cache, url)
        peaks = [p for pp in samples.values() for p in pp]
        subset = [peaks[i] for i in np.linspace(0, len(peaks) - 1, min(10000, len(peaks)), dtype=int)]
        peakseq = [genome.fetch(mapping[c], s, e) for c, s, e in subset]
        info["peak_sequence_check"] = {"sampled_peak_rows": len(subset),
            "fraction_with_100_N_run": sum("N" * 100 in s for s in peakseq) / len(peakseq),
            "n_fraction": sum(s.count("N") for s in peakseq) / sum(map(len, peakseq))}
        regions, mini, info["region_sampling"] = choose_regions(
            species, code, assembly, genome, mapping, region_rng, index, out)
        genome.close()
        b = PlantBuilder(cache, assembly, mini, translate(samples, regions))
        b.load_plant(species)
        info["candidate_loci"] = len(b.candidates)
        info["candidate_support_counts"] = dict(Counter(s for _, s in b.candidates))
        for name, (rows, _) in zip(tables, b.open_chromatin(species)):
            tables[name].extend((row, species) for row in rows)
            for row in rows:
                record, interval = row.name.rsplit(":", 1)
                lo, hi = map(int, interval.split("-"))
                _, chrom, start, _, peakchrom = index[record]
                support = b.open.support(record, (lo + hi) // 2 - 100, (lo + hi) // 2 + 100) \
                    if row.label == "open_chromatin" else ""
                loci.append([name, species, assembly, peakchrom, chrom, start + lo, start + hi,
                             row.label, support, row.name])
        info["unmatched_gc_background"] = b.unmatched
        b.genome.close()
        report["species"][species] = info
        print(species, assembly, {k: dict(Counter(r.label for r, s in v if s == species))
                                 for k, v in tables.items()}, flush=True)
    for name, entries in tables.items():
        rows = [r for r, _ in entries]
        table = datasets.Table([r.sequence for r in rows], [r.label for r in rows], ["plant"] * len(rows),
                               None, [r.name for r in rows], species=[s for _, s in entries])
        datasets.write_table(out / f"{name}.tsv", table)
    (out / "regions.json").write_text(json.dumps(index, indent=1) + "\n")
    with (out / "loci.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["table", "species", "assembly", "peak_chrom", "fasta_chrom", "start", "end",
                         "label", "core_sample_support", "name"])
        writer.writerows(loci)
    allrows = []
    for name in tables:
        rows = read_rows(out / f"{name}.tsv")
        allrows.extend(rows)
        for species in CONFIG:
            report["species"][species][name] = composition([r for r in rows if r["species"] == species])
    byseq, bystrand = defaultdict(set), defaultdict(set)
    for row in allrows:
        assert len(row["sequence"]) == build.WINDOW and set(row["sequence"]) <= set("ACGTN")
        assert row["group"] == "plant"
        byseq[row["sequence"]].add(row["label"])
        bystrand[datasets.strand_key(row["sequence"])].add(row["label"])
    report["sequence_conflicts_across_labels"] = sum(len(v) > 1 for v in byseq.values())
    report["strand_conflicts_across_labels"] = sum(len(v) > 1 for v in bystrand.values())
    assert not report["sequence_conflicts_across_labels"]
    assert not report["strand_conflicts_across_labels"]
    report["rules"] = {"window": build.WINDOW, "core": build.CORE, "min_covered_bp_per_sample": build.MIN_COVER,
        "min_samples": 2, "builder_seed": 0, "builder_species_seed_slot": "arabidopsis (unchanged Builder branch)",
        "region_seed": 7, "positive_target": 500, "matched_background_ratio": 1,
        "genomic_background_target": 1500, "group": "plant",
        "region_length": REGION, "requested_regions_per_species": 300, "max_region_n_fraction": 0.02,
        "annotation_margin": MARGIN, "builder_rng_namespace": [0, 0], "uniform_rng_namespace": [0, 1000]}
    report["outputs"] = [receipt(out / f"{name}.tsv", out) for name in [*tables, "loci"]]
    root = Path(__file__).resolve().parents[2]
    report["source_code"] = [receipt(path, root) for path in
                             (Path(__file__).resolve(), Path(build.__file__), Path(sources.__file__),
                              root / "bridge/genome.py", root / "bridge/datasets.py")]
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("cross-label conflicts", report["sequence_conflicts_across_labels"], flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
