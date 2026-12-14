"""Build, verify, or upload distal training-table variants.

Usage: train_variants.py {build,verify,upload} [--workers 4] [--species SPECIES,...]
Inputs use BRIDGE_BENCH/train2 and BRIDGE_REF, with the same sources and label rules as export_dataset.py.
Outputs are train_r1{a,b,v}/{parts,central,flanked_parts,tables}; every input has 500 bp genome flanks.
Upload reads BRIDGE_BENCH_REPO and writes only the five feature tables to that dataset repository.
"""

import argparse
import csv
import hashlib
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import tilelab as T
import train_tiles as TT

from bridge.sequence import gc_fraction, n_fraction

COLUMNS = ["sequence", "label", "group", "species", "name"]
VERTEBRATES = {"human", "mouse", "rat", "pig", "chicken", "zebrafish"}
ATLAS = {"pig": "ss", "chicken": "gg"}
VARIANTS = {
    "train_r1a": {"features": ("open_chromatin",), "positive_cap": 3000, "negative_cap": 9000, "hard": 0},
    "train_r1b": {"features": ("open_chromatin", "enhancer"), "positive_cap": 3000,
                  "negative_cap": 9000, "hard": 0.5},
    "train_r1v": {"features": ("open_chromatin", "enhancer"), "positive_cap": 10000,
                  "negative_cap": 30000, "hard": 0.5},
}


def source_paths(species=None):
    """Original part receipts whose species have accessible-chromatin or enhancer labels."""
    for path in sorted((T.BENCH / "train2/parts").glob("*.json")):
        data = json.loads(path.read_text())
        if not {"open_chromatin", "enhancer"}.intersection(data["features"]):
            continue
        if species and data["species"] not in species:
            continue
        yield path


def load_source(path):
    """Reconstruct the genome and annotations from the original part's receipt."""
    data = json.loads(Path(path).read_text())
    species, kind = data["species"], data["kind"]
    if kind == "layout":
        single = len(data["note"].get("open_samples", ())) == 1
        src = T.layout(T.BENCH / "train2/src" / species, species, open_support=1 if single else 2)
        if species in ATLAS:
            atlas_root = Path(os.environ.get("ATLAS_ROOT", T.BENCH / "datasets/ea3"))
            T.add_atlas(src, atlas_root / ATLAS[species])
    else:
        src = {"reference": T.reference, "grass": T.grass}[kind](species)
    if species == "budding_yeast":
        src.exclude = {}
    return data, src


def table_rows(path):
    with open(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != COLUMNS:
            raise ValueError(f"Wrong columns: {path}")
        return list(reader)


def write_rows(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as handle:
        handle.write("\t".join(COLUMNS) + "\n")
        for row in rows:
            handle.write("\t".join(row[column] for column in COLUMNS) + "\n")


def applicable(species):
    for variant, config in VARIANTS.items():
        if variant != "train_r1v" or species in VERTEBRATES:
            yield variant, config


def coordinates(row):
    chrom, span = row["name"].rsplit(":", 1)
    start, end = map(int, span.split("-"))
    return chrom, start, end


def build_species(path):
    data, src = load_source(path)
    species = data["species"]
    profile = TT.composition(src)
    for variant, config in applicable(species):
        root = T.BENCH / variant
        report = TT.build(src, data["kind"], species, out=root / "parts", positives=config["positive_cap"],
                          negative_cap=config["negative_cap"], distal=set(config["features"]),
                          hard=config["hard"], features=config["features"], profile=profile)
        for feature in report["features"]:
            rows = table_rows(root / "parts" / f"{feature}.{species}.tsv")
            for row in rows:
                chrom, start, end = coordinates(row)
                lo, hi = max(0, start - 500), min(src.genome.lengths[chrom], end + 500)
                seq = src.genome.fetch(chrom, lo, hi)
                if seq[start - lo:end - lo] != row["sequence"]:
                    raise ValueError(f"Central sequence mismatch: {species} {row['name']}")
                row["sequence"] = seq
            write_rows(root / "flanked_parts" / f"{feature}.{species}.tsv", rows)
    src.genome.close()
    return species


def assemble():
    """Take capped, random-order prefixes in species filename order, as train2/assemble.py does."""
    for variant, config in VARIANTS.items():
        root = T.BENCH / variant
        summary = {}
        for feature in config["features"]:
            summary[feature] = {}
            for source, destination in (("parts", "central"), ("flanked_parts", "tables")):
                output = root / destination / f"{feature}.tsv"
                output.parent.mkdir(parents=True, exist_ok=True)
                with open(output, "w") as handle:
                    handle.write("\t".join(COLUMNS) + "\n")
                    paths = sorted((root / source).glob(f"{feature}.*.tsv"))
                    for path in paths:
                        species = path.name.split(".")[1]
                        counts = {feature: 0, "background": 0}
                        with open(path) as part:
                            next(part)
                            for line in part:
                                label = line.split("\t")[1]
                                cap = config["positive_cap"] if label == feature else config["negative_cap"]
                                if counts[label] < cap:
                                    handle.write(line)
                                    counts[label] += 1
                        summary[feature][species] = [counts[feature], counts["background"]]
        (root / "tables/summary.json").write_text(json.dumps(summary, indent=1))


def sampling_methods(root, feature, species):
    with open(root / "parts" / f"sampling.{feature}.{species}.tsv") as handle:
        return {row["name"]: row["sampling"] for row in csv.DictReader(handle, delimiter="\t")}


def verify_species(path):
    """Check final table rows against genome sequence, labels, start sites, and padded test blocks."""
    data, src = load_source(path)
    species = data["species"]
    has_starts = any(len(v) for points in (src.tss, src.annot) if points for v in points.values())
    blocks_path = T.ROOT / species / "blocks.tsv"
    blocks = {}
    if blocks_path.exists():
        with open(blocks_path) as handle:
            raw = list(csv.reader(handle, delimiter="\t"))[1:]
        blocks = T.by_chrom((r[1], int(r[4]), int(r[5])) for r in raw)
    all_stats = []
    for variant, config in applicable(species):
        root = T.BENCH / variant
        for feature in config["features"]:
            if feature not in data["features"]:
                continue
            rows = [row for row in table_rows(root / "tables" / f"{feature}.tsv") if row["species"] == species]
            methods = sampling_methods(root, feature, species)
            central = {row["name"]: row for row in table_rows(root / "parts" / f"{feature}.{species}.tsv")}
            groups = {method: [] for method in ("positive", "uniform", "matched")}
            histograms = {method: np.zeros(51, dtype=int) for method in groups}
            stats = {"variant": variant, "feature": feature, "species": species, "start_sites": has_starts,
                     "near_positive": 0, "near_negative": 0, "excluded_core": 0, "excluded_input": 0,
                     "label_errors": 0, "duplicate_coordinates": len(rows) - len({r["name"] for r in rows})}
            by_chrom = {}
            for row in rows:
                chrom, start, end = coordinates(row)
                by_chrom.setdefault(chrom, []).append((row, start, end))
            for chrom, entries in by_chrom.items():
                starts = np.array([entry[1] for entry in entries])
                ends = starts + T.TILE
                labs = T.labels(src, chrom)
                near = np.minimum(T.gap((src.tss or {}).get(chrom), starts, ends),
                                  T.gap((src.annot or {}).get(chrom), starts, ends)) <= T.DISTAL
                spans = T.merged(blocks.get(chrom, ()))
                stats["excluded_core"] += int((T.cover(spans, starts, ends) > 0).sum())
                stats["excluded_input"] += int((T.cover(spans, np.maximum(0, starts - 500),
                                                         np.minimum(src.genome.lengths[chrom], ends + 500)) > 0).sum())
                for i, (row, start, end) in enumerate(entries):
                    positive = row["label"] == feature
                    method = "positive" if positive else methods[row["name"]]
                    tile = start // T.TILE
                    pos, use = labs[TT.FEATURES[feature]]
                    stats["label_errors"] += int(not use[tile] or bool(pos[tile]) != positive)
                    stats["near_positive" if positive else "near_negative"] += int(near[i])
                    lo, hi = max(0, start - 500), min(src.genome.lengths[chrom], end + 500)
                    expected = src.genome.fetch(chrom, lo, hi)
                    core = row["sequence"][start - lo:end - lo]
                    if (end - start != 500 or row["sequence"] != expected or row["group"] != chrom
                            or core != central[row["name"]]["sequence"] or n_fraction(core) > 0.1):
                        raise ValueError(f"Invalid row: {variant} {species} {row['name']}")
                    groups[method].append(gc_fraction(core))
                    gc_bin = min(50, (core.count("G") + core.count("C")) * 50 // (500 - core.count("N")))
                    histograms[method][gc_bin] += 1
            for method, values in groups.items():
                stats[method] = len(values)
                stats[f"gc_{method}"] = float(np.mean(values)) if values else None
            stats["near_positive_share"] = stats["near_positive"] / stats["positive"] if stats["positive"] else None
            receipt = json.loads((root / "parts" / f"{species}.{data['kind']}.json").read_text())
            detail = receipt["features"][feature]
            stats["matched_requested"] = detail["matched_requested"]
            stats["short_bins"] = detail["short_bins"]
            short = {row["gc_bin"]: row for row in detail["short_bins"]}
            ideal = histograms["positive"] * (detail["matched_requested"] / stats["positive"])
            errors = [abs(histograms["matched"][i] - ideal[i]) for i in range(51) if i not in short]
            stats["matched_bin_max_error_nonshort"] = max(errors)
            for gc_bin, shortage in short.items():
                if histograms["matched"][gc_bin] != shortage["sampled"]:
                    raise ValueError(f"Short-bin receipt mismatch: {variant} {species} {gc_bin}")
            if (stats["matched_bin_max_error_nonshort"] > 1.000001
                    or stats["positive"] > config["positive_cap"]
                    or stats["matched"] + stats["uniform"] > config["negative_cap"]):
                raise ValueError(f"Sampling quotas failed: {stats}")
            if (stats["label_errors"] or stats["duplicate_coordinates"] or stats["near_positive"]
                    or stats["near_negative"] or (species != "budding_yeast" and stats["excluded_core"])):
                raise ValueError(f"Verification failed: {stats}")
            if stats["matched"] != detail["matched_sampled"] or stats["uniform"] != detail["uniform_sampled"]:
                raise ValueError(f"Sampling receipt mismatch: {stats}")
            all_stats.append(stats)
    src.genome.close()
    return all_stats


def verify(workers):
    baseline = T.BENCH / "train2c/tables"
    with ProcessPoolExecutor(max_workers=workers) as pool:
        stats = [row for result in pool.map(verify_species, list(source_paths())) for row in result]
    report = {"distal_rule": "minimum gap from the central 500 bp tile to reference or annotated starts > 1000 bp",
              "gc_rule": "(G+C)/(A+C+G+T) on the central 500 bp; bins floor(50*GC), with GC=1 in bin 50",
              "yeast_policy": "whole-genome lattice; training overlap allowed only for budding_yeast",
              "species": stats, "tables": []}
    for variant, config in VARIANTS.items():
        for feature in config["features"]:
            path = T.BENCH / variant / "tables" / f"{feature}.tsv"
            with open(baseline / f"{feature}.tsv") as handle:
                expected_header = next(handle)
            with open(path) as handle:
                if next(handle) != expected_header:
                    raise ValueError(f"Baseline header mismatch: {path}")
            labels, core_labels = {}, {}
            conflicts, core_conflicts = set(), set()
            species_seen = set()
            for row in table_rows(path):
                species_seen.add(row["species"])
                chrom, start, end = coordinates(row)
                del chrom
                offset = min(500, start)
                for sequence, found, collisions in ((row["sequence"], labels, conflicts),
                                                    (row["sequence"][offset:offset + end - start],
                                                     core_labels, core_conflicts)):
                    digest = hashlib.sha256(sequence.encode()).digest()
                    previous = found.setdefault(digest, row["label"])
                    if previous != row["label"]:
                        collisions.add(digest)
            if conflicts or core_conflicts:
                raise ValueError(f"Conflicting sequence labels: {variant}/{feature}: {len(conflicts)}, "
                                 f"central: {len(core_conflicts)}")
            if not {"mouse", "rat"}.issubset(species_seen):
                raise ValueError(f"Missing validation species: {variant}/{feature}")
            expected_species = {json.loads(p.read_text())["species"] for p in source_paths()
                                if feature in json.loads(p.read_text())["features"]}
            if variant == "train_r1v":
                expected_species &= VERTEBRATES
            if species_seen != expected_species:
                raise ValueError(f"Species mismatch: {variant}/{feature}")
            selected = [row for row in stats if row["variant"] == variant and row["feature"] == feature]
            total = {method: sum(row[method] for row in selected) for method in ("positive", "uniform", "matched")}
            for method in ("positive", "uniform", "matched"):
                total[f"gc_{method}"] = (sum(row[method] * (row[f"gc_{method}"] or 0) for row in selected)
                                         / total[method] if total[method] else None)
            total.update({"variant": variant, "feature": feature, "species": len(species_seen),
                          "conflicts": len(conflicts), "central_conflicts": len(core_conflicts),
                          "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
            report["tables"].append(total)
    output = T.BENCH / "train_r1_verification.json"
    output.write_text(json.dumps(report, indent=1))
    columns = [key for key in stats[0] if key != "short_bins"]
    with open(T.BENCH / "train_r1_verification.tsv", "w") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(stats)
    print(json.dumps(report["tables"], indent=1), flush=True)


def upload():
    from huggingface_hub import HfApi

    repo = os.environ["BRIDGE_BENCH_REPO"]
    api = HfApi()
    report = json.loads((T.BENCH / "train_r1_verification.json").read_text())
    receipts = []
    for table in report["tables"]:
        relative = f"{table['variant']}/tables/{table['feature']}.tsv"
        path = T.BENCH / relative
        if hashlib.sha256(path.read_bytes()).hexdigest() != table["sha256"]:
            raise ValueError(f"Table changed after verification: {relative}")
        message = f"Add {table['variant']} {table['feature']} table"
        result = api.upload_file(repo_id=repo, repo_type="dataset", path_or_fileobj=path,
                                 path_in_repo=relative, commit_message=message)
        info = api.get_paths_info(repo, [relative], repo_type="dataset", revision=result.oid)[0]
        if not info.lfs or info.lfs.sha256 != table["sha256"]:
            raise ValueError(f"Remote checksum mismatch: {relative}")
        receipts.append({"path": relative, "commit": result.oid, "sha256": table["sha256"]})
        print("UPLOADED", relative, result.oid, flush=True)
    (T.BENCH / "train_r1_upload.json").write_text(json.dumps(receipts, indent=1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("build", "verify", "upload"))
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--species", help="Comma-separated subset for building")
    args = parser.parse_args()
    species = set(args.species.split(",")) if args.species else None
    if args.workers < 1:
        parser.error("--workers must be positive")
    if species and args.action != "build":
        parser.error("--species is only supported for build; verification always checks complete tables")
    if args.action == "build":
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for completed in pool.map(build_species, list(source_paths(species))):
                print("BUILT", completed, flush=True)
        assemble()
    elif args.action == "verify":
        verify(args.workers)
    else:
        upload()


if __name__ == "__main__":
    main()
