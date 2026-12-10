"""Tables of the labelled tiles, for reuse outside this repository (Parquet; needs pyarrow).

training/FEATURE.parquet        the tables the bundled detectors were trained on: 500 bp sequences, with coordinates
genome/FEATURE/SPECIES.parquet  every labelled tile of a training genome, by coordinate (no sequence): the pool the
                                training tables were drawn from, and the tiles of the test blocks, marked
tiles/SPECIES.parquet           the test lattices, with sequence, labels and descriptors
Coordinates are 0-based and half-open, on the assembly named in each row.
usage: export_dataset.py OUT [training] [genome] [tiles]
env: ATLAS_ROOT (per-context enhancer BED files of the species tabled with `layout`; default datasets/ea3)
"""

import csv
import json
import os
import sys
from pathlib import Path

import leval as L
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import tilelab as T

csv.field_size_limit(10**9)
FEATURES = {"promoter": "tss", "open_chromatin": "open", "enhancer": "enh"}
PARTS = L.BENCH / "train2/parts"
# assemblies of the species tabled from a source directory (docs/reference-detectors.md, Training data)
LAYOUT = {
    "pig": "Sscrofa11.1",
    "chicken": "GRCg6a",
    "eutrema": "Eutsalg1_0",
    "soybean": "Glycine_max_v2.0",
    "phaseolus": "PhaVulg1_0",
    "populus": "Pop_tri_v3",
    "kluyveromyces_lactis": "ASM251v1",
    "yarrowia_lipolytica": "ASM252v1",
    "saccharomyces_paradoxus": "ASM207905v1",
    "naumovozyma_castellii": "ASM23734v1",
    "schizosaccharomyces_japonicus": "SJ5",
}
ATLAS = {"pig": "ss", "chicken": "gg"}  # EnhancerAtlas species codes
WHOLE = {"budding_yeast"}  # test lattice is the whole genome, so no training tile lies outside it
TESTED = {  # assemblies of the test species laid out from a source directory (docs/results.md §1, §8)
    "cattle": "ARS-UCD1.2",
    "nematostella": "jaNemVect1.1",
    "candida": "ASM18296v3",
    "dimorphilus": "GCA_904063045.1",
    "oikopleura": "ASM20953v1",
    "klebsormidium": "ASM70883v1",
}
ROLE = {**dict.fromkeys(L.SPECIES, "leave-one-out"), **dict.fromkeys(L.SEALED, "independent test")}
ROLE.update(dict.fromkeys(L.UNSEEN, "nuclear genome absent from pre-training"))
ROLE.update(dict.fromkeys(L.EXTRA, "regions no input of Borzoi training overlaps"))


def write(path, columns):
    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table(columns), path, compression="zstd")
    print(path, len(next(iter(columns.values()))), flush=True)


def parts():
    """(species, kind, assembly, source) of every part of the training tables, as train_tiles.py built them."""
    for path in sorted(PARTS.glob("*.json")):
        d = json.loads(path.read_text())
        species, kind = d["species"], d["kind"]
        if kind == "layout":
            single = len(d["note"].get("open_samples", ())) == 1  # one sample: its peaks are the label
            src = T.layout(L.BENCH / "train2/src" / species, species, open_support=1 if single else 2)
            if species in ATLAS:
                T.add_atlas(src, Path(os.environ.get("ATLAS_ROOT", L.BENCH / "datasets/ea3")) / ATLAS[species])
            assembly = LAYOUT[species]
        else:
            src = {"reference": T.reference, "epd": T.epd_only, "grass": T.grass}[kind](species)
            assembly = d["note"]["assembly"]
        if species == "budding_yeast":
            src.exclude = {}  # tested on its whole genome, and trained on it for the other species (WHOLE below)
        yield species, assembly, src, d["features"]


def assemblies():
    found = {}
    for path in sorted(PARTS.glob("*.json")):
        d = json.loads(path.read_text())
        for f in d["features"]:
            found[(f, d["species"])] = LAYOUT[d["species"]] if d["kind"] == "layout" else d["note"]["assembly"]
    return found


def training(out):
    known = assemblies()
    for feature in FEATURES:
        rows = list(csv.DictReader(open(L.BENCH / f"train2/tables/{feature}.tsv"), delimiter="\t"))
        place = [r["name"].rsplit(":", 1) for r in rows]
        write(
            out / "training" / f"{feature}.parquet",
            {
                "sequence": [r["sequence"] for r in rows],
                "label": np.array([r["label"] != "background" for r in rows], dtype=np.int8),
                "species": [r["species"] for r in rows],
                "assembly": [known[(feature, r["species"])] for r in rows],
                "chrom": [c for c, _ in place],
                "start": np.array([int(p.split("-")[0]) for _, p in place], dtype=np.int64),
                "end": np.array([int(p.split("-")[1]) for _, p in place], dtype=np.int64),
            },
        )


def genome(out):
    report = {}
    for species, assembly, src, features in parts():
        if all((out / "genome" / f / f"{species}.parquet").exists() for f in features):
            continue
        cols = {f: {k: [] for k in ("chrom", "start", "label", "distal", "test_block")} for f in features}
        for chrom in src.chroms:
            lab = T.labels(src, chrom)
            for feature in features:
                pos, use = lab[FEATURES[feature]]
                keep = use & lab["distal"] if feature == "enhancer" else use  # enhancer candidates are distal tiles
                rows = np.flatnonzero(keep)
                c = cols[feature]
                c["chrom"].append(np.full(len(rows), chrom))
                c["start"].append(lab["start"][rows])
                c["label"].append(pos[rows].astype(np.int8))
                c["distal"].append(lab["distal"][rows])
                c["test_block"].append(~lab["free"][rows])
        for feature, c in cols.items():
            c = {k: np.concatenate(v) for k, v in c.items()}
            free = ~c["test_block"]  # the tiles the training table could be drawn from
            if species in WHOLE:
                c["test_block"] = np.ones(len(free), dtype=bool)  # every tile is a test tile
            found = (int((c["label"][free] == 1).sum()), int((c["label"][free] == 0).sum()))
            expected = (features[feature]["positive_tiles"], features[feature]["negative_tiles"])
            report[f"{feature}.{species}"] = {
                "tiles": len(c["start"]),
                "outside_test_blocks": found,
                "match": found == expected,
            }
            if found != expected:  # not the pool the training table was drawn from: leave it out
                print("MISMATCH", feature, species, found, expected, flush=True)
                continue
            write(
                out / "genome" / feature / f"{species}.parquet",
                {
                    "species": pa.array([species] * len(c["start"])).dictionary_encode(),
                    "assembly": pa.array([assembly] * len(c["start"])).dictionary_encode(),
                    "chrom": pa.array(c["chrom"]).dictionary_encode(),
                    "start": c["start"],
                    "end": c["start"] + T.TILE,
                    "label": c["label"],
                    "distal": c["distal"],
                    "test_block": c["test_block"],
                },
            )
    (out / "genome" / "summary.json").write_text(json.dumps(report, indent=1))


def tiles(out):
    for species in L.SPECIES + L.SEALED + L.UNSEEN + list(L.EXTRA):
        lat = L.Lattice(species)
        rows = list(csv.DictReader(open(L.ROOT / species / "tiles.tsv"), delimiter="\t"))
        report = json.loads((L.ROOT / species / "report.json").read_text())

        def state(target, scored=None):  # 1 positive, 0 negative, null: not scored for this target
            if target not in lat.y:
                return pa.nulls(lat.n, pa.int8())
            return pa.array(lat.y[target].astype(np.int8), mask=~lat.use[scored or target])

        write(
            out / "tiles" / f"{species}.parquet",
            {
                "species": pa.array([L.EXTRA.get(species, species)] * lat.n).dictionary_encode(),
                "assembly": pa.array([report.get("assembly") or TESTED[species]] * lat.n).dictionary_encode(),
                "role": pa.array([ROLE[species]] * lat.n).dictionary_encode(),
                "block": lat.block.astype(np.int32),
                "chrom": pa.array([r["chrom"] for r in rows]).dictionary_encode(),
                "start": np.array([int(r["start"]) for r in rows], dtype=np.int64),
                "end": np.array([int(r["end"]) for r in rows], dtype=np.int64),
                "sequence": lat.sequences(),
                "start_site": state("tss"),
                "accessible": state("open"),
                "enhancer_candidate": state("enh", "enh_distal"),  # scored on distal tiles only
                "distal": lat.distal,
                "unknown_base_fraction": np.array([float(r["n_frac"]) for r in rows], dtype=np.float32),
                "gc": lat.gc.astype(np.float32),
                "soft_masked_fraction": lat.masked.astype(np.float32),
                "distance_to_reference_start": np.minimum(lat.dist_epd, 10**9).astype(np.int64),
                "distance_to_annotated_start": np.minimum(lat.dist_annot, 10**9).astype(np.int64),
            },
        )


if __name__ == "__main__":
    out = Path(sys.argv[1])
    for step in sys.argv[2:] or ("training", "genome", "tiles"):
        {"training": training, "genome": genome, "tiles": tiles}[step](out)
