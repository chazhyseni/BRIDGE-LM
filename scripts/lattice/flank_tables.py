"""The training tables of train_tiles.py with FLANK bp of genome on each side of every tile (fewer where a
chromosome ends): what the bundled fine-tuned detectors are trained on (ft2_job.py with TABLES and FLANK).
usage: flank_tables.py -> TABLES/FEATURE.tsv   env: FLANK (default 500), TABLES (default train2c/tables)"""

import csv
import os

import export_dataset as E
import tilelab as T

csv.field_size_limit(10**9)
FLANK = int(os.environ.get("FLANK", 500))
OUT = T.BENCH / os.environ.get("TABLES", "train2c/tables")
OUT.mkdir(parents=True, exist_ok=True)
rows = {f: list(csv.DictReader(open(T.BENCH / f"train2/tables/{f}.tsv"), delimiter="\t")) for f in E.FEATURES}
by = {}
for f, rs in rows.items():
    for i, r in enumerate(rs):
        by.setdefault((f, r["species"]), []).append(i)
done = 0
for species, _assembly, src, features in E.parts():
    for f in features:
        for i in by.get((f, species), ()):
            r = rows[f][i]
            chrom, span = r["name"].rsplit(":", 1)
            s, e = map(int, span.split("-"))
            a, b = max(0, s - FLANK), min(src.genome.lengths[chrom], e + FLANK)
            seq = src.genome.fetch(chrom, a, b)
            assert seq[s - a : e - a].upper() == r["sequence"].upper(), (species, r["name"])
            r["sequence"] = seq
            r["done"] = 1
            done += 1
    print(species, done, flush=True)
for f, rs in rows.items():
    assert all("done" in r for r in rs), f
    with open(OUT / f"{f}.tsv", "w") as h:
        h.write("sequence\tlabel\tgroup\tspecies\tname\n")
        for r in rs:
            h.write(f"{r['sequence']}\t{r['label']}\t{r['group']}\t{r['species']}\t{r['name']}\n")
print("CTXDONE")
