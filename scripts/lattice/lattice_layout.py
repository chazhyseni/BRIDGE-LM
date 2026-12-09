"""Test lattice for a species given as a source directory (tilelab.layout): the sealed species of the protocol.

Same blocks, tiles and columns as lattice_build.py. Start sites are the reference starts of tss_reference.py;
a tile that holds a measured start cluster which is not a reference start is left out (`out`), and the column
`tss_all` labels tiles by every measured start with expression of at least 1.
usage: lattice_layout.py SPECIES DIR [whole]   (`whole`: tile every chromosome, for genomes too small for blocks)
       OPEN_SUPPORT=1 when the only accessible-chromatin file is already the consensus of replicates
       -> lattice/SPECIES/{tiles.tsv,blocks.tsv,blocks.fa.gz,report.json}
"""

import gzip
import json
import os
import sys
import zlib
from pathlib import Path

import numpy as np
import tilelab as T

BLOCK, FLANK, SEED = 1_000_000, 200_000, 20261208
species, directory = sys.argv[1], Path(sys.argv[2])
whole = len(sys.argv) > 3 and sys.argv[3] == "whole"
OUT = T.ROOT / species
OUT.mkdir(parents=True, exist_ok=True)
src = T.layout(directory, species, open_support=int(os.environ.get("OPEN_SUPPORT", 2)))
g, chroms = src.genome, src.chroms
size = sum(g.lengths[c] for c in chroms)


def bed(path):
    return [x.split("\t") for x in path.read_text().splitlines() if x and not x.startswith(("#", "track"))]


measured = T.point_index(
    ((r[0], int(r[1])) for r in bed(T.measured_starts(directory)) if float(r[4]) >= 1), set(chroms)
)
rng = np.random.default_rng([SEED, zlib.crc32(species.encode())])
if whole:
    blocks, flank = [(c, 0, g.lengths[c] // T.TILE * T.TILE) for c in chroms], 0
else:
    n_blocks, flank, blocks, tries = (45 if size > 500e6 else 20), FLANK, [], 0
    usable = [c for c in chroms if g.lengths[c] >= BLOCK]
    w = np.array([g.lengths[c] - BLOCK + 1 for c in usable], dtype=float)
    while len(blocks) < n_blocks:
        tries += 1
        assert tries < 100000
        c = usable[rng.choice(len(usable), p=w / w.sum())]
        s = int(rng.integers(0, g.lengths[c] - BLOCK + 1)) // T.TILE * T.TILE
        if any(c == c2 and s < e2 + 2 * FLANK and s + BLOCK > s2 - 2 * FLANK for c2, s2, e2 in blocks):
            continue  # padded blocks stay disjoint
        if g.fetch(c, s, s + BLOCK).upper().count("N") > BLOCK // 2:
            continue
        blocks.append((c, s, s + BLOCK))
    blocks.sort()
cache, rows = {}, []
with open(OUT / "blocks.tsv", "w") as bt, gzip.open(OUT / "blocks.fa.gz", "wt", compresslevel=4) as fa:
    bt.write("block\tchrom\tstart\tend\tpad_start\tpad_end\n")
    for k, (c, s, e) in enumerate(blocks):
        ps, pe = max(0, s - flank), min(g.lengths[c], e + flank)
        seq = str(g._fasta[c][ps:pe])  # raw: lower case marks repeats
        bt.write(f"{k}\t{c}\t{s}\t{e}\t{ps}\t{pe}\n")
        fa.write(f">{species}.b{k} {c}:{ps}-{pe} block {s}-{e}\n{seq}\n")
        core = np.frombuffer(seq[s - ps : e - ps].encode(), dtype=np.uint8).reshape(-1, T.TILE)
        up = core & 0xDF
        n = (up == ord("N")).mean(1)
        gc = ((up == ord("G")) | (up == ord("C"))).sum(1) / np.maximum((up != ord("N")).sum(1), 1)
        masked = (core >= ord("a")).mean(1)
        if c not in cache:
            lab = T.labels(src, c)
            ts = lab["start"]
            per = [T.merged(x.get(c, ())) for x in src.open or []]
            lab["open_bp"] = T.cover(T.at_least(per, src.open_support), ts, ts + T.TILE)
            lab["d_ref"] = T.gap(src.tss.get(c), ts, ts + T.TILE)
            lab["d_all"] = T.gap(measured.get(c), ts, ts + T.TILE)
            lab["d_ann"] = T.gap((src.annot or {}).get(c), ts, ts + T.TILE)
            cache[c] = lab
        lab = cache[c]
        for j, i in enumerate(range(s // T.TILE, e // T.TILE)):
            d_ref, d_all = int(lab["d_ref"][i]), int(lab["d_all"][i])
            tss = "pos" if d_ref == 0 else "near" if d_ref <= T.NEAR else "out" if d_all == 0 else "neg"
            tss_all = "pos" if d_all == 0 else "near" if d_all <= T.NEAR else "neg"
            # a species without accessibility data: every tile is left out of that target
            op = "out" if "open" not in lab else "pos" if lab["open"][0][i] else "neg" if lab["open"][1][i] else "out"
            rows.append(
                (species, k, c, i * T.TILE, (i + 1) * T.TILE, round(float(n[j]), 3), round(float(gc[j]), 3))
                + (round(float(masked[j]), 3), tss, op, int(lab["open_bp"][i]), min(d_ref, 10**9))
                + (min(int(lab["d_ann"][i]), 10**9), tss_all)
            )
with open(OUT / "tiles.tsv", "w") as fh:
    fh.write(
        "species\tblock\tchrom\tstart\tend\tn_frac\tgc\tmasked\ttss\topen\topen_bp\tdist_epd\tdist_annot\ttss_all\n"
    )
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
ok = np.array([r[5] <= 0.1 for r in rows])
col = {name: np.array([r[i] for r in rows]) for name, i in (("tss", 8), ("open", 9), ("tss_all", 13))}
distal = np.array([min(r[11], r[12]) > T.DISTAL for r in rows])
rep = {
    "species": species,
    "source": str(directory),
    "genome_bp": size,
    "blocks": len(blocks),
    "whole_chromosomes": whole,
    "tiles": len(rows),
    "tiles_scored": int(ok.sum()),
    "reference_starts": sum(len(v) for v in src.tss.values()),
    "measured_starts_expression_ge_1": sum(len(v) for v in measured.values()),
    "open_samples": src.note.get("open_samples"),
    "tss": {k: int((ok & (col["tss"] == k)).sum()) for k in ("pos", "near", "out", "neg")},
    "tss_all": {k: int((ok & (col["tss_all"] == k)).sum()) for k in ("pos", "near", "neg")},
    "open": {k: int((ok & (col["open"] == k)).sum()) for k in ("pos", "out", "neg")},
    "open_distal": {"pos": int((ok & distal & (col["open"] == "pos")).sum()), "tiles": int((ok & distal).sum())},
}
(OUT / "report.json").write_text(json.dumps(rep, indent=1))
print(json.dumps(rep))
