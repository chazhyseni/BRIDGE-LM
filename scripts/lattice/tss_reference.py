"""Reference start sites from measured start clusters: one per annotated gene start, the way EPDnew is built.

For every annotated transcript start, the cluster of highest expression on the same strand whose dominant
position lies from 1,000 bp upstream to 100 bp downstream is kept, if its expression is at least 1 (TPM).
The rule uses the annotation and the clusters only; no model is involved.
usage: tss_reference.py DIR [DIR...]  (reads DIR/tss.bed, or DIR/tss_supported.bed if present, and
       DIR/annot_tss.bed; writes DIR/tss_ref.bed and DIR/tss_ref.json)
"""

import json
import sys
from pathlib import Path

import numpy as np
import tilelab

from bridge.genome import Genome

UP, DOWN, LOW = 1000, 100, 1.0
YR = {"CA", "TA", "CG", "TG"}
COMP = str.maketrans("ACGT", "TGCA")


def bed(path):
    return [x.split("\t") for x in path.read_text().splitlines() if x and not x.startswith(("#", "track"))]


def main(directory):
    d = Path(directory)
    chroms = set((d / "chroms.txt").read_text().split())
    clusters = {}
    for r in bed(tilelab.measured_starts(d)):
        if r[0] in chroms and float(r[4]) >= LOW:
            clusters.setdefault((r[0], r[5]), []).append((int(r[1]), float(r[4]), r[3]))
    index = {k: (np.array([x[0] for x in sorted(v)]), sorted(v)) for k, v in clusters.items()}
    chosen, genes, with_start = {}, 0, 0
    for r in bed(d / "annot_tss.bed"):
        if r[0] not in chroms:
            continue
        genes += 1
        pos, strand = int(r[1]), r[5]
        if (r[0], strand) not in index:
            continue
        lo, hi = (pos - UP, pos + DOWN) if strand == "+" else (pos - DOWN, pos + UP)
        p, rows = index[(r[0], strand)]
        a, b = np.searchsorted(p, lo), np.searchsorted(p, hi, side="right")
        if b > a:
            best = max(rows[a:b], key=lambda x: x[1])
            chosen[(r[0], best[0], strand)] = best
            with_start += 1
    g = Genome(d / "genome.fa")
    yr = 0
    with open(d / "tss_ref.bed", "w") as fh:
        for (c, p, strand), (_, tpm, name) in sorted(chosen.items()):
            fh.write(f"{c}\t{p}\t{p + 1}\t{name}\t{tpm:.4g}\t{strand}\n")
            pair = g.fetch(c, p - 1, p + 1) if strand == "+" else g.fetch(c, p, p + 2).translate(COMP)[::-1]
            yr += pair in YR
    rep = {
        "annotated_starts": genes,
        "annotated_starts_with_a_cluster": with_start,
        "reference_starts": len(chosen),
        "clusters_at_least_1_tpm": sum(len(v) for v in clusters.values()),
        "pyrimidine_purine_at_start": round(yr / max(len(chosen), 1), 4),
    }
    (d / "tss_ref.json").write_text(json.dumps(rep, indent=1))
    print(d.name, rep)


if __name__ == "__main__":
    for directory in sys.argv[1:]:
        main(directory)
