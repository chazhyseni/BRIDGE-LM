"""The comparisons the protocol asks for (docs/protocol.md): each combination against the best single input of its tier,
the best single input being the one with the highest mean AP over the development species.
usage: lpairs.py -> compare.json, table on stdout"""

import json

import lcompare
import leval as L
import lres
import numpy as np

FIRST = ["fine-tuned GENERator", "probe l13", "probe borzoi", "probe l13+borzoi", "probe kmer", "G+C", "CpG o/e"]
NEW = "fine-tuned, tile tables"  # detectors of ft2_job.py
SINGLE_T0 = [*FIRST, NEW]


def mean_ap(target, name, species):
    v = []
    for sp in species:
        lat = L.Lattice(sp)
        m = lres.methods(lat, target)
        if name not in m:
            return float("nan")
        v.append(L.Scored(lat, target, m[name].astype(float)).ap())
    return float(np.mean(v))


out = {}
for target in ("tss", "open_distal", "enh_distal"):
    species = [
        s for s in L.SPECIES if target in L.Lattice(s).y and not (target == "enh_distal" and s == "budding_yeast")
    ]
    aps = {n: mean_ap(target, n, species) for n in SINGLE_T0}
    best0 = max((n for n in aps if aps[n] == aps[n]), key=aps.get)
    print(
        f"\n== {target}: mean AP of single sequence inputs over {len(species)} species: "
        + ", ".join(f"{n} {v:.3f}" for n, v in aps.items())
        + f" -> best: {best0}"
    )
    best1 = best0 if aps[best0] >= mean_ap(target, "predicted gene start", species) else "predicted gene start"
    pairs = [
        ("stack seq", best0),
        ("stack seq-noborzoi", "fine-tuned GENERator"),
        ("stack seq-noborzoi", "probe l13"),
        ("stack seq", "stack seq-noborzoi"),
        ("stack seq+geo", best1),
        ("stack seq+geo", "stack seq"),
        ("stack seq+geo", "stack geo"),
        ("stack seq+geo", "predicted gene start"),
        ("stack seq+annot", "annotated start"),
        ("stack seq+annot", "stack annot"),
        ("stack seq+annot", "stack seq+geo"),
        ("probe l13", "fine-tuned GENERator"),
        ("lattice-trained l13", "probe l13"),
        ("lattice-trained l13", "fine-tuned GENERator"),
        ("lattice-trained l13+borzoi", "lattice-trained l13"),
        ("lattice-trained l13+borzoi", "probe l13+borzoi"),
        ("stack seq", "lattice-trained l13+borzoi"),
        ("stack seq+geo", "lattice-trained l13+borzoi"),
        ("stack seq-noborzoi", "lattice-trained l13"),
        ("stack seq+geo", best0),
        # the detectors fine-tuned on the tile tables, alone and as inputs of the combiner
        (NEW, "fine-tuned GENERator"),
        (NEW, "probe l13"),
        (NEW, "probe l13+borzoi"),
        (NEW, "lattice-trained l13"),
        (NEW, "lattice-trained l13+borzoi"),
        ("stack seq2", "stack seq"),
        ("stack seq2-noborzoi", "stack seq-noborzoi"),
        ("stack seq2+geo", "stack seq+geo"),
        ("stack seq2+annot", "stack seq+annot"),
        ("stack seq2", best0),
        ("stack seq2", NEW),
        ("stack seq2-noborzoi", NEW),
        ("stack seq2+geo", best0),
        ("stack seq2+geo", best1),
        ("stack seq2+geo", NEW),
        ("stack seq2+geo", "predicted gene start"),
        ("stack seq2+geo", "stack geo"),
        ("stack seq2+geo", "stack seq2"),
        ("stack seq2+annot", "annotated start"),
        ("stack seq2+annot", "stack annot"),
        ("stack ft2", NEW),
        ("stack ft2", "stack seq2"),
        ("stack ft2+geo", "stack seq2+geo"),
        ("stack ft2+geo", "stack ft2"),
        ("stack ft2+geo", NEW),
        ("stack ft2+geo", best1),
        ("stack ft2+geo", "predicted gene start"),
        ("stack ft2+geo", "stack geo"),
        ("stack ft2+annot", "stack seq2+annot"),
        ("stack ft2+annot", "stack annot"),
        ("stack ft2+annot", "annotated start"),
        ("stack ft2+annot", NEW),
        (NEW, "G+C"),
        ("lattice-trained l13+borzoi", NEW),
    ]
    pairs = list(dict.fromkeys(pairs))
    out[target] = {"single_mean_ap": aps, "best_single_T0": best0, "best_single_T1_predicted": best1, "pairs": {}}
    for a, b in pairs:
        print(f"{target} | {a} minus {b}")
        r = lcompare.compare(target, a, b, species)
        if r:
            out[target]["pairs"][f"{a} | {b}"] = r
json.dump(out, open(L.ROOT / "compare.json", "w"), indent=1)
