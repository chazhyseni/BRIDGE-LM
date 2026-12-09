"""The comparisons made on the sealed species (docs/protocol.md §9). The list was fixed on the development
species before any sealed species was scored: the combination tested for each target, the single input it has to
beat, and the other inputs reported beside them.
usage: lsealed.py -> compare_sealed.json;  lsealed.py unseen -> compare_unseen.json (the species of leval.UNSEEN)"""

import json
import sys

import lcompare
import leval as L

NEW = "fine-tuned, tile tables"  # the shipped detectors
STARTS = [
    ("stack ft2+geo", NEW),  # primary: detectors and predicted gene models against the best single input
    ("stack ft2+geo", "predicted gene start"),
    ("stack ft2+geo", "stack geo"),
    ("stack ft2+annot", "annotated start"),  # the same with an existing annotation in place of predicted genes
    ("stack ft2+annot", "stack annot"),
    ("stack ft2+annot", NEW),
    ("stack seq2+geo", "stack ft2+geo"),  # what frozen probes and the track model would add
    (NEW, "probe l13"),
    (NEW, "probe l13+borzoi"),
    (NEW, "predicted gene start"),
]
PAIRS = {
    "tss": STARTS,
    "tss_all": STARTS,
    "open_distal": [
        (NEW, "probe l13"),
        (NEW, "probe l13+borzoi"),
        (NEW, "G+C"),
        ("stack ft2+geo", NEW),
        ("stack seq2", NEW),
    ],
    "enh_distal": [
        ("stack ft2+geo", NEW),  # primary for enhancer candidates
        (NEW, "lattice-trained l13"),
        (NEW, "probe l13+borzoi"),
        ("lattice-trained l13+borzoi", NEW),
        ("stack seq2+geo", "stack ft2+geo"),
    ],
}
unseen = sys.argv[1:] == ["unseen"]
out = {}
for target, pairs in PAIRS.items():
    out[target] = {}
    for a, b in pairs:
        print(f"\n{target} | {a} minus {b}")
        r = lcompare.compare(target, a, b, L.UNSEEN if unseen else L.SEALED)
        if r:
            out[target][f"{a} | {b}"] = r
json.dump(out, open(L.ROOT / ("compare_unseen.json" if unseen else "compare_sealed.json"), "w"), indent=1)
