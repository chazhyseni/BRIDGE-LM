"""What the highest-scoring tiles hold, for every element and species: take as many tiles as the genome has labelled
ones, from the top of a method's ranking, and report the share of them that are labelled. The same share of the
labelled tiles is found, and a random ranking gives the share of labelled tiles among all tiles. Intervals are
from resampling blocks, as for AP (leval.py).
usage: ltop.py [SPECIES...] -> top_reading.json, table on stdout"""

import json
import sys

import leval as L
import lres
import numpy as np

TARGETS = ("tss", "open_distal", "enh_distal")
METHODS = (
    "fine-tuned, tile tables",
    "stack ft2+geo",
    "stack ft2+annot",
    "annotated start",
    "predicted gene start",
    "probe l13+borzoi",
    "G+C",
)


def top_share(y_sorted, ends, w=None):
    """Share of labelled tiles among the highest-scoring ones, taking as many as there are labelled tiles. Tiles
    with equal scores at the cut share the places left. Weights are block multiplicities of a resample."""
    w = np.ones(len(y_sorted)) if w is None else np.asarray(w, dtype=float)
    hits, taken = np.cumsum(w * y_sorted)[ends], np.cumsum(w)[ends]
    n = hits[-1]
    if n == 0:
        return float("nan")
    g = int(np.searchsorted(taken, n))  # the run of equal scores in which the cut falls
    hits0, taken0 = (hits[g - 1], taken[g - 1]) if g else (0.0, 0.0)
    return float((hits0 + (n - taken0) / (taken[g] - taken0) * (hits[g] - hits0)) / n)


if __name__ == "__main__":
    path = L.ROOT / "top_reading.json"
    res = json.load(open(path)) if sys.argv[1:] and path.exists() else {}
    for sp in sys.argv[1:] or L.SPECIES + L.SEALED + L.UNSEEN:
        lat = L.Lattice(sp)
        R = L.resamples(lat, 1000)
        res[sp] = {}
        for target in [t for t in TARGETS if t in lat.y and (lat.use[t] & lat.y[t]).any()]:
            scores = lres.methods(lat, target)
            for name in [m for m in METHODS if m in scores and len(scores[m]) == lat.n]:
                sc = L.Scored(lat, target, scores[name].astype(float))
                pos = np.searchsorted(sc.blocks, sc.bs)
                lo, hi = L.interval([top_share(sc.ys, sc.ends, c[pos]) for c in R])
                top = top_share(sc.ys, sc.ends)
                res[sp][f"{target}|{name}"] = {
                    "top": top,
                    "lo": lo,
                    "hi": hi,
                    "auroc": L.auroc(sc.ys, sc.ends),
                    "prevalence": sc.prevalence,
                    "npos": sc.npos,
                    "n": sc.n,
                }
                print(
                    f"{sp:14s} {target:11s} {name:24s} top {top:.3f} [{lo:.3f},{hi:.3f}]"
                    f"  random {sc.prevalence:.4f}  x{top / sc.prevalence:.0f}  n+ {sc.npos}",
                    flush=True,
                )
    json.dump(res, open(path, "w"), indent=1)
