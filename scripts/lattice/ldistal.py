"""How to read the detector's scores for distal elements: beside AP, the chance that a labelled tile outscores an
unlabelled one, what the highest-scoring tiles are, and how often a candidate enhancer is found by the number of
contexts (tissues, cell types, stages) that record it.
usage: ldistal.py [SPECIES...] -> distal_reading.json, tables on stdout   env: DETECTORS (default ft2c)"""

import json
import os
import sys

import leval as L
import numpy as np

HUB = L.BENCH / "hub/lattice_out"
DETECTORS = os.environ.get("DETECTORS", "ft2c")
TARGETS = {"open_distal": "open_chromatin", "enh_distal": "enhancer"}
BINS = ((2, 2), (3, 4), (5, 10**6))  # contexts that record a candidate
MIN = 20  # tiles below which a share is not reported


def top(lat, target, score):
    """For each tile, its share in the highest-scoring tiles of a target, taking as many as there are labelled
    ones. Tiles that tie at the cut share the places left, so the order of tied tiles does not matter."""
    u = np.flatnonzero(lat.use[target] & np.isfinite(score))
    n, s = int(lat.y[target][u].sum()), score[u]
    share = np.zeros(len(score))
    if n:
        cut = np.sort(s)[-n]
        above, tied = s > cut, s == cut
        share[u[above]] = 1.0
        share[u[tied]] = (n - above.sum()) / tied.sum()
    return share, n


def reading(lat, target, score):
    share, n = top(lat, target, score)
    y = lat.y[target]
    other = y.copy()  # labelled as any kind of element by a reference of the species
    for k in ("tss", "open", "enh"):
        if k in lat.y:
            other |= lat.y[k]
    out = L.Scored(lat, target, score).point()
    out.update(top_labelled=float(share[y].sum() / n), top_any=float(share[other].sum() / n))
    out["references"] = sorted(k for k in ("tss", "open", "enh") if k in lat.y)
    return out


def by_contexts(lat, score, n_ctx):
    """Share of candidates among the highest-scoring tiles, by the number of atlas contexts that record them."""
    share, _ = top(lat, "enh_distal", score)
    pos = lat.use["enh_distal"] & lat.y["enh_distal"]
    rows = []
    for lo, hi in BINS:
        m = pos & (n_ctx >= lo) & (n_ctx <= hi)
        if m.sum() >= MIN:
            rows.append(
                {"contexts": [lo, int(min(hi, n_ctx.max()))], "n": int(m.sum()), "found": float(share[m].mean())}
            )
    return rows


if __name__ == "__main__":
    res = {}
    for sp in sys.argv[1:] or L.SPECIES + L.SEALED + L.UNSEEN:
        lat = L.Lattice(sp)
        for target, feature in TARGETS.items():
            p = HUB / sp / f"{DETECTORS}_{feature}.npy"
            if target not in lat.y or not p.exists() or (lat.y[target] & lat.use[target]).sum() < MIN:
                continue
            score = np.load(p).astype(float)
            r = res[f"{sp}|{target}"] = reading(lat, target, score)
            line = f"{sp:14s} {target:11s} random {r['prevalence']:.3f} AP {r['ap']:.2f} AUROC {r['auroc']:.2f}"
            line += f" top {r['npos']:5d}: labelled {r['top_labelled']:.2f}, any reference {r['top_any']:.2f}"
            if target == "enh_distal" and "enh_atlas" not in lat.y:  # labels counted in atlas contexts
                r["by_contexts"] = by_contexts(lat, score, np.load(L.ROOT / sp / "enh.npz")["n_ctx"])
                line += " | found: " + ", ".join(
                    f"{b['contexts'][0]}-{b['contexts'][1]} ctx {b['found']:.2f} (n {b['n']})" for b in r["by_contexts"]
                )
            print(line, flush=True)
    json.dump(res, open(L.ROOT / "distal_reading.json", "w"), indent=1)
