"""All available methods on the lattice: AP at native prevalence with block-bootstrap intervals, per species and target.
usage: lres.py [SPECIES...] -> results.json (env RESULTS names another file), table on stdout"""

import json
import os
import sys

import leval as L
import numpy as np

HUB = L.BENCH / "hub/lattice_out"
DETECTORS = os.environ.get("DETECTORS", "ft2c")  # as in lstack.py
FEATURE = {
    "tss": "promoter",
    "tss_all": "promoter",
    "open": "open_chromatin",
    "open_distal": "open_chromatin",
    "enh": "enhancer",
    "enh_distal": "enhancer",
    "enh_atlas": "enhancer",
}


def methods(lat, target):
    sp, f = lat.species, FEATURE[target]
    out = {"G+C": lat.gc, "CpG o/e": np.load(L.ROOT / sp / "cpg.npy"), "annotated start": -lat.dist_annot.astype(float)}
    for p in sorted((L.ROOT / sp).glob(f"probe_{f}.*.npy")):
        out["probe " + p.name.split(".", 1)[1][:-4]] = np.load(p)
    base = {"open_distal": "open", "enh_distal": "enh", "enh_atlas": "enh", "tss_all": "tss"}.get(target, target)
    for p in sorted((L.ROOT / sp).glob(f"lat_{base}.*.npy")):
        out["lattice-trained " + p.name.split(".", 1)[1][:-4]] = np.load(p)
    for p in sorted((L.ROOT / sp).glob(f"stack_{base}.*.npy")):
        out["stack " + p.name.split(".", 1)[1][:-4]] = np.load(p)
    g = L.ROOT / sp / "geo.npz"
    if g.exists():
        out["predicted gene start"] = -np.load(g)["X"][:, 0].astype(float)
    for g in sorted((L.ROOT / sp).glob("geo.*.npz")):  # gene models of another tool (genegeo.py with TOOL)
        out[f"predicted gene start, {g.name.split('.')[1]}"] = -np.load(g)["X"][:, 0].astype(float)
    p = HUB / sp / f"ft_{f}.npy"
    if p.exists():
        out["fine-tuned GENERator"] = np.load(p)
    p = HUB / sp / f"{DETECTORS}_{f}.npy"  # fine-tuned on the tile tables of train_tiles.py (ft2_job.py)
    if p.exists():
        out["fine-tuned, tile tables"] = np.load(p)
    return out


if __name__ == "__main__":
    path = L.ROOT / os.environ.get("RESULTS", "results.json")  # named species are merged into an existing file
    res = json.load(open(path)) if sys.argv[1:] and path.exists() else {}
    for sp in sys.argv[1:] or L.SPECIES:
        lat = L.Lattice(sp)
        R = L.resamples(lat, 1000)
        res[sp] = {}
        for target in [t for t in L.TARGETS + ("tss_all", "enh", "enh_distal", "enh_atlas") if t in lat.y]:
            if not (lat.use[target] & lat.y[target]).any():
                continue  # a target the species has no data for
            for name, s in methods(lat, target).items():
                if len(s) != lat.n:
                    print("length mismatch", sp, name)
                    continue
                sc = L.Scored(lat, target, s.astype(float))
                p = sc.point()
                lo, hi = L.interval(sc.boot(R))
                res[sp][f"{target}|{name}"] = {**p, "lo": lo, "hi": hi}
                print(
                    f"{sp:14s} {target:12s} {name:28s} AP {p['ap']:.3f} [{lo:.3f},{hi:.3f}]  prev {p['prevalence']:.4f}"
                    f" n+ {p['npos']:5d} recall@P.5 {p['recall_p50']:.2f} top1000 {p['top1000']:.2f}",
                    flush=True,
                )
    json.dump(res, open(path, "w"), indent=1)
