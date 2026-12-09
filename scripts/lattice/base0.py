"""Model-free baselines on the lattice: G+C, CpG observed/expected, proximity to an annotated transcript start."""

import json
import sys
import time

import leval as L
import numpy as np

out = {}
for sp in sys.argv[1:] or L.SPECIES:
    t0 = time.time()
    lat = L.Lattice(sp)
    cpg_path = L.ROOT / sp / "cpg.npy"
    if not cpg_path.exists():
        np.save(cpg_path, L.cpg_oe(lat.sequences()))
    scores = {
        "G+C": lat.gc,
        "CpG o/e": np.load(cpg_path),
        "annotated start (T1, curated)": -lat.dist_annot.astype(float),
    }
    R = L.resamples(lat, 1000)
    out[sp] = {}
    for target in [t for t in L.TARGETS if (lat.use[t] & lat.y[t]).any()]:
        for name, s in scores.items():
            sc = L.Scored(lat, target, s)
            p = sc.point()
            lo, hi = L.interval(sc.boot(R))
            out[sp][f"{target}|{name}"] = {**p, "lo": lo, "hi": hi}
            print(
                f"{sp:14s} {target:12s} {name:30s} AP {p['ap']:.3f} [{lo:.3f},{hi:.3f}]  prev {p['prevalence']:.4f}"
                f"  n+ {p['npos']:5d}  recall@P0.5 {p['recall_p50']:.2f}  top1000 {p['top1000']:.2f}",
                flush=True,
            )
    print("  ", sp, round(time.time() - t0), "s", flush=True)
json.dump(out, open(L.ROOT / "results_base0.json", "w"), indent=1)
