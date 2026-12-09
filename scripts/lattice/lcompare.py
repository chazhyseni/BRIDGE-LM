"""Paired differences between methods on the lattice: per species and as the mean over species (blocks resampled
within each species, the same resample for both methods).
usage: lcompare.py TARGET "METHOD A" "METHOD B" [SPECIES...]   (difference = A - B)"""

import sys

import leval as L
import lres
import numpy as np


def compare(target, a, b, species=None, n=1000, verbose=True):
    diffs, boots = [], []
    for sp in species or L.SPECIES:
        lat = L.Lattice(sp)
        if target not in lat.y or not (lat.use[target] & lat.y[target]).any():  # no data for this target
            continue
        m = lres.methods(lat, target)
        if a not in m or b not in m:
            continue
        R = L.resamples(lat, n)
        sa, sb = L.Scored(lat, target, m[a].astype(float)), L.Scored(lat, target, m[b].astype(float))
        d = sa.boot(R) - sb.boot(R)
        lo, hi = L.interval(d)
        diffs.append((sp, sa.ap(), sb.ap(), lo, hi, sa.prevalence))
        boots.append(d)
        if verbose:
            print(
                f"  {sp:14s} {a} {sa.ap():.3f}  {b} {sb.ap():.3f}  difference {sa.ap() - sb.ap():+.3f}"
                f" [{lo:+.3f},{hi:+.3f}]  random {sa.prevalence:.3f}"
            )
    if not diffs:
        return None
    mean = float(np.mean([d[1] - d[2] for d in diffs]))
    lo, hi = L.interval(np.mean(boots, axis=0))
    if verbose:
        print(f"  mean over {len(diffs)} species: {mean:+.3f} [{lo:+.3f},{hi:+.3f}]")
    return {
        "species": {d[0]: {"a": d[1], "b": d[2], "lo": d[3], "hi": d[4], "random": d[5]} for d in diffs},
        "mean": mean,
        "lo": lo,
        "hi": hi,
    }


if __name__ == "__main__":
    print(sys.argv[1], "|", sys.argv[2], "minus", sys.argv[3])
    compare(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:] or None)
