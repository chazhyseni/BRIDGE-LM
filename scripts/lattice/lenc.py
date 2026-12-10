"""Frozen probes on Evo 2 and AlphaGenome against the other inputs, on the tiles both were run on.

Evo 2 was run on the tiles of the first blocks in chromosome-name order (lattice_job.py SPECIES:BLOCKS with
FIRST=1), which is a subset but not a random one; every method in a
comparison is restricted to the tiles that all of its members have a score for, so differences are paired.
usage: lenc.py -> lattice/enc_compare.json   (after lprobe.py evo2, alphagenome, l13+evo2, l13+alphagenome)"""

import json

import leval as L
import lres
import numpy as np

NEW = "fine-tuned, tile tables"  # the bundled detectors
TARGETS = ("tss", "open_distal", "enh_distal")
METHODS = ("probe l13", "probe evo2", "probe borzoi", "probe alphagenome", "probe l13+borzoi", NEW)
METHODS += ("probe l13+alphagenome", "probe l13+evo2")
PAIRS = [
    ("probe evo2", "probe l13"),
    ("probe l13+evo2", "probe l13"),
    ("probe evo2", NEW),
    ("probe alphagenome", "probe borzoi"),
    ("probe l13+alphagenome", "probe l13+borzoi"),
    ("probe l13+alphagenome", NEW),
    ("probe alphagenome", NEW),
]


def restricted(lat, target, every, names):
    """Scores of the named methods on the tiles where all of them have one."""
    both = np.all([np.isfinite(every[n].astype(float)) for n in names], axis=0)
    return [L.Scored(lat, target, np.where(both, every[n].astype(float), np.nan)) for n in names]


if __name__ == "__main__":
    out, boots = {}, {}
    for sp in L.SPECIES + L.SEALED:
        lat = L.Lattice(sp)
        R = L.resamples(lat, 1000)
        out[sp] = {}
        for target in [t for t in TARGETS if t in lat.y and lat.y[t][lat.use[t]].sum() >= 20]:
            every = lres.methods(lat, target)
            names = [m for m in METHODS if m in every]
            # single methods: on the tiles Evo 2 was run on, so that the numbers of one row are comparable
            common = restricted(lat, target, every, names)
            row = {}
            for name, sc in zip(names, common):
                lo, hi = L.interval(sc.boot(R))
                row[name] = {"ap": sc.ap(), "lo": lo, "hi": hi, "npos": sc.npos, "n": sc.n}
            out[sp][target] = row
            print(
                f"{sp:14s} {target:12s} n+ {common[0].npos:5d} of {common[0].n:6d}  "
                + "  ".join(f"{n.replace('probe ', '')} {row[n]['ap']:.3f}" for n in names)
            )
            for a, b in PAIRS:
                if a not in every or b not in every:
                    continue
                sa, sb = restricted(lat, target, every, [a, b])
                d = sa.boot(R) - sb.boot(R)
                lo, hi = L.interval(d)
                out[sp][f"{target}|{a} | {b}"] = {"d": sa.ap() - sb.ap(), "lo": lo, "hi": hi, "npos": sa.npos}
                boots.setdefault((target, a, b), {})[sp] = (sa.ap() - sb.ap(), d)
    groups = [("leave-one-out", L.SPECIES), ("independent", L.SEALED)]
    # the track models were trained on human and mouse assays: the mean without those two species
    groups.append(("leave-one-out, not human or mouse", [sp for sp in L.SPECIES if sp not in ("human", "mouse")]))
    for group, species in groups:
        out[group] = {}
        for (target, a, b), per in boots.items():
            mine = [per[sp] for sp in species if sp in per and not (target == "enh_distal" and sp == "budding_yeast")]
            if not mine:
                continue
            mean = float(np.mean([m[0] for m in mine]))
            lo, hi = L.interval(np.mean([m[1] for m in mine], axis=0))
            out[group][f"{target}|{a} | {b}"] = {"mean": mean, "lo": lo, "hi": hi, "species": len(mine)}
            print(f"{group:34s} {target:12s} {a} - {b}: {mean:+.3f} [{lo:+.3f},{hi:+.3f}] ({len(mine)} species)")
    json.dump(out, open(L.ROOT / "enc_compare.json", "w"), indent=1)
