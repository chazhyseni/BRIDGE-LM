"""Spread of the combiner over random seeds: sequence models with predicted genes, transcription starts.
usage: lseeds.py -> seed_spread.json (lowest and highest AP of five seeds per species)"""

import json

import leval as L
import lstack

out = {}
for sp in L.SPECIES:
    lat = L.Lattice(sp)
    aps = [
        L.Scored(lat, "tss", lstack.fit_apply("tss", "seq+geo", sp, seed)[0].astype(float)).ap() for seed in range(5)
    ]
    out[sp] = [min(aps), max(aps)]
    print(f"{sp:14s} {min(aps):.3f} to {max(aps):.3f}", flush=True)
json.dump(out, open(L.ROOT / "seed_spread.json", "w"), indent=1)
