"""Spread of the combiner over random seeds: sequence models with predicted genes, transcription starts.
usage: lseeds.py [VARIANT] -> seed_spread.json (lowest and highest AP of five seeds per species; default seq+geo)"""

import json
import sys

import leval as L
import lstack

variant = sys.argv[1] if len(sys.argv) > 1 else "seq+geo"
out = {}
for sp in L.SPECIES:
    lat = L.Lattice(sp)
    aps = [L.Scored(lat, "tss", lstack.fit_apply("tss", variant, sp, seed)[0].astype(float)).ap() for seed in range(5)]
    out[sp] = [min(aps), max(aps)]
    print(f"{sp:14s} {min(aps):.3f} to {max(aps):.3f}", flush=True)
name = "seed_spread.json" if variant == "seq+geo" else f"seed_spread.{variant}.json"
json.dump(out, open(L.ROOT / name, "w"), indent=1)
