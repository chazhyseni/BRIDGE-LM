"""Detectors trained with one change of recipe or training table, against a baseline on the same tiles.

Each detector is a fold of ft2_job.py that left the scored species out; its scores are read from the Hub
(lattice_out/SPECIES/TAG_FEATURE.npy). The first TAG is the baseline. For each species: AP with its block
interval, the share of labelled tiles among the top-ranked ones (ltop.py), the rank correlation of the score with
G+C content among the unlabelled tiles, and the difference in AP from the baseline on the same block resamples.
usage: lablate.py FEATURE TAG TAG...   env: BRIDGE_BENCH_REPO, SPECIES (comma list, default rat,cattle)
"""

import os
import sys

import leval as L
import ltop
import numpy as np
from huggingface_hub import hf_hub_download
from scipy.stats import spearmanr

TARGET = {"open_chromatin": "open_distal", "enhancer": "enh_distal"}


def scores(species, tag, feature):
    path = f"lattice_out/{species}/{tag}_{feature}.npy"
    try:
        return np.load(hf_hub_download(os.environ["BRIDGE_BENCH_REPO"], path, repo_type="dataset")).astype(float)
    except Exception as error:  # a fold that did not score this species
        print(f"{species:13s} {tag:12s} no scores ({type(error).__name__})")
        return None


if __name__ == "__main__":
    feature, tags = sys.argv[1], sys.argv[2:]
    target = TARGET[feature]
    for species in os.environ.get("SPECIES", "rat,cattle").split(","):
        lat = L.Lattice(species)
        if target not in lat.y or not (lat.use[target] & lat.y[target]).any():
            continue
        resamples, base = L.resamples(lat, 1000), None
        for tag in tags:
            s = scores(species, tag, feature)
            if s is None:
                continue
            sc = L.Scored(lat, target, s)
            boot = sc.boot(resamples)
            lo, hi = L.interval(boot)
            top = ltop.top_share(sc.ys, sc.ends)
            unlabelled = lat.use[target] & ~lat.y[target] & np.isfinite(s)
            with_gc = spearmanr(s[unlabelled], lat.gc[unlabelled]).statistic
            line = f"{species:13s} {tag:12s} AP {sc.ap():.3f} [{lo:.3f},{hi:.3f}] top {top:.3f} G+C {with_gc:.2f}"
            if base is None:
                base = boot
            else:
                lo, hi = L.interval(boot - base)
                line += f" | change {np.mean(boot - base):+.3f} [{lo:+.3f},{hi:+.3f}]"
            print(line, flush=True)
