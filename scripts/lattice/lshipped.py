"""The bundled detector files, scored on the genome tiles by shipped_job.py, beside the tile evaluation's methods.

shipped_job.py runs each bundled detector through the package's scan path (500 bp windows at the tile positions,
context from the whole chromosome, default precision) and stores one score per tile on the Hub
(lattice_out/SPECIES/shipped_DETECTOR.npy). For each stored array: AP with its block interval, the share of labelled
tiles among the top-ranked ones, and the difference in AP from each comparison method on the tiles both scored.
The comparison methods are the tile evaluation's stored scores ("fine-tuned, tile tables" is the evaluation job's
scoring of the same weights as the bundled fine-tuned detector). Where two bundled detectors of one feature were
both scored by shipped_job.py, their difference is given as well: that is the comparison of two shipped files.
usage: lshipped.py [SPECIES...]   env: BRIDGE_BENCH_REPO
"""

import os
import sys

import leval as L
import lres
import ltop
import numpy as np
from huggingface_hub import HfApi, hf_hub_download
from scipy.stats import spearmanr

TARGETS = {"open_chromatin": ["open_distal", "open"], "enhancer": ["enh_distal"], "promoter": ["tss"]}
BESIDE = ["fine-tuned, tile tables", "probe l13+borzoi", "probe borzoi", "G+C"]

if __name__ == "__main__":
    repo = os.environ["BRIDGE_BENCH_REPO"]
    stored = [f for f in HfApi().list_repo_files(repo, repo_type="dataset") if "/shipped_" in f and f.endswith(".npy")]
    for species in sys.argv[1:] or ["cattle", "nematostella", "candida"]:
        lat = L.Lattice(species)
        resamples = L.resamples(lat, 1000)
        arrays = {}
        for path in sorted(f for f in stored if f"/{species}/" in f):
            name = path.split("shipped_")[1][: -len(".npy")]
            arrays[name] = np.load(hf_hub_download(repo, path, repo_type="dataset")).astype(float)
        for name, scores in arrays.items():
            scored = np.isfinite(scores)
            if name.endswith("-generator-ft"):  # the same weights as scored by the evaluation job
                job = np.load(hf_hub_download(
                    repo, f"lattice_out/{species}/ft2c_{name.split('-')[0]}.npy", repo_type="dataset")).astype(float)
                both = scored & np.isfinite(job)
                apart = np.abs(scores[both] - job[both])
                print(f"{species} {name}: scan against evaluation-job scores on {both.sum()} tiles: median difference "
                      f"{np.median(apart):.5f}, largest {apart.max():.3f}, rank correlation "
                      f"{spearmanr(scores[both], job[both]).statistic:.5f}")
            for target in TARGETS[name.split("-")[0]]:
                if target not in lat.y or not (lat.use[target] & lat.y[target]).any():
                    continue
                methods = lres.methods(lat, target)
                shipped = L.Scored(lat, target, scores)
                boot = shipped.boot(resamples)
                lo, hi = L.interval(boot)
                top = ltop.top_share(shipped.ys, shipped.ends)
                print(f"{species} {target} {name}: AP {shipped.ap():.3f} [{lo:.3f},{hi:.3f}] top {top:.3f}")
                beside = {method: methods[method] for method in BESIDE if method in methods}
                feature = name.split("-")[0]
                beside.update({f"shipped {other}": v for other, v in arrays.items()
                               if other != name and other.split("-")[0] == feature})
                for method, values in beside.items():
                    values = np.asarray(values, float)
                    both = scored & np.isfinite(values)  # the comparison is on the tiles both scored
                    mine = L.Scored(lat, target, np.where(both, scores, np.nan))
                    other = L.Scored(lat, target, np.where(both, values, np.nan))
                    lo, hi = L.interval(mine.boot(resamples) - other.boot(resamples))
                    top = ltop.top_share(other.ys, other.ends)
                    print(f"    {method}: AP {other.ap():.3f} top {top:.3f}; shipped minus it "
                          f"{mine.ap() - other.ap():+.3f} [{lo:+.3f},{hi:+.3f}]", flush=True)
