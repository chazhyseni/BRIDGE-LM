"""A probe trained on measured enhancer activity: ridge regression of DeepSTARR activity (fly S2 cells) on the
frozen layer-13 vectors of the training sequences (activity_job.py), tested on DeepSTARR's held-out chromosome
arm and, in other species, on VISTA elements (active against tested inactive; the highest window of an element).
The ridge penalty is chosen on DeepSTARR's validation sequences.
usage: lactivity.py -> func/activity.json, table on stdout"""

import csv
import gzip
import json

import leval as L
import numpy as np
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import roc_auc_score

csv.field_size_limit(10**9)
FUNC, HUB = L.BENCH / "func", L.BENCH / "hub"
PENALTIES = (1e2, 1e3, 1e4, 1e5)
TARGETS = (("developmental", "dev"), ("housekeeping", "hk"))


def split(name):
    rows = list(csv.DictReader(gzip.open(HUB / "activity_out" / f"{name}.tsv.gz", "rt"), delimiter="\t"))
    x = np.load(HUB / "activity_out" / f"emb_{name}.npy").astype(np.float64)
    return x, {k: np.array([float(r[k]) for r in rows]) for _, k in TARGETS}


def ridge(x, y, xv, yv):
    """Weights on standardised inputs for the penalty with the highest correlation on the validation sequences."""
    mu, sd = x.mean(0), x.std(0)
    sd[sd < 1e-6] = 1
    z, zv = (x - mu) / sd, (xv - mu) / sd
    gram, rhs, centre = z.T @ z, z.T @ (y - y.mean()), y.mean()
    best = None
    for penalty in PENALTIES:
        w = np.linalg.solve(gram + penalty * np.eye(z.shape[1]), rhs)
        r = pearsonr(zv @ w, yv).statistic
        if best is None or r > best[0]:
            best = (r, penalty, w)
    _, penalty, w = best
    return (lambda q: ((q - mu) / sd) @ w + centre), penalty


def boot(fn, n, k=300, seed=0):
    rng = np.random.default_rng(seed)
    return [float(q) for q in np.nanpercentile([fn(rng.integers(0, n, n)) for _ in range(k)], [2.5, 97.5])]


if __name__ == "__main__":
    xt, yt = split("train")
    xv, yv = split("val")
    rows = list(csv.DictReader(gzip.open(FUNC / "windows.tsv.gz", "rt"), delimiter="\t"))
    which = np.array([r["set"] for r in rows])
    species = np.array([r["species"] for r in rows])
    ids = np.array([r["id"] for r in rows])
    emb = np.load(HUB / "func_out" / "emb_l13.npy").astype(np.float64)
    ds = list(csv.DictReader(open(FUNC / "deepstarr_elements.tsv"), delimiter="\t"))
    test = which == "deepstarr"
    assert [d["id"] for d in ds] == list(ids[test])
    elements = {r["id"]: r for r in csv.DictReader(open(FUNC / "vista_elements.tsv"), delimiter="\t")}
    order = np.random.default_rng(0).permutation(len(xt))
    res = {"training_sequences": len(xt), "validation_sequences": len(xv), "test_sequences": int(test.sum())}
    for label, key in TARGETS:
        truth = np.array([float(d[key]) for d in ds])
        for n in (1000, 10000, len(xt)):
            use = order[:n]
            model, penalty = ridge(xt[use], yt[key][use], xv, yv[key])
            s = model(emb[test])
            lo, hi = boot(lambda i: spearmanr(s[i], truth[i]).statistic, len(truth))
            row = {
                "spearman": float(spearmanr(s, truth).statistic),
                "lo": lo,
                "hi": hi,
                "pearson": float(pearsonr(s, truth).statistic),
                "penalty": penalty,
            }
            res[f"deepstarr|{label}|{n}"] = row
            print(
                f"DeepSTARR {label:14s} trained on {n:6d}: rank correlation {row['spearman']:.3f} [{lo:.3f},{hi:.3f}]"
                f"  Pearson {row['pearson']:.3f}  penalty {penalty:g}",
                flush=True,
            )
        for sp in ("human", "mouse"):  # the probe trained on every fly sequence, on another species' elements
            m = (which == "vista") & (species == sp)
            uniq, inv = np.unique(ids[m], return_inverse=True)
            y = np.array([elements[u]["label"] == "positive" for u in uniq])
            best = np.full(len(uniq), -np.inf)
            np.maximum.at(best, inv, model(emb[m]))
            lo, hi = boot(lambda i: roc_auc_score(y[i], best[i]), len(y))
            res[f"vista {sp}|{label}"] = {"auroc": float(roc_auc_score(y, best)), "lo": lo, "hi": hi}
            print(f"VISTA {sp:5s} fly {label} activity probe: AUROC {roc_auc_score(y, best):.3f} [{lo:.3f},{hi:.3f}]")
    json.dump(res, open(FUNC / "activity.json", "w"), indent=1)
