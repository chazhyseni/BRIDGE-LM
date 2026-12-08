"""Reporter-supervised enhancer probe: trained on VISTA elements of one source species (active against tested
inactive), scored on the elements of the other. Elements that are orthologues of a test element are removed
from training. Features: mean of the frozen layer-13 embeddings of an element's windows.
usage: lvista.py -> func/vista_transfer.json"""

import csv
import gzip
import json

import lprobe
import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score

csv.field_size_limit(10**9)
FUNC = lprobe.ROOT / "func"
OUT = lprobe.ROOT / "hub/func_out"
rows = [r for r in csv.DictReader(gzip.open(FUNC / "windows.tsv.gz", "rt"), delimiter="\t")]
keep = np.array([r["set"] == "vista" for r in rows])
x = np.load(OUT / "emb_l13.npy").astype(np.float32)[keep]
ids = np.array([r["id"] for r in rows])[keep]
uniq, inv = np.unique(ids, return_inverse=True)
X = np.zeros((len(uniq), x.shape[1]), dtype=np.float32)
np.add.at(X, inv, x)
X /= np.bincount(inv)[:, None]
el = {r["id"]: r for r in csv.DictReader(open(FUNC / "vista_elements.tsv"), delimiter="\t")}
y = np.array([el[u]["label"] == "positive" for u in uniq])
sp = np.array([el[u]["species"] for u in uniq])


def span(c):
    try:
        ch, rest = c.split(":")
        a, b = rest.replace(",", "").split("-")
        return ch, int(a), int(b)
    except Exception:
        return None


proj = {}  # element -> its coordinates on both assemblies, from the VISTA table
for r in csv.DictReader(gzip.open(FUNC / "vista_experiments.tsv.gz", "rt"), delimiter="\t"):
    proj.setdefault(r["vista_id"], {"hg38": span(r["coordinate_hg38"]), "mm10": span(r["coordinate_mm10"])})


def orthologous(train_ids, test_ids):
    """Training elements that overlap a test element on either assembly."""
    bad = set()
    for asm in ("hg38", "mm10"):
        by = {}
        for t in test_ids:
            s = proj.get(t, {}).get(asm)
            if s:
                by.setdefault(s[0], []).append(s[1:])
        for t in train_ids:
            s = proj.get(t, {}).get(asm)
            if s and any(a < s[2] and s[1] < b for a, b in by.get(s[0], ())):
                bad.add(t)
    return bad


res = {}
for test, train in (("human", "mouse"), ("mouse", "human")):
    te = np.flatnonzero(sp == test)
    tr = np.flatnonzero(sp == train)
    bad = orthologous(uniq[tr], uniq[te])
    tr = np.array([i for i in tr if uniq[i] not in bad])
    scores = []
    for seed in range(5):
        cut = np.random.default_rng(seed).permutation(len(tr))
        k = len(tr) // 6
        scores.append(lprobe.fit(X[tr[cut[k:]]], y[tr[cut[k:]]], X[tr[cut[:k]]], y[tr[cut[:k]]], seed)(X[te]))
    aucs = [roc_auc_score(y[te], s) for s in scores]
    s = np.mean(scores, axis=0)
    rng = np.random.default_rng(0)
    b = [roc_auc_score(y[te][i], s[i]) for i in (rng.integers(0, len(te), len(te)) for _ in range(1000))]
    res[test] = {
        "train": train,
        "train_elements": int(len(tr)),
        "orthologues_removed": len(bad),
        "test_elements": int(len(te)),
        "auroc": float(roc_auc_score(y[te], s)),
        "lo": float(np.percentile(b, 2.5)),
        "hi": float(np.percentile(b, 97.5)),
        "ap": float(average_precision_score(y[te], s)),
        "seed_min": float(min(aucs)),
        "seed_max": float(max(aucs)),
    }
    np.save(FUNC / f"vista_transfer_{test}.npy", s)
    print(test, res[test], flush=True)
json.dump(res, open(FUNC / "vista_transfer.json", "w"), indent=1)
