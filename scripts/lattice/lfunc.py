"""Reporter-tested sequences (docs/protocol.md §3): VISTA active against inactive elements, DeepSTARR activity.
Every score comes from a model that saw no label of the species the sequence comes from.
usage: lfunc.py -> func/results.json, table on stdout"""

import csv
import gzip
import json
import os

import leval as L
import lprobe
import ltrain
import numpy as np
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score

csv.field_size_limit(10**9)
FUNC = L.BENCH / "func"
OUT = L.BENCH / "hub/func_out"
DETECTORS = os.environ.get("DETECTORS", "ft2c")  # as in lstack.py
MAMMALS = ("human", "mouse", "rat")
rows = list(csv.DictReader(gzip.open(FUNC / "windows.tsv.gz", "rt"), delimiter="\t"))
species = np.array([r["species"] for r in rows])
which = np.array([r["set"] for r in rows])
ids = np.array([r["id"] for r in rows])
seqs = [r["seq"] for r in rows]
x13 = np.load(OUT / "emb_l13.npy").astype(np.float32)


def kmer():
    p = FUNC / "emb_kmer.npy"
    if not p.exists():
        from bridge.encoders import build_encoder

        enc = build_encoder("kmer")
        np.save(
            p, np.concatenate([enc.embed(seqs[i : i + 5000]) for i in range(0, len(seqs), 5000)]).astype(np.float16)
        )
    return np.load(p).astype(np.float32)


def window_scores():
    """name -> score per window; trained probes are fitted once per source species."""
    gc = np.array([(s.count("G") + s.count("C")) / max(len(s), 1) for s in seqs])
    S = {"G+C": gc, "CpG o/e": L.cpg_oe(seqs).astype(float)}
    for f in ("enhancer", "open_chromatin"):
        p = OUT / f"ft_{f}.npy"
        if p.exists():
            S[f"fine-tuned {f} fold"] = np.load(p).astype(float)
        p = OUT / f"{DETECTORS}_{f}.npy"  # func2_job.py: folds fine-tuned on the tile tables
        if p.exists():
            S[f"fine-tuned {f} fold, tile tables"] = np.load(p).astype(float)
    xk = kmer()
    emb = {"l13": x13, "kmer": xk}

    def per_species(name, make):
        s = np.full(len(rows), np.nan)
        for sp in sorted(set(species)):
            m = species == sp
            try:
                s[m] = make(sp, m)
            except Exception as exc:
                print("no", name, sp, repr(exc)[:80])
        S[name] = s

    for enc in ("l13", "kmer"):
        for f in ("enhancer", "open_chromatin", "promoter"):
            per_species(f"table probe {f} {enc}", lambda sp, m, enc=enc, f=f: lprobe.train(enc, f, sp)(emb[enc][m]))
        for t in ("enh", "open"):
            if not any(
                (L.ROOT / s / f"emb_{enc}.npy").exists()
                or (lprobe.ROOT / "hub/lattice_out" / s / f"emb_{enc}.npy").exists()
                for s in L.SPECIES
            ):
                continue
            per_species(f"lattice probe {t} {enc}", lambda sp, m, enc=enc, t=t: ltrain.train(enc, t, sp)(emb[enc][m]))
            per_species(
                f"lattice probe {t} {enc}, no mammal in training",
                lambda sp, m, enc=enc, t=t: ltrain.train(enc, t, sp, also=MAMMALS if sp in MAMMALS else ())(
                    emb[enc][m]
                ),
            )
    return S


def boot(fn, n, k=1000, seed=0):
    rng = np.random.default_rng(seed)
    v = [fn(rng.integers(0, n, n)) for _ in range(k)]
    return [float(q) for q in np.nanpercentile(v, [2.5, 97.5])]


if __name__ == "__main__":
    S = window_scores()
    res = {}
    el = {r["id"]: r for r in csv.DictReader(open(FUNC / "vista_elements.tsv"), delimiter="\t")}
    for sp in ("human", "mouse"):
        m = (which == "vista") & (species == sp)
        eid = ids[m]
        uniq, inv = np.unique(eid, return_inverse=True)
        y = np.array([el[u]["label"] == "positive" for u in uniq])
        length = np.array([int(el[u]["length"]) for u in uniq], dtype=float)
        cand = {"element length": length}
        for name, s in S.items():
            if np.isnan(s[m]).all():
                continue
            best = np.full(len(uniq), -np.inf)
            np.maximum.at(best, inv, s[m])
            cand[name] = best
        for name, s in cand.items():
            lo, hi = boot(lambda i: roc_auc_score(y[i], s[i]), len(y))
            r = {
                "auroc": float(roc_auc_score(y, s)),
                "auroc_lo": lo,
                "auroc_hi": hi,
                "ap": float(average_precision_score(y, s)),
                "active": int(y.sum()),
                "inactive": int((~y).sum()),
            }
            res[f"vista {sp}|{name}"] = r
            print(
                f"VISTA {sp:5s} {name:52s} AUROC {r['auroc']:.3f} [{lo:.3f},{hi:.3f}]"
                f"  AP {r['ap']:.3f} (active share {y.mean():.2f})",
                flush=True,
            )
    ds = list(csv.DictReader(open(FUNC / "deepstarr_elements.tsv"), delimiter="\t"))
    m = which == "deepstarr"
    assert [d["id"] for d in ds] == list(ids[m])
    dev, hk = np.array([float(d["dev"]) for d in ds]), np.array([float(d["hk"]) for d in ds])
    for name, s in S.items():
        if np.isnan(s[m]).all():
            continue
        r = {}
        for k, a in (("developmental", dev), ("housekeeping", hk)):
            lo, hi = boot(lambda i: spearmanr(s[m][i], a[i]).statistic, len(a), k=300)
            r[k] = float(spearmanr(s[m], a).statistic)
            r[k + "_lo"], r[k + "_hi"] = lo, hi
        res[f"deepstarr|{name}"] = r
        print(
            f"DeepSTARR  {name:52s} rank correlation: developmental {r['developmental']:+.3f}"
            f" [{r['developmental_lo']:+.3f},{r['developmental_hi']:+.3f}]  housekeeping {r['housekeeping']:+.3f}"
            f" [{r['housekeeping_lo']:+.3f},{r['housekeeping_hi']:+.3f}]",
            flush=True,
        )
    json.dump(res, open(FUNC / "results.json", "w"), indent=1)
