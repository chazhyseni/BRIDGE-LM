"""Combiner over evidence of different kinds (docs/protocol.md §6): gradient-boosted trees trained on the lattice
tiles of the other species, applied to the held-out species. Every sequence score of a tile comes from a model
that saw no label of the tile's species (held-out fine-tuned fold, leave-one-species-out probe).
usage: lstack.py TARGET [VARIANT...] -> lattice/SPECIES/stack_{TARGET}.{VARIANT}.npy
env: SPECIES (comma list; default the development species). A species outside them, such as a sealed one,
     gets a combiner trained on all eight development species.
     GENES=augustus: the scored species takes its gene columns from geo.augustus.npz (genegeo.py with TOOL), the
     combiner is trained as before on the gene models of Helixer; output stack_{TARGET}.{VARIANT}@augustus.npy"""

import os
import sys

import leval as L
import lprobe
import ltrain
import numpy as np
from scipy.stats import rankdata
from sklearn.ensemble import HistGradientBoostingClassifier

HUB = lprobe.ROOT / "hub/lattice_out"
FEATURES = ("promoter", "open_chromatin", "enhancer")
VARIANTS = {  # which kinds of evidence a variant may see
    "seq": ("ft", "probe", "desc"),  # T0: sequence models and sequence descriptors
    "seq-noborzoi": ("ft", "probe13", "desc"),  # T0 without the track model, which was trained on human and mouse data
    "geo": ("geo", "desc"),  # T1: predicted gene models alone
    "seq+geo": ("ft", "probe", "desc", "geo"),  # T1: sequence models and predicted gene models
    "annot": ("annot", "desc"),  # T1: curated annotation alone
    "seq+annot": ("ft", "probe", "desc", "annot"),  # T1: sequence models and curated annotation
    # the same with the detectors fine-tuned on the tile tables (ft2_job.py) in place of the first ones
    "seq2": ("ft2", "probe", "desc"),
    "seq2-noborzoi": ("ft2", "probe13", "desc"),
    "seq2+geo": ("ft2", "probe", "desc", "geo"),
    "seq2+annot": ("ft2", "probe", "desc", "annot"),
    # those detectors and sequence descriptors only: no frozen probe, no track model
    "ft2": ("ft2", "desc"),
    "ft2+geo": ("ft2", "desc", "geo"),
    "ft2+annot": ("ft2", "desc", "annot"),
}


GENES = os.environ.get("GENES")
DETECTORS = os.environ.get("DETECTORS", "ft2c")  # file prefix of the fine-tuned detectors' scores (TAG of ft2_job.py)


def columns(sp, kinds, genes=None):
    lat = L.Lattice(sp)
    cols, names = [], []

    def add(name, v):
        cols.append(np.asarray(v, dtype=np.float32))
        names.append(name)

    nan = np.full(lat.n, np.nan, dtype=np.float32)
    for tag in ("ft", "ft2"):
        if tag in kinds:
            for f in FEATURES:
                p = HUB / sp / f"{DETECTORS if tag == 'ft2' else tag}_{f}.npy"
                add(f"ft {f}", np.load(p) if p.exists() else nan)
    if "probe" in kinds or "probe13" in kinds:
        for f in FEATURES:
            for e in ("l13", "borzoi") if "probe" in kinds else ("l13",):
                p = L.ROOT / sp / f"probe_{f}.{e}.npy"
                add(f"probe {f} {e}", np.load(p) if p.exists() else nan)
    if "desc" in kinds:
        add("G+C", lat.gc)
        add("CpG o/e", np.load(L.ROOT / sp / "cpg.npy"))
        add("masked", lat.masked)
    if "geo" in kinds:
        z = np.load(L.ROOT / sp / (f"geo.{genes}.npz" if genes else "geo.npz"))
        for k, n in enumerate(z["names"]):
            add(f"gene {n}", z["X"][:, k])
    if "annot" in kinds:
        add("annotated start distance", lat.dist_annot)
    X = np.stack(cols, axis=1)
    R = np.full_like(X, np.nan)
    for j in range(X.shape[1]):  # rank within the genome: comparable between species, needs no label
        ok = np.isfinite(X[:, j])
        if ok.any():
            R[ok, j] = rankdata(X[ok, j]) / ok.sum()
    return np.concatenate([X, R], axis=1), names + [n + " (rank)" for n in names], lat


_cols = {}


def table(sp, variant, genes=None):
    if (sp, variant, genes) not in _cols:
        _cols[(sp, variant, genes)] = columns(sp, VARIANTS[variant], genes)
    return _cols[(sp, variant, genes)]


def fit(target, variant, held=None, seed=0, species=None):
    """Combiner trained on the lattice tiles of every species but `held`."""
    xs, ys = [], []
    for s in species or L.SPECIES:
        if s == held:
            continue
        X, _, lat = table(s, variant)
        if target not in lat.y:
            continue
        idx, y = ltrain.sample(lat, target, seed)
        xs.append(X[idx])
        ys.append(y)
    model = HistGradientBoostingClassifier(
        max_iter=200,
        learning_rate=0.06,
        max_leaf_nodes=15,
        min_samples_leaf=40,
        l2_regularization=1.0,
        random_state=seed,
    )
    return model.fit(np.concatenate(xs), np.concatenate(ys))


def fit_apply(target, variant, held, seed=0, species=None):
    model = fit(target, variant, held, seed, species)
    X, _, _ = table(held, variant, GENES if "geo" in VARIANTS[variant] else None)
    return model.predict_proba(X)[:, 1].astype(np.float32), model


if __name__ == "__main__":
    target = sys.argv[1]
    for variant in sys.argv[2:] or list(VARIANTS):
        for sp in os.environ.get("SPECIES", ",".join(L.SPECIES)).split(","):
            lat = L.Lattice(sp)
            if target not in lat.y:
                continue
            try:
                s = np.mean([fit_apply(target, variant, sp, seed)[0] for seed in range(3)], axis=0)
            except FileNotFoundError as exc:
                print("skip", sp, variant, exc)
                continue
            np.save(L.ROOT / sp / f"stack_{target}.{variant}{'@' + GENES if GENES else ''}.npy", s)
            print(sp, target, variant, "done", flush=True)
