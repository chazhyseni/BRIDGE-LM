"""Evaluation on the test lattice (docs/protocol.md): targets, average precision at the genome's own prevalence,
block bootstrap, paired differences. Import as a module."""

import csv
import gzip
import os
from pathlib import Path

import numpy as np

BENCH = Path(os.environ.get("BRIDGE_BENCH", "bench"))  # working directory: reference tables, caches, job outputs
ROOT = BENCH / "lattice"
SPECIES = ["human", "mouse", "rat", "zebrafish", "fly", "worm", "arabidopsis", "budding_yeast"]
SEALED = ["cattle", "nematostella", "candida"]  # the independent test species (docs/protocol.md)
UNSEEN = ["dimorphilus", "oikopleura", "klebsormidium"]  # nuclear genome absent from all pre-training data
EXTRA = {"mouse_heldout": "mouse"}  # a further lattice of a species: blocks inside the regions Borzoi held out
TARGETS = ("tss", "open", "open_distal")


class Lattice:
    def __init__(self, species):
        rows = list(csv.DictReader(open(ROOT / species / "tiles.tsv"), delimiter="\t"))
        self.species, self.n = species, len(rows)

        def f(k, t=float):
            return np.array([t(r[k]) for r in rows])

        self.block = f("block", int)
        self.ok = f("n_frac") <= 0.1
        self.gc, self.masked = f("gc"), f("masked")
        self.dist_epd, self.dist_annot = f("dist_epd", int), f("dist_annot", int)
        self.distal = np.minimum(self.dist_epd, self.dist_annot) > 1000
        tss = np.array([r["tss"] for r in rows])
        op = np.array([r["open"] for r in rows])
        self.y = {"tss": tss == "pos", "open": op == "pos", "open_distal": op == "pos"}
        self.use = {
            "tss": self.ok & (tss != "near") & (tss != "out"),
            "open": self.ok & (op != "out"),
            "open_distal": self.ok & (op != "out") & self.distal,
        }
        if "tss_all" in rows[0]:  # sealed species: every measured start, beside the reference starts
            every = np.array([r["tss_all"] for r in rows])
            self.y["tss_all"], self.use["tss_all"] = every == "pos", self.ok & (every != "near")
        self.blocks = np.unique(self.block)
        e = ROOT / species / "enh.npz"
        if (
            e.exists()
        ):  # enhancer candidates (enh_labels.py): two or more checked atlas contexts; negatives touch no atlas interval
            z = np.load(e)
            pos = z["n_ctx"] >= 2
            clean = (z["n_all"] == 0) & (z["best_bp"] == 0) & ~z["long"]
            self.y["enh"] = self.y["enh_distal"] = pos
            self.use["enh"] = self.ok & (pos | clean)
            self.use["enh_distal"] = self.use["enh"] & self.distal
            if (
                "dels_bp" in z
            ):  # human, mouse: hundreds of atlas contexts cover half the genome, so the candidate label is the
                # ENCODE Registry V4 distal enhancer-like element; negatives touch no registry element.
                # The atlas label is kept beside it.
                self.y["enh_atlas"], self.use["enh_atlas"] = self.y["enh"], self.use["enh_distal"]
                pos = z["dels_bp"] >= 250
                clean = (z["dels_bp"] == 0) & (z["ccre_other_bp"] == 0)
                self.y["enh"] = self.y["enh_distal"] = pos
                self.use["enh"] = self.ok & (pos | clean)
                self.use["enh_distal"] = self.use["enh"] & self.distal

    def sequences(self):
        blocks = {
            r["block"]: int(r["pad_start"])
            for r in csv.DictReader(open(ROOT / self.species / "blocks.tsv"), delimiter="\t")
        }
        padded = {}
        with gzip.open(ROOT / self.species / "blocks.fa.gz", "rt") as fh:
            for header in fh:
                padded[header[1:].split()[0].rsplit(".b", 1)[1]] = fh.readline().strip()
        rows = csv.DictReader(open(ROOT / self.species / "tiles.tsv"), delimiter="\t")
        return [
            padded[r["block"]][int(r["start"]) - blocks[r["block"]] : int(r["end"]) - blocks[r["block"]]] for r in rows
        ]


def tie_ends(s_sorted):
    """Index of the last tile of every run of equal scores; a run is one threshold."""
    return np.flatnonzero(np.r_[s_sorted[1:] != s_sorted[:-1], True])


def average_precision(y_sorted, ends, w=None):
    """Sum over thresholds of precision times the gain in recall. Tiles with equal scores enter together, so the
    value does not depend on the order of tied tiles. Weights are block multiplicities of a resample."""
    w = np.ones(len(y_sorted)) if w is None else np.asarray(w, dtype=float)
    tp, n = np.cumsum(w * y_sorted)[ends], np.cumsum(w)[ends]
    if tp[-1] == 0:
        return float("nan")
    gain, ok = np.diff(tp, prepend=0.0), n > 0
    return float((gain[ok] * tp[ok] / n[ok]).sum() / tp[-1])


def recall_at_precision(y_sorted, ends, p=0.5):
    """Largest recall reached at a threshold whose precision is at least p."""
    tp, n = np.cumsum(y_sorted)[ends], ends + 1
    good = (tp / n >= p) & (tp > 0)
    return float(tp[good].max() / tp[-1]) if good.any() and tp[-1] else 0.0


def top_precision(y_sorted, ends, k=1000):
    """Expected share of positives among the k highest-scoring tiles when ties are broken at random."""
    k = min(k, len(y_sorted))
    g = int(np.searchsorted(ends, k - 1))  # the run of equal scores that holds the k-th tile
    first = ends[g - 1] + 1 if g else 0
    inside = y_sorted[first : ends[g] + 1]
    return float((y_sorted[:first].sum() + (k - first) * inside.mean()) / k)


def auroc(y_sorted, ends):
    """Chance that a positive tile outscores a negative one, ties counting half."""
    tp = np.cumsum(y_sorted)[ends]
    pos, neg = np.diff(tp, prepend=0.0), np.diff(ends + 1 - tp, prepend=0.0)  # per run of equal scores
    if not tp[-1] or tp[-1] == len(y_sorted):
        return float("nan")
    above = np.cumsum(pos) - pos  # positives ranked strictly above each run
    return float(((above + 0.5 * pos) * neg).sum() / (tp[-1] * (len(y_sorted) - tp[-1])))


class Scored:
    """One method's scores on one species and target, with resampling of blocks."""

    def __init__(self, lat, target, score):
        m = lat.use[target] & np.isfinite(score)
        self.y, self.s, self.b = lat.y[target][m], score[m], lat.block[m]
        o = np.argsort(-self.s, kind="stable")
        self.ys, self.bs, self.ends = self.y[o], self.b[o], tie_ends(self.s[o])
        self.blocks = lat.blocks
        self.prevalence = float(self.y.mean())
        self.npos = int(self.y.sum())
        self.n = len(self.y)

    def ap(self):
        return average_precision(self.ys, self.ends)

    def point(self):
        return {
            "ap": self.ap(),
            "recall_p50": recall_at_precision(self.ys, self.ends),
            "top1000": top_precision(self.ys, self.ends),
            "auroc": auroc(self.ys, self.ends),
            "prevalence": self.prevalence,
            "npos": self.npos,
            "n": self.n,
        }

    def boot(self, counts):
        """AP for each row of block multiplicities (resamples x blocks)."""
        pos = np.searchsorted(self.blocks, self.bs)
        return np.array([average_precision(self.ys, self.ends, c[pos]) for c in counts])


def resamples(lat, n=1000, seed=0):
    rng = np.random.default_rng([seed, (SPECIES + SEALED + UNSEEN + list(EXTRA)).index(lat.species)])
    k = len(lat.blocks)
    draws = rng.integers(0, k, (n, k))
    return np.stack([np.bincount(d, minlength=k) for d in draws])


def interval(x):
    return tuple(float(v) for v in np.nanpercentile(x, [2.5, 97.5]))


def cpg_oe(seqs):
    out = np.zeros(len(seqs), dtype=np.float32)
    for i, s in enumerate(seqs):
        s = s.upper()
        c, g = s.count("C"), s.count("G")
        out[i] = s.count("CG") * len(s) / (c * g) if c and g else 0.0
    return out
