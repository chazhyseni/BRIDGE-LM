"""Frozen probes for the lattice: trained on the reference-table windows of every species but the held-out one
(standardised inputs, AdamW, two weight decays, early stopping on a validation species), applied to the lattice
tiles of the held-out species.
usage: lprobe.py ENC[+ENC] [SPECIES...]  -> lattice/SPECIES/probe_{feature}.{ENC}.npy"""

import csv
import sys

import leval as L
import numpy as np
import torch

csv.field_size_limit(10**9)
torch.set_num_threads(3)
ROOT = L.BENCH
BENCH = {
    "kmer": "kmer",
    "l13": "generator-v2-1.2b.layer13_last",
    "borzoi": "borzoi",
    "evo2": "evo2-7b",
    "alphagenome": "alphagenome",
}


def bench(e):
    files = sorted(
        (ROOT / "cache" / BENCH[e]).glob("emb*.npy"), key=lambda p: int(p.stem.split("-")[1]) if "-" in p.stem else 0
    )
    return np.concatenate([np.load(f) for f in files]).astype(np.float32)


def tiles(e, sp):
    p = L.ROOT / sp / f"emb_{e}.npy"
    if p.exists() or (ROOT / "hub/lattice_out" / sp / f"emb_{e}.npy").exists():
        return np.load(p if p.exists() else ROOT / "hub/lattice_out" / sp / f"emb_{e}.npy").astype(np.float32)
    # an encoder run on its own (lattice_job.py with PARTS=e), possibly on the tiles of a subset of blocks:
    # the other tiles get no vector, so no score, and are left out wherever this encoder is compared
    part = ROOT / "hub/lattice_out" / f"{sp}_{e}"
    x, rows = np.load(part / f"emb_{e}.npy"), np.load(part / "rows.npy")
    full = np.full((sum(1 for _ in open(L.ROOT / sp / "tiles.tsv")) - 1, x.shape[1]), np.nan, dtype=np.float32)
    full[rows] = x
    return full


_rows = None


def table(feature):
    global _rows
    if _rows is None:
        _rows = {
            r["sequence"]: i for i, r in enumerate(csv.DictReader(open(ROOT / "data/windows.tsv"), delimiter="\t"))
        }
    base = list(csv.DictReader(open(ROOT / f"data/tables/{feature}.tsv"), delimiter="\t"))
    rows = [r for r in base if r["label"] != "background"] + list(
        csv.DictReader(open(ROOT / f"data/tables/{feature}.genomic.tsv"), delimiter="\t")
    )
    return (
        np.array([_rows[r["sequence"]] for r in rows]),
        np.array([r["label"] != "background" for r in rows]),
        np.array([r["species"] for r in rows]),
    )


def fit(xt, yt, xv, yv, seed=0):
    mu, sd = xt.mean(0), xt.std(0)
    sd[sd < 1e-6] = 1
    xt, xv = torch.tensor((xt - mu) / sd), torch.tensor((xv - mu) / sd)
    yt_, yv_ = torch.tensor(yt, dtype=torch.float32), torch.tensor(yv, dtype=torch.float32)
    best = None
    loss_fn = torch.nn.BCEWithLogitsLoss()
    for wd in (0.1, 1.0):
        torch.manual_seed(seed)
        net = torch.nn.Linear(xt.shape[1], 1)
        opt = torch.optim.AdamW(net.parameters(), lr=1e-3, weight_decay=wd)
        state, low, bad = None, 1e9, 0
        for _ in range(40):
            perm = torch.randperm(len(xt))
            for i in range(0, len(xt), 1024):
                b = perm[i : i + 1024]
                opt.zero_grad()
                loss_fn(net(xt[b]).squeeze(1), yt_[b]).backward()
                opt.step()
            with torch.no_grad():
                v = float(loss_fn(net(xv).squeeze(1), yv_))
            if v < low - 1e-4:
                low, bad, state = v, 0, {k: t.clone() for k, t in net.state_dict().items()}
            else:
                bad += 1
                if bad >= 4:
                    break
        if best is None or low < best[0]:
            best = (low, net, state)
    _, net, state = best
    net.load_state_dict(state)

    def score(x, step=20000):
        return np.concatenate(
            [net(torch.tensor((x[i : i + step] - mu) / sd)).squeeze(1).detach().numpy() for i in range(0, len(x), step)]
        )

    return score


def train(enc, feature, held, also=None, seed=0):
    """Probe that saw neither `held` nor `also`; the validation species is the next one in the rotation of scores.py."""
    idx, y, sp = table(feature)
    X = np.concatenate([bench(e)[idx] for e in enc.split("+")], axis=1)
    groups = sorted(set(sp))
    others = [g for g in groups if g not in (held, also)]
    position = groups.index(held) if held in groups else 0
    val = (others[position % len(others) :] + others[: position % len(others)])[0]
    tr, va = np.isin(sp, [g for g in others if g != val]), sp == val
    return fit(X[tr], y[tr], X[va], y[va], seed)


if __name__ == "__main__":
    enc = sys.argv[1]
    for sp in sys.argv[2:] or L.SPECIES:
        try:
            X = np.concatenate([tiles(e, sp) for e in enc.split("+")], axis=1)
        except FileNotFoundError as exc:
            print("skip", sp, exc)
            continue
        for feature in ("promoter", "open_chromatin", "enhancer"):
            p = L.ROOT / sp / f"probe_{feature}.{enc}.npy"
            if p.exists():
                continue
            np.save(p, train(enc, feature, L.EXTRA.get(sp, sp))(X).astype(np.float32))
            print(sp, feature, enc, "done", flush=True)
