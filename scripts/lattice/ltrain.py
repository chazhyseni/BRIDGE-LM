"""Probes trained on lattice tiles of the other species (their own share of positives, every kind of negative),
applied to the held-out species' tiles. Complements lprobe.py, whose probes are trained on the reference tables.
usage: ltrain.py ENC[+ENC] TARGET [SPECIES...] -> lattice/SPECIES/lat_{TARGET}.{ENC}.npy"""

import sys

import leval as L
import lprobe
import numpy as np

MAX_POS, NEG_PER_POS, MAX_NEG = 6000, 6, 30000


def sample(lat, target, seed):
    """All positives (capped) and a random draw of negatives among the tiles scored for the target."""
    rng = np.random.default_rng([seed, L.SPECIES.index(lat.species)])
    use, y = lat.use[target], lat.y[target]
    pos = np.flatnonzero(use & y)
    neg = np.flatnonzero(use & ~y)
    if len(pos) > MAX_POS:
        pos = rng.choice(pos, MAX_POS, replace=False)
    k = min(len(neg), MAX_NEG, NEG_PER_POS * max(len(pos), 500))
    neg = rng.choice(neg, k, replace=False)
    idx = np.sort(np.concatenate([pos, neg]))
    return idx, y[idx]


def embeddings(enc, sp, rows=None):
    parts = []
    for e in enc.split("+"):
        p = L.ROOT / sp / f"emb_{e}.npy"
        a = np.load(p if p.exists() else lprobe.ROOT / "hub/lattice_out" / sp / f"emb_{e}.npy", mmap_mode="r")
        parts.append(np.asarray(a[rows] if rows is not None else a, dtype=np.float32))
    return np.concatenate(parts, axis=1)


_cache = {}


def training(enc, target, sp, seed=0):
    key = (enc, target, sp, seed)
    if key not in _cache:
        lat = L.Lattice(sp)
        if target not in lat.y:
            _cache[key] = None
        else:
            idx, y = sample(lat, target, seed)
            try:
                _cache[key] = (embeddings(enc, sp, idx), y)
            except FileNotFoundError:
                _cache[key] = None  # embeddings of this species not computed yet
    return _cache[key]


def train(enc, target, held, also=(), seed=0, species=None):
    """Probe that saw no tile of `held` or of any species in `also`; the validation species rotates with `held`."""
    others = [
        s for s in (species or L.SPECIES) if s != held and s not in also and training(enc, target, s, seed) is not None
    ]
    if len(others) == 1:  # one labelled species left: hold out a fifth of its sample for early stopping
        x, y = training(enc, target, others[0], seed)
        cut = np.random.default_rng(seed).permutation(len(y))
        k = len(y) // 5
        return lprobe.fit(x[cut[k:]], y[cut[k:]], x[cut[:k]], y[cut[:k]], seed)
    position = L.SPECIES.index(held) if held in L.SPECIES else 0
    val = others[position % len(others)]
    xt = np.concatenate([training(enc, target, s, seed)[0] for s in others if s != val])
    yt = np.concatenate([training(enc, target, s, seed)[1] for s in others if s != val])
    xv, yv = training(enc, target, val, seed)
    return lprobe.fit(xt, yt, xv, yv, seed)


if __name__ == "__main__":
    enc, target = sys.argv[1], sys.argv[2]
    for sp in sys.argv[3:] or L.SPECIES:
        out = L.ROOT / sp / f"lat_{target}.{enc}.npy"
        if out.exists():
            continue
        try:
            X = embeddings(enc, sp)
        except FileNotFoundError as exc:
            print("skip", sp, exc)
            continue
        np.save(out, train(enc, target, sp)(X).astype(np.float32))
        print(sp, target, enc, "done", flush=True)
