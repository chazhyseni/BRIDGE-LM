"""6-mer vectors (package encoder) of the benchmark windows and of the lattice tiles."""

import csv
import sys
import time

import leval as L
import numpy as np

from bridge.encoders import build_encoder

csv.field_size_limit(10**9)
ROOT = L.BENCH
enc = build_encoder("kmer")
print("kmer spec", enc.spec(), "dim", enc.dim, flush=True)


def embed(seqs, step=5000):
    return np.concatenate([enc.embed(seqs[i : i + step]) for i in range(0, len(seqs), step)]).astype(np.float16)


out = ROOT / "cache/kmer"
out.mkdir(exist_ok=True)
if not (out / "emb.npy").exists():
    t0 = time.time()
    seqs = [r["sequence"] for r in csv.DictReader(open(ROOT / "data/windows.tsv"), delimiter="\t")]
    np.save(out / "emb.npy", embed(seqs))
    print("benchmark", len(seqs), round(time.time() - t0), "s", flush=True)
for sp in sys.argv[1:] or L.SPECIES:
    p = L.ROOT / sp / "emb_kmer.npy"
    if p.exists():
        continue
    t0 = time.time()
    seqs = [s.upper() for s in L.Lattice(sp).sequences()]
    np.save(p, embed(seqs))
    print(sp, len(seqs), round(time.time() - t0), "s", flush=True)
