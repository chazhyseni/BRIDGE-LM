"""Sequence-model layer on the test lattice: frozen GENERator vectors, scores of the held-out
fine-tuned folds, Borzoi vectors.
usage: lattice_job.py DATA SPECIES[,SPECIES...]   (reads DATA/lattice/SPECIES, uploads lattice_out/SPECIES)"""

import csv
import gzip
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from huggingface_hub import HfApi, snapshot_download

from bridge import Detector
from bridge.encoders import build_encoder

REPO = os.environ["BRIDGE_BENCH_REPO"]  # Hub dataset holding the lattice, the wheel and the fine-tuned folds
TILE = 500
L13 = {
    "encoder": "generator-v2-1.2b",
    "rc_average": True,
    "revision": "c41b0018da9ee13b9e96ee54647de8da381ccd72",
    "layer": 13,
    "pooling": "last",
}
BORZOI = {"encoder": "borzoi", "rc_average": False, "revision": "521db103372769581b8d1d616e6a3b496da490c5"}
FOLD_TAG = {"promoter.mouse": "ft_check"}
data = Path(sys.argv[1])
api = HfApi()
parts = set(os.environ.get("PARTS", "l13,folds,borzoi").split(","))


def embed(encoder, seqs, step=2048):
    return np.concatenate([encoder.embed(seqs[i : i + step]) for i in range(0, len(seqs), step)])


def borzoi_tiles(dense, padded, starts):
    """Mean of the bins overlapping each tile; cores are laid from the start of the padded block."""
    starts = np.asarray(starts, dtype=np.int64)
    lo, hi = starts // dense.bin_size, -(-(starts + TILE) // dense.bin_size)
    core = lo // dense.n_bins
    out = np.zeros((len(starts), dense.dim), dtype=np.float32)
    prefix = {}

    def pre(index):
        if index not in prefix:
            for k in [k for k in prefix if k < index - 1]:
                del prefix[k]
            bins = dense.embed_chunks([dense.chunk(padded, index * dense.core_length)])[0]
            prefix[index] = np.concatenate([np.zeros((1, dense.dim)), np.cumsum(bins, axis=0, dtype=float)])
        return prefix[index]

    for index in np.unique(core).tolist():
        rows = np.flatnonzero(core == index)
        a, b = lo[rows] - index * dense.n_bins, hi[rows] - index * dense.n_bins
        p = pre(index)
        total = p[np.minimum(b, dense.n_bins)] - p[a]
        over = b > dense.n_bins
        if over.any():
            total[over] += pre(index + 1)[b[over] - dense.n_bins]
        out[rows] = total / (b - a)[:, None]
    return out


for species in sys.argv[2].split(","):
    src, out = data / "lattice" / species, data / "lattice_out" / species
    out.mkdir(parents=True, exist_ok=True)
    timing = {}
    blocks = {r["block"]: r for r in csv.DictReader(open(src / "blocks.tsv"), delimiter="\t")}
    padded = {}
    with gzip.open(src / "blocks.fa.gz", "rt") as fh:
        for header in fh:
            padded[header[1:].split()[0].rsplit(".b", 1)[1]] = fh.readline().strip().upper()
    tiles = list(csv.DictReader(open(src / "tiles.tsv"), delimiter="\t"))
    limit = int(os.environ.get("LIMIT", 0))
    if limit:
        tiles = tiles[:limit]
    rel = [int(t["start"]) - int(blocks[t["block"]]["pad_start"]) for t in tiles]
    seqs = [padded[t["block"]][r : r + TILE] for t, r in zip(tiles, rel)]
    assert all(len(s) == TILE for s in seqs)
    print(species, len(tiles), "tiles", flush=True)
    if "l13" in parts:
        t0 = time.time()
        enc = build_encoder(L13, device="cuda")
        x = embed(enc, seqs)
        np.save(out / "emb_l13.npy", x.astype(np.float16))
        timing["l13"] = round(time.time() - t0)
        meta = {"l13": enc.spec()}
        del enc
        print("L13", x.shape, timing["l13"], "s", flush=True)
    if "folds" in parts:
        for feature in ("promoter", "open_chromatin", "enhancer"):
            fold = f"{feature}.{species}"
            tag = FOLD_TAG.get(fold, "ft")
            if fold not in {
                f.path.split("/")[-1] for f in api.list_repo_tree(REPO, path_in_repo=tag, repo_type="dataset")
            }:
                print("no fold", fold, flush=True)
                continue
            t0 = time.time()
            local = snapshot_download(
                REPO, repo_type="dataset", local_dir=str(data), allow_patterns=[f"{tag}/{fold}/*"]
            )
            det = Detector.load(str(Path(local) / tag / fold), device="cuda")
            p = det.probe.predict_proba(embed(det.encoder, seqs))[:, det.probe.classes.index(feature)]
            np.save(out / f"ft_{feature}.npy", p.astype(np.float32))
            timing[f"ft_{feature}"] = round(time.time() - t0)
            del det
            print("FOLD", fold, timing[f"ft_{feature}"], "s", flush=True)
    if "borzoi" in parts:
        t0 = time.time()
        dense = build_encoder(BORZOI, device="cuda")
        z = np.zeros((len(tiles), dense.dim), dtype=np.float16)
        by = {}
        for i, t in enumerate(tiles):
            by.setdefault(t["block"], []).append(i)
        for k, rows in by.items():
            z[rows] = borzoi_tiles(dense, padded[k], [rel[i] for i in rows]).astype(np.float16)
        np.save(out / "emb_borzoi.npy", z)
        timing["borzoi"] = round(time.time() - t0)
        del dense
        print("BORZOI", z.shape, timing["borzoi"], "s", flush=True)
    import torch

    (out / "meta.json").write_text(
        json.dumps(
            {
                "species": species,
                "tiles": len(tiles),
                "seconds": timing,
                "gpu": torch.cuda.get_device_name(0),
                "l13": L13,
                "borzoi": BORZOI,
            }
        )
    )
    api.upload_folder(
        repo_id=REPO,
        repo_type="dataset",
        folder_path=str(out),
        path_in_repo=f"lattice_out/{species}{os.environ.get('SUFFIX', '')}",
    )
    print("UPLOADED", species, timing, flush=True)
print("DONE", flush=True)
