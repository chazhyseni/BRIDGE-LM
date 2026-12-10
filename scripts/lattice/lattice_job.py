"""Sequence-model layer on the test lattice: frozen GENERator vectors, scores of the held-out
fine-tuned folds, Borzoi vectors; with PARTS=evo2 or PARTS=alphagenome, the vectors of those encoders.
usage: lattice_job.py DATA SPECIES[:BLOCKS][,SPECIES...]   (reads DATA/lattice/SPECIES, uploads lattice_out/SPECIES)
SPECIES:BLOCKS keeps the tiles of BLOCKS blocks drawn at random with a fixed seed.
env: EVO2_LAYERS (block numbers, e.g. 20,24,28: one file per layer from a single pass),
     ORGANISM (AlphaGenome output heads and organism embedding: human or mouse)."""

import csv
import gzip
import json
import os
import sys
import time
import zlib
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
EVO2 = {"encoder": "evo2-7b", "rc_average": True}
ALPHAGENOME = {
    "encoder": "alphagenome",
    "rc_average": False,
    "input_length": 262_144,
    "organism": os.environ.get("ORGANISM", "human"),
}
FOLD_TAG = {"promoter.mouse": "ft_check"}
data = Path(sys.argv[1])
api = HfApi()
parts = set(os.environ.get("PARTS", "l13,folds,borzoi").split(","))


def embed(encoder, seqs, step=2048):
    return np.concatenate([encoder.embed(seqs[i : i + step]) for i in range(0, len(seqs), step)])


def evo2_layers(enc, seqs, layers, step=64):
    """Mean vector of several layers from one pass per strand; the two strands are averaged, as the encoder does."""
    import torch

    from bridge.sequence import reverse_complement

    names = [f"blocks.{k}.mlp.l3" for k in layers]
    out = {k: np.zeros((len(seqs), enc.dim), dtype=np.float16) for k in layers}
    t0 = time.time()
    for i in range(0, len(seqs), step):
        total = None
        for strand in (seqs[i : i + step], [reverse_complement(s) for s in seqs[i : i + step]]):
            ids = torch.tensor([enc._evo.tokenizer.tokenize(s) for s in strand], dtype=torch.int, device="cuda:0")
            _, found = enc._evo(ids, return_embeddings=True, layer_names=names)
            vectors = [found[n].float().mean(dim=1).cpu().numpy() for n in names]
            total = vectors if total is None else [a + b for a, b in zip(total, vectors)]
        for k, v in zip(layers, total):
            out[k][i : i + step] = v / 2
        if i // step % 128 == 0:
            print("EVO2", i, "of", len(seqs), round(time.time() - t0), "s", flush=True)
    return out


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


for item in sys.argv[2].split(","):
    species, _, keep = item.partition(":")
    src, out = data / "lattice" / species, data / "lattice_out" / species
    out.mkdir(parents=True, exist_ok=True)
    timing = {}
    blocks = {r["block"]: r for r in csv.DictReader(open(src / "blocks.tsv"), delimiter="\t")}
    padded = {}
    with gzip.open(src / "blocks.fa.gz", "rt") as fh:
        for header in fh:
            padded[header[1:].split()[0].rsplit(".b", 1)[1]] = fh.readline().strip().upper()
    tiles = list(csv.DictReader(open(src / "tiles.tsv"), delimiter="\t"))
    rows = np.arange(len(tiles))
    if keep:
        ids = sorted(blocks, key=int)
        rng = np.random.default_rng([20261208, zlib.crc32(species.encode())])
        chosen = set(rng.choice(ids, size=min(int(keep), len(ids)), replace=False).tolist())
        rows = np.array([i for i, t in enumerate(tiles) if t["block"] in chosen])
        tiles = [tiles[i] for i in rows]
    limit = int(os.environ.get("LIMIT", 0))
    if limit:
        tiles, rows = tiles[:limit], rows[:limit]
    np.save(out / "rows.npy", rows)  # the tiles of tiles.tsv these outputs are for
    meta = {}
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
        meta["l13"] = enc.spec()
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
        for k, mine in by.items():
            z[mine] = borzoi_tiles(dense, padded[k], [rel[i] for i in mine]).astype(np.float16)
        np.save(out / "emb_borzoi.npy", z)
        meta["borzoi"] = dense.spec()
        timing["borzoi"] = round(time.time() - t0)
        del dense
        print("BORZOI", z.shape, timing["borzoi"], "s", flush=True)
    if "evo2" in parts:
        t0 = time.time()
        enc = build_encoder(EVO2, device="cuda")
        layers = [int(k) for k in os.environ.get("EVO2_LAYERS", "").split(",") if k]
        if layers:
            for k, x in evo2_layers(enc, seqs, layers).items():
                np.save(out / f"emb_evo2.L{k}.npy", x)
        else:
            x = np.zeros((len(seqs), enc.dim), dtype=np.float16)
            for i in range(0, len(seqs), 2048):
                x[i : i + 2048] = enc.embed(seqs[i : i + 2048])
                if i // 2048 % 4 == 0:
                    print("EVO2", i, "of", len(seqs), round(time.time() - t0), "s", flush=True)
            np.save(out / "emb_evo2.npy", x)
        timing["evo2"] = round(time.time() - t0)
        meta["evo2"] = enc.spec()
        del enc
        print("EVO2", len(seqs), layers or "", timing["evo2"], "s", flush=True)
    if "alphagenome" in parts:
        t0 = time.time()
        dense = build_encoder(ALPHAGENOME, device="cuda")
        z = np.zeros((len(tiles), dense.dim), dtype=np.float16)
        by = {}
        for i, t in enumerate(tiles):
            by.setdefault(t["block"], []).append(i)
        for k, mine in by.items():
            z[mine] = borzoi_tiles(dense, padded[k], [rel[i] for i in mine]).astype(np.float16)
        np.save(out / "emb_alphagenome.npy", z)
        timing["alphagenome"] = round(time.time() - t0)
        meta["alphagenome"] = dense.spec()
        del dense
        print("ALPHAGENOME", z.shape, timing["alphagenome"], "s", flush=True)
    import subprocess

    gpu = subprocess.run(
        ["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"], capture_output=True, text=True
    ).stdout.strip()
    (out / "meta.json").write_text(
        json.dumps({"species": species, "tiles": len(tiles), "seconds": timing, "gpu": gpu, "encoders": meta})
    )
    api.upload_folder(
        repo_id=REPO,
        repo_type="dataset",
        folder_path=str(out),
        path_in_repo=f"lattice_out/{species}{os.environ.get('SUFFIX', '')}",
    )
    print("UPLOADED", species, timing, flush=True)
print("DONE", flush=True)
os._exit(0)  # threads of the JAX runtime can keep the interpreter alive
