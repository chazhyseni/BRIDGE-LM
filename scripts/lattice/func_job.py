"""Embeddings and held-out fold scores for reporter-tested sequences (VISTA, DeepSTARR test chromosome).
usage: func_job.py DATA   (reads DATA/func/windows.tsv.gz, uploads func_out/)"""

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
L13 = {
    "encoder": "generator-v2-1.2b",
    "rc_average": True,
    "revision": "c41b0018da9ee13b9e96ee54647de8da381ccd72",
    "layer": 13,
    "pooling": "last",
}
data = Path(sys.argv[1])
api = HfApi()
out = data / "func_out"
out.mkdir(parents=True, exist_ok=True)
csv.field_size_limit(10**9)
rows = list(csv.DictReader(gzip.open(data / "func" / "windows.tsv.gz", "rt"), delimiter="\t"))
seqs = [r["seq"] for r in rows]
species = np.array([r["species"] for r in rows])


def embed(encoder, s, step=2048):
    return np.concatenate([encoder.embed(s[i : i + step]) for i in range(0, len(s), step)])


print(len(rows), "windows", flush=True)
timing = {}
t0 = time.time()
enc = build_encoder(L13, device="cuda")
x = embed(enc, seqs)
np.save(out / "emb_l13.npy", x.astype(np.float16))
del enc
timing["l13"] = round(time.time() - t0)
print("L13", x.shape, timing["l13"], "s", flush=True)
for feature in ("enhancer", "open_chromatin"):
    p = np.full(len(rows), np.nan, dtype=np.float32)
    for sp in sorted(set(species)):
        fold = f"{feature}.{sp}"
        t0 = time.time()
        local = snapshot_download(REPO, repo_type="dataset", local_dir=str(data), allow_patterns=[f"ft/{fold}/*"])
        det = Detector.load(str(Path(local) / "ft" / fold), device="cuda")
        m = np.flatnonzero(species == sp)
        p[m] = det.probe.predict_proba(embed(det.encoder, [seqs[i] for i in m]))[:, det.probe.classes.index(feature)]
        del det
        timing[fold] = round(time.time() - t0)
        print("FOLD", fold, len(m), timing[fold], "s", flush=True)
    np.save(out / f"ft_{feature}.npy", p)
(out / "meta.json").write_text(json.dumps({"windows": len(rows), "seconds": timing, "l13": L13}))
api.upload_folder(repo_id=REPO, repo_type="dataset", folder_path=str(out), path_in_repo="func_out")
print("UPLOADED", timing, "DONE", flush=True)
