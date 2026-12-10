"""Frozen GENERator vectors of DeepSTARR training and validation sequences (fly S2 cells, Zenodo record 5502060),
for a probe trained on measured enhancer activity (lactivity.py).
usage: activity_job.py DATA   (uploads activity_out/{train,val}.tsv.gz and emb_{train,val}.npy)
env: BRIDGE_BENCH_REPO, TRAIN (number of training sequences drawn at random, default 100000)"""

import csv
import gzip
import os
import sys
import urllib.request
from pathlib import Path

import numpy as np
from huggingface_hub import HfApi

from bridge.encoders import build_encoder

ZENODO = "https://zenodo.org/records/5502060/files/"
L13 = {
    "encoder": "generator-v2-1.2b",
    "rc_average": True,
    "revision": "c41b0018da9ee13b9e96ee54647de8da381ccd72",
    "layer": 13,
    "pooling": "last",
}
data = Path(sys.argv[1])
out = data / "activity_out"
out.mkdir(parents=True, exist_ok=True)
encoder = build_encoder(L13, device="cuda")
for split, keep in (("Train", int(os.environ.get("TRAIN", 100000))), ("Val", 0)):
    for name in (f"Sequences_{split}.fa", f"Sequences_activity_{split}.txt"):
        urllib.request.urlretrieve(ZENODO + name, data / name)
    lines = (data / f"Sequences_{split}.fa").read_text().split()
    ids, seqs = [x[1:] for x in lines[0::2]], [x.upper() for x in lines[1::2]]
    activity = list(csv.DictReader(open(data / f"Sequences_activity_{split}.txt"), delimiter="\t"))
    assert len(ids) == len(seqs) == len(activity)
    rows = [i for i, name in enumerate(ids) if name.split("_")[3] == "+"]  # the file repeats each as its reverse
    if keep and keep < len(rows):
        rows = sorted(np.random.default_rng(0).choice(rows, size=keep, replace=False).tolist())
    x = np.concatenate([encoder.embed([seqs[i] for i in rows[k : k + 2048]]) for k in range(0, len(rows), 2048)])
    np.save(out / f"emb_{split.lower()}.npy", x.astype(np.float16))
    with gzip.open(out / f"{split.lower()}.tsv.gz", "wt") as fh:
        fh.write("id\tdev\thk\n")
        for i in rows:
            fh.write(f"{ids[i]}\t{activity[i]['Dev_log2_enrichment']}\t{activity[i]['Hk_log2_enrichment']}\n")
    print(split, len(rows), "of", len(ids) // 2, x.shape, flush=True)
HfApi().upload_folder(
    repo_id=os.environ["BRIDGE_BENCH_REPO"], repo_type="dataset", folder_path=str(out), path_in_repo="activity_out"
)
print("DONE", flush=True)
