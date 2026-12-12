"""Reporter-tested sequences scored by the detectors fine-tuned on the tile tables (ft2_job.py): every window by
the fold that held out the species the sequence comes from.
usage: func2_job.py DATA   (reads DATA/func/windows.tsv.gz and the folds of TAG on the Hub, uploads
       func_out/TAG_FEATURE.npy)   env: BRIDGE_BENCH_REPO, TAG (default ft2c), FOLDS (species=fold,...),
       FLANK=0 (the detectors read the window alone; by default each window is scored with the part of its
       element around it, as detectors that read flanks need)
"""

import csv
import gzip
import os
import sys
from pathlib import Path

import numpy as np
import torch
from huggingface_hub import HfApi, snapshot_download

from bridge import Detector

csv.field_size_limit(10**9)
REPO, TAG = os.environ["BRIDGE_BENCH_REPO"], os.environ.get("TAG", "ft2c")
FOLDS = dict(x.split("=") for x in os.environ.get("FOLDS", "human=human+fly,fly=human+fly,mouse=mouse+worm").split(","))
data = Path(sys.argv[1])
out = data / "func_out"
out.mkdir(parents=True, exist_ok=True)
rows = list(csv.DictReader(gzip.open(data / "func" / "windows.tsv.gz", "rt"), delimiter="\t"))
seqs = [r["seq" if os.environ.get("FLANK") == "0" else "context"] for r in rows]
species = np.array([r["species"] for r in rows])
for feature in ("enhancer", "open_chromatin"):
    p = np.full(len(rows), np.nan, dtype=np.float32)
    for fold in sorted(set(FOLDS.values())):
        name = f"{feature}.{fold}"
        local = snapshot_download(REPO, repo_type="dataset", local_dir=str(data), allow_patterns=[f"{TAG}/{name}/*"])
        det = Detector.load(str(Path(local) / TAG / name), device="cuda")
        m = np.flatnonzero(np.isin(species, [s for s, f in FOLDS.items() if f == fold]))
        col = det.probe.classes.index(feature)
        with torch.autocast("cuda", dtype=torch.bfloat16):
            for i in range(0, len(m), 4096):
                part = m[i : i + 4096]
                p[part] = det.probe.predict_proba(det.encoder.embed([seqs[j] for j in part]))[:, col]
        del det
        print("FOLD", name, len(m), flush=True)
    np.save(out / f"{TAG}_{feature}.npy", p)
HfApi().upload_folder(repo_id=REPO, repo_type="dataset", folder_path=str(out), path_in_repo="func_out")
print("DONE", flush=True)
