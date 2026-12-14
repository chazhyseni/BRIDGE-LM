"""Fine-tune one fold on the tile tables and score the lattice of the species it held out.

A fold holds out one or two species (`human+fly`); `all` holds out none and gives the detector that is shipped
(the validation species, rat, still only sets its thresholds).
For each feature: `bridge finetune` on DATA/train2c/tables/FEATURE.tsv (flank_tables.py) without the held-out
species, then the detector scores every lattice tile of each held-out species (and of every species in SCORE).
usage: ft2_job.py DATA FOLD   env: FEATURES (comma list), SCORE (extra species to score), TAG (default ft2c),
       EPOCHS (default 3), SEED (default 0), TABLES (directory of the tables under DATA, default train2c/tables),
       FLANK (bp read on each side of a tile, default 500; 0 with TABLES=train2/tables reads the tile alone),
       RANK (LoRA rank, default 16), ALPHA (LoRA alpha, default 32), ADAPT (attention or all, default attention),
       SELECT_BEST=1 (score validation every half epoch and restore the best mean validation average precision),
       BRIDGE_BENCH_REPO (Hub dataset that holds the tables and receives the results),
       TRAINED=1 (score with the detector of this fold already on the Hub),
       SCORE_TAG (prefix of the score files, default TAG; set it when a fold detector scores a species whose
       scores under TAG come from another fold)
"""

import csv
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
import zlib
from pathlib import Path

import numpy as np
import torch
from huggingface_hub import HfApi, snapshot_download
from scipy.stats import spearmanr

from bridge import Detector

csv.field_size_limit(10**9)
REPO, TAG, TILE = os.environ["BRIDGE_BENCH_REPO"], os.environ.get("TAG", "ft2c"), 500
NAME = os.environ.get("SCORE_TAG") or TAG  # prefix of the score files
FLANK = int(os.environ.get("FLANK", 500))  # bases on each side of a tile that the detector also reads
data, fold = Path(sys.argv[1]), sys.argv[2]
held = [] if fold == "all" else fold.split("+")
features = os.environ.get("FEATURES", "promoter,open_chromatin,enhancer").split(",")
api = HfApi()


def tiles_of(species):
    src = data / "lattice" / species
    blocks = {r["block"]: r for r in csv.DictReader(open(src / "blocks.tsv"), delimiter="\t")}
    padded = {}
    with gzip.open(src / "blocks.fa.gz", "rt") as fh:
        for header in fh:
            padded[header[1:].split()[0].rsplit(".b", 1)[1]] = fh.readline().strip().upper()
    out = []
    for t in csv.DictReader(open(src / "tiles.tsv"), delimiter="\t"):
        r = int(t["start"]) - int(blocks[t["block"]]["pad_start"])
        out.append(padded[t["block"]][max(0, r - FLANK) : r + TILE + FLANK])
    assert all(len(s) >= TILE for s in out)
    return out


def score(det, feature, seqs, half=True, step=4096):
    """Probability of the feature per tile; half precision is what the adapter was trained under."""
    col = det.probe.classes.index(feature)
    parts = []
    with torch.autocast("cuda", dtype=torch.bfloat16, enabled=half):
        for i in range(0, len(seqs), step):
            parts.append(det.probe.predict_proba(det.encoder.embed(seqs[i : i + step]))[:, col])
    return np.concatenate(parts).astype(np.float32)


for feature in features:
    t0 = time.time()
    trained = os.environ.get("TRAINED") == "1"
    present = set()
    out = data / "out" / f"{feature}.{fold}"
    if trained:
        snapshot_download(REPO, repo_type="dataset", local_dir=str(data), allow_patterns=[f"{TAG}/{feature}.{fold}/*"])
        out = data / TAG / f"{feature}.{fold}"
    else:
        table = data / os.environ.get("TABLES", "train2c/tables") / f"{feature}.tsv"
        present = {r["species"] for r in csv.DictReader(open(table), delimiter="\t")}
        test = [s for s in held if s in present]
        val = "mouse" if "rat" in held else "rat"
        cmd = ["bridge", "-v", "finetune", "--encoder", "generator-v2-1.2b", "--encoder-option", "layer=13"]
        cmd += ["--encoder-option", "pooling=last", "--prevalence", "0.01"]
        cmd += ["--no-baseline", "--bootstrap", "0", "--epochs", os.environ.get("EPOCHS", "3"), "--out", str(out)]
        cmd += ["--seed", os.environ.get("SEED", "0")]
        for variable, option in (("RANK", "--rank"), ("ALPHA", "--alpha"), ("ADAPT", "--adapt")):
            if os.environ.get(variable):
                cmd += [option, os.environ[variable]]
        if os.environ.get("SELECT_BEST") == "1":
            cmd.append("--select-best")
        if FLANK:  # the tables hold each tile with its flanks; the detector then scans 500 bp windows the same way
            cmd += ["--encoder-option", f"flank={FLANK}"]
        if test:
            cmd += ["--data", str(table), "--val-species", val, "--test-species", ",".join(test)]
        else:  # nothing held out: the validation species sets the thresholds, and the test split, which the
            # command requires, is one chromosome of one training species (a check on seen species, not on transfer)
            rows = list(csv.DictReader(open(table), delimiter="\t"))
            groups = {(r["species"], r["group"]) for r in rows if r["species"] != val}
            spare = min(groups, key=lambda g: zlib.crc32(":".join(g).encode()))
            for r in rows:
                r["split"] = (
                    "val" if r["species"] == val else "test" if (r["species"], r["group"]) == spare else "train"
                )
            table = data / "out" / f"{feature}.{fold}.tsv"
            table.parent.mkdir(parents=True, exist_ok=True)
            with open(table, "w", newline="") as h:
                w = csv.DictWriter(h, fieldnames=list(rows[0]), delimiter="\t")
                w.writeheader()
                w.writerows(rows)
            print("TEST SPLIT", spare, sum(r["split"] == "test" for r in rows), flush=True)
            cmd += ["--data", str(table)]
        out.parent.mkdir(parents=True, exist_ok=True)
        # What training leaves (adapter and output layer) goes to the Hub as soon as it exists, before the
        # evaluation that follows; a rerun of an interrupted job finds it there and evaluates without training.
        kept, remote = ("adapter.npz", "finetune_state.npz"), f"{TAG}/{feature}.{fold}.trained"
        try:
            snapshot_download(REPO, repo_type="dataset", local_dir=str(data), allow_patterns=[f"{remote}/*"])
            if all((data / remote / name).is_file() for name in kept):
                out.mkdir(parents=True, exist_ok=True)
                for name in kept:
                    shutil.copy(data / remote / name, out / name)
                print("RESUMING", feature, fold, flush=True)
        except Exception as error:  # nothing kept from an earlier run
            print("no kept training state:", type(error).__name__, flush=True)
        with open(data / "out" / f"{feature}.{fold}.json", "w") as h:
            process, sent = subprocess.Popen(cmd, stdout=h), (out / "finetune_state.npz").is_file()
            while process.poll() is None:
                time.sleep(20)
                if not sent and (out / "finetune_state.npz").is_file():
                    for name in kept:
                        api.upload_file(
                            repo_id=REPO,
                            repo_type="dataset",
                            path_or_fileobj=str(out / name),
                            path_in_repo=f"{remote}/{name}",
                        )
                    sent = True
                    print("KEPT", feature, fold, round(time.time() - t0), "s", flush=True)
            code = process.returncode
        if code:
            print("FAILED", feature, fold, flush=True)
            continue
        meta = json.loads((out / "probe.json").read_text())
        # a scan of a genome reads this geometry from the detector file, so it has to be the one trained on
        assert meta["window"] == (TILE if FLANK else meta["window"]), meta["window"]
        assert meta["encoder"].get("flank", 0) == FLANK, meta["encoder"]
        print(
            "TRAINED",
            feature,
            fold,
            json.dumps(
                {
                    "val": val,
                    "test": test,
                    "examples": meta["examples"],
                    "finetune": meta["finetune"],
                    "seconds": round(time.time() - t0),
                }
            ),
            flush=True,
        )
        api.upload_folder(
            repo_id=REPO, repo_type="dataset", folder_path=str(out), path_in_repo=f"{TAG}/{feature}.{fold}"
        )
    det = Detector.load(str(out), device="cuda")
    extra = [s for s in os.environ.get("SCORE", "").split(",") if s]
    for species in extra if trained and extra else held + extra:  # a trained fold scores the named species alone
        if feature == "enhancer" and not trained and species in held and species not in present:
            continue  # a held-out species without enhancer labels; a species named in SCORE is always scored
        t1 = time.time()
        seqs = tiles_of(species)
        p = score(det, feature, seqs)
        full = score(det, feature, seqs[:3000], half=False)
        check = {
            "max_abs_difference": float(np.abs(full - p[:3000]).max()),
            "rank_correlation": float(spearmanr(full, p[:3000]).statistic),
        }
        dest = data / "scores" / species
        dest.mkdir(parents=True, exist_ok=True)
        np.save(dest / f"{NAME}_{feature}.npy", p)
        (dest / f"{NAME}_{feature}.json").write_text(
            json.dumps({"fold": fold, "tiles": len(seqs), "half_vs_full": check, "seconds": round(time.time() - t1)})
        )
        api.upload_folder(
            repo_id=REPO,
            repo_type="dataset",
            folder_path=str(dest),
            path_in_repo=f"lattice_out/{species}",
            allow_patterns=[f"{NAME}_{feature}.*"],
        )
        print("SCORED", feature, species, len(seqs), check, round(time.time() - t1), "s", flush=True)
    del det
    torch.cuda.empty_cache()
print("DONE", fold, flush=True)
