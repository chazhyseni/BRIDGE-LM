"""Reporter-tested sequences as 500 bp windows: VISTA elements (active or tested inactive) and the DeepSTARR test set.
Reads func/vista_experiments.tsv.gz (VISTA data repository) and func/deepstarr_Sequences_Test.fa with
func/deepstarr_Sequences_activity_Test.txt (Zenodo record 5502060).
usage: func_windows.py -> func/windows.tsv.gz, func/vista_elements.tsv, func/deepstarr_elements.tsv"""

import collections
import csv
import gzip

import leval as L

csv.field_size_limit(10**9)
FUNC = L.BENCH / "func"
WINDOW, STEP, FLANK = 500, 250, 500  # `context` is the window with up to FLANK bp of its element on each side

# VISTA: reference alleles of human and mouse elements tested at embryonic day 11.5; an element whose
# experiments disagree is dropped.
keep = {}
for r in csv.DictReader(gzip.open(FUNC / "vista_experiments.tsv.gz", "rt"), delimiter="\t"):
    tested = r["curation_status"] in ("positive", "negative")
    if r["organism"] not in ("Human", "Mouse") or r["allele_id"] != "0" or r["stage"] != "e11.5" or not tested:
        continue
    seq = r["seq"].upper()
    if not seq or set(seq) - set("ACGTN"):
        continue
    k = r["vista_id"]
    if k in keep and keep[k] is not None and keep[k][1] != r["curation_status"]:
        keep[k] = None
    elif k not in keep:
        keep[k] = (r["organism"].lower(), r["curation_status"], seq, r["tissue"], r["coord"], r["assembly"])
keep = {k: v for k, v in keep.items() if v}
print("VISTA elements", len(keep), collections.Counter((v[0], v[1]) for v in keep.values()))

with gzip.open(FUNC / "windows.tsv.gz", "wt") as out:
    out.write("set\tid\tspecies\tlabel\twindow\tseq\tcontext\n")
    with open(FUNC / "vista_elements.tsv", "w") as el:
        el.write("id\tspecies\tlabel\tlength\ttissue\tcoord\tassembly\n")
        for k, (sp, label, seq, tissue, coord, assembly) in keep.items():
            el.write(f"{k}\t{sp}\t{label}\t{len(seq)}\t{tissue}\t{coord}\t{assembly}\n")
            last = len(seq) - WINDOW
            starts = [0] if last <= 0 else sorted(set(range(0, last, STEP)) | {last})
            for i, a in enumerate(starts):
                context = seq[max(0, a - FLANK) : a + WINDOW + FLANK]
                out.write(f"vista\t{k}\t{sp}\t{label}\t{i}\t{seq[a : a + WINDOW]}\t{context}\n")
    # DeepSTARR: held-out chromosome arm, forward strand only (the file also holds reverse complements).
    activity = [x.split("\t") for x in open(FUNC / "deepstarr_Sequences_activity_Test.txt").read().splitlines()[1:]]
    with open(FUNC / "deepstarr_Sequences_Test.fa") as fh, open(FUNC / "deepstarr_elements.tsv", "w") as el:
        el.write("id\tclass\tdev\thk\n")
        for i, header in enumerate(fh):
            seq = fh.readline().strip().upper()
            name = header[1:].strip()
            part = name.split("_")
            if part[3] != "+":
                continue
            kind = "_".join(part[4:])
            el.write(f"{name}\t{kind}\t{activity[i][0]}\t{activity[i][1]}\n")
            out.write(f"deepstarr\t{name}\tfly\t{kind}\t0\t{seq}\t{seq}\n")
