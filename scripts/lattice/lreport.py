"""Markdown tables for docs/results.md from results.json, compare.json, results_sealed.json and
compare_sealed.json.
usage: lreport.py -> report.md"""

import json

import leval as L

dev = json.load(open(L.ROOT / "results.json"))
pairs_dev = json.load(open(L.ROOT / "compare.json"))
sealed = json.load(open(L.ROOT / "results_sealed.json")) if (L.ROOT / "results_sealed.json").exists() else {}
pairs_sealed = json.load(open(L.ROOT / "compare_sealed.json")) if (L.ROOT / "compare_sealed.json").exists() else {}
out = []
NAME = {
    "human": "human",
    "mouse": "mouse",
    "rat": "rat",
    "zebrafish": "zebrafish",
    "fly": "fly",
    "worm": "worm",
    "arabidopsis": "*Arabidopsis*",
    "budding_yeast": "budding yeast",
    "cattle": "cattle",
    "nematostella": "*Nematostella*",
    "candida": "*Candida*",
}
NEW, OLD = "fine-tuned, tile tables", "fine-tuned GENERator"
STARTS = [
    ("G+C", "G+C"),
    ("Probe, frozen language model", "probe l13"),
    ("Probe, language and track model", "probe l13+borzoi"),
    ("Detector", NEW),
    ("Predicted gene start", "predicted gene start"),
    ("Detectors and predicted genes", "stack ft2+geo"),
    ("Annotated start", "annotated start"),
    ("Detectors and annotation", "stack ft2+annot"),
]
DISTAL = [
    ("G+C", "G+C"),
    ("Probe, frozen language model", "probe l13"),
    ("Probe, language and track model", "probe l13+borzoi"),
    ("Detector", NEW),
    ("Detectors and predicted genes", "stack ft2+geo"),
]
CANDIDATES = [
    ("G+C", "G+C"),
    ("Probe on reference tables, language and track model", "probe l13+borzoi"),
    ("Probe on candidates, language model", "lattice-trained l13"),
    ("Probe on candidates, language and track model", "lattice-trained l13+borzoi"),
    ("Detector", NEW),
    ("Detectors and predicted genes", "stack ft2+geo"),
]


def table(title, res, species, target, cols, ci=(), mean=True):
    out.append(f"\n{title}\n")
    out.append("| Species | Random | " + " | ".join(n for n, _ in cols) + " |")
    out.append("| --- | ---: | " + " | ".join("---:" for _ in cols) + " |")
    rows = [sp for sp in species if f"{target}|G+C" in res.get(sp, {})]
    for sp in rows:
        cells = []
        for n, m in cols:
            v = res[sp].get(f"{target}|{m}")
            cells.append(
                "–" if v is None else f"{v['ap']:.2f} ({v['lo']:.2f}–{v['hi']:.2f})" if n in ci else f"{v['ap']:.2f}"
            )
        out.append(f"| {NAME[sp]} | {res[sp][f'{target}|G+C']['prevalence']:.3f} | " + " | ".join(cells) + " |")
    if mean and len(rows) > 1:
        cells = []
        for _, m in cols:
            v = [res[sp].get(f"{target}|{m}", {}).get("ap") for sp in rows]
            cells.append("–" if None in v else f"{sum(v) / len(v):.2f}")
        out.append("| **mean** | | " + " | ".join(f"**{c}**" for c in cells) + " |")


def differences(title, pairs, wanted):
    out.append(f"\n{title}\n")
    out.append("| Comparison | Mean difference | Above zero | Below zero | Per species |")
    out.append("| --- | ---: | ---: | ---: | --- |")
    for label, key in wanted:
        p = pairs.get(key)
        if not p:
            continue
        sp = p["species"]
        up, down = sum(v["lo"] > 0 for v in sp.values()), sum(v["hi"] < 0 for v in sp.values())
        per = ", ".join(f"{NAME[s]} {v['a'] - v['b']:+.2f}" for s, v in sp.items())
        mean = f"{p['mean']:+.3f} ({p['lo']:+.3f} to {p['hi']:+.3f})"
        out.append(f"| {label} | {mean} | {up} of {len(sp)} | {down} of {len(sp)} | {per} |")


START_PAIRS = [
    ("detector, minus the same model fine-tuned on centred windows", f"{NEW} | {OLD}"),
    ("detector, minus probe on the frozen language model", f"{NEW} | probe l13"),
    ("detector, minus probe on language and track model", f"{NEW} | probe l13+borzoi"),
    ("three detectors combined, minus detector", f"stack ft2 | {NEW}"),
    ("detectors and predicted genes, minus detector", f"stack ft2+geo | {NEW}"),
    ("detectors and predicted genes, minus predicted gene start", "stack ft2+geo | predicted gene start"),
    ("detectors and predicted genes, minus gene models alone", "stack ft2+geo | stack geo"),
    ("detectors and annotation, minus detector", f"stack ft2+annot | {NEW}"),
    ("detectors and annotation, minus annotated start", "stack ft2+annot | annotated start"),
    ("detectors and annotation, minus annotation alone", "stack ft2+annot | stack annot"),
    ("adding frozen probes and the track model to detectors and predicted genes", "stack seq2+geo | stack ft2+geo"),
]
OTHER_PAIRS = [
    ("detector, minus the same model fine-tuned on centred windows", f"{NEW} | {OLD}"),
    ("detector, minus probe on the frozen language model", f"{NEW} | probe l13"),
    ("detector, minus probe on language and track model", f"{NEW} | probe l13+borzoi"),
    ("detector, minus probe on candidates, language model", f"{NEW} | lattice-trained l13"),
    ("probe on candidates, language and track model, minus detector", f"lattice-trained l13+borzoi | {NEW}"),
    ("detector, minus G+C", f"{NEW} | G+C"),
    ("three detectors combined, minus detector", f"stack ft2 | {NEW}"),
    ("detectors and predicted genes, minus detector", f"stack ft2+geo | {NEW}"),
    ("detectors, frozen probes and track model combined, minus detector", f"stack seq2 | {NEW}"),
]
ci = ("Detector", "Detectors and predicted genes", "Detectors and annotation")
for res, pairs, species, tag in (
    (dev, pairs_dev, L.SPECIES, "development"),
    (sealed, pairs_sealed, L.SEALED, "sealed"),
):
    if not res:
        continue
    table(f"Transcription starts, {tag} species", res, species, "tss", STARTS, ci)
    if tag == "sealed":
        table("Every measured start, sealed species", res, species, "tss_all", STARTS, ci)
    table(f"Accessible chromatin on distal tiles, {tag} species", res, species, "open_distal", DISTAL, ci)
    table(f"Accessible chromatin on all tiles, {tag} species", res, species, "open", DISTAL, ci)
    table(f"Enhancer candidates on distal tiles, {tag} species", res, species, "enh_distal", CANDIDATES, ci, mean=False)
    for target, wanted in (
        ("tss", START_PAIRS),
        ("tss_all", START_PAIRS),
        ("open_distal", OTHER_PAIRS),
        ("enh_distal", OTHER_PAIRS),
    ):
        if target in pairs:
            p = pairs[target].get("pairs", pairs[target])
            differences(f"Differences in average precision, {target}, {tag} species", p, wanted)
open(L.ROOT / "report.md", "w").write("\n".join(out) + "\n")
print("\n".join(out))
