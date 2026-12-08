"""Markdown tables for docs/results.md from results.json and compare.json.
usage: lreport.py -> report.md"""

import json

import leval as L

r = json.load(open(L.ROOT / "results.json"))
c = json.load(open(L.ROOT / "compare.json"))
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
}


def cell(sp, target, m, ci=False):
    v = r[sp].get(f"{target}|{m}")
    if v is None:
        return "–"
    return f"{v['ap']:.2f} ({v['lo']:.2f}–{v['hi']:.2f})" if ci else f"{v['ap']:.2f}"


def table(title, target, cols, ci=()):
    out.append(f"\n{title}\n")
    out.append("| Species | Random | " + " | ".join(n for n, _ in cols) + " |")
    out.append("| --- | ---: | " + " | ".join("---:" for _ in cols) + " |")
    for sp in L.SPECIES:
        if f"{target}|G+C" not in r[sp]:
            continue
        out.append(
            f"| {NAME[sp]} | {r[sp][f'{target}|G+C']['prevalence']:.3f} | "
            + " | ".join(cell(sp, target, m, n in ci) for n, m in cols)
            + " |"
        )


def pairs(target, wanted):
    out.append(f"\nDifferences, {target}\n")
    out.append("| Comparison | Mean difference | Species above zero | Species below zero | Per species |")
    out.append("| --- | ---: | ---: | ---: | --- |")
    for label, key in wanted:
        p = c[target]["pairs"].get(key)
        if not p:
            continue
        sp = p["species"]
        up = sum(v["lo"] > 0 for v in sp.values())
        down = sum(v["hi"] < 0 for v in sp.values())
        per = ", ".join(f"{NAME[s]} {v['a'] - v['b']:+.2f}" for s, v in sp.items())
        out.append(
            f"| {label} | {p['mean']:+.3f} ({p['lo']:+.3f} to {p['hi']:+.3f})"
            f" | {up} of {len(sp)} | {down} of {len(sp)} | {per} |"
        )


table(
    "Transcription starts, sequence alone (T0)",
    "tss",
    [
        ("G+C", "G+C"),
        ("6-mer probe", "probe kmer"),
        ("Fine-tuned language model", "fine-tuned GENERator"),
        ("Probe, language model", "probe l13"),
        ("Probe, track model", "probe borzoi"),
        ("Probe, both", "probe l13+borzoi"),
        ("Combined", "stack seq"),
    ],
    ci=("Combined",),
)
table(
    "Transcription starts, with gene models (T1)",
    "tss",
    [
        ("Best sequence input", c["tss"]["best_single_T0"]),
        ("Predicted gene start", "predicted gene start"),
        ("Gene models combined", "stack geo"),
        ("Sequence and predicted genes", "stack seq+geo"),
        ("Annotated start", "annotated start"),
        ("Sequence and annotation", "stack seq+annot"),
    ],
    ci=("Sequence and predicted genes", "Sequence and annotation"),
)
table(
    "Accessible chromatin, distal tiles",
    "open_distal",
    [
        ("G+C", "G+C"),
        ("6-mer probe", "probe kmer"),
        ("Fine-tuned language model", "fine-tuned GENERator"),
        ("Probe, language model", "probe l13"),
        ("Probe, track model", "probe borzoi"),
        ("Probe, both", "probe l13+borzoi"),
        ("Combined", "stack seq"),
    ],
    ci=("Probe, both", "Combined"),
)
table(
    "Enhancer candidates, distal tiles",
    "enh_distal",
    [
        ("G+C", "G+C"),
        ("Fine-tuned language model", "fine-tuned GENERator"),
        ("Probe, both, old labels", "probe l13+borzoi"),
        ("Probe, language model, candidate labels", "lattice-trained l13"),
        ("Probe, both, candidate labels", "lattice-trained l13+borzoi"),
        ("Combined", "stack seq"),
        ("Sequence and predicted genes", "stack seq+geo"),
    ],
    ci=("Probe, both, candidate labels",),
)
for t in ("tss", "open_distal", "enh_distal"):
    b0, b1 = c[t]["best_single_T0"], c[t]["best_single_T1_predicted"]
    pairs(
        t,
        [
            (f"combined sequence inputs, minus best single ({b0})", f"stack seq | {b0}"),
            (
                "combined without the track model, minus the fine-tuned language model",
                "stack seq-noborzoi | fine-tuned GENERator",
            ),
            ("combined without the track model, minus the language-model probe", "stack seq-noborzoi | probe l13"),
            (f"sequence and predicted genes, minus best single ({b1})", f"stack seq+geo | {b1}"),
            ("sequence and predicted genes, minus combined sequence inputs", "stack seq+geo | stack seq"),
            ("sequence and predicted genes, minus gene models combined", "stack seq+geo | stack geo"),
            ("sequence and predicted genes, minus predicted gene start", "stack seq+geo | predicted gene start"),
            ("sequence and annotation, minus annotated start", "stack seq+annot | annotated start"),
            ("sequence and annotation, minus annotation combined", "stack seq+annot | stack annot"),
            ("language-model probe, minus fine-tuned language model", "probe l13 | fine-tuned GENERator"),
            ("probe trained on candidates, minus table probe", "lattice-trained l13 | probe l13"),
            (
                "probe trained on candidates, minus fine-tuned language model",
                "lattice-trained l13 | fine-tuned GENERator",
            ),
            ("adding the track model to the candidate probe", "lattice-trained l13+borzoi | lattice-trained l13"),
        ],
    )
    out.append(
        f"\nmean AP of single sequence inputs ({t}): "
        + ", ".join(f"{k} {v:.3f}" for k, v in c[t]["single_mean_ap"].items())
    )
open(L.ROOT / "report.md", "w").write("\n".join(out) + "\n")
print("\n".join(out))
