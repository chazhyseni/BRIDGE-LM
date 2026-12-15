"""Tile-ranking figures from the existing lattice result files.

The bar figures show top-ranked share, not average precision or BED-call precision.
The encoder comparison shows average precision on the common Evo 2 subset.

BRIDGE_BENCH=<working directory> python scripts/figures/accuracy.py
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib.pyplot as plt
import style as S
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

ROOT = Path(os.environ.get("BRIDGE_BENCH", "bench")) / "lattice"
LEAVE_ONE_OUT = ["human", "mouse", "rat", "zebrafish", "fly", "worm", "arabidopsis", "budding_yeast"]
INDEPENDENT = ["cattle", "nematostella", "candida"]
UNSEEN = ["dimorphilus", "oikopleura", "klebsormidium"]
DETECTOR = "fine-tuned, tile tables"
GROUPS = [
    ("Cross-validation species: detector pair excluded", LEAVE_ONE_OUT),
    ("Independent test species: no fitting labels", INDEPENDENT),
    ("Additional tests: species absent from pre-training", UNSEEN),
]
PREDICTED = "#f2b279"
BASELINE = "#aab3bd"
BAR = 0.25
XLABEL = "Top-ranked share: reference-labelled tiles in the selected set, %; higher is better"
SELECTION = (
    "Select the N highest-scoring tiles; N is the number of reference-positive tiles.\n"
    "Random ranking gives the labelled percentage of all scored tiles. Each tile spans 500 bp."
)


def load():
    return json.load(open(ROOT / "top_reading.json"))


def layout(ax, species):
    """Keep every species and comparator on a shared percentage scale."""
    y, top = {}, 0.0
    for title, members in GROUPS:
        present = [s for s in members if s in species]
        if not present:
            continue
        top -= 0.65
        ax.text(0, top + 0.12, title, ha="left", va="bottom", fontsize=9, color=S.MUTED)
        for sp in present:
            top -= 1.0
            y[sp] = top + 0.5
        top -= 0.25
    ax.set_yticks([y[s] for s in y], [S.species_label(s) for s in y])
    ax.set_ylim(top, 0)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 20, 40, 60, 80, 100], ["0", "20", "40", "60", "80", "100"])
    ax.grid(axis="x", color=S.LINE, lw=0.5, alpha=0.7)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(XLABEL, fontsize=9, labelpad=8)
    ax.text(1.04, 1.015, "Random\nranking, %", transform=ax.transAxes, ha="center", fontsize=9)
    return y, -top


def percent(value):
    """Direct labels retain small nonzero values."""
    return f"{100 * value:.2g}%"


def bars(ax, y, series):
    """Draw intervals, label the detector, and separate the random reference."""
    first = (len(series) - 1) / 2 * BAR
    for k, (rec, color, focal) in enumerate(series):
        at = y + first - k * BAR
        ax.barh(at, 100 * rec["top"], height=BAR * 0.80, color=color, lw=0, zorder=2)
        if "lo" in rec:
            ax.plot([100 * rec["lo"], 100 * rec["hi"]], [at, at], color=S.INK, lw=0.8, zorder=3)
        if focal:
            # Offset above the bar end so the interval never runs through the number.
            ax.annotate(
                percent(rec["top"]), (100 * rec["top"], at), xytext=(3, 4),
                textcoords="offset points", ha="left", va="bottom", fontsize=9, color=S.DETECTOR, zorder=5,
                bbox={"fc": S.PAPER, "ec": "none", "pad": 0.2},
            )
    chance = series[0][0]["prevalence"]
    half = len(series) / 2 * BAR
    ax.plot([100 * chance] * 2, [y - half, y + half], color=S.INK, lw=1.4, zorder=4)
    ax.text(1.04, y, percent(chance), transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=9)


def keys():
    return [
        Line2D([], [], color=S.INK, marker="|", ms=10, ls="", label="Random-ranking reference"),
        Line2D([], [], color=S.INK, lw=0.8, label="95% resampling interval"),
    ]


def headline(fig, text):
    fig.text(0.02, 0.985, text, ha="left", va="top", fontsize=11)


def start_sites(res):
    species = LEAVE_ONE_OUT + INDEPENDENT + UNSEEN
    fig, ax = plt.subplots(figsize=(8.8, 11.4))
    y, _ = layout(ax, species)
    for sp in species:
        r = res[sp]
        bars(ax, y[sp], [
            (r[f"tss|{DETECTOR}"], S.DETECTOR, True),
            (r["tss|stack ft2+geo"], PREDICTED, False),
            (r["tss|stack ft2+annot"], S.COMBINED, False),
        ])
    headline(fig, "Start-site ranking beats random ranking in all fourteen tested species")
    fig.text(0.02, 0.945, SELECTION, va="top", fontsize=9)
    fig.legend(handles=[
        Patch(color=S.DETECTOR, label="Detector alone; endpoint values in blue"),
        Patch(color=PREDICTED, label="Three-detector combiner + predicted genes"),
        Patch(color=S.COMBINED, label="Three-detector combiner + existing annotation"),
        *keys(),
    ], loc="upper left", bbox_to_anchor=(0.01, 0.902), ncol=1, fontsize=9)
    fig.text(
        0.02, 0.017,
        "Detector: 30% to 87%; random: 0.2% to 24%. "
        "Annotation combiner: higher point estimates in eleven of fourteen.\n"
        "Combiners also use sequence descriptors. Cross-fitting excludes the test species from trees;\n"
        "other species' upstream detectors can include it. "
        "Intervals resample blocks or qualifying sequences, not runs.\n"
        "Benchmark tile rankings, not AP or merged BED-call precision. Reference matches are not proof of activity.",
        fontsize=9, va="bottom", linespacing=1.4,
    )
    fig.subplots_adjust(top=0.77, left=0.22, right=0.88, bottom=0.15)
    S.save(fig, "accuracy-start-sites")


def distal(res):
    panels = [
        ("Distal accessibility varies by species", "open_distal", LEAVE_ONE_OUT + INDEPENDENT + UNSEEN[:2]),
        ("Distal enhancer-candidate rankings cover eight species", "enh_distal",
         [s for s in LEAVE_ONE_OUT if s != "budding_yeast"] + ["cattle"]),
    ]
    fig, axes = plt.subplots(2, 1, figsize=(8.8, 16.4), gridspec_kw={"height_ratios": [16, 11]})
    headline(fig, "Distal tile-ranking performance depends on the species and target")
    fig.text(0.02, 0.96, SELECTION, va="top", fontsize=9)
    fig.text(
        0.02, 0.925,
        "Distal tiles lie more than 1 kb from every reference start and every annotated transcript start.",
        fontsize=9,
    )
    fig.legend(handles=[
        Patch(color=S.DETECTOR, label="Detector; endpoint values in blue"),
        Patch(color=BASELINE, label="Rank by G+C alone"),
        *keys(),
    ], loc="upper left", bbox_to_anchor=(0.01, 0.913), ncol=2, fontsize=9)
    for ax, (title, target, species) in zip(axes, panels):
        y, _ = layout(ax, species)
        for sp in species:
            r = res[sp]
            bars(ax, y[sp], [
                (r[f"{target}|{DETECTOR}"], S.DETECTOR, True),
                (r[f"{target}|G+C"], BASELINE, False),
            ])
        ax.set_title(title, fontsize=11, fontweight="normal", pad=25)
    fig.text(
        0.02, 0.012,
        "Accessibility: detector enrichment is 3 to 62 times random in twelve of thirteen species;\n"
        "sea-anemone accessibility is near random. G+C leads in Candida yeast and tunicate.\n"
        "Enhancer candidates: budding yeast not measured; sea anemone and Candida yeast have no reference.\n"
        "Additional species: enhancer candidates not measured. Green alga: accessibility not measured.\n"
        "Enhancer labels are chromatin-derived candidates, not measured activity. "
        "Random levels use each target's tiles.\n"
        "Intervals resample blocks or qualifying sequences, not runs. Tile rankings are not AP or BED-call precision.",
        fontsize=9, va="bottom", linespacing=1.4,
    )
    fig.subplots_adjust(top=0.84, left=0.22, right=0.88, bottom=0.13, hspace=0.30)
    S.save(fig, "accuracy-distal")


def encoders():
    """Stack the three AP tables so each remains readable at README width."""
    res = json.load(open(ROOT / "enc_compare.json"))
    species = LEAVE_ONE_OUT + INDEPENDENT
    panels = [("Start sites", "tss"), ("Distal accessible chromatin", "open_distal"),
              ("Distal enhancer candidates", "enh_distal")]
    models = [
        (DETECTOR, "Fine-tuned\nBRIDGE-LM"),
        ("probe l13", "GENERator-v2"),
        ("probe evo2", "Evo 2"),
        ("probe borzoi", "Borzoi"),
        ("probe alphagenome", "AlphaGenome"),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(8.8, 18.6))
    headline(fig, "Start-site detector leads; distal rankings depend on the species")
    fig.text(
        0.02, 0.958,
        "Average precision: AP, 0 to 1; higher is better. AP summarises the whole ranking, not BED calls.\n"
        "All columns use the common Evo 2 subset. Systems differ in training data, exclusions and context;\n"
        "this is not a controlled comparison of encoder choice or fine-tuning.",
        va="top", fontsize=9, linespacing=1.4,
    )
    for ax, (title, target) in zip(axes, panels):
        for i, sp in enumerate(species):
            row = i + (0.65 if sp in INDEPENDENT else 0)
            ax.axhspan(row - 0.47, row + 0.47, color=S.SOFT if i % 2 == 0 else S.PAPER, zorder=0)
            r = res[sp].get(target)
            if r is None or DETECTOR not in r:
                missing = "no reference" if r is None else "not measured"
                for col in range(6):
                    ax.text(col, row, missing, ha="center", va="center", fontsize=8)
                continue
            chance = r[DETECTOR]["npos"] / r[DETECTOR]["n"]
            shown = f"{chance:.3f}" if chance < 0.0095 else f"{chance:.2f}"
            ax.text(0, row, shown, ha="center", va="center", fontsize=10, color=S.MUTED)
            best = max(r[name]["ap"] for name, _ in models if name in r)
            for col, (name, _) in enumerate(models, 1):
                text = f"{r[name]['ap']:.2f}" if name in r else "not measured"
                ax.text(
                    col, row, text, ha="center", va="center", fontsize=10,
                    color=S.DETECTOR if name == DETECTOR else S.INK,
                    fontweight="bold" if name in r and r[name]["ap"] == best else "normal",
                )
        ax.add_patch(Rectangle((0.5, -0.5), 1, 11.65, fc="none", ec=S.DETECTOR, lw=1.1))
        ax.text(3.5, -2.0, "Linear probes on frozen encoders", ha="center", fontsize=10)
        ax.plot([1.6, 5.4], [-1.65] * 2, color=S.MUTED, lw=0.7, clip_on=False)
        ax.set_xlim(-0.6, 5.6)
        ax.set_ylim(11.2, -0.5)
        ax.set_xticks(range(6), ["Random AP"] + [label for _, label in models], fontsize=9)
        ax.xaxis.tick_top()
        ax.tick_params(axis="x", length=0, pad=9)
        ax.set_yticks([i + (0.65 if sp in INDEPENDENT else 0) for i, sp in enumerate(species)],
                     [S.species_label(s) for s in species], fontsize=10)
        ax.set_title(f"{title}: AP on the common subset", pad=58, fontsize=11, fontweight="normal")
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.text(
        0.02, 0.012,
        "Bold = highest point estimate, not a resolved difference. Probe = linear model on a frozen encoder.\n"
        "Borzoi and AlphaGenome were pretrained on human/mouse assay tracks; those rows are not clean transfer tests.\n"
        "Detector refits exclude species pairs; probes exclude species singly. "
        "Rows below each gap: independent tests.\n"
        "Subset: 12/45 or 10/20 sampled blocks; both yeast genomes whole. Full-tile results use a larger test set.\n"
        "Enhancer candidates: budding yeast not measured; sea anemone and Candida yeast have no reference.\n"
        "Distal point estimates: assay-trained encoders lead in four mammals; "
        "detector leads in seven of eleven other cases.",
        fontsize=9, va="bottom", linespacing=1.4,
    )
    fig.subplots_adjust(left=0.23, right=0.98, top=0.84, bottom=0.115, hspace=0.49)
    S.save(fig, "accuracy-encoders")


if __name__ == "__main__":
    S.apply()
    results = load()
    start_sites(results)
    distal(results)
    encoders()
