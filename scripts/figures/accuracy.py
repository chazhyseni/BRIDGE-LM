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
    ("Tested with the species and one partner species left out of training", LEAVE_ONE_OUT),
    ("Never used in training", INDEPENDENT),
    ("Never used in training; also not in the language model's own training data,\n"
     "as far as its species list shows", UNSEEN),
]
PREDICTED = "#f2b279"
BASELINE = "#aab3bd"
BAR = 0.25
XLABEL = "share of the top-ranked tiles that experiments label positive"
SELECTION = (
    "Take as many top-scoring 500 bp tiles as experiments label positive; a bar shows what share are positive.\n"
    "The black tick and the right-hand column show what a random pick would score."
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
        top -= 0.65 + 0.45 * title.count("\n")
        ax.text(0, top + 0.4, title, ha="left", va="bottom", fontsize=9, color=S.MUTED)
        for sp in present:
            top -= 1.0
            y[sp] = top + 0.5
        top -= 0.25
    ax.set_yticks([y[s] for s in y], [S.species_label(s) for s in y])
    ax.set_ylim(top, 0)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 20, 40, 60, 80, 100], ["0%", "20%", "40%", "60%", "80%", "100%"])
    ax.grid(axis="x", color=S.LINE, lw=0.5, alpha=0.7)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(XLABEL, fontsize=9, labelpad=8)
    ax.text(1.04, 1.015, "Random\npick", transform=ax.transAxes, ha="center", fontsize=9)
    return y, -top


def percent(value):
    """Use the same percentage precision as the README tables."""
    return f"{100 * value:.1f}%" if value < 0.1 else f"{100 * value:.0f}%"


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
        Line2D([], [], color=S.INK, marker="|", ms=10, ls="", label="what a random pick would score"),
        Line2D([], [], color=S.INK, lw=0.8, label="95% interval"),
    ]


def headline(fig, text):
    fig.text(0.02, 0.985, text, ha="left", va="top", fontsize=11, fontweight="bold", linespacing=1.3)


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
    headline(
        fig,
        "Of the tiles the detector ranks highest, 30% to 87% hold a true start site;\n"
        "a random pick gives 0.2% to 24%. An existing annotation raises this\n"
        "in eleven of fourteen species.",
    )
    fig.text(0.02, 0.905, SELECTION, va="top", fontsize=9, linespacing=1.4)
    fig.legend(handles=[
        Patch(color=S.DETECTOR, label="BRIDGE-LM detector"),
        Patch(color=PREDICTED, label="Three detectors + predicted genes"),
        Patch(color=S.COMBINED, label="Three detectors + existing annotation"),
        *keys(),
    ], loc="upper left", bbox_to_anchor=(0.01, 0.855), ncol=2, fontsize=9)
    fig.subplots_adjust(top=0.75, left=0.22, right=0.88, bottom=0.07)
    S.save(fig, "accuracy-start-sites")


def distal(res):
    panels = [
        (
            "Far from gene starts, 12% to 70% of the top-ranked tiles are accessible chromatin,\n"
            "against 0.5% to 17% for a random pick. The sea anemone is the exception:\n"
            "2.2%, the random level.",
            "open_distal", LEAVE_ONE_OUT + INDEPENDENT + UNSEEN[:2],
        ),
        (
            "Far from gene starts, 28% to 71% of the top-ranked tiles hold enhancer candidates;\n"
            "a random pick gives 0.6% to 53% in the eight species with data.",
            "enh_distal", [s for s in LEAVE_ONE_OUT if s != "budding_yeast"] + ["cattle"],
        ),
    ]
    fig, axes = plt.subplots(2, 1, figsize=(8.8, 16.4), gridspec_kw={"height_ratios": [16, 11]})
    for ax, (title, target, species) in zip(axes, panels):
        y, _ = layout(ax, species)
        for sp in species:
            r = res[sp]
            bars(ax, y[sp], [
                (r[f"{target}|{DETECTOR}"], S.DETECTOR, True),
                (r[f"{target}|G+C"], BASELINE, False),
            ])
        ax.text(-0.30, 1.15, title, transform=ax.transAxes, ha="left", va="bottom",
                fontsize=11, fontweight="bold", linespacing=1.3)
        ax.text(-0.30, 1.13, SELECTION, transform=ax.transAxes, ha="left", va="top",
                fontsize=9, linespacing=1.4)
    axes[0].legend(handles=[
        Patch(color=S.DETECTOR, label="BRIDGE-LM detector"),
        Patch(color=BASELINE, label="G+C content of the tile, used as a score"),
        *keys(),
    ], loc="upper left", bbox_to_anchor=(-0.30, 1.08), ncol=2, fontsize=9)
    fig.text(
        0.02, 0.012,
        "Enhancer candidates: budding yeast, not measured; sea anemone, Candida yeast, marine annelid,\n"
        "tunicate and green alga, no reference. The green alga has no accessibility reference either.",
        fontsize=9, va="bottom", linespacing=1.4,
    )
    fig.subplots_adjust(top=0.84, left=0.22, right=0.88, bottom=0.07, hspace=0.45)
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
    headline(
        fig,
        "Fine-tuned BRIDGE-LM ranks start sites best in all eleven species;\n"
        "for other targets, the best model depends on the species.",
    )
    fig.text(
        0.02, 0.94,
        "AP measures ranking quality, 0 to 1; higher is better. All columns score the same test tiles: those Evo 2\n"
        "could score, so values differ slightly from docs/results.md.\n"
        "This is not a controlled comparison: training data, species left out and sequence context differ.\n"
        "Borzoi and AlphaGenome learned from human and mouse assays.",
        va="top", fontsize=9, linespacing=1.4,
    )
    for ax, (title, target) in zip(axes, panels):
        for i, sp in enumerate(species):
            row = i + 0.8 + (0.8 if sp in INDEPENDENT else 0)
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
        ax.add_patch(Rectangle((0.5, 0.3), 1, 8, fc="none", ec=S.DETECTOR, lw=1.1))
        ax.add_patch(Rectangle((0.5, 9.1), 1, 3, fc="none", ec=S.DETECTOR, lw=1.1))
        ax.text(3.5, -2.0, "Encoders kept fixed; only the linear scorer is trained", ha="center", fontsize=10)
        ax.plot([1.6, 5.4], [-1.65] * 2, color=S.MUTED, lw=0.7, clip_on=False)
        ax.text(-0.5, -0.1, "Tested with the species left out; detector also leaves out one partner",
                ha="left", va="center", fontsize=9, color=S.MUTED)
        ax.text(-0.5, 8.6, "Never used in training", ha="left", va="center", fontsize=9, color=S.MUTED)
        ax.set_xlim(-0.6, 5.6)
        ax.set_ylim(12.2, -0.5)
        ax.set_xticks(range(6), ["Random AP"] + [label for _, label in models], fontsize=9)
        ax.xaxis.tick_top()
        ax.tick_params(axis="x", length=0, pad=9)
        ax.set_yticks([i + 0.8 + (0.8 if sp in INDEPENDENT else 0) for i, sp in enumerate(species)],
                     [S.species_label(s) for s in species], fontsize=10)
        ax.set_title(f"{title}: AP on the same test tiles", pad=58, fontsize=11, fontweight="bold")
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.text(
        0.02, 0.012,
        "Bold is the largest score in a row, not necessarily a reliable difference.\n"
        "Enhancer candidates: budding yeast, not measured; sea anemone and Candida yeast, no reference.",
        fontsize=9, va="bottom", linespacing=1.4,
    )
    fig.subplots_adjust(left=0.23, right=0.98, top=0.84, bottom=0.065, hspace=0.49)
    S.save(fig, "accuracy-encoders")


if __name__ == "__main__":
    S.apply()
    results = load()
    start_sites(results)
    distal(results)
    encoders()
