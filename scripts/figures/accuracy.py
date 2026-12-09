"""Accuracy figures of the README and docs/results.md, drawn from the result files of scripts/lattice.

BRIDGE_BENCH=<working directory> python scripts/figures/accuracy.py
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib.pyplot as plt
import style as S
from matplotlib.lines import Line2D

ROOT = Path(os.environ.get("BRIDGE_BENCH", "bench")) / "lattice"
LEAVE_ONE_OUT = ["human", "mouse", "rat", "zebrafish", "fly", "worm", "arabidopsis", "budding_yeast"]
INDEPENDENT = ["cattle", "nematostella", "candida"]
DETECTOR = "fine-tuned, tile tables"
EXPOSED = {"human", "mouse"}  # Borzoi was trained on assays of these two


def load():
    res = json.load(open(ROOT / "results.json"))
    res.update(json.load(open(ROOT / "results_sealed.json")))
    return res


def rows(ax, species):
    """One row per species, top to bottom, with a gap between the two groups of test species."""
    y = {}
    for k, sp in enumerate(species):
        y[sp] = -k - (0.8 if sp in INDEPENDENT else 0)
    ax.set_yticks([y[s] for s in species], [S.species_label(s) for s in species])
    ax.set_ylim(min(y.values()) - 0.7, 0.7)
    ax.set_xlim(-0.02, 1.0)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.grid(axis="x", color=S.LINE, lw=0.5, alpha=0.7)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    for sp in species:
        ax.axhline(y[sp], color=S.SOFT, lw=7, zorder=0)
    return y


def mark(ax, rec, y, color, *, marker="o", filled=True, interval=False, size=6.5, z=3):
    if rec is None:
        return
    if interval and "lo" in rec:
        ax.plot([rec["lo"], rec["hi"]], [y, y], color=color, lw=1.6, alpha=0.45, zorder=z - 1, solid_capstyle="butt")
    ax.plot(rec["ap"], y, marker, ms=size, mfc=color if filled else S.PAPER, mec=color, mew=1.3, zorder=z)


def chance(ax, rec, y):
    ax.plot([rec["prevalence"]] * 2, [y - 0.3, y + 0.3], color=S.MUTED, lw=1.4, zorder=2)


def group_labels(ax, y):
    ax.text(1.0, y["human"] + 0.55, "left out of training in turn", ha="right", va="bottom", fontsize=8, color=S.MUTED)
    ax.text(1.0, y["cattle"] + 0.55, "never in training", ha="right", va="bottom", fontsize=8, color=S.MUTED)


def start_sites(res):
    species = LEAVE_ONE_OUT + INDEPENDENT
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.9), sharey=True, gridspec_kw={"wspace": 0.06})
    panels = [
        ("Genes predicted from the assembly", "predicted gene start", "stack ft2+geo"),
        ("An existing gene annotation", "annotated start", "stack ft2+annot"),
    ]
    for ax, (title, alone, joined) in zip(axes, panels):
        y = rows(ax, species)
        for sp in species:
            r = res[sp]
            det, comb = r[f"tss|{DETECTOR}"], r[f"tss|{joined}"]
            chance(ax, det, y[sp])
            ax.annotate(
                "",
                xy=(comb["ap"], y[sp]),
                xytext=(det["ap"], y[sp]),
                zorder=2,
                arrowprops={"arrowstyle": "-", "color": S.LINE, "lw": 2.2},
            )
            mark(ax, r[f"tss|{alone}"], y[sp], S.GENES, marker="D", filled=False, size=5.5)
            mark(ax, det, y[sp], S.DETECTOR)
            mark(ax, comb, y[sp], S.COMBINED, interval=True, size=7.5, z=4)
        ax.set_title(title, pad=14)
        ax.set_xlabel("average precision  (1 = perfect ranking)")
        group_labels(ax, y)
    handles = [
        Line2D([], [], color=S.MUTED, marker="|", ms=9, mew=1.4, ls="", label="random ranking"),
        Line2D(
            [],
            [],
            color=S.GENES,
            marker="D",
            ms=5.5,
            mfc=S.PAPER,
            mew=1.3,
            ls="",
            label="distance to the nearest gene start alone",
        ),
        Line2D([], [], color=S.DETECTOR, marker="o", ms=6.5, ls="", label="sequence detector alone"),
        Line2D(
            [],
            [],
            color=S.COMBINED,
            marker="o",
            ms=7.5,
            ls="",
            label="detector joined with the gene models (95% interval)",
        ),
    ]
    fig.legend(
        handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.08), ncol=2, columnspacing=1.6, handletextpad=0.3
    )
    fig.suptitle(
        "Finding transcription start sites in species the models were not trained on",
        x=0.125,
        y=0.99,
        ha="left",
        fontsize=11.5,
        fontweight="bold",
    )
    S.save(fig, "accuracy-start-sites")


def distal(res):
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.9), sharey=True, gridspec_kw={"wspace": 0.06})
    panels = [
        ("Accessible chromatin", "open_distal", "probe l13+borzoi", LEAVE_ONE_OUT + INDEPENDENT),
        (
            "Enhancer candidates",
            "enh_distal",
            "probe l13+borzoi",
            [s for s in LEAVE_ONE_OUT if s != "budding_yeast"] + ["cattle"],
        ),
    ]
    every = LEAVE_ONE_OUT + INDEPENDENT
    for ax, (title, target, probe, have) in zip(axes, panels):
        y = rows(ax, every)
        for sp in every:
            if sp not in have:
                ax.text(
                    0.5, y[sp], "no reference data", ha="center", va="center", fontsize=8, color=S.MUTED, style="italic"
                )
                continue
            r = res[sp]
            det = r[f"{target}|{DETECTOR}"]
            chance(ax, det, y[sp])
            mark(ax, r.get(f"{target}|G+C"), y[sp], S.MUTED, marker="s", filled=False, size=5)
            mark(ax, r.get(f"{target}|{probe}"), y[sp], S.TRACK, marker="^", filled=sp not in EXPOSED, size=7)
            mark(ax, det, y[sp], S.DETECTOR, interval=True, size=7, z=4)
        ax.set_title(title, pad=14)
        ax.set_xlabel("average precision  (1 = perfect ranking)")
        group_labels(ax, y)
    handles = [
        Line2D([], [], color=S.MUTED, marker="|", ms=9, mew=1.4, ls="", label="random ranking"),
        Line2D([], [], color=S.MUTED, marker="s", ms=5, mfc=S.PAPER, mew=1.3, ls="", label="G+C content alone"),
        Line2D([], [], color=S.DETECTOR, marker="o", ms=7, ls="", label="sequence detector (95% interval)"),
        Line2D([], [], color=S.TRACK, marker="^", ms=7, ls="", label="detector that adds the Borzoi track model"),
        Line2D(
            [],
            [],
            color=S.TRACK,
            marker="^",
            ms=7,
            mfc=S.PAPER,
            mew=1.3,
            ls="",
            label="the same, in a species Borzoi was trained on",
        ),
    ]
    fig.legend(
        handles=handles, loc="lower center", bbox_to_anchor=(0.5, -0.08), ncol=3, columnspacing=1.4, handletextpad=0.3
    )
    fig.suptitle(
        "Finding elements away from gene starts in species the models were not trained on",
        x=0.125,
        y=0.99,
        ha="left",
        fontsize=11.5,
        fontweight="bold",
    )
    S.save(fig, "accuracy-distal")


if __name__ == "__main__":
    S.apply()
    results = load()
    start_sites(results)
    distal(results)
