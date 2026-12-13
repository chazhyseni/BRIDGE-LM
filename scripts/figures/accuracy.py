"""Accuracy figures of the README and docs/results.md, drawn from the result files of scripts/lattice.

Bars for the two result figures (average precision has a true zero, so bar length is the value), and a table of
shaded cells for the encoder comparison, where the reader looks up one species and compares five models.

BRIDGE_BENCH=<working directory> python scripts/figures/accuracy.py
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib.pyplot as plt
import style as S
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(os.environ.get("BRIDGE_BENCH", "bench")) / "lattice"
LEAVE_ONE_OUT = ["human", "mouse", "rat", "zebrafish", "fly", "worm", "arabidopsis", "budding_yeast"]
INDEPENDENT = ["cattle", "nematostella", "candida"]
UNSEEN = ["dimorphilus", "oikopleura", "klebsormidium"]  # nuclear genome absent from all pre-training data
DETECTOR = "fine-tuned, tile tables"
EXPOSED = {"human", "mouse"}  # Borzoi and AlphaGenome were trained on assays of these two
GROUPS = [
    ("Left out of training, one species at a time", LEAVE_ONE_OUT),
    ("Never in training", INDEPENDENT),
    ("Never in training, and new to the pre-trained models", UNSEEN),
]
PREDICTED = "#f2b279"  # detector joined with predicted gene models: the lighter of the two combiner colours
BASELINE = "#aab3bd"  # G+C content alone
BAR = 0.27  # height of one bar; a species takes one unit
XLABEL = "average precision (1 = perfect ranking)"


def load():
    res = json.load(open(ROOT / "results.json"))
    res.update(json.load(open(ROOT / "results_sealed.json")))
    res.update(json.load(open(ROOT / "results_unseen.json")))
    return res


def layout(ax, species):
    """One unit of height per species, top to bottom, with a headed gap before each group that is present."""
    y, top = {}, 0.0
    for title, members in GROUPS:
        present = [s for s in members if s in species]
        if not present:
            continue
        top -= 0.75
        ax.text(0, top + 0.12, title, ha="left", va="bottom", fontsize=8.5, color=S.MUTED, fontweight="bold")
        for sp in present:
            top -= 1.0
            y[sp] = top + 0.5
        top -= 0.25
    ax.set_yticks([y[s] for s in y], [S.species_label(s) for s in y])
    ax.set_ylim(top, 0)
    ax.set_xlim(0, 1.0)
    ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.grid(axis="x", color=S.LINE, lw=0.5, alpha=0.7)
    ax.set_axisbelow(True)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(XLABEL)
    return y, -top


def bars(ax, y, series):
    """Bars of one species, the first series on top, each with its 95% interval; then the random level."""
    first = (len(series) - 1) / 2 * BAR
    chance = None
    for k, (rec, color, hatched) in enumerate(series):
        if rec is None:
            continue
        at = y + first - k * BAR
        style = {"color": color} if not hatched else {"facecolor": S.PAPER, "edgecolor": color, "hatch": "////"}
        ax.barh(at, rec["ap"], height=BAR * 0.86, lw=0.8, zorder=2, **style)
        if "lo" in rec:
            ax.plot([rec["lo"], rec["hi"]], [at, at], color=S.INK, lw=0.9, zorder=3, solid_capstyle="butt")
        chance = rec.get("prevalence", chance)
    if chance is not None:
        half = len(series) / 2 * BAR + 0.04
        ax.plot([chance, chance], [y - half, y + half], color=S.INK, lw=1.3, zorder=4)


def random_key():
    return Line2D([], [], color=S.INK, marker="|", ms=11, mew=1.3, ls="", label="random ranking")


def interval_key():
    return Line2D([], [], color=S.INK, lw=0.9, label="95% interval")


def headline(fig, text, x):
    fig.suptitle(text, x=x, y=0.995, ha="left", va="top", fontsize=11, fontweight="bold")


def start_sites(res):
    species = LEAVE_ONE_OUT + INDEPENDENT + UNSEEN
    fig, ax = plt.subplots(figsize=(7.4, 8.6))
    y, _ = layout(ax, species)
    for sp in species:
        r = res[sp]
        series = [
            (r[f"tss|{DETECTOR}"], S.DETECTOR, False),
            (r["tss|stack ft2+geo"], PREDICTED, False),
            (r["tss|stack ft2+annot"], S.COMBINED, False),
        ]
        bars(ax, y[sp], series)
    handles = [
        Patch(color=S.DETECTOR, label="sequence detector alone"),
        Patch(color=PREDICTED, label="detector joined with predicted gene models"),
        Patch(color=S.COMBINED, label="detector joined with an existing annotation"),
        random_key(),
        interval_key(),
    ]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.02, 0.955), ncol=2, columnspacing=1.6)
    headline(
        fig,
        "Start sites are found from sequence alone in all fourteen species.\n"
        "An existing annotation raises accuracy in most; predicted gene models add less on average.",
        0.02,
    )
    fig.subplots_adjust(top=0.865, left=0.2, right=0.97, bottom=0.07)
    S.save(fig, "accuracy-start-sites")


def distal(res):
    panels = [
        ("Accessible chromatin", "open_distal", LEAVE_ONE_OUT + INDEPENDENT + ["dimorphilus", "oikopleura"]),
        ("Enhancer candidates", "enh_distal", [s for s in LEAVE_ONE_OUT if s != "budding_yeast"] + ["cattle"]),
    ]
    fig = plt.figure(figsize=(10.4, 8.4))
    probe = "probe l13+borzoi"
    extent = {}
    for title, _, species in panels:  # the height each panel needs, so that bars are equally thick in both
        probe_ax = fig.add_axes([0, 0, 0.1, 0.1])
        extent[title] = layout(probe_ax, species)[1]
        probe_ax.remove()
    tallest = max(extent.values())
    for k, (title, target, species) in enumerate(panels):
        height = 0.78 * extent[title] / tallest
        ax = fig.add_axes([0.14 + 0.47 * k, 0.85 - height, 0.37, height])
        y, _ = layout(ax, species)
        for sp in species:
            r = res[sp]
            series = [
                (r.get(f"{target}|G+C"), BASELINE, False),
                (r[f"{target}|{DETECTOR}"], S.DETECTOR, False),
                (r.get(f"{target}|{probe}"), S.TRACK, sp in EXPOSED),
            ]
            bars(ax, y[sp], series)
        ax.set_title(title, pad=6)
    handles = [
        Patch(color=BASELINE, label="G+C content alone"),
        Patch(color=S.DETECTOR, label="sequence detector"),
        Patch(color=S.TRACK, label="probe that adds the Borzoi track model"),
        Patch(facecolor=S.PAPER, edgecolor=S.TRACK, hatch="////", label="the same, in a species Borzoi was trained on"),
        random_key(),
        interval_key(),
    ]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.6, 0.09), ncol=1)
    headline(
        fig,
        "More than 1 kb from a gene start, the detector beats G+C content in every species left out of\n"
        "training and in cattle. It is near random in the sea anemone and below G+C content in Candida\n"
        "and the tunicate. Adding the Borzoi track model helps in rat and, for enhancer candidates, in cattle.",
        0.02,
    )
    S.save(fig, "accuracy-distal")


def encoders():
    """Linear probes on frozen encoders beside the fine-tuned detector (scripts/lattice/lenc.py)."""
    res = json.load(open(ROOT / "enc_compare.json"))
    species = LEAVE_ONE_OUT + INDEPENDENT
    panels = [("Transcription start sites", "tss"), ("Accessible chromatin", "open_distal")]
    panels.append(("Enhancer candidates", "enh_distal"))
    models = [
        (DETECTOR, "fine-tuned\ndetector"),
        ("probe l13", "GENERator\nprobe"),
        ("probe evo2", "Evo 2\nprobe"),
        ("probe borzoi", "Borzoi\nprobe"),
        ("probe alphagenome", "Alpha-\nGenome\nprobe"),
    ]
    shade = LinearSegmentedColormap.from_list("ap", [S.PAPER, "#8fb8e3"])  # light enough for dark text
    row = {sp: k + (0.6 if sp in INDEPENDENT else 0) for k, sp in enumerate(species)}
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 5.8), sharey=True, gridspec_kw={"wspace": 0.04})
    for ax, (title, target) in zip(axes, panels):
        for sp in species:
            r = res[sp].get(target)
            if r is None or DETECTOR not in r:
                note = "no reference data" if r is None else "not scored"
                ax.text(3, row[sp], note, ha="center", va="center", fontsize=8, color=S.MUTED, style="italic")
                continue
            chance = r[DETECTOR]["npos"] / r[DETECTOR]["n"]
            shown = f"{chance:.3f}" if chance < 0.0095 else f"{chance:.2f}"  # rare positives must not print as 0.00
            ax.text(0, row[sp], shown, ha="center", va="center", fontsize=8.5, color=S.MUTED)
            best = max(r[name]["ap"] for name, _ in models if name in r)
            for k, (name, _) in enumerate(models, start=1):
                if name not in r:
                    continue
                ap = r[name]["ap"]
                ax.add_patch(plt.Rectangle((k - 0.5, row[sp] - 0.5), 1, 1, color=shade(ap), lw=0, zorder=1))
                seen = name in ("probe borzoi", "probe alphagenome") and sp in EXPOSED
                ax.text(
                    k,
                    row[sp],
                    f"{ap:.2f}" + ("*" if seen else ""),
                    ha="center",
                    va="center",
                    fontsize=8.5,
                    zorder=2,
                    color=S.INK,
                    fontweight="bold" if ap == best else "normal",
                )
        ax.set_xlim(-0.5, len(models) + 0.5)
        ax.set_ylim(max(row.values()) + 0.5, -0.5)
        ax.set_xticks(range(len(models) + 1), ["random\nranking"] + [label for _, label in models], fontsize=7)
        ax.tick_params(axis="x", labelcolor=S.INK)
        ax.xaxis.tick_top()
        ax.tick_params(axis="x", length=0, pad=2)
        ax.set_yticks([row[s] for s in species], [S.species_label(s) for s in species])
        for side in ("left", "bottom", "top", "right"):
            ax.spines[side].set_visible(False)
        ax.set_title(title, pad=40)
    fig.text(
        0.125,
        0.02,
        "Each cell is the average precision of one model in one species; darker is higher, and the highest value of "
        "a row is bold. A probe is a linear model on the frozen encoder.\n* The track model was trained on assays of "
        "this species. Rows below the gap are species never in training. Values are computed on the tiles scored "
        "with Evo 2,\nso they differ slightly from those in docs/results.md.",
        ha="left",
        va="bottom",
        fontsize=8.5,
        color=S.MUTED,
    )
    headline(
        fig,
        "For start sites the fine-tuned detector leads in all eleven species. For accessible chromatin and enhancer "
        "candidates,\ntrack models lead in the four mammals and the detector leads in seven of the eleven other cases.",
        0.125,
    )
    fig.subplots_adjust(top=0.76, bottom=0.15)
    S.save(fig, "accuracy-encoders")


if __name__ == "__main__":
    S.apply()
    results = load()
    start_sites(results)
    distal(results)
    encoders()
