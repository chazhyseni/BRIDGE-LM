"""Schematic diagrams of the documentation: the pipeline, how a detector is made and used, what the
combiner sees, and how accuracy is measured.

    python scripts/figures/schematics.py
"""

from __future__ import annotations

import textwrap

import matplotlib.pyplot as plt
import style as S
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Rectangle

TINT = {
    S.DETECTOR: "#e8f0f9",
    S.GENES: "#e7f3ec",
    S.COMBINED: "#fcefe1",
    S.TRACK: "#f0eaf6",
    S.MUTED: S.SOFT,
    S.INK: S.PAPER,
}


def canvas(width, height, scale=0.1):
    fig = plt.figure(figsize=(width * scale, height * scale))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(0, height)
    ax.axis("off")
    return fig, ax


def box(ax, x, y, w, h, title, body="", color=S.MUTED, *, wrap=None, size=9, fill=None, align="center"):
    ax.add_patch(
        FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.2", fc=fill or TINT[color], ec=color, lw=1.3)
    )
    wrap = wrap or int(w * 1.55)
    lines = textwrap.wrap(body, wrap) if body else []
    step = size * 0.165
    total = (1.25 if title else 0) * step + len(lines) * step
    top = y + h / 2 + total / 2
    tx, ha = (x + w / 2, "center") if align == "center" else (x + 1.6, "left")
    if title:
        ax.text(tx, top - 0.55 * step, title, ha=ha, va="center", fontsize=size, fontweight="bold", color=S.INK)
        top -= 1.25 * step
    for k, line in enumerate(lines):
        ax.text(tx, top - (k + 0.5) * step, line, ha=ha, va="center", fontsize=size - 1, color=S.INK)


def arrow(ax, a, b, color=S.MUTED, *, bend=0.0, label="", lw=1.6):
    ax.add_patch(
        FancyArrowPatch(
            a,
            b,
            arrowstyle="-|>",
            mutation_scale=13,
            lw=lw,
            color=color,
            connectionstyle=f"arc3,rad={bend}",
            shrinkA=2,
            shrinkB=2,
            zorder=5,
        )
    )
    if label:
        ax.text(
            (a[0] + b[0]) / 2, (a[1] + b[1]) / 2 + 1.3, label, ha="center", va="bottom", fontsize=7.5, color=S.MUTED
        )


def heading(ax, x, y, text, size=11.5):
    ax.text(x, y, text, ha="left", va="center", fontsize=size, fontweight="bold", color=S.INK)


def note(ax, x, y, text, *, size=8, ha="left", color=S.MUTED, wrap=None):
    ax.text(
        x,
        y,
        "\n".join(textwrap.wrap(text, wrap)) if wrap else text,
        ha=ha,
        va="center",
        fontsize=size,
        color=color,
        linespacing=1.35,
    )


def overview():
    fig, ax = canvas(96, 47)
    heading(ax, 1, 44.5, "From an assembled genome to predicted regulatory elements")
    box(ax, 1, 16, 15, 12, "Your genome", "assembled sequence (FASTA)", S.INK)
    ax.add_patch(
        FancyBboxPatch(
            (22, 22.5), 35, 18.5, boxstyle="round,pad=0,rounding_size=1.2", fc=TINT[S.DETECTOR], ec=S.DETECTOR, lw=1.3
        )
    )
    ax.text(39.5, 38.6, "Sequence detectors", ha="center", va="center", fontsize=9, fontweight="bold")
    note(
        ax,
        39.5,
        35.6,
        "a DNA language model, fine-tuned on species in which the elements have been mapped",
        ha="center",
        wrap=46,
        color=S.INK,
    )
    for k, name in enumerate(("transcription start sites", "accessible chromatin", "enhancer candidates")):
        box(ax, 24, 29.4 - k * 3.1, 31, 2.6, "", name, S.DETECTOR, fill=S.PAPER, wrap=60, size=9)
    box(
        ax,
        22,
        3,
        35,
        13.5,
        "Gene models",
        "predicted from the same genome, for example with Helixer, or taken from an annotation you already have",
        S.GENES,
        wrap=42,
    )
    box(
        ax,
        62,
        5,
        13,
        13,
        "Combiner",
        "joins detector scores with the position of each window among genes",
        S.COMBINED,
        wrap=17,
    )
    box(
        ax,
        80,
        25,
        15,
        14,
        "bridge scan",
        "per element: called intervals (BED) and a score for every window (bedGraph)",
        S.INK,
        wrap=20,
    )
    box(
        ax,
        80,
        4.5,
        15,
        14,
        "bridge combine",
        "start sites: called intervals (BED) and a score track (bedGraph)",
        S.INK,
        wrap=20,
    )
    arrow(ax, (16, 24.5), (22, 30), bend=-0.15)
    arrow(ax, (16, 19.5), (22, 11), bend=0.15)
    arrow(ax, (57, 32), (80, 32), S.DETECTOR, label="score of every 500 bp window")
    arrow(ax, (50, 22.5), (64, 18), S.DETECTOR, bend=0.12)
    arrow(ax, (57, 10), (62, 11), S.GENES)
    arrow(ax, (75, 11.5), (80, 11.5), S.COMBINED)
    S.save(fig, "overview")


def detector():
    fig, ax = canvas(96, 50)
    heading(ax, 1, 47.5, "How a detector is made, and how it is used")
    ax.text(
        1,
        42.6,
        "1   Learn, from species in which the elements have been mapped by experiment",
        fontsize=9.5,
        fontweight="bold",
        color=S.DETECTOR,
    )
    box(
        ax,
        1,
        27,
        20,
        13,
        "Labelled genomes",
        "elements mapped by experiment in 19 species for start sites, 17 for accessible chromatin, 8 for "
        "enhancer candidates",
        S.MUTED,
        wrap=26,
    )
    box(
        ax,
        25.5,
        27,
        20,
        13,
        "500 bp tiles, labelled",
        "a tile that holds a mapped element is a positive example; a tile clear of every element is a negative one",
        S.MUTED,
        wrap=27,
    )
    box(
        ax,
        50,
        27,
        22,
        13,
        "Fine-tune a language model",
        "GENERator-v2 reads the 500 bp. Its first 13 layers are adjusted through a small adapter, and a "
        "linear layer turns the result into a score",
        S.DETECTOR,
        wrap=31,
    )
    box(
        ax,
        76.5,
        27,
        18.5,
        13,
        "Detector",
        "the language model, its adapter (5\u00a0MB) and the linear layer; one per kind of element",
        S.DETECTOR,
        wrap=24,
    )
    for a, b in ((21, 25.5), (45.5, 50), (72, 76.5)):
        arrow(ax, (a, 33.5), (b, 33.5))
    ax.text(
        1,
        20.6,
        "2   Apply, to a genome on which no experiment has been run",
        fontsize=9.5,
        fontweight="bold",
        color=S.DETECTOR,
    )
    box(ax, 1, 5, 15, 13, "Your genome", "assembled sequence (FASTA)", S.INK)
    box(ax, 20.5, 5, 17, 13, "Windows", "500 bp windows that overlap, read on both strands", S.MUTED, wrap=22)
    box(ax, 42, 5, 16, 13, "Score", "from 0 to 1: how much the window looks like the element", S.DETECTOR, wrap=21)
    box(
        ax,
        62.5,
        5,
        17,
        13,
        "Calls",
        "the threshold comes from this genome: the top share you ask for is called, and neighbours are merged",
        S.MUTED,
        wrap=23,
    )
    box(ax, 84, 5, 11, 13, "Output", "BED intervals and a bedGraph track", S.INK, wrap=14)
    for a, b in ((16, 20.5), (37.5, 42), (58, 62.5), (79.5, 84)):
        arrow(ax, (a, 11.5), (b, 11.5))
    arrow(ax, (85.5, 27), (52, 18.4), S.DETECTOR, bend=-0.18)
    note(ax, 55, 24.2, "the detector scores each window", color=S.DETECTOR, size=8)
    S.save(fig, "detector")


def combiner():
    fig, ax = canvas(96, 46)
    heading(ax, 1, 43.5, "What the combiner sees for each 500 bp tile, and what it returns")
    box(
        ax,
        1,
        29.5,
        33,
        10,
        "3 detector scores",
        "start site, accessible chromatin, enhancer candidate",
        S.DETECTOR,
        wrap=44,
    )
    box(
        ax,
        1,
        17.5,
        33,
        10,
        "3 sequence descriptors",
        "G+C content, CpG observed over expected, share of repeat-masked bases",
        S.MUTED,
        wrap=44,
    )
    box(
        ax,
        1,
        1.5,
        33,
        14,
        "9 gene-model columns",
        "distance to the nearest gene start, also signed by strand; distance to the nearest coding start; "
        "share of the tile in a gene, coding sequence, 5′ UTR and intron; gene density",
        S.GENES,
        wrap=46,
    )
    box(
        ax,
        40,
        14,
        15,
        17,
        "Value and rank",
        "each column is given twice: as measured, and as its rank within this genome, so that genomes of "
        "different composition are comparable",
        S.MUTED,
        wrap=20,
    )
    box(
        ax,
        60.5,
        14,
        15,
        17,
        "Boosted trees",
        "trained on the tiles of eight species with mapped start sites; they learn when to trust which column",
        S.COMBINED,
        wrap=20,
    )
    box(ax, 81, 24.5, 14, 11, "Score", "one start-site score per tile (bedGraph)", S.INK, wrap=18)
    box(ax, 81, 9.5, 14, 11, "Calls", "the top share of tiles, neighbours merged (BED)", S.INK, wrap=18)
    for y, c in ((34.5, S.DETECTOR), (22.5, S.MUTED), (8.5, S.GENES)):
        arrow(ax, (34, y), (40, 22.5), c, bend=0.0)
    arrow(ax, (55, 22.5), (60.5, 22.5))
    arrow(ax, (75.5, 24.5), (81, 29.5), S.COMBINED)
    arrow(ax, (75.5, 20.5), (81, 15.5), S.COMBINED)
    note(
        ax,
        40,
        6.5,
        "With an existing annotation in place of predicted genes, the green block is a single column: the "
        "distance to the nearest annotated transcript start.",
        wrap=62,
    )
    S.save(fig, "combiner")


def strip(ax, x, y, kinds, size=1.5, gap=0.25):
    look = {"pos": (S.TRUTH, S.TRUTH, None), "neg": (S.PAPER, S.MUTED, None), "out": (S.PAPER, S.LINE, "////")}
    for k, kind in enumerate(kinds):
        fc, ec, hatch = look[kind]
        ax.add_patch(Rectangle((x + k * (size + gap), y), size, size, fc=fc, ec=ec, lw=0.8, hatch=hatch))


def evaluation():
    fig, ax = canvas(96, 52)
    heading(ax, 1, 49.5, "How accuracy is measured")
    # 1 the test megabases
    ax.text(
        1, 44.5, "1   Take 20 to 45 megabases of the test genome, placed at random", fontsize=9.5, fontweight="bold"
    )
    ax.add_patch(Rectangle((1, 39.6), 94, 1.6, fc=S.SOFT, ec=S.LINE, lw=0.8))
    for x in (5, 13.5, 19, 31, 37.5, 49, 58, 63.5, 76, 88):
        ax.add_patch(Rectangle((x, 39.6), 2.4, 1.6, fc=S.MUTED, ec="none"))
    note(ax, 1, 37.6, "one chromosome; each dark block is 1 Mb")
    # 2 tiles
    ax.text(
        1,
        33.0,
        "2   Cut them into 500 bp tiles and label each tile from the experiments",
        fontsize=9.5,
        fontweight="bold",
    )
    kinds = (
        ["neg"] * 7
        + ["out", "pos", "out"]
        + ["neg"] * 9
        + ["out"]
        + ["neg"] * 6
        + ["pos", "pos"]
        + ["neg"] * 11
        + ["out", "pos", "out"]
        + ["neg"] * 10
    )
    strip(ax, 1, 28.0, kinds)
    strip(ax, 1, 24.2, ["pos"])
    note(ax, 3.4, 24.95, "holds a mapped element")
    strip(ax, 27, 24.2, ["neg"])
    note(ax, 29.4, 24.95, "clear of every element")
    strip(ax, 53, 24.2, ["out"])
    note(ax, 55.4, 24.95, "left out: too close to an element to call either way")
    # 3 ranking
    ax.text(
        1,
        19.5,
        "3   Each method scores every tile; sort the tiles from the highest score down",
        fontsize=9.5,
        fontweight="bold",
    )
    ranked = ["pos", "pos", "neg", "pos", "neg", "neg", "pos"] + ["neg"] * 40
    strip(ax, 1, 14.5, ranked)
    note(ax, 1, 12.6, "highest score")
    note(ax, 83.1, 12.6, "lowest score", ha="right")
    # 4 the measure
    ax.text(1, 8.0, "4   Average precision", fontsize=9.5, fontweight="bold")
    note(
        ax,
        1,
        3.6,
        "Walk down the sorted tiles. At each tile that holds a mapped element, note the share of such tiles "
        "among those passed so far. "
        "The average of these shares is the average precision: 1 when every mapped element comes before every "
        "other tile, and the share of "
        "tiles with an element when the order is random. Above: 1/1, 2/2, 3/4 and 4/7, an average of 0.83.",
        size=8.5,
        color=S.INK,
        wrap=150,
    )
    S.save(fig, "evaluation")


if __name__ == "__main__":
    S.apply()
    overview()
    detector()
    combiner()
    evaluation()
