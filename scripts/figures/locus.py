"""An illustrative 80 kb stretch of fruit fly chromosome X, shown as benchmark tile scores.

The original selection procedure is unknown. Whole-fly detector and combiner AP values are 0.76 and 0.83;
their proximity to the local values does not establish that the region is representative.

    BRIDGE_BENCH=<working directory> python scripts/figures/locus.py
"""

from __future__ import annotations

import csv
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import style as S
from matplotlib.patches import Rectangle

BENCH = Path(os.environ.get("BRIDGE_BENCH", "bench"))
SPECIES, BLOCK, FIRST, TILES = "fly", 16, 920, 160
NOTES = [  # tile in the window, number, side of the label
    (33, "1"),
    (71, "2"),
    (81, "3"),
    (97, "4"),
]


def load():
    rows = [r for r in csv.DictReader(open(BENCH / "lattice" / SPECIES / "tiles.tsv"), delimiter="\t")]
    index = [k for k, r in enumerate(rows) if int(r["block"]) == BLOCK][FIRST : FIRST + TILES]
    detector = np.load(BENCH / "hub" / "lattice_out" / SPECIES / "ft2c_promoter.npy")[index]
    combined = np.load(BENCH / "lattice" / SPECIES / "stack_tss.ft2+geo.npy")[index]
    start = np.array([int(rows[k]["start"]) for k in index])
    truth = np.array([rows[k]["tss"] == "pos" for k in index])
    excluded = np.array([rows[k]["tss"] not in ("pos", "neg") for k in index])
    pad = next(
        int(r["pad_start"])
        for r in csv.DictReader(open(BENCH / "lattice" / SPECIES / "blocks.tsv"), delimiter="\t")
        if int(r["block"]) == BLOCK
    )
    genes, parts = [], []
    for line in open(BENCH / "hub" / "lattice" / "genepred" / "helixer" / f"{SPECIES}.gff3"):
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[0] != f"{SPECIES}.b{BLOCK}":
            continue
        a, b = pad + int(f[3]) - 1, pad + int(f[4])
        if b < start[0] or a > start[-1] + 500:
            continue
        if f[2] == "gene":
            genes.append((a, b, f[6]))
        elif f[2] in ("exon", "CDS"):
            parts.append((a, b, f[2]))
    return rows[index[0]]["chrom"], start, truth, excluded, detector, combined, genes, parts


def lanes(genes):
    """Stack overlapping genes on separate rows."""
    ends, out = [], []
    for a, b, strand in sorted(genes):
        for k, e in enumerate(ends):
            if a > e + 1500:
                ends[k] = b
                out.append((a, b, strand, k))
                break
        else:
            ends.append(b)
            out.append((a, b, strand, len(ends) - 1))
    return out, len(ends)


def draw():
    chrom, start, truth, excluded, detector, combined, genes, parts = load()
    x0, x1 = start[0], start[-1] + 500
    mb = 1e6
    fig, axes = plt.subplots(
        5, 1, figsize=(9.6, 8.6), sharex=True,
        gridspec_kw={"height_ratios": [0.42, 0.35, 0.95, 1.25, 1.25], "hspace": 0.23}
    )
    for ax in axes:
        for s in start[truth]:
            ax.add_patch(Rectangle((s / mb, -10), 500 / mb, 30, fc="#e9ecf1", ec="none", zorder=0))
        ax.set_xlim(x0 / mb, x1 / mb)
        ax.spines["left"].set_visible(False)
        ax.spines["bottom"].set_visible(False)
        ax.tick_params(axis="x", length=0)
        ax.set_yticks([])
    top, excluded_ax, gene_ax, det_ax, comb_ax = axes

    top.plot((start[truth] + 250) / mb, np.full(truth.sum(), 0.45), "v", ms=8, color=S.TRUTH, clip_on=False)
    top.set_ylim(0, 1)
    top.set_ylabel("Measured\nstart tiles", rotation=0, ha="right", va="center", labelpad=8)
    for s in start[excluded]:
        excluded_ax.add_patch(Rectangle((s / mb, 0.1), 500 / mb, 0.8,
                                        fc=S.PAPER, ec=S.MUTED, hatch="////", lw=0.5))
    excluded_ax.set_ylim(0, 1)
    excluded_ax.set_ylabel("Excluded\ntiles", rotation=0, ha="right", va="center", labelpad=8)
    excluded_ax.text((start[97] + 250) / mb, 1.05, "4", ha="center", fontsize=9, clip_on=False)

    placed, n_lanes = lanes(genes)
    for a, b, strand, lane in placed:
        y = -lane
        gene_ax.plot([max(a, x0) / mb, min(b, x1) / mb], [y, y], color=S.GENES, lw=1.1, zorder=2)
        tip = a if strand == "+" else b
        if x0 <= tip <= x1:
            d = 900 if strand == "+" else -900
            gene_ax.plot([tip / mb] * 2, [y - 0.36, y + 0.36], color=S.GENES, lw=2.2, zorder=4, solid_capstyle="butt")
            gene_ax.annotate(
                "",
                xy=((tip + d * 1.6) / mb, y + 0.36),
                xytext=(tip / mb, y + 0.36),
                arrowprops={"arrowstyle": "-|>", "color": S.GENES, "lw": 1.1, "mutation_scale": 7},
                zorder=4,
            )
    for a, b, kind in parts:
        lane = next(row for ga, gb, _, row in placed if ga <= a and b <= gb)
        h = 0.44 if kind == "CDS" else 0.24
        gene_ax.add_patch(
            Rectangle(
                (a / mb, -lane - h / 2),
                (b - a) / mb,
                h,
                fc=S.GENES,
                ec="none",
                zorder=3,
                alpha=1 if kind == "CDS" else 0.55,
            )
        )
    gene_ax.set_ylim(-n_lanes + 0.35, 0.8)
    gene_ax.set_ylabel("Helixer\ngenes", rotation=0, ha="right", va="center", labelpad=8)

    for ax, score, color, label in (
        (det_ax, detector, S.DETECTOR, "Detector\nscore"),
        (comb_ax, combined, S.COMBINED, "Combined\nscore"),
    ):
        ax.bar(start / mb, score, width=500 / mb, align="edge", color=color, lw=0, zorder=2)
        ax.set_ylim(0, 1.08)
        ax.axhline(0, color=S.LINE, lw=0.7, zorder=1)
        ax.set_ylabel(label, rotation=0, ha="right", va="center", labelpad=8)
        ax.set_yticks([0, 1])
        ax.tick_params(axis="y", length=2, labelsize=9, colors=S.MUTED)
    for tile, number in NOTES:
        x = (start[tile] + 250) / mb
        for ax, score in ((det_ax, detector), (comb_ax, combined)):
            ax.text(
                x,
                min(score[tile] + 0.07, 1.02),
                number,
                ha="center",
                va="bottom",
                fontsize=9,
                fontweight="bold",
                bbox={"boxstyle": "circle,pad=0.18", "fc": S.PAPER, "ec": S.INK, "lw": 0.7},
                zorder=6,
            )
    comb_ax.tick_params(axis="x", length=3)
    comb_ax.spines["bottom"].set_visible(True)
    comb_ax.set_xlabel(f"Position on fruit fly chromosome {chrom[3:]}, Mb; one bar per 500 bp tile")
    fig.suptitle(
        "Gene models raise some start-site scores and leave others low",
        x=0.02, y=0.985, ha="left", fontsize=11, fontweight="normal",
    )
    fig.text(
        0.02, 0.94,
        "Fruit fly test tiles: held-out detector refit + Helixer-based combiner; scores, not BED calls.\n"
        "Model score: 0 to 1; higher ranks first. Scores rank reference labels, not expression or tissue activity.",
        fontsize=10, va="top",
    )
    fig.text(
        0.02, 0.02,
        "Black triangle: reference-positive tile centre; orientation is only a marker. "
        "Pale band: positive 500 bp tile.\n"
        "Hatching: excluded from start-site evaluation, including case 4; no start inside, one within 250 bp.\n"
        "Green box/line: predicted exon/intron; green arrow: transcription direction.\n"
        "1  Gene input raises a low detector score.  2  Combiner lowers score away from a predicted start.\n"
        "3  Both scores stay low inside a predicted gene.  4  High scores occur in an excluded tile.\n"
        "Detector refit excludes fruit fly and its fold partner. Combiner excludes fly from tree fitting;\n"
        "its other species' upstream detectors can include fly. Cross-fitting is not nested.\n"
        "Illustrative 80 kb region: original selection unknown; this is not a representative-region sample.",
        fontsize=9, va="bottom", linespacing=1.4,
    )
    fig.subplots_adjust(left=0.16, right=0.98, top=0.83, bottom=0.31)
    S.save(fig, "example-locus")


if __name__ == "__main__":
    S.apply()
    draw()
