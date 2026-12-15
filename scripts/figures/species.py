"""Which species each fine-tuned detector was trained on and which it was tested on, as a matrix.

python scripts/figures/species.py
"""

from __future__ import annotations

import style as S
from matplotlib.patches import Rectangle
from schematics import canvas, heading, note

GROUPS = [
    ("mammals", ["human", "mouse", "rat", "macaque", "dog", "pig", "cattle"]),
    ("bird, fish", ["chicken", "zebrafish"]),
    ("invertebrates", ["fruit fly", "honeybee", "nematode worm", "sea anemone"]),
    (
        "plants",
        ["Arabidopsis", "Eutrema", "soybean", "common bean", "poplar", "maize", "sorghum", "Setaria", "Brachypodium"],
    ),
    (
        "fungi and a protist",
        [
            "budding yeast",
            "S. paradoxus",
            "N. castellii",
            "K. lactis",
            "Candida",
            "Y. lipolytica",
            "fission yeast",
            "S. japonicus",
            "Plasmodium",
        ],
    ),
]
TRAINED = {
    "start sites": [
        "human", "macaque", "mouse", "rat", "dog", "chicken", "zebrafish", "fruit fly", "honeybee", "nematode worm",
        "Arabidopsis", "maize", "budding yeast", "fission yeast", "Plasmodium", "K. lactis", "Y. lipolytica",
        "S. paradoxus", "N. castellii", "S. japonicus",
    ],
    "accessible chromatin": [
        "human", "mouse", "rat", "fruit fly", "nematode worm", "budding yeast", "zebrafish", "Arabidopsis", "maize",
        "sorghum", "Setaria", "Brachypodium", "pig", "chicken", "Eutrema", "soybean", "common bean", "poplar",
    ],
    "enhancer candidates": [
        "human", "mouse", "rat", "zebrafish", "fruit fly", "nematode worm", "Arabidopsis", "pig", "chicken",
    ],
}  # fmt: skip
LEFT_OUT = ["human", "mouse", "rat", "zebrafish", "fruit fly", "nematode worm", "Arabidopsis", "budding yeast"]
RETESTED = "tested after retraining without it and its fold partner"
INDEPENDENT = {"cattle": 3, "sea anemone": 2, "Candida": 2}  # number of element kinds with test data, in row order
ITALIC = {
    "Arabidopsis",
    "Eutrema",
    "Setaria",
    "Brachypodium",
    "S. paradoxus",
    "N. castellii",
    "K. lactis",
    "Candida",
    "Y. lipolytica",
    "S. japonicus",
    "Plasmodium",
}


def species():
    fig, ax = canvas(96, 32)
    heading(ax, 1, 29.5, "Which species the detectors learned from, and which they were tested on")
    rows = list(TRAINED)
    x, cell, side, y0 = 19.6, 2.2, 1.8, 20.6

    def square(px, py, kind):
        look = {
            "train": dict(fc=S.DETECTOR, ec=S.DETECTOR),
            "thresholds": dict(fc=S.PAPER, ec=S.DETECTOR, hatch="////"),
            "none": dict(fc=S.PAPER, ec=S.LINE),
        }
        ax.add_patch(Rectangle((px, py), side, side, lw=1.0, **look[kind]))

    def dot(px, py):
        ax.plot(px + side / 2, py + side / 2, "o", ms=4.4, mfc=S.PAPER, mec=S.PAPER)

    def diamond(px, py):
        ax.plot(px + side / 2, py + side / 2, "D", ms=5.8, mfc=S.COMBINED, mec=S.COMBINED)

    for r, row in enumerate(rows):
        ax.text(x - 1.2, y0 - r * 2.7 + side / 2, row, ha="right", va="center", fontsize=9)
    for group, members in GROUPS:
        ax.text(
            x + (len(members) * cell - (cell - side)) / 2,
            y0 + 4.0,
            group,
            ha="center",
            va="center",
            fontsize=8.5,
            color=S.MUTED,
        )
        ax.plot([x, x + len(members) * cell - (cell - side)], [y0 + 3.0] * 2, color=S.LINE, lw=1)
        for name in members:
            for r, row in enumerate(rows):
                y = y0 - r * 2.7
                trained = name in TRAINED[row]
                square(x, y, "thresholds" if trained and name == "rat" else "train" if trained else "none")
                if trained and name in LEFT_OUT and not (row == "enhancer candidates" and name == "budding yeast"):
                    dot(x, y)
                if name in INDEPENDENT and r < INDEPENDENT[name]:
                    diamond(x, y)
            ax.text(
                x + side / 2 + 0.3,
                y0 - 6.1,
                name,
                ha="right",
                va="top",
                fontsize=8,
                rotation=45,
                rotation_mode="anchor",
                style="italic" if name in ITALIC else "normal",
            )
            x += cell
        x += 2.0
    for (lx, ly), kind, mark, text in (
        ((1, 3.4), "train", None, "in training"),
        ((1, 0.6), "train", dot, "in training; also " + RETESTED),
        ((52, 3.4), "thresholds", None, "sets thresholds only; " + RETESTED),
        ((52, 0.6), "none", diamond, "no training labels; tested, and its scores informed the flank choice"),
    ):
        square(lx, ly, kind)
        if mark:
            mark(lx, ly)
        note(ax, lx + 2.7, ly + side / 2, text, size=8.5, color=S.INK)
    S.save(fig, "species")


if __name__ == "__main__":
    S.apply()
    species()
