"""Shared look of the documentation figures: colours, type sizes, and where files go."""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib as mpl

OUT = Path(__file__).resolve().parents[2] / "docs" / "figures"
PREVIEW = os.environ.get("FIGURE_PREVIEW")  # optional directory for PNG copies

INK = "#1f2933"
MUTED = "#6b7785"
LINE = "#c3cad3"
PAPER = "#ffffff"
SOFT = "#f3f5f8"
DETECTOR = "#2f6fb5"  # the sequence detectors
GENES = "#3a8f5c"  # gene models
COMBINED = "#d9730d"  # detectors joined with gene models
TRACK = "#7a4fa3"  # the track model Borzoi
EVO = "#a8483c"  # Evo 2
TRUTH = "#1f2933"  # elements mapped by assays
SPECIES = {
    "human": "human",
    "mouse": "mouse",
    "rat": "rat",
    "zebrafish": "zebrafish",
    "fly": "fruit fly",
    "worm": "nematode worm",
    "arabidopsis": "Arabidopsis",
    "budding_yeast": "budding yeast",
    "cattle": "cattle",
    "nematostella": "sea anemone",
    "candida": "Candida yeast",
    "dimorphilus": "marine annelid",
    "oikopleura": "tunicate",
    "klebsormidium": "freshwater alga",
}
ITALIC = {"arabidopsis", "candida"}


def apply():
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans"],
            "font.size": 9.5,
            "axes.labelsize": 9.5,
            "axes.titlesize": 10.5,
            "axes.titleweight": "bold",
            "axes.titlelocation": "left",
            "legend.fontsize": 8.5,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 9.5,
            "legend.frameon": False,
            "axes.linewidth": 0.7,
            "axes.edgecolor": MUTED,
            "axes.labelcolor": INK,
            "text.color": INK,
            "xtick.color": MUTED,
            "ytick.color": INK,
            "xtick.major.size": 3,
            "ytick.major.size": 0,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.facecolor": PAPER,
            "savefig.facecolor": PAPER,
            "svg.fonttype": "path", "svg.hashsalt": "bridge-lm",
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.15,
        }
    )


def species_label(key: str) -> str:
    name = SPECIES[key]
    if key in ITALIC:
        first, _, rest = name.partition(" ")
        return f"$\\it{{{first}}}$" + (f" {rest}" if rest else "")
    return name


def save(fig, name: str):
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{name}.svg"
    fig.savefig(path, metadata={"Date": None})
    path.write_text(" ".join(path.read_text().split()) + "\n")  # one line: the file is generated, not edited
    if PREVIEW:
        fig.savefig(Path(PREVIEW) / f"{name}.png", dpi=170)
