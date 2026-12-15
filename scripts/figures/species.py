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
INDEPENDENT = {"cattle": 3, "sea anemone": 2, "Candida": 2}
ADDITIONAL = {
    "marine annelid: Dimorphilus": 2,
    "tunicate: Oikopleura": 2,
    "green alga: Klebsormidium": 1,
}


def species():
    fig, ax = canvas(88, 160)
    heading(ax, 1, 157, "Fine-tuned detectors: fitting labels and transfer tests by species")
    note(ax, 1, 151,
         "This records supervised detector fitting/testing, not encoder pre-training or gene-predictor exposure.\n"
         "Each cell describes this species and target; a blank means no source labels in this panel.", size=9)
    columns = [(38, "Start sites"), (58, "Accessible\nchromatin"), (78, "Enhancer\ncandidates")]
    for x, title in columns:
        note(ax, x, 144, title, ha="center", color=S.INK)
    note(ax, 1, 144, "Species", color=S.INK)
    targets = list(TRAINED)
    y = 139
    for group, members in GROUPS + [("additional test species", list(ADDITIONAL))]:
        note(ax, 1, y, group.capitalize(), color=S.MUTED)
        y -= 3
        for name in members:
            note(ax, 1, y, name, color=S.INK)
            for r, (x, _) in enumerate(columns):
                trained = name in TRAINED[targets[r]]
                test = name in LEFT_OUT and trained
                if trained:
                    status = "Threshold + test" if name == "rat" else "Fit + test" if test else "Fit"
                    color = S.DETECTOR
                elif name in INDEPENDENT:
                    status = "Test only" if r < INDEPENDENT[name] else "no reference"
                    color = S.COMBINED if r < INDEPENDENT[name] else S.MUTED
                elif name in ADDITIONAL:
                    status = "Test only" if r < ADDITIONAL[name] else "not measured"
                    color = S.COMBINED if r < ADDITIONAL[name] else S.MUTED
                elif name == "budding yeast" and r == 2:
                    status, color = "not measured", S.MUTED
                else:
                    status, color = "", S.MUTED
                ax.add_patch(Rectangle((x - 9.5, y - 1.25), 19, 2.5,
                                       fc=S.SOFT, ec=S.LINE, lw=0.4))
                note(ax, x, y, status, ha="center", color=color, size=9)
            y -= 2.5
        y -= 1.2
    note(ax, 1, 13,
         "Fit: labels supplied for detector weights. Fit + test: pair-excluding refit used for the transfer test.\n"
         "Threshold + test: rat labels set thresholds only; its transfer score uses a pair-excluding refit.\n"
         "Test only: no fitting labels; test results informed the flank choice, the surrounding sequence read.\n"
         "Blank: no source labels in this panel. No reference and not measured are distinct from a measured failure.",
         size=9, color=S.INK)
    note(ax, 1, 4,
         "Excluded pairs: human + fruit fly; mouse + nematode worm; rat + Arabidopsis; zebrafish + budding yeast.\n"
         "Independent tests: cattle, sea anemone, Candida. Additional tests: species absent from pre-training.\n"
         "Pre-training absence is inferred from the stored genus-level inventory, not a complete sequence audit.",
         size=9)
    S.save(fig, "species")


if __name__ == "__main__":
    S.apply()
    species()
