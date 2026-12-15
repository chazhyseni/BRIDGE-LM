"""Documentation schematics for supplied models, detector fitting, combination and evaluation."""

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


def box(ax, x, y, w, h, title, body="", color=S.MUTED, *, wrap=None, size=11, fill=None):
    ax.add_patch(
        FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.8",
                       fc=fill or TINT[color], ec=color, lw=1.2)
    )
    lines = textwrap.wrap(body, wrap or int(w * 1.15)) if body else []
    step = 2.1
    top = y + h / 2 + (len(lines) + bool(title)) * step / 2
    if title:
        ax.text(x + w / 2, top - step / 2, title, ha="center", va="center", fontsize=size, color=S.INK)
        top -= step
    for k, line in enumerate(lines):
        ax.text(x + w / 2, top - (k + 0.5) * step, line,
                ha="center", va="center", fontsize=10, color=S.INK)


def arrow(ax, a, b, color=S.MUTED):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=13,
                                lw=1.4, color=color, shrinkA=2, shrinkB=2))


def heading(ax, x, y, text, size=11):
    ax.text(x, y, text, ha="left", va="center", fontsize=size, color=S.INK)


def note(ax, x, y, text, *, size=10, ha="left", color=S.MUTED, wrap=None):
    ax.text(x, y, "\n".join(textwrap.wrap(text, wrap)) if wrap else text,
            ha=ha, va="center", fontsize=size, color=color, linespacing=1.4)


def overview():
    fig, ax = canvas(88, 60)
    heading(ax, 1, 57, "Score sequence with supplied detectors; optionally add gene information")
    note(ax, 1, 53, "Sequence alone: start here. No annotation is needed.", color=S.INK)
    box(ax, 1, 36, 18, 12, "Genome FASTA", "assembled sequence", S.INK)
    box(ax, 25, 33, 32, 18, "Three supplied detectors",
        "start sites; accessible chromatin; enhancer candidates", S.DETECTOR, wrap=35)
    box(ax, 66, 33, 21, 18, "bridge scan", "BED candidate intervals; optional per-bin bedGraph scores",
        S.INK, wrap=24)
    arrow(ax, (19, 42), (25, 42))
    arrow(ax, (57, 42), (66, 42), S.DETECTOR)
    note(ax, 1, 29, "Scan: overlapping windows", color=S.DETECTOR)
    note(ax, 1, 26, "Each scores 500 bp with flanks", size=9, color=S.DETECTOR)
    note(ax, 1, 22, "Optional gene information: start sites only", color=S.INK)
    box(ax, 1, 6, 28, 13, "Gene input",
        "predicted genes, for example Helixer, OR existing annotation", S.GENES, wrap=31)
    box(ax, 37, 6, 24, 13, "Start-site combiner",
        "all three detector scores + sequence + gene features", S.COMBINED, wrap=27)
    box(ax, 69, 6, 18, 13, "bridge combine", "start-site BED intervals + bedGraph scores",
        S.INK, wrap=20)
    arrow(ax, (29, 12), (37, 12), S.GENES)
    arrow(ax, (61, 12), (69, 12), S.COMBINED)
    arrow(ax, (49, 33), (49, 19), S.DETECTOR)
    note(ax, 51, 23, "all three scores", size=9, color=S.DETECTOR)
    note(ax, 1, 2, "Combiner: non-overlapping 500 bp tiles. Use --bedgraph to request the scan score track.", size=9)
    S.save(fig, "overview")


def detector():
    fig, ax = canvas(88, 75)
    heading(ax, 1, 72, "Train once; score new genomes with the supplied detector")
    note(ax, 1, 67, "Input geometry: central 500 bp tile plus up to 500 bp of sequence on each side.", color=S.INK)
    for x, label, color in (
        (17, "500 bp flank", TINT[S.DETECTOR]),
        (35, "500 bp tile", S.DETECTOR),
        (53, "500 bp flank", TINT[S.DETECTOR]),
    ):
        ax.add_patch(Rectangle((x, 59), 18, 4, fc=color, ec=S.DETECTOR, lw=1))
        ax.text(x + 9, 61, label, ha="center", va="center", fontsize=10,
                color=S.PAPER if color == S.DETECTOR else S.INK)
    note(ax, 44, 56, "Read up to 1,500 bp; score only the central tile", ha="center", color=S.DETECTOR)
    heading(ax, 1, 51, "Fitting")
    box(ax, 1, 36, 24, 11, "Labelled tiles",
        "positive; background; excluded or ambiguous", wrap=28)
    box(ax, 32, 36, 24, 11, "Fine-tune GENERator-v2",
        "first 13 layers via adapter + linear scoring layer", S.DETECTOR, wrap=28)
    box(ax, 63, 36, 24, 11, "Trained detector",
        "base model + adapter + output layer", S.DETECTOR, wrap=28)
    arrow(ax, (25, 41), (32, 41))
    arrow(ax, (56, 41), (63, 41))
    heading(ax, 1, 31, "Using the trained detector")
    box(ax, 1, 16, 24, 11, "Genome windows", "overlapping 500 bp; both strands; flanks included", S.INK, wrap=28)
    box(ax, 32, 16, 24, 11, "Window scores", "0 to 1; higher ranks first", S.DETECTOR, wrap=28)
    box(ax, 63, 16, 24, 11, "Candidate calls", "threshold; supported bins; merge and filter", S.INK, wrap=28)
    arrow(ax, (25, 21), (32, 21))
    arrow(ax, (56, 21), (63, 21))
    note(
        ax, 1, 8,
        "Requested fraction sets a score threshold, not final BED coverage or precision.\n"
        "Above-threshold overlapping windows support bin calls; merged/filtered bins form BED intervals.\n"
        "Reference rules differ by target. Excluded/ambiguous tiles are left out. Scores are not calibrated certainty.",
        size=9, color=S.INK,
    )
    note(ax, 1, 1.5,
         "Fitting labels: 19 species for start sites, 17 accessibility, 8 candidates. "
         "The 5 MB adapter is only an update;\n"
         "the larger base model is also required. Output: BED intervals and an optional bedGraph track.", size=9)
    S.save(fig, "detector")


def combiner():
    fig, ax = canvas(88, 69)
    heading(ax, 1, 66, "Choose a gene-input mode to combine evidence for start sites")
    note(ax, 1, 61, "Each non-overlapping 500 bp tile gets a start-site score.", color=S.INK)
    box(ax, 1, 45, 39, 11, "Shared sequence inputs",
        "3 detector scores + 3 descriptors: G+C, CpG observed/expected, repeat-masked share",
        S.DETECTOR, wrap=47)
    box(ax, 47, 45, 40, 11, "Value and within-genome rank",
        "include each input value and its rank within this genome", wrap=45)
    arrow(ax, (40, 50), (47, 50))
    box(ax, 1, 29, 39, 12, "--genes: tss-genes",
        "Predicted genes: 9 position/overlap features; see methodology feature table", S.GENES, wrap=43)
    box(ax, 47, 29, 40, 12, "--annotation: tss-annotation",
        "Existing annotation: nearest transcript-start distance", S.GENES, wrap=43)
    note(ax, 44, 43, "Choose one gene input; include its values and within-genome ranks", ha="center", size=9)
    box(ax, 25, 12, 38, 10, "Start-site combiner",
        "boosted trees fitted on tiles of eight species", S.COMBINED, wrap=43)
    arrow(ax, (20, 29), (33, 22), S.GENES)
    arrow(ax, (67, 29), (55, 22), S.GENES)
    arrow(ax, (87, 49), (87, 17), S.DETECTOR)
    arrow(ax, (87, 17), (63, 17), S.DETECTOR)
    note(ax, 1, 7, "Outputs: start-site score track, bedGraph; start-site intervals, BED.", color=S.INK)
    note(ax, 1, 1,
         "Ranks describe the target genome; they do not establish transfer accuracy. Evaluation is cross-fitted,\n"
         "not nested: trees exclude the test species; other species' upstream detectors can include it.", size=9)
    S.save(fig, "combiner")


def strip(ax, x, y, kinds, size=4, gap=4):
    look = {"pos": (S.TRUTH, S.TRUTH, None), "neg": (S.PAPER, S.MUTED, None),
            "out": (S.PAPER, S.LINE, "////")}
    for k, kind in enumerate(kinds):
        fc, ec, hatch = look[kind]
        ax.add_patch(Rectangle((x + k * (size + gap), y), size, size, fc=fc, ec=ec, lw=0.8, hatch=hatch))


def evaluation():
    fig, ax = canvas(88, 74)
    heading(ax, 1, 71, "Average precision summarises the whole tile ranking")
    note(ax, 1, 66, "Collect eligible 500 bp test tiles; label them from the reference.", color=S.INK)
    strip(ax, 1, 59, ["pos"])
    note(ax, 7, 61, "Reference positive", color=S.INK)
    strip(ax, 32, 59, ["neg"])
    note(ax, 38, 61, "Background", color=S.INK)
    strip(ax, 58, 59, ["out"])
    note(ax, 64, 61, "Excluded", color=S.INK)
    note(ax, 1, 54, "Remove excluded tiles before ranking: ambiguous labels, specified proximity, or N-rich tiles.",
         size=9)
    heading(ax, 1, 47, "Toy ranking: highest score first")
    ranked = ["pos", "pos", "neg", "pos", "neg", "neg", "pos"]
    strip(ax, 8, 37, ranked)
    for k in range(7):
        x = 10 + k * 8
        note(ax, x, 44, str(k + 1), ha="center", color=S.INK)
        if k in (0, 1, 3, 6):
            fraction = {0: "1/1", 1: "2/2", 3: "3/4", 6: "4/7"}[k]
            arrow(ax, (x, 37), (x, 34))
            note(ax, x, 31, fraction, ha="center", color=S.INK)
    note(ax, 68, 39, "... remaining\nbackground tiles", size=9)
    note(ax, 1, 24, "Toy example: AP = mean of 1/1, 2/2, 3/4 and 4/7 = 0.83", color=S.INK)
    note(ax, 1, 18,
         "AP averages precision at positive tiles across the ranking. Perfect ranking gives 1.\n"
         "Random AP is close to the positive share. Equal scores share one threshold.", size=9)
    note(ax, 1, 10,
         "Most chromosome assemblies: 20 or 45 sampled 1 Mb blocks. Both yeasts: whole genomes.\n"
         "Additional scaffold assemblies: qualifying sequences. Sampling schematic is not to scale.\n"
         "Top-ranked share is a different measure: labelled share among the N highest-scoring tiles,\n"
         "where N is the number of reference-positive tiles. Neither measure is merged BED-call precision.", size=9)
    note(ax, 1, 2,
         "Detector cross-validation excludes the scored species and its fold partner. Combiner evaluation is\n"
         "cross-fitted, not nested: its upstream training scores can include the final test species.", size=9)
    S.save(fig, "evaluation")


if __name__ == "__main__":
    S.apply()
    overview()
    detector()
    combiner()
    evaluation()
