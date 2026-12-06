"""Sub-commands and helpers that build and load labelled window tables."""

from __future__ import annotations

import argparse
import logging
import math
from collections import Counter

import numpy as np

from . import commands, datasets
from .encoders import WindowEncoder
from .encoders.combined import embed_in_place
from .genome import Genome, element_windows, overlaps_any, sample_background, spans_by_chromosome
from .intervals import read_bed
from .sequence import dinucleotide_shuffle, gc_fraction
from .signal import TRANSFORMS, SignalTrack

logger = logging.getLogger("bridge")


def _coordinates(name: str) -> tuple[str, int, int]:
    chrom, _, span = name.rpartition(":")
    start, _, end = span.partition("-")
    return chrom, int(start), int(end)


def in_place(encoder: WindowEncoder, table: datasets.Table, genome_path: str | None) -> WindowEncoder:
    """``encoder``, or for one that reads genomic context a stand-in holding the vectors of the windows of ``table``,
    embedded where their ``name`` (``CHROM:START-END``) places them on the genome."""
    if not encoder.needs_context:
        return encoder
    if not genome_path or not table.names:
        raise SystemExit(f"error: {encoder.name} reads each window inside its chromosome: give --genome, and a table "
                         "whose `name` column is CHROM:START-END as `bridge make-dataset --negatives genomic` writes")
    genome = Genome(genome_path)

    def chromosome(name: str) -> str:
        if name not in genome.lengths:
            raise ValueError(f"the windows lie on {name!r}, which is absent from {genome_path}")
        return genome.fetch(name, 0, genome.lengths[name])

    return embed_in_place(encoder, table.names, table.sequences, chromosome)


def cmd_make_dataset(args: argparse.Namespace) -> int:
    if args.window < 1 or not (math.isfinite(args.ratio) and args.ratio >= 0):
        raise SystemExit("error: --window must be positive and --ratio a finite, non-negative number")
    signals = commands.pairs(args.signal, "--signal")
    if signals and args.negatives == "shuffle":
        raise SystemExit("error: shuffled windows have no position, so they cannot carry a --signal value")
    genome = Genome(args.genome)
    rng = np.random.default_rng(args.seed)
    beds = commands.pairs(args.elements, "--elements")
    if args.background in beds:
        raise SystemExit(f"error: {args.background!r} is reserved for the background class")
    positives, everything, class_spans = [], [], {}
    for label, path in beds.items():
        intervals = read_bed(path)
        everything += intervals
        class_spans[label] = spans_by_chromosome(intervals)
        positives += element_windows(genome, intervals, label, args.window)
    if not positives:
        raise SystemExit("error: no element window fits inside the genome")
    if args.multilabel:  # a window carries every class that has an element over its centre
        for row in positives:
            chrom, start, _ = _coordinates(row.name)
            centre = start + args.window // 2
            row.label = datasets.LABEL_SEPARATOR.join(
                label for label in sorted(class_spans)
                if overlaps_any(class_spans[label].get(chrom, ()), centre, centre + 1))
    if args.exclude:
        everything += read_bed(args.exclude)
    rows, unmatched = list(positives), 0
    if args.negatives != "shuffle":
        exclude = spans_by_chromosome(everything, flank=args.window)
        for chrom in sorted({row.group for row in positives}):
            targets = [gc_fraction(row.sequence) for row in positives if row.group == chrom]
            sampled, missing = sample_background(genome, exclude, args.window, targets, args.ratio, rng, [chrom],
                                                 label=args.background, match_gc=args.negatives == "genomic")
            rows += sampled
            unmatched += missing
    else:
        copies = np.full(len(positives), int(args.ratio))
        extra = int(round((args.ratio - int(args.ratio)) * len(positives)))
        copies[rng.choice(len(positives), size=extra, replace=False)] += 1
        for row, n_copies in zip(positives, copies):
            for copy in range(n_copies):
                shuffled = dinucleotide_shuffle(row.sequence, rng)
                rows.append(type(row)(shuffled, args.background, row.group, f"{row.name}:shuffled{copy + 1}"))
    table = datasets.Table([r.sequence for r in rows], [r.label for r in rows], [r.group for r in rows], None,
                           [r.name for r in rows])
    if signals:
        transform = TRANSFORMS[args.transform]
        tracks = {name: SignalTrack(path) for name, path in signals.items()}
        spans = [_coordinates(name) for name in table.names]
        table.target_names = sorted(tracks)
        table.targets = np.array([[float(transform(tracks[name].mean(*span))) for name in table.target_names]
                                  for span in spans])
        for track in tracks.values():
            track.close()
    table, dedup = datasets.deduplicate(table)
    val, test = set(commands.names(args.val_chroms)), set(commands.names(args.test_chroms))
    if val or test:
        if not (val and test) or val & test:
            raise SystemExit("error: give disjoint --val-chroms and --test-chroms together")
        table.splits = ["val" if g in val else "test" if g in test else "train" for g in table.groups or []]
    else:
        table.splits = datasets.assign_splits(table, seed=args.seed)
    if args.species:  # chromosome names repeat between species; keep groups distinct in a merged table
        table.species = [args.species] * len(table)
        table.groups = [f"{args.species}:{group}" for group in table.groups or []]
    datasets.write_table(args.out, table)
    counts = Counter(zip(table.splits, table.labels))
    summary = {
        "out": str(args.out),
        "window": args.window,
        "negatives": args.negatives,
        "rows": {split: {label: counts[(split, label)] for label in sorted(set(table.labels))}
                 for split in datasets.SPLITS},
        "deduplication": dedup,
        "background_windows_not_gc_matched": unmatched,
    }
    if signals:
        summary["targets"] = {"columns": table.target_names, "transform": args.transform}
    if args.negatives == "shuffle":
        summary["warning"] = ("shuffled negatives differ from real DNA in higher-order composition; a detector "
                              "trained on them is a control experiment, not a genome scanner")
    commands.emit(summary)
    genome.close()
    return 0


def load_tables(paths: list[str], background: str, positive: str, targets: list[str]) -> datasets.Table:
    """Read and concatenate tables, then drop repeated sequences."""
    table = datasets.concat([datasets.read_table(path, background, positive, targets=targets) for path in paths])
    table, report = datasets.deduplicate(table, by_targets=bool(targets))
    if report["duplicates_removed"] or report["conflicting_label_sequences_removed"]:
        logger.warning("de-duplication: %s", report)
    return table


def load_training_table(args: argparse.Namespace, targets: list[str]) -> datasets.Table:
    """The window table for ``bridge train``, with a train/val/test assignment."""
    by_species = bool(args.val_species or args.test_species)
    if args.data and (args.train or args.val or args.test):
        raise SystemExit("error: give either --data or --train/--val/--test, not both")
    if args.data:
        table = load_tables(args.data, args.background, args.positive, targets)
    elif args.train and args.val and args.test:
        if by_species:
            raise SystemExit("error: --val-species/--test-species define the split; use them with --data")
        table = datasets.concat([datasets.read_table(path, args.background, args.positive, split, targets)
                                 for split, path in (("train", args.train), ("val", args.val), ("test", args.test))])
        table, report = datasets.deduplicate(table, by_targets=bool(targets))
        if report["duplicates_removed"] or report["conflicting_label_sequences_removed"]:
            logger.warning("de-duplication: %s", report)
    else:
        raise SystemExit("error: window training needs --data, or --train, --val and --test together")
    if by_species:
        table.splits = datasets.species_splits(table, commands.names(args.val_species),
                                               commands.names(args.test_species))
    elif table.splits is None:
        if table.groups is None:
            logger.warning("no 'split' or 'group' column: splitting at random. Windows from the same locus or "
                           "gene family can then fall on both sides of the split and inflate test metrics.")
        table.splits = datasets.assign_splits(table, seed=args.seed)
    return table
