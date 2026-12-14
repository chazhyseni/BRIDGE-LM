"""Command-line interface: ``bridge <command>``."""

from __future__ import annotations

import argparse
import contextlib
import logging
import sys
from typing import Sequence

from . import __version__, commands, commands_data
from .signal import TRANSFORMS


def _common(parser: argparse.ArgumentParser, device: bool = True) -> None:
    if device:
        parser.add_argument("--device", help="device for PyTorch encoders, e.g. cuda, cuda:1, cpu (default: cuda if "
                                             "available)")
    parser.add_argument("--seed", type=int, default=0, help="random seed (default: 0)")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="bridge",
        description="BRIDGE-LM: locate regulatory elements in a genome without functional data, with detectors "
                    "built on DNA sequence models and combiners that add gene models.",
    )
    parser.add_argument("--version", action="version", version=f"bridge-lm {__version__}")
    parser.add_argument("-v", "--verbose", action="store_true", help="log progress to stderr")
    sub = parser.add_subparsers(dest="command", required=True, metavar="command")

    p = sub.add_parser("encoders", help="list the supported encoders")
    p.set_defaults(func=commands.cmd_encoders)

    p = sub.add_parser("detectors", help="list the reference detectors shipped with the package")
    p.set_defaults(func=commands.cmd_detectors)

    p = sub.add_parser("make-dataset", help="build a labelled window table from a genome and BED files")
    p.add_argument("--genome", required=True, help="genome FASTA (indexed on first use)")
    p.add_argument("--elements", action="append", required=True, metavar="LABEL=BED",
                   help="element intervals for one class; repeat for several classes")
    p.add_argument("--window", type=int, required=True, help="window length in bp, centred on each element")
    p.add_argument("--out", required=True, help="output table (.csv or .tsv, optionally .gz)")
    p.add_argument("--negatives", choices=("genomic", "uniform", "shuffle"), default="genomic",
                   help="background windows away from all elements: genomic windows matched in G+C to the "
                        "positives (default), genomic windows drawn uniformly (what a scan sees), or "
                        "dinucleotide-shuffled positives (a weak control)")
    p.add_argument("--ratio", type=float, default=1.0, help="background windows per element window (default: 1)")
    p.add_argument("--exclude", help="BED of additional regions background windows must avoid")
    p.add_argument("--multilabel", action="store_true",
                   help="label each window with every class that has an element over its centre (labels joined by |)")
    p.add_argument("--signal", action="append", metavar="NAME=FILE",
                   help="bigWig or bedGraph track; its mean over each window becomes a numeric target column")
    p.add_argument("--transform", choices=sorted(TRANSFORMS), default="log1p",
                   help="transform applied to --signal values (default: log1p)")
    p.add_argument("--species", help="species name written to a 'species' column, for multi-species tables")
    p.add_argument("--val-chroms", help="comma-separated validation chromosomes")
    p.add_argument("--test-chroms", help="comma-separated test chromosomes")
    p.add_argument("--background", default="background", help="name of the background class")
    _common(p, device=False)
    p.set_defaults(func=commands_data.cmd_make_dataset)

    p = sub.add_parser("train", help="train a detector (probe on a frozen encoder) and evaluate it")
    p.add_argument("--encoder", help="encoder name (see 'bridge encoders')")
    p.add_argument("--start-from", metavar="DETECTOR",
                   help="instead of --encoder: adapt this window detector (directory or bundled name) to the "
                        "labelled windows of --data; its weights are kept, shifted towards them, or refitted, "
                        "whichever validates best on them")
    p.add_argument("--out", required=True, help="output directory for the trained detector")
    p.add_argument("--encoder-option", action="append", metavar="KEY=VALUE",
                   help="encoder option, e.g. k=5 or model=/path/to/local/checkpoint")
    strand = p.add_mutually_exclusive_group()
    strand.add_argument("--rc-average", dest="rc_average", action="store_true", default=None,
                        help="average embeddings over both strands")
    strand.add_argument("--no-rc-average", dest="rc_average", action="store_false",
                        help="embed the given strand only")
    p.add_argument("--multilabel", action="store_true",
                   help="independent yes/no output per label instead of mutually exclusive classes")
    group = p.add_argument_group("window encoders")
    group.add_argument("--data", action="append",
                       help="table with sequence,label[,group][,species][,split] columns; repeat to merge tables")
    group.add_argument("--train", help="training table (use with --val and --test instead of --data)")
    group.add_argument("--val", help="validation table")
    group.add_argument("--test", help="test table")
    group.add_argument("--targets", help="comma-separated numeric columns to predict (trains a regression detector)")
    group.add_argument("--prevalence", type=float,
                       help="expected fraction of positive windows in the sequence to be scanned; the call "
                            "thresholds are then chosen for that class balance instead of the table's")
    group.add_argument("--val-species", help="comma-separated species held out for validation")
    group.add_argument("--test-species", help="comma-separated species held out for testing")
    group.add_argument("--positive", default="element", help="class name given to numeric label 1")
    group.add_argument("--cache", help="directory for cached embeddings")
    group = p.add_argument_group("dense encoders")
    group.add_argument("--genome", help="genome FASTA; also the genome on which the windows of --data lie, for a "
                                        "combined encoder (WINDOW+DENSE)")
    group.add_argument("--elements", action="append", metavar="LABEL=BED", help="element intervals for one class")
    group.add_argument("--signal", action="append", metavar="NAME=FILE",
                       help="bigWig or bedGraph track to predict per bin (trains a regression detector)")
    group.add_argument("--transform", choices=sorted(TRANSFORMS), default="log1p",
                       help="transform applied to --signal values (default: log1p)")
    group.add_argument("--train-chroms", help="comma-separated training chromosomes")
    group.add_argument("--val-chroms", help="comma-separated validation chromosomes")
    group.add_argument("--test-chroms", help="comma-separated test chromosomes")
    group.add_argument("--max-train-chunks", type=int, help="embed at most this many training chunks")
    group.add_argument("--max-eval-chunks", type=int, help="embed at most this many chunks per evaluation split")
    group.add_argument("--pool-bp", type=int, default=0,
                       help="average the embeddings of the bins within this many bp around each bin (default: none)")
    group.add_argument("--background-ratio", type=float, default=10.0,
                       help="background bins kept per element bin in training (default: 10)")
    p.add_argument("--background", default="background", help="name of the background class")
    p.add_argument("--bootstrap", type=int, default=1000, help="bootstrap resamples for confidence intervals")
    p.add_argument("--no-baseline", action="store_true", help="skip the k-mer baseline comparison")
    _common(p)
    p.set_defaults(func=commands.cmd_train)

    p = sub.add_parser("finetune", help="fine-tune a language-model encoder (LoRA) into a detector and evaluate it")
    p.add_argument("--encoder", required=True, help="language-model encoder name (see 'bridge encoders')")
    p.add_argument("--out", required=True, help="output directory for the detector and its adapter")
    p.add_argument("--encoder-option", action="append", metavar="KEY=VALUE",
                   help="encoder option, e.g. layer=13 or pooling=last")
    strand = p.add_mutually_exclusive_group()
    strand.add_argument("--rc-average", dest="rc_average", action="store_true", default=None,
                        help="score both strands (training then shows each window on a random strand)")
    strand.add_argument("--no-rc-average", dest="rc_average", action="store_false", help="use the given strand only")
    p.add_argument("--data", action="append",
                   help="table with sequence,label[,group][,species][,split] columns; repeat to merge tables")
    p.add_argument("--train", help="training table (use with --val and --test instead of --data)")
    p.add_argument("--val", help="validation table")
    p.add_argument("--test", help="test table")
    p.add_argument("--val-species", help="comma-separated species held out for validation")
    p.add_argument("--test-species", help="comma-separated species held out for testing")
    p.add_argument("--multilabel", action="store_true", help="independent yes/no output per label")
    p.add_argument("--positive", default="element", help="class name given to numeric label 1")
    p.add_argument("--background", default="background", help="name of the background class")
    p.add_argument("--prevalence", type=float,
                   help="expected fraction of positive windows in the sequence to be scanned (sets the thresholds)")
    p.add_argument("--epochs", type=int, default=3, help="passes over the training windows (default: 3)")
    p.add_argument("--batch-size", type=int, default=32, help="windows per step (default: 32)")
    p.add_argument("--rank", type=int, default=16, help="rank of the weight updates (default: 16)")
    p.add_argument("--alpha", type=float, default=32.0, help="scale numerator of the LoRA updates (default: 32)")
    p.add_argument("--adapt", choices=("attention", "all"), default="attention",
                   help="adapt attention projections only, or also MLP projections (default: attention)")
    p.add_argument("--select-best", action="store_true",
                   help="validate every half epoch and keep the highest mean validation average precision")
    p.add_argument("--learning-rate", type=float, default=2e-4, help="peak learning rate of the adapters")
    p.add_argument("--bootstrap", type=int, default=1000, help="bootstrap resamples for confidence intervals")
    p.add_argument("--no-baseline", action="store_true", help="skip the k-mer baseline comparison")
    _common(p)
    p.set_defaults(func=commands.cmd_finetune)

    p = sub.add_parser("crossval", help="leave-one-species-out (or group-out) evaluation of a window encoder")
    p.add_argument("--encoder", required=True, help="encoder name (see 'bridge encoders')")
    p.add_argument("--data", action="append", required=True,
                   help="table with a 'species' (or 'group') column; repeat to merge tables")
    p.add_argument("--by", choices=("species", "group"), default="species", help="column to hold out by")
    p.add_argument("--genome", help="genome on which the windows lie (combined encoders, WINDOW+DENSE)")
    p.add_argument("--encoder-option", action="append", metavar="KEY=VALUE", help="encoder option")
    strand = p.add_mutually_exclusive_group()
    strand.add_argument("--rc-average", dest="rc_average", action="store_true", default=None,
                        help="average embeddings over both strands")
    strand.add_argument("--no-rc-average", dest="rc_average", action="store_false",
                        help="embed the given strand only")
    p.add_argument("--targets", help="comma-separated numeric columns to predict (regression)")
    p.add_argument("--multilabel", action="store_true", help="independent yes/no output per label")
    p.add_argument("--positive", default="element", help="class name given to numeric label 1")
    p.add_argument("--background", default="background", help="name of the background class")
    p.add_argument("--cache", help="directory for cached embeddings")
    p.add_argument("--bootstrap", type=int, default=200, help="bootstrap resamples for confidence intervals")
    p.add_argument("--no-baseline", action="store_true", help="skip the k-mer baseline comparison")
    p.add_argument("--jobs", type=int, default=1, help="folds fitted in parallel (default: 1)")
    p.add_argument("--prevalence", type=float,
                   help="choose thresholds for this fraction of positive windows and report the precision "
                        "expected at it in every held-out group")
    p.add_argument("--json", help="write the full report to this file and print only the summary")
    _common(p)
    p.set_defaults(func=commands.cmd_crossval)

    p = sub.add_parser("evaluate", help="evaluate a window detector on a labelled table")
    p.add_argument("--model", required=True, help="detector directory or bundled detector name")
    p.add_argument("--data", required=True, help="labelled table")
    p.add_argument("--split", choices=("train", "val", "test"), help="evaluate only this split of the table")
    p.add_argument("--cache", help="directory for cached embeddings")
    p.add_argument("--bootstrap", type=int, default=1000, help="bootstrap resamples for confidence intervals")
    _common(p)
    p.set_defaults(func=commands.cmd_evaluate)

    p = sub.add_parser("scan", help="scan sequences: call elements, or predict a signal track")
    p.add_argument("--model", required=True, help="detector directory or bundled detector name")
    p.add_argument("--fasta", required=True, help="sequences to scan")
    p.add_argument("--out", required=True, help="output prefix")
    p.add_argument("--regions", help="BED of regions to scan instead of whole records (overlaps are merged)")
    p.add_argument("--screen", help="window detector used as a first-pass filter (window detectors only)")
    p.add_argument("--stride", type=int, help="window step in bp, at most the window length (default: window/4)")
    p.add_argument("--prevalence", type=float,
                   help="expected fraction of positive windows in this sequence; sets every class threshold "
                        "from the detector's validation curve (--threshold still overrides single classes)")
    p.add_argument("--call-fraction", type=float,
                   help="classifiers: set every class threshold so that this fraction of the windows (bins, for "
                        "dense detectors) of the scanned sequence scores as positive (calibrated on the sequence "
                        "itself, no labels)")
    p.add_argument("--threshold", action="append", metavar="LABEL=P",
                   help="override a class's probability threshold (per window, or per bin for dense detectors)")
    p.add_argument("--min-support", type=float, default=0.5,
                   help="window detectors: fraction of the windows covering a bin that must be positive (default: 0.5)")
    p.add_argument("--min-length", type=int, help="minimum element length in bp")
    p.add_argument("--merge-gap", type=int, help="merge calls of one class separated by at most this many bp")
    p.add_argument("--max-n-fraction", type=float, default=0.1, help="skip windows/bins with more N than this")
    p.add_argument("--max-masked-fraction", type=float,
                   help="skip windows/bins of which more than this is soft-masked (lower-case) in the FASTA, "
                        "e.g. 0.5 for repeats; they are skipped as N-rich windows are (default: ignore masking)")
    p.add_argument("--formats", default="bed,narrowPeak,tsv,json",
                   help="comma-separated outputs: bed, narrowPeak, tsv, json")
    p.add_argument("--bedgraph", action="store_true", help="also write per-class probability tracks")
    p.add_argument("--motifs", help="MEME or JASPAR motif file; hits are counted per element")
    p.add_argument("--motif-pvalue", type=float, default=1e-4, help="per-position motif p-value (default: 1e-4)")
    p.add_argument("--genes", help="GTF/GFF3 annotation; the nearest TSS is reported per element")
    p.add_argument("--gene-feature", default="gene", help="annotation feature that defines a TSS (default: gene)")
    _common(p)
    p.set_defaults(func=commands.cmd_scan)

    p = sub.add_parser("combine", help="score 500 bp tiles of a genome by combining the fine-tuned "
                                       "detectors with gene models or an existing annotation")
    p.add_argument("--fasta", required=True, help="genome to score (soft-masked if available)")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--genes", help="GFF3 of gene models predicted from this assembly, e.g. by Helixer")
    p.add_argument("--annotation", help="existing annotation of this assembly (GFF3 or GTF) with transcript rows; "
                                        "give this or --genes")
    p.add_argument("--targets", default="tss", help="comma-separated targets (default: tss); see `bridge combiners`")
    p.add_argument("--combiner", action="append", metavar="NAME_OR_DIR",
                   help="use this combiner instead of the bundled one for a target (repeatable)")
    p.add_argument("--call-fraction", type=float, default=0.01,
                   help="share of tiles written to TARGET.bed, highest scores first (default: 0.01)")
    p.add_argument("--batch-size", type=int, default=2048, help="tiles embedded at a time (default: 2048)")
    _common(p)
    p.set_defaults(func=commands.cmd_combine)

    p = sub.add_parser("combiners", help="list the combiners shipped with the package")
    p.set_defaults(func=commands.cmd_combiners)

    p = sub.add_parser("evaluate-calls", help="compare called elements with reference intervals")
    p.add_argument("--pred", required=True, help="BED of called elements")
    p.add_argument("--truth", required=True, help="BED of reference elements")
    p.add_argument("--also", action="append", metavar="NAME=BED",
                   help="other annotations (repeatable): calls that match no reference element are counted under "
                        "the first of these they match, the rest as unexplained")
    p.add_argument("--label", help="restrict both files to intervals with this name")
    p.add_argument("--min-overlap", type=float, default=0.5,
                   help="fraction of the shorter interval that must be shared for a match (default: 0.5)")
    p.set_defaults(func=commands.cmd_evaluate_calls)

    p = sub.add_parser("info", help="show a detector's metadata and recorded metrics")
    p.add_argument("--model", required=True, help="detector directory or bundled detector name")
    p.set_defaults(func=commands.cmd_info)

    p = sub.add_parser("validate", help="self-test encoders with synthetic data")
    p.add_argument("encoders", nargs="+", help="encoder names")
    p.add_argument("--json", help="write the full report to this file instead of stdout")
    _common(p)
    p.set_defaults(func=commands.cmd_validate)

    p = sub.add_parser("serve", help="serve a detector over HTTP")
    p.add_argument("--model", required=True, help="detector directory or bundled detector name")
    p.add_argument("--screen", help="window detector used as a first-pass filter")
    p.add_argument("--host", default="127.0.0.1", help="bind address (default: 127.0.0.1)")
    p.add_argument("--port", type=int, default=8000)
    p.add_argument("--max-bases", type=int, default=2_000_000, help="largest sequence accepted per request")
    _common(p)
    p.set_defaults(func=commands.cmd_serve)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    logging.basicConfig(level=logging.INFO if args.verbose else logging.WARNING, stream=sys.stderr,
                        format="%(asctime)s %(levelname)s %(name)s: %(message)s")
    commands.OUTPUT = sys.stdout
    try:
        with contextlib.redirect_stdout(sys.stderr):  # keep stdout clean for the command's result
            return int(args.func(args))
    except (ValueError, KeyError, OSError, EOFError, ImportError) as exc:
        message = exc.args[0] if isinstance(exc, KeyError) and exc.args else exc
        print(f"error: {message}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
