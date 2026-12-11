"""Implementations of the ``bridge`` sub-commands."""

from __future__ import annotations

import argparse
import logging
import shutil
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Iterator

import numpy as np

from . import datasets, serialize
from .calibration import calibrate_thresholds
from .detectors import bundled, resolve
from .encoders import REGISTRY, WindowEncoder, build_encoder, embed_cached, encoder_info
from .genome import Genome, spans_by_chromosome
from .intervals import Interval, read_bed
from .metrics import interval_metrics, unmatched
from .probe import Probe
from .scan import Detector, ScanConfig, adapter_files, encoder_spec, resolve_thresholds, scan_sequence
from .sequence import read_fasta

logger = logging.getLogger("bridge")

#: Stream that receives command results. ``cli.main`` points it at the real standard output and sends
#: everything else written to stdout while a command runs (model code may print) to standard error.
OUTPUT = sys.stdout


def pairs(items: list[str] | None, what: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in items or []:
        key, sep, value = item.partition("=")
        if not sep or not key or not value:
            raise SystemExit(f"error: {what} must be given as NAME=VALUE, got {item!r}")
        if key in out:
            raise SystemExit(f"error: {what} given twice for {key!r}; merge the inputs into one file")
        out[key] = value
    return out


def names(value: str | None) -> list[str]:
    return [name for name in (value or "").split(",") if name]


def _encoder_spec(args: argparse.Namespace) -> dict[str, Any]:
    spec: dict[str, Any] = {"encoder": args.encoder}
    for key, value in pairs(args.encoder_option, "--encoder-option").items():
        if key in ("encoder", "device", "rc_average"):
            raise SystemExit(f"error: set {key} with its own command-line option, not --encoder-option")
        spec[key] = int(value) if value.lstrip("-").isdigit() else value
    if args.rc_average is not None:
        spec["rc_average"] = args.rc_average
    return spec


def emit(payload: Any) -> None:
    """Write a command's result as JSON to the result stream."""
    serialize.dump(payload, OUTPUT, indent=2, sort_keys=True)


def cmd_encoders(args: argparse.Namespace) -> int:
    rows = [("name", "mode", "weights licence", "requires", "GPU")]
    rows += [(i.name, i.mode, i.license, i.requires, "required" if i.gpu_required else "optional")
             for i in REGISTRY.values()]
    widths = [max(len(row[c]) for row in rows) for c in range(len(rows[0]))]
    for row in rows:
        print("  ".join(cell.ljust(width) for cell, width in zip(row, widths)).rstrip(), file=OUTPUT)
    return 0


def _task(args: argparse.Namespace, labels: list[str]) -> str:
    return "multilabel" if args.multilabel or datasets.is_multilabel(labels) else "multiclass"


def cmd_train(args: argparse.Namespace) -> int:
    from .commands_data import in_place, load_training_table
    from .train import train_window_probe
    from .train_dense import train_dense_probe

    window_inputs = {"--data": args.data, "--train": args.train, "--val": args.val, "--test": args.test,
                     "--targets": args.targets, "--val-species": args.val_species,
                     "--test-species": args.test_species, "--prevalence": args.prevalence}
    dense_inputs = {"--genome": args.genome, "--elements": args.elements, "--signal": args.signal,
                    "--pool-bp": args.pool_bp,
                    "--train-chroms": args.train_chroms, "--val-chroms": args.val_chroms,
                    "--test-chroms": args.test_chroms}
    start = None
    if args.start_from:  # adapt an existing detector: its encoder, its classes
        start = Probe.load(resolve(args.start_from))
        own = start.meta["encoder"]["encoder"]
        if args.encoder_option or args.rc_average is not None or args.encoder not in (None, own):
            raise SystemExit("error: --start-from takes the encoder of the detector; drop the encoder options")
        if start.meta.get("mode") != "window":
            raise SystemExit("error: --start-from adapts window detectors only")
        args.encoder = own
    elif not args.encoder:
        raise SystemExit("error: give --encoder, or --start-from to adapt a detector")
    mode = encoder_info(args.encoder).mode
    if "+" in args.encoder:  # a combined encoder trains on a window table placed on its genome
        del dense_inputs["--genome"]
    misplaced = [name for name, value in (dense_inputs if mode == "window" else window_inputs).items() if value]
    if misplaced:
        raise SystemExit(f"error: {args.encoder} is a {mode} encoder and does not take {', '.join(misplaced)}")
    spec = encoder_spec(start, resolve(args.start_from)) if start else _encoder_spec(args)
    encoder = build_encoder(spec, device=args.device)
    if isinstance(encoder, WindowEncoder):
        targets = names(args.targets)
        table = load_training_table(args, targets)
        task = "regression" if targets else _task(args, table.labels)
        classes = targets or datasets.class_order(table.labels, args.background, task != "multilabel")
        probe = train_window_probe(in_place(encoder, table, args.genome), table, classes, cache_dir=args.cache,
                                   n_boot=args.bootstrap, seed=args.seed, baseline=not args.no_baseline, task=task,
                                   prevalence=args.prevalence, start=start)
    else:
        from .signal import SignalTrack

        if not args.genome or bool(args.elements) == bool(args.signal):
            raise SystemExit(f"error: {encoder.name} is a dense encoder; give --genome with either "
                             "--elements LABEL=BED (classification) or --signal NAME=FILE (regression)")
        if args.pool_bp < 0:
            raise SystemExit("error: --pool-bp must not be negative")
        chromosomes = {"train": names(args.train_chroms), "val": names(args.val_chroms),
                       "test": names(args.test_chroms)}
        elements = {label: read_bed(path) for label, path in pairs(args.elements, "--elements").items()}
        signals = {name: SignalTrack(path) for name, path in pairs(args.signal, "--signal").items()}
        genome = Genome(args.genome)
        probe = train_dense_probe(encoder, genome, elements, chromosomes, background=args.background,
                                  max_chunks={"train": args.max_train_chunks, "val": args.max_eval_chunks,
                                              "test": args.max_eval_chunks},
                                  background_ratio=args.background_ratio, n_boot=args.bootstrap, seed=args.seed,
                                  baseline=not args.no_baseline, multilabel=args.multilabel, signals=signals,
                                  transform=args.transform,
                                  pool=max(1, round(args.pool_bp / encoder.bin_size)))
        genome.close()
        for track in signals.values():
            track.close()
    probe.save(args.out)
    for adapter in adapter_files(spec):  # a detector on a fine-tuned encoder carries the fine-tuned weights
        target = Path(args.out) / Path(adapter).name
        if not target.exists() or not target.samefile(adapter):
            shutil.copyfile(adapter, target)
    emit({"model": str(args.out), "task": probe.task, "classes": probe.classes, "thresholds": probe.thresholds,
          "examples": probe.meta["examples"], "metrics": probe.meta["metrics"]})
    return 0


def cmd_finetune(args: argparse.Namespace) -> int:
    from .finetune import run  # PyTorch is needed from here on

    return run(args)


def _read_for(probe: Probe, path: str) -> datasets.Table:
    """A table to evaluate ``probe`` on: every row is kept, repeated sequences included."""
    if probe.is_regression:
        return datasets.read_table(path, targets=probe.classes)
    return datasets.read_table(path, probe.classes[0], probe.classes[1])


def cmd_evaluate(args: argparse.Namespace) -> int:
    from .train import table_targets, task_report

    detector = Detector.load(args.model, device=args.device)
    if not isinstance(detector.encoder, WindowEncoder):
        raise SystemExit("error: 'evaluate' scores labelled windows; for dense detectors compare scan output "
                         "with reference intervals using 'evaluate-calls'")
    probe = detector.probe
    table = _read_for(probe, args.data)
    if args.split:
        table = table.split(args.split)
    t = table_targets(table, probe.classes, probe.task)
    scores = probe.scores(embed_cached(detector.encoder, table.sequences, args.cache))
    report = task_report(probe, t, scores, args.bootstrap, args.seed)
    if table.species is not None:
        species = np.asarray(table.species)
        report["by_species"] = {name: task_report(probe, t[species == name], scores[species == name], 0, args.seed)
                                for name in sorted(set(table.species))}
    emit(report)
    return 0


def cmd_crossval(args: argparse.Namespace) -> int:
    from .commands_data import in_place, load_tables
    from .crossval import cross_validate

    if encoder_info(args.encoder).mode != "window":
        raise SystemExit("error: 'crossval' evaluates window detectors")
    targets = names(args.targets)
    table = load_tables(args.data, args.background, args.positive, targets)
    task = "regression" if targets else _task(args, table.labels)
    classes = targets or datasets.class_order(table.labels, args.background, task != "multilabel")
    encoder = in_place(build_encoder(_encoder_spec(args), device=args.device), table, args.genome)
    report = cross_validate(encoder, table, classes, task, args.by, args.cache, args.bootstrap, args.seed,
                            baseline=not args.no_baseline, jobs=args.jobs, prevalence=args.prevalence)
    if args.json:
        Path(args.json).write_text(serialize.dumps(report, indent=2, sort_keys=True) + "\n")
        emit({"report": str(args.json), "summary": report["summary"]})
    else:
        emit(report)
    return 0


def _annotate(elements, sequence: str, offset: int, motifs, pvalue: float) -> None:
    from .motifs import scan_motifs

    for element in elements:
        hits = scan_motifs(sequence[element.start - offset : element.end - offset], motifs, pvalue)
        element.annotations["motif_counts"] = dict(Counter(hit.name for hit in hits).most_common())


def cmd_scan(args: argparse.Namespace) -> int:
    from . import output

    formats = names(args.formats)
    unknown = sorted(set(formats) - {"bed", "narrowPeak", "tsv", "json"})
    if unknown:
        raise SystemExit(f"error: unknown output format(s) {unknown}; choose from bed, tsv, json")
    detector = Detector.load(args.model, device=args.device)
    screen = Detector.load(args.screen, device=args.device) if args.screen else None
    keep_tracks = args.bedgraph or detector.probe.is_regression  # a regression scan's result is its track
    if detector.probe.is_regression:
        formats = [fmt for fmt in formats if fmt == "json"]
    thresholds = {k: float(v) for k, v in pairs(args.threshold, "--threshold").items()}
    operating = calibration = None
    if args.prevalence is not None and args.call_fraction is not None:
        raise SystemExit("error: give --prevalence or --call-fraction, not both")
    if args.prevalence is not None:
        if detector.probe.is_regression:
            raise SystemExit("error: --prevalence applies to classifiers; this is a regression detector")
        operating = {name: point for name, point in detector.probe.operating_points(args.prevalence).items()
                     if name not in thresholds}  # an explicit threshold replaces the operating point
        thresholds = {**{name: point["threshold"] for name, point in operating.items()}, **thresholds}
    motifs = None
    if args.motifs:
        from .motifs import read_motifs

        motifs = read_motifs(args.motifs)
    tss = None
    if args.genes:
        from .annotate import read_tss

        tss = read_tss(args.genes, args.gene_feature)

    if args.regions:
        genome = Genome(args.fasta)
        regions = spans_by_chromosome(read_bed(args.regions))  # sorted; overlapping regions are merged
        unknown = sorted(set(regions) - set(genome.lengths))
        if unknown:
            raise SystemExit(f"error: regions on sequences absent from {args.fasta}: {unknown}")

    in_context = detector.encoder.mode == "window" and (detector.encoder.needs_context or detector.encoder.flank > 0)
    use_mask = args.max_masked_fraction is not None

    def targets() -> Iterator[tuple[str, int, str, str | None, Any]]:
        """Name, offset, sequence of each stretch to scan; its chromosome if the encoder reads it; its soft mask."""
        if args.regions:
            for chrom in regions:
                whole = genome.fetch(chrom, 0, genome.lengths[chrom]) if in_context else None
                for start, end in regions[chrom]:
                    if start < genome.lengths[chrom]:
                        end = min(end, genome.lengths[chrom])
                        yield (chrom, start, whole[start:end] if in_context else genome.fetch(chrom, start, end), whole,
                               genome.soft_masked(chrom, start, end) if use_mask else None)
        else:
            for name, sequence, *mask in read_fasta(args.fasta, masks=use_mask):
                yield name, 0, sequence, None, mask[0] if use_mask else None

    if args.call_fraction is not None:
        located = ((sequence, whole, offset, masked) for _, offset, sequence, whole, masked in targets())
        calibrated, n_sampled = calibrate_thresholds(detector, located, args.call_fraction, args.max_n_fraction,
                                                     seed=args.seed, max_masked_fraction=args.max_masked_fraction)
        thresholds = {**calibrated, **thresholds}
        calibration = {"call_fraction": args.call_fraction,
                       ("bins_sampled" if detector.mode == "dense" else "windows_sampled"): n_sampled}
    config = ScanConfig(stride=args.stride, min_length=args.min_length, merge_gap=args.merge_gap,
                        max_n_fraction=args.max_n_fraction, min_support=args.min_support, thresholds=thresholds,
                        max_masked_fraction=args.max_masked_fraction)
    elements, tracks, per_sequence, n_masked = [], [], [], 0
    for chrom, offset, sequence, whole, masked in targets():
        result = scan_sequence(detector, sequence, chrom, offset, screen, config, whole, masked)
        n_masked += int(masked.sum()) if use_mask else 0
        if motifs:
            _annotate(result.elements, sequence, offset, motifs, args.motif_pvalue)
        elements += result.elements
        per_sequence.append({"name": chrom, "offset": offset, **result.stats})
        if keep_tracks:
            tracks += [(chrom, track) for track in result.tracks]
        logger.info("%s: %d bp, %d elements", chrom, len(sequence), len(result.elements))
    if tss:
        from .annotate import annotate_nearest_tss

        annotate_nearest_tss(elements, tss)

    stats = {"model": str(args.model), "task": detector.probe.task, "encoder": detector.encoder.spec(),
             "elements": len(elements),
             "bases": sum(s["length"] for s in per_sequence), "sequences": per_sequence}
    used: dict[str, Any] = {}  # what the calls were made with; reported and kept in the JSON output
    if not detector.probe.is_regression:
        used["thresholds"] = resolve_thresholds(detector.probe, thresholds)
        called = Counter()
        for element in elements:
            called[element.label] += element.end - element.start
        used["called_fraction"] = {label: n / max(stats["bases"], 1) for label, n in sorted(called.items())}
        wide = [label for label, fraction in used["called_fraction"].items() if fraction > 0.25]
        if wide and not calibration:  # seen on a fly chromosome: calls merge into stretches of many kb
            logger.warning("more than a quarter of the sequence is called %s: the stored threshold does not suit "
                           "this genome; --call-fraction derives one from the scanned sequence", " and ".join(wide))
    if operating:
        used["operating_points"] = operating
    if calibration:
        used["calibration"] = calibration
    if use_mask:
        used["soft_masked"] = {"max_masked_fraction": args.max_masked_fraction,
                               "fraction_of_bases": n_masked / max(stats["bases"], 1)}
    stats.update(used)
    prefix = Path(args.out)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    written = []
    for fmt in formats:
        path = prefix.with_name(prefix.name + f".{fmt}")
        with open(path, "w") as handle:
            if fmt == "json":
                output.write_json(handle, elements, stats)
            else:
                writers = {"bed": output.write_bed, "narrowPeak": output.write_narrowpeak, "tsv": output.write_tsv}
                writers[fmt](handle, elements)
        written.append(str(path))
    if keep_tracks:
        first = 0 if detector.probe.is_regression else 1
        for column, label in enumerate(detector.probe.outputs, start=first):
            path = prefix.with_name(prefix.name + f".{label}.bedgraph")
            output.write_bedgraph(path, tracks, column)
            written.append(str(path))
    summary = {"task": detector.probe.task, "elements": len(elements),
               "by_label": dict(Counter(e.label for e in elements)), "bases": stats["bases"], "files": written}
    summary.update(used)
    emit(summary)
    return 0


def cmd_combine(args: argparse.Namespace) -> int:
    from . import combine

    if not args.combiner and bool(args.genes) == bool(args.annotation):
        raise SystemExit("error: give --genes (predicted gene models) or --annotation (an existing annotation)")
    kind = "genes" if args.genes else "annotation"
    chosen = args.combiner or [f"{target}-{kind}" for target in names(args.targets)]
    emit(combine.run(args.fasta, args.out, chosen, genes=args.genes, annotation=args.annotation,
                     call_fraction=args.call_fraction, device=args.device, batch_size=args.batch_size))
    return 0


def cmd_combiners(args: argparse.Namespace) -> int:
    from . import combine

    rows = [("name", "target", "needs", "detectors", "trained on")]
    for name in combine.bundled():
        meta = combine.Combiner.load(name).meta
        needs = ("genome, predicted gene models (GFF3)" if any(c.startswith("gene ") for c in meta["columns"])
                 else "genome, annotation (GFF3/GTF)" if "annotated start distance" in meta["columns"] else "genome")
        rows.append((name, meta["target"], needs, ", ".join(d for d, _ in meta.get("detectors", {}).values()),
                     f"{len(meta.get('species', []))} species"))
    widths = [max(len(row[c]) for row in rows) for c in range(len(rows[0]))]
    for row in rows:
        print("  ".join(cell.ljust(width) for cell, width in zip(row, widths)).rstrip(), file=OUTPUT)
    return 0


def cmd_evaluate_calls(args: argparse.Namespace) -> int:
    def load(path: str) -> list[Interval]:
        return [iv for iv in read_bed(path) if args.label is None or iv.name == args.label]

    pred, truth = load(args.pred), load(args.truth)
    report = interval_metrics(pred, truth, args.min_overlap)
    if args.also:  # a reference set is incomplete: what else lies under the calls it does not explain
        left, found = unmatched(pred, truth, args.min_overlap), {}
        for name, path in pairs(args.also, "--also").items():
            rest = unmatched(left, read_bed(path), args.min_overlap)
            found[name], left = len(left) - len(rest), rest
        report["calls_outside_reference"] = {**found, "unexplained": len(left)}
    emit(report)
    return 0


def cmd_info(args: argparse.Namespace) -> int:
    probe = Probe.load(resolve(args.model))
    emit({"task": probe.task, "classes": probe.classes, "thresholds": probe.thresholds,
          "embedding_dim": int(probe.mean.shape[0]), **probe.meta})
    return 0


def cmd_detectors(args: argparse.Namespace) -> int:
    rows = [("name", "task", "predicts", "encoder", "window", "trained on", "use for")]
    for name, path in bundled().items():
        probe = Probe.load(path)
        species = probe.meta.get("species", {})
        trained = f"{len(species.get('train', []))} species" if species else probe.meta.get("genome", "")
        encoder = probe.meta["encoder"]["encoder"] + (" (fine-tuned)" if probe.meta["encoder"].get("adapter") else "")
        rows.append((name, probe.task, ",".join(probe.outputs), encoder,
                     f"{probe.meta.get('window') or probe.meta['bin_size'] * probe.meta.get('pool_bins', 1)} bp",
                     trained, probe.meta.get("use_for", "")))
    widths = [max(len(row[c]) for row in rows) for c in range(len(rows[0]))]
    for row in rows:
        print("  ".join(cell.ljust(width) for cell, width in zip(row, widths)).rstrip(), file=OUTPUT)
    return 0


def cmd_validate(args: argparse.Namespace) -> int:
    from .validation import validate_encoder

    reports = []
    for name in args.encoders:
        logger.info("validating %s", name)
        report = validate_encoder(name, device=args.device, seed=args.seed)
        reports.append(report)
        failed = [c for c in report["checks"] if not c["passed"]]
        print(f"{name}: {'PASS' if report['passed'] else 'FAIL'} ({report['seconds']} s)"
              + "".join(f"\n  failed {c['check']}: {c['detail']}" for c in failed), file=sys.stderr, flush=True)
    if args.json:
        Path(args.json).write_text(serialize.dumps(reports, indent=2) + "\n")
    else:
        emit(reports)
    return 0 if all(r["passed"] for r in reports) else 1


def cmd_serve(args: argparse.Namespace) -> int:
    try:
        import uvicorn
    except ImportError:
        raise SystemExit("error: the server needs the 'api' extra: pip install 'bridge-lm[api]'") from None
    from .server import create_app

    detector = Detector.load(args.model, device=args.device)
    screen = Detector.load(args.screen, device=args.device) if args.screen else None
    uvicorn.run(create_app(detector, screen, max_bases=args.max_bases), host=args.host, port=args.port)
    return 0
