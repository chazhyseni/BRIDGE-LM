"""Fine-tuning a language-model encoder for one detector.

A probe on a frozen encoder can only use what the encoder already makes
linearly readable. Here the encoder itself is adjusted to the feature: low-rank
updates of its attention projections (:mod:`bridge.encoders.adapter`) are
trained together with a linear output layer on the training split of a window
table. The result is an ordinary detector directory with one more file,
``adapter.npz``; the output layer becomes the detector's probe, its thresholds
are chosen on the validation split, and the test split is touched only to
report the metrics, exactly as in ``bridge train``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import time
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from . import commands, datasets
from .encoders import build_encoder
from .encoders.adapter import add_adapters, attach, take_adapters
from .encoders.lm import TokenLMEncoder
from .metrics import auprc
from .sequence import reverse_complement
from .train import table_targets, train_window_probe

logger = logging.getLogger(__name__)
ADAPTER_FILE = "adapter.npz"
STATE_FILE = "finetune_state.npz"  # output layer of a finished training run, until the detector is written


def _validation_sample(sequences: Sequence[str], targets: np.ndarray, outputs: int,
                       seed: int) -> tuple[list[str], np.ndarray]:
    """Draw up to 4,000 validation windows once, keeping both classes for every output."""
    targets = np.asarray(targets, dtype=np.float32)
    if targets.ndim != 2 or targets.shape != (len(sequences), outputs) or not np.isin(targets, [-1, 0, 1]).all():
        raise ValueError("validation targets must have one row per sequence and one column per output, with -1, 0 or 1")
    if not len(targets) or not ((targets == 1).any(axis=0) & (targets == 0).any(axis=0)).all():
        raise ValueError("validation needs examples with and without every label")
    rng = np.random.default_rng(seed)
    eligible = np.flatnonzero((targets >= 0).any(axis=1))
    if len(eligible) <= 4000:
        rows = rng.permutation(eligible)
    else:
        required = {int(rng.choice(np.flatnonzero(targets[:, col] == value)))
                    for col in range(outputs) for value in (0, 1)}
        if len(required) > 4000:
            raise ValueError("validation cannot include both classes for every output in 4,000 windows")
        remaining = np.setdiff1d(eligible, list(required), assume_unique=True)
        rows = rng.permutation(np.concatenate((sorted(required), rng.choice(remaining, 4000 - len(required),
                                                                            replace=False))))
    return [sequences[i] for i in rows], targets[rows]


def _validate(encoder: TokenLMEncoder, head: Any, sequences: Sequence[str], targets: np.ndarray,
              batch_size: int) -> tuple[list[float], list[float]]:
    """Score validation windows with the current adapters and output layer, without dropout or gradients."""
    torch = encoder._torch
    encoder._model.eval()
    head.eval()
    logits = np.empty(targets.shape, dtype=np.float32)
    device = encoder.device
    with torch.inference_mode():
        for lo in range(0, len(sequences), batch_size):
            with torch.autocast(device.split(":")[0], dtype=torch.bfloat16, enabled=device.startswith("cuda")):
                embedded = encoder.embed(sequences[lo:lo + batch_size])
                predicted = head(torch.from_numpy(embedded).to(device))
            logits[lo:lo + len(embedded)] = predicted.float().cpu().numpy()
    losses, ap = [], []
    for col in range(targets.shape[1]):
        known = targets[:, col] >= 0
        truth, score = targets[known, col], logits[known, col]
        losses.append(float(np.mean(np.logaddexp(0, score) - truth * score)))
        ap.append(auprc(truth, score))
    return losses, ap


def finetune(encoder: TokenLMEncoder, sequences: Sequence[str], targets: np.ndarray, epochs: int = 3,
             batch_size: int = 32, rank: int = 16, alpha: float = 32.0, dropout: float = 0.05, lr: float = 2e-4,
             head_lr: float = 1e-3, weight_decay: float = 0.01, seed: int = 0, adapt: str = "attention",
             select_best: bool = False, validation: tuple[Sequence[str], np.ndarray] | None = None,
             ) -> tuple[dict[str, np.ndarray], np.ndarray, np.ndarray, dict[str, Any]]:
    """Train adapters and an output layer on ``sequences``; the encoder is left as it was.

    ``targets`` is ``(n, n_outputs)`` with 1, 0 and -1 (unknown, not counted)
    per output. Each sequence is shown on a random strand per epoch if the
    encoder averages strands. Returns the adapter arrays, the weights and
    intercepts of the output layer, and a record of the run.
    With ``select_best``, score a fixed validation sample every half epoch and
    return the adapter and head with the highest mean validation average precision.
    """
    torch = encoder._torch
    if not isinstance(encoder, TokenLMEncoder) or not encoder.pads or encoder.adapter:
        raise ValueError("fine-tuning needs a language-model encoder that batches with padding and has no adapter yet")
    targets = np.asarray(targets, dtype=np.float32)
    if targets.ndim != 2 or len(targets) != len(sequences) or not len(sequences):
        raise ValueError("targets must be an (n, n_outputs) matrix with one row per sequence")
    if epochs < 1 or batch_size < 1 or rank < 1:
        raise ValueError("epochs, batch size and rank must be positive")
    if not ((targets == 1).any(axis=0) & (targets == 0).any(axis=0)).all():
        raise ValueError("fine-tuning needs training examples with and without every label")
    supervised = np.flatnonzero((targets >= 0).any(axis=1))  # a row without a known label teaches nothing
    sequences, targets = [sequences[i] for i in supervised], targets[supervised]
    if select_best:
        if validation is None:
            raise ValueError("select_best requires validation sequences and targets")
        val_sequences, val_targets = _validation_sample(*validation, targets.shape[1], seed)
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    device = encoder.device
    adapters = add_adapters(encoder._model, rank, alpha, dropout, adapt)
    head = torch.nn.Linear(encoder.dim, targets.shape[1]).to(device)
    groups = [{"params": adapters, "lr": lr}, {"params": list(head.parameters()), "lr": head_lr}]
    optimizer = torch.optim.AdamW(groups, weight_decay=weight_decay)
    steps = epochs * -(-len(sequences) // batch_size)
    started, losses = time.time(), []
    trajectory, best, best_ap, block_start = [], None, -np.inf, 0
    batches_per_epoch = -(-len(sequences) // batch_size)
    try:
        schedule = torch.optim.lr_scheduler.OneCycleLR(  # the rise takes a tenth of the run, two steps at least
            optimizer, max_lr=[lr, head_lr], total_steps=steps, pct_start=0.1 if steps > 10 else min(0.9, 2 / steps))
        for _epoch in range(epochs):
            order = rng.permutation(len(sequences))
            for lo in range(0, len(order), batch_size):
                rows = order[lo : lo + batch_size]
                batch = [sequences[i] for i in rows]
                if encoder.rc_average:
                    forward = rng.random(len(rows)) < 0.5
                    batch = [seq if keep else reverse_complement(seq) for seq, keep in zip(batch, forward)]
                tokens = encoder._tokenize(batch)
                width = max(map(len, tokens))
                ids = np.full((len(tokens), width), encoder._pad_id, dtype=np.int64)
                mask = np.zeros((len(tokens), width), dtype=np.int64)
                for row, token_ids in enumerate(tokens):
                    ids[row, : len(token_ids)] = token_ids
                    mask[row, : len(token_ids)] = 1
                encoder._model.train()
                wanted = torch.from_numpy(targets[rows]).to(device)
                with torch.autocast(device.split(":")[0], dtype=torch.bfloat16, enabled=device.startswith("cuda")):
                    logits = head(encoder._pooled(torch.from_numpy(ids).to(device), torch.from_numpy(mask).to(device)))
                known = wanted >= 0
                loss = torch.nn.functional.binary_cross_entropy_with_logits(logits.float()[known], wanted[known])
                optimizer.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(adapters + list(head.parameters()), 1.0)
                optimizer.step()
                schedule.step()
                losses.append(float(loss.item()))
                if len(losses) % max(1, steps // 10) == 0:
                    logger.info("fine-tuning step %d of %d, loss %.3f, %.0f s", len(losses), steps,
                                float(np.mean(losses[-max(1, steps // 10):])), time.time() - started)
                batch_step = lo // batch_size + 1
                if select_best and batch_step in ((batches_per_epoch + 1) // 2, batches_per_epoch):
                    val_loss, val_ap = _validate(encoder, head, val_sequences, val_targets, batch_size)
                    point = {"step": len(losses), "epoch": _epoch + batch_step / batches_per_epoch,
                             "training_loss": float(np.mean(losses[block_start:])),
                             "validation_loss": val_loss, "validation_ap": val_ap}
                    trajectory.append(point)
                    block_start = len(losses)
                    logger.info("fine-tuning validation %s", json.dumps(point))
                    mean_ap = float(np.mean(val_ap))
                    if mean_ap > best_ap:
                        best_ap = mean_ap
                        best = ([parameter.detach().cpu().clone() for parameter in adapters],
                                {name: value.detach().cpu().clone() for name, value in head.state_dict().items()})
                        best_step = len(losses)
                    head.train()
        if best is not None:
            with torch.no_grad():
                for parameter, kept in zip(adapters, best[0]):
                    parameter.copy_(kept)
            head.load_state_dict(best[1])
    finally:
        arrays = take_adapters(encoder._model)
        encoder._model.eval()
    tenth = max(1, len(losses) // 10)
    record = {"epochs": epochs, "batch_size": batch_size, "rank": rank, "alpha": alpha, "dropout": dropout, "lr": lr,
              "head_lr": head_lr, "weight_decay": weight_decay, "steps": len(losses), "windows": len(sequences),
              "first_loss": float(np.mean(losses[:tenth])), "last_loss": float(np.mean(losses[-tenth:])),
              "seconds": round(time.time() - started, 1), "device": device}
    if adapt != "attention":
        record["adapt"] = adapt
    if select_best:
        record.update({"validation": trajectory, "validation_windows": len(val_sequences), "best_step": best_step})
    return (arrays, head.weight.detach().float().cpu().numpy().astype(np.float64),
            head.bias.detach().float().cpu().numpy().astype(np.float64), record)


def _request(args: argparse.Namespace, spec: dict[str, Any], sequences: Sequence[str], targets: np.ndarray,
             classes: Sequence[str], task: str, validation: tuple[Sequence[str], np.ndarray] | None = None) -> str:
    """What a training run was asked to do, as text: two runs with the same text train the same thing."""
    digest = hashlib.sha256()
    for sequence in sequences:
        digest.update(sequence.encode())
        digest.update(b"\n")
    digest.update(np.ascontiguousarray(targets, dtype=np.float32).tobytes())
    options = {}
    if args.alpha != 32.0:
        options["alpha"] = args.alpha
    if args.adapt != "attention":
        options["adapt"] = args.adapt
    if args.select_best:
        val_digest = hashlib.sha256()
        for sequence in validation[0]:
            val_digest.update(sequence.encode())
            val_digest.update(b"\n")
        val_digest.update(np.ascontiguousarray(validation[1], dtype=np.float32).tobytes())
        options.update({"select_best": True, "validation": val_digest.hexdigest()})
    return json.dumps({"encoder": spec, "epochs": args.epochs, "batch_size": args.batch_size, "rank": args.rank,
                       "lr": args.learning_rate, "seed": args.seed, "classes": list(classes), "task": task,
                       "training": digest.hexdigest(), **options}, sort_keys=True, default=str)


def _trained(out: Path, request: str) -> tuple[np.ndarray, np.ndarray, dict[str, Any]] | None:
    """The output layer and record a finished training run left in `out`, if it was this same run."""
    if not ((out / STATE_FILE).is_file() and (out / ADAPTER_FILE).is_file()):
        return None
    with np.load(out / STATE_FILE) as saved:
        if str(saved["request"]) != request:
            return None
        return saved["coef"], saved["intercept"], json.loads(str(saved["record"]))


def run(args: argparse.Namespace) -> int:
    """``bridge finetune``: adapt the encoder on the training split, then build and evaluate the detector."""
    from .commands_data import load_training_table

    encoder = build_encoder(commands._encoder_spec(args), device=args.device)
    if not isinstance(encoder, TokenLMEncoder):
        raise SystemExit(f"error: {args.encoder} is not a language-model encoder; only those can be fine-tuned")
    table = load_training_table(args, [])
    task = commands._task(args, table.labels)
    classes = datasets.class_order(table.labels, args.background, task != "multilabel")
    if task == "multiclass" and len(classes) != 2:
        raise SystemExit("error: fine-tuning takes one positive class, or --multilabel for several labels")
    train = table.split("train")
    targets = table_targets(train, classes, task)
    validation = None
    if args.select_best:
        val = table.split("val")
        validation = (val.sequences, table_targets(val, classes, task).reshape(len(val.sequences), -1))
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    request = _request(args, encoder.spec(), train.sequences, targets, classes, task, validation)
    state = _trained(out, request)
    if state is None:
        arrays, coef, intercept, record = finetune(
            encoder, train.sequences, targets.reshape(len(targets), -1), epochs=args.epochs,
            batch_size=args.batch_size, rank=args.rank, alpha=args.alpha, adapt=args.adapt,
            select_best=args.select_best, validation=validation, lr=args.learning_rate, seed=args.seed)
        np.savez(out / ADAPTER_FILE, **arrays)
        # Training is the expensive part and evaluation follows it: what was trained is on disk before evaluation
        # starts, so an interrupted run resumes at the evaluation.
        np.savez(out / (STATE_FILE + ".tmp.npz"), coef=coef, intercept=intercept, record=json.dumps(record),
                 request=request)
        (out / (STATE_FILE + ".tmp.npz")).replace(out / STATE_FILE)
    else:
        coef, intercept, record = state
        logger.info("found the adapter and output layer of this training run in %s; not training again", out)
    attach(encoder, out / ADAPTER_FILE)
    probe = train_window_probe(encoder, table, classes, n_boot=args.bootstrap, seed=args.seed,
                               baseline=not args.no_baseline, task=task, prevalence=args.prevalence,
                               head=(coef, intercept))
    probe.meta["finetune"] = record
    probe.save(out)
    (out / STATE_FILE).unlink()
    commands.emit({"model": str(out), "task": probe.task, "classes": probe.classes, "thresholds": probe.thresholds,
                   "examples": probe.meta["examples"], "metrics": probe.meta["metrics"], "finetune": record})
    return 0
