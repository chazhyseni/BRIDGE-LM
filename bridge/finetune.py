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
import logging
import time
from pathlib import Path
from typing import Any, Sequence

import numpy as np

from . import commands, datasets
from .encoders import build_encoder
from .encoders.adapter import add_adapters, attach, take_adapters
from .encoders.lm import TokenLMEncoder
from .sequence import reverse_complement
from .train import table_targets, train_window_probe

logger = logging.getLogger(__name__)
ADAPTER_FILE = "adapter.npz"


def finetune(encoder: TokenLMEncoder, sequences: Sequence[str], targets: np.ndarray, epochs: int = 3,
             batch_size: int = 32, rank: int = 16, alpha: float = 32.0, dropout: float = 0.05, lr: float = 2e-4,
             head_lr: float = 1e-3, weight_decay: float = 0.01, seed: int = 0,
             ) -> tuple[dict[str, np.ndarray], np.ndarray, np.ndarray, dict[str, Any]]:
    """Train adapters and an output layer on ``sequences``; the encoder is left as it was.

    ``targets`` is ``(n, n_outputs)`` with 1, 0 and -1 (unknown, not counted)
    per output. Each sequence is shown on a random strand per epoch if the
    encoder averages strands. Returns the adapter arrays, the weights and
    intercepts of the output layer, and a record of the run.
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
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    device = encoder.device
    adapters = add_adapters(encoder._model, rank, alpha, dropout)
    head = torch.nn.Linear(encoder.dim, targets.shape[1]).to(device)
    groups = [{"params": adapters, "lr": lr}, {"params": list(head.parameters()), "lr": head_lr}]
    optimizer = torch.optim.AdamW(groups, weight_decay=weight_decay)
    steps = epochs * -(-len(sequences) // batch_size)
    started, losses = time.time(), []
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
    finally:
        arrays = take_adapters(encoder._model)
        encoder._model.eval()
    tenth = max(1, len(losses) // 10)
    record = {"epochs": epochs, "batch_size": batch_size, "rank": rank, "alpha": alpha, "dropout": dropout, "lr": lr,
              "head_lr": head_lr, "weight_decay": weight_decay, "steps": len(losses), "windows": len(sequences),
              "first_loss": float(np.mean(losses[:tenth])), "last_loss": float(np.mean(losses[-tenth:])),
              "seconds": round(time.time() - started, 1), "device": device}
    return (arrays, head.weight.detach().float().cpu().numpy().astype(np.float64),
            head.bias.detach().float().cpu().numpy().astype(np.float64), record)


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
    arrays, coef, intercept, record = finetune(
        encoder, train.sequences, targets.reshape(len(targets), -1), epochs=args.epochs, batch_size=args.batch_size,
        rank=args.rank, lr=args.learning_rate, seed=args.seed)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    np.savez(out / ADAPTER_FILE, **arrays)
    attach(encoder, out / ADAPTER_FILE)
    probe = train_window_probe(encoder, table, classes, n_boot=args.bootstrap, seed=args.seed,
                               baseline=not args.no_baseline, task=task, prevalence=args.prevalence,
                               head=(coef, intercept))
    probe.meta["finetune"] = record
    probe.save(out)
    commands.emit({"model": str(out), "task": probe.task, "classes": probe.classes, "thresholds": probe.thresholds,
                   "examples": probe.meta["examples"], "metrics": probe.meta["metrics"], "finetune": record})
    return 0
