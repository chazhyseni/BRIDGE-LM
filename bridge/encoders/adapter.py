"""Low-rank adapters (LoRA) on language-model attention and optional MLP projections.

Fine-tuning leaves the released weights untouched and trains, for every
selected projection ``W``, two small matrices whose product is added to it:
``W + B A``. An adapter file holds these matrices. Loading it adds the
products to the weights once, so an adapted encoder costs exactly what the
released one costs, and the file is a few megabytes instead of a second copy
of the model.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import numpy as np
import torch

#: Names under which the supported models keep the linear maps of their attention.
PROJECTIONS = ("q_proj", "k_proj", "v_proj", "o_proj", "query", "key", "value")
MLP_PROJECTIONS = ("gate_proj", "up_proj", "down_proj", "fc1", "fc2")


class LoRA(torch.nn.Module):
    """``base(x) + B A x``; ``B`` starts at zero, so the adapted layer starts as the released one."""

    def __init__(self, base: torch.nn.Linear, rank: int, alpha: float, dropout: float) -> None:
        super().__init__()
        self.base, self.scale, self.dropout = base, alpha / rank, torch.nn.Dropout(dropout)
        self.a = torch.nn.Parameter(torch.randn(rank, base.in_features, device=base.weight.device) * 0.01)
        self.b = torch.nn.Parameter(torch.zeros(base.out_features, rank, device=base.weight.device))

    def forward(self, x):
        return self.base(x) + (self.dropout(x) @ self.a.T.to(x.dtype) @ self.b.T.to(x.dtype)) * self.scale


def _projections(model: torch.nn.Module, adapt: str = "attention") -> dict[str, tuple[torch.nn.Module, str]]:
    found = {}
    for path, parent in model.named_modules():
        for name, child in parent.named_children():
            mlp = name in MLP_PROJECTIONS or (
                name == "dense" and path.rsplit(".", 1)[-1] in ("intermediate", "output") and "attention" not in path
            )
            if (name in PROJECTIONS or (adapt == "all" and mlp)) and isinstance(child, (torch.nn.Linear, LoRA)):
                found[f"{path}.{name}" if path else name] = (parent, name)
    return found


def add_adapters(model: torch.nn.Module, rank: int = 16, alpha: float = 32.0, dropout: float = 0.05,
                 adapt: str = "attention") -> list[Any]:
    """Freeze ``model`` and wrap attention, or attention and MLP projections; return trainable parameters."""
    if adapt not in ("attention", "all"):
        raise ValueError("adapt must be 'attention' or 'all'")
    if rank < 1 or not np.isfinite(alpha) or alpha <= 0:
        raise ValueError("rank and alpha must be positive and finite")
    for parameter in model.parameters():
        parameter.requires_grad_(False)
    projections = _projections(model, adapt)
    if not projections:
        raise ValueError("the model has no attention projections that an adapter could be attached to")
    trainable = []
    for parent, name in projections.values():
        wrapped = LoRA(getattr(parent, name), rank, alpha, dropout)
        setattr(parent, name, wrapped)
        trainable += [wrapped.a, wrapped.b]
    return trainable


def take_adapters(model: torch.nn.Module) -> dict[str, np.ndarray]:
    """Put the released layers back and return what was trained: ``PATH|a`` and ``PATH|b`` with ``W += b a``."""
    arrays = {}
    for path, (parent, name) in _projections(model, "all").items():
        wrapped = getattr(parent, name)
        if isinstance(wrapped, LoRA):
            setattr(parent, name, wrapped.base)
            arrays[f"{path}|a"] = (wrapped.a.detach().float() * wrapped.scale).cpu().numpy().astype(np.float16)
            arrays[f"{path}|b"] = wrapped.b.detach().float().cpu().numpy().astype(np.float16)
    return arrays


def merge(model: torch.nn.Module, arrays: dict[str, np.ndarray]) -> None:
    """Add the weight updates of an adapter to the projections of ``model``."""
    projections = _projections(model, "all")
    paths = sorted({key.rpartition("|")[0] for key in arrays})
    unknown = [path for path in paths if path not in projections]
    if unknown or not paths:
        raise ValueError(f"the adapter does not fit this model (no projection {unknown[:3] or 'at all'})")
    with torch.no_grad():
        for path in paths:
            parent, name = projections[path]
            weight = getattr(parent, name).weight
            a, b = (torch.from_numpy(arrays[f"{path}|{part}"].astype(np.float32)) for part in "ab")
            if (b.shape[0], a.shape[1]) != tuple(weight.shape) or a.shape[0] != b.shape[1]:
                raise ValueError(f"the adapter does not fit this model (shape of {path})")
            weight += (b @ a).to(weight)


def sha256(path: str | Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def attach(encoder: Any, path: str | Path, expected_sha256: str | None = None) -> None:
    """Merge the adapter file ``path`` into an encoder and record it in the encoder's specification."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"adapter file not found: {path} (an adapted detector is loaded from its directory)")
    digest = sha256(path)
    if expected_sha256 is not None and digest != expected_sha256:
        raise ValueError(f"{path} is not the adapter this detector was trained with (SHA-256 differs)")
    if encoder.adapter:
        raise ValueError("the encoder already carries an adapter")
    with np.load(path, allow_pickle=False) as arrays:
        merge(encoder._model, dict(arrays))
    encoder.adapter = {"adapter": path.name, "adapter_sha256": digest}
