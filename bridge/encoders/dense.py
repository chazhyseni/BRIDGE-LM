"""Dense encoders: long-context sequence-to-function trunks.

Enformer, Borzoi and AlphaGenome were trained to predict thousands of
functional-genomics tracks from sequence. Their trunk activations, taken
before the track heads, give one embedding per output bin with long-range
context. For regulatory-element tasks these supervised trunks are the
strongest frozen representations currently available.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from ..sequence import encode_bases
from .base import DenseEncoder, local_checkpoint
from .lm import load_checkpoint_state, require_torch, resolve_device


def _one_hot(chunks: list[str]) -> np.ndarray:
    """``(n, length, 4)`` float32 one-hot encoding; ``N`` is all zeros."""
    codes = np.stack([encode_bases(chunk) for chunk in chunks])
    return (codes[..., None] == np.arange(4, dtype=np.uint8)).astype(np.float32)


class _TorchDenseEncoder(DenseEncoder):
    def __init__(self, model: str, revision: str | None, rc_average: bool, device: str | None, batch_size: int) -> None:
        self._torch = require_torch()
        self.model_id = model
        self.revision = revision
        self.rc_average = rc_average
        self.device = resolve_device(self._torch, device)
        if batch_size < 1:
            raise ValueError("batch_size must be positive")
        self.batch_size = batch_size
        self._dim = 0
        self._load()
        self._check_geometry()

    @property
    def dim(self) -> int:
        return self._dim

    def options(self) -> dict[str, Any]:
        return {"model": self.model_id, "revision": self.revision}

    def _load(self) -> None:
        raise NotImplementedError

    def _forward(self, chunks: list[str]):
        """Return a ``(batch, n_bins, dim)`` tensor."""
        raise NotImplementedError

    def _embed_chunks(self, chunks: list[str]) -> np.ndarray:
        out = np.empty((len(chunks), self.n_bins, self._dim), dtype=np.float32)
        for lo in range(0, len(chunks), self.batch_size):
            with self._torch.inference_mode():
                out[lo : lo + self.batch_size] = self._forward(chunks[lo : lo + self.batch_size]).float().cpu().numpy()
        return out


class EnformerEncoder(_TorchDenseEncoder):
    """Enformer trunk: 196,608 bp input, 896 bins of 128 bp over the central 114,688 bp.

    Written for the official weights (``EleutherAI/enformer-official-rough``) or a local copy of them.
    """

    input_length = 196_608
    core_length = 114_688
    bin_size = 128

    def __init__(self, model: str, revision: str | None, rc_average: bool = False, device: str | None = None,
                 batch_size: int = 1) -> None:
        super().__init__(model, revision, rc_average, device, batch_size)

    def _load(self) -> None:
        try:
            from enformer_pytorch import Enformer
            from enformer_pytorch.modeling_enformer import Attention
        except ImportError as exc:  # pragma: no cover - optional dependency
            raise ImportError("the enformer encoder needs `pip install enformer-pytorch`") from exc
        model = Enformer.from_pretrained(self.model_id, revision=self.revision)
        # The published weights were ported from TensorFlow and need its positional gamma basis. The
        # library enables it only when the checkpoint is addressed by its Hub name; set it explicitly
        # so that a local copy of the same weights computes the same function.
        for module in model.modules():
            if isinstance(module, Attention):
                module.use_tf_gamma = True
        self._model = model.to(self.device).eval()
        self._dim = int(self._model.config.dim) * 2

    def _forward(self, chunks: list[str]):
        torch = self._torch
        indices = torch.from_numpy(np.stack([encode_bases(c) for c in chunks]).astype(np.int64)).to(self.device)
        return self._model(indices, return_only_embeddings=True)


class BorzoiEncoder(_TorchDenseEncoder):
    """Borzoi trunk: 524,288 bp input, 6,144 bins of 32 bp over the central 196,608 bp."""

    input_length = 524_288
    core_length = 196_608
    bin_size = 32

    def __init__(self, model: str, revision: str | None, rc_average: bool = False, device: str | None = None,
                 batch_size: int = 1) -> None:
        super().__init__(model, revision, rc_average, device, batch_size)

    def _load(self) -> None:
        try:
            from borzoi_pytorch import Borzoi
            from borzoi_pytorch.config_borzoi import BorzoiConfig
        except ImportError as exc:  # pragma: no cover - optional dependency
            raise ImportError("the borzoi encoder needs `pip install borzoi-pytorch`") from exc
        # Built directly rather than through `from_pretrained`, whose lazy
        # (meta-device) initialisation the model's constructor does not support.
        config = BorzoiConfig.from_pretrained(self.model_id, revision=self.revision)
        model = Borzoi(config)
        state = load_checkpoint_state(self._torch, self.model_id, self.revision)
        model.load_state_dict(state, strict=True)
        self._model = model.to(self.device).eval()
        self._dim = int(config.dim)
        if int(config.bins_to_return) * self.bin_size != self.core_length:
            raise RuntimeError(f"{self.model_id}: unexpected Borzoi output geometry")

    def _forward(self, chunks: list[str]):
        x = self._torch.from_numpy(_one_hot(chunks)).to(self.device).permute(0, 2, 1)
        return self._model.get_embs_after_crop(x).permute(0, 2, 1)


class AlphaGenomeEncoder(DenseEncoder):
    """AlphaGenome trunk embeddings at 128 bp resolution (JAX; needs a large GPU).

    The model accepts power-of-two inputs up to 1,048,576 bp. The central half
    of each chunk is used, so every bin has at least ``input_length / 4`` bp of
    context on both sides. Weights are distributed under non-commercial terms.
    """

    bin_size = 128

    def __init__(self, model: str = "all_folds", organism: str = "human", input_length: int = 131_072,
                 rc_average: bool = False, device: str | None = None, checkpoint_path: str | None = None,
                 checkpoint_id: str | None = None) -> None:
        if device not in (None, "cuda", "cuda:0"):
            raise ValueError("AlphaGenome runs on the accelerator JAX selects; choose a GPU with CUDA_VISIBLE_DEVICES")
        try:
            import jax
            from alphagenome_research.model import dna_model
        except ImportError as exc:  # pragma: no cover - optional dependency
            raise ImportError(
                "the alphagenome encoder needs JAX and the `alphagenome_research` package "
                f"(pip install git+https://github.com/google-deepmind/alphagenome_research.git): {exc}"
            ) from exc
        if input_length < 16_384 or input_length > 1_048_576 or input_length & (input_length - 1):
            raise ValueError("input_length must be a power of two between 16,384 and 1,048,576")
        if organism not in ("human", "mouse"):
            raise ValueError("organism must be 'human' or 'mouse'")
        self.model_id = model
        self.organism = organism
        self.rc_average = rc_average
        self.input_length = input_length
        self.core_length = input_length // 2
        self._check_geometry()
        self._jax = jax
        # ``checkpoint_path`` is a local Orbax checkpoint directory; without it the weights come from the Hub.
        # Path and identifier are saved with a detector (``local_checkpoint``).
        self.checkpoint_path = self.checkpoint_id = None
        if checkpoint_path:
            self.checkpoint_path, self.checkpoint_id = local_checkpoint(
                checkpoint_path, checkpoint_id, "BRIDGE_ALPHAGENOME_CHECKPOINT"
            )
        elif checkpoint_id:
            raise ValueError("this detector was trained on a local AlphaGenome checkpoint; its path is missing")
        self._model = (
            dna_model.create(self.checkpoint_path) if self.checkpoint_path else dna_model.create_from_huggingface(model)
        )
        if self._model._trunk_apply_fn is None:
            raise RuntimeError("this AlphaGenome build does not expose trunk embeddings")
        self._trunk = jax.jit(self._model._trunk_apply_fn)
        self._organism_index = np.full((1,), 0 if organism == "human" else 1, dtype=np.int32)
        self._dim = 3072

    @property
    def dim(self) -> int:
        return self._dim

    def options(self) -> dict[str, Any]:
        local = {}
        if self.checkpoint_path:
            local = {"checkpoint_path": self.checkpoint_path, "checkpoint_id": self.checkpoint_id}
        return {"model": self.model_id, "organism": self.organism, "input_length": self.input_length, **local}

    def _embed_chunks(self, chunks: list[str]) -> np.ndarray:
        first = self.flank // self.bin_size
        out = np.empty((len(chunks), self.n_bins, self._dim), dtype=np.float32)
        for row, chunk in enumerate(chunks):
            embeddings = self._trunk(
                self._model._params, self._model._state, _one_hot([chunk]), self._organism_index
            )
            bins = np.asarray(embeddings.embeddings_128bp[0], dtype=np.float32)
            out[row] = bins[first : first + self.n_bins]
        return out
