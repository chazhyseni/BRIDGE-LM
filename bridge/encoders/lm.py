"""Window encoders backed by pre-trained genomic language models.

All checkpoints are loaded at a pinned Hub revision: several ship Python code
that is executed at load time (``trust_remote_code``), so the revision is part
of what is being trusted.
"""

from __future__ import annotations

import contextlib
import io
import sys
import threading
from pathlib import Path
from typing import Any
from unittest import mock

import numpy as np

from ..sequence import encode_bases
from .base import WindowEncoder, batches_by_budget, batches_by_equal_length, local_checkpoint

_IMPORT_LOCK = threading.Lock()


def require_torch():
    """Import PyTorch and Transformers or explain how to install them."""
    try:
        import torch
        import transformers  # noqa: F401
    except ImportError as exc:  # pragma: no cover - exercised without the extra
        raise ImportError(
            "this encoder needs PyTorch and Transformers: pip install 'bridge-lm[models]'"
        ) from exc
    return torch


def resolve_device(torch, device: str | None) -> str:
    return device or ("cuda" if torch.cuda.is_available() else "cpu")


class TokenLMEncoder(WindowEncoder):
    """Pooled hidden states of a token-level language model: by default the mean of the final layer.

    Subclasses provide tokenisation and the forward pass. Models without a
    usable attention mask set ``pads = False`` and are then batched only with
    sequences of identical token length, so no padding ever reaches them.
    ``pooling="last"`` takes the state of the last token instead of the mean
    over tokens; a subclass that can stop at an earlier layer accepts
    ``layer``. ``flank`` bases on each side of a window are read with it
    (:attr:`WindowEncoder.flank`). ``adapter`` names a file of low-rank weight updates from
    fine-tuning (:mod:`bridge.encoders.adapter`), merged into the model when
    it is loaded.
    """

    #: Whether the model accepts padded batches with an attention mask.
    pads = True
    #: Upper bound on tokens per sequence, or ``None``.
    max_tokens: int | None = None

    def __init__(self, model: str, revision: str | None, rc_average: bool = True, device: str | None = None,
                 max_batch_tokens: int = 16384, layer: int | None = None, pooling: str = "mean",
                 adapter: str | None = None, adapter_sha256: str | None = None, flank: int = 0) -> None:
        if isinstance(flank, bool) or not isinstance(flank, int) or flank < 0:
            raise ValueError("flank must be a number of bases, zero or more")
        self.flank = flank
        if pooling not in ("mean", "last"):
            raise ValueError("pooling must be 'mean' or 'last'")
        if layer is not None and (isinstance(layer, bool) or not isinstance(layer, int) or layer < 1):
            raise ValueError("layer must be a positive number of layers")
        self.layer, self.pooling = layer, pooling
        self._torch = require_torch()
        self.model_id = model
        self.revision = None if Path(model).is_dir() else revision
        self.rc_average = rc_average
        self.device = resolve_device(self._torch, device)
        if max_batch_tokens < 1:
            raise ValueError("max_batch_tokens must be positive")
        self.max_batch_tokens = max_batch_tokens
        self._dim = 0
        self._pad_id = 0
        self.adapter: dict[str, str] = {}
        self._load()
        if adapter is not None:
            from .adapter import attach

            attach(self, adapter, adapter_sha256)

    @property
    def dim(self) -> int:
        return self._dim

    def options(self) -> dict[str, Any]:
        options: dict[str, Any] = {"model": self.model_id, "revision": self.revision}
        if self.layer is not None:
            options["layer"] = self.layer
        if self.pooling != "mean":
            options["pooling"] = self.pooling
        if self.flank:
            options["flank"] = self.flank
        return {**options, **self.adapter}

    def _load(self) -> None:
        raise NotImplementedError

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        raise NotImplementedError

    def _hidden(self, ids, mask):
        """Return final-layer hidden states ``(batch, tokens, dim)``."""
        raise NotImplementedError

    def _pool_weights(self, ids, mask):
        """Positions contributing to the mean (default: every non-padding token)."""
        return mask

    def _finalize(self, pooled):
        return pooled

    def _embed(self, sequences: list[str]) -> np.ndarray:
        torch = self._torch
        token_ids = self._tokenize(sequences)
        lengths = [len(ids) for ids in token_ids]
        if self.max_tokens is not None and max(lengths) > self.max_tokens:
            worst = int(np.argmax(lengths))
            raise ValueError(
                f"a {len(sequences[worst])} bp sequence becomes {lengths[worst]} tokens, above the "
                f"{self.name} limit of {self.max_tokens}; use shorter windows"
            )
        grouper = batches_by_budget if self.pads else batches_by_equal_length
        out = np.empty((len(sequences), self._dim), dtype=np.float32)
        for batch in grouper(lengths, self.max_batch_tokens):
            width = max(lengths[i] for i in batch)
            ids = np.full((len(batch), width), self._pad_id, dtype=np.int64)
            mask = np.zeros((len(batch), width), dtype=np.int64)
            for row, i in enumerate(batch):
                ids[row, : lengths[i]] = token_ids[i]
                mask[row, : lengths[i]] = 1
            with torch.inference_mode():
                pooled = self._pooled(torch.from_numpy(ids).to(self.device), torch.from_numpy(mask).to(self.device))
            out[batch] = pooled.cpu().numpy()
        return out

    def _pooled(self, ids, mask):
        """One vector per row of token ids; differentiable, so that fine-tuning trains what scanning runs."""
        hidden = self._hidden(ids, mask).float()
        if self.pooling == "last":
            pooled = hidden[self._torch.arange(len(ids), device=hidden.device), mask.sum(dim=1) - 1]
        else:
            weights = self._pool_weights(ids, mask).unsqueeze(-1).to(hidden.dtype)
            pooled = (hidden * weights).sum(dim=1) / weights.sum(dim=1).clamp(min=1)
        return self._finalize(pooled)


class NucleotideTransformerV2Encoder(TokenLMEncoder):
    """Nucleotide Transformer v2 (multi-species, 6-mer tokens, up to 12 kb)."""

    def _load(self) -> None:
        from transformers import AutoModelForMaskedLM, AutoTokenizer

        self._tokenizer = AutoTokenizer.from_pretrained(self.model_id, revision=self.revision, trust_remote_code=True)
        self._model, info = AutoModelForMaskedLM.from_pretrained(
            self.model_id, revision=self.revision, trust_remote_code=True, output_loading_info=True
        )
        if info["missing_keys"]:
            raise RuntimeError(f"{self.model_id}: checkpoint is missing weights {info['missing_keys'][:5]}")
        self._model.to(self.device).eval()
        self._dim = int(self._model.config.hidden_size)
        self._pad_id = int(self._tokenizer.pad_token_id)
        self.max_tokens = int(self._tokenizer.model_max_length)

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        return self._tokenizer(sequences)["input_ids"]

    def _hidden(self, ids, mask):
        out = self._model(ids, attention_mask=mask, encoder_attention_mask=mask, output_hidden_states=True)
        return out.hidden_states[-1]


class GeneratorEncoder(TokenLMEncoder):
    """GENERator-v2 (causal decoder over 6-mer tokens, eukaryotic pre-training).

    Following the authors' recipe the sequence is trimmed on the left to a
    multiple of six and wrapped in ``<s>`` separators; at most five leading
    bases are therefore not seen by the model. With ``layer`` only that many
    of the decoder's layers are kept and run, and their output is taken
    as it is, without the normalisation that follows the last layer. In a causal model only the last token has
    read the whole window, which is what ``pooling="last"`` uses.
    """

    def _load(self) -> None:
        from transformers import AutoModelForCausalLM, AutoTokenizer

        self._tokenizer = AutoTokenizer.from_pretrained(self.model_id, revision=self.revision, trust_remote_code=True)
        # The checkpoint's loader prints a notice about its bundled tokenizer helper, which is not used here.
        with contextlib.redirect_stdout(io.StringIO()):
            self._model, info = AutoModelForCausalLM.from_pretrained(
                self.model_id, revision=self.revision, trust_remote_code=True, output_loading_info=True
            )
        if info["missing_keys"]:
            raise RuntimeError(f"{self.model_id}: checkpoint is missing weights {info['missing_keys'][:5]}")
        if self.layer is not None:
            layers = self._model.base_model.layers
            if self.layer > len(layers):
                raise ValueError(f"{self.model_id} has {len(layers)} layers; layer={self.layer} asks for more")
            if self.layer < len(layers):
                self._model.base_model.layers = layers[: self.layer]
                # the final normalisation belongs to the last layer of the full model, not to this one
                self._model.base_model.norm = self._torch.nn.Identity()
        self._model.to(self.device).eval()
        self._dim = int(self._model.config.hidden_size)
        self._pad_id = int(self._tokenizer.pad_token_id)
        self.max_tokens = int(self._model.config.max_position_embeddings)

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        wrapped = ["<s>" + seq[len(seq) % 6 :] + "<s>" for seq in sequences]
        return self._tokenizer(wrapped, add_special_tokens=False)["input_ids"]

    def _hidden(self, ids, mask):
        # The decoder without its language-model head; its output is the state after the last layer kept.
        return self._model.base_model(input_ids=ids, attention_mask=mask).last_hidden_state


class MutBERTEncoder(TokenLMEncoder):
    """MutBERT (single-nucleotide tokens, up to 510 bp; the model consumes per-token probability vectors)."""

    pads = False

    def _load(self) -> None:
        from transformers import AutoModel, AutoTokenizer

        self._tokenizer = AutoTokenizer.from_pretrained(self.model_id, revision=self.revision)
        self._model, info = AutoModel.from_pretrained(
            self.model_id, revision=self.revision, trust_remote_code=True, output_loading_info=True
        )
        if info["missing_keys"]:
            raise RuntimeError(f"{self.model_id}: checkpoint is missing weights {info['missing_keys'][:5]}")
        self._model.to(self.device).eval()
        self._dim = int(self._model.config.hidden_size)
        self._vocab = len(self._tokenizer)
        self.max_tokens = int(self._model.config.max_position_embeddings)

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        return self._tokenizer(sequences)["input_ids"]

    def _hidden(self, ids, mask):
        one_hot = self._torch.nn.functional.one_hot(ids, num_classes=self._vocab).float()
        return self._model(one_hot).last_hidden_state


class HyenaDNAEncoder(TokenLMEncoder):
    """HyenaDNA (causal, single-nucleotide tokens, no attention mask)."""

    pads = False
    _SEP = 1  # "[SEP]"; bases are A=7, C=8, G=9, T=10, N=11 in the HyenaDNA vocabulary.

    def __init__(self, model: str, revision: str | None, rc_average: bool = True, device: str | None = None,
                 max_batch_tokens: int = 65536) -> None:
        super().__init__(model, revision, rc_average, device, max_batch_tokens)

    def _load(self) -> None:
        from transformers import AutoModel

        self._model, info = AutoModel.from_pretrained(
            self.model_id, revision=self.revision, trust_remote_code=True, output_loading_info=True
        )
        if info["missing_keys"]:
            raise RuntimeError(f"{self.model_id}: checkpoint is missing weights {info['missing_keys'][:5]}")
        self._model.to(self.device).eval()
        self._dim = int(self._model.config.d_model)
        self.max_length = int(self._model.config.max_seq_len) - 2

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        return [(encode_bases(seq).astype(np.int64) + 7).tolist() + [self._SEP] for seq in sequences]

    def _hidden(self, ids, mask):
        return self._model(ids, return_dict=True).last_hidden_state

    def _pool_weights(self, ids, mask):
        return (ids != self._SEP).to(mask.dtype)


class DNABERT2Encoder(TokenLMEncoder):
    """DNABERT-2 (bidirectional, BPE tokens)."""

    #: DNABERT-2 was pre-trained on inputs of at most 512 BPE tokens.
    max_tokens = 512

    def _load(self) -> None:
        from transformers import AutoTokenizer

        self._tokenizer = AutoTokenizer.from_pretrained(self.model_id, revision=self.revision)
        self._pad_id = int(self._tokenizer.pad_token_id)
        self._model = self._build_model().to(self.device).eval()
        self._dim = int(self._model.config.hidden_size)

    def _build_model(self):
        """Instantiate the checkpoint's ``BertModel`` and load its weights strictly.

        ``AutoModel.from_pretrained`` is avoided on purpose: the checkpoint
        builds its ALiBi bias in ``__init__``, which fails under the lazy
        (meta-device) initialisation of current Transformers releases.
        """
        from transformers import AutoConfig
        from transformers import dynamic_module_utils as dmu

        original = dmu.get_imports

        def without_triton(filename):
            return [name for name in original(filename) if name != "triton"]

        # The checkpoint optionally imports a flash-attention kernel written
        # for an old Triton release; with a current Triton it fails to import
        # or to run. Hiding Triton while the checkpoint code is imported makes
        # the checkpoint select its own plain-PyTorch attention, which computes
        # the same function.
        with _IMPORT_LOCK:  # the import system is process-global state
            hidden = {name: sys.modules.pop(name) for name in list(sys.modules) if name.split(".")[0] == "triton"}
            sys.modules["triton"] = None  # makes `import triton` raise ImportError
            try:
                with mock.patch.object(dmu, "get_imports", without_triton):
                    config = AutoConfig.from_pretrained(self.model_id, revision=self.revision, trust_remote_code=True)
                    if getattr(config, "pad_token_id", None) is None:
                        config.pad_token_id = self._pad_id
                    model_cls = dmu.get_class_from_dynamic_module(
                        config.auto_map["AutoModel"], self.model_id, revision=self.revision
                    )
            finally:
                del sys.modules["triton"]
                sys.modules.update(hidden)
        if getattr(sys.modules[model_cls.__module__], "flash_attn_qkvpacked_func", None) is not None:
            raise RuntimeError("DNABERT-2 loaded its Triton attention kernel, which this package does not support")
        model = model_cls(config, add_pooling_layer=False)
        state = load_checkpoint_state(self._torch, self.model_id, self.revision)
        if any(key.startswith("bert.") for key in state):
            state = {key[len("bert.") :]: value for key, value in state.items() if key.startswith("bert.")}
        state = {key: value for key, value in state.items() if not key.startswith("pooler.")}
        model.load_state_dict(state, strict=True)
        return model

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        return self._tokenizer(sequences)["input_ids"]

    def _hidden(self, ids, mask):
        return self._model(ids, attention_mask=mask)[0]


class CaduceusEncoder(TokenLMEncoder):
    """Caduceus (bidirectional Mamba, single-nucleotide tokens; requires ``mamba-ssm`` and CUDA).

    Caduceus-PS is reverse-complement equivariant: its hidden state has twice
    the nominal width, and reverse-complementing the input flips the state
    along the sequence and channel axes. Folding the two channel halves makes
    the pooled embedding exactly strand-invariant, so no second forward pass is
    needed (``rc_average`` is forced off for PS checkpoints).
    """

    pads = False

    def _load(self) -> None:
        from transformers import AutoModelForMaskedLM, AutoTokenizer

        self._tokenizer = AutoTokenizer.from_pretrained(self.model_id, revision=self.revision, trust_remote_code=True)
        self._model, info = AutoModelForMaskedLM.from_pretrained(
            self.model_id, revision=self.revision, trust_remote_code=True, output_loading_info=True
        )
        if info["missing_keys"]:
            raise RuntimeError(f"{self.model_id}: checkpoint is missing weights {info['missing_keys'][:5]}")
        self._model.to(self.device).eval()
        config = self._model.config
        self._equivariant = bool(getattr(config, "rcps", False))
        self._dim = int(config.d_model)
        if self._equivariant:
            self.rc_average = False
            self.strand_invariant = True
        self._special = sorted(set(self._tokenizer.all_special_ids))

    def _tokenize(self, sequences: list[str]) -> list[list[int]]:
        return self._tokenizer(sequences)["input_ids"]

    def _hidden(self, ids, mask):
        return self._model(input_ids=ids, output_hidden_states=True).hidden_states[-1]

    def _pool_weights(self, ids, mask):
        keep = mask.clone()
        for token in self._special:
            keep = keep * (ids != token).to(mask.dtype)
        return keep

    def _finalize(self, pooled):
        if not self._equivariant:
            return pooled
        d = self._dim
        return 0.5 * (pooled[:, :d] + pooled[:, d:].flip(-1))


class Evo2Encoder(WindowEncoder):
    """Evo 2 intermediate-layer embeddings (causal, single-nucleotide; requires the ``evo2`` package and CUDA)."""

    def __init__(self, model: str, layer: str, rc_average: bool = True, device: str | None = None,
                 max_batch_tokens: int = 32768, local_path: str | None = None,
                 checkpoint_id: str | None = None) -> None:
        self._torch = require_torch()
        if device not in (None, "cuda", "cuda:0"):
            raise ValueError("Evo 2 always runs on the first visible GPU; select one with CUDA_VISIBLE_DEVICES")
        if not self._torch.cuda.is_available():
            raise RuntimeError("Evo 2 requires a CUDA GPU")
        try:
            from evo2 import Evo2
        except ImportError as exc:  # pragma: no cover - optional dependency
            raise ImportError(f"the evo2 encoder needs a working `evo2` installation ({exc})") from exc
        self.model_id = model
        self.layer = layer
        self.rc_average = rc_average
        self.max_batch_tokens = max_batch_tokens
        # ``local_path`` is a checkpoint file (.pt) for the architecture named by ``model``; without it the
        # package downloads the weights. Path and identifier are saved with a detector (``local_checkpoint``).
        self.local_path = self.checkpoint_id = None
        if local_path:
            self.local_path, self.checkpoint_id = local_checkpoint(local_path, checkpoint_id, "BRIDGE_EVO2_CHECKPOINT")
        elif checkpoint_id:
            raise ValueError("this detector was trained on a local Evo 2 checkpoint; its path is missing")
        self._evo = Evo2(model, local_path=self.local_path) if self.local_path else Evo2(model)
        probe = self._run(["ACGTACGTACGTACGT"])
        self._dim = int(probe.shape[1])

    @property
    def dim(self) -> int:
        return self._dim

    def options(self) -> dict[str, Any]:
        local = {"local_path": self.local_path, "checkpoint_id": self.checkpoint_id} if self.local_path else {}
        return {"model": self.model_id, "layer": self.layer, **local}

    def _run(self, sequences: list[str]) -> np.ndarray:
        torch = self._torch
        ids = torch.tensor([self._evo.tokenizer.tokenize(seq) for seq in sequences], dtype=torch.int, device="cuda:0")
        _, embeddings = self._evo(ids, return_embeddings=True, layer_names=[self.layer])
        return embeddings[self.layer].float().mean(dim=1).cpu().numpy()

    def _embed(self, sequences: list[str]) -> np.ndarray:
        out = np.empty((len(sequences), self._dim), dtype=np.float32)
        for batch in batches_by_equal_length([len(s) for s in sequences], self.max_batch_tokens):
            out[batch] = self._run([sequences[i] for i in batch])
        return out


def load_checkpoint_state(torch, model: str, revision: str | None,
                          filenames=("model.safetensors", "pytorch_model.bin")):
    """Load a checkpoint state dict from a local directory or the Hub (never unpickling code)."""
    root = Path(model)
    for filename in filenames:
        if root.is_dir():
            path = root / filename
            if not path.exists():
                continue
        else:
            from huggingface_hub import hf_hub_download
            from huggingface_hub.utils import EntryNotFoundError

            try:
                path = Path(hf_hub_download(model, filename, revision=revision))
            except EntryNotFoundError:
                continue
        if filename.endswith(".safetensors"):
            from safetensors.torch import load_file

            return load_file(str(path))
        if tuple(int(part) for part in torch.__version__.split("+")[0].split(".")[:2]) < (2, 6):
            raise RuntimeError("loading a .bin checkpoint safely needs PyTorch 2.6 or later (CVE-2025-32434)")
        return torch.load(path, map_location="cpu", weights_only=True)
    raise FileNotFoundError(f"no model weights found for {model}")
