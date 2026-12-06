"""Frozen sequence encoders and their registry."""

from __future__ import annotations

import hashlib
import logging
import uuid
from pathlib import Path
from typing import Sequence

import numpy as np

from .base import DenseEncoder, Encoder, WindowEncoder
from .kmer import KmerBinEncoder, KmerEncoder
from .registry import REGISTRY, EncoderInfo, build_encoder, encoder_info

logger = logging.getLogger(__name__)

__all__ = [
    "REGISTRY",
    "DenseEncoder",
    "Encoder",
    "EncoderInfo",
    "KmerBinEncoder",
    "KmerEncoder",
    "WindowEncoder",
    "build_encoder",
    "embed_cached",
    "encoder_info",
]


def embed_cached(encoder: WindowEncoder, sequences: Sequence[str], cache_dir: str | Path | None = None) -> np.ndarray:
    """Embed windows, reusing an on-disk ``.npy`` cache when ``cache_dir`` is given.

    The cache key covers the encoder specification and the exact sequences;
    an encoder whose vectors depend on more than that is not cached.
    """
    if cache_dir is None or not encoder.cacheable:
        return encoder.embed(sequences)
    digest = hashlib.sha256(encoder.fingerprint().encode())
    for seq in sequences:
        digest.update(b"\n")
        digest.update(seq.encode("ascii"))
    path = Path(cache_dir) / f"{encoder.name}-{digest.hexdigest()[:32]}.npy"
    if path.exists():
        logger.info("loading cached embeddings %s", path)
        return np.load(path, allow_pickle=False)
    embeddings = encoder.embed(sequences)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.stem}.{uuid.uuid4().hex}.tmp.npy")  # unique per writer; replace is atomic
    np.save(tmp, embeddings, allow_pickle=False)
    tmp.replace(path)
    return embeddings
