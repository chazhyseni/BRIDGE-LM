"""Registry of supported encoders.

Each entry pins a checkpoint revision and records what the encoder needs and
under which licence its weights are distributed. ``build_encoder`` is the
single construction path, used both by the command line and when a saved probe
re-creates the encoder it was trained with.
"""

from __future__ import annotations

import inspect
from dataclasses import dataclass
from typing import Any, Callable

from .base import Encoder


@dataclass(frozen=True)
class EncoderInfo:
    """Static description of a registered encoder."""

    name: str
    mode: str  # "window" or "dense"
    summary: str
    license: str
    requires: str
    gpu_required: bool
    factory: Callable[..., Encoder]


def _strand_invariant(rc_average: bool) -> None:
    if rc_average:
        raise ValueError("k-mer encoders count canonical k-mers and are strand-invariant; rc_average does not apply")


def _kmer(device: str | None = None, rc_average: bool = False, k: int = 6) -> Encoder:
    from .kmer import KmerEncoder

    _strand_invariant(rc_average)
    return KmerEncoder(k=k)


def _kmer_bins(device: str | None = None, rc_average: bool = False, k: int = 6, bin_size: int = 128,
               context: int = 64, core_length: int = 32768) -> Encoder:
    from .kmer import KmerBinEncoder

    _strand_invariant(rc_average)
    return KmerBinEncoder(k=k, bin_size=bin_size, context=context, core_length=core_length)


def _lm(class_name: str, model: str, revision: str, module: str = "lm",
        **defaults: Any) -> Callable[..., Encoder]:
    def factory(device: str | None = None, rc_average: bool = True, model: str = model,
                revision: str | None = revision, adapter: str | None = None,
                adapter_sha256: str | None = None, flank: int = 0) -> Encoder:
        from importlib import import_module

        cls = getattr(import_module(f".{module}", __package__), class_name)
        tuned = {"adapter": adapter, "adapter_sha256": adapter_sha256} if adapter is not None else {}
        if tuned and not cls.pads:
            raise ValueError(f"{class_name} cannot carry a fine-tuning adapter")
        if flank:
            if not cls.pads:
                raise ValueError(f"{class_name} cannot read flanks")
            tuned["flank"] = flank
        return cls(model=model, revision=revision, rc_average=rc_average, device=device, **defaults, **tuned)

    return factory


def _generator(model: str, revision: str) -> Callable[..., Encoder]:
    def factory(device: str | None = None, rc_average: bool = True, model: str = model,
                revision: str | None = revision, layer: int | None = None, pooling: str = "mean",
                adapter: str | None = None, adapter_sha256: str | None = None, flank: int = 0) -> Encoder:
        from .lm import GeneratorEncoder

        return GeneratorEncoder(model=model, revision=revision, rc_average=rc_average, device=device, layer=layer,
                                pooling=pooling, adapter=adapter, adapter_sha256=adapter_sha256, flank=flank)

    return factory


def _dense(class_name: str, model: str, revision: str) -> Callable[..., Encoder]:
    def factory(device: str | None = None, rc_average: bool = False, model: str = model,
                revision: str | None = revision) -> Encoder:
        from . import dense

        return getattr(dense, class_name)(model=model, revision=revision, rc_average=rc_average, device=device)

    return factory


def _evo2(model: str, layer: str) -> Callable[..., Encoder]:
    def factory(device: str | None = None, rc_average: bool = True, model: str = model,
                layer: str = layer, local_path: str | None = None, checkpoint_id: str | None = None) -> Encoder:
        from .lm import Evo2Encoder

        return Evo2Encoder(model=model, layer=layer, rc_average=rc_average, device=device, local_path=local_path,
                           checkpoint_id=checkpoint_id)

    return factory


def _alphagenome(device: str | None = None, rc_average: bool = False, model: str = "all_folds",
                 organism: str = "human", input_length: int = 131_072, checkpoint_path: str | None = None,
                 checkpoint_id: str | None = None) -> Encoder:
    from .dense import AlphaGenomeEncoder

    return AlphaGenomeEncoder(model=model, organism=organism, input_length=input_length, rc_average=rc_average,
                              device=device, checkpoint_path=checkpoint_path, checkpoint_id=checkpoint_id)


_TORCH = "bridge-lm[models]"
_ENTRIES = [
    EncoderInfo("kmer", "window", "Canonical k-mer frequency spectrum (composition baseline)", "MIT (no weights)",
                "none", False, _kmer),
    EncoderInfo("kmer-bins", "dense", "Per-bin canonical k-mer spectrum (composition baseline for dense encoders)",
                "MIT (no weights)", "none", False, _kmer_bins),
    EncoderInfo("nt-v2-100m", "window", "Nucleotide Transformer v2 100M multi-species; 6-mer tokens, up to 12 kb",
                "CC BY-NC-SA 4.0", _TORCH, False,
                _lm("NucleotideTransformerV2Encoder", "InstaDeepAI/nucleotide-transformer-v2-100m-multi-species",
                    "f34324c6fde36a4f635f0f1f06cac5d25acd6798")),
    EncoderInfo("nt-v2-250m", "window", "Nucleotide Transformer v2 250M multi-species; 6-mer tokens, up to 12 kb",
                "CC BY-NC-SA 4.0", _TORCH, False,
                _lm("NucleotideTransformerV2Encoder", "InstaDeepAI/nucleotide-transformer-v2-250m-multi-species",
                    "c0f0359229f36ff6bc3a021247eefe0a9c344bd1")),
    EncoderInfo("nt-v2-500m", "window", "Nucleotide Transformer v2 500M multi-species; 6-mer tokens, up to 12 kb",
                "CC BY-NC-SA 4.0", _TORCH, False,
                _lm("NucleotideTransformerV2Encoder", "InstaDeepAI/nucleotide-transformer-v2-500m-multi-species",
                    "06615c1660c892fc199840c18123f8385b3542a8")),
    EncoderInfo("generator-v2-1.2b", "window", "GENERator-v2 eukaryote 1.2B; causal decoder over 6-mer tokens", "MIT",
                _TORCH, False,
                _generator("GenerTeam/GENERator-v2-eukaryote-1.2b-base", "c41b0018da9ee13b9e96ee54647de8da381ccd72")),
    EncoderInfo("generator-v2-3b", "window", "GENERator-v2 eukaryote 3B; causal decoder over 6-mer tokens", "MIT",
                _TORCH, False,
                _generator("GenerTeam/GENERator-v2-eukaryote-3b-base", "7dc01bccce5b65e15141170538afdc2ff09d8dde")),
    EncoderInfo("mutbert", "window", "MutBERT 86M; single-nucleotide tokens, human pan-genome pre-training", "MIT",
                _TORCH, False, _lm("MutBERTEncoder", "JadenLong/MutBERT", "b68d8d6c9ccd8167639b25fb979cbd39a5c5c60c")),
    EncoderInfo("dnabert2", "window", "DNABERT-2 117M; BPE tokens, up to 512 tokens", "Apache-2.0", _TORCH, False,
                _lm("DNABERT2Encoder", "zhihan1996/DNABERT-2-117M", "d064dece8a8b41d9fb8729fbe3435278786931f1")),
    EncoderInfo("omni-dna-1b", "window", "Omni-DNA 1B; causal OLMo decoder, BPE tokens, up to 250 tokens", "MIT",
                f"{_TORCH}, ai2-olmo, datasets", False,
                _lm("OmniDNAEncoder", "zehui127/Omni-DNA-1B", "0ea9d54e356b4e7354dc40e2d980e9ebcb2ccfd5",
                    module="lm_more")),
    EncoderInfo("lucaone", "window", "LucaOne; single-nucleotide gene tokens, up to 4096 tokens", "MIT",
                _TORCH, False,
                _lm("LucaOneEncoder", "LucaGroup/LucaOne-default-step36M", "f0d2807eb097a1507b911022d979b502cd62b74c",
                    module="lm_more")),
    EncoderInfo("gena-lm-large-t2t", "window", "GENA-LM BERT-large T2T; BPE tokens, up to 512 tokens",
                "unspecified (code MIT)", _TORCH, False,
                _lm("GenaLMEncoder", "AIRI-Institute/gena-lm-bert-large-t2t",
                    "f997a8a7c1ba5feb6d11de46354a41c51ffe9660", module="lm_more")),
    EncoderInfo("hyenadna-tiny-1k", "window", "HyenaDNA tiny; single-nucleotide tokens, up to 1 kb", "BSD-3-Clause",
                _TORCH, False, _lm("HyenaDNAEncoder", "LongSafari/hyenadna-tiny-1k-seqlen-hf",
                                   "e8c1effa8673814e257e627d2e1eda9ea5a373f6")),
    EncoderInfo("hyenadna-small-32k", "window", "HyenaDNA small; single-nucleotide tokens, up to 32 kb",
                "BSD-3-Clause", _TORCH, False, _lm("HyenaDNAEncoder", "LongSafari/hyenadna-small-32k-seqlen-hf",
                                                   "8fe770c78eb13fe33bf81501612faeddf4d6f331")),
    EncoderInfo("hyenadna-medium-160k", "window", "HyenaDNA medium; single-nucleotide tokens, up to 160 kb",
                "BSD-3-Clause", _TORCH, False, _lm("HyenaDNAEncoder", "LongSafari/hyenadna-medium-160k-seqlen-hf",
                                                   "7ebf71773d22c0ede2cc55cb2be15ee8c289e1ce")),
    EncoderInfo("hyenadna-medium-450k", "window", "HyenaDNA medium; single-nucleotide tokens, up to 450 kb",
                "BSD-3-Clause", _TORCH, False, _lm("HyenaDNAEncoder", "LongSafari/hyenadna-medium-450k-seqlen-hf",
                                                   "42dedd4d374eac0fb8168549e546a3472fbd27ae")),
    EncoderInfo("hyenadna-large-1m", "window", "HyenaDNA large; single-nucleotide tokens, up to 1 Mb", "BSD-3-Clause",
                _TORCH, False, _lm("HyenaDNAEncoder", "LongSafari/hyenadna-large-1m-seqlen-hf",
                                   "0a629abf9c7f85b4ec9aa6a1aefa3adcf1907446")),
    EncoderInfo("caduceus-ps-131k", "window", "Caduceus-PS; reverse-complement-equivariant bidirectional Mamba",
                "Apache-2.0", f"{_TORCH}, mamba-ssm", True,
                _lm("CaduceusEncoder", "kuleshov-group/caduceus-ps_seqlen-131k_d_model-256_n_layer-16",
                    "d89eeb853136ea64da7feb3d0c8e909771b17ae6")),
    EncoderInfo("caduceus-ph-131k", "window", "Caduceus-Ph; bidirectional Mamba with post-hoc strand averaging",
                "Apache-2.0", f"{_TORCH}, mamba-ssm", True,
                _lm("CaduceusEncoder", "kuleshov-group/caduceus-ph_seqlen-131k_d_model-256_n_layer-16",
                    "b0477522ac5d044ad03578aa724ec8e4bdbd405b")),
    EncoderInfo("plantcaduceus-l32", "window", "PlantCaduceus-L32; reverse-complement-equivariant Mamba, up to 512 bp",
                "Apache-2.0", f"{_TORCH}, mamba-ssm", True,
                _lm("PlantCaduceusEncoder", "kuleshov-group/PlantCaduceus_l32",
                    "e624c13c3d35415348b854c87a218893b23564f7", module="lm_more")),
    EncoderInfo("evo2-7b", "window", "Evo 2 7B; single-nucleotide StripedHyena, intermediate-layer embeddings",
                "Apache-2.0", f"{_TORCH}, evo2", True, _evo2("evo2_7b", "blocks.28.mlp.l3")),
    EncoderInfo("enformer", "dense", "Enformer trunk; 196 kb context, 128 bp bins (human/mouse track supervision)",
                "CC BY 4.0", f"{_TORCH}, enformer-pytorch", False,
                _dense("EnformerEncoder", "EleutherAI/enformer-official-rough",
                       "affe5713ae9017460706a44108289b13c5fee16c")),
    EncoderInfo("borzoi", "dense", "Borzoi trunk; 524 kb context, 32 bp bins (human/mouse track supervision)",
                "CC BY 4.0", f"{_TORCH}, borzoi-pytorch", False,
                _dense("BorzoiEncoder", "johahi/borzoi-replicate-0", "521db103372769581b8d1d616e6a3b496da490c5")),
    EncoderInfo("alphagenome", "dense", "AlphaGenome trunk; up to 1 Mb context, 128 bp bins (human/mouse)",
                "AlphaGenome non-commercial terms", "jax, alphagenome_research", True, _alphagenome),
]
REGISTRY: dict[str, EncoderInfo] = {entry.name: entry for entry in _ENTRIES}


def _combined(name: str) -> EncoderInfo:
    """``WINDOW+DENSE``: a window encoder joined with the context read by a dense encoder."""
    names = name.split("+")
    parts = [REGISTRY.get(part) for part in names]
    if len(parts) != 2 or None in parts or [part.mode for part in parts] != ["window", "dense"]:
        raise ValueError(f"a combined encoder is WINDOW+DENSE, such as generator-v2-1.2b+borzoi; got {name!r}")
    window, dense = parts

    def factory(device: str | None = None, parts: Any = names) -> Encoder:
        from .combined import ContextEncoder

        built = [build_encoder(part, device=device) for part in parts]
        if len(built) != 2 or [part.name for part in built] != names:
            raise ValueError(f"the parts of {name} must be {names[0]} and {names[1]}")
        return ContextEncoder(*built)

    return EncoderInfo(name, "window", f"{window.name} on each window, joined with the mean of the {dense.name} bins "
                       "over it (genome scans only)", f"{window.license}; {dense.license}",
                       ", ".join(dict.fromkeys(f"{window.requires}, {dense.requires}".split(", "))),
                       window.gpu_required or dense.gpu_required, factory)


def encoder_info(name: str) -> EncoderInfo:
    if "+" in name:
        return _combined(name)
    try:
        return REGISTRY[name]
    except KeyError:
        raise ValueError(f"unknown encoder {name!r}; available: {', '.join(REGISTRY)}") from None


def build_encoder(spec: str | dict[str, Any], device: str | None = None) -> Encoder:
    """Build an encoder from a registry name or a saved :meth:`Encoder.spec`."""
    if isinstance(spec, str):
        spec = {"encoder": spec}
    options = {key: value for key, value in spec.items() if key != "encoder" and value is not None}
    info = encoder_info(str(spec.get("encoder")))
    accepted = [name for name in inspect.signature(info.factory).parameters if name != "device"]
    unknown = sorted(set(options) - set(accepted))
    if unknown:
        raise ValueError(f"encoder {info.name} has no option {unknown}; available: {', '.join(accepted)}")
    if not isinstance(options.get("rc_average", False), bool):
        raise ValueError("rc_average must be true or false")
    try:
        encoder = info.factory(device=device, **options)
    except TypeError as exc:
        raise ValueError(f"invalid option value for encoder {info.name}: {exc}") from exc
    encoder.name = info.name
    return encoder
