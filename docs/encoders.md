# Encoders

This page helps you choose an encoder, install it and check its input limits, licence and execution evidence. Start with a `kmer` probe, then compare learned encoders on held-out data for your target and species. An encoder turns DNA into vectors; a detector learns to score those vectors ([methodology.md](methodology.md#representations)).

### What was scored

The linked region benchmark fits separate frozen-encoder probes on 500 bp windows using reference labels for promoters, accessible chromatin and enhancer candidates. Its panels contain 15 promoter species, 8 accessible-chromatin species and 6 enhancer-candidate species. Fine-tuned detectors, plant comparisons and genome-tile comparisons use the separate constructions linked below. The catalogue describes available encoders; the verification section records what ran, separately from biological accuracy and maximum-input capacity.

Named GPUs establish only where retained benchmark embeddings were produced or a job was submitted; they do not establish maximum-length capacity or minimum memory.

- [Choosing a mode and an encoder](#choosing-a-mode-and-an-encoder)
- [Compatibility and resources](#compatibility-and-resources)
- [Requirements](#requirements)
- [Encoder catalogue](#encoder-catalogue)
- [Options](#options)
- [Verification](#verification)
- [Which encoder for which genome](#which-encoder-for-which-genome)
- [References](#references)

## Choosing a mode and an encoder

Use the measured construction for the task you want to reproduce, and compare it with `kmer` on held-out labels before choosing for another species. The evidence covers the named panels rather than every member of a clade.

- **Fine-tuning:** the evaluated GENERator construction uses `layer=13`, `pooling=last` and a 500 bp flank. The frozen GENERator probe and the default encoder use different settings; see [detector fitting and evaluation scope](reference-detectors.md#training-data).
- **Frozen window encoders:** use the [region-benchmark configurations](encoder-benchmark.md#configurations-and-artifact-binding) for a measured starting comparison. GENERator's row uses the final layer, mean pooling and no flank. For plants, use the separate measured [plant panel](design-evidence.md#taxon-matched-pre-training).
- **Mammalian accessible chromatin and enhancer candidates:** the region benchmark includes human, mouse and rat. Its dense-trunk rows average vectors across each window. Historical chromosome and region scans of bundled probes are measured separately; human and mouse supplied functional training tracks to those trunks.
- **Whole-genome scans:** compare [measured scan timings](design-evidence.md#scan-cost) alongside [genome-tile accuracy](results.md). Dense encoders return many bins per input; `--regions` and `--screen` restrict the work of a window scan.
- **Model size:** choose from tested configurations rather than parameter count.

The [genome-specific recommendations](#which-encoder-for-which-genome) link each choice to its measured evidence.

## Compatibility and resources

Window encoders score one window at a time; dense encoders return bins across a long input; combined encoders join both representations. The catalogue separates package-enforced limits from upstream context descriptions. Hardware evidence is in [Verification](#verification).

The region benchmark scores 500 bp windows. Window language models read no added flank; dense trunks read the longer inputs in its [configuration table](encoder-benchmark.md#configurations-and-artifact-binding). Choose an input length for your target; those tests did not measure an optimal window length.

Fine-tuning eligibility, measured fine-tuning and a bundled detector are separate properties:

- `bridge finetune` needs an attention-based token-language-model loader that supports padding and exposes attention projections for the adapter. It checks these capabilities, not an encoder-name whitelist. Dense and combined encoders, unpadded loaders and models without those projections are rejected.
- GENERator is the encoder with biological fine-tuning comparisons linked here. Eligibility alone is not a measured fine-tuning result for another encoder.
- PlantCaduceus has a Mamba architecture without attention projections, so it cannot use these adapters. No bundled detector uses PlantCaduceus.
- Combined encoders need genomic positions; their [operation rules](#combined-encoders) distinguish ranking evaluation from call evaluation.
- Caduceus, PlantCaduceus and Evo 2 require CUDA. AlphaGenome requires a CUDA GPU through JAX; its memory use grows with [input length](#options).

## Requirements

Install the encoder's dependencies before obtaining weights. `kmer` and `kmer-bins` need only the core package. Learned encoders need the packages below, plus PyTorch ≥ 2.6 wherever PyTorch is used.

Each row gives the complete dependency chain, with CPU/CUDA eligibility kept separate from completed execution evidence.

| Encoder family | Install | Device requirement |
| --- | --- | --- |
| `kmer`, `kmer-bins` | core package | CPU |
| Transformers and PyTorch encoders below | `pip install "bridge-lm[models]"` | CPU or GPU, except CUDA-only families below |
| `caduceus-*`, `plantcaduceus-l32` | models extra plus `mamba-ssm` and a C compiler | CUDA |
| `omni-dna-1b` | models extra plus `ai2-olmo` and `datasets`, in a separate environment | CPU or GPU |
| `evo2-7b` | models extra plus `flash-attn` and `evo2`; follow Evo 2 installation instructions | CUDA |
| `alphagenome` | `pip install "jax[cuda12]" git+https://github.com/google-deepmind/alphagenome_research.git` | CUDA through JAX |

The `models` extra covers `nt-v2-*`, `generator-v2-*`, `mutbert`, `dnabert2`, `hyenadna-*`, `gena-lm-large-t2t`, `lucaone`, `enformer` and `borzoi`.

Install a `mamba-ssm` build matching the installed PyTorch with `pip install --no-deps`, so it cannot replace PyTorch. Exact wheel compatibility is not verified by a retained installation receipt in this release.

Omni-DNA imports `ai2-olmo` and uses its model implementation. A separate environment avoids changing the core installation; an exact `ai2-olmo`, `datasets`, Transformers and NumPy version combination is not verified in this release.

### Weights, licences and local checkpoints

**Use and distribution rights.** Review the checkpoint-weight licences in the catalogue before choosing a model. AlphaGenome weights are gated: accept the provider's [model terms](https://deepmind.google.com/science/alphagenome/model-terms) and configure Hugging Face authentication. The terms cover parameters, outputs and derivatives, limit use to eligible non-commercial users and purposes, restrict training other models and prohibit clinical use. Benchmark inclusion grants no permission to train or distribute a probe. The checkpoint card was not publicly accessible during this release check; the provider's public terms were accessible. Combined encoders carry both weight licences.

**Reproducibility and model code.** Transformers and safetensors checkpoints default to Hub revisions recorded in `probe.json`. Several loaders execute Hub model code with `trust_remote_code`; pinning selects that revision. The [benchmark configuration table](encoder-benchmark.md#configurations-and-artifact-binding) records revisions used for cached embeddings.

**Obtaining and moving weights.** Evo 2 and AlphaGenome fetch unpinned weights through their own packages. Use the [checkpoint options](#options) for local weights. A detector records the local checkpoint path and a weight identifier, and refuses different weights. Checkpoint relocation is configured under [Options](#options).

## Encoder catalogue

Which encoders are available? `bridge encoders` lists the 24 available encoders. The tables give input geometry, output dimensions and weight licences; M and B denote parameter counts in millions and billions.

### Window encoders

The linked checkpoint cards state the weight licences below. A source-code licence alone does not establish a checkpoint's weight licence. Canonical k-mers count a word and its reverse complement together.

| Encoder | Model | Weights licence |
| --- | --- | --- |
| `kmer` | canonical k-mer frequencies; default k = 6 | not applicable: no learned weights |
| `nt-v2-100m` | Nucleotide Transformer v2, multi-species, 100M | [CC BY-NC-SA 4.0](https://huggingface.co/InstaDeepAI/nucleotide-transformer-v2-100m-multi-species/blob/main/README.md) |
| `nt-v2-250m` | Nucleotide Transformer v2, multi-species, 250M | [CC BY-NC-SA 4.0](https://huggingface.co/InstaDeepAI/nucleotide-transformer-v2-250m-multi-species/blob/main/README.md) |
| `nt-v2-500m` | Nucleotide Transformer v2, multi-species, 500M | [CC BY-NC-SA 4.0](https://huggingface.co/InstaDeepAI/nucleotide-transformer-v2-500m-multi-species/blob/main/README.md) |
| `generator-v2-1.2b` | GENERator-v2 eukaryote, 1.2B | [MIT](https://huggingface.co/GenerTeam/GENERator-v2-eukaryote-1.2b-base/blob/main/README.md) |
| `generator-v2-3b` | GENERator-v2 eukaryote, 3B | [MIT](https://huggingface.co/GenerTeam/GENERator-v2-eukaryote-3b-base/blob/main/README.md) |
| `mutbert` | MutBERT, 86M | [MIT](https://huggingface.co/JadenLong/MutBERT/blob/main/README.md) |
| `dnabert2` | DNABERT-2, 117M | Weight licence not stated in the [checkpoint card](https://huggingface.co/zhihan1996/DNABERT-2-117M/blob/main/README.md); [code Apache-2.0](https://github.com/MAGICS-LAB/DNABERT_2/blob/main/LICENSE) |
| `hyenadna-tiny-1k` | HyenaDNA tiny | [BSD-3-Clause](https://huggingface.co/LongSafari/hyenadna-tiny-1k-seqlen-hf/blob/main/README.md) |
| `hyenadna-small-32k` | HyenaDNA small | [BSD-3-Clause](https://huggingface.co/LongSafari/hyenadna-small-32k-seqlen-hf/blob/main/README.md) |
| `hyenadna-medium-160k` | HyenaDNA medium | [BSD-3-Clause](https://huggingface.co/LongSafari/hyenadna-medium-160k-seqlen-hf/blob/main/README.md) |
| `hyenadna-medium-450k` | HyenaDNA medium | [BSD-3-Clause](https://huggingface.co/LongSafari/hyenadna-medium-450k-seqlen-hf/blob/main/README.md) |
| `hyenadna-large-1m` | HyenaDNA large | [BSD-3-Clause](https://huggingface.co/LongSafari/hyenadna-large-1m-seqlen-hf/blob/main/README.md) |
| `caduceus-ps-131k` | Caduceus-PS; reverse-complement equivariant | [Apache-2.0](https://huggingface.co/kuleshov-group/caduceus-ps_seqlen-131k_d_model-256_n_layer-16/blob/main/README.md) |
| `caduceus-ph-131k` | Caduceus-Ph | [Apache-2.0](https://huggingface.co/kuleshov-group/caduceus-ph_seqlen-131k_d_model-256_n_layer-16/blob/main/README.md) |
| `evo2-7b` | Evo 2, 7B | [Apache-2.0](https://huggingface.co/arcinstitute/evo2_7b/blob/main/README.md) |
| `omni-dna-1b` | Omni-DNA 1B; multi-species | [MIT](https://huggingface.co/zehui127/Omni-DNA-1B/blob/main/README.md) |
| `gena-lm-large-t2t` | GENA-LM BERT-large, human T2T | Not stated in the [checkpoint card](https://huggingface.co/AIRI-Institute/gena-lm-bert-large-t2t/blob/main/README.md); [code MIT](https://github.com/AIRI-Institute/GENA_LM/blob/main/LICENSE) |
| `lucaone` | LucaOne; nucleic acids and proteins | [MIT](https://huggingface.co/LucaGroup/LucaOne-default-step36M/blob/main/README.md) |
| `plantcaduceus-l32` | PlantCaduceus; 32 layers | [Apache-2.0](https://huggingface.co/kuleshov-group/PlantCaduceus_l32/blob/main/README.md) |

The package enforces loaded token or sequence bounds where set; approximate bp equivalents are shown for the fixed-unit tokenizers. Upstream context lengths for Caduceus and Evo 2 describe their models instead. Token limits include special tokens added by the tokenizer. BPE means byte-pair encoding, with variable bases per token and no universal conversion to bp. These are input constraints, not measured hardware capacities.

| Encoder | Token unit | Loaded limit enforced by BRIDGE-LM | Upstream context, where limit differs | Vector dimensions, count |
| --- | --- | --- | --- | ---: |
| `kmer` | not applicable | unlimited | not applicable | 2,080 |
| `nt-v2-100m` | 6-mer | ~12 kb | not applicable | 512 |
| `nt-v2-250m` | 6-mer | ~12 kb | not applicable | 768 |
| `nt-v2-500m` | 6-mer | ~12 kb | not applicable | 1,024 |
| `generator-v2-1.2b` | 6-mer | ~98 kb | not applicable | 2,048 |
| `generator-v2-3b` | 6-mer | ~98 kb | not applicable | 3,072 |
| `mutbert` | 1 bp | 510 bp | not applicable | 768 |
| `dnabert2` | BPE | 512 tokens | not applicable | 768 |
| `hyenadna-tiny-1k` | 1 bp | 1 kb | not applicable | 128 |
| `hyenadna-small-32k` | 1 bp | 32 kb | not applicable | 256 |
| `hyenadna-medium-160k` | 1 bp | 160 kb | not applicable | 256 |
| `hyenadna-medium-450k` | 1 bp | 450 kb | not applicable | 256 |
| `hyenadna-large-1m` | 1 bp | 1 Mb | not applicable | 256 |
| `caduceus-ps-131k` | 1 bp | not applicable: no package maximum | 131 kb | 256 |
| `caduceus-ph-131k` | 1 bp | not applicable: no package maximum | 131 kb | 256 |
| `evo2-7b` | 1 bp | not applicable: no package maximum | 1 Mb | 4,096 |
| `omni-dna-1b` | BPE | 250 tokens | not applicable | 2,048 |
| `gena-lm-large-t2t` | BPE | 512 tokens | not applicable | 1,024 |
| `lucaone` | 1 bp | 4,096 tokens | not applicable | 2,560 |
| `plantcaduceus-l32` | 1 bp | 512 tokens | not applicable | 1,024 |

Choose a window length for the element, not for the encoder's maximum input. Loader and pre-training details constrain how those vectors should be interpreted.

- **Nucleotide Transformer v2** is bidirectional and was pre-trained on 850 genomes, excluding plants and viruses, according to its [training-data description](https://huggingface.co/InstaDeepAI/nucleotide-transformer-v2-500m-multi-species#training-data). Around `N`, tokenization falls back to single bases.
- **GENERator-v2** is a causal decoder whose eukaryotic pre-training selected gene-centric regions using RefSeq annotations, as described in [sections 3.2 and 4.4 of its report](https://www.biorxiv.org/content/10.64898/2026.01.27.702015v1.full). Input is trimmed on the left to a multiple of six bases, following its authors; up to five leading bases are unseen.
- **MutBERT** was pre-trained on human sequence with mutation data, not only the unmodified human reference, according to its [checkpoint card](https://huggingface.co/JadenLong/MutBERT). It consumes base probabilities at each position; BRIDGE-LM supplies one-hot vectors for reference sequence.
- **DNABERT-2** uses plain-PyTorch attention. Its optional Triton kernel targets an old release and is not used.
- **HyenaDNA** is causal and was pre-trained on the human reference genome, according to its [model and training overview](https://huggingface.co/LongSafari/hyenadna-tiny-1k-seqlen-hf#model--training-overview). It has no padding mask; batches group windows of equal length.
- **Caduceus** was pre-trained on the human reference genome, according to the [PS](https://huggingface.co/kuleshov-group/caduceus-ps_seqlen-131k_d_model-256_n_layer-16#model-details) and [Ph](https://huggingface.co/kuleshov-group/caduceus-ph_seqlen-131k_d_model-256_n_layer-16#model-details) cards. The PS variant is reverse-complement equivariant; BRIDGE-LM folds its two strand channels into a strand-invariant embedding.
- **Evo 2** exposes its embedding layer under [Options](#options); the region benchmark uses `blocks.28.mlp.l3` with mean pooling, not the alternative layer 26 used in the genome-tile comparison.
- **Omni-DNA** is causal and its [card](https://huggingface.co/zehui127/Omni-DNA-1B) reports multi-species pre-training. Exceeding its loaded 250-token limit raises an error rather than truncating the window.
- **GENA-LM large T2T** is bidirectional. Its [card](https://huggingface.co/AIRI-Institute/gena-lm-bert-large-t2t#model-description) specifies human T2T pre-training augmented with sampled human variants, not multi-species pre-training.
- **LucaOne** is used on nucleotides only; its [card](https://huggingface.co/LucaGroup/LucaOne-default-step36M) describes both nucleotide and protein inputs. The number of pre-training species for this exact checkpoint is not verified here.
- **PlantCaduceus** is reverse-complement equivariant like Caduceus-PS. Its [card](https://huggingface.co/kuleshov-group/PlantCaduceus_l32) specifies 16 angiosperm genomes; its [source repository](https://github.com/kuleshov-group/PlantCaduceus#model-summary) specifies a 512 bp context.

### Dense encoders

Dense encoders return vectors for bins across a scored core, using surrounding sequence as context. This table gives package input geometry, separately from hardware-tested input lengths.

| Encoder | Default total input, bp | Default scored core, bp | Default output bin, bp | Vector dimensions, count |
| --- | --- | --- | --- | ---: |
| `kmer-bins` | core + 128 | 32,768 | 128 | 2,080 |
| `enformer` | 196,608 | 114,688 | 128 | 3,072 |
| `borzoi` | 524,288 | 196,608 | 32 | 1,536 |
| `alphagenome` | 131,072 | central half of input | 128 | 3,072 |

`kmer-bins` adds 64 bp on each side of the core; its core and bin lengths are configurable. AlphaGenome accepts power-of-two input lengths up to 1,048,576 bp through its [input option](#options); its scored core remains the central half.

`kmer-bins` computes canonical k-mer frequencies for each bin ± 64 bp. Enformer and Borzoi return trunk outputs before the species-specific track heads. Their upstream training used human and mouse functional-genomics tracks, as described by the [Enformer source](https://github.com/google-deepmind/deepmind-research/tree/master/enformer#outputs) and [Borzoi source](https://github.com/calico/borzoi). Borzoi uses replicate-0 weights from the PyTorch port `johahi/borzoi-replicate-0`. The [region-benchmark rows](encoder-benchmark.md#configurations-and-artifact-binding) average bins overlapping each 500 bp window. Bundled Borzoi detectors instead emit a score every 32 bp after averaging 16 neighboring bins, with fewer bins at core edges; the pooling alignment and scan output differ.

The rows below separate weight licensing from geometry.

| Encoder | Weights licence |
| --- | --- |
| `kmer-bins` | not applicable: no learned weights |
| `enformer` | [CC BY 4.0 checkpoint card](https://huggingface.co/EleutherAI/enformer-official-rough/blob/main/README.md) |
| `borzoi` | [CC BY 4.0 checkpoint card](https://huggingface.co/johahi/borzoi-replicate-0/blob/main/README.md) |
| `alphagenome` | [AlphaGenome model terms](https://deepmind.google.com/science/alphagenome/model-terms); see [Requirements](#requirements) |

AlphaGenome uses 128 bp trunk embeddings through `alphagenome_research`. Check its access and use restrictions before choosing it.

### Combined encoders

Supply a genome and coordinate-bearing windows to use a combined encoder. `WINDOW+DENSE`, for example `generator-v2-1.2b+borzoi`, joins the window vector and the mean dense-bin vector over that window. The probe reads both the window and its chromosomal surroundings.

* The detector is a window detector: `bridge scan` moves overlapping windows and calls elements as for any window encoder, and the dense part runs once per core, 197 kb for Borzoi.
* **Coordinate-aware ranking:** `bridge train` and `bridge crossval` require `--genome` and a table whose `name` column is `CHROM:START-END`. `bridge make-dataset` writes these positions for genomic negatives. Each window is embedded on its chromosome.
* **Caching:** `--cache` does not apply because each vector belongs to a genomic position, not just a sequence.
* **Call evaluation:** use `bridge evaluate-calls` on genomic calls. The sequence-only `bridge evaluate` command has no positions and cannot evaluate combined encoders.
* `bridge scan --regions` gives each window the context of its chromosome, not of the region only. `--call-fraction` is estimated on the windows inside a random sample of at most 64 cores of the dense part.
* A combined detector cannot serve as a `--screen`.
* The weight licences of both parts apply.

## Options

Pass encoder settings as `--encoder-option KEY=VALUE`. The detector stores them so scanning rebuilds the trained encoder; unknown options are rejected. Strand CLI flags are [separate controls](#strand-controls).

These representation options select which vectors the probe reads. Numeric defaults give lengths in bp except where the row names a layer or k-mer length. GENERator's full-depth default is 26 layers for its 1.2B checkpoint. AlphaGenome accepts power-of-two input lengths from 16,384 to 1,048,576 bp.

| Option | Encoders | Default | Effect |
| --- | --- | --- | --- |
| `layer=N` | `generator-v2-*` | All layers | Read layer `N`; skip higher layers |
| `layer=NAME` | `evo2-7b` | `blocks.28.mlp.l3` | Select a named layer; measured alternative `blocks.26.mlp.l3` |
| `pooling=mean\|last` | `generator-v2-*` | Token mean | Use mean or last-token vector |
| `flank=N` | Padded window language-model encoders | 0 | Read `N` bp on each side; unsupported by unpadded MutBERT, HyenaDNA and Caduceus loaders |
| `k=K` | `kmer`, `kmer-bins` | 6 | Set k-mer length |
| `bin_size=N` | `kmer-bins` | 128 bp | Set bin length |
| `context=N` | `kmer-bins` | 64 bp | Set sequence length on each side of a bin |
| `core_length=N` | `kmer-bins` | 32,768 bp | Set scored core length |
| `input_length=N` | `alphagenome` | 131,072 bp | Set input length within the range above |
| `organism=NAME` | `alphagenome` | `human` | Set organism conditioning |

Weight options identify a checkpoint rather than changing the representation's pooling or context.

| Option | Encoders | Meaning |
| --- | --- | --- |
| `model=/path` | Transformers or safetensors loaders | Local weights instead of the pinned Hub model |
| `model=NAME` | Evo 2, AlphaGenome | Package model name; AlphaGenome defaults to `all_folds` |
| `revision=REVISION` | Transformers or safetensors loaders | Override pinned Hub revision |
| `local_path=FILE.pt` | `evo2-7b` | Local Evo 2 checkpoint |
| `checkpoint_path=DIR` | `alphagenome` | Local AlphaGenome checkpoint |
| `checkpoint_id=ID` | Evo 2, AlphaGenome | Recorded weight identity; normally loader-generated |

Saved internal fields preserve the trained construction.

| Saved field | Encoders | Meaning |
| --- | --- | --- |
| `adapter`, `adapter_sha256` | Fine-tuned window encoders | Adapter path and fingerprint written by `bridge finetune`, not set by hand |
| `parts` | Combined encoders | Saved component specifications; names must match `WINDOW+DENSE` |

Bundled fine-tuned GENERator detectors use layer 13, last-token pooling and a 500 bp flank; bundled frozen GENERator and GENERator–Borzoi probes instead use the final layer, mean pooling and no GENERator flank. These are different constructions. Last-token pooling reads the trailing separator after the causal input; see the [read-out evidence](design-evidence-encoders.md#which-layer-and-pooling) and [Evo 2 layer comparison](design-evidence-encoders.md#do-evo-2-and-alphagenome-help-on-genome-tiles). Training input must contain the scored window and both flanks; use the complete [flank-aware fine-tuning recipe](usage.md#fine-tune-a-detector).

`BRIDGE_EVO2_CHECKPOINT` and `BRIDGE_ALPHAGENOME_CHECKPOINT` relocate a stored local checkpoint on another machine without changing its recorded weight identity.

### Strand controls

Use `--rc-average` to average the forward and reverse-complement embeddings, or `--no-rc-average` to embed only the supplied strand. These mutually exclusive CLI flags are accepted by `bridge train`, `bridge crossval` and `bridge finetune`, and are saved as `rc_average` with the detector for scanning; they are separate from `--encoder-option` keys. With averaging enabled, fine-tuning trains on a random strand for each window and scores both strands at inference.

Without either flag, language-model encoders average both strands and dense trunks use the given strand. Disabling language-model strand averaging halves embedding cost. K-mer encoders are already strand-invariant and reject `--rc-average`. Caduceus-PS and PlantCaduceus fold their two strand channels into one strand-invariant vector, so a second embedding is unnecessary. Combined encoders use their saved component specifications rather than accepting top-level strand flags.

## Verification

`bridge validate <encoder>` loads an encoder and checks synthetic inputs, including output shape, finite values, determinism, batch independence, strand behavior, `N` handling and recovery of planted elements. Combined encoders additionally check positional ordering and agreement with their components. These are integration checks, not biological-accuracy tests.

Use the execution table to distinguish completed embeddings, submitted jobs, device eligibility and synthetic validation. “not measured” records the absence of a retained measurement in this release; it leaves whether a run occurred or failed unknown. Named GPUs identify the device for that workload, while maximum-length capacity and minimum memory remain unmeasured.

| Encoder | Completed benchmark embeddings: GPU | Submission only: GPU and workload |
| --- | --- | --- |
| `kmer` | not applicable | not applicable |
| `kmer-bins` | not applicable | not applicable |
| `kmer+kmer-bins` | not applicable | not applicable |
| `nt-v2-100m` | NVIDIA A10G | not applicable |
| `generator-v2-1.2b` | NVIDIA A10G | not applicable |
| `mutbert` | NVIDIA A10G | not applicable |
| `hyenadna-tiny-1k` | NVIDIA A10G | not applicable |
| `hyenadna-medium-450k` | NVIDIA A10G | not applicable |
| `enformer` | NVIDIA A10G | not applicable |
| `borzoi` | NVIDIA A10G | not applicable |
| `nt-v2-250m` | NVIDIA A10G | not applicable |
| `nt-v2-500m` | NVIDIA A10G | not applicable |
| `generator-v2-3b` | NVIDIA A100 | not applicable |
| `hyenadna-small-32k` | NVIDIA A10G | not applicable |
| `hyenadna-medium-160k` | NVIDIA A10G | not applicable |
| `hyenadna-large-1m` | NVIDIA A10G | not applicable |
| `dnabert2` | NVIDIA A10G | not applicable |
| `caduceus-ps-131k` | NVIDIA L4 | not applicable |
| `caduceus-ph-131k` | NVIDIA L4 | not applicable |
| `plantcaduceus-l32` | not measured | A10G; job submission |
| `omni-dna-1b` | not measured | A10G; job submission |
| `gena-lm-large-t2t` | not measured | L4; job submission |
| `lucaone` | not measured | A10G; job submission |
| `evo2-7b` | NVIDIA L40S; NVIDIA A100 | not applicable |
| `alphagenome` | NVIDIA A100 | not applicable |
| `generator-v2-1.2b+borzoi` | not measured | A10G; scan submission |

Synthetic validation has a retained pass for one combined encoder, labelled CPU in the saved report but with no device recorded; other entries below retain no validation measurement. This table separates a missing validation receipt from a loader's CPU restriction.

| Encoder group | CPU selection | CPU synthetic validation | GPU synthetic validation |
| --- | --- | --- | --- |
| `kmer`, `kmer-bins`, `kmer+kmer-bins` | CPU | not measured | not applicable |
| Other window and dense encoders above, except groups below | CPU or GPU | not measured | not measured |
| Caduceus and PlantCaduceus | not applicable: CUDA required by registry | not measured | not measured |
| Evo 2 | not applicable: CUDA required by loader | not applicable | not measured |
| AlphaGenome | not applicable: device selection unsupported by loader | not applicable | not measured |
| `generator-v2-1.2b+borzoi` | CPU or GPU under the component requirements | not measured: saved pass has no recorded device | not measured: saved pass has no recorded device |

The A100 embedding receipts for GENERator 3B, Evo 2 and AlphaGenome record 80 GB devices. AlphaGenome's completed embeddings used 262,144 bp inputs; validation at 131,072 bp is not measured. A10G validation for GENERator 3B and A10G/A100 validation for DNABERT-2 are not measured. LucaOne's CPU completion and reported one-hour stop are not measured.

The cached window-embedding receipts record PyTorch 2.6.0 with CUDA 12.4, except Evo 2, which records PyTorch 2.7.1 with CUDA 12.6. Exact `mamba-ssm`, `flash-attn`, Evo 2 and JAX package versions are not verified by those receipts. The combined-encoder synthetic pass records no source commit, device or dependency versions, so it establishes a synthetic pass with unknown hardware rather than a current-release CPU validation. The slow marker in `tests/test_real_encoders.py` defines checks, not an execution receipt.

## Which encoder for which genome

For a new labelled genome, start with `kmer` and compare learned encoders on held-out data for the target. For plants, use the [plant comparison](design-evidence.md#taxon-matched-pre-training) as the measured panel-specific evidence; for mammalian accessibility and enhancer candidates, consult the [frozen region benchmark](encoder-benchmark.md). For a whole-genome scan, choose from [genome-tile results](results.md) and [scan timings](design-evidence.md#scan-cost). The [assay-training comparison](design-evidence-encoders.md#what-does-assay-pre-training-contribute) and [additional genome-tile encoders](design-evidence-encoders.md#do-evo-2-and-alphagenome-help-on-genome-tiles) test their own constructions. Recommendations cover those measured panels, not every non-mammalian genome or an entire untested clade.

The bundled files have specific fitting exclusions: fine-tuned detectors exclude rat from coefficient fitting, while frozen probes exclude rat and mouse. Rat supplies validation data, and the frozen files record mouse as their test species; these are coefficient-fitting exclusions, with separate encoder pre-training exposure. See [fitting metadata](reference-detectors.md#training-data). Region-benchmark probes are separate refits for each left-out species. The [test-species inventory](results.md#1-what-was-tested) distinguishes the populations scored.

## References

Model-specific checkpoint cards and source repositories are linked at the corresponding catalogue rows and training-data statements above. They establish upstream licensing and training scope, not BRIDGE-LM accuracy. BRIDGE-LM measurements are linked separately to their [region-benchmark configurations](encoder-benchmark.md#configurations-and-artifact-binding), [genome-tile evaluation](results.md) and [detector fitting metadata](reference-detectors.md#training-data).
