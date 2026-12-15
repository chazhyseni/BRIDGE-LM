# Encoders

Which encoder should you configure? Start with the mode and genome recommendations below, then check its requirements and input geometry. An encoder turns DNA into vectors; a detector learns to score those vectors ([methodology.md](methodology.md#representations)).

- [Choosing a mode and an encoder](#choosing-a-mode-and-an-encoder)
- [Compatibility and resources](#compatibility-and-resources)
- [Requirements](#requirements)
- [Encoder catalogue](#encoder-catalogue)
- [Options](#options)
- [Verification](#verification)
- [Which encoder for which genome](#which-encoder-for-which-genome)
- [References](#references)

## Choosing a mode and an encoder

Train a `kmer` probe first, then compare learned encoders on held-out data for the feature and species of interest. The evidence below covers the named benchmark panels, not every member of a clade.

- **Fine-tuning:** the evaluated GENERator construction uses `layer=13`, `pooling=last` and a 500 bp flank. This is not the default encoder or the frozen GENERator probe; see the [detector fitting and evaluation scope](reference-detectors.md#training-data).
- **Frozen window encoders:** compare the [region-benchmark configurations](encoder-benchmark.md#configurations-and-artifact-binding). GENERator's row uses the final layer, mean pooling and no flank, not the fine-tuned construction. The separate [plant comparison](design-evidence.md#taxon-matched-pre-training) covers its measured plant panel, not all plants.
- **Mammalian accessible chromatin and enhancer candidates:** the region benchmark includes human, mouse and rat. Its dense-trunk rows are window-pooled probes, not measurements of bundled whole-genome scans. Human and mouse supplied functional training tracks to those trunks.
- **Whole-genome scans:** dense encoders return many bins per input, but scan cost and biological accuracy are separate measurements. Consult the [measured scan timings](design-evidence.md#scan-cost) and [genome-tile results](results.md) before choosing; `--regions` and `--screen` restrict the work of a window scan.
- **Model size:** compare the tested configurations rather than inferring transfer accuracy from parameter count.

The [genome-specific recommendations](#which-encoder-for-which-genome) link each choice to its measured evidence.

## Compatibility and resources

Which execution mode fits the task? Window encoders score one window at a time; dense encoders return bins across a long input; combined encoders join both representations. Context descriptions are not recommended window sizes or guarantees that the maximum input was tested.

The region benchmark compares 500 bp scored windows. Its window language models read no added flank; dense trunks read the longer inputs listed in the [benchmark configuration table](encoder-benchmark.md#configurations-and-artifact-binding). These measurements do not establish an optimal window length for another task.

- `bridge finetune` requires a padded token-language-model encoder with named attention projections that the adapter can wrap. It rejects dense and combined encoders, unpadded loaders and models without those projections; it does not enforce an encoder-name whitelist. The biological fine-tuning comparisons linked here concern GENERator, not every eligible encoder.
- PlantCaduceus cannot use the attention-projection adapters of `bridge finetune`, because its Mamba architecture has no attention projections. No bundled detector uses PlantCaduceus.
- Combined encoders require genomic positions. Their training and evaluation restrictions are [below](#combined-encoders).
- Caduceus, PlantCaduceus and Evo 2 require CUDA. AlphaGenome requires a CUDA GPU and runs through JAX. Other hardware checks are listed in [Verification](#verification).
- AlphaGenome memory grows with input length; see its [input-length option](#options).

## Requirements

What must be installed? Install the encoder's dependencies before obtaining weights. `kmer` and `kmer-bins` need only the core package; learned encoders require the packages below and PyTorch ≥ 2.6 where PyTorch is used.

The rows list dependency groups and their installation requirements, not benchmark settings.

| Encoders | Install |
| --- | --- |
| `kmer`, `kmer-bins` | core package |
| Transformers and PyTorch encoders below | `pip install "bridge-lm[models]"` (CPU or GPU) |
| `caduceus-*`, `plantcaduceus-l32` | additionally `mamba-ssm` and a C compiler |
| `omni-dna-1b` | additionally `ai2-olmo` and `datasets`, in a separate environment |
| `evo2-7b` | additionally `flash-attn` and `evo2`; follow Evo 2 installation instructions |
| `alphagenome` | `pip install "jax[cuda12]" git+https://github.com/google-deepmind/alphagenome_research.git` |

The `models` extra covers `nt-v2-*`, `generator-v2-*`, `mutbert`, `dnabert2`, `hyenadna-*`, `gena-lm-large-t2t`, `lucaone`, `enformer` and `borzoi`.

Install a `mamba-ssm` build matching the installed PyTorch with `pip install --no-deps`, so it cannot replace PyTorch. Exact wheel compatibility is not verified by a retained installation receipt in this release.

Omni-DNA imports `ai2-olmo` and uses its model implementation. A separate environment avoids changing the core installation; an exact `ai2-olmo`, `datasets`, Transformers and NumPy version combination is not verified in this release.

### Weights, licences and local checkpoints

Transformers and safetensors checkpoints default to Hub revisions recorded in `probe.json`. Several loaders execute Hub model code with `trust_remote_code`; pinning selects that revision. The [benchmark configuration table](encoder-benchmark.md#configurations-and-artifact-binding) records the revisions used for its cached embeddings; revision pinning is not a hardware-validation receipt.

Evo 2 and AlphaGenome fetch unpinned weights through their own packages. Configure local weights with the [checkpoint options](#options).

A detector records the local checkpoint path and a weight identifier, and refuses different weights. Checkpoint relocation is configured under [Options](#options).

AlphaGenome weights are gated. Accept the provider's [model terms](https://deepmind.google.com/science/alphagenome/model-terms) and configure Hugging Face authentication before loading them. The terms cover parameters, outputs and derivatives, limit use to eligible non-commercial users and purposes, restrict training other models and prohibit clinical use. Do not infer permission to train or distribute a probe from its benchmark inclusion. The checkpoint card was not publicly accessible during this release check; the provider's public terms were accessible. For combined encoders, both weight licences apply.

## Encoder catalogue

Which encoders are available? `bridge encoders` lists the 24 available encoders. The tables give input geometry, output dimensions and weight licences; M and B denote parameter counts in millions and billions.

### Window encoders

The linked checkpoint cards state the weight licences below. A source-code licence alone does not establish a checkpoint's weight licence. Canonical k-mers count a word and its reverse complement together.

| Encoder | Model | Weights licence |
| --- | --- | --- |
| `kmer` | canonical k-mer frequencies (default k = 6) | none |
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
| `caduceus-ps-131k` | Caduceus-PS (reverse-complement equivariant) | [Apache-2.0](https://huggingface.co/kuleshov-group/caduceus-ps_seqlen-131k_d_model-256_n_layer-16/blob/main/README.md) |
| `caduceus-ph-131k` | Caduceus-Ph | [Apache-2.0](https://huggingface.co/kuleshov-group/caduceus-ph_seqlen-131k_d_model-256_n_layer-16/blob/main/README.md) |
| `evo2-7b` | Evo 2, 7B | [Apache-2.0](https://huggingface.co/arcinstitute/evo2_7b/blob/main/README.md) |
| `omni-dna-1b` | Omni-DNA 1B (multi-species) | [MIT](https://huggingface.co/zehui127/Omni-DNA-1B/blob/main/README.md) |
| `gena-lm-large-t2t` | GENA-LM BERT-large, human T2T | Not stated in the [checkpoint card](https://huggingface.co/AIRI-Institute/gena-lm-bert-large-t2t/blob/main/README.md); [code MIT](https://github.com/AIRI-Institute/GENA_LM/blob/main/LICENSE) |
| `lucaone` | LucaOne (nucleic acids and proteins) | [MIT](https://huggingface.co/LucaGroup/LucaOne-default-step36M/blob/main/README.md) |
| `plantcaduceus-l32` | PlantCaduceus, 32 layers (16 angiosperms) | [Apache-2.0](https://huggingface.co/kuleshov-group/PlantCaduceus_l32/blob/main/README.md) |

The rows give tokenization, approximate context limits and vector size for each window encoder; these are configuration descriptions, not measured accuracy or maximum-length hardware tests. Token limits include special tokens where the tokenizer adds them. BRIDGE-LM enforces the loaded token limit where one is set; the Caduceus context and Evo 2 context below describe the upstream models rather than an enforced BRIDGE-LM maximum.

| Encoder | Token | Longest input | Vector size |
| --- | --- | --- | --- |
| `kmer` | – | unlimited | 2,080 |
| `nt-v2-100m` | 6-mer | ~12 kb | 512 |
| `nt-v2-250m` | 6-mer | ~12 kb | 768 |
| `nt-v2-500m` | 6-mer | ~12 kb | 1,024 |
| `generator-v2-1.2b` | 6-mer | ~98 kb | 2,048 |
| `generator-v2-3b` | 6-mer | ~98 kb | 3,072 |
| `mutbert` | 1 bp | 510 bp | 768 |
| `dnabert2` | BPE | 512 tokens | 768 |
| `hyenadna-tiny-1k` | 1 bp | 1 kb | 128 |
| `hyenadna-small-32k` | 1 bp | 32 kb | 256 |
| `hyenadna-medium-160k` | 1 bp | 160 kb | 256 |
| `hyenadna-medium-450k` | 1 bp | 450 kb | 256 |
| `hyenadna-large-1m` | 1 bp | 1 Mb | 256 |
| `caduceus-ps-131k` | 1 bp | 131 kb | 256 |
| `caduceus-ph-131k` | 1 bp | 131 kb | 256 |
| `evo2-7b` | 1 bp | 1 Mb | 4,096 |
| `omni-dna-1b` | BPE | 250 tokens | 2,048 |
| `gena-lm-large-t2t` | BPE | 512 tokens | 1,024 |
| `lucaone` | 1 bp | 4,096 tokens | 2,560 |
| `plantcaduceus-l32` | 1 bp | 512 tokens | 1,024 |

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

Which encoders score many bins per run? Dense encoders return vectors for bins across a scored core, with surrounding sequence as context. The rows give input length, scored core, bin size and vector dimension.

| Name | Input | Scored core | Bin | Dimension |
| --- | --- | --- | --- | --- |
| `kmer-bins` | core + 128 bp | 32,768 bp (configurable) | 128 bp (configurable) | 2,080 |
| `enformer` | 196,608 bp | 114,688 bp | 128 bp | 3,072 |
| `borzoi` | 524,288 bp | 196,608 bp | 32 bp | 1,536 |
| `alphagenome` | 131,072 bp (configurable up to 1,048,576) | central half | 128 bp | 3,072 |

`kmer-bins` computes canonical k-mer frequencies for each bin ± 64 bp. Enformer and Borzoi return trunk outputs before the species-specific track heads. Their upstream training used human and mouse functional-genomics tracks, as described by the [Enformer source](https://github.com/google-deepmind/deepmind-research/tree/master/enformer#outputs) and [Borzoi source](https://github.com/calico/borzoi). Borzoi uses replicate-0 weights from the PyTorch port `johahi/borzoi-replicate-0`. The [region-benchmark rows](encoder-benchmark.md#configurations-and-artifact-binding) average bins overlapping each 500 bp window. Bundled Borzoi detectors instead emit a score every 32 bp after averaging 16 neighboring bins, with fewer bins at core edges; the pooling alignment and scan output differ.

The rows below separate weight licensing from geometry.

| Encoder | Weights licence |
| --- | --- |
| `kmer-bins` | none |
| `enformer` | [CC BY 4.0 checkpoint card](https://huggingface.co/EleutherAI/enformer-official-rough/blob/main/README.md) |
| `borzoi` | [CC BY 4.0 checkpoint card](https://huggingface.co/johahi/borzoi-replicate-0/blob/main/README.md) |
| `alphagenome` | [AlphaGenome model terms](https://deepmind.google.com/science/alphagenome/model-terms); see [Requirements](#requirements) |

AlphaGenome uses 128 bp trunk embeddings through `alphagenome_research`. Check its access and use restrictions before choosing it.

### Combined encoders

How are window and dense representations joined? `WINDOW+DENSE`, for example `generator-v2-1.2b+borzoi`, appends the dense bins' mean over a window to that window's embedding. The probe therefore reads the window and its chromosomal surroundings.

* The detector is a window detector: `bridge scan` moves overlapping windows and calls elements as for any window encoder, and the dense part runs once per core (197 kb for Borzoi).
* `bridge train` and `bridge crossval` require `--genome` and a table whose `name` column is `CHROM:START-END`. `bridge make-dataset` writes these positions for genomic negatives. Each window is embedded on its chromosome.
* `--cache` does not apply to combined encoders because each vector belongs to a genomic position, not just a sequence.
* `bridge evaluate` reads sequences without positions and cannot evaluate combined encoders. Use `bridge evaluate-calls` on their genomic calls.
* `bridge scan --regions` gives each window the context of its chromosome, not of the region only. `--call-fraction` is estimated on the windows inside a random sample of at most 64 cores of the dense part.
* A combined detector cannot serve as a `--screen`.
* The weight licences of both parts apply.

## Options

How are encoder settings supplied? Pass encoder settings as `--encoder-option KEY=VALUE`. The detector stores the settings, so scanning rebuilds the trained encoder; unknown options are rejected.

The rows list encoder keys accepted by the registry, their scope and their defaults or effects. Use these keys with `--encoder-option`; strand CLI flags are documented separately below.

| Key | Encoders | Default or effect |
| --- | --- | --- |
| `model=/path` | Transformers or safetensors loaders | Local weights instead of the pinned Hub model |
| `model=NAME` | Evo 2, AlphaGenome | Package model name; AlphaGenome defaults to `all_folds` |
| `revision=REVISION` | Transformers or safetensors loaders | Override the pinned Hub revision |
| `local_path=FILE.pt` | `evo2-7b` | Local Evo 2 checkpoint |
| `checkpoint_path=DIR` | `alphagenome` | Local AlphaGenome checkpoint |
| `checkpoint_id=ID` | Evo 2, AlphaGenome | Recorded weight identity; normally generated by the loader |
| `layer=N` | `generator-v2-*` | Output of layer `N`; higher layers are not computed; default all layers, 26 for 1.2B |
| `layer=NAME` | `evo2-7b` | Named embedding layer; default `blocks.28.mlp.l3`; `blocks.26.mlp.l3` is the measured alternative |
| `pooling=mean\|last` | `generator-v2-*` | Token mean (default) or last-token vector |
| `flank=N` | Padded window language-model encoders | Read `N` bp on either side of the scored window; default 0; unsupported by unpadded MutBERT, HyenaDNA and Caduceus loaders |
| `k=K` | `kmer`, `kmer-bins` | k-mer length; default 6 |
| `bin_size=N` | `kmer-bins` | Bin length; default 128 bp |
| `context=N` | `kmer-bins` | Sequence on each side of a bin; default 64 bp |
| `core_length=N` | `kmer-bins` | Scored core length; default 32,768 bp |
| `input_length=N` | `alphagenome` | Default 131,072 bp; power of two from 16,384 to 1,048,576 bp |
| `organism=NAME` | `alphagenome` | Organism conditioning; default `human` |
| `adapter`, `adapter_sha256` | Fine-tuned window encoders | Adapter path and fingerprint written by `bridge finetune`, not set by hand |
| `parts` | Combined encoders | Saved component encoder specifications; component names must match `WINDOW+DENSE` |

Bundled fine-tuned GENERator detectors use layer 13, last-token pooling and a 500 bp flank; bundled frozen GENERator and GENERator–Borzoi probes instead use the final layer, mean pooling and no GENERator flank. These are different constructions. Last-token pooling reads the trailing separator after the causal input; see the [read-out evidence](design-evidence.md#which-layer-and-pooling) and [Evo 2 layer comparison](design-evidence.md#do-evo-2-and-alphagenome-help-on-genome-tiles). Training input must contain the scored window and both flanks; use the complete [flank-aware fine-tuning recipe](usage.md#fine-tune-a-detector).

`BRIDGE_EVO2_CHECKPOINT` and `BRIDGE_ALPHAGENOME_CHECKPOINT` relocate a stored local checkpoint on another machine without changing its recorded weight identity.

### Strand controls

Which strand is embedded? `bridge train`, `bridge crossval` and `bridge finetune` accept mutually exclusive CLI flags `--rc-average` and `--no-rc-average`; these are not `--encoder-option` keys, although the chosen setting is saved with the detector as `rc_average`. The former averages embeddings from the sequence and its reverse complement, while the latter embeds only the given strand. During fine-tuning with averaging enabled, training shows each window on a random strand and inference scores both strands. The detector stores the setting for scanning.

Without either flag, language-model encoders average both strands and dense trunks use the given strand. Disabling language-model strand averaging halves embedding cost. K-mer encoders are already strand-invariant and reject `--rc-average`. Caduceus-PS and PlantCaduceus fold their two strand channels into one strand-invariant vector, so a second embedding is unnecessary. Combined encoders use their saved component specifications rather than accepting top-level strand flags.

## Verification

`bridge validate <encoder>` loads an encoder and checks synthetic inputs, including output shape, finite values, determinism, batch independence, strand behavior, `N` handling and recovery of planted elements. Combined encoders additionally check positional ordering and agreement with their components. These are integration checks, not biological-accuracy tests.

The table distinguishes retained execution evidence from a validation pass. “Not verified” means not verified in this release, not a failed run or proof that a run never occurred. GPU names in embedding receipts establish only that the cached benchmark embeddings were produced there. The slow test marker in `tests/test_real_encoders.py` defines checks but is not an execution receipt.

| Encoder | GPU evidence | CPU validation evidence |
| --- | --- | --- |
| `kmer` | not applicable | not verified |
| `kmer-bins` | not applicable | not verified |
| `kmer+kmer-bins` | not applicable | not verified |
| `nt-v2-100m` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `generator-v2-1.2b` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `mutbert` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `hyenadna-tiny-1k` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `hyenadna-medium-450k` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `enformer` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `borzoi` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `nt-v2-250m` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `nt-v2-500m` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `generator-v2-3b` | benchmark embeddings: NVIDIA A100 (80 GB); A10G validation not verified | not verified |
| `hyenadna-small-32k` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `hyenadna-medium-160k` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `hyenadna-large-1m` | benchmark embeddings: NVIDIA A10G; validation not verified | not verified |
| `dnabert2` | benchmark embeddings: NVIDIA A10G; A10G/A100 validation not verified | not verified |
| `caduceus-ps-131k` | benchmark embeddings: NVIDIA L4; validation not verified | CUDA required by registry; CPU validation not verified |
| `caduceus-ph-131k` | benchmark embeddings: NVIDIA L4; validation not verified | CUDA required by registry; CPU validation not verified |
| `plantcaduceus-l32` | job submission on A10G; validation not verified | CUDA required by registry; CPU validation not verified |
| `omni-dna-1b` | job submission on A10G; validation not verified | not verified |
| `gena-lm-large-t2t` | job submission on L4; validation not verified | not verified |
| `lucaone` | job submission on A10G; validation not verified | completion and reported one-hour stop not verified |
| `evo2-7b` | benchmark embeddings: NVIDIA L40S and A100 (80 GB); validation not verified | CUDA required by loader |
| `alphagenome` | benchmark embeddings: NVIDIA A100 (80 GB), 262,144 bp input; 131,072 bp validation not verified | unsupported device selection in loader |
| `generator-v2-1.2b+borzoi` | scan job submission on A10G; validation not verified | saved report labelled CPU: passed; device not recorded in report |

The cached window-embedding receipts record PyTorch 2.6.0 with CUDA 12.4, except Evo 2, which records PyTorch 2.7.1 with CUDA 12.6. Exact `mamba-ssm`, `flash-attn`, Evo 2 and JAX package versions are not verified by those receipts. The saved combined-encoder report records a synthetic validation pass, but does not identify the source commit, hardware or dependency versions; it does not certify the current release on a particular CPU.

## Which encoder for which genome

The [frozen region benchmark](encoder-benchmark.md) compares 15 promoter species, 8 accessible-chromatin species and 6 enhancer-candidate species using the configurations stated there. The separate [plant comparison](design-evidence.md#taxon-matched-pre-training), [assay-training comparison](design-evidence.md#what-does-assay-pre-training-contribute) and [genome-tile comparisons](design-evidence.md#do-evo-2-and-alphagenome-help-on-genome-tiles) concern their own probe or detector constructions, not every encoder at its default settings. None establishes a recommendation for every genome outside mammals or for an entire untested clade.

Bundled fine-tuned detectors exclude rat from coefficient fitting; bundled frozen probes exclude rat and mouse from coefficient fitting. Rat supplies validation data, and the frozen files record mouse as their test species; these are not all-pipeline species exclusions. See the [fitting metadata](reference-detectors.md#training-data). These exclusions do not imply absence from encoder pre-training. Region-benchmark probes were refitted separately for each left-out species; their measurements are not scores of the bundled files. Use the [test-species inventory](results.md#1-what-was-tested) and [scan timings](design-evidence.md#scan-cost) with those distinctions in mind.

## References

Model-specific checkpoint cards and source repositories are linked at the corresponding catalogue rows and training-data statements above. They establish upstream licensing and training scope, not BRIDGE-LM accuracy. BRIDGE-LM measurements are linked separately to their [region-benchmark configurations](encoder-benchmark.md#configurations-and-artifact-binding), [genome-tile evaluation](results.md) and [detector fitting metadata](reference-detectors.md#training-data).

