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

Train a `kmer` probe first, then choose a learned encoder for the feature and clade. The recommendations below apply to the three feature classes measured here; use `bridge crossval` on your own held-out data for another feature.

- **Fine-tuning:** use `generator-v2-1.2b` with `layer=13`, `pooling=last` for promoters and accessible chromatin outside mammals.
- **Frozen window encoder:** use the same GENERator configuration, or try `plantcaduceus-l32` first for plants.
- **Mammalian accessible chromatin and enhancer candidates:** use `generator-v2-1.2b+borzoi` or `borzoi`. Consider `alphagenome` only where its non-commercial terms permit the intended use.
- **Whole-genome scans on a budget:** a dense trunk suits mammals, and birds for promoters. Otherwise restrict a window scan with `--regions` or `--screen`.
- **Model size:** do not assume that a larger encoder or a second language model improves transfer.

The [genome-specific recommendations](#which-encoder-for-which-genome) link each choice to its measured evidence.

## Compatibility and resources

Which execution mode fits the task? Window encoders score one window at a time; dense encoders return bins across a long input; combined encoders join both representations. Input limits are the longest inputs accepted, not recommended window sizes.

Use windows about the size of the elements being detected, from a few hundred bp to a few kb. Pooling a long window dilutes a short element. A token is one base, a 6-letter word or a variable-length piece from byte-pair encoding (BPE); a BPE token limit has no fixed length in bases.

- `bridge finetune` supports `generator-v2-*`, `nt-v2-*` and `gena-lm-large-t2t`. Other encoders are refused; dense and combined encoders remain frozen.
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

Install a `mamba-ssm` build matching the installed PyTorch with `pip install --no-deps`, so it cannot replace PyTorch. The validated release wheel was `mamba-ssm` 2.2.4 for PyTorch 2.6 / CUDA 12.

Omni-DNA needs a separate environment because `ai2-olmo` 0.6.0 requires NumPy below version 2. The validated combination was `ai2-olmo` 0.6.0, `datasets` 3.6.0, `transformers` 4.56.2 and NumPy 1.26.4.

### Weights, licences and local checkpoints

Which weights can be loaded? Transformers and safetensors checkpoints are pinned to a Hub revision recorded in `probe.json`. Several loaders execute Hub model code with `trust_remote_code`; pinning fixes that code to the validated revision.

Evo 2 and AlphaGenome fetch unpinned weights through their own packages. Configure local weights with the [checkpoint options](#options).

A detector records the local checkpoint path and a weight identifier, and refuses different weights. Checkpoint relocation is configured under [Options](#options).

AlphaGenome's checkpoint is gated. Accept its terms on the Hugging Face Hub and provide `HF_TOKEN`. Its terms are non-commercial and restrict training models on its outputs; read the terms before building a detector. For combined encoders, both weight licences apply.

## Encoder catalogue

Which encoders are available? `bridge encoders` lists the 24 available encoders. The tables give input geometry, output dimensions and weight licences; M and B denote parameter counts in millions and billions.

### Window encoders

Which models return one vector per window? The rows identify window encoders and their weight licences; input geometry is listed separately below. Canonical k-mers count a word and its reverse complement together.

| Encoder | Model | Weights licence |
| --- | --- | --- |
| `kmer` | canonical k-mer frequencies (default k = 6) | none |
| `nt-v2-100m` | Nucleotide Transformer v2, multi-species, 100M | CC BY-NC-SA 4.0 |
| `nt-v2-250m` | Nucleotide Transformer v2, multi-species, 250M | CC BY-NC-SA 4.0 |
| `nt-v2-500m` | Nucleotide Transformer v2, multi-species, 500M | CC BY-NC-SA 4.0 |
| `generator-v2-1.2b` | GENERator-v2 eukaryote, 1.2B | MIT |
| `generator-v2-3b` | GENERator-v2 eukaryote, 3B | MIT |
| `mutbert` | MutBERT, 86M | MIT |
| `dnabert2` | DNABERT-2, 117M | Apache-2.0 (code repository; the checkpoint card states none) |
| `hyenadna-tiny-1k` | HyenaDNA tiny | BSD-3-Clause |
| `hyenadna-small-32k` | HyenaDNA small | BSD-3-Clause |
| `hyenadna-medium-160k` | HyenaDNA medium | BSD-3-Clause |
| `hyenadna-medium-450k` | HyenaDNA medium | BSD-3-Clause |
| `hyenadna-large-1m` | HyenaDNA large | BSD-3-Clause |
| `caduceus-ps-131k` | Caduceus-PS (reverse-complement equivariant) | Apache-2.0 |
| `caduceus-ph-131k` | Caduceus-Ph | Apache-2.0 |
| `evo2-7b` | Evo 2, 7B | Apache-2.0 |
| `omni-dna-1b` | Omni-DNA 1B (multi-species) | MIT |
| `gena-lm-large-t2t` | GENA-LM BERT-large, human T2T | none stated (code MIT) |
| `lucaone` | LucaOne (nucleic acids and proteins, 169,861 species) | MIT |
| `plantcaduceus-l32` | PlantCaduceus, 32 layers (16 angiosperms) | Apache-2.0 |

The rows give tokenization, BRIDGE-LM input limits and vector size for each window encoder; these are configuration limits, not measured accuracy. For the Caduceus models and Evo 2 the value is the model's own context length, which BRIDGE-LM does not enforce.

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
| `plantcaduceus-l32` | 1 bp | 512 bp | 1,024 |

Choose a window length for the element, not for the encoder's maximum input. Loader and pre-training details constrain how those vectors should be interpreted.

- **Nucleotide Transformer v2** is bidirectional and was pre-trained on 850 genomes, with no plants. Around `N`, tokenization falls back to single bases.
- **GENERator-v2** is a causal decoder pre-trained on gene regions selected using reference annotations of eukaryotic genomes. Input is trimmed on the left to a multiple of six bases, following its authors; up to five leading bases are unseen.
- **MutBERT** was pre-trained on the human reference genome and consumes base probabilities at each position. BRIDGE-LM supplies one-hot vectors for reference sequence.
- **DNABERT-2** uses plain-PyTorch attention. Its optional Triton kernel targets an old release and is not used.
- **HyenaDNA** is causal and was pre-trained only on the human reference genome. It has no padding mask; batches group windows of equal length.
- **Caduceus** was pre-trained on the human reference genome. The PS variant is reverse-complement equivariant; BRIDGE-LM folds its two strand channels into a strand-invariant embedding.
- **Evo 2** exposes its embedding layer under [Options](#options).
- **Omni-DNA** is causal. Exceeding its 250-token limit raises an error rather than truncating the window.
- **GENA-LM large T2T** is bidirectional and human-trained. GENEB's multi-species grouping does not describe its pre-training data.
- **LucaOne** is used on nucleotides only.
- **PlantCaduceus** is reverse-complement equivariant like Caduceus-PS. It was pre-trained on 512 bp windows from 16 flowering plants.

### Dense encoders

Which encoders score many bins per run? Dense encoders return vectors for bins across a scored core, with surrounding sequence as context. The rows give input length, scored core, bin size and vector dimension.

| Name | Input | Scored core | Bin | Dimension |
| --- | --- | --- | --- | --- |
| `kmer-bins` | core + 128 bp | 32,768 bp (configurable) | 128 bp (configurable) | 2,080 |
| `enformer` | 196,608 bp | 114,688 bp | 128 bp | 3,072 |
| `borzoi` | 524,288 bp | 196,608 bp | 32 bp | 1,536 |
| `alphagenome` | 131,072 bp (configurable up to 1,048,576) | central half | 128 bp | 3,072 |

`kmer-bins` computes canonical k-mer frequencies for each bin ± 64 bp. Enformer and Borzoi return trunk outputs before the species-specific track heads; both were trained on human and mouse functional-genomics tracks. Borzoi uses the authors' replicate-0 weights from the PyTorch port `johahi/borzoi-replicate-0`.

The rows below separate weight licensing from geometry.

| Encoder | Weights licence |
| --- | --- |
| `kmer-bins` | none |
| `enformer` | CC BY 4.0 |
| `borzoi` | CC BY 4.0 |
| `alphagenome` | AlphaGenome terms; see [Requirements](#requirements) |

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
| `flank=N` | Padded window language-model encoders | Read `N` bp on either side of the scored window; default 0; unsupported by unpadded HyenaDNA and Caduceus loaders |
| `k=K` | `kmer`, `kmer-bins` | k-mer length; default 6 |
| `bin_size=N` | `kmer-bins` | Bin length; default 128 bp |
| `context=N` | `kmer-bins` | Sequence on each side of a bin; default 64 bp |
| `core_length=N` | `kmer-bins` | Scored core length; default 32,768 bp |
| `input_length=N` | `alphagenome` | Default 131,072 bp; power of two from 16,384 to 1,048,576 bp |
| `organism=NAME` | `alphagenome` | Organism conditioning; default `human` |
| `adapter`, `adapter_sha256` | Fine-tuned window encoders | Adapter path and fingerprint written by `bridge finetune`, not set by hand |
| `parts` | Combined encoders | Saved component encoder specifications; component names must match `WINDOW+DENSE` |

The bundled fine-tuned detectors use the [selected read-out and flank settings](reference-detectors.md#catalogue). Last-token pooling reads the only token that has seen the full causal window; see the [read-out evidence](design-evidence.md#which-layer-and-pooling) and [Evo 2 layer comparison](design-evidence.md#do-evo-2-and-alphagenome-help-on-genome-tiles). Training input must contain the scored window and both flanks; use the complete [flank-aware fine-tuning recipe](usage.md#fine-tune-a-detector).

`BRIDGE_EVO2_CHECKPOINT` and `BRIDGE_ALPHAGENOME_CHECKPOINT` relocate a stored local checkpoint on another machine without changing its recorded weight identity.

### Strand controls

Which strand is embedded? `bridge train`, `bridge crossval` and `bridge finetune` accept mutually exclusive CLI flags `--rc-average` and `--no-rc-average`; these are not `--encoder-option` keys, although the chosen setting is saved with the detector as `rc_average`. The former averages embeddings from the sequence and its reverse complement, while the latter embeds only the given strand. During fine-tuning with averaging enabled, training shows each window on a random strand and inference scores both strands. The detector stores the setting for scanning.

Without either flag, language-model encoders average both strands and dense trunks use the given strand. Disabling language-model strand averaging halves embedding cost. K-mer encoders are already strand-invariant and reject `--rc-average`. Caduceus-PS and PlantCaduceus fold their two strand channels into one strand-invariant vector, so a second embedding is unnecessary. Combined encoders use their saved component specifications rather than accepting top-level strand flags.

## Verification

How can integration be checked? `bridge validate <encoder>` loads an encoder and checks it on synthetic sequences: output shape, finite values, determinism, independence from batch composition, strand invariance, tolerance of `N`, and that a probe trained on its embeddings recovers planted elements. For a combined encoder the contract is that windows are embedded alike in any order and that the vector joins those of its two parts. This verifies the integration, not the biological accuracy of any model. The table records the hardware on which checks passed, were not run or did not complete.

The rows distinguish GPU checks from CPU checks for this release.

| Encoder | GPU | CPU |
| --- | --- | --- |
| `kmer` | not applicable | passed |
| `kmer-bins` | not applicable | passed |
| `kmer+kmer-bins` | not applicable | passed |
| `nt-v2-100m` | NVIDIA A10G (24 GB) | passed |
| `generator-v2-1.2b` | NVIDIA A10G (24 GB) | passed |
| `mutbert` | NVIDIA A10G (24 GB) | passed |
| `hyenadna-tiny-1k` | NVIDIA A10G (24 GB) | passed |
| `hyenadna-medium-450k` | NVIDIA A10G (24 GB) | passed |
| `enformer` | NVIDIA A10G (24 GB) | passed |
| `borzoi` | NVIDIA A10G (24 GB) | passed |
| `nt-v2-250m` | NVIDIA A10G (24 GB) | not run |
| `nt-v2-500m` | NVIDIA A10G (24 GB) | not run |
| `generator-v2-3b` | NVIDIA A10G (24 GB) | not run |
| `hyenadna-small-32k` | NVIDIA A10G (24 GB) | not run |
| `hyenadna-medium-160k` | NVIDIA A10G (24 GB) | not run |
| `hyenadna-large-1m` | NVIDIA A10G (24 GB) | not run |
| `dnabert2` | NVIDIA A10G (24 GB), NVIDIA A100 (80 GB) | passed |
| `caduceus-ps-131k` | NVIDIA L4 (24 GB) | not supported |
| `caduceus-ph-131k` | NVIDIA L4 (24 GB) | not supported |
| `plantcaduceus-l32` | NVIDIA A10G (24 GB) | not supported |
| `omni-dna-1b` | NVIDIA A10G (24 GB) | passed (separate environment) |
| `gena-lm-large-t2t` | NVIDIA L4 (24 GB) | passed |
| `lucaone` | NVIDIA A10G (24 GB) | not completed (stopped after an hour) |
| `evo2-7b` | NVIDIA L40S (48 GB) | not supported |
| `alphagenome` | NVIDIA A100 (80 GB), 131,072 bp input | not run |
| `generator-v2-1.2b+borzoi` | not run (a scan ran on an NVIDIA A10G, 24 GB) | passed |

Software used: PyTorch 2.6.0 with CUDA 12.4 on the A10G, L4 and (for DNABERT-2) the A100 (Caduceus with the `mamba-ssm` 2.2.4 wheel built for that PyTorch); PyTorch 2.7.1 with CUDA 12.6, `flash-attn` 2.8.0.post2 and `evo2` for Evo 2; JAX with CUDA 12 and `alphagenome_research` at commit `3eecf48` for AlphaGenome; PyTorch on an x86-64 CPU for the CPU column.

LucaOne CPU validation did not complete; the combined GENERator–Borzoi encoder had a GPU scan but no GPU validation run.

## Which encoder for which genome

Use fine-tuned GENERator for promoters and non-mammalian accessible chromatin, and consider track-model probes for mammalian chromatin and bird promoters. The [assay-training comparison](design-evidence.md#what-does-assay-pre-training-contribute), [plant comparison](design-evidence.md#taxon-matched-pre-training) and [frozen encoder benchmark](design-evidence.md#region-benchmark), with its [per-encoder tables](encoder-benchmark.md), support these choices. Larger models do not provide a general transfer advantage; see [alternative encoders](design-evidence.md#do-larger-or-alternative-encoders-help) and [genome-tile comparisons](design-evidence.md#do-evo-2-and-alphagenome-help-on-genome-tiles).

Bundled fine-tuned detectors use every species of their feature except rat; bundled probes exclude rat and mouse, as specified in the [fitting exclusions](reference-detectors.md#training-data). The [test-species inventory](results.md#1-what-was-tested) distinguishes detector-fitting exclusions from exposure during encoder pre-training. Dense encoders reduce scan cost; see [timings](design-evidence.md#scan-cost).

## References

* Avsec Ž et al. Effective gene expression prediction from sequence by integrating long-range interactions. *Nature Methods* 2021. (Enformer)
* Avsec Ž et al. Advancing regulatory variant effect prediction with AlphaGenome. *Nature* 649 (2026). doi:10.1038/s41586-025-10014-0
* Brixi G et al. Genome modelling and design across all domains of life with Evo 2. *Nature* 2026.
* Dalla-Torre H et al. Nucleotide Transformer: building and evaluating robust foundation models for human genomics. *Nature Methods* 2025.
* Ledneva et al. GENEB: Why Genomic Models Are Hard to Compare. ICML 2026. arXiv:2606.04525.
* Linder J et al. Predicting RNA-seq coverage from DNA sequence as a unifying model of gene regulation. *Nature Genetics* 2025. (Borzoi)
* Long W et al. MutBERT: probabilistic genome representation improves genomics foundation models. *bioRxiv* 2025.
* Nguyen E et al. HyenaDNA: long-range genomic sequence modeling at single nucleotide resolution. NeurIPS 2023.
* Schiff Y et al. Caduceus: bi-directional equivariant long-range DNA sequence modeling. ICML 2024.
* Civale, Bagdanov, Magi. What DNA Foundation Models Learn Beyond Sequence Composition. arXiv:2610.15711 (2026).
* Fishman V et al. GENA-LM: a family of open-source foundational DNA language models for long sequences. *Nucleic Acids Research* 2025.
* He Y et al. Generalized biological foundation model with unified nucleic acid and protein language. *Nature Machine Intelligence* 2025. (LucaOne)
* Li Z et al. Omni-DNA: a unified genomic foundation model for cross-modal and multi-task learning. arXiv:2502.03499 (2025).
* Zhai J et al. Cross-species modeling of plant genomes at single-nucleotide resolution using a pretrained DNA language model. *PNAS* 2025. (PlantCaduceus)
* Wu W et al. GENERator: a long-context generative genomic foundation model. arXiv:2502.07272 (2025).
* Li Q et al. GENERator-v2: reconciling coarse tokenization with single-nucleotide resolution in genomic language modeling. bioRxiv (2026). doi:10.64898/2026.01.27.702015
* Zhou Z et al. DNABERT-2: efficient foundation model and benchmark for multi-species genome. ICLR 2024.

