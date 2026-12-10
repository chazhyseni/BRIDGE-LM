# Encoders

An encoder turns DNA into vectors; everything else in BRIDGE-LM is built on them
([methodology.md §2](methodology.md#2-the-representation-encoders)). `bridge
encoders` lists the 24 that are available. Each is integrated behind the same
interface, pinned where its loader allows it, and has passed `bridge validate`
on the hardware given in [Verification](#verification).

This document says which encoder to choose and why, what each one is, which
options it takes, and what was measured. Terms: [glossary](glossary.md).

## Choosing an encoder

The choice follows from what was measured on species held out of training
([Measured comparison](#measured-comparison), [design-evidence.md](design-evidence.md)):

1. **Always train `kmer` first.** It needs no GPU and sets the bar; every
   detector on another encoder reports whether it beats a k-mer probe.
2. **For promoters, and for open chromatin outside mammals: fine-tune
   `generator-v2-1.2b`** with `layer=13`, `pooling=last` (`bridge finetune`).
   This was the largest gain measured: over 15 held-out species the precision of
   the top 1% of promoter windows rose from 0.38 (frozen, final layer) to 0.53,
   and the fine-tuned detector was the best of all in 14 of them; for open
   chromatin it was the best everywhere outside mammals
   ([design-evidence.md §3](design-evidence.md#3-fine-tuning-against-a-frozen-probe)). The
   read-out alone accounts for part of it ([design-evidence.md
   §2–4](design-evidence.md#2-read-out-layer-and-pooling)).
3. **For a probe on a frozen language model: `generator-v2-1.2b` with
   `layer=13`, `pooling=last`** — promoter average precision 0.46 against 0.32
   for the released final-layer mean, at half the cost. **In plants,
   `plantcaduceus-l32`**: a probe on this plant-trained model was above the
   frozen GENERator on every plant test and level with the fine-tuned GENERator
   for open chromatin in held-out grasses
   ([below](#taxon-matched-pre-training)).
4. **For open chromatin and enhancers in mammals: a language model joined with a
   track-model trunk**, `generator-v2-1.2b+borzoi`, or the trunk alone
   (`borzoi`; `alphagenome` where its non-commercial terms allow). These trunks
   were trained on human and mouse functional tracks. For chromatin their
   advantage was measured in human, mouse and rat; for promoters it holds in
   dog, macaque and chicken as well; in zebrafish and beyond it is gone. No bird
   or reptile has chromatin data here.
5. **For whole genomes on a budget: a dense trunk**, if the genome is a mammal's
   (for promoters, a bird's too; no bird has chromatin data here). A dense
   encoder scores 65–197 kb in one run of the model: scanning 61 Mb took 4.5
   minutes with `borzoi` against 3.7 hours with `generator-v2-1.2b` (all layers)
   on an A10G. Otherwise restrict a window scan with `--regions` or `--screen`.
6. **Bigger was not better, and more was not better.** `nt-v2-500m` did not beat
   `nt-v2-250m`; `generator-v2-3b` gained no more than 0.03 AUROC over
   `generator-v2-1.2b`; the 7B-parameter `evo2-7b` was level with both; Omni-DNA
   1B and GENA-LM large, ranked high in GENEB, were below GENERator here, and
   joining a second language model to GENERator did not help ([below](#further-encoders)).

These are results for three feature classes. Make the choice for your own
feature by measurement on your own held-out data (`bridge crossval`).

## Window encoders

A *token* is the unit a model cuts DNA into: one base, a 6-letter word, or a
piece of variable length (BPE, byte-pair encoding; a limit in such tokens has no
fixed length in bases). *Vector size* is the number of values the encoder
returns per window. M and B count model parameters in millions and billions.

| Name | Model | Token | Longest input | Vector size | Weights licence |
| --- | --- | --- | --- | --- | --- |
| `kmer` | canonical k-mer frequencies (default k = 6) | – | unlimited | 2,080 | none |
| `nt-v2-100m` | Nucleotide Transformer v2, multi-species, 100M | 6-mer | ~12 kb | 512 | CC BY-NC-SA 4.0 |
| `nt-v2-250m` | Nucleotide Transformer v2, multi-species, 250M | 6-mer | ~12 kb | 768 | CC BY-NC-SA 4.0 |
| `nt-v2-500m` | Nucleotide Transformer v2, multi-species, 500M | 6-mer | ~12 kb | 1,024 | CC BY-NC-SA 4.0 |
| `generator-v2-1.2b` | GENERator-v2 eukaryote, 1.2B | 6-mer | ~98 kb | 2,048 | MIT |
| `generator-v2-3b` | GENERator-v2 eukaryote, 3B | 6-mer | ~98 kb | 3,072 | MIT |
| `mutbert` | MutBERT, 86M | 1 bp | 510 bp | 768 | MIT |
| `dnabert2` | DNABERT-2, 117M | BPE | 512 tokens | 768 | Apache-2.0 (code repository; the checkpoint card states none) |
| `hyenadna-tiny-1k` | HyenaDNA tiny | 1 bp | 1 kb | 128 | BSD-3-Clause |
| `hyenadna-small-32k` | HyenaDNA small | 1 bp | 32 kb | 256 | BSD-3-Clause |
| `hyenadna-medium-160k` | HyenaDNA medium | 1 bp | 160 kb | 256 | BSD-3-Clause |
| `hyenadna-medium-450k` | HyenaDNA medium | 1 bp | 450 kb | 256 | BSD-3-Clause |
| `hyenadna-large-1m` | HyenaDNA large | 1 bp | 1 Mb | 256 | BSD-3-Clause |
| `caduceus-ps-131k` | Caduceus-PS (reverse-complement equivariant) | 1 bp | 131 kb | 256 | Apache-2.0 |
| `caduceus-ph-131k` | Caduceus-Ph | 1 bp | 131 kb | 256 | Apache-2.0 |
| `evo2-7b` | Evo 2, 7B | 1 bp | 1 Mb | 4,096 | Apache-2.0 |
| `omni-dna-1b` | Omni-DNA 1B (multi-species) | BPE | 250 tokens | 2,048 | MIT |
| `gena-lm-large-t2t` | GENA-LM BERT-large, human T2T | BPE | 512 tokens | 1,024 | none stated (code MIT) |
| `lucaone` | LucaOne (nucleic acids and proteins, 169,861 species) | 1 bp | 4,096 tokens | 2,560 | MIT |
| `plantcaduceus-l32` | PlantCaduceus, 32 layers (16 angiosperms) | 1 bp | 512 bp | 1,024 | Apache-2.0 |

Notes:

* The "longest window" is the limit BRIDGE-LM applies, which can be shorter
  than what the model itself allows, and is not a recommendation. Windows
  should be about the size of the elements being detected (a few hundred bp to a
  few kb); pooling a long window dilutes a short element.
* **Nucleotide Transformer v2** is a bidirectional encoder pre-trained on 850
  genomes. A window with `N` falls back to single-base tokens around the `N`.
* **GENERator-v2** is a causal decoder pre-trained on gene regions selected
  from eukaryotic genomes with their reference annotations. Following
  its authors, the input is trimmed on the left to a multiple of six bases, so
  up to five leading bases of a window are not seen.
* **MutBERT** consumes per-position base probabilities; BRIDGE-LM supplies
  one-hot vectors for a reference sequence.
* **DNABERT-2** is loaded with its plain-PyTorch attention. Its optional Triton
  kernel targets an old Triton release and is not used.
* **HyenaDNA** is causal and was pre-trained on the human reference genome only.
  It has no padding mask, so windows are batched by equal length.
* **Caduceus** was pre-trained on the human reference genome. The PS variant is
  reverse-complement equivariant; BRIDGE-LM folds its two strand channels into a
  strand-invariant embedding. Both need `mamba-ssm` and a CUDA GPU.
* **Evo 2** embeddings are taken from `blocks.28.mlp.l3`, the layer of its authors'
  embedding example; `layer=blocks.26.mlp.l3` did much better on the test tiles
  ([design-evidence.md §11](design-evidence.md#11-evo-2-and-alphagenome-on-the-test-tiles)). Needs `evo2` and a CUDA GPU.
* **Omni-DNA** is a causal decoder with a 250-token limit; a longer window is an
  error, not a truncation. Its loader needs `ai2-olmo` and `datasets`; `ai2-olmo`
  needs NumPy below 2, unlike the `models` extra: install it in an environment of its own
  ([Requirements](#requirements)).
* **GENA-LM large T2T** is a bidirectional encoder pre-trained on the human T2T
  assembly. GENEB lists it among multi-species models; it is not one.
* **LucaOne** is run on nucleotides only. It embeds 4.5 windows of 500 bp per
  second on an A10G, about an eighth of the speed of GENERator.
* **PlantCaduceus** is reverse-complement equivariant like Caduceus-PS and was
  pre-trained on 512 bp windows of 16 flowering plants; needs `mamba-ssm`, CUDA.

## Dense encoders

| Name | Model | Input | Scored core | Bin | Dim | Weights licence |
| --- | --- | --- | --- | --- | --- | --- |
| `kmer-bins` | canonical k-mer frequencies of each bin ± 64 bp | core + 128 bp | 32,768 bp (configurable) | 128 bp (configurable) | 2,080 | none |
| `enformer` | Enformer trunk | 196,608 bp | 114,688 bp | 128 bp | 3,072 | CC BY 4.0 |
| `borzoi` | Borzoi trunk (replicate 0) | 524,288 bp | 196,608 bp | 32 bp | 1,536 | CC BY 4.0 |
| `alphagenome` | AlphaGenome trunk | 131,072 bp (configurable up to 1,048,576) | central half | 128 bp | 3,072 | AlphaGenome terms: non-commercial, and they restrict training models on its outputs; read them before building a detector on it |

Notes:

* **Enformer** and **Borzoi** embeddings are the trunk output before the
  species-specific track heads. Both were trained to predict human and mouse
  functional-genomics tracks. Borzoi is loaded from the PyTorch port of the
  authors' replicate-0 weights (`johahi/borzoi-replicate-0`).
* **AlphaGenome** runs in JAX through the `alphagenome_research` package and
  uses the 128 bp trunk embeddings. The checkpoint is gated: accept its terms on
  the Hugging Face Hub and provide `HF_TOKEN`. `--encoder-option
  input_length=...` selects any power of two between 16,384 and 1,048,576 bp;
  memory grows with input length.

## Combined encoders

`WINDOW+DENSE` names a window encoder joined with a dense encoder, for example
`generator-v2-1.2b+borzoi`. The window encoder embeds the window; the dense
encoder embeds the chromosome around it, one chunk at a time, and the mean of
its bins over the window is appended. A probe on the joined vector sees what the
language model reads in the window and what the trunk reads in its surroundings.

* The detector is a window detector: `bridge scan` moves overlapping windows and
  calls elements as for any window encoder, and the dense part runs once per
  core (197 kb for Borzoi).
* A window has to be embedded where it lies. `bridge train` and `bridge
  crossval` take `--genome` and a table whose `name` column is `CHROM:START-END`
  (`bridge make-dataset` writes it for genomic negatives), and embed every
  window on its chromosome; `--cache` does not apply, because such a vector
  belongs to a position, not to a sequence. `bridge evaluate` reads sequences
  without a position and does not apply; use `bridge evaluate-calls`.
* `bridge scan --regions` gives each window the context of its chromosome, not
  of the region only. `--call-fraction` is estimated on the windows inside a
  random sample of at most 64 cores of the dense part.
* A combined detector cannot serve as a `--screen`.
* The weight licences of both parts apply.

## Options

Options are given as `--encoder-option KEY=VALUE` and are stored in the
detector, so a scan rebuilds exactly the encoder that was trained.

| Option | Encoders | Meaning |
| --- | --- | --- |
| `model=/path` | all loaded through Transformers or safetensors | a local copy of the weights instead of the pinned Hub revision |
| `layer=N` | `generator-v2-*` | use the output of layer `N`; the layers above it are not computed. Default: all layers (26 for 1.2B) |
| `pooling=mean\|last` | `generator-v2-*` | the window vector is the mean over tokens (default) or the last token, the only one that has seen the whole window in a causal model |
| `k=K` | `kmer`, `kmer-bins` | k-mer length (default 6) |
| `bin_size`, `core_length` | `kmer-bins` | geometry of the composition-only dense encoder |
| `input_length=N` | `alphagenome` | a power of two from 16,384 to 1,048,576 bp |

`layer=13`, `pooling=last` is what the fine-tuned reference detectors use; why:
[design-evidence.md §2](design-evidence.md#2-read-out-layer-and-pooling).
A fine-tuned detector additionally records `adapter` and `adapter_sha256`,
written by `bridge finetune`; they are not set by hand.

## Measured comparison

The tables of this section are for **linear probes on frozen encoders read in
the default way**: language models at the final layer with mean pooling
(Evo 2 at the intermediate layer its authors recommend), dense trunks as the
mean of their bins over the window. They rank encoders under that protocol. What
fine-tuning and a different read-out change is in [design-evidence.md](design-evidence.md);
its [§11](design-evidence.md#11-evo-2-and-alphagenome-on-the-test-tiles) scores Evo 2, at several layers, and AlphaGenome on the test tiles.

**Data.** The region benchmark
([`scripts/reference/regions.py`](../scripts/reference/regions.py)) applies the
definitions of the [reference tables](reference-detectors.md#the-probe-detectors)
to 5,162 random regions of 114,688 bp from the 17 assemblies (5,101 of them hold
a window): up to 500 positive windows per species and feature, up to as many
G+C-matched background windows, and 1,500 windows (openness: 1,000) drawn
uniformly from the regions; 84,611 distinct 500 bp windows in all. Window
encoders embedded each window (both strands averaged, as by default). Dense
encoders embedded each region once and a window was given the mean of the bins
overlapping it (AlphaGenome with 262,144 bp of input). The combined encoder's
vector is the two of its parts, concatenated. Every encoder then went through
the same `bridge crossval --by species`: a linear probe is fitted on the other
species and scored on the held-out one.

**Against G+C-matched background** (G+C content is matched in 5%-wide bins).
AUROC, mean over held-out species (minimum–maximum), and the mean gain in AUPRC
over the k-mer probe with the number of species in which the encoder is better:

| Encoder | promoter (15 species) | open chromatin (8) | enhancer (6) | AUPRC gain over k-mer: promoter / open chromatin / enhancer |
| --- | --- | --- | --- | --- |
| `kmer` | 0.65 (0.54–0.76) | 0.60 (0.56–0.66) | 0.61 (0.57–0.67) |  |
| `hyenadna-tiny-1k` | 0.70 (0.56–0.84) | 0.70 (0.61–0.81) | 0.62 (0.53–0.67) | +0.02 (8/15) / +0.10 (7/8) / −0.01 (2/6) |
| `hyenadna-small-32k` | 0.70 (0.49–0.85) | 0.70 (0.63–0.81) | 0.64 (0.53–0.70) | +0.04 (11/15) / +0.11 (8/8) / +0.02 (5/6) |
| `hyenadna-medium-160k` | 0.72 (0.57–0.86) | 0.71 (0.63–0.80) | 0.67 (0.60–0.72) | +0.06 (13/15) / +0.12 (8/8) / +0.05 (5/6) |
| `hyenadna-medium-450k` | 0.71 (0.55–0.83) | 0.72 (0.65–0.81) | 0.69 (0.63–0.75) | +0.04 (12/15) / +0.12 (8/8) / +0.07 (5/6) |
| `caduceus-ph-131k` | 0.73 (0.52–0.85) | 0.71 (0.64–0.83) | 0.67 (0.63–0.73) | +0.08 (13/15) / +0.12 (8/8) / +0.05 (6/6) |
| `nt-v2-500m` | 0.75 (0.59–0.83) | 0.70 (0.66–0.78) | 0.69 (0.62–0.75) | +0.08 (14/15) / +0.11 (8/8) / +0.08 (6/6) |
| `nt-v2-100m` | 0.75 (0.61–0.86) | 0.72 (0.68–0.84) | 0.67 (0.56–0.73) | +0.08 (15/15) / +0.13 (8/8) / +0.05 (5/6) |
| `caduceus-ps-131k` | 0.75 (0.53–0.87) | 0.71 (0.62–0.86) | 0.70 (0.64–0.78) | +0.09 (13/15) / +0.12 (8/8) / +0.07 (6/6) |
| `hyenadna-large-1m` | 0.72 (0.43–0.85) | 0.74 (0.65–0.82) | 0.70 (0.66–0.74) | +0.07 (14/15) / +0.14 (8/8) / +0.08 (6/6) |
| `nt-v2-250m` | 0.76 (0.60–0.86) | 0.73 (0.68–0.87) | 0.69 (0.61–0.75) | +0.09 (14/15) / +0.14 (8/8) / +0.07 (6/6) |
| `dnabert2` | 0.77 (0.49–0.90) | 0.73 (0.68–0.85) | 0.71 (0.63–0.77) | +0.12 (14/15) / +0.14 (8/8) / +0.10 (6/6) |
| `mutbert` | 0.77 (0.49–0.87) | 0.72 (0.61–0.87) | 0.72 (0.65–0.79) | +0.11 (13/15) / +0.12 (8/8) / +0.11 (6/6) |
| `evo2-7b` | 0.86 (0.52–0.98) | 0.77 (0.69–0.92) | 0.76 (0.61–0.87) | +0.22 (14/15) / +0.18 (8/8) / +0.14 (5/6) |
| `enformer` | 0.80 (0.42–0.91) | 0.78 (0.64–0.94) | 0.82 (0.71–0.97) | +0.15 (14/15) / +0.21 (8/8) / +0.21 (6/6) |
| `generator-v2-1.2b` | 0.87 (0.57–0.96) | 0.77 (0.65–0.88) | 0.78 (0.69–0.83) | +0.22 (14/15) / +0.18 (8/8) / +0.17 (6/6) |
| `generator-v2-3b` | 0.87 (0.59–0.97) | 0.79 (0.74–0.87) | 0.78 (0.70–0.86) | +0.22 (14/15) / +0.21 (8/8) / +0.18 (6/6) |
| `borzoi` | 0.83 (0.48–0.94) | 0.82 (0.71–0.95) | 0.83 (0.66–0.97) | +0.18 (14/15) / +0.24 (8/8) / +0.21 (6/6) |
| `alphagenome` | 0.83 (0.43–0.96) | 0.82 (0.70–0.96) | 0.84 (0.67–0.97) | +0.18 (14/15) / +0.24 (8/8) / +0.25 (6/6) |
| `generator-v2-1.2b+borzoi` | 0.89 (0.56–0.98) | 0.84 (0.70–0.95) | 0.84 (0.70–0.98) | +0.25 (14/15) / +0.26 (8/8) / +0.23 (6/6) |

**Against genomic background** (what a scan sees), with the precision of the
top-scoring 1% of windows when 1% of windows carry the feature, and the Pearson
correlation of predicted with measured openness:

| Encoder | promoter: AUROC | promoter: top 1% | open chromatin: AUROC | open chromatin: top 1% | enhancer: AUROC | enhancer: top 1% | openness: Pearson |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `kmer` | 0.75 (0.42–0.96) | 0.22 | 0.68 (0.50–0.74) | 0.05 | 0.72 (0.61–0.81) | 0.06 | 0.36 (0.11–0.49) |
| `hyenadna-tiny-1k` | 0.77 (0.41–0.97) | 0.22 | 0.76 (0.52–0.82) | 0.09 | 0.77 (0.64–0.86) | 0.05 | 0.33 (0.13–0.50) |
| `hyenadna-small-32k` | 0.77 (0.40–0.97) | 0.21 | 0.76 (0.54–0.82) | 0.09 | 0.77 (0.65–0.86) | 0.07 | 0.34 (0.14–0.48) |
| `hyenadna-medium-160k` | 0.77 (0.49–0.97) | 0.22 | 0.77 (0.56–0.83) | 0.10 | 0.77 (0.67–0.86) | 0.07 | 0.34 (0.15–0.46) |
| `hyenadna-medium-450k` | 0.78 (0.44–0.97) | 0.21 | 0.77 (0.55–0.84) | 0.10 | 0.79 (0.65–0.88) | 0.07 | 0.35 (0.15–0.50) |
| `caduceus-ph-131k` | 0.80 (0.40–0.97) | 0.24 | 0.77 (0.52–0.87) | 0.12 | 0.79 (0.65–0.87) | 0.09 | 0.39 (0.17–0.55) |
| `nt-v2-500m` | 0.82 (0.50–0.97) | 0.25 | 0.76 (0.58–0.82) | 0.09 | 0.79 (0.66–0.88) | 0.08 | 0.36 (0.18–0.46) |
| `nt-v2-100m` | 0.83 (0.46–0.97) | 0.25 | 0.79 (0.62–0.86) | 0.12 | 0.79 (0.65–0.87) | 0.07 | 0.34 (0.21–0.45) |
| `caduceus-ps-131k` | 0.82 (0.46–0.97) | 0.25 | 0.77 (0.57–0.88) | 0.12 | 0.80 (0.64–0.86) | 0.09 | 0.35 (0.10–0.55) |
| `hyenadna-large-1m` | 0.78 (0.45–0.97) | 0.23 | 0.78 (0.55–0.84) | 0.12 | 0.80 (0.70–0.87) | 0.06 | 0.36 (0.23–0.51) |
| `nt-v2-250m` | 0.83 (0.48–0.97) | 0.25 | 0.79 (0.65–0.89) | 0.10 | 0.79 (0.67–0.88) | 0.08 | 0.37 (0.23–0.52) |
| `dnabert2` | 0.82 (0.49–0.98) | 0.28 | 0.79 (0.61–0.88) | 0.12 | 0.79 (0.66–0.87) | 0.09 | 0.41 (0.14–0.54) |
| `mutbert` | 0.82 (0.42–0.97) | 0.26 | 0.77 (0.60–0.89) | 0.10 | 0.81 (0.65–0.88) | 0.09 | 0.38 (0.16–0.51) |
| `evo2-7b` | 0.91 (0.68–0.99) | 0.40 | 0.83 (0.72–0.92) | 0.15 | 0.83 (0.63–0.93) | 0.16 | 0.39 (0.18–0.54) |
| `enformer` | 0.82 (0.51–0.98) | 0.26 | 0.80 (0.65–0.96) | 0.16 | 0.83 (0.71–0.96) | 0.18 | 0.45 (0.19–0.74) |
| `generator-v2-1.2b` | 0.91 (0.71–0.98) | 0.38 | 0.83 (0.76–0.92) | 0.16 | 0.83 (0.69–0.90) | 0.13 | 0.46 (0.29–0.59) |
| `generator-v2-3b` | 0.92 (0.76–0.99) | 0.41 | 0.85 (0.79–0.90) | 0.16 | 0.83 (0.71–0.92) | 0.16 | 0.47 (0.26–0.60) |
| `borzoi` | 0.86 (0.61–0.99) | 0.35 | 0.84 (0.67–0.96) | 0.23 | 0.86 (0.70–0.97) | 0.19 | 0.47 (0.14–0.76) |
| `alphagenome` | 0.86 (0.57–0.99) | 0.35 | 0.84 (0.68–0.97) | 0.25 | 0.85 (0.72–0.97) | 0.25 | 0.52 (0.28–0.79) |
| `generator-v2-1.2b+borzoi` | 0.93 (0.76–0.99) | 0.43 | 0.87 (0.75–0.97) | 0.27 | 0.87 (0.70–0.97) | 0.24 | 0.53 (0.32–0.70) |

Reading the tables:

- **No single encoder wins.** Among the 19 single encoders, per held-out species
  and against genomic background, the best promoter encoder (by AUROC) was
  `generator-v2-1.2b` in one species, `generator-v2-3b` in five, `evo2-7b` in
  three, `alphagenome` in the five mammals and `borzoi` in chicken. For open
  chromatin and enhancers a dense trunk was best in human, mouse and rat (and
  for fly enhancers), and `generator-v2-3b`, `evo2-7b` or, for fly open
  chromatin, `hyenadna-large-1m` in the others. Numbers for encoders with
  detectors: [per-species table](#per-held-out-species).
- **Joining a language model with a dense trunk is the best representation
  measured.** The combined encoder `generator-v2-1.2b+borzoi` had the highest
  mean AUROC in every column but one (enhancers against G+C-matched background,
  where `alphagenome` is 0.003 ahead), 0.01–0.03 above the better of its two
  parts, and the highest mean correlation with openness. Per held-out species
  and against genomic background its AUROC was at most 0.014 below the better
  part, except for zebrafish enhancers (0.03 below `generator-v2-1.2b`). It
  is bundled as the `-generator-borzoi` detectors.
- **Removing distant species from training helps a pre-trained encoder little;
  adding relatives helps a great deal.** Probes fitted on mammals only,
  vertebrates only or non-vertebrates only were compared with probes fitted on
  every other species, on the same held-out species. With `kmer`, mammals-only
  training raised the AUROC for open chromatin and enhancers in mammals by
  0.06–0.10. With `dnabert2`, `generator-v2-1.2b` and `borzoi` the mean change
  was between −0.02 and +0.04: leaving distant species out gave no consistent
  gain, so each bundled detector is trained on every species of its feature.
  What matters is whether the panel holds a relative of the target at all:
  adding three grasses raised a held-out grass four- to eight-fold ([design-evidence.md
  §5](design-evidence.md#5-training-species-related-to-the-target)).
- **The dense trunks are not blind tests in human and mouse**, whose functional
  tracks they were trained on. A species held out here was held out of
  detector training only. Whether its genome was in an encoder's pre-training
  data differs by encoder (GENERator-v2 saw gene regions of the eleven genomes of results.md §4–§7; HyenaDNA,
  Caduceus, MutBERT and GENA-LM large T2T used human genomes only; Nucleotide
  Transformer v2 used no plants).
- The windows are fewer than in the reference tables (about 500 positives per
  species instead of 2,000). On the same mouse windows a `dnabert2` probe
  trained on the benchmark was within 0.007 AUROC of the bundled one trained on
  the full tables; the `kmer` probe lost 0.03–0.07.

### Per held-out species

The five encoders that have reference detectors, leave-one-species-out against
genomic background. Each cell gives AUROC / precision of the top 1%.

**Promoter**:

| Held-out species | `kmer` | `dnabert2` | `generator` | `borzoi` | `generator-borzoi` |
| --- | --- | --- | --- | --- | --- |
| human | 0.89 / 0.47 | 0.95 / 0.55 | 0.95 / 0.60 | 0.97 / 0.67 | 0.97 / 0.71 |
| macaque | 0.93 / 0.59 | 0.97 / 0.67 | 0.98 / 0.72 | 0.98 / 0.78 | 0.99 / 0.71 |
| mouse | 0.89 / 0.49 | 0.93 / 0.59 | 0.94 / 0.60 | 0.95 / 0.66 | 0.96 / 0.66 |
| rat | 0.91 / 0.53 | 0.96 / 0.61 | 0.98 / 0.66 | 0.98 / 0.71 | 0.99 / 0.72 |
| dog | 0.90 / 0.48 | 0.94 / 0.53 | 0.98 / 0.67 | 0.97 / 0.65 | 0.99 / 0.66 |
| chicken | 0.96 / 0.47 | 0.98 / 0.65 | 0.98 / 0.66 | 0.99 / 0.61 | 0.99 / 0.71 |
| zebrafish | 0.77 / 0.04 | 0.88 / 0.14 | 0.98 / 0.46 | 0.96 / 0.42 | 0.98 / 0.59 |
| fruit fly | 0.59 / 0.05 | 0.70 / 0.05 | 0.83 / 0.16 | 0.80 / 0.11 | 0.89 / 0.24 |
| honeybee | 0.42 / 0.01 | 0.49 / 0.01 | 0.72 / 0.10 | 0.61 / 0.06 | 0.78 / 0.11 |
| *C. elegans* | 0.61 / 0.01 | 0.74 / 0.06 | 0.84 / 0.17 | 0.81 / 0.20 | 0.88 / 0.23 |
| *Arabidopsis* | 0.66 / 0.04 | 0.73 / 0.06 | 0.92 / 0.36 | 0.82 / 0.15 | 0.93 / 0.40 |
| maize | 0.80 / 0.05 | 0.93 / 0.20 | 0.94 / 0.19 | 0.93 / 0.19 | 0.96 / 0.33 |
| budding yeast | 0.62 / 0.02 | 0.81 / 0.05 | 0.94 / 0.23 | 0.72 / 0.04 | 0.94 / 0.24 |
| fission yeast | 0.61 / 0.02 | 0.77 / 0.02 | 0.90 / 0.17 | 0.76 / 0.05 | 0.92 / 0.17 |
| *P. falciparum* | 0.65 / 0.02 | 0.49 / 0.01 | 0.71 / 0.01 | 0.68 / 0.01 | 0.76 / 0.01 |

**Open chromatin**:

| Held-out species | `kmer` | `dnabert2` | `generator` | `borzoi` | `generator-borzoi` |
| --- | --- | --- | --- | --- | --- |
| human | 0.70 / 0.08 | 0.80 / 0.09 | 0.85 / 0.18 | 0.96 / 0.53 | 0.96 / 0.58 |
| mouse | 0.74 / 0.06 | 0.86 / 0.15 | 0.88 / 0.22 | 0.96 / 0.48 | 0.97 / 0.43 |
| rat | 0.73 / 0.09 | 0.82 / 0.19 | 0.84 / 0.20 | 0.91 / 0.39 | 0.91 / 0.42 |
| zebrafish | 0.73 / 0.01 | 0.82 / 0.04 | 0.81 / 0.10 | 0.84 / 0.09 | 0.83 / 0.15 |
| fruit fly | 0.67 / 0.04 | 0.75 / 0.06 | 0.77 / 0.08 | 0.79 / 0.07 | 0.79 / 0.08 |
| *C. elegans* | 0.70 / 0.06 | 0.81 / 0.14 | 0.86 / 0.20 | 0.80 / 0.11 | 0.86 / 0.21 |
| *Arabidopsis* | 0.50 / 0.01 | 0.61 / 0.05 | 0.76 / 0.11 | 0.67 / 0.05 | 0.75 / 0.09 |
| budding yeast | 0.69 / 0.07 | 0.88 / 0.22 | 0.92 / 0.17 | 0.80 / 0.14 | 0.93 / 0.23 |

**Enhancer**:

| Held-out species | `kmer` | `dnabert2` | `generator` | `borzoi` | `generator-borzoi` |
| --- | --- | --- | --- | --- | --- |
| human | 0.75 / 0.06 | 0.79 / 0.10 | 0.83 / 0.10 | 0.94 / 0.20 | 0.95 / 0.27 |
| mouse | 0.74 / 0.00 | 0.86 / 0.08 | 0.89 / 0.12 | 0.97 / 0.33 | 0.97 / 0.46 |
| rat | 0.81 / 0.12 | 0.87 / 0.14 | 0.88 / 0.22 | 0.95 / 0.34 | 0.95 / 0.39 |
| zebrafish | 0.78 / 0.02 | 0.85 / 0.06 | 0.90 / 0.09 | 0.87 / 0.10 | 0.87 / 0.10 |
| fruit fly | 0.61 / 0.02 | 0.66 / 0.03 | 0.69 / 0.06 | 0.70 / 0.05 | 0.70 / 0.06 |
| *C. elegans* | 0.66 / 0.12 | 0.73 / 0.15 | 0.80 / 0.18 | 0.77 / 0.12 | 0.80 / 0.17 |

Human and mouse are not unseen species for `borzoi` and `generator-borzoi`.
Predicted and measured openness correlated better with `borzoi` alone in human,
mouse and rat (Pearson 0.76, 0.71 and 0.71, against 0.69, 0.65 and 0.70 for
`generator-borzoi`), and better with `generator-borzoi` in the other five.

### Further encoders

In GENEB, Omni-DNA 1B is among the first three models for promoters, mouse
enhancers and accessibility; LucaOne and GENA-LM large are within 0.08 of it. They were integrated, and the
first and the last were put through the same comparison (LucaOne was too slow,
see below; average precision with 1% of windows positive, mean over held-out
species, fitted with the fixed recipe of [design-evidence.md
§1](design-evidence.md#1-how-these-numbers-were-measured)):

| Encoder | promoter (15) | open chromatin (8) | enhancer (6) |
| --- | --- | --- | --- |
| `generator-v2-1.2b` (final layer, mean) | 0.32 | 0.12 | 0.08 |
| `generator-v2-1.2b`, `layer=13`, `pooling=last` | 0.46 | 0.16 | 0.10 |
| `omni-dna-1b` | 0.27 | 0.12 | 0.07 |
| `gena-lm-large-t2t` | 0.24 | 0.09 | 0.06 |
| `generator-v2-1.2b` (layer 13, last) + `omni-dna-1b` | 0.41 | 0.15 | 0.10 |
| `generator-v2-1.2b+borzoi` | 0.40 | 0.24 | 0.25 |
| `omni-dna-1b+borzoi` | 0.36 | 0.21 | 0.19 |
| `gena-lm-large-t2t+borzoi` | 0.34 | 0.26 | 0.24 |

Neither model beat GENERator, and adding Omni-DNA to GENERator lowered the
promoter figure. `lucaone` passed validation on an A10G but was not benchmarked:
at 4.5 windows per second the benchmark would have taken six hours of GPU. A
high rank in GENEB did not carry over to transfer between species ([design-evidence.md
§10](design-evidence.md#10-comparison-with-geneb)).

### Taxon-matched pre-training

`plantcaduceus-l32` was pre-trained on 16 flowering plants only. Probes on it
and on GENERator were trained **on plants alone** and tested on a plant held out
(same recipe; for promoters the probe was trained on the one other plant that
has EPDnew data):

| Held-out plant, AP at 1% | `plantcaduceus-l32` | `generator-v2-1.2b` | `generator-v2-3b` |
| --- | --- | --- | --- |
| open chromatin, maize (trained on 3 other grasses) | 0.57 | 0.37 | 0.36 |
| open chromatin, sorghum | 0.55 | 0.48 | 0.46 |
| open chromatin, *Setaria* | 0.47 | 0.37 | 0.33 |
| open chromatin, *Brachypodium* | 0.39 | 0.14 | 0.17 |
| open chromatin, *Arabidopsis* (trained on 4 grasses) | 0.15 | 0.06 | 0.07 |
| promoter, *Arabidopsis* (trained on maize) | 0.53 | 0.23 | 0.29 |
| promoter, maize (trained on *Arabidopsis*) | 0.73 | 0.23 | 0.33 |

A 225M-parameter model trained on the right clade beat frozen models five and
thirteen times its size on every row. For open chromatin in the grasses its
frozen probe (0.39–0.57) is level with GENERator fine-tuned on all other species
(0.39–0.55), and for maize promoters it is above it (0.73 against 0.65;
*Arabidopsis* 0.53 against 0.60) — a different training set and fitting recipe,
so the comparison is indicative
([design-evidence.md §5](design-evidence.md#5-training-species-related-to-the-target)).
It is the encoder to try first for a plant detector of your own. It was not
fine-tuned here: the adapters of `bridge finetune` attach to attention
projections, which a Mamba model does not have. No reference detector is built
on it: it requires `mamba-ssm` and scans at a third of GENERator's speed.

## Requirements

| Encoders | Install |
| --- | --- |
| `kmer`, `kmer-bins` | core package |
| `nt-v2-*`, `generator-v2-*`, `mutbert`, `dnabert2`, `hyenadna-*`, `gena-lm-large-t2t`, `lucaone`, `enformer`, `borzoi` | `pip install "bridge-lm[models]"` (CPU or GPU) |
| `caduceus-*`, `plantcaduceus-l32` | additionally a `mamba-ssm` build that matches the installed PyTorch, installed with `pip install --no-deps` so that it cannot replace PyTorch (validated: `mamba-ssm` 2.2.4 release wheel for PyTorch 2.6 / CUDA 12), and a C compiler for its Triton kernels; CUDA only |
| `omni-dna-1b` | additionally `ai2-olmo` and `datasets`, **in a separate environment**: `ai2-olmo` 0.6.0 requires NumPy below version 2. Validated with `ai2-olmo` 0.6.0, `datasets` 3.6.0, `transformers` 4.56.2, NumPy 1.26.4 |
| `evo2-7b` | additionally `flash-attn` and `evo2` (see the Evo 2 installation instructions); CUDA only |
| `alphagenome` | `pip install "jax[cuda12]" git+https://github.com/google-deepmind/alphagenome_research.git`; CUDA GPU |

Checkpoints loaded through Transformers or safetensors are pinned to a Hub
revision (recorded in each detector's `probe.json`), and for these
`--encoder-option model=/local/dir` loads a local copy instead. Several of them
execute model code from the Hub on load (`trust_remote_code`); pinning fixes
that code to the validated revision. Evo 2 and AlphaGenome weights are fetched
by their own packages, unpinned; local copies: `--encoder-option
local_path=FILE.pt` (Evo 2), `checkpoint_path=DIR` (AlphaGenome). A detector
records that path with an identifier of the weights and refuses others; on
another machine `BRIDGE_EVO2_CHECKPOINT` or `BRIDGE_ALPHAGENOME_CHECKPOINT`
names where they are. PyTorch ≥ 2.6.

## Verification

`bridge validate <encoder>` loads an encoder and checks it on synthetic
sequences: output shape, finite values, determinism, independence from batch
composition, strand invariance, tolerance of `N`, and that a probe trained on
its embeddings recovers planted elements. For a combined encoder the contract is
that windows are embedded alike in any order and that the vector joins those of
its two parts. This verifies the integration, not the biological accuracy of any
model. Every encoder passed all checks with this release on the hardware below.

| Encoder | GPU | CPU |
| --- | --- | --- |
| `kmer`, `kmer-bins`, `kmer+kmer-bins` | not applicable | passed |
| `nt-v2-100m`, `generator-v2-1.2b`, `mutbert`, `hyenadna-tiny-1k`, `hyenadna-medium-450k`, `enformer`, `borzoi` | NVIDIA A10G (24 GB) | passed |
| `nt-v2-250m`, `nt-v2-500m`, `generator-v2-3b`, `hyenadna-small-32k`, `hyenadna-medium-160k`, `hyenadna-large-1m` | NVIDIA A10G (24 GB) | not run |
| `dnabert2` | NVIDIA A10G (24 GB), NVIDIA A100 (80 GB) | passed |
| `caduceus-ps-131k`, `caduceus-ph-131k` | NVIDIA L4 (24 GB) | not supported |
| `plantcaduceus-l32` | NVIDIA A10G (24 GB) | not supported |
| `omni-dna-1b` | NVIDIA A10G (24 GB) | passed (separate environment) |
| `gena-lm-large-t2t` | NVIDIA L4 (24 GB) | passed |
| `lucaone` | NVIDIA A10G (24 GB) | not completed (stopped after an hour) |
| `evo2-7b` | NVIDIA L40S (48 GB) | not supported |
| `alphagenome` | NVIDIA A100 (80 GB), 131,072 bp input | not run |
| `generator-v2-1.2b+borzoi` | not run (a scan ran on an NVIDIA A10G, 24 GB) | passed |

Software used: PyTorch 2.6.0 with CUDA 12.4 on the A10G, L4 and (for DNABERT-2)
the A100 (Caduceus with the `mamba-ssm` 2.2.4 wheel built for that PyTorch);
PyTorch 2.7.1 with CUDA 12.6, `flash-attn` 2.8.0.post2 and `evo2` for Evo 2; JAX
with CUDA 12 and `alphagenome_research` at commit `3eecf48` for AlphaGenome;
PyTorch on an x86-64 CPU for the CPU column.

## References

* Avsec Ž et al. Effective gene expression prediction from sequence by
  integrating long-range interactions. *Nature Methods* 2021. (Enformer)
* Avsec Ž et al. Advancing regulatory variant effect prediction with
  AlphaGenome. *Nature* 649 (2026). doi:10.1038/s41586-025-10014-0
* Brixi G et al. Genome modelling and design across all domains of life with
  Evo 2. *Nature* 2026.
* Dalla-Torre H et al. Nucleotide Transformer: building and evaluating robust
  foundation models for human genomics. *Nature Methods* 2025.
* Ledneva et al. GENEB: Why Genomic Models Are Hard to Compare. ICML 2026.
  arXiv:2606.04525.
* Linder J et al. Predicting RNA-seq coverage from DNA sequence as a unifying
  model of gene regulation. *Nature Genetics* 2025. (Borzoi)
* Long W et al. MutBERT: probabilistic genome representation improves genomics
  foundation models. *bioRxiv* 2025.
* Nguyen E et al. HyenaDNA: long-range genomic sequence modeling at single
  nucleotide resolution. NeurIPS 2023.
* Schiff Y et al. Caduceus: bi-directional equivariant long-range DNA sequence
  modeling. ICML 2024.
* Civale, Bagdanov, Magi. What DNA Foundation Models Learn Beyond Sequence
  Composition. arXiv:2610.15711 (2026).
* Fishman V et al. GENA-LM: a family of open-source foundational DNA language
  models for long sequences. *Nucleic Acids Research* 2025.
* He Y et al. Generalized biological foundation model with unified nucleic acid
  and protein language. *Nature Machine Intelligence* 2025. (LucaOne)
* Li Z et al. Omni-DNA: a unified genomic foundation model for cross-modal and
  multi-task learning. arXiv:2502.03499 (2025).
* Zhai J et al. Cross-species modeling of plant genomes at single-nucleotide
  resolution using a pretrained DNA language model. *PNAS* 2025. (PlantCaduceus)
* Wu W et al. GENERator: a long-context generative genomic foundation model.
  arXiv:2502.07272 (2025).
* Li Q et al. GENERator-v2: reconciling coarse tokenization with
  single-nucleotide resolution in genomic language modeling. bioRxiv (2026).
  doi:10.64898/2026.01.27.702015
* Zhou Z et al. DNABERT-2: efficient foundation model and benchmark for
  multi-species genome. ICLR 2024.
