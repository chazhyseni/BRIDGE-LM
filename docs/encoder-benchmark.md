# Encoder comparison on the region benchmark

Which frozen representation gives the best probe on the measured species panels? No single encoder leads in every species. Among the rows below, raw concatenation of GENERator and Borzoi has the highest mean AUROC in five of the six feature/background comparisons. AlphaGenome is 0.003 higher for enhancer candidates against G+C-matched background, using a 262,144 bp input rather than its 131,072 bp default. These are comparisons of separately fitted region probes, not measured accuracy of the bundled detector files.

Frozen-encoder probes were compared on identical left-out species and 500 bp scored windows ([protocol.md](protocol.md#sampled-ranking-and-region-benchmark)). Each fold leaves one species out for testing and another for validation; neither contributes to probe fitting. These are ranking tests on sampled windows, not the genome-tile evaluation of [results.md](results.md). The [configuration table](#configurations-and-artifact-binding) binds every row to its cached representation and distinguishes it from registry defaults and bundled detectors.

## Configurations and artifact binding

Model IDs and revisions below are recorded in the benchmark embedding receipts and agree with the corresponding [registry entries](../bridge/encoders/registry.py), except the explicitly different AlphaGenome input length. “RC average” means separate forward and reverse-complement embeddings are averaged. Window language models read only the 500 bp scored sequence, with `flank=0`; the maximum supported contexts in [encoders.md](encoders.md#window-encoders) are not the benchmark input lengths. Mean pooling follows the encoder implementation's special-token mask.

| Benchmark row | Model ID and recorded revision | Read-out, context and strand handling | Relation to bundled files |
| --- | --- | --- | --- |
| `kmer` | no checkpoint | canonical 6-mers, 500 bp; strand-invariant | same representation as bundled `*-kmer`, probes refitted per species |
| `nt-v2-100m` | `InstaDeepAI/nucleotide-transformer-v2-100m-multi-species` @ `f34324c6fde36a4f635f0f1f06cac5d25acd6798` | final layer, mean, 500 bp, RC average; registry default | no bundled detector |
| `nt-v2-250m` | `InstaDeepAI/nucleotide-transformer-v2-250m-multi-species` @ `c0f0359229f36ff6bc3a021247eefe0a9c344bd1` | final layer, mean, 500 bp, RC average; registry default | no bundled detector |
| `nt-v2-500m` | `InstaDeepAI/nucleotide-transformer-v2-500m-multi-species` @ `06615c1660c892fc199840c18123f8385b3542a8` | final layer, mean, 500 bp, RC average; registry default | no bundled detector |
| `generator-v2-1.2b` | `GenerTeam/GENERator-v2-eukaryote-1.2b-base` @ `c41b0018da9ee13b9e96ee54647de8da381ccd72` | final layer, mean, 500 bp, RC average; registry default | frozen `*-generator` representation; not `*-generator-ft` (layer 13, last token, 500 bp flank, adapted weights) |
| `generator-v2-3b` | `GenerTeam/GENERator-v2-eukaryote-3b-base` @ `7dc01bccce5b65e15141170538afdc2ff09d8dde` | final layer, mean, 500 bp, RC average; registry default | no bundled detector |
| `mutbert` | `JadenLong/MutBERT` @ `b68d8d6c9ccd8167639b25fb979cbd39a5c5c60c` | final layer, mean, 500 bp, RC average; registry default | no bundled detector |
| `dnabert2` | `zhihan1996/DNABERT-2-117M` @ `d064dece8a8b41d9fb8729fbe3435278786931f1` | final layer, mean, 500 bp, RC average; registry default | same representation as bundled `*-dnabert2`, probes refitted per species |
| `hyenadna-tiny-1k` | `LongSafari/hyenadna-tiny-1k-seqlen-hf` @ `e8c1effa8673814e257e627d2e1eda9ea5a373f6` | final layer, nucleotide mean excluding SEP, 500 bp, RC average; registry default | no bundled detector |
| `hyenadna-small-32k` | `LongSafari/hyenadna-small-32k-seqlen-hf` @ `8fe770c78eb13fe33bf81501612faeddf4d6f331` | final layer, nucleotide mean excluding SEP, 500 bp, RC average; registry default | no bundled detector |
| `hyenadna-medium-160k` | `LongSafari/hyenadna-medium-160k-seqlen-hf` @ `7ebf71773d22c0ede2cc55cb2be15ee8c289e1ce` | final layer, nucleotide mean excluding SEP, 500 bp, RC average; registry default | no bundled detector |
| `hyenadna-medium-450k` | `LongSafari/hyenadna-medium-450k-seqlen-hf` @ `42dedd4d374eac0fb8168549e546a3472fbd27ae` | final layer, nucleotide mean excluding SEP, 500 bp, RC average; registry default | no bundled detector |
| `hyenadna-large-1m` | `LongSafari/hyenadna-large-1m-seqlen-hf` @ `0a629abf9c7f85b4ec9aa6a1aefa3adcf1907446` | final layer, nucleotide mean excluding SEP, 500 bp, RC average; registry default | no bundled detector |
| `caduceus-ps-131k` | `kuleshov-group/caduceus-ps_seqlen-131k_d_model-256_n_layer-16` @ `d89eeb853136ea64da7feb3d0c8e909771b17ae6` | final layer, non-special-token mean, 500 bp, folded strand channels without a second pass; registry default | no bundled detector |
| `caduceus-ph-131k` | `kuleshov-group/caduceus-ph_seqlen-131k_d_model-256_n_layer-16` @ `b0477522ac5d044ad03578aa724ec8e4bdbd405b` | final layer, non-special-token mean, 500 bp, RC average; registry default | no bundled detector |
| `evo2-7b` | package model `evo2_7b`; no weight revision or checkpoint hash recorded | `blocks.28.mlp.l3`, mean, 500 bp, RC average; registry layer default, not the layer-26 genome-tile comparison | no bundled detector; exact weight identity not verified |
| `enformer` | `EleutherAI/enformer-official-rough` @ `affe5713ae9017460706a44108289b13c5fee16c` | trunk bins averaged across 500 bp, 196,608 bp input, given strand; default trunk | no bundled detector |
| `borzoi` | `johahi/borzoi-replicate-0` @ `521db103372769581b8d1d616e6a3b496da490c5` | trunk bins averaged across 500 bp, 524,288 bp input, given strand; default trunk | bundled `*-borzoi` uses the same trunk but emits a score every 32 bp after fixed 16-bin pooling, with fewer bins at core edges; window alignment differs |
| `alphagenome` (262,144 bp) | package model `all_folds`, organism `human`; no weight revision or checkpoint hash recorded | 128 bp trunk bins averaged across 500 bp, given strand; **262,144 bp input, not the 131,072 bp registry default** | no bundled detector; exact weight identity not verified |
| `generator-v2-1.2b+borzoi` | raw concatenation of the GENERator 1.2B and Borzoi checkpoints above | final-layer mean/no-flank GENERator plus window-mean Borzoi bins; component strand handling as above | same component specs as bundled `*-generator-borzoi`; not the layer-13/last-token probe pair in the genome-tile comparison |

The GENERator rows here do not use the separate `generator-v2-1.2b.layer13_last` cache. The combined rows use plain concatenation, matching the package's representation, not the separately evaluated dimension-scaled concatenation. Dense benchmark inputs are centered on sampled regions; their crop positions need not match a whole-chromosome scan's core grid. Benchmark pooling includes every bin overlapping a 500 bp window. Bundled Borzoi scan pooling instead uses 16 neighboring bins, with fewer at core edges, and emits a score every 32 bp. A region-probe score is not a measurement of that scan procedure.

All rows use frozen weights and refit their probe for each left-out species; none scores the bundled probe file itself. Matching encoder settings does not establish matching label tables, learned probe coefficients or scan behavior. Bundled frozen files exclude rat and mouse from coefficient fitting but use rat for validation and mouse for testing. Region-benchmark folds instead rotate the test and validation species. Fine-tuned detector results use adapted weights and a different fitting procedure and are not entries in these tables.

`gena-lm-large-t2t`, `omni-dna-1b`, `lucaone` and `plantcaduceus-l32` are not rows of this benchmark. Their separate comparisons, where reported, must not be read as measurements of this same panel and protocol.

## G+C-matched background

Rows give separately refitted frozen-probe means and minimum–maximum AUROC across 15 promoter species, 8 accessible-chromatin species and 6 enhancer-candidate species. Interpret each row using the [configuration and artifact binding](#configurations-and-artifact-binding) above.

| Encoder | Promoter | Accessible chromatin | Enhancer candidate |
| --- | --- | --- | --- |
| `kmer` | 0.65 (0.54–0.76) | 0.60 (0.56–0.66) | 0.61 (0.57–0.67) |
| `hyenadna-tiny-1k` | 0.70 (0.56–0.84) | 0.70 (0.61–0.81) | 0.62 (0.53–0.67) |
| `hyenadna-small-32k` | 0.70 (0.49–0.85) | 0.70 (0.63–0.81) | 0.64 (0.53–0.70) |
| `hyenadna-medium-160k` | 0.72 (0.57–0.86) | 0.71 (0.63–0.80) | 0.67 (0.60–0.72) |
| `hyenadna-medium-450k` | 0.71 (0.55–0.83) | 0.72 (0.65–0.81) | 0.69 (0.63–0.75) |
| `caduceus-ph-131k` | 0.73 (0.52–0.85) | 0.71 (0.64–0.83) | 0.67 (0.63–0.73) |
| `nt-v2-500m` | 0.75 (0.59–0.83) | 0.70 (0.66–0.78) | 0.69 (0.62–0.75) |
| `nt-v2-100m` | 0.75 (0.61–0.86) | 0.72 (0.68–0.84) | 0.67 (0.56–0.73) |
| `caduceus-ps-131k` | 0.75 (0.53–0.87) | 0.71 (0.62–0.86) | 0.70 (0.64–0.78) |
| `hyenadna-large-1m` | 0.72 (0.43–0.85) | 0.74 (0.65–0.82) | 0.70 (0.66–0.74) |
| `nt-v2-250m` | 0.76 (0.60–0.86) | 0.73 (0.68–0.87) | 0.69 (0.61–0.75) |
| `dnabert2` | 0.77 (0.49–0.90) | 0.73 (0.68–0.85) | 0.71 (0.63–0.77) |
| `mutbert` | 0.77 (0.49–0.87) | 0.72 (0.61–0.87) | 0.72 (0.65–0.79) |
| `evo2-7b` | 0.86 (0.52–0.98) | 0.77 (0.69–0.92) | 0.76 (0.61–0.87) |
| `enformer` | 0.80 (0.42–0.91) | 0.78 (0.64–0.94) | 0.82 (0.71–0.97) |
| `generator-v2-1.2b` | 0.87 (0.57–0.96) | 0.77 (0.65–0.88) | 0.78 (0.69–0.83) |
| `generator-v2-3b` | 0.87 (0.59–0.97) | 0.79 (0.74–0.87) | 0.78 (0.70–0.86) |
| `borzoi` | 0.83 (0.48–0.94) | 0.82 (0.71–0.95) | 0.83 (0.66–0.97) |
| `alphagenome` (262,144 bp input) | 0.83 (0.43–0.96) | 0.82 (0.70–0.96) | 0.84 (0.67–0.97) |
| `generator-v2-1.2b+borzoi` | 0.89 (0.56–0.98) | 0.84 (0.70–0.95) | 0.84 (0.70–0.98) |

For promoters on the G+C-matched region benchmark, rows give each encoder's mean AP gain over `kmer` and the number of held-out species with a gain.

| Encoder | Mean AP gain | Species with gain |
| --- | ---: | ---: |
| `hyenadna-tiny-1k` | +0.02 | 8/15 |
| `hyenadna-small-32k` | +0.04 | 11/15 |
| `hyenadna-medium-160k` | +0.06 | 13/15 |
| `hyenadna-medium-450k` | +0.04 | 12/15 |
| `caduceus-ph-131k` | +0.08 | 13/15 |
| `nt-v2-500m` | +0.08 | 14/15 |
| `nt-v2-100m` | +0.08 | 15/15 |
| `caduceus-ps-131k` | +0.09 | 13/15 |
| `hyenadna-large-1m` | +0.07 | 14/15 |
| `nt-v2-250m` | +0.09 | 14/15 |
| `dnabert2` | +0.12 | 14/15 |
| `mutbert` | +0.11 | 13/15 |
| `evo2-7b` | +0.22 | 14/15 |
| `enformer` | +0.15 | 14/15 |
| `generator-v2-1.2b` | +0.22 | 14/15 |
| `generator-v2-3b` | +0.22 | 14/15 |
| `borzoi` | +0.18 | 14/15 |
| `alphagenome` (262,144 bp input) | +0.18 | 14/15 |
| `generator-v2-1.2b+borzoi` | +0.25 | 14/15 |

For accessible chromatin on the G+C-matched region benchmark, rows give each encoder's mean AP gain over `kmer` and the number of held-out species with a gain.

| Encoder | Mean AP gain | Species with gain |
| --- | ---: | ---: |
| `hyenadna-tiny-1k` | +0.10 | 7/8 |
| `hyenadna-small-32k` | +0.11 | 8/8 |
| `hyenadna-medium-160k` | +0.12 | 8/8 |
| `hyenadna-medium-450k` | +0.12 | 8/8 |
| `caduceus-ph-131k` | +0.12 | 8/8 |
| `nt-v2-500m` | +0.11 | 8/8 |
| `nt-v2-100m` | +0.13 | 8/8 |
| `caduceus-ps-131k` | +0.12 | 8/8 |
| `hyenadna-large-1m` | +0.14 | 8/8 |
| `nt-v2-250m` | +0.14 | 8/8 |
| `dnabert2` | +0.14 | 8/8 |
| `mutbert` | +0.12 | 8/8 |
| `evo2-7b` | +0.18 | 8/8 |
| `enformer` | +0.21 | 8/8 |
| `generator-v2-1.2b` | +0.18 | 8/8 |
| `generator-v2-3b` | +0.21 | 8/8 |
| `borzoi` | +0.24 | 8/8 |
| `alphagenome` (262,144 bp input) | +0.24 | 8/8 |
| `generator-v2-1.2b+borzoi` | +0.26 | 8/8 |

For enhancer candidates on the G+C-matched region benchmark, rows give each encoder's mean AP gain over `kmer` and the number of held-out species with a gain.

| Encoder | Mean AP gain | Species with gain |
| --- | ---: | ---: |
| `hyenadna-tiny-1k` | −0.01 | 2/6 |
| `hyenadna-small-32k` | +0.02 | 5/6 |
| `hyenadna-medium-160k` | +0.05 | 5/6 |
| `hyenadna-medium-450k` | +0.07 | 5/6 |
| `caduceus-ph-131k` | +0.05 | 6/6 |
| `nt-v2-500m` | +0.08 | 6/6 |
| `nt-v2-100m` | +0.05 | 5/6 |
| `caduceus-ps-131k` | +0.07 | 6/6 |
| `hyenadna-large-1m` | +0.08 | 6/6 |
| `nt-v2-250m` | +0.07 | 6/6 |
| `dnabert2` | +0.10 | 6/6 |
| `mutbert` | +0.11 | 6/6 |
| `evo2-7b` | +0.14 | 5/6 |
| `enformer` | +0.21 | 6/6 |
| `generator-v2-1.2b` | +0.17 | 6/6 |
| `generator-v2-3b` | +0.18 | 6/6 |
| `borzoi` | +0.21 | 6/6 |
| `alphagenome` (262,144 bp input) | +0.25 | 6/6 |
| `generator-v2-1.2b+borzoi` | +0.23 | 6/6 |

A positive mean gain does not mean a gain in every species. The dense trunks' human and mouse functional-track training means those species are not absent from encoder training, even when they are excluded from probe fitting. These tables do not establish unseen-species encoder generalization for human or mouse.

## Genomic background

No single encoder has the highest AUROC in every species. Rows give separately refitted frozen-probe means and minimum–maximum AUROC against genomic background on the same 15, 8 and 6 species panels, using the [configurations above](#configurations-and-artifact-binding).

| Encoder | Promoter | Accessible chromatin | Enhancer candidate |
| --- | --- | --- | --- |
| `kmer` | 0.75 (0.42–0.96) | 0.68 (0.50–0.74) | 0.72 (0.61–0.81) |
| `hyenadna-tiny-1k` | 0.77 (0.41–0.97) | 0.76 (0.52–0.82) | 0.77 (0.64–0.86) |
| `hyenadna-small-32k` | 0.77 (0.40–0.97) | 0.76 (0.54–0.82) | 0.77 (0.65–0.86) |
| `hyenadna-medium-160k` | 0.77 (0.49–0.97) | 0.77 (0.56–0.83) | 0.77 (0.67–0.86) |
| `hyenadna-medium-450k` | 0.78 (0.44–0.97) | 0.77 (0.55–0.84) | 0.79 (0.65–0.88) |
| `caduceus-ph-131k` | 0.80 (0.40–0.97) | 0.77 (0.52–0.87) | 0.79 (0.65–0.87) |
| `nt-v2-500m` | 0.82 (0.50–0.97) | 0.76 (0.58–0.82) | 0.79 (0.66–0.88) |
| `nt-v2-100m` | 0.83 (0.46–0.97) | 0.79 (0.62–0.86) | 0.79 (0.65–0.87) |
| `caduceus-ps-131k` | 0.82 (0.46–0.97) | 0.77 (0.57–0.88) | 0.80 (0.64–0.86) |
| `hyenadna-large-1m` | 0.78 (0.45–0.97) | 0.78 (0.55–0.84) | 0.80 (0.70–0.87) |
| `nt-v2-250m` | 0.83 (0.48–0.97) | 0.79 (0.65–0.89) | 0.79 (0.67–0.88) |
| `dnabert2` | 0.82 (0.49–0.98) | 0.79 (0.61–0.88) | 0.79 (0.66–0.87) |
| `mutbert` | 0.82 (0.42–0.97) | 0.77 (0.60–0.89) | 0.81 (0.65–0.88) |
| `evo2-7b` | 0.91 (0.68–0.99) | 0.83 (0.72–0.92) | 0.83 (0.63–0.93) |
| `enformer` | 0.82 (0.51–0.98) | 0.80 (0.65–0.96) | 0.83 (0.71–0.96) |
| `generator-v2-1.2b` | 0.91 (0.71–0.98) | 0.83 (0.76–0.92) | 0.83 (0.69–0.90) |
| `generator-v2-3b` | 0.92 (0.76–0.99) | 0.85 (0.79–0.90) | 0.83 (0.71–0.92) |
| `borzoi` | 0.86 (0.61–0.99) | 0.84 (0.67–0.96) | 0.86 (0.70–0.97) |
| `alphagenome` (262,144 bp input) | 0.86 (0.57–0.99) | 0.84 (0.68–0.97) | 0.85 (0.72–0.97) |
| `generator-v2-1.2b+borzoi` | 0.93 (0.76–0.99) | 0.87 (0.75–0.97) | 0.87 (0.70–0.97) |

For the same genomic-background benchmark and species panels, rows give mean precision among the highest-scoring 1% of windows after reweighting to 1% positive prevalence. These are ranked windows, not merged genomic calls.

| Encoder | Promoter | Accessible chromatin | Enhancer candidate |
| --- | --- | --- | --- |
| `kmer` | 0.22 | 0.05 | 0.06 |
| `hyenadna-tiny-1k` | 0.22 | 0.09 | 0.05 |
| `hyenadna-small-32k` | 0.21 | 0.09 | 0.07 |
| `hyenadna-medium-160k` | 0.22 | 0.10 | 0.07 |
| `hyenadna-medium-450k` | 0.21 | 0.10 | 0.07 |
| `caduceus-ph-131k` | 0.24 | 0.12 | 0.09 |
| `nt-v2-500m` | 0.25 | 0.09 | 0.08 |
| `nt-v2-100m` | 0.25 | 0.12 | 0.07 |
| `caduceus-ps-131k` | 0.25 | 0.12 | 0.09 |
| `hyenadna-large-1m` | 0.23 | 0.12 | 0.06 |
| `nt-v2-250m` | 0.25 | 0.10 | 0.08 |
| `dnabert2` | 0.28 | 0.12 | 0.09 |
| `mutbert` | 0.26 | 0.10 | 0.09 |
| `evo2-7b` | 0.40 | 0.15 | 0.16 |
| `enformer` | 0.26 | 0.16 | 0.18 |
| `generator-v2-1.2b` | 0.38 | 0.16 | 0.13 |
| `generator-v2-3b` | 0.41 | 0.16 | 0.16 |
| `borzoi` | 0.35 | 0.23 | 0.19 |
| `alphagenome` (262,144 bp input) | 0.35 | 0.25 | 0.25 |
| `generator-v2-1.2b+borzoi` | 0.43 | 0.27 | 0.24 |

For the region benchmark's 8 accessibility species, rows give Pearson correlation between predicted and measured openness, as mean and minimum–maximum; openness is the quantitative accessibility target, not a call probability.

| Encoder | Openness Pearson |
| --- | --- |
| `kmer` | 0.36 (0.11–0.49) |
| `hyenadna-tiny-1k` | 0.33 (0.13–0.50) |
| `hyenadna-small-32k` | 0.34 (0.14–0.48) |
| `hyenadna-medium-160k` | 0.34 (0.15–0.46) |
| `hyenadna-medium-450k` | 0.35 (0.15–0.50) |
| `caduceus-ph-131k` | 0.39 (0.17–0.55) |
| `nt-v2-500m` | 0.36 (0.18–0.46) |
| `nt-v2-100m` | 0.34 (0.21–0.45) |
| `caduceus-ps-131k` | 0.35 (0.10–0.55) |
| `hyenadna-large-1m` | 0.36 (0.23–0.51) |
| `nt-v2-250m` | 0.37 (0.23–0.52) |
| `dnabert2` | 0.41 (0.14–0.54) |
| `mutbert` | 0.38 (0.16–0.51) |
| `evo2-7b` | 0.39 (0.18–0.54) |
| `enformer` | 0.45 (0.19–0.74) |
| `generator-v2-1.2b` | 0.46 (0.29–0.59) |
| `generator-v2-3b` | 0.47 (0.26–0.60) |
| `borzoi` | 0.47 (0.14–0.76) |
| `alphagenome` (262,144 bp input) | 0.52 (0.28–0.79) |
| `generator-v2-1.2b+borzoi` | 0.53 (0.32–0.70) |

The combined frozen representation has the highest mean openness correlation among these rows. This is the raw-concatenation, final-layer/mean GENERator construction with refitted probes, not a measurement of the bundled `openness-generator-borzoi` file or the layer-13/last-token construction. Per-species AUROC and top-1% precision for representations also used by bundled frozen probes are in the [probe comparison](probe-results.md#accuracy-on-held-out-species).
