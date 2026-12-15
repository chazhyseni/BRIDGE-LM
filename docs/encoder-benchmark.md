# Encoder comparison on the region benchmark

This page compares frozen encoders for fitting a probe on labelled regions. GENERator plus Borzoi is the strongest starting comparison by mean AUROC in five of the six feature/background comparisons, while no single encoder leads in every species. For enhancer candidates against G+C-matched background, AlphaGenome's unrounded mean is 0.003 higher; both means round to 0.84 in the table. AlphaGenome reads 262,144 bp rather than its 131,072 bp default.

### What was scored

Each row is a separately fitted frozen-encoder probe on sampled 500 bp tiles with promoter, accessible-chromatin or enhancer-candidate reference labels. Each fold leaves one species out for testing and another for validation; neither supplies probe-fitting labels. The panels contain 15 promoter species, 8 accessible-chromatin species and 6 enhancer-candidate species. These are sampled-region rankings, with G+C-matched and genomic backgrounds reported separately; whole-genome tile results are in [results.md](results.md).

The encoders share the sampled regions and folds, while their context, pre-training and read-outs differ as listed under [Exact models and settings](#configurations-and-artifact-binding). This compares complete frozen representations, not an isolated effect of encoder choice at fixed context. Human and mouse supplied functional training tracks to the dense trunks; leaving them out of probe fitting does not make them unseen encoder-training species. Fine-tuned detector results use adapted weights and a different fitting procedure, and are outside these tables.

Read results by [G+C-matched background](#gc-matched-background) or [genomic background](#genomic-background), then inspect [settings](#configurations-and-artifact-binding) and [checkpoint provenance](#exact-checkpoint-provenance). Row order is fixed across results tables, not a ranking. AUROC and precision are fractions from 0 to 1, higher is better. Species minima and maxima describe variation across species, not uncertainty intervals.

[Exact models and settings](#configurations-and-artifact-binding), including checkpoint provenance and relationships to bundled detectors, follow the results.

## G+C-matched background

Every learned representation listed has a higher mean promoter AUROC than `kmer` against G+C-matched background across the 15 test species. AUROC runs from 0 to 1, higher is better; the minimum and maximum are species values, not uncertainty intervals.

| Frozen encoder | Mean promoter AUROC | Minimum species AUROC | Maximum species AUROC |
| --- | ---: | ---: | ---: |
| `kmer` | 0.65 | 0.54 | 0.76 |
| `hyenadna-tiny-1k` | 0.70 | 0.56 | 0.84 |
| `hyenadna-small-32k` | 0.70 | 0.49 | 0.85 |
| `hyenadna-medium-160k` | 0.72 | 0.57 | 0.86 |
| `hyenadna-medium-450k` | 0.71 | 0.55 | 0.83 |
| `caduceus-ph-131k` | 0.73 | 0.52 | 0.85 |
| `nt-v2-500m` | 0.75 | 0.59 | 0.83 |
| `nt-v2-100m` | 0.75 | 0.61 | 0.86 |
| `caduceus-ps-131k` | 0.75 | 0.53 | 0.87 |
| `hyenadna-large-1m` | 0.72 | 0.43 | 0.85 |
| `nt-v2-250m` | 0.76 | 0.60 | 0.86 |
| `dnabert2` | 0.77 | 0.49 | 0.90 |
| `mutbert` | 0.77 | 0.49 | 0.87 |
| `evo2-7b` | 0.86 | 0.52 | 0.98 |
| `enformer` | 0.80 | 0.42 | 0.91 |
| `generator-v2-1.2b` | 0.87 | 0.57 | 0.96 |
| `generator-v2-3b` | 0.87 | 0.59 | 0.97 |
| `borzoi` | 0.83 | 0.48 | 0.94 |
| `alphagenome` | 0.83 | 0.43 | 0.96 |
| `generator-v2-1.2b+borzoi` | 0.89 | 0.56 | 0.98 |

Every learned representation listed has a higher mean accessible-chromatin AUROC than `kmer` against G+C-matched background across the 8 test species. AUROC runs from 0 to 1, higher is better; the minimum and maximum are species values, not uncertainty intervals.

| Frozen encoder | Mean accessible-chromatin AUROC | Minimum species AUROC | Maximum species AUROC |
| --- | ---: | ---: | ---: |
| `kmer` | 0.60 | 0.56 | 0.66 |
| `hyenadna-tiny-1k` | 0.70 | 0.61 | 0.81 |
| `hyenadna-small-32k` | 0.70 | 0.63 | 0.81 |
| `hyenadna-medium-160k` | 0.71 | 0.63 | 0.80 |
| `hyenadna-medium-450k` | 0.72 | 0.65 | 0.81 |
| `caduceus-ph-131k` | 0.71 | 0.64 | 0.83 |
| `nt-v2-500m` | 0.70 | 0.66 | 0.78 |
| `nt-v2-100m` | 0.72 | 0.68 | 0.84 |
| `caduceus-ps-131k` | 0.71 | 0.62 | 0.86 |
| `hyenadna-large-1m` | 0.74 | 0.65 | 0.82 |
| `nt-v2-250m` | 0.73 | 0.68 | 0.87 |
| `dnabert2` | 0.73 | 0.68 | 0.85 |
| `mutbert` | 0.72 | 0.61 | 0.87 |
| `evo2-7b` | 0.77 | 0.69 | 0.92 |
| `enformer` | 0.78 | 0.64 | 0.94 |
| `generator-v2-1.2b` | 0.77 | 0.65 | 0.88 |
| `generator-v2-3b` | 0.79 | 0.74 | 0.87 |
| `borzoi` | 0.82 | 0.71 | 0.95 |
| `alphagenome` | 0.82 | 0.70 | 0.96 |
| `generator-v2-1.2b+borzoi` | 0.84 | 0.70 | 0.95 |

Every learned representation listed has a higher mean enhancer-candidate AUROC than `kmer` against G+C-matched background across the 6 test species. AUROC runs from 0 to 1, higher is better; the minimum and maximum are species values, not uncertainty intervals.

| Frozen encoder | Mean enhancer-candidate AUROC | Minimum species AUROC | Maximum species AUROC |
| --- | ---: | ---: | ---: |
| `kmer` | 0.61 | 0.57 | 0.67 |
| `hyenadna-tiny-1k` | 0.62 | 0.53 | 0.67 |
| `hyenadna-small-32k` | 0.64 | 0.53 | 0.70 |
| `hyenadna-medium-160k` | 0.67 | 0.60 | 0.72 |
| `hyenadna-medium-450k` | 0.69 | 0.63 | 0.75 |
| `caduceus-ph-131k` | 0.67 | 0.63 | 0.73 |
| `nt-v2-500m` | 0.69 | 0.62 | 0.75 |
| `nt-v2-100m` | 0.67 | 0.56 | 0.73 |
| `caduceus-ps-131k` | 0.70 | 0.64 | 0.78 |
| `hyenadna-large-1m` | 0.70 | 0.66 | 0.74 |
| `nt-v2-250m` | 0.69 | 0.61 | 0.75 |
| `dnabert2` | 0.71 | 0.63 | 0.77 |
| `mutbert` | 0.72 | 0.65 | 0.79 |
| `evo2-7b` | 0.76 | 0.61 | 0.87 |
| `enformer` | 0.82 | 0.71 | 0.97 |
| `generator-v2-1.2b` | 0.78 | 0.69 | 0.83 |
| `generator-v2-3b` | 0.78 | 0.70 | 0.86 |
| `borzoi` | 0.83 | 0.66 | 0.97 |
| `alphagenome` | 0.84 | 0.67 | 0.97 |
| `generator-v2-1.2b+borzoi` | 0.84 | 0.70 | 0.98 |

Every listed encoder has a positive mean promoter AP difference from `kmer` on G+C-matched regions. AP is average precision; the column gives an absolute AP difference, encoder minus kmer, with positive values better. The count tallies positive point differences across 15 test species, not statistically resolved gains.

| Frozen encoder | Mean promoter AP difference: encoder minus kmer | Species with positive AP difference, count |
| --- | ---: | ---: |
| `hyenadna-tiny-1k` | +0.02 | 8 |
| `hyenadna-small-32k` | +0.04 | 11 |
| `hyenadna-medium-160k` | +0.06 | 13 |
| `hyenadna-medium-450k` | +0.04 | 12 |
| `caduceus-ph-131k` | +0.08 | 13 |
| `nt-v2-500m` | +0.08 | 14 |
| `nt-v2-100m` | +0.08 | 15 |
| `caduceus-ps-131k` | +0.09 | 13 |
| `hyenadna-large-1m` | +0.07 | 14 |
| `nt-v2-250m` | +0.09 | 14 |
| `dnabert2` | +0.12 | 14 |
| `mutbert` | +0.11 | 13 |
| `evo2-7b` | +0.22 | 14 |
| `enformer` | +0.15 | 14 |
| `generator-v2-1.2b` | +0.22 | 14 |
| `generator-v2-3b` | +0.22 | 14 |
| `borzoi` | +0.18 | 14 |
| `alphagenome` | +0.18 | 14 |
| `generator-v2-1.2b+borzoi` | +0.25 | 14 |

Every listed encoder has a positive mean accessible-chromatin AP difference from `kmer` on G+C-matched regions. AP is average precision; the column gives an absolute AP difference, encoder minus kmer, with positive values better. The count tallies positive point differences across 8 test species, not statistically resolved gains.

| Frozen encoder | Mean accessible-chromatin AP difference: encoder minus kmer | Species with positive AP difference, count |
| --- | ---: | ---: |
| `hyenadna-tiny-1k` | +0.10 | 7 |
| `hyenadna-small-32k` | +0.11 | 8 |
| `hyenadna-medium-160k` | +0.12 | 8 |
| `hyenadna-medium-450k` | +0.12 | 8 |
| `caduceus-ph-131k` | +0.12 | 8 |
| `nt-v2-500m` | +0.11 | 8 |
| `nt-v2-100m` | +0.13 | 8 |
| `caduceus-ps-131k` | +0.12 | 8 |
| `hyenadna-large-1m` | +0.14 | 8 |
| `nt-v2-250m` | +0.14 | 8 |
| `dnabert2` | +0.14 | 8 |
| `mutbert` | +0.12 | 8 |
| `evo2-7b` | +0.18 | 8 |
| `enformer` | +0.21 | 8 |
| `generator-v2-1.2b` | +0.18 | 8 |
| `generator-v2-3b` | +0.21 | 8 |
| `borzoi` | +0.24 | 8 |
| `alphagenome` | +0.24 | 8 |
| `generator-v2-1.2b+borzoi` | +0.26 | 8 |

Mean AP differences can conceal species-specific losses: HyenaDNA tiny has a negative mean difference even though some species improve. AP is average precision; the column gives an absolute AP difference, encoder minus kmer, with positive values better. The count tallies positive point differences across 6 test species, not statistically resolved gains.

| Frozen encoder | Mean enhancer-candidate AP difference: encoder minus kmer | Species with positive AP difference, count |
| --- | ---: | ---: |
| `hyenadna-tiny-1k` | −0.01 | 2 |
| `hyenadna-small-32k` | +0.02 | 5 |
| `hyenadna-medium-160k` | +0.05 | 5 |
| `hyenadna-medium-450k` | +0.07 | 5 |
| `caduceus-ph-131k` | +0.05 | 6 |
| `nt-v2-500m` | +0.08 | 6 |
| `nt-v2-100m` | +0.05 | 5 |
| `caduceus-ps-131k` | +0.07 | 6 |
| `hyenadna-large-1m` | +0.08 | 6 |
| `nt-v2-250m` | +0.07 | 6 |
| `dnabert2` | +0.10 | 6 |
| `mutbert` | +0.11 | 6 |
| `evo2-7b` | +0.14 | 5 |
| `enformer` | +0.21 | 6 |
| `generator-v2-1.2b` | +0.17 | 6 |
| `generator-v2-3b` | +0.18 | 6 |
| `borzoi` | +0.21 | 6 |
| `alphagenome` | +0.25 | 6 |
| `generator-v2-1.2b+borzoi` | +0.23 | 6 |

The mean and the species count answer different questions: a positive mean can coexist with losses in individual species. These AP differences compare G+C-matched sampled regions; the retained table does not specify AP prevalence. See the [region-benchmark protocol](protocol.md#sampled-ranking-and-region-benchmark) for its sampling construction.

## Genomic background

Every learned representation listed has a higher mean promoter AUROC than `kmer` against genomic background across the 15 test species. AUROC runs from 0 to 1, higher is better; the minimum and maximum are species values, not uncertainty intervals.

| Frozen encoder | Mean promoter AUROC | Minimum species AUROC | Maximum species AUROC |
| --- | ---: | ---: | ---: |
| `kmer` | 0.75 | 0.42 | 0.96 |
| `hyenadna-tiny-1k` | 0.77 | 0.41 | 0.97 |
| `hyenadna-small-32k` | 0.77 | 0.40 | 0.97 |
| `hyenadna-medium-160k` | 0.77 | 0.49 | 0.97 |
| `hyenadna-medium-450k` | 0.78 | 0.44 | 0.97 |
| `caduceus-ph-131k` | 0.80 | 0.40 | 0.97 |
| `nt-v2-500m` | 0.82 | 0.50 | 0.97 |
| `nt-v2-100m` | 0.83 | 0.46 | 0.97 |
| `caduceus-ps-131k` | 0.82 | 0.46 | 0.97 |
| `hyenadna-large-1m` | 0.78 | 0.45 | 0.97 |
| `nt-v2-250m` | 0.83 | 0.48 | 0.97 |
| `dnabert2` | 0.82 | 0.49 | 0.98 |
| `mutbert` | 0.82 | 0.42 | 0.97 |
| `evo2-7b` | 0.91 | 0.68 | 0.99 |
| `enformer` | 0.82 | 0.51 | 0.98 |
| `generator-v2-1.2b` | 0.91 | 0.71 | 0.98 |
| `generator-v2-3b` | 0.92 | 0.76 | 0.99 |
| `borzoi` | 0.86 | 0.61 | 0.99 |
| `alphagenome` | 0.86 | 0.57 | 0.99 |
| `generator-v2-1.2b+borzoi` | 0.93 | 0.76 | 0.99 |

Every learned representation listed has a higher mean accessible-chromatin AUROC than `kmer` against genomic background across the 8 test species. AUROC runs from 0 to 1, higher is better; the minimum and maximum are species values, not uncertainty intervals.

| Frozen encoder | Mean accessible-chromatin AUROC | Minimum species AUROC | Maximum species AUROC |
| --- | ---: | ---: | ---: |
| `kmer` | 0.68 | 0.50 | 0.74 |
| `hyenadna-tiny-1k` | 0.76 | 0.52 | 0.82 |
| `hyenadna-small-32k` | 0.76 | 0.54 | 0.82 |
| `hyenadna-medium-160k` | 0.77 | 0.56 | 0.83 |
| `hyenadna-medium-450k` | 0.77 | 0.55 | 0.84 |
| `caduceus-ph-131k` | 0.77 | 0.52 | 0.87 |
| `nt-v2-500m` | 0.76 | 0.58 | 0.82 |
| `nt-v2-100m` | 0.79 | 0.62 | 0.86 |
| `caduceus-ps-131k` | 0.77 | 0.57 | 0.88 |
| `hyenadna-large-1m` | 0.78 | 0.55 | 0.84 |
| `nt-v2-250m` | 0.79 | 0.65 | 0.89 |
| `dnabert2` | 0.79 | 0.61 | 0.88 |
| `mutbert` | 0.77 | 0.60 | 0.89 |
| `evo2-7b` | 0.83 | 0.72 | 0.92 |
| `enformer` | 0.80 | 0.65 | 0.96 |
| `generator-v2-1.2b` | 0.83 | 0.76 | 0.92 |
| `generator-v2-3b` | 0.85 | 0.79 | 0.90 |
| `borzoi` | 0.84 | 0.67 | 0.96 |
| `alphagenome` | 0.84 | 0.68 | 0.97 |
| `generator-v2-1.2b+borzoi` | 0.87 | 0.75 | 0.97 |

Every learned representation listed has a higher mean enhancer-candidate AUROC than `kmer` against genomic background across the 6 test species. AUROC runs from 0 to 1, higher is better; the minimum and maximum are species values, not uncertainty intervals.

| Frozen encoder | Mean enhancer-candidate AUROC | Minimum species AUROC | Maximum species AUROC |
| --- | ---: | ---: | ---: |
| `kmer` | 0.72 | 0.61 | 0.81 |
| `hyenadna-tiny-1k` | 0.77 | 0.64 | 0.86 |
| `hyenadna-small-32k` | 0.77 | 0.65 | 0.86 |
| `hyenadna-medium-160k` | 0.77 | 0.67 | 0.86 |
| `hyenadna-medium-450k` | 0.79 | 0.65 | 0.88 |
| `caduceus-ph-131k` | 0.79 | 0.65 | 0.87 |
| `nt-v2-500m` | 0.79 | 0.66 | 0.88 |
| `nt-v2-100m` | 0.79 | 0.65 | 0.87 |
| `caduceus-ps-131k` | 0.80 | 0.64 | 0.86 |
| `hyenadna-large-1m` | 0.80 | 0.70 | 0.87 |
| `nt-v2-250m` | 0.79 | 0.67 | 0.88 |
| `dnabert2` | 0.79 | 0.66 | 0.87 |
| `mutbert` | 0.81 | 0.65 | 0.88 |
| `evo2-7b` | 0.83 | 0.63 | 0.93 |
| `enformer` | 0.83 | 0.71 | 0.96 |
| `generator-v2-1.2b` | 0.83 | 0.69 | 0.90 |
| `generator-v2-3b` | 0.83 | 0.71 | 0.92 |
| `borzoi` | 0.86 | 0.70 | 0.97 |
| `alphagenome` | 0.85 | 0.72 | 0.97 |
| `generator-v2-1.2b+borzoi` | 0.87 | 0.70 | 0.97 |

For the highest-scoring 1% of sampled windows at reweighted 1% positive prevalence, the combined representation has the highest mean promoter and accessibility precision among these rows. This table switches from AUROC to precision, the fraction of selected windows labelled positive; values run from 0 to 1, higher is better. These are ranked windows, not merged genomic calls.

| Frozen encoder | Mean promoter top-1% precision; 15 species | Mean accessibility top-1% precision; 8 species | Mean enhancer-candidate top-1% precision; 6 species |
| --- | ---: | ---: | ---: |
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
| `alphagenome` | 0.35 | 0.25 | 0.25 |
| `generator-v2-1.2b+borzoi` | 0.43 | 0.27 | 0.24 |

The combined representation has the highest mean Pearson correlation between predicted and measured openness across the 8 accessibility species. Openness is the quantitative accessibility target. Pearson r measures linear association rather than a call probability or absolute calibration; it is unitless, with higher positive correlation better. Minimum and maximum r describe variation across species, not uncertainty intervals.

| Frozen encoder | Mean openness Pearson r | Minimum species r | Maximum species r |
| --- | ---: | ---: | ---: |
| `kmer` | 0.36 | 0.11 | 0.49 |
| `hyenadna-tiny-1k` | 0.33 | 0.13 | 0.50 |
| `hyenadna-small-32k` | 0.34 | 0.14 | 0.48 |
| `hyenadna-medium-160k` | 0.34 | 0.15 | 0.46 |
| `hyenadna-medium-450k` | 0.35 | 0.15 | 0.50 |
| `caduceus-ph-131k` | 0.39 | 0.17 | 0.55 |
| `nt-v2-500m` | 0.36 | 0.18 | 0.46 |
| `nt-v2-100m` | 0.34 | 0.21 | 0.45 |
| `caduceus-ps-131k` | 0.35 | 0.10 | 0.55 |
| `hyenadna-large-1m` | 0.36 | 0.23 | 0.51 |
| `nt-v2-250m` | 0.37 | 0.23 | 0.52 |
| `dnabert2` | 0.41 | 0.14 | 0.54 |
| `mutbert` | 0.38 | 0.16 | 0.51 |
| `evo2-7b` | 0.39 | 0.18 | 0.54 |
| `enformer` | 0.45 | 0.19 | 0.74 |
| `generator-v2-1.2b` | 0.46 | 0.29 | 0.59 |
| `generator-v2-3b` | 0.47 | 0.26 | 0.60 |
| `borzoi` | 0.47 | 0.14 | 0.76 |
| `alphagenome` | 0.52 | 0.28 | 0.79 |
| `generator-v2-1.2b+borzoi` | 0.53 | 0.32 | 0.70 |

The combined row uses raw concatenation and the final-layer/mean GENERator construction. The bundled `openness-generator-borzoi` file and historical layer-13/last-token construction are distinct fitted models. For per-species AUROC and top-1% precision of representations also used by bundled frozen probes, see the [probe comparison](probe-results.md#accuracy-on-held-out-species). That displayed breakdown covers those representations, rather than every encoder in these tables.

<a id="configurations-and-artifact-binding"></a>
## Exact models and settings

All rows use frozen weights and a new probe fit for each test species. They share sampled regions and folds, while their read-outs and context differ. These are refits, not scores of bundled coefficients or whole-genome scan behavior. Bundled frozen files exclude rat and mouse from coefficient fitting, use rat for validation and mouse for testing; region-benchmark folds rotate the test and validation species.

Window language models read only the scored tile, with `flank=0`. Their upstream maximum contexts in [encoders.md](encoders.md#window-encoders) are separate from these benchmark inputs. Mean pooling follows each encoder's special-token mask. RC average means the mean of separate forward and reverse-complement embeddings.

Each row below identifies the representation used in the results; exact checkpoint IDs and revisions are in the [provenance table](#exact-checkpoint-provenance).

| Benchmark encoder | Read-out | Input, bp | Strand rule | Relation to bundled detector |
| --- | --- | ---: | --- | --- |
| `kmer` | Canonical 6-mers | 500 | Strand-invariant | same representation as bundled `*-kmer`, probes refitted per species |
| `nt-v2-100m` | Final-layer mean | 500 | RC average | no bundled detector |
| `nt-v2-250m` | Final-layer mean | 500 | RC average | no bundled detector |
| `nt-v2-500m` | Final-layer mean | 500 | RC average | no bundled detector |
| `generator-v2-1.2b` | Final-layer mean | 500 | RC average | Frozen `*-generator`; fine-tuned settings differ below |
| `generator-v2-3b` | Final-layer mean | 500 | RC average | no bundled detector |
| `mutbert` | Final-layer mean | 500 | RC average | no bundled detector |
| `dnabert2` | Final-layer mean | 500 | RC average | same representation as bundled `*-dnabert2`, probes refitted per species |
| `hyenadna-tiny-1k` | Final-layer nucleotide mean, excluding SEP | 500 | RC average | no bundled detector |
| `hyenadna-small-32k` | Final-layer nucleotide mean, excluding SEP | 500 | RC average | no bundled detector |
| `hyenadna-medium-160k` | Final-layer nucleotide mean, excluding SEP | 500 | RC average | no bundled detector |
| `hyenadna-medium-450k` | Final-layer nucleotide mean, excluding SEP | 500 | RC average | no bundled detector |
| `hyenadna-large-1m` | Final-layer nucleotide mean, excluding SEP | 500 | RC average | no bundled detector |
| `caduceus-ps-131k` | Final-layer non-special-token mean | 500 | Folded strand channels; no second pass | no bundled detector |
| `caduceus-ph-131k` | Final-layer non-special-token mean | 500 | RC average | no bundled detector |
| `evo2-7b` | Mean of `blocks.28.mlp.l3`; registry layer default | 500 | RC average | no bundled detector; exact weight identity not verified |
| `enformer` | Window-mean trunk bins; default trunk | 196,608 | Given strand | no bundled detector |
| `borzoi` | Window-mean trunk bins; default trunk | 524,288 | Given strand | Same trunk; different scan pooling and alignment, as described below |
| `alphagenome` | Window-mean trunk bins | 262,144 | Given strand | no bundled detector; exact weight identity not verified |
| `generator-v2-1.2b+borzoi` | Final-layer mean GENERator joined to window-mean Borzoi bins | Component inputs above | Each component uses its rule above | Same component specifications as `*-generator-borzoi`; different historical tile-probe settings below |

AlphaGenome uses 128 bp trunk bins and a 262,144 bp input here, rather than the 131,072 bp registry default. Dense inputs are centered on sampled regions; crop positions need not match a whole-chromosome scan's core grid. Every bin overlapping the scored 500 bp window enters benchmark pooling. Bundled Borzoi scans instead average 16 neighboring bins, with fewer at core edges, and emit a score every 32 bp; those scan results are measured separately.

The GENERator rows use final-layer mean pooling, with no flank, and do not use the separate `generator-v2-1.2b.layer13_last` cache. Fine-tuned `*-generator-ft` detectors use layer 13, last-token pooling, a 500 bp flank and adapted weights. The historical combined genome-tile probes also use layer-13/last-token settings rather than this benchmark's component settings. Evo 2 uses its registry default here, not the layer-26 genome-tile comparison.

Concatenation joins the two vectors end to end without rescaling, matching the package representation. Dimension-scaled concatenation was evaluated separately. Matching component settings still leaves label tables, learned coefficients and scan behavior distinct.

`gena-lm-large-t2t`, `omni-dna-1b`, `lucaone` and `plantcaduceus-l32` have no row in this benchmark; their separately reported comparisons use other panels or protocols.

### Exact checkpoint provenance

Recorded model IDs, revisions, read-outs and strand settings agree with the [registry entries](../bridge/encoders/registry.py); the AlphaGenome input-length exception is listed above. Evo 2 and AlphaGenome have no recorded weight revision or checkpoint hash, so exact weight identity is not verified.

| Benchmark encoder | Model ID and recorded revision |
| --- | --- |
| `kmer` | no checkpoint |
| `nt-v2-100m` | `InstaDeepAI/nucleotide-transformer-v2-100m-multi-species` @ `f34324c6fde36a4f635f0f1f06cac5d25acd6798` |
| `nt-v2-250m` | `InstaDeepAI/nucleotide-transformer-v2-250m-multi-species` @ `c0f0359229f36ff6bc3a021247eefe0a9c344bd1` |
| `nt-v2-500m` | `InstaDeepAI/nucleotide-transformer-v2-500m-multi-species` @ `06615c1660c892fc199840c18123f8385b3542a8` |
| `generator-v2-1.2b` | `GenerTeam/GENERator-v2-eukaryote-1.2b-base` @ `c41b0018da9ee13b9e96ee54647de8da381ccd72` |
| `generator-v2-3b` | `GenerTeam/GENERator-v2-eukaryote-3b-base` @ `7dc01bccce5b65e15141170538afdc2ff09d8dde` |
| `mutbert` | `JadenLong/MutBERT` @ `b68d8d6c9ccd8167639b25fb979cbd39a5c5c60c` |
| `dnabert2` | `zhihan1996/DNABERT-2-117M` @ `d064dece8a8b41d9fb8729fbe3435278786931f1` |
| `hyenadna-tiny-1k` | `LongSafari/hyenadna-tiny-1k-seqlen-hf` @ `e8c1effa8673814e257e627d2e1eda9ea5a373f6` |
| `hyenadna-small-32k` | `LongSafari/hyenadna-small-32k-seqlen-hf` @ `8fe770c78eb13fe33bf81501612faeddf4d6f331` |
| `hyenadna-medium-160k` | `LongSafari/hyenadna-medium-160k-seqlen-hf` @ `7ebf71773d22c0ede2cc55cb2be15ee8c289e1ce` |
| `hyenadna-medium-450k` | `LongSafari/hyenadna-medium-450k-seqlen-hf` @ `42dedd4d374eac0fb8168549e546a3472fbd27ae` |
| `hyenadna-large-1m` | `LongSafari/hyenadna-large-1m-seqlen-hf` @ `0a629abf9c7f85b4ec9aa6a1aefa3adcf1907446` |
| `caduceus-ps-131k` | `kuleshov-group/caduceus-ps_seqlen-131k_d_model-256_n_layer-16` @ `d89eeb853136ea64da7feb3d0c8e909771b17ae6` |
| `caduceus-ph-131k` | `kuleshov-group/caduceus-ph_seqlen-131k_d_model-256_n_layer-16` @ `b0477522ac5d044ad03578aa724ec8e4bdbd405b` |
| `evo2-7b` | package model `evo2_7b`; no weight revision or checkpoint hash recorded |
| `enformer` | `EleutherAI/enformer-official-rough` @ `affe5713ae9017460706a44108289b13c5fee16c` |
| `borzoi` | `johahi/borzoi-replicate-0` @ `521db103372769581b8d1d616e6a3b496da490c5` |
| `alphagenome` | package model `all_folds`, organism `human`; no weight revision or checkpoint hash recorded |
| `generator-v2-1.2b+borzoi` | raw concatenation of the GENERator 1.2B and Borzoi checkpoints above |
