# Encoder comparison on the region benchmark

Which frozen encoder gives the best probe for each feature? No single encoder leads in every species. The combined GENERator and Borzoi encoder has the highest mean in every comparison except enhancer candidates against G+C-matched background, where AlphaGenome is 0.003 higher; dense trunks lead in the mammals they were trained on or near, and GENERator-v2 or Evo 2 leads in most other species. The conclusions drawn from these tables, and the decision they support, are in [design-evidence.md](design-evidence.md#region-benchmark).

Frozen-encoder probes were compared on identical held-out species and windows ([protocol.md](protocol.md#sampled-ranking-and-region-benchmark)). These are ranking tests on sampled windows, not the genome-tile evaluation of [results.md](results.md). Unless stated otherwise, language models use the final layer with mean pooling. Evo 2 uses its authors' intermediate embedding layer; dense trunks use the mean of bins over the window. The combined encoder concatenates its two parts under one probe.

## G+C-matched background

Prefer GENERator or dense trunks over the composition probe on most species under G+C matching. Rows give encoder means and minimum–maximum AUROC across 15 promoter species, 8 accessible-chromatin species and 6 enhancer-candidate species.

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
| `alphagenome` | 0.83 (0.43–0.96) | 0.82 (0.70–0.96) | 0.84 (0.67–0.97) |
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
| `alphagenome` | +0.18 | 14/15 |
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
| `alphagenome` | +0.24 | 8/8 |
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
| `alphagenome` | +0.25 | 6/6 |
| `generator-v2-1.2b+borzoi` | +0.23 | 6/6 |

A positive mean gain does not mean a gain in every species. Human and mouse results for dense trunks are not blind tests because their pre-training used functional tracks from those species.

## Genomic background

Choose the representation for the target feature and genome: no single encoder has the highest AUROC in every species. Rows give encoder means and minimum–maximum AUROC against genomic background on the same 15, 8 and 6 species panels.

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
| `alphagenome` | 0.86 (0.57–0.99) | 0.84 (0.68–0.97) | 0.85 (0.72–0.97) |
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
| `alphagenome` | 0.35 | 0.25 | 0.25 |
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
| `alphagenome` | 0.52 (0.28–0.79) |
| `generator-v2-1.2b+borzoi` | 0.53 (0.32–0.70) |

The combined encoder has the highest mean openness correlation. Per-species AUROC and top-1% precision for encoders with bundled probes are in the [probe comparison](probe-results.md#accuracy-on-held-out-species).
