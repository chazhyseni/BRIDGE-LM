# Bundled probes: ranking tests and chromosome scans

What do these tests measure? They measure ranking on element-centred reference tables and interval calls in chromosome scans for bundled probes or matched probes with the tested species held out. They do not measure the genome-wide tile-ranking task of [results.md](results.md#summary), which scores every eligible tile at genomic prevalence.

- [Ranking on held-out species](#accuracy-on-held-out-species)
- [Base-composition controls](#how-much-is-base-composition)
- [Chromosome scans](#scans-of-a-held-out-chromosome)

## Accuracy on held-out species

How well do probes rank element-centred windows in species left out of probe fitting? The tables compare frozen encoders on that ranking task.

`bridge crossval --by species` holds each species out and rotates the threshold and regularisation species among the others. These tests use the region benchmark; grass rows instead use grass test tables, include grasses in training and have no Borzoi embeddings. Human and mouse are not unseen species for Borzoi.

Top-1% precision means precision among the highest-scoring 1% of windows at 1% positive prevalence; the random level is 0.01. The ranking needs no transferred threshold, as `bridge scan --call-fraction 0.01` aims to do. AUROC permits literature comparisons but is insensitive to scan false positives ([evaluation](methodology.md#evaluation-measures)).

With 1,500 background windows per species, top-1% precision has uncertainty of ±0.1 or more. Differences between neighbouring cells are not resolved. The 1% prevalence setting suits mammals but understates precision in compact genomes.

Promoters: the rows give AUROC by held-out species and frozen encoder on the region benchmark.

| Species | `kmer` | `dnabert2` | `generator` | `borzoi` | `generator-borzoi` |
| --- | --- | --- | --- | --- | --- |
| human | 0.89 | 0.95 | 0.95 | 0.97 | 0.97 |
| macaque | 0.93 | 0.97 | 0.98 | 0.98 | 0.99 |
| mouse | 0.89 | 0.93 | 0.94 | 0.95 | 0.96 |
| rat | 0.91 | 0.96 | 0.98 | 0.98 | 0.99 |
| dog | 0.90 | 0.94 | 0.98 | 0.97 | 0.99 |
| chicken | 0.96 | 0.98 | 0.98 | 0.99 | 0.99 |
| zebrafish | 0.77 | 0.88 | 0.98 | 0.96 | 0.98 |
| fruit fly | 0.59 | 0.70 | 0.83 | 0.80 | 0.89 |
| honeybee | 0.42 | 0.49 | 0.72 | 0.61 | 0.78 |
| *C. elegans* | 0.61 | 0.74 | 0.84 | 0.81 | 0.88 |
| *Arabidopsis* | 0.66 | 0.73 | 0.92 | 0.82 | 0.93 |
| maize | 0.80 | 0.93 | 0.94 | 0.93 | 0.96 |
| budding yeast | 0.62 | 0.81 | 0.94 | 0.72 | 0.94 |
| fission yeast | 0.61 | 0.77 | 0.90 | 0.76 | 0.92 |
| *P. falciparum* | 0.65 | 0.49 | 0.71 | 0.68 | 0.76 |

Human and mouse results for Borzoi-based probes include species used in trunk training.

Promoters: the rows give top-1% precision at 1% prevalence by held-out species and frozen encoder on the region benchmark.

| Species | `kmer` | `dnabert2` | `generator` | `borzoi` | `generator-borzoi` |
| --- | --- | --- | --- | --- | --- |
| human | 0.47 | 0.55 | 0.60 | 0.67 | 0.71 |
| macaque | 0.59 | 0.67 | 0.72 | 0.78 | 0.71 |
| mouse | 0.49 | 0.59 | 0.60 | 0.66 | 0.66 |
| rat | 0.53 | 0.61 | 0.66 | 0.71 | 0.72 |
| dog | 0.48 | 0.53 | 0.67 | 0.65 | 0.66 |
| chicken | 0.47 | 0.65 | 0.66 | 0.61 | 0.71 |
| zebrafish | 0.04 | 0.14 | 0.46 | 0.42 | 0.59 |
| fruit fly | 0.05 | 0.05 | 0.16 | 0.11 | 0.24 |
| honeybee | 0.01 | 0.01 | 0.10 | 0.06 | 0.11 |
| *C. elegans* | 0.01 | 0.06 | 0.17 | 0.20 | 0.23 |
| *Arabidopsis* | 0.04 | 0.06 | 0.36 | 0.15 | 0.40 |
| maize | 0.05 | 0.20 | 0.19 | 0.19 | 0.33 |
| budding yeast | 0.02 | 0.05 | 0.23 | 0.04 | 0.24 |
| fission yeast | 0.02 | 0.02 | 0.17 | 0.05 | 0.17 |
| *P. falciparum* | 0.02 | 0.01 | 0.01 | 0.01 | 0.01 |

GENERator and the combined encoder rank promoters above the k-mer probe in most species; *Plasmodium* remains poor.

Accessible chromatin: the rows give AUROC by held-out species and frozen encoder on the region benchmark.

| Species | `kmer` | `dnabert2` | `generator` | `borzoi` | `generator-borzoi` |
| --- | --- | --- | --- | --- | --- |
| human | 0.70 | 0.80 | 0.85 | 0.96 | 0.96 |
| mouse | 0.74 | 0.86 | 0.88 | 0.96 | 0.97 |
| rat | 0.73 | 0.82 | 0.84 | 0.91 | 0.91 |
| zebrafish | 0.73 | 0.82 | 0.81 | 0.84 | 0.83 |
| fruit fly | 0.67 | 0.75 | 0.77 | 0.79 | 0.79 |
| *C. elegans* | 0.70 | 0.81 | 0.86 | 0.80 | 0.86 |
| *Arabidopsis* | 0.50 | 0.61 | 0.76 | 0.67 | 0.75 |
| budding yeast | 0.69 | 0.88 | 0.92 | 0.80 | 0.93 |

A high AUROC does not ensure high precision among the highest-scoring windows.

Accessible chromatin: the rows give top-1% precision at 1% prevalence by held-out species and frozen encoder on the region benchmark.

| Species | `kmer` | `dnabert2` | `generator` | `borzoi` | `generator-borzoi` |
| --- | --- | --- | --- | --- | --- |
| human | 0.08 | 0.09 | 0.18 | 0.53 | 0.58 |
| mouse | 0.06 | 0.15 | 0.22 | 0.48 | 0.43 |
| rat | 0.09 | 0.19 | 0.20 | 0.39 | 0.42 |
| zebrafish | 0.01 | 0.04 | 0.10 | 0.09 | 0.15 |
| fruit fly | 0.04 | 0.06 | 0.08 | 0.07 | 0.08 |
| *C. elegans* | 0.06 | 0.14 | 0.20 | 0.11 | 0.21 |
| *Arabidopsis* | 0.01 | 0.05 | 0.11 | 0.05 | 0.09 |
| budding yeast | 0.07 | 0.22 | 0.17 | 0.14 | 0.23 |
| maize | 0.12 | not measured | 0.36 | not measured | not measured |
| sorghum | 0.23 | not measured | 0.46 | not measured | not measured |
| *Setaria* | 0.16 | not measured | 0.33 | not measured | not measured |
| *Brachypodium* | 0.11 | not measured | 0.29 | not measured | not measured |

Grass precision rows use the separate grass setting stated above. Borzoi-based probes lead in mammalian accessible chromatin.

Enhancer candidates: the rows give AUROC by held-out species and frozen encoder on the region benchmark.

| Species | `kmer` | `dnabert2` | `generator` | `borzoi` | `generator-borzoi` |
| --- | --- | --- | --- | --- | --- |
| human | 0.75 | 0.79 | 0.83 | 0.94 | 0.95 |
| mouse | 0.74 | 0.86 | 0.89 | 0.97 | 0.97 |
| rat | 0.81 | 0.87 | 0.88 | 0.95 | 0.95 |
| zebrafish | 0.78 | 0.85 | 0.90 | 0.87 | 0.87 |
| fruit fly | 0.61 | 0.66 | 0.69 | 0.70 | 0.70 |
| *C. elegans* | 0.66 | 0.73 | 0.80 | 0.77 | 0.80 |

Enhancer-candidate ranking is stronger in mammals than in the fly region benchmark.

Enhancer candidates: the rows give top-1% precision at 1% prevalence by held-out species and frozen encoder on the region benchmark.

| Species | `kmer` | `dnabert2` | `generator` | `borzoi` | `generator-borzoi` |
| --- | --- | --- | --- | --- | --- |
| human | 0.06 | 0.10 | 0.10 | 0.20 | 0.27 |
| mouse | 0.002 | 0.08 | 0.12 | 0.33 | 0.46 |
| rat | 0.12 | 0.14 | 0.22 | 0.34 | 0.39 |
| zebrafish | 0.02 | 0.06 | 0.09 | 0.10 | 0.10 |
| fruit fly | 0.02 | 0.03 | 0.06 | 0.05 | 0.06 |
| *C. elegans* | 0.12 | 0.15 | 0.18 | 0.12 | 0.17 |

Mean promoter top-1% precision over 15 species is 0.22 for `kmer`, 0.38 for `generator` and 0.43 for `generator-borzoi`. Borzoi-trunk probes lead for mammalian accessible chromatin at 0.42–0.58 and enhancer candidates at 0.27–0.46. *Plasmodium* promoters fail; no training relative is near, and its genome is about 80% A+T (Gardner et al., *Nature* 2002).

Borzoi alone has higher openness Pearson correlation than `generator-borzoi` in human, mouse and rat: 0.76, 0.71 and 0.71 against 0.69, 0.65 and 0.70. The combined encoder has higher correlation in the other five species.

## How much is base composition

How much ranking can base composition explain? G+C content alone matches k-mer promoter probes in mammals and chicken in the reference-table setting. The following tables report leave-one-species-out AUROC on reference genomic backgrounds, separately for each feature.

Promoters: rows give reference-table AUROC by held-out species for G+C content, k-mer probes and DNABERT-2 probes.

| Species | G+C | `kmer` | `dnabert2` |
| --- | --- | --- | --- |
| human | 0.92 | 0.91 | 0.95 |
| macaque | 0.95 | 0.97 | 0.98 |
| mouse | 0.92 | 0.90 | 0.94 |
| rat | 0.94 | 0.93 | 0.96 |
| dog | 0.93 | 0.93 | 0.96 |
| chicken | 0.96 | 0.96 | 0.97 |
| zebrafish | 0.72 | 0.80 | 0.90 |
| fruit fly | 0.50 | 0.64 | 0.70 |
| honeybee | 0.37 | 0.44 | 0.49 |
| *C. elegans* | 0.64 | 0.65 | 0.74 |
| *Arabidopsis* | 0.56 | 0.70 | 0.76 |
| maize | 0.80 | 0.85 | 0.93 |
| budding yeast | 0.50 | 0.63 | 0.81 |
| fission yeast | 0.30 | 0.61 | 0.78 |
| *P. falciparum* | 0.14 | 0.69 | 0.53 |

G+C-rich promoters explain much of the mammalian and chicken ranking performance.

Accessible chromatin: rows give reference-table AUROC by held-out species for G+C content, k-mer probes and DNABERT-2 probes.

| Species | G+C | `kmer` | `dnabert2` |
| --- | --- | --- | --- |
| human | 0.78 | 0.76 | 0.82 |
| mouse | 0.85 | 0.80 | 0.88 |
| rat | 0.77 | 0.77 | 0.83 |
| zebrafish | 0.81 | 0.74 | 0.81 |
| fruit fly | 0.62 | 0.68 | 0.76 |
| *C. elegans* | 0.73 | 0.75 | 0.82 |
| *Arabidopsis* | 0.38 | 0.54 | 0.65 |
| budding yeast | 0.59 | 0.71 | 0.89 |

Independent peak and sequence checks found that all chromatin windows met their label definitions.

Enhancer candidates: rows give reference-table AUROC by held-out species for G+C content, k-mer probes and DNABERT-2 probes.

| Species | G+C | `kmer` | `dnabert2` |
| --- | --- | --- | --- |
| human | 0.77 | 0.77 | 0.81 |
| mouse | 0.84 | 0.82 | 0.88 |
| rat | 0.86 | 0.86 | 0.90 |
| zebrafish | 0.84 | 0.81 | 0.86 |
| fruit fly | 0.57 | 0.61 | 0.64 |
| *C. elegans* | 0.70 | 0.68 | 0.72 |

Enhancer-candidate discrimination remains weak in fly.

K-mer and DNABERT-2 probes are weak in yeasts, fly and plants. Honeybee promoters have 30% G+C against 34% in the sampled background windows; G+C, 6-mers and DNABERT-2 score below background at AUROC 0.37–0.49.

For openness, predicted and measured values have Pearson correlations of 0.34 for `kmer` and 0.42 for `dnabert2` on reference tables. On the region benchmark, the correlations are 0.46 for `generator`, 0.47 for `borzoi` and 0.53 for `generator-borzoi`. Compare within table sets. Correlations range from 0.1 to 0.8 between species; absolute values are uncalibrated, with held-out-species R² from −1.6 to 0.2.

## Scans of a held-out chromosome

What happens when probes call intervals along a chromosome? Chromosome scans measure interval precision and recall rather than isolated-window ranking. `bridge evaluate-calls` matches intervals sharing half the shorter interval's length; the base rate is the share of bases in reference elements, equivalent to random base-pair precision.

**Compact genomes:** held-out frozen GENERator probes scanned 6 Mb of *Arabidopsis* chromosome 4 (8–14 Mb) and fly chromosome arm 2L (5–11 Mb). Rows give reference counts, base rates and element-level calls, precision and recall at `--call-fraction 0.05`.

| Scan | References | Base rate | Calls | Precision | Recall |
| --- | --- | --- | --- | --- | --- |
| *Arabidopsis* promoters | 1,379 | 0.11 | 662 | 0.75 | 0.39 |
| *Arabidopsis* open chromatin | 2,414 | 0.19 | 636 | 0.78 | 0.20 |
| fly promoters | 1,032 | 0.08 | 580 | 0.47 | 0.31 |
| fly open chromatin | 1,594 | 0.07 | 591 | 0.36 | 0.15 |
| fly enhancer candidates | 188 | 0.016 | 598 | 0.03 | 0.09 |

At call fraction 0.05, *Arabidopsis* k-mer promoter precision is 0.23 and recall is 0.11; accessible-chromatin precision is 0.37 and recall is 0.08. K-mer base-pair precision is 1.8 and 1.5 times the base rate for those features.

**Mouse quarter-chromosome:** chromosome 19 positions 17.6–32.2 Mb contain 100 promoters covering 0.33%, 668 open regions covering 1.5% and 179 enhancer windows covering 0.6%. Mouse was excluded from probe fitting, not Borzoi pre-training.

For bundled probes on the mouse quarter-chromosome, rows give element-level calls, precision and recall by detector, threshold and feature.

| Detector | Thresholds | Feature | Calls | Precision | Recall |
| --- | --- | --- | --- | --- | --- |
| `-generator` | stored | promoter | 58 | 0.78 | 0.51 |
| `-generator` | stored | accessible chromatin | 369 | 0.29 | 0.17 |
| `-generator` | stored | enhancer candidate | 226 | 0.08 | 0.09 |
| `-generator` | `--call-fraction 0.01` | promoter | 193 | 0.32 | 0.68 |
| `-generator` | `--call-fraction 0.01` | accessible chromatin | 232 | 0.38 | 0.14 |
| `-generator` | `--call-fraction 0.01` | enhancer candidate | 278 | 0.09 | 0.13 |
| `-generator-borzoi` | stored | promoter | 154 | 0.39 | 0.66 |
| `-generator-borzoi` | stored | accessible chromatin | 446 | 0.65 | 0.47 |
| `-generator-borzoi` | stored | enhancer candidate | 430 | 0.20 | 0.54 |
| `-generator-borzoi` | `--call-fraction 0.01` | promoter | 206 | 0.31 | 0.70 |
| `-generator-borzoi` | `--call-fraction 0.01` | accessible chromatin | 245 | 0.77 | 0.30 |
| `-generator-borzoi` | `--call-fraction 0.01` | enhancer candidate | 220 | 0.25 | 0.35 |
| `-borzoi` | stored | promoter | 162 | 0.31 | 0.55 |
| `-borzoi` | stored | accessible chromatin | 620 | 0.49 | 0.48 |
| `-borzoi` | stored | enhancer candidate | 417 | 0.21 | 0.52 |
| `-borzoi` | `--call-fraction 0.01` | promoter | 209 | 0.26 | 0.60 |
| `-borzoi` | `--call-fraction 0.01` | accessible chromatin | 229 | 0.70 | 0.24 |
| `-borzoi` | `--call-fraction 0.01` | enhancer candidate | 179 | 0.27 | 0.28 |

Threshold choice changes both the number of calls and the precision–recall balance.

**Whole mouse chromosome 19:** the 61.4 Mb chromosome has 802 reference promoters, 3,272 open regions covering 2% and 878 enhancer windows.

For bundled probes on whole mouse chromosome 19, rows give element-level calls, precision and recall by detector, threshold and feature.

| Detector | Thresholds | Feature | Calls | Precision | Recall |
| --- | --- | --- | --- | --- | --- |
| `-kmer` | stored | promoter | 893 | 0.40 | 0.53 |
| `-kmer` | stored | accessible chromatin | 4,844 | 0.14 | 0.22 |
| `-kmer` | stored | enhancer candidate | 4,523 | 0.04 | 0.23 |
| `-kmer` | `--call-fraction 0.01` | promoter | 962 | 0.38 | 0.55 |
| `-kmer` | `--call-fraction 0.01` | accessible chromatin | 1,285 | 0.21 | 0.08 |
| `-kmer` | `--call-fraction 0.01` | enhancer candidate | 1,252 | 0.04 | 0.06 |
| `-generator` | stored | promoter | 451 | 0.80 | 0.53 |
| `-generator` | stored | accessible chromatin | 2,077 | 0.32 | 0.22 |
| `-generator` | stored | enhancer candidate | 1,205 | 0.09 | 0.12 |
| `-generator` | `--call-fraction 0.01` | promoter | 855 | 0.51 | 0.64 |
| `-generator` | `--call-fraction 0.01` | accessible chromatin | 992 | 0.49 | 0.15 |
| `-generator` | `--call-fraction 0.01` | enhancer candidate | 1,096 | 0.09 | 0.11 |
| `-borzoi` | stored | promoter | 831 | 0.56 | 0.69 |
| `-borzoi` | stored | accessible chromatin | 2,889 | 0.53 | 0.49 |
| `-borzoi` | stored | enhancer candidate | 1,915 | 0.21 | 0.52 |
| `-borzoi` | `--call-fraction 0.01` | promoter | 1,024 | 0.49 | 0.73 |
| `-borzoi` | `--call-fraction 0.01` | accessible chromatin | 1,183 | 0.73 | 0.26 |
| `-borzoi` | `--call-fraction 0.01` | enhancer candidate | 897 | 0.30 | 0.34 |

Threshold choice changes both the number of calls and the precision–recall balance.

**Rat chromosome 20:** Borzoi never saw rat. The 56.2 Mb chromosome has 425 reference promoters, 4,707 open regions covering 3.1% and 746 enhancer windows. Probe training exchanged mouse and rat roles.

For probes on rat chromosome 20, rows give element-level calls, precision and recall by detector, threshold and feature.

| Detector | Thresholds | Feature | Calls | Precision | Recall |
| --- | --- | --- | --- | --- | --- |
| `kmer` | stored | promoter | 1,162 | 0.17 | 0.52 |
| `kmer` | stored | accessible chromatin | 5,719 | 0.14 | 0.18 |
| `kmer` | stored | enhancer candidate | 13,624 | 0.03 | 0.50 |
| `kmer` | `--call-fraction 0.01` | promoter | 971 | 0.19 | 0.47 |
| `kmer` | `--call-fraction 0.01` | accessible chromatin | 1,139 | 0.16 | 0.04 |
| `kmer` | `--call-fraction 0.01` | enhancer candidate | 1,173 | 0.02 | 0.03 |
| `borzoi` | stored | promoter | 563 | 0.51 | 0.75 |
| `borzoi` | stored | accessible chromatin | 3,497 | 0.46 | 0.36 |
| `borzoi` | stored | enhancer candidate | 4,077 | 0.09 | 0.56 |
| `borzoi` | `--call-fraction 0.01` | promoter | 1,259 | 0.26 | 0.85 |
| `borzoi` | `--call-fraction 0.01` | accessible chromatin | 1,550 | 0.61 | 0.20 |
| `borzoi` | `--call-fraction 0.01` | enhancer candidate | 1,388 | 0.15 | 0.31 |

Threshold choice changes both the number of calls and the precision–recall balance.

On the mouse quarter-chromosome, call fraction 0.01 produces about twice as many promoter calls as reference promoters. Borzoi probes lead for accessible chromatin and enhancer candidates. The young-L1 analysis and repeat-filtering measurements are in [design evidence](design-evidence.md#how-should-scores-become-calls). Calibrate [call fractions on the genome](usage.md#choose-thresholds). Cost per megabase: 1 second, four CPU threads (`kmer`); 4 s, A10G (`borzoi`).
