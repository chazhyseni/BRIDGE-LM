# Probe constructions: ranking tests and chromosome scans

This page shows how frozen-encoder probes rank element-centred windows and how their historical chromosome scans recover reference elements.

### What was scored

Ranking tests refit probes on the region benchmark with the scored species excluded; chromosome scans use the fitted files and regions identified beside each table. Labels describe start sites, accessible chromatin, assay-derived enhancer candidates or quantitative openness. These are distinct from the genome-wide tile labels and historical layer-13 GENERator probes in [results.md](results.md#summary). A tile is a 500 bp scored window.

- **Top 1% precision:** the positive share among the highest-scoring 1% of reweighted test windows, reported as a fraction.
- **1% prevalence:** the assumed positive share of all test windows after reweighting; random ranking gives precision 0.01. This is a hypothetical density, not a measured density in a new genome.
- **Call fraction:** the share of scanned window scores used to choose a threshold before windows are merged into interval calls. It is distinct from the positive prevalence and from interval-call precision.

AUROC measures rank separation between positives and backgrounds; higher is better on its 0 to 1 scale. Top 1% precision is also on a 0 to 1 scale, higher is better. Neither is average precision, the AP measure used in the genome-tile results. No paired intervals for top 1% precision differences are available, so the tables cannot establish which neighbouring point estimates differ. “Not measured” includes older results with no matching retained fold or scan result, formerly labelled “not reproduced”; it does not mean zero or an unsuccessful replication.

- [Ranking on held-out species](#accuracy-on-held-out-species)
- [Base-composition controls](#how-much-is-base-composition)
- [Chromosome scans](#scans-of-a-held-out-chromosome)
- [Openness regression](#openness-regression)

## Accuracy on held-out species

The region-benchmark tests compare ranking in species left out of probe fitting. `bridge crossval --by species` rotates the threshold-setting and regularisation species among the remaining species. Each species has 1,500 background windows, limiting false-positive resolution. Human and mouse were used in Borzoi assay training, even when excluded from probe fitting.

All ranking tables below use these frozen representations and standardised logistic-regression classification heads.

| Probe | Encoder reading | Relation to bundled probe |
| --- | --- | --- |
| `kmer` | canonical 6-mer frequencies | refitted on region benchmark; bundled file uses larger reference tables |
| `dnabert2` | DNABERT-2 final-layer mean; forward/reverse-complement average | refitted on region benchmark; bundled file uses larger reference tables |
| `generator` | GENERator final-layer mean; forward/reverse-complement average; no GENERator flank | bundled probe recipe refitted without scored species |
| `borzoi` | Borzoi trunk; every bin overlapping the window | bundled ranking recipe refitted; dense scanning instead averages 16 bins |
| `generator-borzoi` | concatenated GENERator and Borzoi readings above | bundled probe recipe refitted without scored species |

A flank is sequence beside the scored window. These refits use no GENERator layer 13 or AdamW-trained head. Each top 1% precision table selects its highest-ranked fraction within the reweighted held-out species' test windows; no threshold is transferred from another species. AUROC uses no threshold. Grass-extension rows have their own training panel below.

### Promoter ranking

Promoter AUROC varies by species and encoder on the region benchmark. Columns report AUROC, 0 to 1, higher is better, with random ranking at 0.50; there is no threshold-estimation population.

| Held-out species | `kmer` AUROC | `dnabert2` AUROC | `generator` AUROC | `borzoi` AUROC | `generator-borzoi` AUROC |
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
| nematode worm *C. elegans* | 0.61 | 0.74 | 0.84 | 0.81 | 0.88 |
| thale cress *Arabidopsis* | 0.66 | 0.73 | 0.92 | 0.82 | 0.93 |
| maize | 0.80 | 0.93 | 0.94 | 0.93 | 0.96 |
| budding yeast | 0.62 | 0.81 | 0.94 | 0.72 | 0.94 |
| fission yeast | 0.61 | 0.77 | 0.90 | 0.76 | 0.92 |
| malaria parasite *P. falciparum* | 0.65 | 0.49 | 0.71 | 0.68 | 0.76 |

GENERator and the combined encoder rank promoter windows above the k-mer probe in most species; Plasmodium remains poor. Mean promoter top 1% precision over 15 species is 0.22 for `kmer`, 0.38 for `generator` and 0.43 for `generator-borzoi`.

The next table gives promoter top 1% precision as a fraction, 0 to 1, higher is better, at 1% prevalence; random ranking gives 0.01. The selection threshold is estimated within each reweighted held-out species' test windows. For example, human `kmer` precision 0.47 is the positive share of the selected windows, not AUROC or AP.

| Held-out species | `kmer` top 1% precision | `dnabert2` top 1% precision | `generator` top 1% precision | `borzoi` top 1% precision | `generator-borzoi` top 1% precision |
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

Plasmodium promoter top 1% precision is 0.01 to 0.02 across these probes; these measurements do not establish its cause.

### Accessible-chromatin ranking

Accessible-chromatin AUROC varies by species and encoder against genomic backgrounds. Columns report AUROC, 0 to 1, higher is better, with random ranking at 0.50; there is no threshold-estimation population.

| Held-out species | `kmer` AUROC | `dnabert2` AUROC | `generator` AUROC | `borzoi` AUROC | `generator-borzoi` AUROC |
| --- | --- | --- | --- | --- | --- |
| human | 0.70 | 0.80 | 0.85 | 0.96 | 0.96 |
| mouse | 0.74 | 0.86 | 0.88 | 0.96 | 0.97 |
| rat | 0.73 | 0.82 | 0.84 | 0.91 | 0.91 |
| zebrafish | 0.73 | 0.82 | 0.81 | 0.84 | 0.83 |
| fruit fly | 0.67 | 0.75 | 0.77 | 0.79 | 0.79 |
| *C. elegans* | 0.70 | 0.81 | 0.86 | 0.80 | 0.86 |
| *Arabidopsis* | 0.50 | 0.61 | 0.76 | 0.67 | 0.75 |
| budding yeast | 0.69 | 0.88 | 0.92 | 0.80 | 0.93 |

Borzoi-based probes have higher top 1% precision point estimates than language-model-only probes in human, mouse and rat accessible chromatin; human and mouse were included in Borzoi assay training. The combined probe's estimates in these species span 0.42 to 0.58. High AUROC alone does not ensure high precision among the highest-scoring windows.

The table reports top 1% precision as a fraction, 0 to 1, higher is better, at 1% prevalence; random ranking gives 0.01. Selection thresholds are estimated within each reweighted held-out species' test windows.

| Held-out species | `kmer` top 1% precision | `dnabert2` top 1% precision | `generator` top 1% precision | `borzoi` top 1% precision | `generator-borzoi` top 1% precision |
| --- | --- | --- | --- | --- | --- |
| human | 0.08 | 0.09 | 0.18 | 0.53 | 0.58 |
| mouse | 0.06 | 0.15 | 0.22 | 0.48 | 0.43 |
| rat | 0.09 | 0.19 | 0.20 | 0.39 | 0.42 |
| zebrafish | 0.01 | 0.04 | 0.10 | 0.09 | 0.15 |
| fruit fly | 0.04 | 0.06 | 0.08 | 0.07 | 0.08 |
| *C. elegans* | 0.06 | 0.14 | 0.20 | 0.11 | 0.21 |
| *Arabidopsis* | 0.01 | 0.05 | 0.11 | 0.05 | 0.09 |
| budding yeast | 0.07 | 0.22 | 0.17 | 0.14 | 0.23 |

#### Grass extension: different training panel

GENERator has higher top 1% precision than k-mer in each grass measured here. These refits include other grasses and mouse in training, keep rat for validation, and exclude only the named grass; they use a different panel from the bundled probes.

Top 1% precision is a fraction, 0 to 1, higher is better, at 1% prevalence; random ranking gives 0.01. Selection thresholds are estimated within the reweighted held-out grass's test windows.

| Held-out species | `kmer` top 1% precision | `dnabert2` top 1% precision | `generator` top 1% precision | `borzoi` top 1% precision | `generator-borzoi` top 1% precision |
| --- | --- | --- | --- | --- | --- |
| maize | 0.12 | not measured | 0.36 | not measured | not measured |
| sorghum | 0.23 | not measured | 0.46 | not measured | not measured |
| *Setaria* | 0.16 | not measured | 0.33 | not measured | not measured |
| *Brachypodium* | 0.11 | not measured | 0.29 | not measured | not measured |

These grass refits and the common-panel refits above measure their stated fitting procedures, not a clade-wide ranking of bundled files.

### Enhancer-candidate ranking

Enhancer-candidate AUROC is higher in mammals than in the fly region benchmark for every encoder. These assay-derived candidate labels are compared with genomic backgrounds, rather than reporter-tested activity. Columns report AUROC, 0 to 1, higher is better, with random ranking at 0.50; there is no threshold-estimation population.

| Held-out species | `kmer` AUROC | `dnabert2` AUROC | `generator` AUROC | `borzoi` AUROC | `generator-borzoi` AUROC |
| --- | --- | --- | --- | --- | --- |
| human | 0.75 | 0.79 | 0.83 | 0.94 | 0.95 |
| mouse | 0.74 | 0.86 | 0.89 | 0.97 | 0.97 |
| rat | 0.81 | 0.87 | 0.88 | 0.95 | 0.95 |
| zebrafish | 0.78 | 0.85 | 0.90 | 0.87 | 0.87 |
| fruit fly | 0.61 | 0.66 | 0.69 | 0.70 | 0.70 |
| *C. elegans* | 0.66 | 0.73 | 0.80 | 0.77 | 0.80 |

Enhancer-candidate top 1% precision varies across species and encoders; the combined probe's mammalian point estimates span 0.27 to 0.46. Mouse `kmer` precision is below the random level here.

The table reports top 1% precision as a fraction, 0 to 1, higher is better, at 1% prevalence; random ranking gives 0.01. Selection thresholds are estimated within each reweighted held-out species' test windows.

| Held-out species | `kmer` top 1% precision | `dnabert2` top 1% precision | `generator` top 1% precision | `borzoi` top 1% precision | `generator-borzoi` top 1% precision |
| --- | --- | --- | --- | --- | --- |
| human | 0.06 | 0.10 | 0.10 | 0.20 | 0.27 |
| mouse | 0.002 | 0.08 | 0.12 | 0.33 | 0.46 |
| rat | 0.12 | 0.14 | 0.22 | 0.34 | 0.39 |
| zebrafish | 0.02 | 0.06 | 0.09 | 0.10 | 0.10 |
| fruit fly | 0.02 | 0.03 | 0.06 | 0.05 | 0.06 |
| *C. elegans* | 0.12 | 0.15 | 0.18 | 0.12 | 0.17 |


## How much is base composition

Direct G+C-content ranking measures association between composition and reference labels on the larger reference tables, using positive windows and uniformly sampled genomic backgrounds. G+C content is not fitted. Higher G+C ranks first, so AUROC below the midpoint indicates the opposite direction of association, rather than no association. This control uses different windows from the region benchmark and does not identify how much a probe relies on G+C.

The three tables retain the older k-mer and DNABERT-2 comparison columns as “not measured” under the page's missing-result convention: matching leave-one-species-out folds with rotated validation species are unavailable. Stored mouse metrics in bundled `probe.json` files do not supply those folds.

Promoter G+C-content AUROC varies across species. AUROC is on a 0 to 1 scale, higher is better for the stated ranking, with random ranking at 0.50; no threshold is fitted.

| Species | Direct G+C AUROC | `kmer` AUROC | `dnabert2` AUROC |
| --- | --- | --- | --- |
| human | 0.92 | not measured | not measured |
| macaque | 0.95 | not measured | not measured |
| mouse | 0.92 | not measured | not measured |
| rat | 0.94 | not measured | not measured |
| dog | 0.93 | not measured | not measured |
| chicken | 0.96 | not measured | not measured |
| zebrafish | 0.72 | not measured | not measured |
| fruit fly | 0.50 | not measured | not measured |
| honeybee | 0.37 | not measured | not measured |
| *C. elegans* | 0.64 | not measured | not measured |
| *Arabidopsis* | 0.56 | not measured | not measured |
| maize | 0.80 | not measured | not measured |
| budding yeast | 0.50 | not measured | not measured |
| fission yeast | 0.30 | not measured | not measured |
| *P. falciparum* | 0.14 | not measured | not measured |

G+C alone separates mammalian and chicken promoter windows from sampled backgrounds at AUROC 0.92 to 0.96.

Accessible-chromatin G+C-content AUROC varies across species on the reference tables. AUROC is on a 0 to 1 scale, higher is better for the stated ranking, with random ranking at 0.50; no threshold is fitted.

| Species | Direct G+C AUROC | `kmer` AUROC | `dnabert2` AUROC |
| --- | --- | --- | --- |
| human | 0.78 | not measured | not measured |
| mouse | 0.85 | not measured | not measured |
| rat | 0.77 | not measured | not measured |
| zebrafish | 0.81 | not measured | not measured |
| fruit fly | 0.62 | not measured | not measured |
| *C. elegans* | 0.73 | not measured | not measured |
| *Arabidopsis* | 0.38 | not measured | not measured |
| budding yeast | 0.59 | not measured | not measured |

Enhancer-candidate G+C-content AUROC varies across species on the reference tables. AUROC is on a 0 to 1 scale, higher is better for the stated ranking, with random ranking at 0.50; no threshold is fitted.

| Species | Direct G+C AUROC | `kmer` AUROC | `dnabert2` AUROC |
| --- | --- | --- | --- |
| human | 0.77 | not measured | not measured |
| mouse | 0.84 | not measured | not measured |
| rat | 0.86 | not measured | not measured |
| zebrafish | 0.84 | not measured | not measured |
| fruit fly | 0.57 | not measured | not measured |
| *C. elegans* | 0.70 | not measured | not measured |

G+C alone separates fly enhancer-candidate windows from their reference background at AUROC 0.57.

Honeybee reference promoter windows have mean 29.85% G+C against 34.30% in the sampled genomic backgrounds, giving G+C AUROC 0.37. The region-benchmark k-mer and DNABERT-2 AUROCs are 0.42 and 0.49 on different windows; older reference-table probe values are not measured under the retained-result convention above.

## Openness regression

Openness is the fraction of panel samples in which a window is accessible. The region benchmark measures predicted-versus-measured Pearson correlation in species-held-out refits, rather than calibrated absolute openness in a new genome. Older reference-table mean correlations for k-mer and DNABERT-2 are not measured under the retained-result convention above.

Borzoi alone has higher Pearson correlation than the combined probe in human, mouse and rat; the combined encoder has higher correlation in the other five species. Pearson correlation ranges from minus one to one, higher is better here; regression uses no call threshold.

| Held-out species | `borzoi` Pearson correlation | `generator-borzoi` Pearson correlation |
| --- | --- | --- |
| human | 0.76 | 0.69 |
| mouse | 0.71 | 0.65 |
| rat | 0.71 | 0.70 |

The combined encoder has the highest mean Pearson correlation over eight species among these region-benchmark refits. Pearson correlation ranges from minus one to one, higher is better here; regression uses no call threshold.

| Region-benchmark refit | Mean Pearson correlation over eight species |
| --- | --- |
| `generator` | 0.46 |
| `borzoi` | 0.47 |
| `generator-borzoi` | 0.53 |
| `kmer` | 0.36 |
| `dnabert2` | 0.41 |

Across these five region-benchmark probe recipes and eight species, Pearson correlations span 0.11 to 0.76 and R² spans −2.13 to 0.53. R² below zero means worse absolute predictions than the measured mean, even where predictions correlate with measurements.

## Scans of a held-out chromosome

Chromosome scans measure interval-call precision and reference-element recall. `bridge evaluate-calls` matches intervals sharing half the shorter interval's length. Precision is the fraction of calls matched to a reference; recall is the fraction of reference elements recovered. Both are fractions from 0 to 1, higher is better on the same reference. Reference base coverage is the share of scanned bases in reference elements, equivalent to random base-pair precision; it is not a random element-call precision baseline.

Stored thresholds may transfer poorly; call-fraction calibration changes recall as well as precision. The tables identify the population used to estimate thresholds so historical procedures with different populations remain distinct.

### Compact genomes

Frozen GENERator final-layer, mean-pooled probes were refitted without the scored species and scanned 6 Mb of Arabidopsis chromosome 4 from 8–14 Mb and fly chromosome arm 2L from 5–11 Mb. They use 500 bp windows with no GENERator flank and region-benchmark labels, rather than fine-tuned tile labels. For each region, `--call-fraction 0.05` chooses a threshold from that region's scanned window scores.

These compact-genome scans recover a different fraction of references for each target. Reference base coverage and interval precision/recall are fractions from 0 to 1; higher precision and recall are better, while coverage describes the reference.

| Scan | Reference elements, count | Reference base coverage, fraction | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- | --- |
| *Arabidopsis* promoters | 1,379 | 0.11 | 662 | 0.75 | 0.39 |
| *Arabidopsis* open chromatin | 2,414 | 0.19 | 636 | 0.78 | 0.20 |
| fly promoters | 1,032 | 0.08 | 580 | 0.47 | 0.31 |
| fly open chromatin | 1,594 | 0.07 | 591 | 0.36 | 0.15 |
| fly enhancer candidates | 188 | 0.016 | 598 | 0.03 | 0.09 |

At call fraction 0.05, the Arabidopsis k-mer promoter probe refitted without Arabidopsis has precision 0.23 and recall 0.11; accessible-chromatin precision is 0.37 and recall is 0.08. These refits train on the smaller region benchmark, not the bundled k-mer reference tables. K-mer base-pair precision is 1.8 and 1.5 times the base rate for those features.

### Mouse quarter-chromosome

Mouse chromosome 19 positions 17.6–32.2 Mb contain 100 promoters covering 0.33%, 668 open regions covering 1.5% and 179 enhancer windows covering 0.6%. Mouse was excluded from probe fitting, while Borzoi pre-training includes mouse.

The saved GENERator and combined weights match the bundled files. Stored thresholds come from rat validation windows reweighted to 1% positives. Call-fraction thresholds for GENERator and the combined probe use scores within this quarter; Borzoi rows instead crop whole-chromosome calls whose threshold was chosen over the whole chromosome. These populations differ, so the scans are not a matched ranking of threshold-selection procedures.

For mouse-quarter start sites, the call-fraction rule raises recall relative to each probe's stored rule. Precision and recall are fractions from 0 to 1, higher is better.

| Bundled detector | Threshold rule and estimation population | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- |
| `promoter-generator` | stored: rat validation | 58 | 0.78 | 0.51 |
| `promoter-generator` | call fraction 0.01: quarter | 193 | 0.32 | 0.68 |
| `promoter-generator-borzoi` | stored: rat validation | 154 | 0.39 | 0.66 |
| `promoter-generator-borzoi` | call fraction 0.01: quarter | 206 | 0.31 | 0.70 |
| `promoter-borzoi` | stored: rat validation | 162 | 0.31 | 0.55 |
| `promoter-borzoi` | call fraction 0.01: whole chromosome, cropped | 209 | 0.26 | 0.60 |

For mouse-quarter accessible chromatin, the call-fraction rule raises precision and lowers recall relative to each probe's stored rule. Precision and recall are fractions from 0 to 1, higher is better.

| Bundled detector | Threshold rule and estimation population | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- |
| `open_chromatin-generator` | stored: rat validation | 369 | 0.29 | 0.17 |
| `open_chromatin-generator` | call fraction 0.01: quarter | 232 | 0.38 | 0.14 |
| `open_chromatin-generator-borzoi` | stored: rat validation | 446 | 0.65 | 0.47 |
| `open_chromatin-generator-borzoi` | call fraction 0.01: quarter | 245 | 0.77 | 0.30 |
| `open_chromatin-borzoi` | stored: rat validation | 620 | 0.49 | 0.48 |
| `open_chromatin-borzoi` | call fraction 0.01: whole chromosome, cropped | 229 | 0.70 | 0.24 |

For mouse-quarter enhancer candidates, the call-fraction rule raises precision relative to each probe's stored rule, with recall changing in either direction. Precision and recall are fractions from 0 to 1, higher is better.

| Bundled detector | Threshold rule and estimation population | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- |
| `enhancer-generator` | stored: rat validation | 226 | 0.08 | 0.09 |
| `enhancer-generator` | call fraction 0.01: quarter | 278 | 0.09 | 0.13 |
| `enhancer-generator-borzoi` | stored: rat validation | 430 | 0.20 | 0.54 |
| `enhancer-generator-borzoi` | call fraction 0.01: quarter | 220 | 0.25 | 0.35 |
| `enhancer-borzoi` | stored: rat validation | 417 | 0.21 | 0.52 |
| `enhancer-borzoi` | call fraction 0.01: whole chromosome, cropped | 179 | 0.27 | 0.28 |


### Whole mouse chromosome

Whole mouse chromosome 19 spans 61.4 Mb and has 802 reference promoters, 3,272 open regions covering 2% and 878 enhancer windows.

Saved GENERator and Borzoi probe weights match the bundled files. GENERator concatenates four independently scanned quarters, with call-fraction thresholds estimated separately within each quarter. Borzoi scans the chromosome as one sequence and estimates call-fraction thresholds over the whole chromosome. Stored thresholds use rat validation windows. The historical reference-table k-mer scan's detector-file fingerprint was not retained; its call-fraction promoter threshold applies to the whole-chromosome scan.

For whole-mouse start sites, call fraction raises recall relative to each probe's stored threshold. Precision and recall are fractions from 0 to 1, higher is better.

| Detector | Threshold rule and estimation population | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- |
| `promoter-kmer`, historical file | stored: rat validation | 893 | 0.40 | 0.53 |
| `promoter-kmer`, historical file | call fraction 0.01: whole chromosome | 962 | 0.38 | 0.55 |
| `promoter-generator` | stored: rat validation; quarter scans joined | 451 | 0.80 | 0.53 |
| `promoter-generator` | call fraction 0.01: each quarter separately | 855 | 0.51 | 0.64 |
| `promoter-borzoi` | stored: rat validation | 831 | 0.56 | 0.69 |
| `promoter-borzoi` | call fraction 0.01: whole chromosome | 1,024 | 0.49 | 0.73 |

For whole-mouse accessible chromatin, call fraction raises precision and lowers recall in both measured comparisons. Precision and recall are fractions from 0 to 1, higher is better; the historical k-mer call-fraction result is not measured under the page's retained-result convention.

| Detector | Threshold rule and estimation population | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- |
| `open_chromatin-kmer`, historical file | stored: rat validation | 4,844 | 0.14 | 0.22 |
| `open_chromatin-kmer`, historical file | call fraction 0.01: not measured | not measured | not measured | not measured |
| `open_chromatin-generator` | stored: rat validation; quarter scans joined | 2,077 | 0.32 | 0.22 |
| `open_chromatin-generator` | call fraction 0.01: each quarter separately | 992 | 0.49 | 0.15 |
| `open_chromatin-borzoi` | stored: rat validation | 2,889 | 0.53 | 0.49 |
| `open_chromatin-borzoi` | call fraction 0.01: whole chromosome | 1,183 | 0.73 | 0.26 |

For whole-mouse enhancer candidates, call fraction lowers recall in both measured comparisons; precision increases for Borzoi and stays the same for GENERator. Precision and recall are fractions from 0 to 1, higher is better; the historical k-mer call-fraction result is not measured under the page's retained-result convention.

| Detector | Threshold rule and estimation population | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- |
| `enhancer-kmer`, historical file | stored: rat validation | 4,523 | 0.04 | 0.23 |
| `enhancer-kmer`, historical file | call fraction 0.01: not measured | not measured | not measured | not measured |
| `enhancer-generator` | stored: rat validation; quarter scans joined | 1,205 | 0.09 | 0.12 |
| `enhancer-generator` | call fraction 0.01: each quarter separately | 1,096 | 0.09 | 0.11 |
| `enhancer-borzoi` | stored: rat validation | 1,915 | 0.21 | 0.52 |
| `enhancer-borzoi` | call fraction 0.01: whole chromosome | 897 | 0.30 | 0.34 |


### Rat chromosome

Rat chromosome 20 spans 56.2 Mb and has 425 reference promoters, 4,707 open regions covering 3.1% and 746 enhancer windows. Rat is absent from Borzoi assay training.

These scans use refitted probes with rat held out and mouse taking rat's validation role; no row uses shipped weights. Stored thresholds therefore come from mouse validation windows. Call-fraction thresholds use the rat chromosome's scanned window scores. Rat k-mer refits use the smaller region benchmark, while bundled k-mer probes use larger reference tables.

For rat start sites, call fraction lowers precision and raises recall for Borzoi, with the reverse trade-off for k-mer. Precision and recall are fractions from 0 to 1, higher is better.

| Refitted probe | Threshold rule and estimation population | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- |
| promoter, k-mer | stored: mouse validation | 1,162 | 0.17 | 0.52 |
| promoter, k-mer | call fraction 0.01: rat chromosome | 971 | 0.19 | 0.47 |
| promoter, Borzoi | stored: mouse validation | 563 | 0.51 | 0.75 |
| promoter, Borzoi | call fraction 0.01: rat chromosome | 1,259 | 0.26 | 0.85 |

For rat accessible chromatin, call fraction raises precision and lowers recall for both probes. Precision and recall are fractions from 0 to 1, higher is better.

| Refitted probe | Threshold rule and estimation population | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- |
| accessible chromatin, k-mer | stored: mouse validation | 5,719 | 0.14 | 0.18 |
| accessible chromatin, k-mer | call fraction 0.01: rat chromosome | 1,139 | 0.16 | 0.04 |
| accessible chromatin, Borzoi | stored: mouse validation | 3,497 | 0.46 | 0.36 |
| accessible chromatin, Borzoi | call fraction 0.01: rat chromosome | 1,550 | 0.61 | 0.20 |

For rat enhancer candidates, call fraction lowers recall for both probes, while precision changes in opposite directions. Precision and recall are fractions from 0 to 1, higher is better.

| Refitted probe | Threshold rule and estimation population | Called intervals, count | Element-call precision | Reference-element recall |
| --- | --- | --- | --- | --- |
| enhancer candidate, k-mer | stored: mouse validation | 13,624 | 0.03 | 0.50 |
| enhancer candidate, k-mer | call fraction 0.01: rat chromosome | 1,173 | 0.02 | 0.03 |
| enhancer candidate, Borzoi | stored: mouse validation | 4,077 | 0.09 | 0.56 |
| enhancer candidate, Borzoi | call fraction 0.01: rat chromosome | 1,388 | 0.15 | 0.31 |

- **Threshold choice:** on the mouse quarter, call fraction 0.01 produces about twice as many promoter calls as reference promoters for GENERator and the combined probe. Borzoi-based probes have higher accessible-chromatin and enhancer-candidate precision in those rows, subject to the different threshold populations above. Calibrate [call fractions on the genome](usage.md#choose-thresholds).
- **Repeat-associated calls:** the young-L1 analysis and repeat-filtering measurements are in [design evidence](design-evidence.md#how-should-scores-become-calls).
- **Runtime:** the stored-threshold Borzoi promoter scan took 284.3 seconds for 61.43 Mb, or 4.63 seconds per megabase, on an A10G. Runtime for another detector or genome is not measured here.
