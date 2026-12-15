# Probe constructions: ranking tests and chromosome scans

What do these tests measure? They measure ranking on element-centred tables and interval calls in historical chromosome scans. Some tests refit the bundled encoder construction without the scored species; others change the training table or panel. They are not the historical genome-wide tile-probe comparisons in [results.md](results.md#summary), whose GENERator reading and head recipe differ.

- [Ranking on held-out species](#accuracy-on-held-out-species)
- [Base-composition controls](#how-much-is-base-composition)
- [Chromosome scans](#scans-of-a-held-out-chromosome)

## Accuracy on held-out species

How well do probes rank element-centred windows in species left out of probe fitting? The tables compare frozen encoders on that ranking task.

`bridge crossval --by species` holds each species out and rotates the threshold and regularisation species among the others. These tests use the region benchmark, with frozen GENERator final-layer mean pooling, no GENERator flank and reverse-complement averaging, alone or concatenated with Borzoi trunk embeddings. DNABERT-2 also uses final-layer mean pooling and reverse-complement averaging; k-mers are canonical 6-mer frequencies. Classification heads are standardised logistic regression. Unlike the historical tile probes, none uses GENERator layer 13 or an AdamW-trained head.

The `kmer` and `dnabert2` columns below fit on the region benchmark, whereas their bundled counterparts fit on the larger reference tables. They therefore do not measure the bundled training procedure. The other columns refit the bundled probe construction with the scored species left out; Borzoi window embeddings average every overlapping bin, rather than the fixed 16-bin pooling used by dense scanning. Grass rows additionally include other grasses and mouse in training, keep rat for validation, and leave only the named grass out; their training panel is not the bundled panel. Human and mouse are not unseen species for Borzoi assay training.

Top-1% precision means precision among the highest-scoring 1% after reweighting positive and background windows to 1% positive prevalence; the random level is 0.01. It is not the precision of the highest 1% of the unweighted test table. The ranking needs no transferred threshold, as `bridge scan --call-fraction 0.01` aims to do. AUROC permits literature comparisons but is insensitive to scan false positives ([evaluation](methodology.md#evaluation-measures)).

Each region-benchmark species has 1,500 background windows, limiting the resolution of false-positive estimates. The tables do not provide paired intervals for differences in top-1% precision, so they do not establish which neighbouring values differ. The hypothetical 1% prevalence is not a measured feature density in a new genome.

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

Grass precision rows use the different training panel stated above. Borzoi-based region-benchmark probes have higher point estimates than the language-model-only probes in human, mouse and rat accessible chromatin; this is not a clade-wide measurement of the bundled files.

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

Mean promoter top-1% precision over 15 species is 0.22 for the region-benchmark `kmer` probe, 0.38 for `generator` and 0.43 for `generator-borzoi`. Combined probes' point estimates in human, mouse and rat span 0.42–0.58 for accessible chromatin and 0.27–0.46 for enhancer candidates. Plasmodium promoter top-1% precision is 0.01–0.02 across these probes; these measurements do not establish its cause.

Borzoi alone has higher openness Pearson correlation than `generator-borzoi` in human, mouse and rat: 0.76, 0.71 and 0.71 against 0.69, 0.65 and 0.70. The combined encoder has higher correlation in the other five species.

## How much is base composition

How much ranking can base composition explain? The G+C columns below are AUROC computed directly from the positive windows and uniformly sampled background windows in the larger reference tables. G+C is not fitted. These are a different sample set from the region benchmark above.

Promoters: rows give reference-table AUROC by species for G+C content. The older leave-one-species-out `kmer` and `dnabert2` columns have no matching retained fold results and are marked not reproduced. Stored mouse metrics inside bundled `probe.json` files do not reproduce a leave-one-species-out table with rotated validation species.

| Species | G+C | `kmer` | `dnabert2` |
| --- | --- | --- | --- |
| human | 0.92 | not reproduced | not reproduced |
| macaque | 0.95 | not reproduced | not reproduced |
| mouse | 0.92 | not reproduced | not reproduced |
| rat | 0.94 | not reproduced | not reproduced |
| dog | 0.93 | not reproduced | not reproduced |
| chicken | 0.96 | not reproduced | not reproduced |
| zebrafish | 0.72 | not reproduced | not reproduced |
| fruit fly | 0.50 | not reproduced | not reproduced |
| honeybee | 0.37 | not reproduced | not reproduced |
| *C. elegans* | 0.64 | not reproduced | not reproduced |
| *Arabidopsis* | 0.56 | not reproduced | not reproduced |
| maize | 0.80 | not reproduced | not reproduced |
| budding yeast | 0.50 | not reproduced | not reproduced |
| fission yeast | 0.30 | not reproduced | not reproduced |
| *P. falciparum* | 0.14 | not reproduced | not reproduced |

G+C alone separates mammalian and chicken promoter windows from the sampled genomic backgrounds at AUROC 0.92–0.96. This association does not establish how much a probe relies on G+C.

Accessible chromatin: rows give reference-table AUROC by species for G+C content; the two probe columns are not reproduced.

| Species | G+C | `kmer` | `dnabert2` |
| --- | --- | --- | --- |
| human | 0.78 | not reproduced | not reproduced |
| mouse | 0.85 | not reproduced | not reproduced |
| rat | 0.77 | not reproduced | not reproduced |
| zebrafish | 0.81 | not reproduced | not reproduced |
| fruit fly | 0.62 | not reproduced | not reproduced |
| *C. elegans* | 0.73 | not reproduced | not reproduced |
| *Arabidopsis* | 0.38 | not reproduced | not reproduced |
| budding yeast | 0.59 | not reproduced | not reproduced |

Enhancer candidates: rows give reference-table AUROC by species for G+C content; the two probe columns are not reproduced.

| Species | G+C | `kmer` | `dnabert2` |
| --- | --- | --- | --- |
| human | 0.77 | not reproduced | not reproduced |
| mouse | 0.84 | not reproduced | not reproduced |
| rat | 0.86 | not reproduced | not reproduced |
| zebrafish | 0.84 | not reproduced | not reproduced |
| fruit fly | 0.57 | not reproduced | not reproduced |
| *C. elegans* | 0.70 | not reproduced | not reproduced |

G+C alone separates fly enhancer-candidate windows from their reference background at AUROC 0.57.

Honeybee reference promoter windows have mean 29.85% G+C against 34.30% in the sampled genomic backgrounds, giving G+C AUROC 0.37. The region-benchmark k-mer and DNABERT-2 AUROCs are 0.42 and 0.49 on their different windows; the older reference-table probe values are not reproduced.

For openness, the older reference-table mean correlations of the k-mer and DNABERT-2 probes are not reproduced. On the region benchmark, mean Pearson correlations over eight species are 0.46 for `generator`, 0.47 for `borzoi` and 0.53 for `generator-borzoi`; the k-mer and DNABERT-2 refits give 0.36 and 0.41. Across these five region-benchmark constructions and eight species, Pearson correlations span 0.11–0.76 and R² spans −2.13 to 0.53. These are species-held-out refits, not calibrated absolute openness measurements in new genomes.

## Scans of a held-out chromosome

What happens when probes call intervals along a chromosome? Chromosome scans measure interval precision and recall rather than isolated-window ranking. `bridge evaluate-calls` matches intervals sharing half the shorter interval's length; the base rate is the share of bases in reference elements, equivalent to random base-pair precision.

**Compact genomes:** frozen GENERator final-layer, mean-pooled probes refitted without the scored species scanned 6 Mb of Arabidopsis chromosome 4 (8–14 Mb) and fly chromosome arm 2L (5–11 Mb). They use 500 bp windows with no GENERator flank and the region-benchmark label rules, not the fine-tuned tile labels. Rows give reference counts, base rates and element-level calls, precision and recall at `--call-fraction 0.05`.

| Scan | References | Base rate | Calls | Precision | Recall |
| --- | --- | --- | --- | --- | --- |
| *Arabidopsis* promoters | 1,379 | 0.11 | 662 | 0.75 | 0.39 |
| *Arabidopsis* open chromatin | 2,414 | 0.19 | 636 | 0.78 | 0.20 |
| fly promoters | 1,032 | 0.08 | 580 | 0.47 | 0.31 |
| fly open chromatin | 1,594 | 0.07 | 591 | 0.36 | 0.15 |
| fly enhancer candidates | 188 | 0.016 | 598 | 0.03 | 0.09 |

At call fraction 0.05, the Arabidopsis k-mer promoter probe refitted without Arabidopsis has precision 0.23 and recall 0.11; accessible-chromatin precision is 0.37 and recall is 0.08. These refits train on the smaller region benchmark, not the bundled k-mer reference tables. K-mer base-pair precision is 1.8 and 1.5 times the base rate for those features.

**Mouse quarter-chromosome:** chromosome 19 positions 17.6–32.2 Mb contain 100 promoters covering 0.33%, 668 open regions covering 1.5% and 179 enhancer windows covering 0.6%. Mouse was excluded from probe fitting, not Borzoi pre-training.

For the mouse quarter-chromosome, rows give element-level calls, precision and recall by probe, threshold and feature. The saved GENERator and combined probe weights match the bundled files. Their region scan chooses call-fraction thresholds within that quarter; Borzoi rows instead restrict whole-chromosome calls to the quarter, with call-fraction thresholds chosen over the whole chromosome. This is not a comparison at an identical threshold-selection population.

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

For whole mouse chromosome 19, rows give element-level calls, precision and recall by probe, threshold and feature. Saved GENERator and Borzoi probe weights match the bundled files. GENERator rows concatenate four independently scanned quarters, including separately chosen call-fraction thresholds; Borzoi scans the chromosome as one sequence. The historical k-mer scan uses the stored thresholds of the reference-table probe, but its detector-file fingerprint was not retained.

| Detector | Thresholds | Feature | Calls | Precision | Recall |
| --- | --- | --- | --- | --- | --- |
| `-kmer` | stored | promoter | 893 | 0.40 | 0.53 |
| `-kmer` | stored | accessible chromatin | 4,844 | 0.14 | 0.22 |
| `-kmer` | stored | enhancer candidate | 4,523 | 0.04 | 0.23 |
| `-kmer` | `--call-fraction 0.01` | promoter | 962 | 0.38 | 0.55 |
| `-kmer` | `--call-fraction 0.01` | accessible chromatin | not reproduced | not reproduced | not reproduced |
| `-kmer` | `--call-fraction 0.01` | enhancer candidate | not reproduced | not reproduced | not reproduced |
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

**Rat chromosome 20:** rat is absent from Borzoi assay training. The 56.2 Mb chromosome has 425 reference promoters, 4,707 open regions covering 3.1% and 746 enhancer windows. Probe fitting exchanged mouse and rat roles. The saved rat k-mer refits use the smaller region benchmark, unlike bundled reference-table k-mer probes.

For these refitted probes on rat chromosome 20, rows give element-level calls, precision and recall by detector, threshold and feature. They are not scans with the shipped files.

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

On the mouse quarter-chromosome, call fraction 0.01 produces about twice as many promoter calls as reference promoters for GENERator and the combined probe. Borzoi-based probes have higher accessible-chromatin and enhancer-candidate precision in these rows, subject to the different threshold-selection populations stated above. The young-L1 analysis and repeat-filtering measurements are in [design evidence](design-evidence.md#how-should-scores-become-calls). Calibrate [call fractions on the genome](usage.md#choose-thresholds). The stored-threshold Borzoi promoter scan took 284.3 seconds for 61.43 Mb, or 4.63 seconds per megabase, on an A10G; runtime for another detector or genome is not established by that measurement.
