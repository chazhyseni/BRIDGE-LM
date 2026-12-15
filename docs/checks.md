# Checks on the main results

This page answers whether the main rankings change with training seed, reference definition, gene predictor, encoder setting or bundled-file scoring.

**What was scored.** The checks compare average precision, AP, on 500 bp tiles. AP is 0 to 1, higher is better. Checks use tile-only detector refits, stored flanked-detector scores and separately fitted probes or combiners; only check 6 scores bundled files through the package scan path. The [results construction key](results.md) defines detector, probe, combiner and the three species groups. Parentheses contain only 95% intervals from resampling genome blocks; a difference is resolved when its interval excludes zero; an unresolved difference leaves the methods' ordering uncertain rather than establishing equivalence. Distal means more than 1 kb from reference and annotated starts; see [protocol](protocol.md#measures-and-uncertainty).

The six checks separate sensitivity to analysis choices from tile-score compatibility of bundled files.

| Check | Question | Answer |
| --- | --- | --- |
| [Training seed](#1-training-seed) | Does a new training seed change tile-only AP? | Tile-only AP usually varies little across seeds; cattle start-site AP varies more. |
| [Cattle reference](#2-the-cattle-reference) | Does another reference change the combiner loss? | The predicted-gene combiner's start-site AP loss against the detector shrinks; no gain is resolved. |
| [Gene predictor](#3-gene-models-from-another-predictor) | Do AUGUSTUS features transfer to the Helixer-trained combiner? | With AUGUSTUS inputs, combiner start-site AP is below detector AP in most species. |
| [Borzoi regions](#4-borzoi-on-mouse-sequence-it-was-not-trained-on) | Does the probe lead persist outside training-tile coordinates? | The Borzoi-joined reference probe retains its distal-accessibility AP lead over the detector in human and mouse. |
| [AlphaGenome setting](#5-alphagenome-with-its-mouse-setting) | Does the mouse setting improve probe means? | No mean AP gain over the human setting is resolved. |
| [Bundled files](#6-the-bundled-files-through-the-scan-path) | Do stored APs match scan-path APs, and does Borzoi help? | Fine-tuned scan-path and evaluation APs closely agree; bundled Borzoi files lose to fine-tuned files in cattle and for accessibility on all sea-anemone tiles. |

## 1. Training seed

**Question:** Does a result depend on the random seed of training?

**Answer: Across five tile-only refits, AP standard deviation is below 0.01 in ten of eleven rows; cattle start sites have standard deviation 0.015.**

Most tile-only seed standard deviations are below 0.01 AP; minima and maxima describe five runs, not a confidence interval.

| Species and element | Seed-0 AP | Lowest AP across five seeds | Highest AP across five seeds | Sample standard deviation of AP |
| --- | --- | --- | --- | --- |
| cattle; start sites | 0.568 | 0.535 | 0.572 | 0.015 |
| cattle; accessible, distal | 0.241 | 0.238 | 0.253 | 0.007 |
| cattle; enhancer candidates, distal | 0.159 | 0.152 | 0.159 | 0.003 |
| sea anemone *Nematostella*; start sites | 0.292 | 0.292 | 0.312 | 0.008 |
| sea anemone; accessible, distal | 0.026 | 0.026 | 0.027 | 0.001 |
| Candida; start sites | 0.823 | 0.819 | 0.826 | 0.003 |
| Candida; accessible, distal | 0.437 | 0.431 | 0.448 | 0.006 |
| marine annelid *Dimorphilus*; start sites | 0.522 | 0.522 | 0.534 | 0.006 |
| marine annelid; accessible, distal | 0.062 | 0.048 | 0.070 | 0.008 |
| tunicate *Oikopleura*; start sites | 0.283 | 0.283 | 0.290 | 0.003 |
| tunicate; accessible, distal | 0.214 | 0.204 | 0.214 | 0.004 |

**Construction and limits.** Tile-only GENERator-v2 layer-13 last-token detectors were refitted five times, using two epochs and the same tile-training construction. They were scored on five of the six species supplying no training labels; green alga *Klebsormidium* was not included. Seed 0 is the first run. The enhancer row uses the accessibility-selected atlas reference in [results](results.md#5-enhancer-candidates).

For cattle start sites, which have 166 positive tiles, the five runs span 0.037 AP. Training-seed variation of flanked detectors, their paired-fold comparisons and their differences from combiners was not measured.

The separate [combiner seed check](results.md#3-gene-models-and-annotations) holds detector scores fixed and varies individual tree seeds; the main results average three seeds. The bundled flanked detectors and cross-validation flanked refits were not retrained with other seeds.

## 2. The cattle reference

**Question:** Does the cattle result change with another reference?

**Answer: With liver CAGE cluster midpoints, optionally filtered by cross-tissue overlap, the predicted-gene combiner loses under 0.01 AP and has no resolved gain.**

Alternative liver-CAGE definitions shrink the combiner loss; none gives a resolved gain.

| Cattle start-reference definition | Positive tiles, count | Detector AP | AP, predicted-gene combiner minus detector | 95% paired block interval |
| --- | --- | --- | --- | --- |
| Primary liver RAMPAGE reference | 166 | 0.70 | −0.047 | (−0.085 to −0.004) |
| liver CAGE midpoint, at least one tissue overlap | 3,150 | 0.28 | −0.003 | (−0.009 to +0.005) |
| at least two tissue overlaps | 2,085 | 0.33 | −0.007 | (−0.015 to +0.001) |
| at least three tissue overlaps | 1,640 | 0.36 | −0.009 | (−0.017 to −0.001) |
| all six tissue overlaps | 532 | 0.61 | +0.003 | (−0.008 to +0.019) |

**Construction and limits.** Stored liver-RAMPAGE scores give AP 0.70 for the start-site detector and 0.66 for the predicted-gene combiner. Detector scores use bundled weights; combiner scores use the three-seed fitting construction in [results](results.md#3-gene-models-and-annotations). The alternate reference uses liver BovReg CAGE cluster midpoints filtered by same-strand cluster overlap in six tissues: liver, lung, spleen, cerebral cortex, hypothalamus and subcutaneous fat. Liver counts toward support. These liver-based, annotation-restricted clusters measure cross-tissue overlap, not a six-tissue union or within-tissue replication. Assay, coordinates, positive labels and the number of scored tiles change together, so the result measures reference sensitivity rather than tissue coverage alone.

The smaller loss under these alternate definitions establishes reference sensitivity, not an effect of adding tissues alone. The at-least-three-overlaps definition still has a resolved negative difference −0.009, with 95% interval (−0.017 to −0.001), while none of the alternate definitions gives a resolved gain.

## 3. Gene models from another predictor

**Question:** Does a Helixer-trained combiner work equally well with AUGUSTUS gene models?

**Answer: Supplying AUGUSTUS outputs without untranslated regions lowers the combiner below the detector in ten of fourteen species.**

Substituting AUGUSTUS outputs lowers group-mean start-site AP relative to the detector. The table reports absolute AP differences between the named methods; positive values favour Method A.

| Species group | Method A | Method B | Mean AP, A minus B | 95% paired block interval |
| --- | --- | --- | --- | --- |
| Cross-validation species, eight | AUGUSTUS start distance | Helixer start distance | −0.153 | (−0.168 to −0.136) |
| Cross-validation species, eight | Helixer-trained combiner, AUGUSTUS features | Detector | −0.024 | (−0.032 to −0.017) |
| Cross-validation species, eight | Helixer-trained combiner, Helixer features | Detector | +0.012 | (+0.004 to +0.019) |
| Independent test species, three | AUGUSTUS start distance | Helixer start distance | −0.149 | (−0.175 to −0.127) |
| Independent test species, three | Helixer-trained combiner, AUGUSTUS features | Detector | −0.047 | (−0.062 to −0.034) |
| Independent test species, three | Helixer-trained combiner, Helixer features | Detector | +0.008 | (−0.008 to +0.024) |

For species absent from pre-training, the AUGUSTUS-input combiner trails the detector in marine annelid and tunicate, and exceeds it in green alga; point differences are shown and their intervals are not displayed.

| Species absent from pre-training | Method A | Method B | AP, A minus B |
| --- | --- | --- | --- |
| marine annelid | AUGUSTUS start distance | Helixer start distance | −0.19 |
| marine annelid | Helixer-trained combiner, AUGUSTUS features | Detector | −0.03 |
| marine annelid | Helixer-trained combiner, Helixer features | Detector | +0.01 |
| green alga | AUGUSTUS start distance | Helixer start distance | −0.05 |
| green alga | Helixer-trained combiner, AUGUSTUS features | Detector | +0.04 |
| green alga | Helixer-trained combiner, Helixer features | Detector | +0.11 |
| tunicate | AUGUSTUS start distance | Helixer start distance | −0.06 |
| tunicate | Helixer-trained combiner, AUGUSTUS features | Detector | −0.03 |
| tunicate | Helixer-trained combiner, Helixer features | Detector | +0.03 |

**Construction and limits.** The combiner trained on Helixer features was supplied AUGUSTUS 3.5.0 features without refitting, using `--UTR=off` and the parameter sets below. These are fitting-pipeline scores, not a bundled-combiner reload. Cross-validation uses the non-nested score columns described in [the combiner method](methodology.md#gene-models-and-the-combiner), while the scored species' detector excludes it and its fold partner. Predictor, parameter training, feature distribution and untranslated-region coverage all change together.

The AUGUSTUS substitution gives a resolved gain only in green alga, with AP difference +0.04. The difference is unresolved in rat, zebrafish and worm, and resolved downward in ten species, by 0.01 to 0.10.

**Limits.** AUGUSTUS boundaries without untranslated regions can differ from transcript starts. This test changes both the predictor and untranslated-region coverage, so their effects remain combined and gains for other predictors with untranslated regions remain unestablished. Refitting on AUGUSTUS and a controlled untranslated-region ablation were not measured.

Parameter sets used: `human` for human, mouse, rat and cattle; `zebrafish`; `fly`; `caenorhabditis`; `arabidopsis`; `saccharomyces_cerevisiae_S288C`; `candida_albicans`; `nematostella_vectensis`; `Argopecten_irradians`, a scallop, for marine annelid; `ciona` for tunicate; `Physcomitrium_patens`, a moss, for green alga.

<a id="4-borzoi-on-mouse-sequence-it-was-not-trained-on"></a>

## 4. Borzoi on tiles outside training intervals

**Question:** Does the reference probe with Borzoi retain its distal-accessibility lead on human and mouse tiles outside its training intervals?

**Answer: The lead persists after excluding overlapping tile coordinates in both species.**

On checked mouse coordinates the reference probe leads for accessibility but trails for start sites; AP is 0 to 1, higher is better.

| Element on coordinate-filtered mouse tiles | Positive tiles, count | Detector AP | Reference probe with Borzoi AP | AP, probe minus detector | 95% paired block interval |
| --- | --- | --- | --- | --- | --- |
| start sites | 229 | 0.73 | 0.61 | −0.117 | (−0.160 to −0.070) |
| accessible, distal | 612 | 0.39 | 0.57 | +0.180 | (+0.123 to +0.243) |
| enhancer candidates, distal | 3,132 | 0.52 | 0.48 | −0.038 | (−0.085 to +0.003) |

**Construction and limits.** Borzoi was trained on human and mouse assays, reserving one of eight genomic folds for testing. Thirty 1 Mb mouse blocks outside expanded training intervals in that fold yield 60,000 checked tile coordinates. The detector is the mouse/worm-excluding flanked refit; the reference probe excludes mouse alone and uses the distinct construction defined in [results](results.md#1-what-was-tested). The check concerns tile-coordinate overlap; independence of every surrounding base in Borzoi's long input context was not established. The reference probe uses layer-13 last-token GENERator vectors, while bundled combined detectors use final-layer mean pooling.

On the checked mouse tiles, the reference probe with Borzoi is 0.18 AP above the detector for distal accessibility and 0.12 below for start sites; the enhancer-candidate difference is unresolved. This is within-training-species region testing: Borzoi saw other mouse regions and assays, and exclusion of tile overlaps does not rule out every form of memorisation.

For human, 12,600 tiles within 7 of the 45 evaluation blocks pass the same coordinate check; this does not mean that all seven whole blocks are free of training overlap. On those tiles the probe with Borzoi exceeds the human/fly-excluding detector for distal accessibility by +0.333 (+0.217 to +0.415), against +0.301 on all tiles. For enhancer candidates the difference is unresolved +0.032, with 95% interval (−0.035 to +0.113). Both human and mouse remain species Borzoi was trained on. The human enhancer detector is the fold with the loss anomaly reported in [results.md](results.md#5-enhancer-candidates); the separate mouse enhancer reference uses registry labels.

In marine annelid and tunicate the reference-table probe with Borzoi is below the bundled start-site detector by 0.23 and 0.12 AP. For distal accessibility it differs from the bundled accessibility detector by +0.057 (+0.020 to +0.104) and −0.064 (−0.076 to −0.049), respectively. These two species do not support a claim about every non-mammalian clade.

## 5. AlphaGenome with its mouse setting

**Question:** Does AlphaGenome's mouse setting improve these tile-trained probes on average?

**Answer: No mean improvement is resolved over the six cross-validation species; independent-test start-site and accessibility means are lower.**

No cross-validation group-mean setting change is resolved; positive AP differences favour the mouse setting.

| Test population | Element | Mean AP, mouse setting minus human setting | 95% paired block interval |
| --- | --- | --- | --- |
| Cross-validation species, six | start sites | −0.005 | (−0.014 to +0.010) |
| Cross-validation species, six | accessible, distal | −0.002 | (−0.011 to +0.006) |
| Cross-validation species, six | enhancer candidates | +0.007 | (−0.001 to +0.015) |
| Independent test species, three | start sites | −0.021 | (−0.040 to −0.003) |
| Independent test species, three | accessible, distal | −0.028 | (−0.038 to −0.016) |
| Cattle only | enhancer candidates | −0.007 | (−0.031 to +0.013) |

**Construction and limits.** AlphaGenome accepts a human or mouse organism setting. This check fits probes to other species' evaluation tiles for each setting, with rotating validation species and the tested species alone excluded. The main reference-table AlphaGenome probes use human-setting embeddings and were not retested. Human and mouse, AlphaGenome assay-training species, are omitted from test rows but may supply fitting or validation tiles for other test species. The six-species enhancer mean includes budding yeast and uses the accessibility-selected atlas reference described in [results](results.md#5-enhancer-candidates).

None of the three means over six cross-validation species is resolved; individual species can have resolved differences of either sign. The independent-test mouse-setting means are 0.02 to 0.03 lower for start sites and distal accessibility. The enhancer comparison uses cattle alone. These are group means for this tile-trained construction; a particular species or the reference-table construction can differ.

## 6. The bundled files through the scan path

**Question:** Do bundled-file scan-path APs match stored evaluation APs, and do bundled Borzoi files improve on fine-tuned files?

**Answer: The fine-tuned files closely match stored APs wherever checked; Borzoi files are lower in cattle and for accessibility on all sea-anemone tiles, with unresolved distal sea-anemone and Candida differences.**

Fine-tuned scan-path APs closely match the evaluation job: accessibility in three species, start sites in sea anemone and Candida, and enhancer candidates in cattle. Accessibility and candidate APs use distal tiles; start-site AP uses all scored tiles. Cattle start-site scan-path AP was not measured.

| Bundled detector | Species | Scan-path AP | Evaluation-job AP |
| --- | --- | --- | --- |
| `open_chromatin-generator-ft` | cattle | 0.290 | 0.290 |
| `open_chromatin-generator-ft` | sea anemone | 0.030 | 0.030 |
| `open_chromatin-generator-ft` | Candida | 0.461 | 0.460 |
| `promoter-generator-ft` | sea anemone | 0.504 | 0.503 |
| `promoter-generator-ft` | Candida | 0.923 | 0.923 |
| `enhancer-generator-ft` | cattle | 0.218 | 0.218 |
| `enhancer-generator-ft` | sea anemone | no reference | no reference |
| `enhancer-generator-ft` | Candida | no reference | no reference |

Rankings closely agree even where individual tile scores differ; discrepancy means the absolute value of each tile's scan-path score minus its evaluation-job score, on the 0 to 1 score scale, and rank agreement is Spearman correlation, higher is better.

| Bundled detector | Species | Median absolute tile-score difference | Largest absolute tile-score difference | Spearman rank correlation |
| --- | --- | --- | --- | --- |
| `open_chromatin-generator-ft` | cattle | 0.00016 | 0.014 | 0.99999 |
| `open_chromatin-generator-ft` | sea anemone | 0.00098 | 0.058 | 0.99997 |
| `open_chromatin-generator-ft` | Candida | 0.00006 | 0.100 | 0.99999 |
| `promoter-generator-ft` | sea anemone | 0.00008 | 0.021 | 0.99997 |
| `promoter-generator-ft` | Candida | 0.00004 | 0.410 | 0.99999 |
| `enhancer-generator-ft` | cattle | 0.00032 | 0.016 | 0.99998 |
| `enhancer-generator-ft` | sea anemone | 0.00142 | 0.166 | 0.99995 |
| `enhancer-generator-ft` | Candida | 0.00011 | 0.102 | 0.99994 |

Bundled Borzoi files score lower than fine-tuned files in cattle and for accessibility on all sea-anemone tiles; other measured differences are unresolved. Both files use the scan path and the same tiles. Positive AP differences favour Borzoi; intervals are paired block intervals, not computed from the rounded APs.

| Species | Element and scoring tiles | Borzoi-file AP | Fine-tuned-file AP | AP, Borzoi minus fine-tuned | 95% paired block interval |
| --- | --- | --- | --- | --- | --- |
| cattle | accessible chromatin, distal | 0.167 | 0.290 | −0.123 | (−0.175 to −0.070) |
| sea anemone | accessible chromatin, distal | 0.028 | 0.030 | −0.002 | (−0.016 to +0.005) |
| Candida | accessible chromatin, distal | 0.479 | 0.461 | +0.019 | (−0.035 to +0.074) |
| cattle | accessible chromatin, all tiles | 0.473 | 0.618 | −0.145 | (−0.178 to −0.111) |
| sea anemone | accessible chromatin, all tiles | 0.087 | 0.154 | −0.067 | (−0.128 to −0.028) |
| Candida | accessible chromatin, all tiles | 0.556 | 0.543 | +0.012 | (−0.008 to +0.032) |
| cattle | enhancer candidates, distal | 0.166 | 0.218 | −0.052 | (−0.100 to −0.009) |
| sea anemone | enhancer candidates, distal | no reference | no reference | no reference | no reference |
| Candida | enhancer candidates, distal | no reference | no reference | no reference | no reference |

**Construction and limits.** [`scripts/lattice/shipped_job.py`](../scripts/lattice/shipped_job.py) loads each bundled detector from the installed package, reads whole-chromosome context and scores one 500 bp window at every tile position at the package's default precision. [`scripts/lattice/lshipped.py`](../scripts/lattice/lshipped.py) evaluates the scores. Cattle, sea anemone and Candida supplied no fitting labels to any bundled detector. Ordinary `bridge scan` averages overlapping windows every 125 bp and merges calls; that operation was not measured here.

On the cattle tiles the separately fitted probes of [results.md §4](results.md#4-accessible-chromatin-away-from-genes) and [§5](results.md#5-enhancer-candidates) that join GENERator layer 13 with Borzoi scored 0.300 for distal accessible chromatin and 0.320 for enhancer candidates. The bundled Borzoi files scored 0.167 and 0.166. The two constructions differ in GENERator layer and pooling, in the head and in how Borzoi is given its context, so results for those probes do not describe the bundled files.

Not measured: the start-site detector through the scan path in cattle, because that job reached its time limit first; the bundled `*-generator`, `*-dnabert2`, `*-kmer` and dense `*-borzoi` detectors on tiles; and any bundled file on a species outside its training panel other than these three.
