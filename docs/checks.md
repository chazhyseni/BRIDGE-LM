# Checks on the main results

Six checks on [results.md](results.md). Scores are average precision (AP) on scored 500 bp tiles, and intervals are 95% intervals from resampling genome blocks ([protocol.md](protocol.md#measures-and-uncertainty)). A difference is resolved when its interval excludes zero. These checks use several constructions: tile-only detector refits, the stored scores from flanked detector folds, and separately fitted probes or combiners. Only check 6 scores the bundled files as the package runs them.

| Check | Conclusion it tests | Answer |
| --- | --- | --- |
| [1. Training seed](#1-training-seed) | variation between training runs | standard deviation is below 0.01 in ten of eleven tile-only detector rows; flanked detector seed variation was not measured |
| [2. The cattle reference](#2-the-cattle-reference) | the predicted-gene combiner lowers AP in cattle | its loss is smaller with liver CAGE cluster midpoints filtered by overlap across six tissues; assay, coordinates and labels also change |
| [3. Gene models from another predictor](#3-gene-models-from-another-predictor) | portability of a Helixer-trained combiner to other gene models | substituting AUGUSTUS without untranslated regions lowers AP in ten species; this does not isolate untranslated regions |
| [4. Borzoi on sequence it was not trained on](#4-borzoi-on-mouse-sequence-it-was-not-trained-on) | the reference-table probe with Borzoi leads for distal accessibility in human and mouse | the lead holds on tiles outside Borzoi training inputs, within its training species |
| [5. AlphaGenome with its mouse setting](#5-alphagenome-with-its-mouse-setting) | sensitivity to AlphaGenome's organism setting | mean AP is not resolved upward for the mouse setting in lattice-trained probes, not the reference-table probes used in the main comparison |
| [6. The bundled files through the scan path](#6-the-bundled-files-through-the-scan-path) | the stored scores describe what the bundled files give, and the bundled Borzoi detectors improve on the fine-tuned ones | the fine-tuned files reproduce the stored AP wherever checked (accessibility in three species, start sites in two, enhancer candidates in cattle); the Borzoi files are lower in cattle and, over all tiles, in the sea anemone |

## 1. Training seed

**Does a result depend on the random seed of training? By about 0.01 for detectors that read each tile alone. The bundled detectors, which also read the flanks, were not retrained with other seeds.**

Tile-only GENERator-v2 layer-13 last-token detectors were refitted five times with different seeds, using the same tile-training construction and two epochs. They differ from the reported flanked detectors in input geometry and weights. They were scored on five of the six species supplying no training labels; *Klebsormidium* was not included. Each row gives AP for seed 0, the lowest and highest AP of the five runs, and their sample standard deviation. The enhancer row uses the accessibility-selected atlas reference described in [results.md](results.md#5-enhancer-candidates).

| Species | Element | First run | Range of five runs | Standard deviation |
| --- | --- | ---: | ---: | ---: |
| cattle | start sites | 0.568 | 0.535–0.572 | 0.015 |
| cattle | accessible, distal | 0.241 | 0.238–0.253 | 0.007 |
| cattle | enhancer candidates, distal | 0.159 | 0.152–0.159 | 0.003 |
| *Nematostella* | start sites | 0.292 | 0.292–0.312 | 0.008 |
| *Nematostella* | accessible, distal | 0.026 | 0.026–0.027 | 0.001 |
| *Candida* | start sites | 0.823 | 0.819–0.826 | 0.003 |
| *Candida* | accessible, distal | 0.437 | 0.431–0.448 | 0.006 |
| *Dimorphilus* | start sites | 0.522 | 0.522–0.534 | 0.006 |
| *Dimorphilus* | accessible, distal | 0.062 | 0.048–0.070 | 0.008 |
| *Oikopleura* | start sites | 0.283 | 0.283–0.290 | 0.003 |
| *Oikopleura* | accessible, distal | 0.214 | 0.204–0.214 | 0.004 |

The sample standard deviation over seeds is below 0.01 in ten of the eleven rows. For cattle start sites, which have 166 positive tiles, the five runs span 0.037 AP. This does not measure how the flanked detectors, their paired-fold comparisons or their differences from combiners vary over seeds.

Not measured: training-seed variation of the bundled flanked detectors and the flanked detectors refitted for the [cross-validation species](glossary.md#leave-one-out-species), each excluding the tested species and its fold partner. The separate combiner check holds detector scores fixed and varies individual tree-fitting seeds; the main results average three seeds ([results.md](results.md#3-gene-models-and-annotations)).

## 2. The cattle reference

**Does the cattle result change with another reference? Yes. Against liver CAGE cluster midpoints, optionally filtered by cross-tissue support, the predicted-gene combiner's loss is under 0.01 and no resolved gain appears. This does not establish that tissue coverage caused the original loss.**

On the liver RAMPAGE reference, stored scores give AP 0.70 for the promoter detector and 0.66 for the predicted-gene combiner. The detector scores use bundled promoter weights; the combiner scores come from the three-seed fitting construction, not a reload of the bundled combiner file ([results.md](results.md#3-gene-models-and-annotations)). The alternate reference starts from liver BovReg CAGE clusters, assigns their interval midpoints as start positions, and counts same-strand cluster overlap in six tissues: liver, lung, spleen, cerebral cortex, hypothalamus and subcutaneous fat. Liver itself counts toward support. This is not the union of all clusters from six tissues, and overlap count is not within-tissue replication. The source track restricts clusters to annotated promoter coordinates, so it is not annotation-independent. Assay, start-coordinate definition, positive labels and the scored-tile count all differ from the primary reference.

| Positive tiles | Number | Detector | With predicted genes, minus detector |
| --- | ---: | ---: | ---: |
| liver reference | 166 | 0.70 | −0.047 (−0.085 to −0.004) |
| liver CAGE midpoint, at least one tissue overlap | 3,150 | 0.28 | −0.003 (−0.009 to +0.005) |
| at least two tissue overlaps | 2,085 | 0.33 | −0.007 (−0.015 to +0.001) |
| at least three tissue overlaps | 1,640 | 0.36 | −0.009 (−0.017 to −0.001) |
| all six tissue overlaps | 532 | 0.61 | +0.003 (−0.008 to +0.019) |

The smaller loss under these alternate definitions establishes reference sensitivity, not an effect of adding tissues alone. The at-least-three-overlaps definition still has a resolved negative difference (−0.009, −0.017 to −0.001), while none of the alternate definitions gives a resolved gain.

## 3. Gene models from another predictor

**Does the Helixer-trained combiner work equally well with AUGUSTUS gene models? No. Substitution of AUGUSTUS models without untranslated regions puts it below the promoter detector in ten of fourteen species.**

The main results use Helixer. Here the same combiner-fitting construction was trained on Helixer-derived features but given AUGUSTUS 3.5.0 features for the scored species. It is not a combiner refitted to AUGUSTUS, nor a direct score from reloading the bundled combiner file. The cross-validation trees omit the test species from fitting rows but use detector-score columns from folds that mostly included it; the detector scores for that test species exclude it and its fold partner ([combiner method](methodology.md#gene-models-and-the-combiner)). AUGUSTUS was run on genome sequence with `--UTR=off` and the parameter sets listed below. This changes predictor, parameter training and feature distribution together with untranslated-region coverage; none of those factors was isolated.

The first table gives mean AP differences with 95% intervals for the cross-validation and independent test species. The second gives per-species differences for species absent from pre-training.

| Difference in AP for start sites | Cross-validation (8) | Independent (3) |
| --- | ---: | ---: |
| predicted gene start, AUGUSTUS minus Helixer | −0.153 (−0.168 to −0.136) | −0.149 (−0.175 to −0.127) |
| detector with AUGUSTUS genes, minus detector | −0.024 (−0.032 to −0.017) | −0.047 (−0.062 to −0.034) |
| detector with Helixer genes, minus detector | +0.012 (+0.004 to +0.019) | +0.008 (−0.008 to +0.024) |

| Difference in AP for start sites | *Dimorphilus* | *Oikopleura* | *Klebsormidium* |
| --- | ---: | ---: | ---: |
| predicted gene start, AUGUSTUS minus Helixer | −0.19 | −0.06 | −0.05 |
| detector with AUGUSTUS genes, minus detector | −0.03 | −0.03 | +0.04 |
| detector with Helixer genes, minus detector | +0.01 | +0.03 | +0.11 |

The AUGUSTUS substitution gives a resolved gain only in *Klebsormidium* (+0.04). The difference is unresolved in rat, zebrafish and worm, and resolved downward in ten species, by 0.01 to 0.10.

**Scope.** Without untranslated regions, AUGUSTUS gene boundaries need not match transcript starts. However, this comparison does not establish that untranslated regions caused the loss, or that every predictor with untranslated regions will help. It measures applying a Helixer-trained combiner construction to these AUGUSTUS outputs. A combiner trained on AUGUSTUS features and a controlled untranslated-region ablation were not tested.

Parameter sets used: `human` for human, mouse, rat and cattle; `zebrafish`; `fly`; `caenorhabditis`; `arabidopsis`; `saccharomyces_cerevisiae_S288C`; `candida_albicans`; `nematostella_vectensis`; `Argopecten_irradians` (a scallop) for *Dimorphilus*; `ciona` for *Oikopleura*; `Physcomitrium_patens` (a moss) for *Klebsormidium*.

## 4. Borzoi on mouse sequence it was not trained on

**Does the probe with Borzoi retain its distal-accessibility lead on held-out human and mouse tiles? Yes. This is a within-species region check, not cross-species transfer or a test of the bundled `*-generator-borzoi` detectors.**

The reference-table probe joins frozen GENERator layer-13 last-token vectors to Borzoi outputs, unlike the final-layer mean-pooled GENERator component in the bundled combined detectors. Borzoi was trained on human and mouse assays, with one of eight genomic folds reserved for testing. Thirty 1 Mb mouse blocks were placed in that fold outside the expanded training intervals; 60,000 tile coordinates pass the check. The detector is the mouse/worm-excluding flanked refit; the probe excludes mouse alone and uses different reference-table training and validation splits ([results.md](results.md#1-what-was-tested)). The region check tests tile coordinates, not every surrounding base of the long context read by Borzoi.

| Element | Positive tiles | Detector | Probe with Borzoi | Difference |
| --- | ---: | ---: | ---: | ---: |
| start sites | 229 | 0.73 | 0.61 | −0.117 (−0.160 to −0.070) |
| accessible, distal | 612 | 0.39 | 0.57 | +0.180 (+0.123 to +0.243) |
| enhancer candidates, distal | 3,132 | 0.52 | 0.48 | −0.038 (−0.085 to +0.003) |

On these tiles the reference-table probe with Borzoi is 0.18 above the detector for distal accessibility, 0.12 below it for start sites, and unresolved for enhancer candidates. Borzoi saw other mouse regions and assays. The result shows that the accessibility lead persists after excluding tile coordinates overlapping training inputs; it does not rule out all training-sequence exposure or all forms of memorisation.

For human, 12,600 tiles within 7 of the 45 evaluation blocks pass the same coordinate check; this does not mean that all seven whole blocks are free of training overlap. On those tiles the probe with Borzoi exceeds the human/fly-excluding detector for distal accessibility by +0.333 (+0.217 to +0.415), against +0.301 on all tiles. For enhancer candidates the difference is unresolved (+0.032, −0.035 to +0.113). Both human and mouse remain species Borzoi was trained on. The human enhancer detector is the fold with the loss anomaly reported in [results.md](results.md#5-enhancer-candidates); the separate mouse enhancer reference uses registry labels.

In *Dimorphilus* and *Oikopleura* the reference-table probe with Borzoi is below the bundled promoter detector by 0.23 and 0.12 AP. For distal accessibility it differs from the bundled accessibility detector by +0.057 (+0.020 to +0.104) and −0.064 (−0.076 to −0.049), respectively. These two species do not support a claim about every non-mammalian clade.

## 5. AlphaGenome with its mouse setting

**Does AlphaGenome's mouse setting improve these lattice-trained probes on average? No resolved mean improvement was measured. This is not the probe construction used for the main AlphaGenome comparison.**

AlphaGenome accepts a human or mouse organism setting. The main comparison uses human-setting embeddings with probes fitted to centred reference tables. This check instead fits probes to other species' lattice tiles for each setting, with a rotating validation species and the tested species alone excluded. It therefore measures the setting change within the lattice-trained construction, not the same change in the reference-table construction. Human and mouse test rows are omitted because AlphaGenome was trained on their assays, although they can supply probe fitting or validation tiles for other test species. Each cell is mean AP difference, mouse setting minus human setting. Enhancer rows use the accessibility-selected atlas reference in [results.md](results.md#5-enhancer-candidates), including budding yeast in the six-species mean.

| Mouse setting minus human setting | Cross-validation (6) | Independent (3) |
| --- | ---: | ---: |
| start sites | −0.005 (−0.014 to +0.010) | −0.021 (−0.040 to −0.003) |
| accessible, distal | −0.002 (−0.011 to +0.006) | −0.028 (−0.038 to −0.016) |
| enhancer candidates | +0.007 (−0.001 to +0.015) | −0.007 (−0.031 to +0.013) (cattle only) |

None of the three means over the six cross-validation species is resolved; individual species can have resolved differences of either sign. On the independent test species the mouse-setting mean is 0.02 to 0.03 lower for start sites and distal accessibility. The enhancer comparison is cattle alone. These results do not establish that the mouse setting cannot help a particular species or the reference-table probe construction.

## 6. The bundled files through the scan path

**Do the bundled files, run as the package runs them, give the scores reported for them? And do the bundled Borzoi detectors improve on the fine-tuned ones? The fine-tuned accessibility file reproduces the reported AP in all three species, the promoter file in the sea anemone and *Candida*, and the enhancer file in cattle, the only one of the three with an enhancer reference. The Borzoi files are lower than the fine-tuned files in cattle. In the sea anemone the Borzoi accessibility file is lower over all tiles and not resolved on distal tiles; in *Candida* the two are not resolved. The promoter file was not checked in cattle.**

[`scripts/lattice/shipped_job.py`](../scripts/lattice/shipped_job.py) loads a bundled detector by name from the installed package and scores one 500 bp window at every tile position through the package's scan path, with context read from the whole chromosome and the package's default precision. [`scripts/lattice/lshipped.py`](../scripts/lattice/lshipped.py) evaluates the scores. Cattle, the sea anemone and *Candida* supplied no fitting labels to any bundled detector. An ordinary `bridge scan` also averages overlapping windows every 125 bp and merges calls; that is not measured here.

The first table compares the scan path with the evaluation job's scores of the same weights, which the other pages report. AP is on distal tiles for accessible chromatin and enhancer candidates and on all scored tiles for start sites. The tile-score columns give the difference between the two scores of a tile.

| Bundled detector | Species | AP, scan path | AP, evaluation job | Median tile-score difference | Largest | Rank correlation |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `open_chromatin-generator-ft` | cattle | 0.290 | 0.290 | 0.00016 | 0.014 | 0.99999 |
| `open_chromatin-generator-ft` | sea anemone | 0.030 | 0.030 | 0.00098 | 0.058 | 0.99997 |
| `open_chromatin-generator-ft` | *Candida* | 0.461 | 0.460 | 0.00006 | 0.100 | 0.99999 |
| `promoter-generator-ft` | sea anemone | 0.504 | 0.503 | 0.00008 | 0.021 | 0.99997 |
| `promoter-generator-ft` | *Candida* | 0.923 | 0.923 | 0.00004 | 0.410 | 0.99999 |
| `enhancer-generator-ft` | cattle | 0.218 | 0.218 | 0.00032 | 0.016 | 0.99998 |
| `enhancer-generator-ft` | sea anemone | no reference | no reference | 0.00142 | 0.166 | 0.99995 |
| `enhancer-generator-ft` | *Candida* | no reference | no reference | 0.00011 | 0.102 | 0.99994 |

The second table compares two bundled files, both scored through the scan path on the same tiles. Cells give AP of the Borzoi file, AP of the fine-tuned file, and the difference with its 95% interval.

| `*-generator-borzoi` against `*-generator-ft` | Cattle | Sea anemone | *Candida* |
| --- | --- | --- | --- |
| accessible chromatin, distal | 0.167, 0.290: −0.123 (−0.175 to −0.070) | 0.028, 0.030: −0.002 (−0.016 to +0.005) | 0.479, 0.461: +0.019 (−0.035 to +0.074) |
| accessible chromatin, all tiles | 0.473, 0.618: −0.145 (−0.178 to −0.111) | 0.087, 0.154: −0.067 (−0.128 to −0.028) | 0.556, 0.543: +0.012 (−0.008 to +0.032) |
| enhancer candidates, distal | 0.166, 0.218: −0.052 (−0.100 to −0.009) | no reference | no reference |

On the cattle tiles the separately fitted probes of [results.md §4](results.md#4-accessible-chromatin-away-from-genes) and [§5](results.md#5-enhancer-candidates) that join GENERator layer 13 with Borzoi scored 0.300 for distal accessible chromatin and 0.320 for enhancer candidates. The bundled Borzoi files scored 0.167 and 0.166. The two constructions differ in GENERator layer and pooling, in the head and in how Borzoi is given its context, so results for those probes do not describe the bundled files.

Not measured: the promoter detector through the scan path in cattle, because that job reached its time limit first; the bundled `*-generator`, `*-dnabert2`, `*-kmer` and dense `*-borzoi` detectors on tiles; and any bundled file on a species outside its training panel other than these three.
