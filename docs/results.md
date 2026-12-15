# Results

This page answers how well BRIDGE-LM ranks regulatory reference labels on sampled genome tiles and reporter-tested sequences.

**What was scored.** A tile is a 500 bp scored window; a flank is the surrounding sequence. Detector rows use GENERator-v2 fine-tuned for two epochs with layer 13, last-token pooling and reverse-complement averaging, reading each tile with up to 500 bp on either side. The eight **cross-validation species** use refits excluding the test species and its fold partner, with another species for validation. The six other species use the adapter and linear-head weights bundled as `*-generator-ft`. The independent test species supplied no fitting or validation labels; species absent from pre-training use the same weights. Earlier tile-only results from both groups informed flank selection. Cross-validation results informed tool design. These are label-exclusion tests, distinct from encoder pre-training absence.

**Probes and combiners.** A probe is a separately fitted linear classifier on frozen GENERator-v2 layer-13 last-token vectors; the reference probe with Borzoi joins those vectors to Borzoi outputs. Reference probes use centred positives, genomic backgrounds, single-species exclusions and rotating validation species. Candidate-tile probes use other species' candidate-labelled tiles with the tested species alone excluded. Neither is a bundled `*-generator` or `*-generator-borzoi` file, whose GENERator component uses final-layer mean pooling. Borzoi and AlphaGenome were trained on human and mouse assays, so those rows measure within-training-species performance. Method comparisons compare these complete fitting constructions, rather than isolating fine-tuning or adding Borzoi.

**Combiner cross-fitting.** The `ft2+geo` and `ft2+annot` constructions correspond to `tss-genes` and `tss-annotation`. They average three differently seeded gradient-boosted trees, using three detector scores, G+C content, CpG ratio, masked-base fraction, predicted-gene features or annotated-start distance, and their within-genome ranks. Trees exclude the test species, but most detectors producing the trees' training-score columns included that species. Cross-validation combiner results are therefore exploratory, with non-nested species exclusions. The other six species have no such training-label path. Combiner scores come from this fitting pipeline, not reloading bundled combiner files. Gene-feature and annotation tree baselines also include sequence descriptors. Comparing a combiner with the start-site detector adds other detectors, descriptors and learned trees as well as gene information. See [the combiner method](methodology.md#gene-models-and-the-combiner).

**Labels.** Start sites come from EPDnew or from measured start clusters matched to the annotation, accessible chromatin from regions open in two or more experiments, and enhancer candidates from the ENCODE registry in human and mouse or EnhancerAtlas 3.0 in other species. Enhancer candidates were not tested for activity. The atlas context selection uses accessibility labels on the evaluation tiles, so those candidate results are conditional on that selection; see [section 5](#5-enhancer-candidates). The rules and their species-specific exceptions are in [protocol.md](protocol.md#targets-and-label-rules).

**Measures.** Results tables use average precision, AP, on all element-scored tiles; AP is 0 to 1, higher is better. Figures use **top-ranked share**: of the N highest-scoring tiles, where N is the number labelled positive, the percentage labelled positive. A random ranking gives the percentage of all scored tiles labelled positive. Tables in section 6 retain some shares as fractions, explicitly labelled, to preserve their reported scale. Parentheses contain only 95% intervals; detector intervals resample genome blocks, VISTA intervals resample elements and DeepSTARR intervals resample sequences. A difference is **resolved** when its interval excludes zero; an unresolved difference is not an equivalence result. Scores measure reference agreement, not ordinary overlapping scans or merged-call accuracy.

The [protocol](protocol.md) defines the procedure, and [checks](checks.md) reports six sensitivity and bundled-file checks.

## Summary
Start-site detector AP ranges from 0.30 in worm *C. elegans* to 0.92 in budding yeast among the cross-validation species, and from 0.50 in sea anemone *Nematostella* to 0.92 in Candida among the independent test species. Distal-accessibility AP ranges from 0.28 in human, rat and budding yeast to 0.78 in Arabidopsis across the eight cross-validation species. Distal enhancer-candidate AP ranges from 0.30 in rat to 0.76 in worm across seven cross-validation species; cattle reaches 0.22.

The annotation combiner has higher group-mean start-site AP than the detector. All AP columns on this page run from 0 to 1; higher is better.
| Species group | Start-site detector mean AP | Annotation combiner mean AP |
| --- | --- | --- |
| Cross-validation species, eight | 0.66 | 0.72 |
| Independent test species, three | 0.71 | 0.78 |

The six other species have the following individual APs; no species absent from pre-training has an enhancer-candidate reference.
| Species | Start-site detector AP | Annotation combiner AP | Distal-accessibility detector AP | Distal enhancer-candidate detector AP |
| --- | --- | --- | --- | --- |
| cattle | 0.70 | 0.72 | 0.29 | 0.22 |
| sea anemone | 0.50 | 0.70 | 0.03 | no reference |
| Candida | 0.92 | 0.91 | 0.46 | no reference |
| marine annelid | 0.73 | 0.83 | 0.06 | no reference |
| tunicate | 0.41 | 0.56 | 0.24 | no reference |
| green alga | 0.22 | 0.41 | not measured | no reference |

Random-ranking AP varies across species: 0.002 to 0.24 for start sites, 0.005 to 0.17 for distal accessibility and 0.006 to 0.53 for distal enhancer candidates. The species tables below give matched random levels.

The annotation combiner gains 0.06 to 0.15 mean AP over the start-site detector across the three groups. The predicted-gene combiner gains about 0.01 in the first two groups, unresolved in the independent test species, and 0.05 in species absent from pre-training; it lowers AP in cattle. The sections below distinguish strong start-site rankings, species-dependent accessibility, candidate-reference agreement and weak reporter-activity rankings.

## 1. What was tested
- **Cross-validation species:** eight species used for design selection; their estimates can be optimistic.
- **Independent test species:** three species supplied no fitting or validation labels. The 1,500 bp stored-input description equals a 500 bp tile with 500 bp flanks.
- **Species absent from pre-training:** three species. This group label refers to marine annelid *Dimorphilus*, tunicate *Oikopleura* and green alga *Klebsormidium*. A stored genus-level inventory of the [published GENERator-v2 corpus](https://huggingface.co/datasets/GenerTeam/pretrain_data_eukaryote) has no marine annelid, including its former name *Dinophilus*, or tunicate entry. It lists seven green alga accessions, all identified by [NCBI](https://www.ncbi.nlm.nih.gov/nuccore/?term=NC_024167.1%20OR%20NC_082069.1%20OR%20NC_082070.1%20OR%20NC_082071.1%20OR%20NC_082072.1%20OR%20NC_082073.1%20OR%20NC_082074.1) as chloroplast or plastid genomes. Nuclear-genome absence is inferred from that inventory, not independently established by a complete audit of pre-training sequences. All three are absent from [Helixer's published training and validation species lists](https://github.com/usadellab/Helixer/blob/main/docs/model_overview.md).

The inventory gives sampled tiles; the label tables give positive counts and their share of element-scored tiles, a different denominator. Element-specific exclusions are defined in [the protocol](protocol.md#targets-and-label-rules). Distal tiles lie more than 1 kb from every reference and annotated start site.

**Cross-validation species**. These are sampled tiles before element-specific exclusions; larger counts mean more sampled tiles, not greater accuracy.
| Species | Assembly | Sampled tiles, count |
| --- | --- | --- |
| human | hg38 | 90,000 |
| mouse | mm10 | 88,224 |
| rat | rn6 | 85,570 |
| zebrafish | danRer11 | 89,281 |
| fly | dm6 | 39,979 |
| worm | ce11 | 40,000 |
| Arabidopsis | TAIR10 | 39,996 |
| budding yeast | sacCer3 | 24,134 |

**Independent test species**. These are sampled tiles before element-specific exclusions; larger counts mean more sampled tiles, not greater accuracy.
| Species | Assembly | Sampled tiles, count |
| --- | --- | --- |
| cattle | ARS-UCD1.2 | 89,996 |
| sea anemone | jaNemVect1.1 | 39,977 |
| Candida | ASM18296v3 | 28,524 |

**Species absent from pre-training**. These are sampled tiles before element-specific exclusions; larger counts mean more sampled tiles, not greater accuracy.
| Species | Assembly | Sampled tiles, count |
| --- | --- | --- |
| marine annelid | GCA_904063045.1 | 137,460 |
| tunicate | ASM20953v1 | 95,316 |
| green alga | ASM70883v1 | 128,017 |

Positive counts are reference labels, not detector predictions; higher counts mean more labelled tiles.
| Species | Start-site positive tiles, count | Distal-accessibility positive tiles, count | Distal candidate-positive tiles, count |
| --- | --- | --- | --- |
| human | 488 | 1,544 | 13,449 |
| mouse | 332 | 710 | 3,534 |
| rat | 154 | 1,209 | 2,915 |
| zebrafish | 337 | 6,921 | 2,841 |
| fly | 2,170 | 902 | 6,432 |
| worm | 1,402 | 312 | 2,522 |
| Arabidopsis | 4,110 | 1,326 | 276 |
| budding yeast | 4,698 | 57 | 328 |
| cattle | 166 | 439 | 467 |
| sea anemone | 512 | 667 | no reference |
| Candida | 4,848 | 587 | no reference |
| marine annelid | 7,346 | 424 | no reference |
| tunicate | 5,672 | 3,536 | no reference |
| green alga | 2,867 | not measured | no reference |

Positive percentages use the tiles scored for each element, not all sampled tiles; these are reference prevalence, not detector accuracy.
| Species | Start-site positive share, % | Distal-accessibility positive share, % | Distal candidate-positive share, % |
| --- | --- | --- | --- |
| human | 0.5% | 2.0% | 22.8% |
| mouse | 0.4% | 0.9% | 4.9% |
| rat | 0.2% | 1.5% | 4.0% |
| zebrafish | 0.4% | 8.6% | 3.9% |
| fly | 5.7% | 3.8% | 52.8% |
| worm | 3.6% | 2.3% | 22.0% |
| Arabidopsis | 11.4% | 11.0% | 3.0% |
| budding yeast | 23.3% | 1.2% | 7.3% |
| cattle | 0.2% | 0.5% | 0.6% |
| sea anemone | 1.3% | 2.2% | no reference |
| Candida | 24.2% | 16.8% | no reference |
| marine annelid | 5.7% | 0.5% | no reference |
| tunicate | 6.8% | 9.1% | no reference |
| green alga | 2.3% | not measured | no reference |

The first eleven species cover 20 or 45 randomly placed 1 Mb blocks, or the whole genome for the two yeasts. The last three cover every sequence of at least 100 kb; green alga has 341 such sequences. Tiles with more than 10% unknown bases are excluded. Of 128,017 green-alga tiles, 124,227 are scored for start sites.

**Average precision, AP,** averages precision as the score threshold recovers positive tiles; tied scores enter together. For three positives ranked first, second and tenth, AP is [1/1 + 2/2 + 3/10] / 3 = 0.77. It uses all scored tiles at each genome's positive share. **Random-ranking AP** is the positive-tile share used as a reference level. It differs 100-fold: start sites are 0.5% of human tiles and 23% of budding-yeast tiles. Compare methods within species. **Block intervals** use 1,000 resamples of the same genome blocks for both methods; they describe sampled-region variation, not training-run variation.

## 2. Transcription start sites
**Can the detector locate reference start sites in a species excluded from its fitting labels? Yes, in all fourteen; its AP exceeds the separately fitted frozen GENERator probe in every species.** The plot shows top-ranked share, not AP or merged-call accuracy; combiner cross-validation is non-nested.

![Share of top-ranked tiles holding a reference start site, per species: detector scores and three-detector combiners with gene-model features](figures/accuracy-start-sites.svg)

The values are tabulated in [section 6](#6-what-the-top-ranked-windows-contain).

The detector exceeds the frozen reference probe in every species. Annotated-start and predicted-gene-start scores rank tiles by distance to the nearest annotated transcript start or Helixer-predicted 5′ gene end. The cattle reference covers liver RAMPAGE; the marine-annelid annotation used the same CAGE start data, so its annotation comparator is not independent. Tunicate and green-alga start data lack replicates.

**Cross-validation species**. The detector ranks start sites above random; AP is 0 to 1, higher is better. Combiner cross-validation is non-nested.
| Species | Detector AP | 95% block interval | Predicted-gene combiner AP | 95% block interval | Annotation combiner AP | 95% block interval |
| --- | --- | --- | --- | --- | --- | --- |
| human | 0.64 | (0.59–0.68) | 0.67 | (0.63–0.71) | 0.72 | (0.68–0.77) |
| mouse | 0.66 | (0.60–0.71) | 0.65 | (0.60–0.71) | 0.79 | (0.74–0.83) |
| rat | 0.65 | (0.55–0.71) | 0.65 | (0.54–0.72) | 0.73 | (0.64–0.80) |
| zebrafish | 0.45 | (0.40–0.52) | 0.45 | (0.38–0.51) | 0.52 | (0.45–0.59) |
| fly | 0.76 | (0.72–0.78) | 0.83 | (0.81–0.85) | 0.88 | (0.86–0.90) |
| worm | 0.30 | (0.27–0.33) | 0.32 | (0.29–0.35) | 0.32 | (0.29–0.34) |
| Arabidopsis | 0.90 | (0.88–0.91) | 0.90 | (0.88–0.91) | 0.89 | (0.88–0.91) |
| budding yeast | 0.92 | (0.91–0.93) | 0.90 | (0.89–0.90) | 0.92 | (0.91–0.93) |

**Independent test species**. The detector ranks start sites above random; AP is 0 to 1, higher is better. Combiner cross-validation is non-nested.
| Species | Detector AP | 95% block interval | Predicted-gene combiner AP | 95% block interval | Annotation combiner AP | 95% block interval |
| --- | --- | --- | --- | --- | --- | --- |
| cattle | 0.70 | (0.65–0.76) | 0.66 | (0.60–0.73) | 0.72 | (0.67–0.78) |
| sea anemone | 0.50 | (0.46–0.56) | 0.59 | (0.55–0.63) | 0.70 | (0.67–0.74) |
| Candida | 0.92 | (0.91–0.94) | 0.91 | (0.89–0.92) | 0.91 | (0.90–0.92) |

**Species absent from pre-training**. The detector ranks start sites above random; AP is 0 to 1, higher is better. Combiner cross-validation is non-nested.
| Species | Detector AP | 95% block interval | Predicted-gene combiner AP | 95% block interval | Annotation combiner AP | 95% block interval |
| --- | --- | --- | --- | --- | --- | --- |
| marine annelid | 0.73 | (0.70–0.75) | 0.74 | (0.71–0.76) | 0.83 | (0.81–0.84) |
| tunicate | 0.41 | (0.38–0.43) | 0.44 | (0.41–0.46) | 0.56 | (0.54–0.58) |
| green alga | 0.22 | (0.20–0.25) | 0.34 | (0.32–0.36) | 0.41 | (0.39–0.44) |

The detector exceeds the frozen reference probe in every species; AP is 0 to 1, higher is better.
| Species | Random-ranking AP | Annotated-start distance AP | Predicted-start distance AP | Frozen reference-probe AP |
| --- | --- | --- | --- | --- |
| human | 0.005 | 0.50 | 0.46 | 0.54 |
| mouse | 0.004 | 0.54 | 0.30 | 0.53 |
| rat | 0.002 | 0.52 | 0.31 | 0.46 |
| zebrafish | 0.004 | 0.39 | 0.17 | 0.26 |
| fly | 0.057 | 0.81 | 0.70 | 0.37 |
| worm | 0.036 | 0.12 | 0.13 | 0.16 |
| Arabidopsis | 0.114 | 0.59 | 0.75 | 0.72 |
| budding yeast | 0.233 | 0.81 | 0.77 | 0.61 |
| cattle | 0.002 | 0.22 | 0.30 | 0.47 |
| sea anemone | 0.013 | 0.30 | 0.21 | 0.26 |
| Candida | 0.242 | 0.81 | 0.78 | 0.66 |
| marine annelid | 0.057 | 0.57 | 0.38 | 0.45 |
| tunicate | 0.068 | 0.37 | 0.19 | 0.24 |
| green alga | 0.023 | 0.32 | 0.15 | 0.06 |

Group means summarise methods within the same species group; AP is 0 to 1, higher is better.
| Species group | Annotated-start distance mean AP | Predicted-start distance mean AP | Reference-probe mean AP |
| --- | --- | --- | --- |
| Cross-validation species | 0.54 | 0.45 | 0.46 |
| Independent test species | 0.44 | 0.43 | 0.46 |

Group-mean start-site AP is 0.66 for the detector, 0.67 for the predicted-gene combiner and 0.72 for the annotation combiner in cross-validation species; corresponding independent-test means are 0.71, 0.72 and 0.78. Higher AP is better.

The detector is above the probe in every species. The table below gives the mean difference in AP for each group of species.
| Species group | Method A | Method B | Mean AP, A minus B | 95% paired block interval |
| --- | --- | --- | --- | --- |
| Cross-validation species | Detector | probe | +0.203 | (+0.190 to +0.216) |
| Independent test species | Detector | probe | +0.245 | (+0.214 to +0.277) |
| Species absent from pre-training | Detector | probe | +0.202 | (+0.192 to +0.211) |
| Cross-validation species | Detector | probe with Borzoi | +0.195 | (+0.184 to +0.207) |
| Independent test species | Detector | probe with Borzoi | +0.185 | (+0.152 to +0.219) |
| Species absent from pre-training; two species | Detector | probe with Borzoi | +0.171 | (+0.160 to +0.181) |

The detector also scores higher than the distance to a predicted gene start in all fourteen species, and higher than the distance to an annotated start in twelve. Fly and green alga are the two exceptions.

**Simpler scores.** In mammals G+C content alone reaches AP 0.19 to 0.32. Outside mammals none of these composition baselines exceeds 0.30. The table gives AP for G+C content, the observed-to-expected CpG ratio, a linear probe on 6-mer counts and the reference-table probe with Borzoi. These are separately fitted probes, not bundled detectors; human and mouse Borzoi rows are not cross-species transfer tests.
| Species | G+C-ranking AP | CpG-ratio-ranking AP | 6-mer-probe AP | 6-mer 95% block interval | Reference probe with Borzoi AP |
| --- | --- | --- | --- | --- | --- |
| human | 0.20 | 0.19 | 0.29 | (0.24–0.34) | 0.56 |
| mouse | 0.32 | 0.23 | 0.36 | (0.28–0.44) | 0.55 |
| rat | 0.19 | 0.11 | 0.22 | (0.13–0.32) | 0.50 |
| zebrafish | 0.01 | 0.02 | 0.01 | (0.01–0.02) | 0.18 |
| fly | 0.06 | 0.11 | 0.09 | (0.07–0.11) | 0.35 |
| worm | 0.05 | 0.04 | 0.06 | (0.05–0.07) | 0.18 |
| Arabidopsis | 0.12 | 0.21 | 0.17 | (0.14–0.20) | 0.72 |
| budding yeast | 0.23 | 0.28 | 0.30 | (0.29–0.32) | 0.66 |

On the independent test species G+C content reaches 0.09, 0.01 and 0.21 in cattle, sea anemone and Candida, and the probe with Borzoi 0.63, 0.30 and 0.65.

**Where the detector is weakest.**

- green alga, 0.22. The alga's nearest training species are flowering plants. The detector still reaches ten times the random level, and gene models add more here than in any other species as detailed in section 3.
- Worm, 0.30. The worm reference lists 7,120 start sites in the genome. Of the worm tiles that hold an annotated start, 14% hold a reference start, against 52 to 81% in the other seven cross-validation species: the test tiles hold 6,293 annotated starts and 1,402 reference starts. Predictions at genuine starts absent from the reference count as errors. Their number and the effect on each method's AP were not measured. The annotated-start score reaches only 0.12 there.
- Zebrafish reaches AP 0.45 and tunicate reaches AP 0.41.

**What the flanks contribute.** Detectors refitted without flanks have lower start-site AP in all fourteen species, by 0.08 to 0.27. The two procedures start with the same sampled central tiles, but de-duplication acts on their different input sequences: for the human/fly-excluding promoter fold, tile-only training retained 150,246 background examples and flanked training retained 150,248. The earlier construction trained on up to 500 centred positive windows per species is 0.22 below the flanked tile-trained detector on the cross-validation species +0.222, with 95% interval (+0.207 to +0.236). That comparison changes example geometry, sample count, species panel, labels, training duration of three epochs versus two, test/validation splits and flanks. It does not isolate tile training or fine-tuning. The tile-only versus flanked comparison is narrower, but still compares separately trained weights; see [design-evidence.md](design-evidence.md#how-much-flanking-sequence).
## 3. Gene models and annotations
**Do combiners with gene-model features improve start-site AP? The annotation combiner improves the group means. The predicted-gene combiner adds little on average in the cross-validation and independent test species and more in the three species absent from pre-training.**

The annotation combiner improves group-mean AP, while the predicted-gene combiner's independent-test mean gain remains unresolved. Positive differences favour Method A; all differences are absolute AP differences, not percentages. Cross-validation rows use the non-nested combiner construction defined above.
| Species group | Method A | Method B | Mean AP, A minus B | 95% paired block interval |
| --- | --- | --- | --- | --- |
| Cross-validation species | Predicted-gene combiner | detector | +0.012 | (+0.004 to +0.019) |
| Independent test species | Predicted-gene combiner | detector | +0.008 | (−0.008 to +0.024) |
| Species absent from pre-training | Predicted-gene combiner | detector | +0.052 | (+0.046 to +0.058) |
| Cross-validation species | Annotation combiner | detector | +0.064 | (+0.054 to +0.075) |
| Independent test species | Annotation combiner | detector | +0.069 | (+0.055 to +0.082) |
| Species absent from pre-training | Annotation combiner | detector | +0.147 | (+0.140 to +0.155) |
| Cross-validation species | Predicted-gene combiner | predicted gene start | +0.222 | (+0.208 to +0.235) |
| Independent test species | Predicted-gene combiner | predicted gene start | +0.286 | (+0.262 to +0.315) |
| Species absent from pre-training | Predicted-gene combiner | predicted gene start | +0.267 | (+0.257 to +0.278) |
| Cross-validation species | Annotation combiner | annotated start | +0.187 | (+0.173 to +0.202) |
| Independent test species | Annotation combiner | annotated start | +0.334 | (+0.312 to +0.360) |
| Species absent from pre-training | Annotation combiner | annotated start | +0.180 | (+0.171 to +0.191) |
| Cross-validation species | Predicted-gene combiner | trees on gene features and sequence descriptors | +0.107 | (+0.094 to +0.119) |
| Independent test species | Predicted-gene combiner | trees on gene features and sequence descriptors | +0.160 | (+0.136 to +0.179) |
| Species absent from pre-training | Predicted-gene combiner | trees on gene features and sequence descriptors | +0.120 | (+0.112 to +0.127) |
| Cross-validation species | Annotation combiner | trees on annotation and sequence descriptors | +0.141 | (+0.121 to +0.161) |
| Independent test species | Annotation combiner | trees on annotation and sequence descriptors | +0.241 | (+0.216 to +0.261) |
| Species absent from pre-training | Annotation combiner | trees on annotation and sequence descriptors | +0.171 | (+0.163 to +0.180) |

- **Predicted gene models.** On the cross-validation species the gain over the start-site detector is +0.012. It is resolved upward in human, fly and worm, and downward in budding yeast, with AP difference −0.03. On the independent test species the mean gain is not resolved: the combiner gains 0.09 in sea anemone and loses 0.05 in cattle (−0.085 to −0.004) and 0.02 in Candida. On the species absent from pre-training it gains +0.008 (+0.004 to +0.012) in marine annelid, +0.034 (+0.023 to +0.044) in tunicate and +0.115 (+0.101 to +0.126) in green alga.
- **An annotation.** The gain over the start-site detector is resolved in six of the eight cross-validation species; Arabidopsis and budding yeast have no resolved difference. Among the independent test species it is +0.20 in sea anemone, not resolved in cattle, and 0.01 lower in Candida.
- **Either combination is above its gene-model baseline in all fourteen species.** The tree baseline also includes sequence descriptors, while the distance baseline does not. A predicted 5′ end lies in the reference-start tile for 41 to 83% of reference starts, by species.

**The cattle loss depends on the reference.** The primary reference uses liver RAMPAGE start clusters. Against liver CAGE cluster midpoints, optionally filtered by cluster overlap across six tissues, the predicted-gene combiner's loss shrinks to under 0.01 and no resolved gain appears. This is not a union of six tissues' starts, and assay, coordinates and label definitions also differ; see [checks.md](checks.md#2-the-cattle-reference). **The gene predictor matters.** All results here use Helixer. With gene models from AUGUSTUS, run without untranslated regions, the combination is resolved below the detector alone in ten of fourteen species; see [checks.md](checks.md#3-gene-models-from-another-predictor).

Across five individual training seeds of the predicted-gene combiner, with detector scores fixed, one species' AP spans at most 0.042 in rat, 0.625 to 0.667. The reported combiner tables instead average predictions from three seeds; this check does not measure detector-training variation. Adding six frozen-probe scores from three elements, GENERator and Borzoi separately changes AP by −0.0003 (−0.003 to +0.003) on the cross-validation species and +0.006 (−0.005 to +0.017) on the independent test species. A learned combination of the three detector scores and sequence descriptors, without gene models, lowers start-site AP by 0.018 on the cross-validation species.

**Recommendation within the tested scope.** For annotations like those evaluated, the annotation combiner has the higher mean AP, but it is not better in every species. Without an annotation, the start-site detector avoids the predicted-gene combiner's measured losses in cattle, Candida and budding yeast. The predicted-gene combiner helped in marine annelid, tunicate and green alga with Helixer gene models; this is not evidence that it helps every distant species or every gene predictor.
## 4. Accessible chromatin away from genes
**Distal-accessibility AP is 0.28 to 0.78 across the eight cross-validation species and close to random in sea anemone.** Reference probes with Borzoi lead in human, mouse and rat; cattle has no resolved difference between those methods.

The plot shows top-ranked share, not AP or merged-call accuracy; enhancer candidates are chromatin-derived labels, not reporter-tested activity.

![Share of the top-ranked windows that hold accessible chromatin or an enhancer candidate away from gene starts, per species: the detector beside G+C content](figures/accuracy-distal.svg)

The figure uses top-ranked share, while the tables below use AP; the enhancer panel uses the selection-conditioned references described in [section 5](#5-enhancer-candidates).

Distal tiles can differ in distance beyond the 1 kb cutoff; distance-based scores are not included. The reference probe with Borzoi differs from bundled `open_chromatin-generator-borzoi` as defined above.

**Cross-validation species**. The detector ranks distal-accessibility labels above random in each listed species; AP is 0 to 1, higher is better.
| Species | Random-ranking AP | G+C-ranking AP | Reference-probe AP | Reference probe with Borzoi AP | Detector AP |
| --- | --- | --- | --- | --- | --- |
| human | 0.020 | 0.06 | 0.14 | 0.58 | 0.28 |
| mouse | 0.009 | 0.06 | 0.10 | 0.61 | 0.37 |
| rat | 0.015 | 0.07 | 0.13 | 0.38 | 0.28 |
| zebrafish | 0.086 | 0.18 | 0.21 | 0.19 | 0.47 |
| fly | 0.038 | 0.07 | 0.14 | 0.15 | 0.39 |
| worm | 0.023 | 0.09 | 0.33 | 0.27 | 0.37 |
| Arabidopsis | 0.110 | 0.10 | 0.36 | 0.32 | 0.78 |
| budding yeast | 0.012 | 0.03 | 0.35 | 0.19 | 0.28 |

**Independent test species**. The detector ranks distal-accessibility labels above random in each listed species; AP is 0 to 1, higher is better.
| Species | Random-ranking AP | G+C-ranking AP | Reference-probe AP | Reference probe with Borzoi AP | Detector AP |
| --- | --- | --- | --- | --- | --- |
| cattle | 0.005 | 0.06 | 0.11 | 0.30 | 0.29 |
| sea anemone | 0.022 | 0.02 | 0.03 | 0.03 | 0.03 |
| Candida | 0.168 | 0.59 | 0.38 | 0.46 | 0.46 |

**Species absent from pre-training**. The detector ranks distal-accessibility labels above random in each listed species; AP is 0 to 1, higher is better.
| Species | Random-ranking AP | G+C-ranking AP | Reference-probe AP | Reference probe with Borzoi AP | Detector AP |
| --- | --- | --- | --- | --- | --- |
| marine annelid | 0.005 | 0.01 | 0.11 | 0.11 | 0.06 |
| tunicate | 0.091 | 0.27 | 0.18 | 0.17 | 0.24 |

Detector intervals describe genome-block uncertainty for the APs above, not variation between training runs.
| Species | Detector 95% block interval |
| --- | --- |
| human | (0.23–0.32) |
| mouse | (0.32–0.41) |
| rat | (0.25–0.31) |
| zebrafish | (0.36–0.59) |
| fly | (0.32–0.46) |
| worm | (0.29–0.44) |
| Arabidopsis | (0.74–0.81) |
| budding yeast | (0.18–0.40) |
| cattle | (0.22–0.36) |
| sea anemone | (0.02–0.05) |
| Candida | (0.39–0.54) |
| marine annelid | (0.04–0.08) |
| tunicate | (0.20–0.27) |

Across eight cross-validation species the detector has the highest reported group-mean AP.
| Method | Mean distal-accessibility AP |
| --- | --- |
| G+C ranking | 0.08 |
| Reference probe | 0.22 |
| Reference probe with Borzoi | 0.33 |
| Detector | 0.40 |

- **In the five cross-validation species outside mammals the detector exceeds the probe with Borzoi.** The difference is 0.09 to 0.46. Against the GENERator probe it leads in six of the eight species and has no resolved difference in worm and budding yeast. Over the eight species it is +0.181 (+0.156 to +0.206) above that probe and +0.067 (+0.039 to +0.089) above the probe with Borzoi. The fitting constructions are defined above.
- **In human, mouse and rat the probe with Borzoi leads**, by 0.10 to 0.30. Rat is outside Borzoi's human/mouse assay-training species. In cattle the two have no resolved difference. The human and mouse comparisons are within Borzoi's training species; its lead also holds on tiles outside its training inputs, although this does not establish independence of all surrounding sequence context; see [checks.md](checks.md#4-borzoi-on-mouse-sequence-it-was-not-trained-on).
- **Transfer failed in the tested sea-anemone tiles.** The detector is close to random: 0.03 against 0.022, as are the other sequence models reported here. This one species does not establish failure in every new clade. In Candida and tunicate G+C content ranks open regions better than the detector: 0.59 against 0.46 in Candida, and 0.27 against 0.24 in tunicate; the tunicate detector-minus-G+C difference is −0.039 with 95% interval (−0.073 to −0.007). In marine annelid the detector is above random and below the GENERator probe −0.054, with 95% interval (−0.091 to −0.013).
- **No mean AP difference was resolved on the three independent test species** against the probe with Borzoi −0.001, with 95% interval (−0.020 to +0.019) and with G+C content +0.039, with 95% interval (−0.002 to +0.073).
- **The predicted-gene combiner is worse on average.** Its AP is 0.031 below the accessibility detector on the cross-validation species. The combiner uses the construction defined above.
- **The tile-trained construction outperforms the earlier centred-window construction.** The mean difference is +0.145 (+0.127 to +0.163) on the cross-validation species. Training data, species, labels, flanks, epochs and splits also differ; see [section 2](#2-transcription-start-sites).

**AlphaGenome reference probes lead the detector in rat and trail it in the five non-mammalian cross-validation species.** The reference-table probe on frozen AlphaGenome vectors reaches 0.69 (0.64–0.73) and 0.62 (0.58–0.66) in human and mouse. These are not transfer species for AlphaGenome, which was trained on human and mouse assays; exact overlap with the evaluation assays was not established. In rat it reaches 0.40 (0.35–0.44) and in cattle 0.28 (0.22–0.35), where the detector reaches 0.28 and 0.29. It is below the detector in the five tested non-mammalian cross-validation species. Its centred reference-table training and rotating validation splits differ from the detectors' tile training and paired exclusions; see [design-evidence.md](design-evidence.md#do-evo-2-and-alphagenome-help-on-genome-tiles).

On all tiles, near genes included, sea anemone reaches 0.15 against a random 0.063, and closeness to a predicted gene start reaches 0.31: there the position of genes says more than the sequence model.
## 5. Enhancer candidates
**The detector ranks enhancer candidates above random in all eight measured species.** It leads the compared probes in zebrafish, worm and Arabidopsis; a probe leads in mouse, rat, cattle and fly. Seven detector rows use cross-validation refits and cattle uses bundled weights. Budding yeast has candidate labels but no detector result here.

The reference probe with Borzoi uses accessible regions with an active histone mark as positives; candidate-tile probes use candidate labels. Their different labels, sampling and validation splits change the comparison as well as the encoder. The main detector APs appear first; detailed selection and training notes follow the tables.

**Cross-validation species**. The detector ranks distal enhancer-candidate labels above random in every listed species; AP is 0 to 1, higher is better.
| Species | Random-ranking AP | G+C-ranking AP | Detector AP | Detector 95% block interval |
| --- | --- | --- | --- | --- |
| human | 0.228 | 0.46 | 0.52 | (0.44–0.61) |
| mouse | 0.049 | 0.18 | 0.53 | (0.47–0.58) |
| rat | 0.040 | 0.10 | 0.30 | (0.26–0.35) |
| zebrafish | 0.039 | 0.10 | 0.32 | (0.25–0.39) |
| fly | 0.528 | 0.44 | 0.71 | (0.67–0.76) |
| worm | 0.220 | 0.23 | 0.76 | (0.69–0.82) |
| Arabidopsis | 0.030 | 0.02 | 0.53 | (0.42–0.63) |

**Independent test species**. The detector ranks distal enhancer-candidate labels above random in every listed species; AP is 0 to 1, higher is better.
| Species | Random-ranking AP | G+C-ranking AP | Detector AP | Detector 95% block interval |
| --- | --- | --- | --- | --- |
| cattle | 0.006 | 0.06 | 0.22 | (0.16–0.28) |

Probe AP depends on the fitting construction as well as the representation; these are separately fitted probes, not bundled files.
| Species | Reference probe with Borzoi AP | Candidate-tile probe AP | Candidate-tile probe with Borzoi AP |
| --- | --- | --- | --- |
| human | 0.53 | 0.53 | 0.56 |
| mouse | 0.46 | 0.39 | 0.76 |
| rat | 0.41 | 0.18 | 0.40 |
| zebrafish | 0.22 | 0.21 | 0.22 |
| fly | 0.69 | 0.76 | 0.77 |
| worm | 0.37 | 0.51 | 0.50 |
| Arabidopsis | 0.12 | 0.24 | 0.34 |
| cattle | 0.32 | 0.11 | 0.28 |

**The atlas reference uses the evaluation tiles for context selection.** For each EnhancerAtlas context, intervals no longer than 5 kb are intersected with the same species' evaluation tiles. A context is retained if at least 30 accessibility-scored tiles have at least 250 bp overlap and their accessible fraction is at least twice the accessible fraction of all accessibility-scored tiles. Candidate positives then require overlap in two retained contexts; negatives touch no atlas interval. This selects on accessibility labels of tiles later scored for enhancer candidates, before model scores are consulted. It affects rat, zebrafish, fly, worm, Arabidopsis and cattle here, and the retained contexts are also used for their detector training labels. Human and mouse use ENCODE registry labels instead. The atlas results measure agreement with this accessibility-selected reference, not a reference selected independently of the evaluation tiles; see [label code](../scripts/lattice/enh_labels.py).

**The human and fly detector rows share a training anomaly.** Their common enhancer fold had a logged loss of 0.949 at step 840 of 4,208 and a final recorded loss of 0.367, versus 0.242 to 0.263 in the other three enhancer folds. The spike was early, not late. Whether this affected the human or fly AP, or the comparison with tile-only detectors, was not measured.

- **In zebrafish, worm and Arabidopsis the detector leads.** It is 0.10 to 0.25 above the best probe. In fly the two candidate-tile probes are above it: 0.76 and 0.77 against 0.71.
- **In rat and cattle the reference-table probe with Borzoi leads.** It is 0.10 above the detector in rat and 0.10 above it in cattle +0.101, with 95% interval (+0.030 to +0.164). In human this probe has no resolved difference from the detector: 0.53 against 0.52, and in mouse below it: 0.46 against 0.53.
- **In mouse the candidate-tile probe with Borzoi leads.** It is 0.24 above the detector. Mouse is a Borzoi training species. Relative to the reference-table probe, this also changes the positive labels, sampling and validation split, not just the encoder.
- **No mean AP difference was resolved between the detector and candidate-tile probe with Borzoi over the seven cross-validation species**: probe minus detector is −0.019, with 95% interval (−0.038 to +0.003), and the detector is +0.122 (+0.104 to +0.137) above the candidate-tile probe on GENERator alone.
- **The flanked construction scored lower in human and fly.** AP is 0.52 in human and 0.71 in fly, against 0.65 in human and 0.85 in fly for tile-only detector refits. The flanked human/fly training run had the loss anomaly noted above, so the difference cannot be attributed to flanks alone. In the other six species the flanked construction is higher by 0.05 to 0.33.
- **The tile-trained construction outperforms the earlier centred-window construction.** The mean difference is +0.121 (+0.106 to +0.136) on six cross-validation species. Labels, species, sampling, flanks, epochs and splits also change; see [section 2](#2-transcription-start-sites); this is not an isolated test of tile training.
- **The predicted-gene combiner gives a small mean gain.** It gains +0.020 (+0.003 to +0.039) on the cross-validation species, with two species above the enhancer detector and two below, and loses in cattle −0.041, with 95% interval (−0.077 to −0.008). No combiner for distal elements is bundled.

No species absent from pre-training has candidate labels, so enhancer candidates were not tested in such a species.
## 6. What the top-ranked windows contain
**What does AP 0.3 for a distal element mean here? Top-ranked tiles can be strongly enriched even when many lack a reference label.**

The top-ranked selection contains N distal tiles, with N equal to the count of target-labelled distal tiles; precision then equals recall. Target share counts the requested label. Any-reference share includes that target plus start-site, accessibility or enhancer-candidate labels, so the columns overlap. It is not applicable to human and mouse enhancer candidates because tiles touching another registry element are excluded. Fractions run from 0 to 1, higher is better. AUROC is the chance that a labelled tile outscores an unlabelled tile, with ties counting half. All rows reuse the same detector constructions, atlas selection and human/fly anomaly as the AP tables.
| Species | Element | Random-ranking target share, fraction | Top-ranked target share, fraction | Top-ranked any-reference share, includes target |
| --- | --- | --- | --- | --- |
| human | accessible | 0.02 | 0.32 | 0.57 |
| human | enhancer candidate | 0.23 | 0.49 | not applicable |
| mouse | accessible | 0.009 | 0.40 | 0.54 |
| mouse | enhancer candidate | 0.05 | 0.51 | not applicable |
| rat | accessible | 0.02 | 0.32 | 0.39 |
| rat | enhancer candidate | 0.04 | 0.34 | 0.36 |
| zebrafish | accessible | 0.09 | 0.52 | 0.54 |
| zebrafish | enhancer candidate | 0.04 | 0.38 | 0.61 |
| fly | accessible | 0.04 | 0.41 | 0.55 |
| fly | enhancer candidate | 0.53 | 0.71 | 0.71 |
| worm | accessible | 0.02 | 0.41 | 0.63 |
| worm | enhancer candidate | 0.22 | 0.71 | 0.71 |
| Arabidopsis | accessible | 0.11 | 0.70 | 0.70 |
| Arabidopsis | enhancer candidate | 0.03 | 0.51 | 0.69 |
| budding yeast | accessible | 0.01 | 0.28 | 0.39 |
| cattle | accessible | 0.005 | 0.33 | 0.36 |
| cattle | enhancer candidate | 0.006 | 0.28 | 0.34 |
| sea anemone | accessible | 0.02 | 0.02 | 0.02 |
| Candida | accessible | 0.17 | 0.43 | 0.43 |
| marine annelid | accessible | 0.005 | 0.12 | 0.12 |
| tunicate | accessible | 0.09 | 0.27 | 0.27 |

Whole-ranking AUROC is a different measure from top-ranked share; higher is better. Whole-ranking AUROC by species, 0 to 1 and higher-is-better: human: accessible 0.88, enhancer candidate 0.76. mouse: accessible 0.95, enhancer candidate 0.92. rat: accessible 0.90, enhancer candidate 0.84. zebrafish: accessible 0.90, enhancer candidate 0.86. fly: accessible 0.84, enhancer candidate 0.74. worm: accessible 0.86, enhancer candidate 0.92. Arabidopsis: accessible 0.95, enhancer candidate 0.95. budding yeast: accessible 0.92. cattle: accessible 0.95, enhancer candidate 0.95. sea anemone: accessible 0.61. Candida: accessible 0.79. marine annelid: accessible 0.87. tunicate: accessible 0.71.

**AUROC is 0.84 to 0.95 in 16 of the 21 rows.** The exceptions are enhancer candidates in human and fly and accessible chromatin in sea anemone, Candida and tunicate. The data do not establish why these rows differ. **Cattle shows enrichment despite a rare positive label.** In cattle 0.5% of distal tiles are accessible, and 33% of the top-ranked tiles are, which is 62 times the random share. In rat the enrichment is 21-fold. **Some top tiles have reference labels for another element.** Of the top tiles for accessible chromatin in human, 32% are accessible and a further 25% have an enhancer-candidate or start-site label. In zebrafish, 23% of the top enhancer-candidate tiles have accessibility labels but no candidate label. An unlabelled tile is not thereby shown to be an element.

Candidate recovery increases with retained-context count in five of six species; fly is the exception. Each recovered fraction uses candidate tiles within its own context-count stratum as denominator, and the same top N selection as above. Contexts are tissues, cell types or stages selected using accessibility labels on these evaluation tiles. The Arabidopsis five-or-more-context result is not measured because that stratum has fewer than 20 tiles.
| Species | Retained contexts labelling tile | Candidate tiles in stratum, count | Stratum share recovered among top N, fraction |
| --- | --- | --- | --- |
| rat | two | 1,775 | 0.23 |
| rat | three or four | 852 | 0.43 |
| rat | five or more | 288 | 0.70 |
| zebrafish | two | 1,623 | 0.31 |
| zebrafish | three or four | 923 | 0.45 |
| zebrafish | five or more | 295 | 0.56 |
| fly | two | 2,097 | 0.70 |
| fly | three or four | 2,262 | 0.67 |
| fly | five or more | 2,073 | 0.75 |
| worm | two | 1,149 | 0.60 |
| worm | three or four | 986 | 0.75 |
| worm | five or more | 387 | 0.90 |
| Arabidopsis | two | 175 | 0.42 |
| Arabidopsis | three or four | 90 | 0.66 |
| Arabidopsis | five or more | fewer than 20 | not measured |
| cattle | two | 295 | 0.24 |
| cattle | three or four | 146 | 0.31 |
| cattle | five or more | 26 | 0.58 |

This association does not identify tissue specificity as the cause of errors; relabelling and alternative context selections were not evaluated.

**Start-site top-ranked share.** These percentages use N equal to the number of reference-start tiles, not the scan threshold. Distance scores and full combiners retain their definitions above. Intervals resample genome blocks; see [`scripts/lattice/ltop.py`](../scripts/lattice/ltop.py).
| Species | Random-ranking share, % | Annotation-distance top-ranked share, % | Predicted-start-distance top-ranked share, % |
| --- | --- | --- | --- |
| human | 0.5% | 61% | 57% |
| mouse | 0.4% | 63% | 48% |
| rat | 0.2% | 62% | 40% |
| zebrafish | 0.4% | 52% | 22% |
| fly | 5.7% | 81% | 76% |
| worm | 3.6% | 14% | 16% |
| Arabidopsis | 11% | 60% | 78% |
| budding yeast | 23% | 81% | 79% |
| cattle | 0.2% | 22% | 36% |
| sea anemone | 1.3% | 30% | 26% |
| Candida | 24% | 82% | 78% |
| marine annelid | 5.7% | 57% | 40% |
| tunicate | 6.8% | 39% | 23% |
| green alga | 2.3% | 32% | 17% |

The following methods use the same reference-sized selection; top-ranked share is a percentage, higher is better.

**Cross-validation species**. These reference-sized selections measure top-ranked share, not AP; percentages are higher-is-better.
| Species | Detector top-ranked share, % | 95% block interval | Predicted-gene combiner share, % | 95% block interval | Annotation combiner share, % | 95% block interval |
| --- | --- | --- | --- | --- | --- | --- |
| human | 62% | (59% to 66%) | 66% | (62% to 70%) | 72% | (68% to 76%) |
| mouse | 63% | (57% to 67%) | 61% | (56% to 67%) | 73% | (68% to 78%) |
| rat | 64% | (52% to 71%) | 65% | (53% to 72%) | 73% | (65% to 77%) |
| zebrafish | 48% | (42% to 53%) | 46% | (40% to 51%) | 57% | (51% to 63%) |
| fly | 70% | (67% to 73%) | 77% | (75% to 79%) | 81% | (79% to 83%) |
| worm | 34% | (32% to 36%) | 36% | (34% to 39%) | 37% | (34% to 39%) |
| Arabidopsis | 84% | (82% to 86%) | 84% | (82% to 86%) | 82% | (80% to 84%) |
| budding yeast | 87% | (86% to 87%) | 84% | (83% to 85%) | 87% | (86% to 87%) |

**Independent test species**. These reference-sized selections measure top-ranked share, not AP; percentages are higher-is-better.
| Species | Detector top-ranked share, % | 95% block interval | Predicted-gene combiner share, % | 95% block interval | Annotation combiner share, % | 95% block interval |
| --- | --- | --- | --- | --- | --- | --- |
| cattle | 63% | (58% to 69%) | 64% | (59% to 69%) | 67% | (60% to 72%) |
| sea anemone | 54% | (49% to 57%) | 56% | (53% to 59%) | 65% | (62% to 68%) |
| Candida | 87% | (86% to 88%) | 84% | (83% to 85%) | 86% | (84% to 87%) |

**Species absent from pre-training**. These reference-sized selections measure top-ranked share, not AP; percentages are higher-is-better.
| Species | Detector top-ranked share, % | 95% block interval | Predicted-gene combiner share, % | 95% block interval | Annotation combiner share, % | 95% block interval |
| --- | --- | --- | --- | --- | --- | --- |
| marine annelid | 66% | (64% to 68%) | 67% | (65% to 69%) | 76% | (74% to 77%) |
| tunicate | 43% | (41% to 45%) | 46% | (44% to 48%) | 56% | (54% to 57%) |
| green alga | 30% | (28% to 32%) | 37% | (35% to 39%) | 43% | (41% to 45%) |

Joined with an annotation, the detector has a higher share than the detector alone in eleven of the fourteen species and a higher share than the annotation alone in thirteen ; fly has 81% against 81%.
## 7. Enhancer activity
**Species-excluding enhancer refits rank reporter activity weakly: VISTA AUROC is 0.62 to 0.64 and DeepSTARR Spearman correlation is 0.07 to 0.08.**

The [reporter tests](protocol.md#reporter-tested-sequences) use the paired detector folds above: human/fly excluded for human and fly, mouse/worm excluded for mouse. Candidate-trained probes exclude only the tested species and rotate validation species; activity-trained probes fit other fly sequences. The human/fly fold shares the loss anomaly in section 5. Bundled enhancer-file reporter performance and activity-value fine-tuning were not measured.

**VISTA.** Human and mouse reference-allele elements tested at embryonic day 11.5 in transgenic mouse embryos, active against inactive, excluding conflicting outcomes. Elements are split into overlapping windows and assigned their highest window score. Detectors read up to 500 bp of the element on each side of a window, while the frozen GENERator probes read the window alone, so this is not an isolated comparison of fine-tuning. Each cell is AUROC, where 0.5 is random. Element length gives AUROC 0.57 for human-origin and 0.40 for mouse-origin elements; G+C ranking gives 0.58 and 0.52, respectively. Intervals for these baselines are not displayed here.

Species-excluding enhancer refits and candidate-trained probes give the following VISTA AUROCs; random is 0.5 and higher is better.
| Sequence origin | Scoring method | AUROC | 95% element interval |
| --- | --- | --- | --- |
| Human-origin elements | species-excluding enhancer-detector refit | 0.62 | (0.60–0.64) |
| Mouse-origin elements | species-excluding enhancer-detector refit | 0.64 | (0.61–0.67) |
| Human-origin elements | probe on candidates, language model | 0.65 | (0.62–0.67) |
| Mouse-origin elements | probe on candidates, language model | 0.67 | (0.64–0.69) |
| Human-origin elements | candidate-trained language-model probe, no mammal in training | 0.62 | (0.60–0.64) |
| Mouse-origin elements | candidate-trained language-model probe, no mammal in training | 0.62 | (0.59–0.65) |

**DeepSTARR.** Fly sequences of 249 bp, with activity measured in fly cells with a developmental and a housekeeping promoter. Each cell is the rank correlation of a score with measured activity, where 0 is random. The activity-trained probes use ridge regression, a regularised linear model, on the vectors of the frozen language model, fitted to the measured activity of other fly sequences and tested on the chromosome arm the data set holds out. Activity-trained probes fitted to 1,000 fly sequences give Spearman correlation 0.36 for each promoter; with 10,000 sequences they give 0.44 for developmental and 0.41 for housekeeping activity. Their intervals are not displayed here.

The detector and candidate-trained probe rank activity less well than the probe trained on 100,000 fly activity sequences; Spearman correlation is higher-is-better, with 0 as random.
| Scoring method and training target | Developmental Spearman correlation | 95% sequence interval | Housekeeping Spearman correlation | 95% sequence interval |
| --- | --- | --- | --- | --- |
| CpG observed/expected | 0.17 | (0.16–0.18) | 0.22 | (0.20–0.23) |
| species-excluding enhancer-detector refit | 0.08 | (0.06–0.09) | 0.07 | (0.05–0.08) |
| probe on candidates, language model | 0.22 | (0.21–0.23) | 0.18 | (0.17–0.19) |
| probe trained on activity, 100,000 sequences | 0.48 | (0.47–0.49) | 0.43 | (0.42–0.45) |

- **The tested candidate-trained constructions rank activity weakly.** In the VISTA rows above none exceeds AUROC 0.67. On DeepSTARR the paired-fold enhancer detector correlates with activity at 0.07 to 0.08, below the CpG ratio. The 249 bp DeepSTARR sequences have no flanks; a separately refitted tile-only detector reached 0.19 to 0.23. The fold's training anomaly prevents attributing that difference to flanks alone.
- **Training on measured activity helps within this fly test.** The ridge probe fitted to 100,000 other fly sequences reaches Spearman correlation 0.48 and Pearson correlation 0.47 for developmental activity. It differs from the candidate-trained probes in target labels, training species and sample size, so this does not isolate the label change.
- **The fly developmental-activity ridge probe transfers poorly in this VISTA test.** Its AUROC is 0.53 (0.51–0.55) for human elements and 0.41 (0.37–0.44) for mouse elements. This describes that probe, assay and training set, not every fly activity model.

`bridge finetune` trains classifiers only. Fine-tuning the language model on activity values and reporter scoring of the bundled enhancer file were not measured here.
## 8. What the evidence does not cover
The measured scope is sampled-tile reference agreement and the reporter tests above. Ordinary overlapping scans and merged calls remain unmeasured. The local notes identify the boundaries for each comparison: gene-model effects change other inputs too; distal transfer varies by species; the human/fly enhancer anomaly prevents isolating flank effects; no species absent from pre-training has candidate labels; bundled enhancer-file activity and flanked-detector training-seed variation were not measured; and the six other species informed flank selection. The separate [seed check](checks.md#1-training-seed) measures tile-only detector seeds and fixed-detector combiner seeds.

References cover recorded elements, not every biological element. The cattle liver-only reference, marine-annelid CAGE-dependent annotation and unreplicated tunicate/green-alga starts qualify their corresponding start-site rows above. Tunicate accessibility peaks were called for this evaluation, so peak-calling and reference selection are part of that measured procedure; see [label rules](protocol.md#targets-and-label-rules).

The scripts and versions behind every number are listed in [protocol.md](protocol.md#scripts-versions-and-data-sources).
