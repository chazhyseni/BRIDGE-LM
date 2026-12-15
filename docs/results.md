# Results

This page reports agreement with regulatory references on the sampled genome tiles and reporter-tested sequences. It distinguishes bundled detector weights, detectors refitted without the tested species and its fold partner, and separately fitted probes and combiners. Section 1 defines these objects; sections 2 to 7 report their results, and section 8 lists limitations. The test procedure is defined in [protocol.md](protocol.md), and five checks on these results are in [checks.md](checks.md).

- [Summary](#summary)
- [1. What was tested](#1-what-was-tested)
- [2. Transcription start sites](#2-transcription-start-sites)
- [3. Gene models and annotations](#3-gene-models-and-annotations)
- [4. Accessible chromatin away from genes](#4-accessible-chromatin-away-from-genes)
- [5. Enhancer candidates](#5-enhancer-candidates)
- [6. What the top-ranked windows contain](#6-what-the-top-ranked-windows-contain)
- [7. Enhancer activity](#7-enhancer-activity)
- [8. What the evidence does not cover](#8-what-the-evidence-does-not-cover)

## Summary

The table gives average precision (AP) for the fine-tuned detectors and, in its second row, a combiner with annotation features. The eight [cross-validation species](glossary.md#leave-one-out-species) use detectors refitted without the tested species and its fold partner, not the bundled detector files. The independent test species and species absent from pre-training use the weights bundled as `*-generator-ft`; the combiner scores use the construction described in [section 3](#3-gene-models-and-annotations). Where a cell lists single species, the order is cattle, *Nematostella*, *Candida* in the third species column and *Dimorphilus*, *Oikopleura*, *Klebsormidium* in the fourth. AP is 1 for a perfect ranking of the scored 500 bp tiles; the positive share is the random-ranking reference level.

| Element | Random | Cross-validation species (8) | Independent test species (3) | Species absent from pre-training (3) |
| --- | --- | --- | --- | --- |
| start sites, detector | 0.002–0.24 | mean 0.66, range 0.30–0.92 | mean 0.71, range 0.50–0.92 | 0.73, 0.41, 0.22 |
| start sites, detector with an annotation | 0.002–0.24 | mean 0.72 | mean 0.78 | 0.83, 0.56, 0.41 |
| accessible chromatin, distal | 0.005–0.17 | mean 0.40, range 0.28–0.78 | 0.29, 0.03, 0.46 | 0.06, 0.24 in two species |
| enhancer candidates, distal | 0.006–0.53 | 0.30–0.76 in seven species | 0.22 in cattle | not measured |

What the results show:

1. **The start-site detector beats the reported frozen GENERator probe in every species tested.** Both rank start-site reference tiles above the random level in all fourteen species ([section 2](#2-transcription-start-sites)).
2. **Combiners with annotation features score higher on average; those with predicted gene features add little.** Relative to the promoter detector, the annotation combiner gains 0.06 to 0.15 in the mean of each group. These comparisons also add two other detector scores and sequence descriptors, so they do not isolate the effect of gene models. The predicted-gene combiner gains about 0.01 in the first two groups, not resolved on the independent test species, and 0.05 on the species absent from pre-training. It lowers AP in cattle ([section 3](#3-gene-models-and-annotations)).
3. **Distal accessibility results vary by species.** The detector is close to random in *Nematostella*, and G+C content beats it in *Candida* and *Oikopleura*. In human, mouse and rat a separately fitted probe with Borzoi is more accurate than the detector; in cattle the two are level. Human and mouse are species Borzoi was trained on ([section 4](#4-accessible-chromatin-away-from-genes)).
4. **Enhancer candidates are ranked above random in all eight species where they were tested, at AP 0.22 to 0.76.** The reference for six of those species was selected using accessibility labels on the evaluation tiles; the human and fly scores share a training run with a loss spike ([section 5](#5-enhancer-candidates)).
5. **Low AP can coexist with strong enrichment.** In cattle 0.5% of distal tiles are accessible, and 33% of the top-ranked ones are. In rat the detector finds 23% of candidate tiles recorded in two retained contexts and 70% of those recorded in five or more ([section 6](#6-what-the-top-ranked-windows-contain)).
6. **The tested enhancer detector folds rank reporter activity weakly.** These are species-excluding refits, not the bundled enhancer detector file ([section 7](#7-enhancer-activity)).

## 1. What was tested

Fourteen species were tested. The test-species exclusions below concern supervised detector or probe fitting, not absence from encoder pre-training. Combiner training has an additional dependence in the cross-validation species ([section 3](#3-gene-models-and-annotations)).

- **Cross-validation species** (eight). Each detector was refitted without the tested species and its fold partner ([fold definition](glossary.md#leave-one-out-species)). The frozen probes and tree combiners instead leave the tested species alone out of their fitting rows. A separate validation species is used for detector and probe fitting. The tool's design was chosen using these results, so they can be optimistic.
- **Independent test species** (three). They supplied no fitting or validation labels for detectors, probes or combiners. Their stored detector scores use the adapter and linear-head weights now bundled as `*-generator-ft`, scored on the tile with up to 500 bp on either side. The stored metadata described this as a 1,500 bp input; the bundled metadata expresses the same input as a 500 bp tile and 500 bp flanks. The detectors' flanks were chosen after these species had been scored with tile-only detectors.
- **Species absent from pre-training** (three). This group label refers to *Dimorphilus*, *Oikopleura* and *Klebsormidium*. A stored genus-level inventory of the [published GENERator-v2 corpus](https://huggingface.co/datasets/GenerTeam/pretrain_data_eukaryote) has no *Dimorphilus* (including its former name *Dinophilus*) or *Oikopleura* entry. It lists seven *Klebsormidium* accessions, all identified by [NCBI](https://www.ncbi.nlm.nih.gov/nuccore/?term=NC_024167.1%20OR%20NC_082069.1%20OR%20NC_082070.1%20OR%20NC_082071.1%20OR%20NC_082072.1%20OR%20NC_082073.1%20OR%20NC_082074.1) as chloroplast or plastid genomes. Nuclear-genome absence is inferred from that inventory, not independently established by a complete audit of pre-training sequences. All three are absent from [Helixer's published training and validation species lists](https://github.com/usadellab/Helixer/blob/main/docs/model_overview.md). They use the same bundled detector weights as the independent test species; the flank-selection qualification also applies.

Each row of the table is one test genome. A tile is a 500 bp window of the genome. Each count is the number of positive tiles. The percentage is their share of the tiles scored for that element, which are fewer than the Tiles column because each element has tiles that are not scored ([protocol.md](protocol.md#targets-and-label-rules)). Distal tiles lie more than 1 kb from every reference and annotated start site.

| Species | Group | Assembly | Tiles | Start sites | Accessible, distal | Enhancer candidates, distal |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| human | cross-validation | hg38 | 90,000 | 488 (0.5%) | 1,544 (2.0%) | 13,449 (22.8%) |
| mouse | cross-validation | mm10 | 88,224 | 332 (0.4%) | 710 (0.9%) | 3,534 (4.9%) |
| rat | cross-validation | rn6 | 85,570 | 154 (0.2%) | 1,209 (1.5%) | 2,915 (4.0%) |
| zebrafish | cross-validation | danRer11 | 89,281 | 337 (0.4%) | 6,921 (8.6%) | 2,841 (3.9%) |
| fly | cross-validation | dm6 | 39,979 | 2,170 (5.7%) | 902 (3.8%) | 6,432 (52.8%) |
| worm | cross-validation | ce11 | 40,000 | 1,402 (3.6%) | 312 (2.3%) | 2,522 (22.0%) |
| *Arabidopsis* | cross-validation | TAIR10 | 39,996 | 4,110 (11.4%) | 1,326 (11.0%) | 276 (3.0%) |
| budding yeast | cross-validation | sacCer3 | 24,134 | 4,698 (23.3%) | 57 (1.2%) | 328 (7.3%) |
| cattle | independent | ARS-UCD1.2 | 89,996 | 166 (0.2%) | 439 (0.5%) | 467 (0.6%) |
| *Nematostella* | independent | jaNemVect1.1 | 39,977 | 512 (1.3%) | 667 (2.2%) | none |
| *Candida* | independent | ASM18296v3 | 28,524 | 4,848 (24.2%) | 587 (16.8%) | none |
| *Dimorphilus* | absent from pre-training | GCA_904063045.1 | 137,460 | 7,346 (5.7%) | 424 (0.5%) | none |
| *Oikopleura* | absent from pre-training | ASM20953v1 | 95,316 | 5,672 (6.8%) | 3,536 (9.1%) | none |
| *Klebsormidium* | absent from pre-training | ASM70883v1 | 128,017 | 2,867 (2.3%) | not measured | none |

The tiles of the first eleven species cover 20 or 45 blocks of 1 Mb placed at random, or the whole genome for the two yeasts. For the last three species every sequence of at least 100 kb was tiled (341 sequences in *Klebsormidium*). Tiles with more than 10% unknown bases are left out, and each element leaves some further tiles unscored: of the 128,017 tiles of *Klebsormidium*, 124,227 are scored for start sites.

**How to read a number.**

- **Average precision (AP)** is the mean, over the positive tiles, of the share of positives among the tiles scored at least as high. If the three positives of a small genome rank first, second and tenth, the AP is (1/1 + 2/2 + 3/10) / 3 = 0.77. It is computed on all scored tiles of a genome, at the genome's own share of positives.
- **Random** is the share of positive tiles, which is the AP of a random ranking. It differs 100-fold between species: start sites are 0.5% of human tiles and 23% of yeast tiles. AP is therefore compared between methods within a species, and not between species.
- **Intervals** are 95% intervals from 1,000 resamples of the blocks. They describe variation between the sampled stretches of a genome, not between training runs. A difference between two methods is resampled on the same blocks, and it is called **resolved** when its interval excludes zero.
- **Detector** means the GENERator-v2 detector fine-tuned for two epochs with layer 13, last-token pooling and reverse-complement averaging. It reads a 500 bp tile with up to 500 bp on either side. Cross-validation rows use the species-and-partner-excluding folds, not the bundled file; the other six species use the bundled adapter and head weights. **Probe** means a separately fitted linear classifier on frozen GENERator-v2 layer-13 last-token vectors; **probe with Borzoi** joins those vectors to Borzoi outputs. These reference-table probes use centred positives and genomic backgrounds, a rotating validation species and single-species exclusions, not the detector's tile tables and paired folds. Comparisons therefore do not isolate fine-tuning or the addition of Borzoi. Neither probe is the bundled `*-generator` or `*-generator-borzoi` file, which reads GENERator's final layer with mean pooling. Borzoi and AlphaGenome were trained on human and mouse assays, so their human and mouse rows are not cross-species transfer tests.

**Labels.** Start sites come from EPDnew or from measured start clusters matched to the annotation, accessible chromatin from regions open in two or more experiments, and enhancer candidates from the ENCODE registry (human, mouse) or EnhancerAtlas 3.0 (other species). Enhancer candidates were not tested for activity. The atlas context selection uses accessibility labels on the evaluation lattice, so those candidate results are conditional on that selection ([section 5](#5-enhancer-candidates)). The rules and their species-specific exceptions are in [protocol.md](protocol.md#targets-and-label-rules).

## 2. Transcription start sites

**Can the detector locate reference start sites in a species excluded from its fitting labels? Yes, in all fourteen; its AP exceeds the separately fitted frozen GENERator probe in every species.**

![Share of top-ranked tiles holding a reference start site, per species: detector scores and three-detector combiners with gene-model features](figures/accuracy-start-sites.svg)

The figure shows the share of the top-ranked tiles that hold a start site, tabulated in [section 6](#6-what-the-top-ranked-windows-contain), not AP. Its eight cross-validation detector rows use species-and-partner-excluding refits. The combiner bars use the non-nested evaluation described in [section 3](#3-gene-models-and-annotations).

Each row below is one species and each cell is AP for start sites. **Annotated start** and **predicted gene start** score a tile by its distance to the nearest annotated transcript start or Helixer-predicted 5′ gene end. **Probe** has the different training tables and splits defined in section 1. The last two columns are three-detector combiners with sequence descriptors and gene-model features, not the promoter detector with one feature added; section 3 describes their fitting.

| Species | Random | Annotated start | Predicted gene start | Probe | Detector | With predicted genes | With annotation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.005 | 0.50 | 0.46 | 0.54 | 0.64 (0.59–0.68) | 0.67 (0.63–0.71) | 0.72 (0.68–0.77) |
| mouse | 0.004 | 0.54 | 0.30 | 0.53 | 0.66 (0.60–0.71) | 0.65 (0.60–0.71) | 0.79 (0.74–0.83) |
| rat | 0.002 | 0.52 | 0.31 | 0.46 | 0.65 (0.55–0.71) | 0.65 (0.54–0.72) | 0.73 (0.64–0.80) |
| zebrafish | 0.004 | 0.39 | 0.17 | 0.26 | 0.45 (0.40–0.52) | 0.45 (0.38–0.51) | 0.52 (0.45–0.59) |
| fly | 0.057 | 0.81 | 0.70 | 0.37 | 0.76 (0.72–0.78) | 0.83 (0.81–0.85) | 0.88 (0.86–0.90) |
| worm | 0.036 | 0.12 | 0.13 | 0.16 | 0.30 (0.27–0.33) | 0.32 (0.29–0.35) | 0.32 (0.29–0.34) |
| *Arabidopsis* | 0.114 | 0.59 | 0.75 | 0.72 | 0.90 (0.88–0.91) | 0.90 (0.88–0.91) | 0.89 (0.88–0.91) |
| budding yeast | 0.233 | 0.81 | 0.77 | 0.61 | 0.92 (0.91–0.93) | 0.90 (0.89–0.90) | 0.92 (0.91–0.93) |
| **mean of eight refits** |  | **0.54** | **0.45** | **0.46** | **0.66** | **0.67** | **0.72** |
| cattle | 0.002 | 0.22 | 0.30 | 0.47 | 0.70 (0.65–0.76) | 0.66 (0.60–0.73) | 0.72 (0.67–0.78) |
| *Nematostella* | 0.013 | 0.30 | 0.21 | 0.26 | 0.50 (0.46–0.56) | 0.59 (0.55–0.63) | 0.70 (0.67–0.74) |
| *Candida* | 0.242 | 0.81 | 0.78 | 0.66 | 0.92 (0.91–0.94) | 0.91 (0.89–0.92) | 0.91 (0.90–0.92) |
| **mean of three** |  | **0.44** | **0.43** | **0.46** | **0.71** | **0.72** | **0.78** |
| *Dimorphilus* | 0.057 | 0.57 | 0.38 | 0.45 | 0.73 (0.70–0.75) | 0.74 (0.71–0.76) | 0.83 (0.81–0.84) |
| *Oikopleura* | 0.068 | 0.37 | 0.19 | 0.24 | 0.41 (0.38–0.43) | 0.44 (0.41–0.46) | 0.56 (0.54–0.58) |
| *Klebsormidium* | 0.023 | 0.32 | 0.15 | 0.06 | 0.22 (0.20–0.25) | 0.34 (0.32–0.36) | 0.41 (0.39–0.44) |

The detector is above the probe in every species. The table below gives the mean difference in AP for each group of species.

| Detector minus | Cross-validation (8) | Independent (3) | Absent from pre-training |
| --- | ---: | ---: | ---: |
| probe | +0.203 (+0.190 to +0.216) | +0.245 (+0.214 to +0.277) | +0.202 (+0.192 to +0.211) |
| probe with Borzoi | +0.195 (+0.184 to +0.207) | +0.185 (+0.152 to +0.219) | +0.171 (+0.160 to +0.181), two species |

The detector also scores higher than the distance to a predicted gene start in all fourteen species, and higher than the distance to an annotated start in twelve. Fly and *Klebsormidium* are the two exceptions.

**Simpler scores.** In mammals G+C content alone reaches AP 0.19 to 0.32. Outside mammals none of these composition baselines exceeds 0.30. The table gives AP for G+C content, the observed-to-expected CpG ratio, a linear probe on 6-mer counts and the reference-table probe with Borzoi. These are separately fitted probes, not bundled detectors; human and mouse Borzoi rows are not cross-species transfer tests.

| Species | G+C | CpG ratio | 6-mer probe | Probe with Borzoi |
| --- | ---: | ---: | ---: | ---: |
| human | 0.20 | 0.19 | 0.29 (0.24–0.34) | 0.56 |
| mouse | 0.32 | 0.23 | 0.36 (0.28–0.44) | 0.55 |
| rat | 0.19 | 0.11 | 0.22 (0.13–0.32) | 0.50 |
| zebrafish | 0.01 | 0.02 | 0.01 (0.01–0.02) | 0.18 |
| fly | 0.06 | 0.11 | 0.09 (0.07–0.11) | 0.35 |
| worm | 0.05 | 0.04 | 0.06 (0.05–0.07) | 0.18 |
| *Arabidopsis* | 0.12 | 0.21 | 0.17 (0.14–0.20) | 0.72 |
| budding yeast | 0.23 | 0.28 | 0.30 (0.29–0.32) | 0.66 |

On the independent test species G+C content reaches 0.09, 0.01 and 0.21 in cattle, *Nematostella* and *Candida*, and the probe with Borzoi 0.63, 0.30 and 0.65.

**Where the detector is weakest.**

- *Klebsormidium*, 0.22. The alga's nearest training species are flowering plants. The detector still reaches ten times the random level, and gene models add more here than in any other species (section 3).
- Worm, 0.30. The worm reference lists 7,120 start sites in the genome. Of the worm tiles that hold an annotated start, 14% hold a reference start, against 52 to 81% in the other seven cross-validation species: the test tiles hold 6,293 annotated starts and 1,402 reference starts. Predictions at genuine starts absent from the reference count as errors. Their number and the effect on each method's AP were not measured. The annotated-start score reaches only 0.12 there.
- Zebrafish and *Oikopleura*, 0.45 and 0.41.

**What the flanks contribute.** Detectors refitted without flanks have lower start-site AP in all fourteen species, by 0.08 to 0.27. The two procedures start with the same sampled central tiles, but de-duplication acts on their different input sequences: for the human/fly-excluding promoter fold, tile-only training retained 150,246 background examples and flanked training retained 150,248. The earlier construction trained on up to 500 centred positive windows per species is 0.22 below the flanked tile-trained detector on the cross-validation species (+0.222, +0.207 to +0.236). That comparison changes example geometry, sample count, species panel, labels, training duration (three epochs versus two), test/validation splits and flanks. It does not isolate tile training or fine-tuning. The tile-only versus flanked comparison is narrower, but still compares separately trained weights ([design-evidence.md](design-evidence.md#how-much-flanking-sequence)).

## 3. Gene models and annotations

**Do combiners with gene-model features improve start-site AP? The annotation combiner improves the group means. The predicted-gene combiner adds little on average in the cross-validation and independent test species and more in the three species absent from pre-training.**

The evaluated `ft2+geo` and `ft2+annot` constructions correspond to `tss-genes` and `tss-annotation`: three detector scores, G+C content, CpG ratio, masked-base fraction, and predicted-gene features or annotated-start distance, together with their within-genome ranks. They average three gradient-boosted trees fitted with different seeds ([methodology.md](methodology.md#gene-models-and-the-combiner)). Their AP is in section 2. The table below compares these constructions with the promoter detector and other baselines. It does not isolate gene models, since the promoter-only comparison also adds two detectors, sequence descriptors and a learned combination. "Trees on gene models alone" also includes the sequence descriptors. Cross-validation trees exclude the test species from fitting rows but not from the detectors that produced most training-score columns: this is not a fully nested species-exclusion test. The other six species have no such training-label path. The stored scores were produced by the fitting pipeline, not by reloading the bundled combiner files.

| Comparison | Cross-validation (8) | Independent (3) | Absent from pre-training (3) |
| --- | ---: | ---: | ---: |
| with predicted genes, minus detector | +0.012 (+0.004 to +0.019) | +0.008 (−0.008 to +0.024) | +0.052 (+0.046 to +0.058) |
| with annotation, minus detector | +0.064 (+0.054 to +0.075) | +0.069 (+0.055 to +0.082) | +0.147 (+0.140 to +0.155) |
| with predicted genes, minus predicted gene start | +0.222 (+0.208 to +0.235) | +0.286 (+0.262 to +0.315) | +0.267 (+0.257 to +0.278) |
| with annotation, minus annotated start | +0.187 (+0.173 to +0.202) | +0.334 (+0.312 to +0.360) | +0.180 (+0.171 to +0.191) |
| with predicted genes, minus trees on gene models alone | +0.107 (+0.094 to +0.119) | +0.160 (+0.136 to +0.179) | +0.120 (+0.112 to +0.127) |
| with annotation, minus trees on the annotation alone | +0.141 (+0.121 to +0.161) | +0.241 (+0.216 to +0.261) | +0.171 (+0.163 to +0.180) |

- **Predicted gene models.** On the cross-validation species the gain over the promoter detector is +0.012. It is resolved upward in human, fly and worm, and downward in budding yeast (−0.03). On the independent test species the mean gain is not resolved: the combiner gains 0.09 in *Nematostella* and loses 0.05 in cattle (−0.085 to −0.004) and 0.02 in *Candida*. On the species absent from pre-training it gains +0.008 (+0.004 to +0.012) in *Dimorphilus*, +0.034 (+0.023 to +0.044) in *Oikopleura* and +0.115 (+0.101 to +0.126) in *Klebsormidium*.
- **An annotation.** The gain over the promoter detector is resolved in six of the eight cross-validation species; *Arabidopsis* and budding yeast are level. Among the independent test species it is +0.20 in *Nematostella*, not resolved in cattle, and 0.01 lower in *Candida*.
- **Either combination is above its gene-model baseline in all fourteen species.** The tree baseline also includes sequence descriptors, while the distance baseline does not. A predicted 5′ end lies in the reference-start tile for 41 to 83% of reference starts, by species.

Three qualifications apply.

- **The cattle loss depends on the reference.** The primary reference uses liver RAMPAGE start clusters. Against liver CAGE cluster midpoints, optionally filtered by cluster overlap across six tissues, the predicted-gene combiner's loss shrinks to under 0.01 and no resolved gain appears. This is not a union of six tissues' starts, and assay, coordinates and label definitions also differ ([checks.md](checks.md#2-the-cattle-reference)).
- **The gene predictor matters.** All results here use Helixer. With gene models from AUGUSTUS, run without untranslated regions, the combination is resolved below the detector alone in ten of fourteen species ([checks.md](checks.md#3-gene-models-from-another-predictor)).
- **The cross-validation combiners are not fully independent of the tested species.** Each tree is fitted on other species' tiles, whose detector scores come from paired-fold detectors. Most of those detectors included the eventual tree test species in training. This path does not apply to the independent test species or species absent from pre-training; see [the combiner method](methodology.md#gene-models-and-the-combiner).

Across five individual training seeds of the predicted-gene combiner, with detector scores fixed, one species' AP spans at most 0.042 (rat, 0.625 to 0.667). The reported combiner tables instead average predictions from three seeds; this check does not measure detector-training variation. Adding six frozen-probe scores (three elements, GENERator and Borzoi separately) changes AP by −0.0003 (−0.003 to +0.003) on the cross-validation species and +0.006 (−0.005 to +0.017) on the independent test species. A learned combination of the three detector scores and sequence descriptors, without gene models, lowers start-site AP by 0.018 on the cross-validation species.

**Recommendation within the tested scope.** For annotations like those evaluated, the annotation combiner has the higher mean AP, but it is not better in every species. Without an annotation, the promoter detector avoids the predicted-gene combiner's measured losses in cattle, *Candida* and budding yeast. The predicted-gene combiner helped in *Dimorphilus*, *Oikopleura* and *Klebsormidium* with Helixer gene models; this is not evidence that it helps every distant species or every gene predictor.

## 4. Accessible chromatin away from genes

**Can the detector rank accessible chromatin more than 1 kb from a gene start? AP is 0.28 to 0.78 in the eight cross-validation species, each scored by a species-and-partner-excluding detector. It is close to random in *Nematostella*. A separately fitted probe with Borzoi leads in human, mouse and rat, but human and mouse are not transfer tests for Borzoi.**

![Share of the top-ranked windows that hold accessible chromatin or an enhancer candidate away from gene starts, per species: the detector beside G+C content](figures/accuracy-distal.svg)

The figure shows the share of top-ranked tiles that hold the element ([section 6](#6-what-the-top-ranked-windows-contain)), not AP. Cross-validation bars use species-and-partner-excluding detector refits; the other bars use bundled detector weights. Its enhancer panel has the label-selection and training qualifications in [section 5](#5-enhancer-candidates).

Each row below is one species and each cell is AP on distal tiles. Distance-based scores are not included; distal tiles can still differ in their distance beyond the 1 kb cutoff. The probes use centred reference tables and single-species exclusions, unlike the tile-trained detector's paired folds. The probe with Borzoi is not the bundled `open_chromatin-generator-borzoi`, which uses final-layer mean pooling rather than layer-13 last-token pooling.

| Species | Random | G+C | Probe | Probe with Borzoi | Detector |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 0.020 | 0.06 | 0.14 | 0.58 | 0.28 (0.23–0.32) |
| mouse | 0.009 | 0.06 | 0.10 | 0.61 | 0.37 (0.32–0.41) |
| rat | 0.015 | 0.07 | 0.13 | 0.38 | 0.28 (0.25–0.31) |
| zebrafish | 0.086 | 0.18 | 0.21 | 0.19 | 0.47 (0.36–0.59) |
| fly | 0.038 | 0.07 | 0.14 | 0.15 | 0.39 (0.32–0.46) |
| worm | 0.023 | 0.09 | 0.33 | 0.27 | 0.37 (0.29–0.44) |
| *Arabidopsis* | 0.110 | 0.10 | 0.36 | 0.32 | 0.78 (0.74–0.81) |
| budding yeast | 0.012 | 0.03 | 0.35 | 0.19 | 0.28 (0.18–0.40) |
| **mean of eight refits** |  | **0.08** | **0.22** | **0.33** | **0.40** |
| cattle | 0.005 | 0.06 | 0.11 | 0.30 | 0.29 (0.22–0.36) |
| *Nematostella* | 0.022 | 0.02 | 0.03 | 0.03 | 0.03 (0.02–0.05) |
| *Candida* | 0.168 | 0.59 | 0.38 | 0.46 | 0.46 (0.39–0.54) |
| *Dimorphilus* | 0.005 | 0.01 | 0.11 | 0.11 | 0.06 (0.04–0.08) |
| *Oikopleura* | 0.091 | 0.27 | 0.18 | 0.17 | 0.24 (0.20–0.27) |

- **In the five cross-validation species outside mammals the detector exceeds the probe with Borzoi.** The difference is 0.09 to 0.46. Against the GENERator probe it leads in six of the eight species and is level in worm and budding yeast. Over the eight species it is +0.181 (+0.156 to +0.206) above that probe and +0.067 (+0.039 to +0.089) above the probe with Borzoi. These are comparisons between different training constructions, not an isolated encoder ablation.
- **In human, mouse and rat the probe with Borzoi leads**, by 0.10 to 0.30. Rat is outside Borzoi's human/mouse assay-training species. In cattle the two are level. The human and mouse comparisons are within Borzoi's training species; its lead also holds on tiles outside its training inputs, although this does not establish independence of all surrounding sequence context ([checks.md](checks.md#4-borzoi-on-mouse-sequence-it-was-not-trained-on)).
- **Transfer failed in the tested *Nematostella* lattice.** The detector is close to random (0.03 against 0.022), as are the other sequence models reported here. This one species does not establish failure in every new clade. In *Candida* and *Oikopleura* G+C content ranks open regions better than the detector (0.59 against 0.46 in *Candida*; 0.27 against 0.24 in *Oikopleura*, −0.039, −0.073 to −0.007). In *Dimorphilus* the detector is above random and below the GENERator probe (−0.054, −0.091 to −0.013).
- **Over the three independent test species the detector is level with the probe with Borzoi** (−0.001, −0.020 to +0.019) and with G+C content (+0.039, −0.002 to +0.073).
- **The predicted-gene combiner is worse on average.** Its AP is 0.031 below the accessibility detector on the cross-validation species. It also adds other detector scores, sequence descriptors and a tree model; this is not a gene-model-only comparison, and its species exclusions are not fully nested ([section 3](#3-gene-models-and-annotations)).
- **The tile-trained construction outperforms the earlier centred-window construction.** The mean difference is +0.145 (+0.127 to +0.163) on the cross-validation species. Training data, species, labels, flanks, epochs and splits also differ ([section 2](#2-transcription-start-sites)).

**AlphaGenome probes are another reference point, not an assay-matched controlled comparison.** The reference-table probe on frozen AlphaGenome vectors reaches 0.69 (0.64–0.73) and 0.62 (0.58–0.66) in human and mouse. These are not transfer species for AlphaGenome, which was trained on human and mouse assays; exact overlap with the evaluation assays was not established. In rat it reaches 0.40 (0.35–0.44) and in cattle 0.28 (0.22–0.35), where the detector reaches 0.28 and 0.29. It is below the detector in the five tested non-mammalian cross-validation species. Its centred reference-table training and rotating validation splits differ from the detectors' tile training and paired exclusions ([design-evidence.md](design-evidence.md#do-evo-2-and-alphagenome-help-on-genome-tiles)).

On all tiles, near genes included, *Nematostella* reaches 0.15 against a random 0.063, and closeness to a predicted gene start reaches 0.31: there the position of genes says more than the sequence model.

## 5. Enhancer candidates

**Can the tested detectors rank enhancer candidates away from genes? They rank them above random in all eight measured species.** Seven rows use species-and-partner-excluding detector refits, and cattle uses the bundled enhancer weights. The detector leads in zebrafish, worm and *Arabidopsis*; a probe leads in mouse, rat, cattle and fly. Budding yeast has candidate labels but no detector result here.

Each row is one species and each cell is AP on distal tiles. The **probe with Borzoi** is fitted to centred reference tables from other species, using accessible regions with an active histone mark as positives and a rotating validation species. It is not the bundled `enhancer-generator-borzoi`, whose GENERator layer and pooling differ. The **lattice probes** use candidate labels from other species' lattice tiles and another species for validation, with the tested species alone excluded. The detector instead uses two-epoch tile training, flanks and paired exclusions. Human and mouse Borzoi rows are not cross-species transfer tests.

**The atlas reference uses the evaluation lattice for context selection.** For each EnhancerAtlas context, intervals no longer than 5 kb are intersected with the same species' evaluation tiles. A context is retained if at least 30 accessibility-scored tiles have at least 250 bp overlap and their accessible fraction is at least twice the accessible fraction of all accessibility-scored tiles. Candidate positives then require overlap in two retained contexts; negatives touch no atlas interval. This selects on accessibility labels of tiles later scored for enhancer candidates, before model scores are consulted. It affects rat, zebrafish, fly, worm, *Arabidopsis* and cattle here, and the retained contexts are also used for their detector training labels. Human and mouse use ENCODE registry labels instead. The atlas results measure agreement with this accessibility-selected reference, not a reference selected independently of the evaluation lattice ([label code](../scripts/lattice/enh_labels.py)).

**The human and fly detector rows share a training anomaly.** Their common enhancer fold had a logged loss of 0.949 at step 840 of 4,208 and a final recorded loss of 0.367, versus 0.242 to 0.263 in the other three enhancer folds. The spike was early, not late. Whether this affected the human or fly AP, or the comparison with tile-only detectors, was not measured.

| Species | Random | G+C | Probe with Borzoi | Lattice probe | Lattice probe with Borzoi | Detector |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.228 | 0.46 | 0.53 | 0.53 | 0.56 | 0.52 (0.44–0.61) |
| mouse | 0.049 | 0.18 | 0.46 | 0.39 | 0.76 | 0.53 (0.47–0.58) |
| rat | 0.040 | 0.10 | 0.41 | 0.18 | 0.40 | 0.30 (0.26–0.35) |
| zebrafish | 0.039 | 0.10 | 0.22 | 0.21 | 0.22 | 0.32 (0.25–0.39) |
| fly | 0.528 | 0.44 | 0.69 | 0.76 | 0.77 | 0.71 (0.67–0.76) |
| worm | 0.220 | 0.23 | 0.37 | 0.51 | 0.50 | 0.76 (0.69–0.82) |
| *Arabidopsis* | 0.030 | 0.02 | 0.12 | 0.24 | 0.34 | 0.53 (0.42–0.63) |
| cattle | 0.006 | 0.06 | 0.32 | 0.11 | 0.28 | 0.22 (0.16–0.28) |

- **In zebrafish, worm and *Arabidopsis* the detector leads.** It is 0.10 to 0.25 above the best probe. In fly the two lattice probes are above it (0.76 and 0.77 against 0.71).
- **In rat and cattle the reference-table probe with Borzoi leads.** It is 0.10 above the detector in rat and 0.10 above it in cattle (+0.101, +0.030 to +0.164). These are layer-13 last-token probe results, not scores of the final-layer mean-pooled bundled `enhancer-generator-borzoi`. In human this probe is level with the detector (0.53 against 0.52) and in mouse below it (0.46 against 0.53).
- **In mouse the lattice probe with Borzoi leads.** It is 0.24 above the detector. Mouse is a Borzoi training species. Relative to the reference-table probe, this also changes the positive labels, sampling and validation split, not just the encoder.
- **Over the seven cross-validation species the detector and lattice probe with Borzoi are level** (−0.019, −0.038 to +0.003, probe minus detector), and the detector is +0.122 (+0.104 to +0.137) above the lattice probe on GENERator alone.
- **The flanked construction scored lower in human and fly.** AP is 0.52 and 0.71 there, against 0.65 and 0.85 for tile-only detector refits. The flanked human/fly training run had the loss anomaly noted above, so the difference cannot be attributed to flanks alone. In the other six species the flanked construction is higher by 0.05 to 0.33.
- **The tile-trained construction outperforms the earlier centred-window construction.** The mean difference is +0.121 (+0.106 to +0.136) on six cross-validation species. Labels, species, sampling, flanks, epochs and splits also change ([section 2](#2-transcription-start-sites)); this is not an isolated test of tile training.
- **The predicted-gene combiner gives a small mean gain.** It gains +0.020 (+0.003 to +0.039) on the cross-validation species, with two species above the enhancer detector and two below, and loses in cattle (−0.041, −0.077 to −0.008). This also adds other detector scores, sequence descriptors and a tree model; its cross-validation is not fully nested ([section 3](#3-gene-models-and-annotations)). No combiner for distal elements is bundled.

No species absent from pre-training has candidate labels, so enhancer candidates were not tested in such a species.

## 6. What the top-ranked windows contain

**What does AP 0.3 for a distal element mean here? Top-ranked tiles can be strongly enriched even when many lack a reference label.**

The table reuses the detector scores from sections 4 and 5, including their refitted-versus-bundled distinction, atlas context selection and the human/fly enhancer training anomaly. **AUROC** is the chance that a labelled tile outscores an unlabelled one, with ties counting half. The **top tiles** are the N highest-scoring distal tiles, where N is the number of labelled distal tiles. With that many selected, precision equals recall. **Labelled** is the share that hold the element. **Labelled by any reference** also counts tiles labelled as a start site, accessible chromatin or enhancer candidate by another reference; it is not given for human and mouse enhancer candidates, where tiles touching another registry element are excluded. These quantities describe reference agreement, not experimentally confirmed new elements.

| Species | Element | Random | AUROC | Labelled | Labelled by any reference |
| --- | --- | ---: | ---: | ---: | ---: |
| human | accessible | 0.02 | 0.88 | 0.32 | 0.57 |
| human | enhancer candidate | 0.23 | 0.76 | 0.49 | – |
| mouse | accessible | 0.009 | 0.95 | 0.40 | 0.54 |
| mouse | enhancer candidate | 0.05 | 0.92 | 0.51 | – |
| rat | accessible | 0.02 | 0.90 | 0.32 | 0.39 |
| rat | enhancer candidate | 0.04 | 0.84 | 0.34 | 0.36 |
| zebrafish | accessible | 0.09 | 0.90 | 0.52 | 0.54 |
| zebrafish | enhancer candidate | 0.04 | 0.86 | 0.38 | 0.61 |
| fruit fly | accessible | 0.04 | 0.84 | 0.41 | 0.55 |
| fruit fly | enhancer candidate | 0.53 | 0.74 | 0.71 | 0.71 |
| worm (*C. elegans*) | accessible | 0.02 | 0.86 | 0.41 | 0.63 |
| worm (*C. elegans*) | enhancer candidate | 0.22 | 0.92 | 0.71 | 0.71 |
| *Arabidopsis* | accessible | 0.11 | 0.95 | 0.70 | 0.70 |
| *Arabidopsis* | enhancer candidate | 0.03 | 0.95 | 0.51 | 0.69 |
| budding yeast | accessible | 0.01 | 0.92 | 0.28 | 0.39 |
| cattle | accessible | 0.005 | 0.95 | 0.33 | 0.36 |
| cattle | enhancer candidate | 0.006 | 0.95 | 0.28 | 0.34 |
| sea anemone | accessible | 0.02 | 0.61 | 0.02 | 0.02 |
| *Candida* | accessible | 0.17 | 0.79 | 0.43 | 0.43 |
| marine annelid | accessible | 0.005 | 0.87 | 0.12 | 0.12 |
| tunicate | accessible | 0.09 | 0.71 | 0.27 | 0.27 |

- **AUROC is 0.84 to 0.95 in 16 of the 21 rows.** The exceptions are enhancer candidates in human and fly and accessible chromatin in *Nematostella*, *Candida* and *Oikopleura*. The data do not establish why these rows differ.
- **Rarity turns a good ranking into a modest AP.** In cattle 0.5% of distal tiles are accessible. A third of the top windows are, which is 62 times the random share. In rat the enrichment is 21-fold.
- **Some top tiles have reference labels for another element.** Of the top tiles for accessible chromatin in human, 32% are accessible and a further 25% have an enhancer-candidate or start-site label. In zebrafish, 23% of the top enhancer-candidate tiles have accessibility labels but no candidate label. An unlabelled tile is not thereby shown to be an element.

The second table asks which candidate tiles are found. Each cell is the share lying among the top tiles, grouped by the number of retained EnhancerAtlas contexts (tissues, cell types or stages) that label them. Counts of candidate tiles are in brackets; a dash means fewer than 20 tiles. The contexts were selected using accessibility labels on the same evaluation lattice ([section 5](#5-enhancer-candidates)), so this is conditional on that selection.

| Species | 2 contexts | 3 or 4 | 5 or more |
| --- | ---: | ---: | ---: |
| rat | 0.23 (1,775) | 0.43 (852) | 0.70 (288) |
| zebrafish | 0.31 (1,623) | 0.45 (923) | 0.56 (295) |
| fruit fly | 0.70 (2,097) | 0.67 (2,262) | 0.75 (2,073) |
| worm (*C. elegans*) | 0.60 (1,149) | 0.75 (986) | 0.90 (387) |
| *Arabidopsis* | 0.42 (175) | 0.66 (90) | – |
| cattle | 0.24 (295) | 0.31 (146) | 0.58 (26) |

A candidate tile recorded in more retained contexts is found more often in five of the six species; fly is the exception. This is an association with context count, not evidence that tissue specificity causes errors. Relabelling or changing context selection to test that explanation was not done.

**Start sites, read the same way.** The N highest-scoring tiles are taken, N being the number with a reference start site, and each cell is the share holding one. The detector rows use species-and-partner-excluding refits for the eight cross-validation species and bundled weights for the other six. Combiner columns use the three-seed construction, not a reload of the bundled combiner files; cross-validation is not fully nested ([section 3](#3-gene-models-and-annotations)). Annotation and predicted genes alone rank by distance to a transcript start. Intervals resample genome blocks ([`scripts/lattice/ltop.py`](../scripts/lattice/ltop.py)).

| Species | Random | Annotation alone | Predicted genes alone | Detector | With predicted genes | With annotation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.5% | 61% | 57% | 62% (59% to 66%) | 66% (62% to 70%) | 72% (68% to 76%) |
| mouse | 0.4% | 63% | 48% | 63% (57% to 67%) | 61% (56% to 67%) | 73% (68% to 78%) |
| rat | 0.2% | 62% | 40% | 64% (52% to 71%) | 65% (53% to 72%) | 73% (65% to 77%) |
| zebrafish | 0.4% | 52% | 22% | 48% (42% to 53%) | 46% (40% to 51%) | 57% (51% to 63%) |
| fruit fly | 5.7% | 81% | 76% | 70% (67% to 73%) | 77% (75% to 79%) | 81% (79% to 83%) |
| nematode worm | 3.6% | 14% | 16% | 34% (32% to 36%) | 36% (34% to 39%) | 37% (34% to 39%) |
| *Arabidopsis* | 11% | 60% | 78% | 84% (82% to 86%) | 84% (82% to 86%) | 82% (80% to 84%) |
| budding yeast | 23% | 81% | 79% | 87% (86% to 87%) | 84% (83% to 85%) | 87% (86% to 87%) |
| cattle | 0.2% | 22% | 36% | 63% (58% to 69%) | 64% (59% to 69%) | 67% (60% to 72%) |
| sea anemone | 1.3% | 30% | 26% | 54% (49% to 57%) | 56% (53% to 59%) | 65% (62% to 68%) |
| *Candida* yeast | 24% | 82% | 78% | 87% (86% to 88%) | 84% (83% to 85%) | 86% (84% to 87%) |
| marine annelid | 5.7% | 57% | 40% | 66% (64% to 68%) | 67% (65% to 69%) | 76% (74% to 77%) |
| tunicate | 6.8% | 39% | 23% | 43% (41% to 45%) | 46% (44% to 48%) | 56% (54% to 57%) |
| green alga | 2.3% | 32% | 17% | 30% (28% to 32%) | 37% (35% to 39%) | 43% (41% to 45%) |

Joined with an annotation, the detector has a higher share than the detector alone in eleven of the fourteen species and a higher share than the annotation alone in thirteen (not in fly, 81% against 81%).

## 7. Enhancer activity

**Do the species-excluding enhancer detector refits predict reporter activity well? No: the measured rankings are weak. This is not an activity measurement of the bundled enhancer detector file.**

Two reporter data sets were scored ([protocol.md](protocol.md#reporter-tested-sequences)). The detector for human and fly excludes both human and fly, and the mouse detector excludes mouse and worm. They are the paired folds used above; the human/fly fold has the loss anomaly in [section 5](#5-enhancer-candidates). Candidate-trained lattice probes instead leave the tested species alone out and use a rotating validation species. They are not bundled probe files. Activity-trained probes use other fly sequences. VISTA intervals resample elements; DeepSTARR intervals resample sequences, not genomic blocks.

**VISTA.** Human and mouse reference-allele elements tested at embryonic day 11.5 in transgenic mouse embryos, active against inactive, excluding conflicting outcomes. Elements are split into overlapping windows and assigned their highest window score. Detectors read up to 500 bp of the element on each side of a window, while the frozen GENERator probes read the window alone, so this is not an isolated comparison of fine-tuning. Each cell is AUROC, where 0.5 is random.

| Score | Human elements | Mouse elements |
| --- | ---: | ---: |
| element length | 0.57 | 0.40 |
| G+C | 0.58 | 0.52 |
| enhancer detector | 0.62 (0.60–0.64) | 0.64 (0.61–0.67) |
| probe on candidates, language model | 0.65 (0.62–0.67) | 0.67 (0.64–0.69) |
| the same, no mammal in training | 0.62 (0.60–0.64) | 0.62 (0.59–0.65) |

**DeepSTARR.** Fly sequences of 249 bp, with activity measured in fly cells with a developmental and a housekeeping promoter. Each cell is the rank correlation of a score with measured activity, where 0 is random. The last three rows are a ridge regression (a regularised linear model) on the vectors of the frozen language model, fitted to the measured activity of other fly sequences and tested on the chromosome arm the data set holds out.

| Score | Developmental promoter | Housekeeping promoter |
| --- | ---: | ---: |
| CpG observed/expected | 0.17 (0.16–0.18) | 0.22 (0.20–0.23) |
| enhancer detector | 0.08 (0.06–0.09) | 0.07 (0.05–0.08) |
| probe on candidates, language model | 0.22 (0.21–0.23) | 0.18 (0.17–0.19) |
| probe trained on activity, 1,000 sequences | 0.36 | 0.36 |
| probe trained on activity, 10,000 sequences | 0.44 | 0.41 |
| probe trained on activity, 100,000 sequences | 0.48 (0.47–0.49) | 0.43 (0.42–0.45) |

- **The tested candidate-trained constructions rank activity weakly.** In the VISTA rows above none exceeds AUROC 0.67. On DeepSTARR the paired-fold enhancer detector correlates with activity at 0.07 to 0.08, below the CpG ratio. The 249 bp DeepSTARR sequences have no flanks; a separately refitted tile-only detector reached 0.19 to 0.23. The fold's training anomaly prevents attributing that difference to flanks alone.
- **Training on measured activity helps within this fly test.** The ridge probe fitted to 100,000 other fly sequences reaches Spearman correlation 0.48 and Pearson correlation 0.47 for developmental activity. It differs from the candidate-trained probes in target labels, training species and sample size, so this does not isolate the label change.
- **The fly developmental-activity ridge probe transfers poorly in this VISTA test.** Its AUROC is 0.53 (0.51–0.55) for human elements and 0.41 (0.37–0.44) for mouse elements. This describes that probe, assay and training set, not every fly activity model.

`bridge finetune` trains classifiers only. Fine-tuning the language model on activity values and reporter scoring of the bundled enhancer file were not measured here.

## 8. What the evidence does not cover

1. **An isolated benefit of predicted genes.** The predicted-gene combiner also adds other detectors, descriptors and learned trees. Its gain is +0.012 on the cross-validation species and not resolved on the independent test species. It loses in cattle, *Candida* and budding yeast. The cross-validation tree evaluation is not fully nested (section 3).
2. **General transfer of distal accessibility to every new clade.** The detector was close to random in *Nematostella*, below G+C content in *Candida* and *Oikopleura*, and below the GENERator probe in *Dimorphilus*. These are measured species, not a rule for all clades.
3. **An isolated effect of flanks on enhancer candidates.** The flanked human/fly fold had a training loss spike and higher final loss than the other enhancer folds; no retraining isolated its effect. Both rows are lower than the tile-only construction.
4. **Enhancer candidates in a species absent from pre-training.** None has candidate labels. Atlas candidate labels in the other species were selected using accessibility on the evaluation lattice (section 5).
5. **Enhancer activity of the bundled file.** Section 7 measures species-excluding refits and separately trained probes, not that file.
6. **A blind test of the flanks.** The flanks were adopted after the independent test species and species absent from pre-training had been scored with tile-only detectors.
7. **Detector-training seed variation for the reported flanked detectors.** Only tile-only detector seeds and fixed-detector combiner seeds were checked ([checks.md](checks.md#1-training-seed)).
8. **Elements absent from the references.** Every score measures agreement with a reference, not all biological elements. The cattle reference covers liver only. The *Dimorphilus* annotation was refined using the start-site data, so annotation is not an independent baseline. The *Oikopleura* and *Klebsormidium* start data lack replicates. The *Oikopleura* accessibility peaks were called for this evaluation; peak-calling and reference selection are part of the measured procedure ([protocol.md](protocol.md#targets-and-label-rules)).

The scripts and versions behind every number are listed in [protocol.md](protocol.md#scripts-versions-and-data-sources).
