# Results

This page reports how accurately BRIDGE-LM finds regulatory elements in genomes it was not trained on. Section 1 says what was tested and how to read a number, sections 2 to 7 each take one question, and section 8 lists what the evidence does not cover. The test procedure is defined in [protocol.md](protocol.md), and five checks on these results are in [checks.md](checks.md).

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

The table gives the average precision (AP) of the fine-tuned detectors, and in its second row of the combiner that adds an annotation. The columns are three groups of test species: eight left out of training one at a time, three that supplied no training data, and three that are also new to the pre-trained models ([section 1](#1-what-was-tested)). Where a cell lists single species, the order is cattle, sea anemone, *Candida* in the third column and annelid, tunicate, green alga in the fourth. AP is 1 for a perfect ranking of the 500 bp windows of a genome, and a random ranking scores the share of windows that hold an element.

| Element | Random | Leave-one-out species (8) | Independent test species (3) | Species absent from pre-training (3) |
| --- | --- | --- | --- | --- |
| start sites, detector | 0.002–0.24 | mean 0.66, range 0.30–0.92 | mean 0.71, range 0.50–0.92 | 0.73, 0.41, 0.22 |
| start sites, detector with an annotation | 0.002–0.24 | mean 0.72 | mean 0.78 | 0.83, 0.56, 0.41 |
| accessible chromatin, distal | 0.005–0.17 | mean 0.40, range 0.28–0.78 | 0.29, 0.03, 0.46 | 0.06, 0.24 in two species |
| enhancer candidates, distal | 0.006–0.53 | 0.30–0.76 in seven species | 0.22 in cattle | not measured |

What the results show:

1. **Start sites are found in every species tested.** The promoter detector is far above the random level in all fourteen, and it is the most accurate method that uses the sequence alone ([section 2](#2-transcription-start-sites)).
2. **A curated annotation adds to the detector; predicted gene models add little.** With an annotation the AP rises by 0.06 to 0.15 in the mean of each group. Predicted gene models add about 0.01 in the first two groups, which is not resolved on the independent test species, and 0.05 on the species absent from pre-training. They lower the AP in cattle ([section 3](#3-gene-models-and-annotations)).
3. **Accessible chromatin away from genes is predicted where a related species was in training, and not in a new clade.** The detector is close to random in the sea anemone, and plain G+C content beats it in *Candida* and the tunicate. In human, mouse and rat a probe that adds the Borzoi track model is more accurate than the detector; in cattle the two are level ([section 4](#4-accessible-chromatin-away-from-genes)).
4. **Enhancer candidates are ranked above random in all eight species where they were tested, at an AP of 0.22 to 0.76** ([section 5](#5-enhancer-candidates)).
5. **A low AP for a distal element still means strong enrichment, and most misses are elements seen in few tissues.** In cattle 0.5% of distal windows are accessible, and 33% of the top-ranked ones are. In rat the detector finds 23% of the candidates recorded in two tissues or cell types and 70% of those recorded in five or more ([section 6](#6-what-the-top-ranked-windows-contain)).
6. **The enhancer detector does not predict enhancer activity.** On sequences tested in reporter assays it separates active from inactive ones only weakly ([section 7](#7-enhancer-activity)).

## 1. What was tested

Fourteen species were tested, and no detector or combiner was trained on the species it was tested on. The species fall into three groups that differ in how much the models had seen of them ([protocol.md](protocol.md#species-and-prior-exposure)).

- **Leave-one-out species** (eight). To test one, it is removed from training and the detectors and combiners are retrained. The design of the tool was chosen from these results, so they can be optimistic.
- **Independent test species** (three). They supplied no training data, and they are tested with the bundled detectors and combiners. One design choice was made with their results in view: the detectors were made to read 500 bp on either side of each window after these species had been scored.
- **Species absent from pre-training** (three). In addition, their nuclear genomes are absent from the corpus of the language model and they are absent from the species lists of the gene predictor Helixer. The other eleven species are in both: GENERator-v2 was pre-trained, without regulatory labels, on gene regions of annotated eukaryotic genomes of about 13,000 genera ([corpus](https://huggingface.co/datasets/GenerTeam/pretrain_data_eukaryote)), and Helixer was trained or selected on their annotations ([species lists](https://github.com/usadellab/Helixer/blob/main/docs/model_overview.md)). The same qualification about the flanks applies.

Each row of the table is one test genome. A tile is a 500 bp window of the genome. Each count is the number of positive tiles. The percentage is their share of the tiles scored for that element, which are fewer than the Tiles column because each element has tiles that are not scored ([protocol.md](protocol.md#targets-and-label-rules)). Distal tiles lie more than 1 kb from every reference and annotated start site.

| Species | Group | Assembly | Tiles | Start sites | Accessible, distal | Enhancer candidates, distal |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| human | leave-one-out | hg38 | 90,000 | 488 (0.5%) | 1,544 (2.0%) | 13,449 (22.8%) |
| mouse | leave-one-out | mm10 | 88,224 | 332 (0.4%) | 710 (0.9%) | 3,534 (4.9%) |
| rat | leave-one-out | rn6 | 85,570 | 154 (0.2%) | 1,209 (1.5%) | 2,915 (4.0%) |
| zebrafish | leave-one-out | danRer11 | 89,281 | 337 (0.4%) | 6,921 (8.6%) | 2,841 (3.9%) |
| fly | leave-one-out | dm6 | 39,979 | 2,170 (5.7%) | 902 (3.8%) | 6,432 (52.8%) |
| worm | leave-one-out | ce11 | 40,000 | 1,402 (3.6%) | 312 (2.3%) | 2,522 (22.0%) |
| *Arabidopsis* | leave-one-out | TAIR10 | 39,996 | 4,110 (11.4%) | 1,326 (11.0%) | 276 (3.0%) |
| budding yeast | leave-one-out | sacCer3 | 24,134 | 4,698 (23.3%) | 57 (1.2%) | 328 (7.3%) |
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
- **Detector** means the fine-tuned detector for the element, which reads each tile with 500 bp of the genome on either side. **Probe** means a linear model on the vectors of the language model GENERator-v2, whose own weights stay unchanged (frozen), and **probe with Borzoi** a linear model on GENERator-v2 joined with the track model Borzoi. The probe with Borzoi joins the same two encoders as the bundled `*-generator-borzoi` detectors but is not the bundled file: it reads GENERator at layer 13, where the bundled detectors read the final layer, and it was trained with the tested species left out. Borzoi was trained on human and mouse assays, so its results for those two species are not a test on a new species.

**Labels.** Start sites come from EPDnew or from measured start clusters matched to the annotation, accessible chromatin from regions open in two or more experiments, and enhancer candidates from the ENCODE registry (human, mouse) or EnhancerAtlas 3.0 (other species). Enhancer candidates are called mainly from chromatin assays and were not tested for activity. The rules and their species-specific exceptions are in [protocol.md](protocol.md#targets-and-label-rules).

## 2. Transcription start sites

**Can the detector locate start sites in a species it was not trained on? Yes, in all fourteen, and better than any other method that uses the sequence alone.**

![Share of the top-ranked windows that hold a true transcription start site, per species: the detector alone and joined with gene models](figures/accuracy-start-sites.svg)

The figure shows the share of the top-ranked tiles that hold a start site, which is tabulated in [section 6](#6-what-the-top-ranked-windows-contain). The tables of this section give average precision.

Each row of the table is one species, and each cell is the AP for start sites. **Annotated start** and **predicted gene start** score a tile by its closeness to the nearest transcript start of the curated annotation, or to the nearest 5′ end of a gene predicted by Helixer from the same sequence. The last two columns join the detectors with gene models and are the subject of section 3.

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
| **mean of eight** |  | **0.54** | **0.45** | **0.46** | **0.66** | **0.67** | **0.72** |
| cattle | 0.002 | 0.22 | 0.30 | 0.47 | 0.70 (0.65–0.76) | 0.66 (0.60–0.73) | 0.72 (0.67–0.78) |
| *Nematostella* | 0.013 | 0.30 | 0.21 | 0.26 | 0.50 (0.46–0.56) | 0.59 (0.55–0.63) | 0.70 (0.67–0.74) |
| *Candida* | 0.242 | 0.81 | 0.78 | 0.66 | 0.92 (0.91–0.94) | 0.91 (0.89–0.92) | 0.91 (0.90–0.92) |
| **mean of three** |  | **0.44** | **0.43** | **0.46** | **0.71** | **0.72** | **0.78** |
| *Dimorphilus* | 0.057 | 0.57 | 0.38 | 0.45 | 0.73 (0.70–0.75) | 0.74 (0.71–0.76) | 0.83 (0.81–0.84) |
| *Oikopleura* | 0.068 | 0.37 | 0.19 | 0.24 | 0.41 (0.38–0.43) | 0.44 (0.41–0.46) | 0.56 (0.54–0.58) |
| *Klebsormidium* | 0.023 | 0.32 | 0.15 | 0.06 | 0.22 (0.20–0.25) | 0.34 (0.32–0.36) | 0.41 (0.39–0.44) |

The detector is above the probe in every species. The table below gives the mean difference in AP for each group of species.

| Detector minus | Leave-one-out (8) | Independent (3) | Absent from pre-training |
| --- | ---: | ---: | ---: |
| probe | +0.203 (+0.190 to +0.216) | +0.245 (+0.214 to +0.277) | +0.202 (+0.192 to +0.211) |
| probe with Borzoi | +0.195 (+0.184 to +0.207) | +0.185 (+0.152 to +0.219) | +0.171 (+0.160 to +0.181), two species |

The detector also scores higher than the distance to a predicted gene start in all fourteen species, and higher than the distance to an annotated start in twelve. Fly and *Klebsormidium* are the two exceptions.

**Simpler scores.** In mammals G+C content alone reaches an AP of 0.19 to 0.32, which is the CpG-island signal. Outside mammals no composition score exceeds 0.30. The table gives the AP of G+C content, of the ratio of observed to expected CpG, of a linear probe on 6-mer counts, and of the probe with Borzoi on the leave-one-out species.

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
- Worm, 0.30. The worm reference lists few start sites (7,120 in the genome). Of the worm tiles that hold an annotated start, 14% hold a reference start, against 52 to 81% in the other seven leave-one-out species: the test tiles hold 6,293 annotated starts and 1,402 reference starts. A predicted start that the reference lacks counts as an error, so the worm AP understates every method. The annotated start reaches only 0.12 there.
- Zebrafish and *Oikopleura*, 0.45 and 0.41.

**What the flanks contribute.** The same detector trained and scored on each tile alone is lower in all fourteen species, by 0.08 to 0.27. The same model fine-tuned on up to 500 windows per species, each centred on an element, is 0.22 below the detector on the leave-one-out species (detector minus that model: +0.222, +0.207 to +0.236). That comparison changes four things at once: tiles in place of centred windows, six times as many examples, more species, and the flanks. Of these four, only the effect of the flanks was measured separately ([design-evidence.md](design-evidence.md#how-much-flanking-sequence)).

## 3. Gene models and annotations

**Does adding gene models to the detector improve start sites? A curated annotation does. Predicted gene models add little where the detector is already strong, and they help in the two species farthest from training.**

The combiners `tss-genes` and `tss-annotation` join the scores of the three detectors with features of predicted gene models or of an annotation ([methodology.md](methodology.md#gene-models-and-the-combiner)). Their AP per species is in the last two columns of the table in section 2. The table below gives mean differences in AP for each group, with 95% intervals. The combiners are gradient-boosted decision trees. "Trees on gene models alone" is the same kind of model fitted to the gene-model features without the detector scores.

| Comparison | Leave-one-out (8) | Independent (3) | Absent from pre-training (3) |
| --- | ---: | ---: | ---: |
| with predicted genes, minus detector | +0.012 (+0.004 to +0.019) | +0.008 (−0.008 to +0.024) | +0.052 (+0.046 to +0.058) |
| with annotation, minus detector | +0.064 (+0.054 to +0.075) | +0.069 (+0.055 to +0.082) | +0.147 (+0.140 to +0.155) |
| with predicted genes, minus predicted gene start | +0.222 (+0.208 to +0.235) | +0.286 (+0.262 to +0.315) | +0.267 (+0.257 to +0.278) |
| with annotation, minus annotated start | +0.187 (+0.173 to +0.202) | +0.334 (+0.312 to +0.360) | +0.180 (+0.171 to +0.191) |
| with predicted genes, minus trees on gene models alone | +0.107 (+0.094 to +0.119) | +0.160 (+0.136 to +0.179) | +0.120 (+0.112 to +0.127) |
| with annotation, minus trees on the annotation alone | +0.141 (+0.121 to +0.161) | +0.241 (+0.216 to +0.261) | +0.171 (+0.163 to +0.180) |

- **Predicted gene models.** On the leave-one-out species the gain over the detector is +0.012. It is resolved upward in human, fly and worm, and downward in budding yeast (−0.03). On the independent test species the mean gain is not resolved: predicted genes add 0.09 in *Nematostella* and take away 0.05 in cattle (−0.085 to −0.004) and 0.02 in *Candida*. On the species absent from pre-training they add +0.008 (+0.004 to +0.012) in *Dimorphilus*, +0.034 (+0.023 to +0.044) in *Oikopleura* and +0.115 (+0.101 to +0.126) in *Klebsormidium*.
- **An annotation.** The gain over the detector is resolved in six of the eight leave-one-out species; *Arabidopsis* and budding yeast are level. Among the independent test species it is +0.20 in *Nematostella*, not resolved in cattle, and 0.01 lower in *Candida*.
- **Either combination is far above gene models used alone**, in all fourteen species. A predicted 5′ end lies in the tile of the reference start for only 41 to 83% of the reference starts, by species.

Three qualifications apply.

- **The cattle loss depends on the reference.** The cattle start sites come from liver alone. Scored against start clusters of six tissues, the loss from predicted genes shrinks to under 0.01 and no gain appears ([checks.md](checks.md#2-the-cattle-reference)).
- **The gene predictor matters.** All results here use Helixer. With gene models from AUGUSTUS, run without untranslated regions, the combination is resolved below the detector alone in ten of fourteen species ([checks.md](checks.md#3-gene-models-from-another-predictor)).
- **The leave-one-out combiners are not fully independent of the tested species.** Each was trained on the tiles of the other seven species, and the detector scores of those training tiles come from detectors trained without the tile's own species but, for most, with the tested species. For example, the combiner tested on human was trained on mouse tiles, and the detector that scored those mouse tiles had been trained with human. The independent test species and the species absent from pre-training are free of this path.

Across five training seeds of the combiner, the AP of one species varies by at most 0.04 (rat, 0.63 to 0.67). Adding the two probes to the combiner changes nothing: −0.0003 (−0.003 to +0.003) on the leave-one-out species and +0.006 (−0.005 to +0.017) on the independent test species. Combining the three detectors with each other, without gene models, lowers the AP for start sites by 0.018.

**Recommendation.** With an annotation, use `tss-annotation`. Without one, use the promoter detector alone, and add predicted gene models only for a species far from every training species, from a predictor that models untranslated regions.

## 4. Accessible chromatin away from genes

**Can the detector find accessible chromatin more than 1 kb from a gene start? In species with a relative in training it reaches an AP of 0.28 to 0.78. In a clade with none it fails. In mammals a probe with Borzoi is better.**

![Share of the top-ranked windows that hold accessible chromatin or an enhancer candidate away from gene starts, per species: the detector beside G+C content](figures/accuracy-distal.svg)

The figure shows the share of the top-ranked tiles that hold the element ([section 6](#6-what-the-top-ranked-windows-contain)). The table gives average precision.

Each row is one species and each cell the AP on distal tiles. The distance to a gene start carries no information here, because every distal tile lies more than 1 kb from every start site.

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
| **mean of eight** |  | **0.08** | **0.22** | **0.33** | **0.40** |
| cattle | 0.005 | 0.06 | 0.11 | 0.30 | 0.29 (0.22–0.36) |
| *Nematostella* | 0.022 | 0.02 | 0.03 | 0.03 | 0.03 (0.02–0.05) |
| *Candida* | 0.168 | 0.59 | 0.38 | 0.46 | 0.46 (0.39–0.54) |
| *Dimorphilus* | 0.005 | 0.01 | 0.11 | 0.11 | 0.06 (0.04–0.08) |
| *Oikopleura* | 0.091 | 0.27 | 0.18 | 0.17 | 0.24 (0.20–0.27) |

- **Outside mammals the detector leads.** In the five leave-one-out species outside mammals it is 0.09 to 0.46 above the probe with Borzoi. Against the probe it leads in six of the eight leave-one-out species and is level in worm and budding yeast. Over the eight leave-one-out species it is +0.181 (+0.156 to +0.206) above the probe and +0.067 (+0.039 to +0.089) above the probe with Borzoi.
- **In mammals the probe with Borzoi leads**, by 0.10 to 0.30 in human, mouse and rat, and rat is a species Borzoi never saw. In cattle the two are level. Borzoi's advantage in human and mouse holds on regions it was not trained on ([checks.md](checks.md#4-borzoi-on-mouse-sequence-it-was-not-trained-on)).
- **In a new clade the detector fails.** In *Nematostella*, an animal phylum with no species in training, it is close to random (0.03 against 0.022), as is every other sequence model. In *Candida* and *Oikopleura* G+C content alone ranks open regions better than the detector (0.59 against 0.46 in *Candida*; 0.27 against 0.24 in *Oikopleura*, −0.039, −0.073 to −0.007). In *Dimorphilus* the detector is above random and below the probe (−0.054, −0.091 to −0.013).
- **Over the three independent test species the detector is level with the probe with Borzoi** (−0.001, −0.020 to +0.019) and with G+C content (+0.039, −0.002 to +0.073).
- **Gene models do not help.** Adding predicted genes lowers the AP by 0.031 on the leave-one-out species.
- **Fine-tuning on tiles pays.** The same model fine-tuned on windows centred on elements is 0.15 below the detector on the leave-one-out species (detector minus that model: +0.145, +0.127 to +0.163).

**A track model trained on the assays themselves is a reference point.** A probe on AlphaGenome reaches 0.69 (0.64–0.73) and 0.62 (0.58–0.66) in human and mouse, the species AlphaGenome was trained on. In rat it reaches 0.40 (0.35–0.44) and in cattle 0.28 (0.22–0.35), where the detector reaches 0.28 and 0.29. Outside mammals it is below the detector in every species tested ([design-evidence.md](design-evidence.md#do-evo-2-and-alphagenome-help-on-genome-tiles)).

On all tiles, near genes included, *Nematostella* reaches 0.15 against a random 0.063, and closeness to a predicted gene start reaches 0.31: there the position of genes says more than the sequence model.

## 5. Enhancer candidates

**Can the detector find enhancer candidates away from genes? It ranks them above random in all eight species where it was tested. It leads in zebrafish, worm and *Arabidopsis*; in mouse, rat, cattle and fly a probe is above it.** Budding yeast has candidate labels but was not tested, because four fifths of its tiles lie within 1 kb of a gene start.

Each row is one species and each cell the AP on distal tiles. Three probes are compared with the detector. The **probe with Borzoi** was trained on the reference tables of the other species, whose enhancer label is an accessible region with an active histone mark. The two **lattice probes** were trained on the candidate labels of the lattice tiles of the other species, never the tested species, on the language model alone or joined with Borzoi.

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
- **In rat and cattle the probe with Borzoi leads.** This probe joins the same two encoders as the bundled `enhancer-generator-borzoi`. It is 0.10 above the detector in rat and 0.10 above it in cattle (+0.101, +0.030 to +0.164). In human it is level with the detector (0.53 against 0.52) and in mouse below it (0.46 against 0.53).
- **In mouse the lattice probe with Borzoi leads.** It is 0.24 above the detector in mouse, a species Borzoi was trained on, and it was trained on candidate labels, unlike the probe with Borzoi.
- **Over the seven leave-one-out species the detector and the lattice probe with Borzoi are level** (−0.019, −0.038 to +0.003, probe minus detector), and the detector is +0.122 (+0.104 to +0.137) above the lattice probe on the language model alone.
- **Reading the flanks lowered the detector in human and fly.** It reaches 0.52 and 0.71 there, against 0.65 and 0.85 for a detector that reads the tile alone. These are the two species whose candidates cover the largest share of distal tiles (23% and 53%). In the other six species the flanks raise it by 0.05 to 0.33.
- **Fine-tuning on tiles pays.** The same model fine-tuned on windows centred on elements is 0.12 below the detector on six leave-one-out species (detector minus that model: +0.121, +0.106 to +0.136).
- **Gene models add little.** Predicted genes add +0.020 (+0.003 to +0.039) on the leave-one-out species, with two species above the detector and two below, and they lower the AP in cattle (−0.041, −0.077 to −0.008). No combiner for distal elements is bundled.

No species absent from pre-training has candidate labels, so enhancer candidates were not tested in such a species.

## 6. What the top-ranked windows contain

**What does an AP of 0.3 for a distal element mean in practice? The ranking is strongly enriched, most top-ranked windows are still unlabelled, and the labelled elements it misses are mostly those seen in few tissues.**

The table reads the same detector scores in three other ways. **AUROC** is the chance that a labelled tile outscores an unlabelled one. The **top windows** are the N highest-scoring distal tiles, where N is the number of labelled distal tiles. With that many selected, precision equals recall. **Labelled** is the share of the top windows that hold the element. **Labelled by any reference** also counts tiles that another reference of the species labels as a start site, accessible chromatin or an enhancer candidate; it is not given for enhancer candidates in human and mouse, where tiles with another registry element are not scored.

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

- **The ranking separates labelled from unlabelled tiles well.** AUROC is 0.84 to 0.95 in 16 of the 21 rows. The exceptions are enhancer candidates in human and fly, where a quarter and a half of the tiles are candidates, and accessible chromatin in *Nematostella*, *Candida* and *Oikopleura*.
- **Rarity turns a good ranking into a modest AP.** In cattle 0.5% of distal tiles are accessible. A third of the top windows are, which is 62 times the random share. In rat the enrichment is 21-fold.
- **Most top windows are unlabelled, and some of those are elements of another kind.** Of the top windows for accessible chromatin in human, 32% are accessible and a further 25% are enhancer candidates or start sites. In zebrafish, 23% of the top windows for enhancer candidates are accessible without being candidates. An unlabelled window is not thereby shown to be an element.

The second table asks which candidates are found. Each cell is the share of enhancer candidates that lie among the top windows, for candidates recorded in the given number of EnhancerAtlas contexts (tissues, cell types or stages). The number of candidates is in brackets.

| Species | 2 contexts | 3 or 4 | 5 or more |
| --- | ---: | ---: | ---: |
| rat | 0.23 (1,775) | 0.43 (852) | 0.70 (288) |
| zebrafish | 0.31 (1,623) | 0.45 (923) | 0.56 (295) |
| fruit fly | 0.70 (2,097) | 0.67 (2,262) | 0.75 (2,073) |
| worm (*C. elegans*) | 0.60 (1,149) | 0.75 (986) | 0.90 (387) |
| *Arabidopsis* | 0.42 (175) | 0.66 (90) | – |
| cattle | 0.24 (295) | 0.31 (146) | 0.58 (26) |

A candidate recorded in more contexts is found more often in five of the six species. In fly, where half the tiles are candidates, it is not. **Interpretation:** a detector gives each window one score for all tissues. An element that is active in one tissue and silent elsewhere may carry little sequence signal that separates it from background. This was not tested by changing the labels.

**Start sites, read the same way.** The N highest-scoring tiles are taken, N being the number of tiles with a reference start site, and each cell is the share of them that hold one. Annotation alone and predicted genes alone rank tiles by their distance to the nearest annotated or predicted transcript start. Intervals are 95% intervals from resampling blocks ([`scripts/lattice/ltop.py`](../scripts/lattice/ltop.py)).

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

**Does the enhancer detector predict whether a sequence is an active enhancer? No. It was trained on candidates called from chromatin assays, and on sequences tested in reporter assays it ranks activity weakly.**

Two sets of reporter-tested sequences were scored ([protocol.md](protocol.md#reporter-tested-sequences)). The detectors and the probes trained on candidates were trained without labels from the species of the sequence. The probes trained on measured activity, in the last rows of the second table, were fitted to other fly sequences.

**VISTA.** Human and mouse elements tested in transgenic mouse embryos, active against inactive. Each cell is the area under the ROC curve, where 0.5 is random.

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

- **No detector trained on candidates predicts activity well.** On VISTA none exceeds 0.67. On DeepSTARR the enhancer detector correlates with activity at 0.07 to 0.08, below the CpG ratio. The DeepSTARR sequences have no flanks; a detector reading the tile alone reached 0.19 to 0.23.
- **Training on measured activity helps within fly.** The correlation rises several-fold. It stays below a network trained from scratch on the same data set: with 100,000 sequences the Pearson correlation for developmental activity is 0.47, against 0.68 reported for DeepSTARR ([de Almeida et al. 2022](https://doi.org/10.1038/s41588-022-01048-5)), which trained on all 201,148 training sequences and their reverse complements.
- **A model trained on fly activity does not carry to mammals.** On VISTA it separates active from inactive human sequences with an area under the ROC curve of 0.53 (0.51–0.55), and mouse sequences with 0.41 (0.37–0.44), below random.

`bridge finetune` trains classifiers only, so fine-tuning the language model on activity values was not tested.

## 8. What the evidence does not cover

1. **That predicted genes improve on the detector.** The mean gain is +0.012 on the leave-one-out species and not resolved on the independent test species. Predicted genes lowered the AP in cattle, *Candida* and budding yeast, and with AUGUSTUS gene models the combination is below the detector (section 3).
2. **Accessible chromatin away from genes in a new clade.** The detector was close to random in *Nematostella*, below G+C content in *Candida* and *Oikopleura*, and below the probe in *Dimorphilus*.
3. **Enhancer candidates where they are dense.** In human and fly the detector is lower with the flanks than without.
4. **Enhancer candidates in a species absent from pre-training.** None has labels.
5. **Enhancer activity** (section 7).
6. **A blind test of the flanks.** The flanks were adopted after the independent test species and the species absent from pre-training had been scored with detectors that read the tile alone.
7. **The training seed of the bundled detectors.** For detectors reading the tile alone the seed moved a score by about 0.01 ([checks.md](checks.md#1-training-seed)).
8. **Elements the references lack.** Every score is agreement with an assay. The cattle start sites come from liver only. The *Dimorphilus* annotation was refined with the same data as its reference, which favours its annotated starts. The *Oikopleura* and *Klebsormidium* start data have no replicates, and 51% of the *Oikopleura* start clusters lie within 500 bp of an annotated start (75% in *Dimorphilus*, 84% in *Klebsormidium*). The *Oikopleura* accessibility peaks were called for this test, and their signal is weak (1.7-fold enrichment at start sites).

The scripts and versions behind every number are listed in [protocol.md](protocol.md#scripts-versions-and-data-sources).
