# Results

Every number here was measured under [protocol.md](protocol.md); its
[§10](protocol.md#10-scripts-and-versions) lists the scripts and versions.
Terms (more in the [glossary](glossary.md)):

- **tile**: one of the non-overlapping 500 bp windows that cover a block;
- **lattice**: the tiles of the randomly placed 1 Mb blocks of one genome,
  with the genome's own share of positives;
- **average precision (AP)**: the mean, over the positive tiles, of the share
  of positives among the tiles scored at least as high. A random score has an
  AP equal to the share of positive tiles, shown beside each result;
- **interval**: 95% percentile interval from 1,000 resamples of the blocks;
- **detector**: one of the three fine-tuned detectors
  ([reference-detectors.md](reference-detectors.md));
- **held out**: the scored model was trained without any label of the species.

Fourteen species are tested, in three groups ([protocol.md §5](protocol.md#5-species)).
§3 to §6 cover the eight **leave-one-out species**: to test one, it is removed
from training and the models are retrained. The design of the tool was chosen
from these results, so they can be optimistic. §7 covers the three
**independent test species**, which took no part in the design or in any
training and are tested with the bundled models. §8 adds three species also
absent from the pre-training of the language model and the gene predictor.
[checks.md](checks.md) tests seven things these results rest on.

## 1. The lattices

| Species | Assembly | Blocks | Tiles | Start sites | Accessible | Accessible, distal | Enhancer candidates, distal |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | hg38 | 45 | 90,000 | 488 (0.5%) | 2,235 (2.8%) | 1,544 (2.0%) | 13,449 (22.8%) |
| mouse | mm10 | 45 | 88,224 | 332 (0.4%) | 1,051 (1.3%) | 710 (0.9%) | 3,534 (4.9%) |
| rat | rn6 | 45 | 85,570 | 154 (0.2%) | 1,477 (1.8%) | 1,209 (1.5%) | 2,915 (4.0%) |
| zebrafish | danRer11 | 45 | 89,281 | 337 (0.4%) | 7,846 (9.5%) | 6,921 (8.6%) | 2,841 (3.9%) |
| fly | dm6 | 20 | 39,979 | 2,170 (5.7%) | 2,103 (6.9%) | 902 (3.8%) | 6,432 (52.8%) |
| worm | ce11 | 20 | 40,000 | 1,402 (3.6%) | 1,428 (4.4%) | 312 (2.3%) | 2,522 (22.0%) |
| *Arabidopsis* | TAIR10 | 20 | 39,996 | 4,110 (11.4%) | 6,336 (20.9%) | 1,326 (11.0%) | 276 (3.0%) |
| budding yeast | sacCer3 | 16 | 24,134 | 4,698 (23.3%) | 1,938 (9.5%) | 57 (1.2%) | 328 (7.3%) |
| cattle † | ARS-UCD1.2 | 45 | 89,996 | 166 (0.2%) | 814 (1.0%) | 439 (0.5%) | 467 (0.6%) |
| *Nematostella* † | jaNemVect1.1 | 20 | 39,977 | 512 (1.3%) | 2,332 (6.3%) | 667 (2.2%) | none |
| *Candida* † | ASM18296v3 | 8 | 28,524 | 4,848 (24.2%) | 3,074 (24.3%) | 587 (16.8%) | none |

† marks the independent test species. Distal tiles are more than 1 kb from
every reference and annotated start site. Tiles are those with at most 10% N
(unknown bases). Each count is of positive tiles, and the percentage is their
share of the tiles scored for that target, which leaves out the tiles the
protocol sets aside. The blocks of budding yeast and of *Candida* are whole
chromosomes, and the annotation of budding yeast gives coding starts, not
transcript starts.

The shares cannot be compared between species. Human start sites are 0.5% of
tiles and yeast ones 23%, because the genomes differ 250-fold in size.
Enhancer candidates are 3% of scored tiles in *Arabidopsis* and 53% in fly,
because the label depends on how many contexts were studied (§2). AP is
therefore compared between methods within a species, never between species.

## 2. Labels

**Enhancer candidates.**

The candidate label comes from EnhancerAtlas 3.0, an atlas of enhancers
called per context (tissue, cell type or stage) from the agreement of
several assays. All 1,639 per-context files on its download page (26
species; the atlas counts 1,627 contexts) were downloaded. What the files contain, measured on the lattice:

| Species | Contexts | Kept | Dropped: not enriched in accessible tiles | Dropped: fewer than 30 tiles | Tiles in two or more kept contexts |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 822 | 747 | 32 | 68 | 51.8% |
| mouse | 574 | 523 | 20 | 44 | 37.0% |
| rat | 18 | 16 | 0 | 2 | 3.5% |
| zebrafish | 20 | 14 | 3 | 4 | 3.4% |
| fly | 50 | 34 | 16 | 0 | 17.9% |
| worm | 12 | 11 | 1 | 0 | 12.3% |
| *Arabidopsis* | 23 | 6 | 17 | 0 | 1.3% |
| budding yeast | 26 | 16 | 7 | 6 | 5.4% |

A context can fail both checks. What these files hold, and the four findings
that set the label rules, are in
[protocol.md §4](protocol.md#why-the-enhancer-rules-are-what-they-are).

Candidates and accessible chromatin overlap but are not the same label. In
zebrafish 68% of candidate tiles are accessible and 34% of accessible tiles are
candidates; in rat 29% and 64%; in human 12% and 98%, because the registry draws
on far more experiments than the accessible-chromatin reference does.

These labels are candidates. The atlas and the registry rest mainly on
chromatin and transcription assays, not on reporter tests. Tested activity enters
through the two reporter sets of [protocol.md §4](protocol.md#4-targets-and-labels).

**Independent test species.** The reference-start rule
([protocol.md §4](protocol.md#4-targets-and-labels)) gives 10,910 reference
starts in cattle, 8,127 in *Nematostella* and 5,176 in *Candida*. The cattle
starts come from liver only. Of the lattice tiles that hold an annotated
transcript start, 26% have a reference start within 250 bp in cattle and 33%
in *Nematostella*, against 54–83% in seven of the leave-one-out species (19%
in worm, §3). For cattle, seven of the eight atlas contexts passed the check
for enhancer candidates.

## 3. Baselines

AP on the lattice, with the share of positives a random score would reach.
**Annotated start** scores a tile by its closeness to the nearest transcript
start of the species' curated annotation (tier T1). The other three use the
sequence alone (tier T0): G+C content, the ratio of observed to expected CpG,
and a linear probe on 6-mer counts trained on the reference tables of the
other species.

Transcription starts:

| Species | Random | G+C | CpG | 6-mer probe | Annotated start |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 0.005 | 0.20 | 0.19 | 0.29 (0.24–0.34) | 0.50 (0.44–0.55) |
| mouse | 0.004 | 0.32 | 0.23 | 0.36 (0.28–0.44) | 0.54 (0.46–0.63) |
| rat | 0.002 | 0.19 | 0.11 | 0.22 (0.13–0.32) | 0.52 (0.42–0.58) |
| zebrafish | 0.004 | 0.01 | 0.02 | 0.01 (0.01–0.02) | 0.39 (0.33–0.45) |
| fly | 0.057 | 0.06 | 0.11 | 0.09 (0.07–0.11) | 0.81 (0.79–0.84) |
| worm | 0.036 | 0.05 | 0.04 | 0.06 (0.05–0.07) | 0.12 (0.10–0.13) |
| *Arabidopsis* | 0.114 | 0.12 | 0.21 | 0.17 (0.14–0.20) | 0.59 (0.52–0.65) |
| budding yeast | 0.233 | 0.23 | 0.28 | 0.30 (0.29–0.32) | 0.81 (0.80–0.82) |

What the baselines say:

- **A curated annotation is the bar for transcription starts.** It reaches
  0.39–0.81 in seven species. In mammals G+C content alone reaches 0.19–0.32
  at a random level of 0.002–0.005, which is the CpG-island signal. Outside
  mammals no sequence baseline exceeds 0.30, and none is more than 0.10
  above its random level.
- **Worm is the exception** (0.12), and the reason lies in the reference. Of the
  worm tiles that hold an annotated start, 14% hold a reference start site
  (52–81% in the other seven species): the worm reference lists 7,120 start
  sites, and the lattice alone has 6,293 tiles with an annotated start against
  1,402 with a reference one. An annotated start that the reference lacks counts
  as an error, so worm AP understates any method that finds such starts.
- **Distal accessible chromatin has no cheap baseline.** Gene position is at
  the random level by construction, and G+C content or 6-mers reach 0.03–0.18
  (G+C per species is in §4).

## 4. Detectors on held-out species

![Average precision of the detectors for accessible chromatin and enhancer candidates away from gene starts, per species](figures/accuracy-distal.svg)

Each detector here was trained with the scored species left out, on the tables
of [reference-detectors.md](reference-detectors.md#training-data). The two
probes are linear models on frozen encoders: the language model GENERator-v2
alone, and joined with the track model Borzoi. Borzoi was trained on human and
mouse assays, so its columns are not a test for those two species (§8).

Transcription starts:

| Species | Random | G+C | Probe, frozen language model | Probe, language and track model | Detector |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 0.005 | 0.20 | 0.54 | 0.56 | 0.56 (0.51–0.61) |
| mouse | 0.004 | 0.32 | 0.53 | 0.55 | 0.56 (0.50–0.62) |
| rat | 0.002 | 0.19 | 0.46 | 0.50 | 0.57 (0.45–0.64) |
| zebrafish | 0.004 | 0.01 | 0.26 | 0.18 | 0.27 (0.22–0.34) |
| fly | 0.057 | 0.06 | 0.37 | 0.35 | 0.49 (0.45–0.53) |
| worm | 0.036 | 0.05 | 0.16 | 0.18 | 0.18 (0.16–0.20) |
| *Arabidopsis* | 0.114 | 0.12 | 0.72 | 0.72 | 0.72 (0.69–0.75) |
| budding yeast | 0.233 | 0.23 | 0.61 | 0.66 | 0.85 (0.83–0.86) |
| **mean** |  | **0.15** | **0.46** | **0.46** | **0.52** |

Accessible chromatin on distal tiles:

| Species | Random | G+C | Probe, frozen language model | Probe, language and track model | Detector |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 0.020 | 0.06 | 0.14 | 0.58 | 0.24 (0.20–0.29) |
| mouse | 0.009 | 0.06 | 0.10 | 0.61 | 0.31 (0.26–0.35) |
| rat | 0.015 | 0.07 | 0.13 | 0.38 | 0.22 (0.19–0.24) |
| zebrafish | 0.086 | 0.18 | 0.21 | 0.19 | 0.29 (0.22–0.38) |
| fly | 0.038 | 0.07 | 0.14 | 0.15 | 0.31 (0.25–0.37) |
| worm | 0.023 | 0.09 | 0.33 | 0.27 | 0.32 (0.26–0.38) |
| *Arabidopsis* | 0.110 | 0.10 | 0.36 | 0.32 | 0.70 (0.66–0.74) |
| budding yeast | 0.012 | 0.03 | 0.35 | 0.19 | 0.32 (0.22–0.42) |
| **mean** |  | **0.08** | **0.22** | **0.33** | **0.34** |

Enhancer candidates on distal tiles. The first probe was trained on the
reference tables of the other species, whose enhancer label is an accessible
region with an active histone mark
([reference-detectors.md](reference-detectors.md#the-probe-detectors)); the
other two on candidate labels of the lattices of the other species:

| Species | Random | G+C | Probe on reference tables, language and track model | Probe on candidates, language model | Probe on candidates, language and track model | Detector |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.228 | 0.46 | 0.53 | 0.53 | 0.56 | 0.65 (0.57–0.71) |
| mouse | 0.049 | 0.18 | 0.46 | 0.39 | 0.76 | 0.47 (0.40–0.53) |
| rat | 0.040 | 0.10 | 0.41 | 0.18 | 0.40 | 0.21 (0.17–0.24) |
| zebrafish | 0.039 | 0.10 | 0.22 | 0.21 | 0.22 | 0.20 (0.15–0.25) |
| fly | 0.528 | 0.44 | 0.69 | 0.76 | 0.77 | 0.85 (0.83–0.87) |
| worm | 0.220 | 0.23 | 0.37 | 0.51 | 0.50 | 0.59 (0.54–0.65) |
| *Arabidopsis* | 0.030 | 0.02 | 0.12 | 0.24 | 0.34 | 0.20 (0.15–0.27) |

Differences of the detector from the alternatives, as means over species;
"above" and "below zero" count species whose own interval lies on that side:

| Target | Comparison | Mean difference | Above zero | Below zero |
| --- | --- | ---: | ---: | ---: |
| starts | detector, minus the same model fine-tuned on centred windows | +0.088 (+0.078 to +0.097) | 8 of 8 | 0 of 8 |
| starts | detector, minus probe on the frozen language model | +0.069 (+0.059 to +0.078) | 5 of 8 | 0 of 8 |
| starts | detector, minus probe on language and track model | +0.062 (+0.051 to +0.073) | 4 of 8 | 0 of 8 |
| accessible, distal | detector, minus the same model fine-tuned on centred windows | +0.084 (+0.071 to +0.095) | 6 of 8 | 0 of 8 |
| accessible, distal | detector, minus probe on the frozen language model | +0.120 (+0.100 to +0.137) | 6 of 8 | 0 of 8 |
| accessible, distal | detector, minus probe on language and track model | +0.005 (−0.017 to +0.022) | 4 of 8 | 3 of 8 |
| enhancer candidates | detector, minus the same model fine-tuned on centred windows | +0.091 (+0.080 to +0.102) | 5 of 6 | 0 of 6 |
| enhancer candidates | detector, minus probe on candidates, language model | +0.049 (+0.037 to +0.060) | 5 of 7 | 0 of 7 |
| enhancer candidates | probe on candidates, language and track model, minus detector | +0.054 (+0.036 to +0.073) | 3 of 7 | 3 of 7 |

- **Fine-tuning on tiles of more species pays for every target.** The same
  model fine-tuned on up to 500 windows per species, each centred on an
  element, is 0.08–0.09 lower. The tables differ in three ways at once: tiles
  in place of centred windows, six times as many examples, and more species.
  Their shares in the gain were not separated.
- **For start sites the detector is the best sequence model** in the mean
  and is never resolved below a probe.
- **For distal accessible chromatin the answer depends on the clade.**
  Outside mammals the detector is 0.05–0.38 above the probe with the track
  model; against the probe on the language model alone it leads in zebrafish,
  fly and *Arabidopsis* and is level in worm and budding yeast. In the three
  mammals the probe with the track model leads by 0.16–0.33, in rat as well,
  whose data Borzoi never saw.
- **Enhancer candidates follow the same split.** With the track model, the
  probe on reference tables is 0.20 above the detector in rat, and the probe
  on candidates 0.19 above in rat and 0.29 in mouse. In fly and worm the
  detector leads every probe; in *Arabidopsis* the probe on candidates with
  the track model leads by 0.14.
- ***Arabidopsis* reaches 0.70** with a crucifer (*Eutrema*) and three other
  dicots among the training species, though not *Arabidopsis* itself. The
  model fine-tuned without those four species reached 0.39.
- **Combining the three detectors with each other does not help.** Trees
  over their scores and sequence descriptors are below the single detector
  for starts (−0.020) and distal accessible chromatin (−0.053), and level for
  enhancer candidates (−0.007, interval −0.016 to +0.001).

## 5. Combining evidence

![Average precision for transcription start sites per species: the detector alone and joined with gene models](figures/accuracy-start-sites.svg)

Gene models are the second kind of evidence
([methodology.md §7](methodology.md#7-gene-models-and-the-combiner-bridge-combine)).
**Predicted gene start** scores a tile by its closeness to the nearest 5′ end
of a gene predicted by Helixer from the same sequence. **Detectors and
predicted genes** is the combiner `tss-genes`, and **detectors and
annotation** the combiner `tss-annotation`; each was trained on the tiles of
the other seven species. The detector scores of those training tiles come
from detectors that were trained without the tile's own species but, for
most, with the scored species. The species of §7 are free of this path.

| Species | Random | Detector | Predicted gene start | Detectors and predicted genes | Annotated start | Detectors and annotation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.005 | 0.56 (0.51–0.61) | 0.46 | 0.63 (0.58–0.67) | 0.50 | 0.69 (0.64–0.74) |
| mouse | 0.004 | 0.56 (0.50–0.62) | 0.30 | 0.59 (0.53–0.65) | 0.54 | 0.75 (0.68–0.81) |
| rat | 0.002 | 0.57 (0.45–0.64) | 0.31 | 0.57 (0.47–0.64) | 0.52 | 0.68 (0.59–0.75) |
| zebrafish | 0.004 | 0.27 (0.22–0.34) | 0.17 | 0.40 (0.34–0.46) | 0.39 | 0.50 (0.43–0.58) |
| fly | 0.057 | 0.49 (0.45–0.53) | 0.70 | 0.80 (0.77–0.82) | 0.81 | 0.85 (0.83–0.87) |
| worm | 0.036 | 0.18 (0.16–0.20) | 0.13 | 0.28 (0.25–0.31) | 0.12 | 0.25 (0.23–0.28) |
| *Arabidopsis* | 0.114 | 0.72 (0.69–0.75) | 0.75 | 0.85 (0.83–0.87) | 0.59 | 0.83 (0.80–0.85) |
| budding yeast | 0.233 | 0.85 (0.83–0.86) | 0.77 | 0.84 (0.82–0.85) | 0.81 | 0.88 (0.87–0.90) |
| **mean** |  | **0.52** | **0.45** | **0.62** | **0.54** | **0.68** |

| Comparison | Mean difference | Above zero | Below zero | Per species |
| --- | ---: | ---: | ---: | --- |
| detectors and predicted genes, minus detector | +0.095 (+0.085 to +0.106) | 6 of 8 | 1 of 8 | human +0.07, mouse +0.03, rat +0.01, zebrafish +0.12, fly +0.31, worm +0.10, *Arabidopsis* +0.13, budding yeast −0.01 |
| detectors and predicted genes, minus predicted gene start | +0.171 (+0.159 to +0.185) | 8 of 8 | 0 of 8 | human +0.17, mouse +0.29, rat +0.26, zebrafish +0.23, fly +0.10, worm +0.15, *Arabidopsis* +0.10, budding yeast +0.06 |
| detectors and predicted genes, minus gene models alone | +0.056 (+0.046 to +0.066) | 8 of 8 | 0 of 8 | human +0.03, mouse +0.08, rat +0.07, zebrafish +0.10, fly +0.01, worm +0.06, *Arabidopsis* +0.03, budding yeast +0.07 |
| detectors and annotation, minus detector | +0.155 (+0.142 to +0.170) | 8 of 8 | 0 of 8 | human +0.13, mouse +0.19, rat +0.11, zebrafish +0.23, fly +0.36, worm +0.08, *Arabidopsis* +0.11, budding yeast +0.04 |
| detectors and annotation, minus annotated start | +0.144 (+0.131 to +0.158) | 8 of 8 | 0 of 8 | human +0.19, mouse +0.21, rat +0.16, zebrafish +0.11, fly +0.04, worm +0.13, *Arabidopsis* +0.24, budding yeast +0.07 |
| detectors and annotation, minus annotation alone | +0.098 (+0.084 to +0.112) | 8 of 8 | 0 of 8 | human +0.07, mouse +0.09, rat +0.08, zebrafish +0.04, fly +0.03, worm +0.11, *Arabidopsis* +0.25, budding yeast +0.13 |

- **Detectors and gene models together beat either alone.** The gain over
  the detector is +0.095 in the mean and is resolved in six species; budding
  yeast is 0.01 lower. Over the predicted gene start it is +0.171, and over
  trees on the gene models alone +0.056, in all eight species.
- **Why gene models alone fall short.** A predicted 5′ end lies in the tile
  of the reference start for 41–83% of the reference starts, by species.
- **With an annotation the combination improves on the annotation itself**,
  by +0.144 over the annotated start in the mean, in all eight species.
- **Frozen probes and the track model add little to it.** Trees that also
  see the two probes of §4 gain 0.008 (0.003–0.013), so the bundled combiners
  leave them out.
- **Seeds.** Across five training seeds of the combiner, AP in one species
  varies by at most 0.04 (rat, 0.56–0.60).
- **Other targets.** Gene models lower AP for distal accessible chromatin
  (−0.063 against the detector). For enhancer candidates they add +0.045
  (+0.030 to +0.062), in five species of seven. Neither combination is
  bundled; §7 shows why for enhancers.

## 6. Reporter-tested sequences

Candidate labels come mainly from chromatin assays. These two sets measure
activity, and include sequences that showed none in the assay
([protocol.md §4](protocol.md#4-targets-and-labels)). Every detector was
trained without labels from the species of the sequence.

VISTA, active against inactive elements, area under the ROC curve (0.5 is
random):

| Score | Human elements | Mouse elements |
| --- | ---: | ---: |
| element length | 0.57 | 0.41 |
| G+C | 0.58 | 0.52 |
| enhancer detector | 0.63 (0.61–0.65) | 0.63 (0.60–0.66) |
| probe on candidates, language model | 0.65 (0.63–0.67) | 0.67 (0.64–0.70) |
| the same, no mammal in training | 0.62 (0.60–0.64) | 0.62 (0.59–0.65) |

DeepSTARR, rank correlation of the score with activity measured in fly
cells (0 is random):

| Score | Developmental promoter | Housekeeping promoter |
| --- | ---: | ---: |
| CpG observed/expected | 0.17 (0.16–0.18) | 0.22 (0.20–0.23) |
| enhancer detector | 0.23 (0.22–0.25) | 0.19 (0.18–0.21) |
| probe on candidates, language model | 0.22 (0.21–0.23) | 0.18 (0.17–0.20) |

- **Enhancer activity is predicted weakly by every detector.** On VISTA none
  exceeds 0.67. In fly the enhancer detector correlates with activity at
  0.19–0.23, and a single number, the CpG ratio, reaches 0.17–0.22.
- By the rule of the protocol, what the enhancer detector has learned is the
  assay consensus. It is not shown to predict enhancer activity.

## 7. Independent test species

Cattle, the sea anemone *Nematostella vectensis* and the yeast *Candida
albicans* took no part in the design of the tool and are absent from the
training of every detector and combiner. The models tested here are the
bundled ones.

Transcription starts:

| Species | Random | G+C | Probe, frozen language model | Probe, language and track model | Detector | Predicted gene start | Detectors and predicted genes | Annotated start | Detectors and annotation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cattle | 0.002 | 0.09 | 0.47 | 0.63 | 0.57 (0.52–0.64) | 0.30 | 0.47 (0.41–0.55) | 0.22 | 0.53 (0.47–0.61) |
| *Nematostella* | 0.013 | 0.01 | 0.26 | 0.30 | 0.29 (0.25–0.34) | 0.21 | 0.48 (0.43–0.53) | 0.30 | 0.61 (0.57–0.65) |
| *Candida* | 0.242 | 0.21 | 0.66 | 0.65 | 0.82 (0.80–0.84) | 0.78 | 0.88 (0.86–0.89) | 0.81 | 0.88 (0.86–0.89) |
| **mean** | | **0.10** | **0.46** | **0.52** | **0.56** | **0.43** | **0.61** | **0.44** | **0.67** |

Accessible chromatin on distal tiles:

| Species | Random | G+C | Probe, frozen language model | Probe, language and track model | Detector | Detectors and predicted genes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| cattle | 0.005 | 0.06 | 0.11 | 0.30 | 0.24 (0.18–0.32) | 0.22 (0.16–0.27) |
| *Nematostella* | 0.022 | 0.02 | 0.03 | 0.03 | 0.03 (0.02–0.04) | 0.04 (0.03–0.06) |
| *Candida* | 0.168 | 0.59 | 0.38 | 0.46 | 0.44 (0.37–0.52) | 0.49 (0.44–0.56) |
| **mean** | | **0.22** | **0.17** | **0.26** | **0.23** | **0.25** |

Differences for transcription starts:

| Comparison | Mean difference | Above zero | Below zero | Per species |
| --- | ---: | ---: | ---: | --- |
| detector, minus probe on the frozen language model | +0.097 (+0.075 to +0.121) | 3 of 3 | 0 of 3 | cattle +0.10, *Nematostella* +0.03, *Candida* +0.16 |
| detector, minus probe on language and track model | +0.037 (+0.007 to +0.066) | 1 of 3 | 0 of 3 | cattle −0.06, *Nematostella* −0.01, *Candida* +0.18 |
| detectors and predicted genes, minus detector | +0.049 (+0.023 to +0.075) | 2 of 3 | 1 of 3 | cattle −0.10, *Nematostella* +0.19, *Candida* +0.05 |
| detectors and predicted genes, minus predicted gene start | +0.179 (+0.155 to +0.209) | 3 of 3 | 0 of 3 | cattle +0.17, *Nematostella* +0.27, *Candida* +0.10 |
| detectors and predicted genes, minus gene models alone | +0.053 (+0.033 to +0.069) | 2 of 3 | 0 of 3 | cattle +0.03, *Nematostella* +0.13, *Candida* +0.00 |
| detectors and annotation, minus detector | +0.110 (+0.082 to +0.139) | 2 of 3 | 0 of 3 | cattle −0.04, *Nematostella* +0.31, *Candida* +0.05 |
| detectors and annotation, minus annotated start | +0.226 (+0.205 to +0.257) | 3 of 3 | 0 of 3 | cattle +0.31, *Nematostella* +0.30, *Candida* +0.07 |
| detectors and annotation, minus annotation alone | +0.133 (+0.111 to +0.155) | 3 of 3 | 0 of 3 | cattle +0.09, *Nematostella* +0.25, *Candida* +0.05 |
| adding frozen probes and the track model to detectors and predicted genes | +0.035 (+0.026 to +0.043) | 3 of 3 | 0 of 3 | cattle +0.07, *Nematostella* +0.03, *Candida* +0.00 |

**Does combining help?** ([protocol.md §9](protocol.md#9-when-a-combination-counts))
The best single input on the leave-one-out species is the promoter detector. Detectors with predicted genes exceed it by +0.049 (+0.023 to
+0.075) in the mean, so the answer is yes on average. Counting every measured
start, including those short of the reference rule, the difference is +0.049
(+0.029 to +0.069). With an annotation the best single input is the annotated
start, which the combination exceeds by +0.226 (+0.205 to +0.257); over the
detector its gain is +0.110 (+0.082 to +0.139).

**The gain is not uniform.** It is +0.19 in *Nematostella* and +0.05 in
*Candida*. In cattle the combination is 0.10 below the detector alone (−0.16
to −0.04), and with an annotation 0.04 below (−0.12 to +0.04, unresolved).
Against the gene-based alternatives the combination leads in all three
species: by +0.17 to +0.27 over the predicted gene start with predicted
genes, and by +0.07 to +0.31 over the annotated start with an annotation.

**Cattle.** The cattle reference comes from liver alone, so a gene start
that is real but silent in liver counts as an error, which penalises
evidence from gene models. Scored against start clusters of six tissues the
loss disappears (+0.012, +0.002 to +0.024) without turning into a real gain
([checks.md §2](checks.md#2-the-cattle-reference)).

**Inputs left out.** Adding the frozen probes and the track model to the
combiner gains +0.035 (+0.026 to +0.043) on these three species, most of it
in cattle (+0.07), against +0.008 on the leave-one-out species. The bundled
combiners do not use them.

**Accessible chromatin failed in two of three species.**

- In *Nematostella* the detector is at the random level on distal tiles
  (0.03 against 0.022), as is every other sequence model. On all tiles it
  reaches 0.08 against a random 0.063, where closeness to a predicted gene
  start reaches 0.31.
- In *Candida* the detector reaches 0.44 and G+C content alone 0.59.
- In cattle the detector reaches 0.24 against a random 0.005, and the probe
  with the track model 0.30.

Over the three species the detector is 0.026 below the probe with the track
model (−0.051 to −0.000) and not resolved from G+C content (+0.013, −0.024
to +0.046).

**Enhancer candidates.** Only cattle has candidate labels among these
species. The detector reaches 0.16 (0.11–0.21) against a random 0.006, and
the probe on reference tables with the track model 0.32 (difference +0.161,
+0.089 to +0.220). The probe on candidates with the track model reaches
0.28, a difference of +0.126 (+0.059 to +0.184). Adding predicted genes to
the detectors does not help (−0.030, −0.062 to +0.009).

## 8. What the models had seen of the test species

What each model had already learned about the species it is scored on.

| Model | Labels or annotations it was trained on | Test species that were new to it |
| --- | --- | --- |
| GENERator-v2, pre-trained | no regulatory labels; gene regions of annotated eukaryotic genomes, among them the eleven test genomes of §4–§7 (read from its published corpus) | *Dimorphilus*, *Oikopleura*, and the nuclear genome of *Klebsormidium* |
| detectors, tested on a leave-one-out species | tile tables of the other species | all eight |
| bundled detectors | tile tables of all training species | the three independent test species |
| Borzoi, frozen | human and mouse assay tracks | all but human and mouse |
| probes on frozen models | reference tables or lattice tiles of the other species | as the model under them |
| Helixer | annotations of its training species, among them fly, worm, *Arabidopsis* and budding yeast; the other seven test species of §4–§7 served to select the released model | *Dimorphilus*, *Oikopleura* and *Klebsormidium* |
| combiners, tested on a leave-one-out species | lattice tiles of the other seven | as their inputs |
| bundled combiners | lattice tiles of the eight leave-one-out species | as their inputs |

The detectors were trained on relatives of test species: pig for cattle,
*Eutrema* for *Arabidopsis*, and budding yeast with four yeasts of its
subphylum for *Candida*. *Nematostella* has no relative closer than another
animal phylum.

**Three species absent from pre-training.** The annelid *Dimorphilus
gyrociliatus*, the tunicate *Oikopleura dioica* and the alga *Klebsormidium
nitens* were in no training set of BRIDGE-LM and are on neither of Helixer's
lists (`docs/model_overview.md` in its repository). The GENERator-v2 corpus
has no entry for the first two genera; for *Klebsormidium* it holds plastid
genomes and no nuclear sequence. The bundled detectors and combiners were
applied to all sequences of at least 100 kb (137,460, 95,316 and 128,017
scored tiles), with genes predicted by Helixer's invertebrate model, and its
land-plant model for the alga.

| Transcription starts | Random | Probe, frozen language model | Detector | Predicted gene start | Detectors and predicted genes | Annotated start | Detectors and annotation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *Dimorphilus* | 0.057 | 0.45 | 0.52 (0.50–0.55) | 0.38 | 0.63 (0.60–0.65) | 0.57 | 0.76 (0.74–0.78) |
| *Oikopleura* | 0.068 | 0.25 | 0.28 (0.26–0.30) | 0.19 | 0.39 (0.37–0.41) | 0.37 | 0.54 (0.51–0.56) |
| *Klebsormidium* | 0.023 | 0.06 | 0.07 (0.06–0.07) | 0.15 | 0.25 (0.24–0.27) | 0.32 | 0.32 (0.30–0.34) |

Predicted genes add +0.103 (+0.095 to +0.111), +0.111 (+0.097 to +0.125) and
+0.186 (+0.173 to +0.199) to the detector, and the combination exceeds trees
on the predicted genes alone by +0.038, +0.054 and +0.022. In *Klebsormidium*
the detector alone is close to the random level, and the gene models carry
the result ([checks.md §7](checks.md#7-a-species-far-from-every-training-species)).

Accessible chromatin on distal tiles, measured in two of the three: in
*Dimorphilus* the detector reaches 0.06 (0.04–0.09) against 0.005 at random,
below the frozen probe (0.11; −0.049, −0.076 to −0.016); in *Oikopleura*
0.21 (0.18–0.24) against 0.091, above the frozen probe (+0.030, +0.021 to
+0.038) and below G+C content alone (0.28; −0.061, −0.095 to −0.029).

Limits of these labels. The *Dimorphilus* annotation was refined with the
same CAGE data, which favours its annotated starts. The *Oikopleura* and
*Klebsormidium* CAGE data have no replicates, and the former left out
trans-spliced transcripts; 51% of the *Oikopleura* start clusters used lie
within 500 bp of an annotated start (75% in *Dimorphilus*, 84% in
*Klebsormidium*). The *Oikopleura* accessibility peaks were called for this
test, and their signal is weak (1.7-fold enrichment at start sites).

**Borzoi on regions it did not train on.** On human and mouse tiles inside
the part of the genome Borzoi held out of training, the probe with Borzoi
keeps its advantage for accessible chromatin
([checks.md §4](checks.md#4-borzoi-on-mouse-sequence-it-was-not-trained-on)).

## 9. What is established and what is not

Established in both groups of species:

1. The promoter detector locates transcription starts in species it was not
   trained on: AP 0.18–0.85 on the leave-one-out species and 0.29–0.82 on the
   independent ones, against random levels of 0.002–0.24.
2. Detectors with predicted genes locate starts better than the distance to
   a predicted gene start in all fourteen species. With an annotation they
   beat the distance to an annotated start in thirteen; in *Klebsormidium*
   the two are equal.
3. Detectors with predicted genes beat the detector alone in the mean over
   species, by +0.095 on the leave-one-out species and +0.049 on the
   independent ones, and by +0.10, +0.11 and +0.19 in the three species
   absent from the pre-training of the language model and the gene predictor.
4. The seed of training moves a detector's score by about 0.01
   ([checks.md §1](checks.md#1-training-seed)).

Not established:

1. That the combination helps in any one genome, or with any gene predictor.
   It lost to the detector in cattle and, by 0.01, in budding yeast, and with
   AUGUSTUS gene models that lack untranslated regions the mean gain vanished
   ([checks.md §3](checks.md#3-gene-models-from-another-predictor)).
2. That the detector works in a lineage far from its training species. In
   *Klebsormidium* it was close to the random level.
3. Accessible chromatin in a new clade. The detector was at the random level
   in *Nematostella*, below G+C content in *Candida* and *Oikopleura*, and
   below a frozen probe in *Dimorphilus*.
4. Enhancer activity. The enhancer detector ranks assay-derived candidates
   above random and predicts reporter activity weakly (§6); a probe trained
   on measured activity does better within fly and does not carry to mammals
   ([checks.md §6](checks.md#6-predicting-enhancer-activity)).
5. Enhancer candidates in a species absent from pre-training: none has labels.
