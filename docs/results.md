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
of [reference-detectors.md](reference-detectors.md#training-data). A detector
reads each tile together with 500 bp of the genome on either side. The two
probes are linear models on frozen encoders: the language model GENERator-v2
alone, and joined with the track model Borzoi. Borzoi was trained on human and
mouse assays, so its columns are not a test for those two species (§8).

Transcription starts:

| Species | Random | G+C | Probe, frozen language model | Probe, language and track model | Detector |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 0.005 | 0.20 | 0.54 | 0.56 | 0.64 (0.59–0.68) |
| mouse | 0.004 | 0.32 | 0.53 | 0.55 | 0.66 (0.60–0.71) |
| rat | 0.002 | 0.19 | 0.46 | 0.50 | 0.65 (0.55–0.71) |
| zebrafish | 0.004 | 0.01 | 0.26 | 0.18 | 0.45 (0.40–0.52) |
| fly | 0.057 | 0.06 | 0.37 | 0.35 | 0.76 (0.72–0.78) |
| worm | 0.036 | 0.05 | 0.16 | 0.18 | 0.30 (0.27–0.33) |
| *Arabidopsis* | 0.114 | 0.12 | 0.72 | 0.72 | 0.90 (0.88–0.91) |
| budding yeast | 0.233 | 0.23 | 0.61 | 0.66 | 0.92 (0.91–0.93) |
| **mean** |  | **0.15** | **0.46** | **0.46** | **0.66** |

Accessible chromatin on distal tiles:

| Species | Random | G+C | Probe, frozen language model | Probe, language and track model | Detector |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 0.020 | 0.06 | 0.14 | 0.58 | 0.28 (0.23–0.32) |
| mouse | 0.009 | 0.06 | 0.10 | 0.61 | 0.37 (0.32–0.41) |
| rat | 0.015 | 0.07 | 0.13 | 0.38 | 0.28 (0.25–0.31) |
| zebrafish | 0.086 | 0.18 | 0.21 | 0.19 | 0.47 (0.36–0.59) |
| fly | 0.038 | 0.07 | 0.14 | 0.15 | 0.39 (0.32–0.46) |
| worm | 0.023 | 0.09 | 0.33 | 0.27 | 0.37 (0.29–0.44) |
| *Arabidopsis* | 0.110 | 0.10 | 0.36 | 0.32 | 0.78 (0.74–0.81) |
| budding yeast | 0.012 | 0.03 | 0.35 | 0.19 | 0.28 (0.18–0.40) |
| **mean** |  | **0.08** | **0.22** | **0.33** | **0.40** |

Enhancer candidates on distal tiles. The first probe was trained on the
reference tables of the other species, whose enhancer label is an accessible
region with an active histone mark
([reference-detectors.md](reference-detectors.md#the-probe-detectors)); the
other two on candidate labels of the lattices of the other species:

| Species | Random | G+C | Probe on reference tables, language and track model | Probe on candidates, language model | Probe on candidates, language and track model | Detector |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.228 | 0.46 | 0.53 | 0.53 | 0.56 | 0.52 (0.44–0.61) |
| mouse | 0.049 | 0.18 | 0.46 | 0.39 | 0.76 | 0.53 (0.47–0.58) |
| rat | 0.040 | 0.10 | 0.41 | 0.18 | 0.40 | 0.30 (0.26–0.35) |
| zebrafish | 0.039 | 0.10 | 0.22 | 0.21 | 0.22 | 0.32 (0.25–0.39) |
| fly | 0.528 | 0.44 | 0.69 | 0.76 | 0.77 | 0.71 (0.67–0.76) |
| worm | 0.220 | 0.23 | 0.37 | 0.51 | 0.50 | 0.76 (0.69–0.82) |
| *Arabidopsis* | 0.030 | 0.02 | 0.12 | 0.24 | 0.34 | 0.53 (0.42–0.63) |

Differences of the detector from the alternatives, as means over species;
"above" and "below zero" count species whose own interval lies on that side:

| Target | Comparison | Mean difference | Above zero | Below zero |
| --- | --- | ---: | ---: | ---: |
| starts | detector, minus the same model fine-tuned on centred windows | +0.222 (+0.207 to +0.236) | 8 of 8 | 0 of 8 |
| starts | detector, minus probe on the frozen language model | +0.203 (+0.190 to +0.216) | 8 of 8 | 0 of 8 |
| starts | detector, minus probe on language and track model | +0.195 (+0.184 to +0.207) | 8 of 8 | 0 of 8 |
| accessible, distal | detector, minus the same model fine-tuned on centred windows | +0.145 (+0.127 to +0.163) | 7 of 8 | 0 of 8 |
| accessible, distal | detector, minus probe on the frozen language model | +0.181 (+0.156 to +0.206) | 6 of 8 | 0 of 8 |
| accessible, distal | detector, minus probe on language and track model | +0.067 (+0.039 to +0.089) | 4 of 8 | 3 of 8 |
| enhancer candidates | detector, minus the same model fine-tuned on centred windows | +0.121 (+0.106 to +0.136) | 4 of 6 | 1 of 6 |
| enhancer candidates | detector, minus probe on candidates, language model | +0.122 (+0.104 to +0.137) | 5 of 7 | 1 of 7 |
| enhancer candidates | probe on candidates, language and track model, minus detector | −0.019 (−0.038 to +0.003) | 3 of 7 | 3 of 7 |

- **Fine-tuning on tiles of more species pays for every target.** The same
  model fine-tuned on up to 500 windows per species, each centred on an
  element, is 0.12–0.22 lower. The tables differ in four ways at once: tiles
  in place of centred windows, six times as many examples, more species, and
  the flanks. Only the share of the flanks was separated.
- **Reading the flanks raises the detector in every species for starts.** The
  same detector trained and scored on the tile alone reaches 0.52 in the mean
  against 0.66 (+0.134, +0.124 to +0.145), and 0.34 against 0.40 for distal
  accessible chromatin (+0.062, +0.047 to +0.077)
  ([design-evidence.md §3](design-evidence.md#3-fine-tuning-against-a-frozen-probe)).
- **For start sites the detector is the best sequence model**, above both
  probes in all eight species.
- **For distal accessible chromatin the answer depends on the clade.**
  Outside mammals the detector is 0.09–0.46 above the probe with the track
  model; against the probe on the language model alone it leads in six
  species and is level in worm and budding yeast. In the three mammals the
  probe with the track model leads by 0.10–0.30, in rat as well, whose data
  Borzoi never saw.
- **For enhancer candidates the detector leads outside mammals.** In
  zebrafish, worm and *Arabidopsis* it is 0.10–0.25 above the best probe. In
  mouse and rat a probe with the track model leads, by 0.24 and 0.11.
- **The flanks lower the enhancer detector in human and fly.** There it
  reaches 0.52 and 0.71, against 0.65 and 0.85 for the detector that reads
  the tile alone, and is level with the probes. These are the two species
  whose candidates cover the largest share of distal tiles (23% and 53%). In
  the other five species with labels the flanks raise it by 0.05–0.33.
- **Combining the three detectors with each other does not help**: −0.018
  for starts, −0.036 for distal accessible chromatin, −0.003 for enhancers.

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
| human | 0.005 | 0.64 (0.59–0.68) | 0.46 | 0.67 (0.63–0.71) | 0.50 | 0.72 (0.68–0.77) |
| mouse | 0.004 | 0.66 (0.60–0.71) | 0.30 | 0.65 (0.60–0.71) | 0.54 | 0.79 (0.74–0.83) |
| rat | 0.002 | 0.65 (0.55–0.71) | 0.31 | 0.65 (0.54–0.72) | 0.52 | 0.73 (0.64–0.80) |
| zebrafish | 0.004 | 0.45 (0.40–0.52) | 0.17 | 0.45 (0.38–0.51) | 0.39 | 0.52 (0.45–0.59) |
| fly | 0.057 | 0.76 (0.72–0.78) | 0.70 | 0.83 (0.81–0.85) | 0.81 | 0.88 (0.86–0.90) |
| worm | 0.036 | 0.30 (0.27–0.33) | 0.13 | 0.32 (0.29–0.35) | 0.12 | 0.32 (0.29–0.34) |
| *Arabidopsis* | 0.114 | 0.90 (0.88–0.91) | 0.75 | 0.90 (0.88–0.91) | 0.59 | 0.89 (0.88–0.91) |
| budding yeast | 0.233 | 0.92 (0.91–0.93) | 0.77 | 0.90 (0.89–0.90) | 0.81 | 0.92 (0.91–0.93) |
| **mean** |  | **0.66** | **0.45** | **0.67** | **0.54** | **0.72** |

| Comparison | Mean difference | Above zero | Below zero | Per species |
| --- | ---: | ---: | ---: | --- |
| detectors and predicted genes, minus detector | +0.012 (+0.004 to +0.019) | 3 of 8 | 1 of 8 | human +0.03, mouse −0.01, rat +0.01, zebrafish −0.00, fly +0.07, worm +0.02, *Arabidopsis* −0.00, budding yeast −0.03 |
| detectors and predicted genes, minus predicted gene start | +0.222 (+0.208 to +0.235) | 8 of 8 | 0 of 8 | human +0.21, mouse +0.35, rat +0.34, zebrafish +0.28, fly +0.13, worm +0.19, *Arabidopsis* +0.15, budding yeast +0.12 |
| detectors and predicted genes, minus gene models alone | +0.107 (+0.094 to +0.119) | 8 of 8 | 0 of 8 | human +0.07, mouse +0.14, rat +0.15, zebrafish +0.15, fly +0.04, worm +0.10, *Arabidopsis* +0.07, budding yeast +0.13 |
| detectors and annotation, minus detector | +0.064 (+0.054 to +0.075) | 6 of 8 | 0 of 8 | human +0.09, mouse +0.13, rat +0.09, zebrafish +0.07, fly +0.13, worm +0.02, *Arabidopsis* −0.00, budding yeast −0.00 |
| detectors and annotation, minus annotated start | +0.187 (+0.173 to +0.202) | 8 of 8 | 0 of 8 | human +0.22, mouse +0.24, rat +0.22, zebrafish +0.13, fly +0.07, worm +0.20, *Arabidopsis* +0.30, budding yeast +0.11 |
| detectors and annotation, minus annotation alone | +0.141 (+0.121 to +0.161) | 8 of 8 | 0 of 8 | human +0.10, mouse +0.13, rat +0.14, zebrafish +0.06, fly +0.06, worm +0.17, *Arabidopsis* +0.32, budding yeast +0.16 |

- **Predicted genes add little to the detector.** The gain is +0.012 in the
  mean, resolved in human, fly and worm; budding yeast is 0.03 lower. For a
  detector that reads the tile alone the gain was +0.095: the flanks supply
  most of what the gene models added.
- **The combination is far above gene models used alone**: +0.222 over the
  predicted gene start and +0.107 over trees on the gene models, in all
  eight species.
- A predicted 5′ end lies in the tile of the reference start for 41–83% of
  the reference starts, by species.
- **An annotation still adds to the detector**, by +0.064 in the mean, in
  six species; *Arabidopsis* and budding yeast are level. The combination is
  +0.187 above the annotated start, in all eight species.
- **Frozen probes and the track model add nothing to it.** Trees that also
  see the two probes of §4 differ by 0.000 (−0.003 to +0.003), and by +0.006
  (−0.005 to +0.017) in §7, so the bundled combiners leave them out.
- **Seeds.** Across five training seeds of the combiner, AP in one species
  varies by at most 0.04 (rat, 0.63–0.67).
- **Other targets.** Gene models lower AP for distal accessible chromatin
  (−0.031 against the detector). For enhancer candidates they add +0.020
  (+0.003 to +0.039), with two species above the detector and two below.
  Neither combination is bundled.

## 6. Reporter-tested sequences

Candidate labels come mainly from chromatin assays. These two sets measure
activity, and include sequences that showed none in the assay
([protocol.md §4](protocol.md#4-targets-and-labels)). Every detector was
trained without labels from the species of the sequence. The enhancer
detector read each 500 bp window with up to 500 bp of its element on either
side; the DeepSTARR sequences are 249 bp long and have no flanks.

VISTA, active against inactive elements, area under the ROC curve (0.5 is
random):

| Score | Human elements | Mouse elements |
| --- | ---: | ---: |
| element length | 0.57 | 0.41 |
| G+C | 0.58 | 0.52 |
| enhancer detector | 0.62 (0.60–0.64) | 0.64 (0.61–0.67) |
| probe on candidates, language model | 0.65 (0.63–0.67) | 0.67 (0.64–0.70) |
| the same, no mammal in training | 0.62 (0.60–0.64) | 0.62 (0.59–0.65) |

DeepSTARR, rank correlation of the score with activity measured in fly
cells (0 is random):

| Score | Developmental promoter | Housekeeping promoter |
| --- | ---: | ---: |
| CpG observed/expected | 0.17 (0.16–0.18) | 0.22 (0.20–0.23) |
| enhancer detector | 0.08 (0.06–0.09) | 0.07 (0.06–0.08) |
| probe on candidates, language model | 0.22 (0.21–0.23) | 0.18 (0.17–0.20) |

- **Enhancer activity is predicted weakly by every detector.** On VISTA none
  exceeds 0.67. In fly the enhancer detector correlates with activity at
  0.07–0.08, below the CpG ratio; reading the tile alone it reached 0.19–0.23.
- What the enhancer detector has learned is the assay consensus. It is not
  shown to predict enhancer activity.

## 7. Independent test species

Cattle, the sea anemone *Nematostella vectensis* and the yeast *Candida
albicans* took no part in the design of the tool and are absent from the
training of every detector and combiner. The models tested here are the
bundled ones. The flanks were adopted after these species had been scored
with detectors that read the tile alone, which the bundled detectors exceed
for starts by 0.10–0.21; that choice was therefore made with these results,
and those of the three species of §8, in view.

Transcription starts:

| Species | Random | G+C | Probe, frozen language model | Probe, language and track model | Detector | Predicted gene start | Detectors and predicted genes | Annotated start | Detectors and annotation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cattle | 0.002 | 0.09 | 0.47 | 0.63 | 0.70 (0.65–0.76) | 0.30 | 0.66 (0.60–0.73) | 0.22 | 0.72 (0.67–0.78) |
| *Nematostella* | 0.013 | 0.01 | 0.26 | 0.30 | 0.50 (0.46–0.56) | 0.21 | 0.59 (0.55–0.63) | 0.30 | 0.70 (0.67–0.74) |
| *Candida* | 0.242 | 0.21 | 0.66 | 0.65 | 0.92 (0.91–0.94) | 0.78 | 0.91 (0.89–0.92) | 0.81 | 0.91 (0.90–0.92) |
| **mean** |  | **0.10** | **0.46** | **0.52** | **0.71** | **0.43** | **0.72** | **0.44** | **0.78** |

Accessible chromatin on distal tiles:

| Species | Random | G+C | Probe, frozen language model | Probe, language and track model | Detector | Detectors and predicted genes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| cattle | 0.005 | 0.06 | 0.11 | 0.30 | 0.29 (0.22–0.36) | 0.26 (0.20–0.32) |
| *Nematostella* | 0.022 | 0.02 | 0.03 | 0.03 | 0.03 (0.02–0.05) | 0.05 (0.03–0.07) |
| *Candida* | 0.168 | 0.59 | 0.38 | 0.46 | 0.46 (0.39–0.54) | 0.46 (0.40–0.54) |
| **mean** |  | **0.22** | **0.17** | **0.26** | **0.26** | **0.26** |

Differences for transcription starts:

| Comparison | Mean difference | Above zero | Below zero | Per species |
| --- | ---: | ---: | ---: | --- |
| detector, minus probe on the frozen language model | +0.245 (+0.214 to +0.277) | 3 of 3 | 0 of 3 | cattle +0.24, *Nematostella* +0.24, *Candida* +0.26 |
| detector, minus probe on language and track model | +0.185 (+0.152 to +0.219) | 3 of 3 | 0 of 3 | cattle +0.08, *Nematostella* +0.20, *Candida* +0.28 |
| detectors and predicted genes, minus detector | +0.008 (−0.008 to +0.024) | 1 of 3 | 2 of 3 | cattle −0.05, *Nematostella* +0.09, *Candida* −0.02 |
| detectors and predicted genes, minus predicted gene start | +0.286 (+0.262 to +0.315) | 3 of 3 | 0 of 3 | cattle +0.35, *Nematostella* +0.38, *Candida* +0.13 |
| detectors and predicted genes, minus gene models alone | +0.160 (+0.136 to +0.179) | 3 of 3 | 0 of 3 | cattle +0.21, *Nematostella* +0.24, *Candida* +0.03 |
| detectors and annotation, minus detector | +0.069 (+0.055 to +0.082) | 1 of 3 | 1 of 3 | cattle +0.02, *Nematostella* +0.20, *Candida* −0.01 |
| detectors and annotation, minus annotated start | +0.334 (+0.312 to +0.360) | 3 of 3 | 0 of 3 | cattle +0.50, *Nematostella* +0.40, *Candida* +0.10 |
| detectors and annotation, minus annotation alone | +0.241 (+0.216 to +0.261) | 3 of 3 | 0 of 3 | cattle +0.29, *Nematostella* +0.35, *Candida* +0.08 |
| adding frozen probes and the track model to detectors and predicted genes | +0.006 (−0.005 to +0.017) | 2 of 3 | 0 of 3 | cattle +0.00, *Nematostella* +0.01, *Candida* +0.00 |

**Does combining help?** ([protocol.md §9](protocol.md#9-when-a-combination-counts))
The best single input on the leave-one-out species is the promoter detector.
Detectors with predicted genes differ from it by +0.008 (−0.008 to +0.024),
which is not resolved: predicted genes are not shown to add to the detector
(+0.010, −0.003 to +0.023, counting every measured start). With an annotation
the combination exceeds the detector by +0.069 (+0.055 to +0.082) and the
annotated start by +0.334 (+0.312 to +0.360), so an annotation does add.

**The effect is not uniform.** Predicted genes add +0.09 in *Nematostella*
and take away 0.05 in cattle (−0.085 to −0.004) and 0.02 in *Candida*. An
annotation adds +0.20 in *Nematostella* and nothing resolved in the other
two. The combination is above the distance to a gene start in all three.

**Cattle.** The cattle reference comes from liver alone, so a gene start
that is real but silent in liver counts as an error, which penalises
evidence from gene models. Scored against start clusters of six tissues the
loss disappears (−0.003, −0.009 to +0.005)
([checks.md §2](checks.md#2-the-cattle-reference)).

**Accessible chromatin failed in two of three species.**

- In *Nematostella* the detector is at the random level on distal tiles
  (0.03 against 0.022), as is every other sequence model. On all tiles it
  reaches 0.15 against a random 0.063, where closeness to a predicted gene
  start reaches 0.31.
- In *Candida* the detector reaches 0.46 and G+C content alone 0.59.
- In cattle the detector reaches 0.29 against a random 0.005, and the probe
  with the track model 0.30.

Over the three species the detector is level with the probe with the track
model (−0.001, −0.020 to +0.019) and with G+C content (+0.039, −0.002 to +0.073).

**Enhancer candidates.** Only cattle has candidate labels among these
species. The detector reaches 0.22 (0.16–0.28) against a random 0.006, and
the probe on reference tables with the track model 0.32 (difference +0.101,
+0.030 to +0.164). The probe on candidates with the track model reaches
0.28 (+0.066, +0.008 to +0.117). Predicted genes lower it (−0.041, −0.077 to −0.008).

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
| *Dimorphilus* | 0.057 | 0.45 | 0.73 (0.71–0.75) | 0.38 | 0.74 (0.71–0.76) | 0.57 | 0.83 (0.81–0.85) |
| *Oikopleura* | 0.068 | 0.25 | 0.41 (0.38–0.43) | 0.19 | 0.44 (0.41–0.47) | 0.37 | 0.56 (0.54–0.58) |
| *Klebsormidium* | 0.023 | 0.06 | 0.23 (0.21–0.25) | 0.15 | 0.34 (0.32–0.36) | 0.32 | 0.41 (0.39–0.44) |

Predicted genes add +0.008 (+0.004 to +0.012), +0.034 (+0.023 to +0.044) and
+0.115 (+0.101 to +0.126) to the detector, and the combination exceeds trees
on the predicted genes alone by +0.150, +0.101 and +0.108. In *Klebsormidium*
the detector reaches ten times the random level and gains the most from gene
models ([checks.md §7](checks.md#7-a-species-far-from-every-training-species)).

Accessible chromatin on distal tiles, measured in two of the three: in
*Dimorphilus* the detector reaches 0.06 (0.04–0.09) against 0.005 at random,
below the frozen probe (0.11; −0.054, −0.091 to −0.013); in *Oikopleura*
0.24 (0.20–0.27) against 0.091, above the frozen probe (+0.052, +0.040 to
+0.061) and below G+C content alone (0.28; −0.039, −0.073 to −0.007).

Limits of these labels. The *Dimorphilus* annotation was refined with the
same CAGE data, which favours its annotated starts. The *Oikopleura* and
*Klebsormidium* CAGE data have no replicates, and the former left out
trans-spliced transcripts; 51% of the *Oikopleura* start clusters used lie
within 500 bp of an annotated start (75% in *Dimorphilus*, 84% in
*Klebsormidium*). The *Oikopleura* accessibility peaks were called for this
test, and their signal is weak (1.7-fold enrichment at start sites).

## 9. What is established and what is not

Established in every group of species:

1. The promoter detector locates transcription starts in species it was not
   trained on: AP 0.30–0.92 on the leave-one-out species, 0.50–0.92 on the
   independent ones and 0.23–0.73 on those absent from pre-training, against
   random levels of 0.002–0.24.
2. Reading 500 bp on either side of a tile raises the promoter detector in
   all fourteen species, by 0.08–0.27.
3. Detectors with gene models locate starts better than the distance to a
   gene start in all fourteen species, with predicted genes and with an
   annotation.
4. With an annotation the combination beats the detector alone in the mean:
   by +0.064, +0.069 and +0.147 in the three groups.

Not established:

1. That predicted genes improve on the detector. The mean gain is +0.012 on
   the leave-one-out species and unresolved on the independent ones; it lost
   in cattle, *Candida* and budding yeast, and gained 0.09 in *Nematostella*
   and 0.12 in *Klebsormidium*. With AUGUSTUS gene models it is below the
   detector ([checks.md §3](checks.md#3-gene-models-from-another-predictor)).
2. Accessible chromatin in a new clade. The detector was at the random level
   in *Nematostella*, below G+C content in *Candida* and *Oikopleura*, and
   below a frozen probe in *Dimorphilus*.
3. Enhancer candidates where they are dense. In human and fly the detector
   is lower with the flanks than without (§4).
4. Enhancer activity. The enhancer detector ranks assay-derived candidates
   above random and does not predict reporter activity (§6); a probe trained
   on measured activity does better within fly and does not carry to mammals
   ([checks.md §6](checks.md#6-predicting-enhancer-activity)).
5. Enhancer candidates in a species absent from pre-training: none has labels.
6. The effect of the training seed on the bundled detectors; for detectors
   reading the tile alone it was about 0.01 ([checks.md §1](checks.md#1-training-seed)).
