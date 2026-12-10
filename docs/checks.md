# Checks on the main results

Seven questions a reader of [results.md](results.md) could fairly ask, each
answered by a measurement. Scores are average precision on 500 bp tiles unless
a line says otherwise; intervals are 95% intervals from resampling blocks of
the genome ([protocol.md §7](protocol.md#7-measures-and-uncertainty)). Terms
are explained in the [glossary](glossary.md).

1. [Does the result depend on the random seed of training?](#1-training-seed)
2. [Did gene models lose in cattle because the reference came from one tissue?](#2-the-cattle-reference)
3. [Does the gain from gene models hold with another gene predictor?](#3-gene-models-from-another-predictor)
4. [Is Borzoi's advantage in mouse an effect of having trained on the regions scored?](#4-borzoi-on-mouse-sequence-it-was-not-trained-on)
5. [Does AlphaGenome do better outside human with its mouse setting?](#5-alphagenome-with-its-mouse-setting)
6. [Can the language model predict how active an enhancer is, if trained for that?](#6-predicting-enhancer-activity)
7. [What happens in a species far from every training species?](#7-a-species-far-from-every-training-species)

## 1. Training seed

Each bundled detector is one training run. To see how much a result moves
with the random seed, each detector was trained four more times with other
seeds, on the same data and settings, and all five were scored on the five
species that contributed no training data.

| Species | Element | Bundled | Lowest and highest of the five | Standard deviation |
| --- | --- | ---: | ---: | ---: |
| cattle | start sites | 0.568 | 0.535–0.572 | 0.015 |
| | accessible, distal | 0.241 | 0.238–0.253 | 0.007 |
| | enhancer candidates | 0.159 | 0.152–0.159 | 0.003 |
| *Nematostella* | start sites | 0.292 | 0.292–0.312 | 0.008 |
| | accessible, distal | 0.026 | 0.026–0.027 | 0.001 |
| *Candida* | start sites | 0.823 | 0.819–0.826 | 0.003 |
| | accessible, distal | 0.437 | 0.431–0.448 | 0.006 |
| *Dimorphilus* | start sites | 0.522 | 0.522–0.534 | 0.006 |
| | accessible, distal | 0.062 | 0.048–0.070 | 0.008 |
| *Oikopleura* | start sites | 0.283 | 0.283–0.290 | 0.003 |
| | accessible, distal | 0.214 | 0.204–0.214 | 0.004 |

The seed moves a score by 0.01 or less, except for start sites in cattle
(166 positive tiles), where the five runs span 0.04. Most differences
between methods in [results.md §7](results.md#7-independent-test-species)
are several times larger than that. The smallest are not: in cattle the
detector is 0.06 below the probe that includes the track model, about four
standard deviations of the seed. The detectors scored on the leave-one-out
species were not retrained with other seeds.

## 2. The cattle reference

In cattle, adding predicted genes lowered the score for start sites from 0.57
to 0.47. The cattle reference start sites come from liver alone, so a real
gene start that is silent in liver counts as an error, which would penalise
evidence from gene models. The same tiles were scored against start clusters
measured by CAGE in six cattle tissues (BovReg), which is a broader reference
than the liver set, though not a reproduced one.

| Positive tiles | Number | Detector | Detectors and predicted genes, minus detector |
| --- | ---: | ---: | ---: |
| liver reference (as in results.md) | 166 | 0.57 | −0.096 (−0.163 to −0.036) |
| cluster in at least one of six tissues | 3,150 | 0.25 | +0.012 (+0.002 to +0.024) |
| in at least two tissues | 2,085 | 0.30 | +0.010 (−0.001 to +0.022) |
| in at least three tissues | 1,640 | 0.33 | +0.007 |
| in all six tissues | 532 | 0.58 | +0.008 (−0.013 to +0.031) |

Against the broader reference the loss disappears, which supports the
explanation. It does not become a gain like the +0.19 in *Nematostella*:
in cattle, predicted genes added almost nothing under either reference.

## 3. Gene models from another predictor

All results with predicted genes use Helixer. The bundled combiner, trained
with Helixer's gene models, was given instead the gene models of AUGUSTUS
3.5.0, run from the genome sequence alone without modelling untranslated
regions (`--UTR=off`), with the parameter set of the nearest species
AUGUSTUS provides. For the model organisms that set was trained on the
species' own genes, which favours AUGUSTUS there.

| Start sites, mean over species | Leave-one-out (8) | Independent (3) | Absent from pre-training (3) |
| --- | ---: | ---: | ---: |
| distance to predicted gene start, AUGUSTUS minus Helixer | −0.153 (−0.168 to −0.136) | −0.149 (−0.175 to −0.127) | −0.19, −0.06, −0.05 |
| detectors and AUGUSTUS genes, minus detector | +0.006 (−0.006 to +0.018) | −0.094 (−0.117 to −0.068) | −0.05, −0.01, +0.06 |
| detectors and Helixer genes, minus detector | +0.095 (+0.085 to +0.106) | +0.049 (+0.023 to +0.075) | +0.10, +0.11, +0.19 |

Parameter sets: `human` for human, mouse, rat and cattle; `zebrafish`;
`fly`; `caenorhabditis`; `arabidopsis`; `saccharomyces_cerevisiae_S288C`;
`candida_albicans`; `nematostella_vectensis`; `Argopecten_irradians` (a
scallop) for *Dimorphilus*; `ciona` for *Oikopleura*; `Physcomitrium_patens`
(a moss) for *Klebsormidium*. The three values in the last column are
*Dimorphilus*, *Oikopleura* and *Klebsormidium*. With AUGUSTUS genes the combination gained in zebrafish,
fly, worm, *Arabidopsis*, budding yeast, *Candida* and *Klebsormidium*
(+0.02 to +0.12) and lost in human, mouse, rat, cattle, *Nematostella* and
*Dimorphilus* (−0.05 to −0.22); *Oikopleura* is unresolved.

The gain from gene models is therefore a property of the gene models used,
not of gene models in general. Without untranslated regions, a predicted
gene begins at its start codon, which can lie far from the transcription
start, and such models do not help and can hurt. Use a predictor that models
untranslated regions, as Helixer does, or an annotation built with
transcript evidence. A combiner trained on AUGUSTUS features was not tried.

## 4. Borzoi on mouse sequence it was not trained on

A probe that adds the track model Borzoi to the language model finds
accessible chromatin in mouse far better than the detector. Borzoi was
trained on mouse, with one eighth of the genome held out, so 30 blocks of
1 Mb were placed wholly inside that held-out part, away from every training
input (60,000 tiles), and scored with models that had not seen mouse labels.

| Element | Positive tiles | Detector | Probe, language and track model | Difference |
| --- | ---: | ---: | ---: | ---: |
| start sites | 229 | 0.65 | 0.62 | −0.037 (−0.077 to +0.002) |
| accessible, distal | 612 | 0.32 | 0.57 | +0.249 (+0.197 to +0.304) |
| enhancer candidates | 3,132 | 0.48 | 0.48 | +0.006 (−0.036 to +0.044) |

The advantage for accessible chromatin holds on sequence Borzoi never
trained on. Borzoi still saw the rest of the mouse genome, with its repeats
and gene families; what this rules out is memory of the regions scored.

The same holds in human, on the test tiles that happen to lie in the
held-out part: 12,600 tiles in 7 of the 45 blocks touch no training input.
On them the probe with Borzoi exceeds the detector for accessible distal
tiles by +0.342 (+0.214 to +0.422), against +0.334 on all tiles. For
enhancer candidates it stays below the detector (−0.080, −0.139 to −0.011).

Far from mammals the track model brings no consistent gain. In *Dimorphilus*
and *Oikopleura* the same probe differs from the detector by −0.018 and
+0.008 for start sites, and for accessible distal tiles by +0.052 (+0.020 to
+0.092) and −0.042 (−0.051 to −0.033).

## 5. AlphaGenome with its mouse setting

AlphaGenome takes the organism as an input, human or mouse, and every other
AlphaGenome number here uses the human setting. Probes were trained on the
vectors of each setting, on tiles of the other species, and compared. Human
and mouse themselves are left out, since the model was trained on both.

| Mouse setting minus human setting | Leave-one-out (6) | Independent (3) |
| --- | ---: | ---: |
| start sites | −0.005 (−0.014 to +0.010) | −0.021 (−0.040 to −0.003) |
| accessible, distal | −0.002 (−0.011 to +0.006) | −0.028 (−0.038 to −0.016) |
| enhancer candidates | +0.007 (−0.001 to +0.015) | cattle −0.007 (−0.031 to +0.013) |

The mouse setting is no better for species that are neither, and slightly
worse on the independent ones.

## 6. Predicting enhancer activity

The enhancer detector ranks measured enhancer activity weakly
([results.md §6](results.md#6-reporter-tested-sequences)). It was trained to
recognise catalogue entries, not to predict activity. To see what the
language model can do when trained on activity itself, a ridge regression
was fitted on its frozen vectors to the measured activity of fly sequences
in the DeepSTARR data (249 bp sequences, activity measured with a
developmental and a housekeeping promoter) and tested on the chromosome arm
that data set holds out.

| Training sequences | Developmental, rank correlation | Housekeeping, rank correlation |
| ---: | ---: | ---: |
| enhancer detector, not trained on activity | 0.23 | 0.19 |
| 1,000 | 0.36 | 0.36 |
| 10,000 | 0.44 | 0.41 |
| 100,000 | 0.48 (0.47–0.49) | 0.43 (0.42–0.45) |

Training on activity roughly doubles the correlation. It stays below the
network trained from scratch on the same data: with 100,000 sequences the
Pearson correlation for developmental activity is 0.47, against 0.68
reported for DeepSTARR
([de Almeida et al. 2022](https://doi.org/10.1038/s41588-022-01048-5)), which
trained on all 201,148 training sequences and their reverse complements.

The probe fitted on fly does not carry to mammals. On VISTA elements tested
in mouse embryos it separates active from inactive human sequences with an
area under the ROC curve of 0.53 (0.51–0.55), where 0.5 is random, and mouse
sequences with 0.41 (0.37–0.44), below random.

`bridge finetune` trains classifiers only, so fine-tuning the language model
on activity values was not tested.

## 7. A species far from every training species

*Klebsormidium nitens* is a filamentous green alga of the lineage from which
land plants arose. Its nuclear genome is absent from the pre-training data
of the language model (plastid genomes of the genus are present) and from
Helixer's training species; the nearest training species of the detectors
are flowering plants. Start sites were measured by CAGE in four growth
conditions ([Tounosu et al. 2023](https://doi.org/10.1038/s41598-023-36500-x));
no accessible-chromatin data exist. Scored on 341 nuclear sequences of at
least 100 kb (124,227 tiles, 2,867 with a reference start):

| Start sites | Average precision |
| --- | ---: |
| random | 0.023 |
| probe on the frozen language model | 0.057 |
| detector | 0.068 (0.062–0.074) |
| distance to predicted gene start (Helixer, land-plant model) | 0.148 |
| detectors and predicted genes | 0.254 (0.238–0.271) |
| distance to annotated start | 0.322 |
| detectors and annotation | 0.319 (0.300–0.338) |

The detector is three times the random level and of little practical use:
its sequence-based score nearly fails in this lineage. Predicted genes
carry the result (+0.186 over the detector, +0.173 to +0.199), and the
combination still exceeds the predicted gene start alone (+0.106, +0.095 to
+0.118). With the annotation, the combination does not improve on the
distance to the annotated start (−0.003, −0.013 to +0.009). The annotation
may have been built with related data, which would favour it; this was not
checked.

For a genome this far from the training species, do not rely on the detector
alone. Measure a small reference set if possible
([usage.md §2](usage.md#2-adapt-a-detector-to-a-few-known-elements)), or use
gene models.
