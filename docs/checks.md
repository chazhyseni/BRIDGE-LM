# Checks on the main results

Eight questions a reader of [results.md](results.md) could fairly ask, each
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
8. [What does an average precision of 0.3 for a distal element mean?](#8-reading-the-scores-for-distal-elements)

## 1. Training seed

Each bundled detector is one training run. How much a result moves with the
random seed was measured for detectors of the same design that read each
tile without its flanks: each was trained five times with different seeds,
on the same data and settings, and scored on the five species that
contributed no training data.

| Species | Element | First run | Lowest and highest of the five | Standard deviation |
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
(166 positive tiles), where the five runs span 0.04. The bundled detectors,
which read the flanks, were not retrained with other seeds, nor were the
detectors scored on the leave-one-out species. Differences of a few
hundredths between methods in
[results.md §7](results.md#7-independent-test-species), such as the loss
from predicted genes in cattle and *Candida*, are of the size a seed can move.

## 2. The cattle reference

In cattle, adding predicted genes lowered the score for start sites from 0.70
to 0.66. The cattle reference start sites come from liver alone, so a real
gene start that is silent in liver counts as an error, which would penalise
evidence from gene models. The same tiles were scored against start clusters
measured by CAGE in six cattle tissues (BovReg), which is a broader reference
than the liver set, though not a reproduced one.

| Positive tiles | Number | Detector | Detectors and predicted genes, minus detector |
| --- | ---: | ---: | ---: |
| liver reference (as in results.md) | 166 | 0.70 | −0.047 (−0.085 to −0.004) |
| cluster in at least one of six tissues | 3,150 | 0.28 | −0.003 (−0.009 to +0.005) |
| in at least two tissues | 2,085 | 0.33 | −0.007 (−0.015 to +0.001) |
| in at least three tissues | 1,640 | 0.36 | −0.009 (−0.017 to −0.001) |
| in all six tissues | 532 | 0.61 | +0.003 (−0.008 to +0.019) |

Against the broader reference the loss shrinks to under 0.01, which supports
the explanation. It does not become a gain like the +0.09 in *Nematostella*:
in cattle, predicted genes added nothing under either reference.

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
| detectors and AUGUSTUS genes, minus detector | −0.024 (−0.032 to −0.017) | −0.047 (−0.062 to −0.034) | −0.03, −0.03, +0.05 |
| detectors and Helixer genes, minus detector | +0.012 (+0.004 to +0.019) | +0.008 (−0.008 to +0.024) | +0.01, +0.03, +0.12 |

Parameter sets: `human` for human, mouse, rat and cattle; `zebrafish`;
`fly`; `caenorhabditis`; `arabidopsis`; `saccharomyces_cerevisiae_S288C`;
`candida_albicans`; `nematostella_vectensis`; `Argopecten_irradians` (a
scallop) for *Dimorphilus*; `ciona` for *Oikopleura*; `Physcomitrium_patens`
(a moss) for *Klebsormidium*. The three values in the last column are
*Dimorphilus*, *Oikopleura* and *Klebsormidium*. With AUGUSTUS genes the
combination gained only in *Klebsormidium* (+0.05), was unresolved in rat,
zebrafish and worm, and lost in the other ten species (−0.01 to −0.10).

What gene models add therefore depends on the gene models used. Without
untranslated regions, a predicted gene begins at its start codon, which can
lie far from the transcription start, and such models lower the result of a
detector that already reads the flanks of each tile. Use a predictor that models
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
| start sites | 229 | 0.73 | 0.62 | −0.117 (−0.160 to −0.070) |
| accessible, distal | 612 | 0.39 | 0.57 | +0.180 (+0.123 to +0.243) |
| enhancer candidates | 3,132 | 0.52 | 0.48 | −0.038 (−0.085 to +0.003) |

The advantage for accessible chromatin holds on sequence Borzoi never
trained on. Borzoi still saw the rest of the mouse genome, with its repeats
and gene families; what this rules out is memory of the regions scored.

The same holds in human, on the test tiles that happen to lie in the
held-out part: 12,600 tiles in 7 of the 45 blocks touch no training input.
On them the probe with Borzoi exceeds the detector for accessible distal
tiles by +0.333 (+0.217 to +0.415), against +0.301 on all tiles. For
enhancer candidates it is level with the detector (+0.032, −0.035 to +0.113).

Far from mammals the track model brings no consistent gain. In *Dimorphilus*
and *Oikopleura* the same probe is below the detector by 0.23 and 0.12 for
start sites, and differs for accessible distal tiles by +0.057 (+0.020 to
+0.104) and −0.064 (−0.076 to −0.049).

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
| enhancer detector, not trained on activity | 0.08 | 0.07 |
| 1,000 | 0.36 | 0.36 |
| 10,000 | 0.44 | 0.41 |
| 100,000 | 0.48 (0.47–0.49) | 0.43 (0.42–0.45) |

Training on activity raises the correlation several-fold. It stays below the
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
| detector reading the tile without its flanks | 0.068 (0.062–0.074) |
| detector | 0.225 (0.205–0.246) |
| distance to predicted gene start (Helixer, land-plant model) | 0.148 |
| detectors and predicted genes | 0.339 (0.318–0.360) |
| distance to annotated start | 0.322 |
| detectors and annotation | 0.413 (0.387–0.440) |

The detector reaches ten times the random level, its lowest score in any
species tested, and exceeds the distance to a predicted gene start (+0.077,
+0.058 to +0.096). Without the flanks it was three times the random level.
Predicted genes add more here than in any other species (+0.115, +0.101 to
+0.126), and the combination exceeds the predicted gene start alone (+0.192,
+0.175 to +0.208). With the annotation, the combination improves on the
distance to the annotated start (+0.091, +0.072 to +0.112). The annotation
may have been built with related data, which would favour it; this was not
checked.

For a genome this far from the training species, use gene models with the
detector, and measure a small reference set if possible
([usage.md §2](usage.md#2-adapt-a-detector-to-a-few-known-elements)).

## 8. Reading the scores for distal elements

For accessible chromatin and enhancer candidates more than 1 kb from a gene
start, average precision lies mostly between 0.2 and 0.5
([results.md §4](results.md#4-detectors-on-held-out-species)). The detectors
are those of the results, each trained without the species scored. **AUROC**
is the chance that a labelled tile outscores an unlabelled one. **Top
windows** are the highest-scoring distal tiles, as many as there are
labelled ones; at that depth precision equals recall. The last column counts
a tile that any reference of the species labels: a start site, accessible
chromatin or an enhancer candidate. For enhancer candidates in human and
mouse, tiles with another registry element are not scored, so it is not
given.

| Species | Element | Random | AP | AUROC | Top windows, labelled | Top windows, labelled by any reference |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| human | accessible | 0.02 | 0.28 | 0.88 | 0.32 | 0.57 |
| human | enhancer candidate | 0.23 | 0.52 | 0.76 | 0.49 | – |
| mouse | accessible | 0.009 | 0.37 | 0.95 | 0.40 | 0.54 |
| mouse | enhancer candidate | 0.05 | 0.53 | 0.92 | 0.51 | – |
| rat | accessible | 0.02 | 0.28 | 0.90 | 0.32 | 0.39 |
| rat | enhancer candidate | 0.04 | 0.30 | 0.84 | 0.34 | 0.36 |
| zebrafish | accessible | 0.09 | 0.47 | 0.90 | 0.52 | 0.54 |
| zebrafish | enhancer candidate | 0.04 | 0.32 | 0.86 | 0.38 | 0.61 |
| fruit fly | accessible | 0.04 | 0.39 | 0.84 | 0.41 | 0.55 |
| fruit fly | enhancer candidate | 0.53 | 0.71 | 0.74 | 0.71 | 0.71 |
| worm (*C. elegans*) | accessible | 0.02 | 0.37 | 0.86 | 0.41 | 0.63 |
| worm (*C. elegans*) | enhancer candidate | 0.22 | 0.76 | 0.92 | 0.71 | 0.71 |
| *Arabidopsis* | accessible | 0.11 | 0.78 | 0.95 | 0.70 | 0.70 |
| *Arabidopsis* | enhancer candidate | 0.03 | 0.53 | 0.95 | 0.51 | 0.69 |
| budding yeast | accessible | 0.01 | 0.28 | 0.92 | 0.28 | 0.39 |
| cattle | accessible | 0.005 | 0.29 | 0.95 | 0.33 | 0.36 |
| cattle | enhancer candidate | 0.006 | 0.22 | 0.95 | 0.28 | 0.34 |
| sea anemone | accessible | 0.02 | 0.03 | 0.61 | 0.02 | 0.02 |
| *Candida* | accessible | 0.17 | 0.46 | 0.79 | 0.43 | 0.43 |
| marine annelid | accessible | 0.005 | 0.06 | 0.87 | 0.12 | 0.12 |
| tunicate | accessible | 0.09 | 0.24 | 0.71 | 0.27 | 0.27 |

- **Ranking.** AUROC is 0.84 to 0.95 in 16 of the 21 rows. The exceptions
  are enhancer candidates in human and fruit fly, where a quarter and a half
  of the tiles are candidates, and accessible chromatin in the sea anemone,
  *Candida* and the tunicate.
- **Rarity.** Where 0.5 to 4% of tiles hold an element, an AP of 0.3 is a
  ranking in which a third of the top windows are labelled: 62 times the
  random share for accessible chromatin in cattle, 21 times in rat.
- **Other references.** Of the top windows for accessible chromatin in
  human, 32% are accessible and a further 25% are enhancer candidates of the
  ENCODE registry or start sites; in zebrafish, 23% of the top windows for
  enhancer candidates are accessible without being candidates. An unlabelled
  window is not thereby shown to be an element.

Share of candidate enhancers among the top windows, by the number of
contexts (tissues, cell types or stages) of EnhancerAtlas that record the
candidate; the number of candidates is in brackets:

| Species | 2 contexts | 3 or 4 | 5 or more |
| --- | ---: | ---: | ---: |
| rat | 0.23 (1,775) | 0.43 (852) | 0.70 (288) |
| zebrafish | 0.31 (1,623) | 0.45 (923) | 0.56 (295) |
| fruit fly | 0.70 (2,097) | 0.67 (2,262) | 0.75 (2,073) |
| worm (*C. elegans*) | 0.60 (1,149) | 0.75 (986) | 0.90 (387) |
| *Arabidopsis* | 0.42 (175) | 0.66 (90) | – |
| cattle | 0.24 (295) | 0.31 (146) | 0.58 (26) |

A candidate recorded in more contexts is found more often in five of the six
species; in fruit fly, where half the tiles are candidates, it is not.
**Interpretation:** a detector gives each window one score, so an element
active in one tissue and silent elsewhere is a positive it has little way to
tell from sequence. This was not tested by changing the labels.

A track model trained on these assays sets a reference point. A probe on
AlphaGenome reaches 0.69 (0.64–0.73) and 0.62 (0.58–0.66) for accessible
chromatin in human and mouse, the species AlphaGenome was trained on. In rat
it reaches 0.40 (0.35–0.44) and in cattle 0.28 (0.22–0.35), where the
detector reaches 0.28 and 0.29; for enhancer candidates 0.39 and 0.37
against 0.30 and 0.22
([design-evidence.md §11](design-evidence.md#11-evo-2-and-alphagenome-on-the-test-tiles)).
Reproduce the tables with `scripts/lattice/ldistal.py`.
