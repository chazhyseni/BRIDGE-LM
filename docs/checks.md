# Checks on the main results

Five questions that a reader of [results.md](results.md) could fairly ask about its conclusions, each answered by a separate measurement. Scores are average precision (AP) on 500 bp tiles, and intervals are 95% intervals from resampling blocks of the genome ([protocol.md](protocol.md#measures-and-uncertainty)). A difference is called resolved when its interval excludes zero.

| Check | Conclusion it tests | Answer |
| --- | --- | --- |
| [1. Training seed](#1-training-seed) | every comparison between methods | the seed moves a score by about 0.01; not measured for the bundled detectors |
| [2. The cattle reference](#2-the-cattle-reference) | predicted genes lowered the score in cattle | the loss comes from a reference built on one tissue |
| [3. Gene models from another predictor](#3-gene-models-from-another-predictor) | what gene models add to the detector | it depends on the predictor: AUGUSTUS without untranslated regions lowers the score |
| [4. Borzoi on sequence it was not trained on](#4-borzoi-on-mouse-sequence-it-was-not-trained-on) | a probe with Borzoi leads for accessible chromatin in mammals | the lead holds on regions Borzoi never trained on |
| [5. AlphaGenome with its mouse setting](#5-alphagenome-with-its-mouse-setting) | AlphaGenome is below the detector outside mammals | the mouse setting is no better than the human one |

## 1. Training seed

**Does a result depend on the random seed of training? By about 0.01 for detectors that read each tile alone. The bundled detectors, which also read the flanks, were not retrained with other seeds.**

Detectors that read each tile without its flanks were trained five times with different seeds, on the same data and settings. They were scored on five of the six species that contributed no training data; the alga *Klebsormidium* was not included. Each row gives the AP of the first run, the lowest and highest AP of the five runs, and their standard deviation.

| Species | Element | First run | Range of five runs | Standard deviation |
| --- | --- | ---: | ---: | ---: |
| cattle | start sites | 0.568 | 0.535–0.572 | 0.015 |
| cattle | accessible, distal | 0.241 | 0.238–0.253 | 0.007 |
| cattle | enhancer candidates | 0.159 | 0.152–0.159 | 0.003 |
| *Nematostella* | start sites | 0.292 | 0.292–0.312 | 0.008 |
| *Nematostella* | accessible, distal | 0.026 | 0.026–0.027 | 0.001 |
| *Candida* | start sites | 0.823 | 0.819–0.826 | 0.003 |
| *Candida* | accessible, distal | 0.437 | 0.431–0.448 | 0.006 |
| *Dimorphilus* | start sites | 0.522 | 0.522–0.534 | 0.006 |
| *Dimorphilus* | accessible, distal | 0.062 | 0.048–0.070 | 0.008 |
| *Oikopleura* | start sites | 0.283 | 0.283–0.290 | 0.003 |
| *Oikopleura* | accessible, distal | 0.214 | 0.204–0.214 | 0.004 |

The standard deviation over seeds is below 0.01 in ten of the eleven rows. The exception is start sites in cattle, which has 166 positive tiles: there the five runs span 0.04. Differences of a few hundredths between methods on the independent test species, such as the loss from predicted genes in cattle and *Candida* ([results.md](results.md#3-gene-models-and-annotations)), are therefore of a size that a change of seed can produce, at least in detectors that read the tile alone.

Not measured: the seed of the bundled detectors, and the seed of the detectors scored on the leave-one-out species. The seed of the combiners was measured and is reported in [results.md](results.md#3-gene-models-and-annotations).

## 2. The cattle reference

**Did predicted genes lower the score in cattle because the reference came from one tissue? Yes. Against start sites from six tissues the loss is under 0.01. No gain appears either.**

In cattle, adding predicted genes lowered the AP for start sites from 0.70 to 0.66. The cattle reference start sites come from liver alone. A gene start that is real but silent in liver therefore counts as an error, which penalises evidence from gene models. The same tiles were scored against start clusters measured by CAGE in six cattle tissues (BovReg). That reference is broader than the liver set. A cluster seen in a single tissue is not replicated, so the table also restricts the reference to clusters found in at least two, three or all six tissues. Each row is one definition of a positive tile.

| Positive tiles | Number | Detector | With predicted genes, minus detector |
| --- | ---: | ---: | ---: |
| liver reference | 166 | 0.70 | −0.047 (−0.085 to −0.004) |
| cluster in at least one of six tissues | 3,150 | 0.28 | −0.003 (−0.009 to +0.005) |
| in at least two tissues | 2,085 | 0.33 | −0.007 (−0.015 to +0.001) |
| in at least three tissues | 1,640 | 0.36 | −0.009 (−0.017 to −0.001) |
| in all six tissues | 532 | 0.61 | +0.003 (−0.008 to +0.019) |

Against the broader reference the loss shrinks to under 0.01, which supports the explanation. It does not turn into a gain like the +0.09 in *Nematostella*: in cattle, predicted genes added nothing under either reference.

## 3. Gene models from another predictor

**Does the effect of gene models hold with another gene predictor? No. With AUGUSTUS gene models that lack untranslated regions, the combination is resolved below the detector alone in ten of the fourteen species.**

All results with predicted genes in [results.md](results.md#3-gene-models-and-annotations) use Helixer. Here the bundled combiner, which was trained with Helixer's gene models, was given instead the gene models of AUGUSTUS 3.5.0. AUGUSTUS was run from the genome sequence alone, without modelling untranslated regions (`--UTR=off`), with the parameter set of the nearest species it provides. For the model organisms that parameter set was trained on the species' own genes, which favours AUGUSTUS there.

The first table gives, for the leave-one-out species and the independent test species, the mean difference in AP across the species of the group with its 95% interval. The second gives the differences for each species absent from pre-training.

| Difference in AP for start sites | Leave-one-out (8) | Independent (3) |
| --- | ---: | ---: |
| predicted gene start, AUGUSTUS minus Helixer | −0.153 (−0.168 to −0.136) | −0.149 (−0.175 to −0.127) |
| detector with AUGUSTUS genes, minus detector | −0.024 (−0.032 to −0.017) | −0.047 (−0.062 to −0.034) |
| detector with Helixer genes, minus detector | +0.012 (+0.004 to +0.019) | +0.008 (−0.008 to +0.024) |

| Difference in AP for start sites | *Dimorphilus* | *Oikopleura* | *Klebsormidium* |
| --- | ---: | ---: | ---: |
| predicted gene start, AUGUSTUS minus Helixer | −0.19 | −0.06 | −0.05 |
| detector with AUGUSTUS genes, minus detector | −0.03 | −0.03 | +0.04 |
| detector with Helixer genes, minus detector | +0.01 | +0.03 | +0.11 |

With AUGUSTUS genes the combination gained only in *Klebsormidium* (+0.04). It was not resolved in rat, zebrafish and worm, and it lost in the other ten species, by 0.01 to 0.10.

**Interpretation.** Without untranslated regions a predicted gene begins at its start codon, which can lie far from the transcription start site. Such gene models lower the result of a detector that already reads the flanks of each tile. Use a predictor that models untranslated regions, as Helixer does, or an annotation built with transcript evidence. A combiner trained on AUGUSTUS features was not tried.

Parameter sets used: `human` for human, mouse, rat and cattle; `zebrafish`; `fly`; `caenorhabditis`; `arabidopsis`; `saccharomyces_cerevisiae_S288C`; `candida_albicans`; `nematostella_vectensis`; `Argopecten_irradians` (a scallop) for *Dimorphilus*; `ciona` for *Oikopleura*; `Physcomitrium_patens` (a moss) for *Klebsormidium*.

## 4. Borzoi on mouse sequence it was not trained on

**Is the lead of the probe with Borzoi in mouse an effect of Borzoi having trained on the regions scored? No. For accessible chromatin the lead holds on regions Borzoi never trained on, in mouse and in human.**

A probe that joins the track model Borzoi to the language model finds accessible chromatin in mouse far better than the detector ([results.md](results.md#4-accessible-chromatin-away-from-genes)). Borzoi was trained on mouse with one eighth of the genome held out. Thirty blocks of 1 Mb (60,000 tiles) were placed wholly inside that held-out part, away from every training input, and scored with a detector and probes that were trained without mouse labels.

| Element | Positive tiles | Detector | Probe with Borzoi | Difference |
| --- | ---: | ---: | ---: | ---: |
| start sites | 229 | 0.73 | 0.61 | −0.117 (−0.160 to −0.070) |
| accessible, distal | 612 | 0.39 | 0.57 | +0.180 (+0.123 to +0.243) |
| enhancer candidates | 3,132 | 0.52 | 0.48 | −0.038 (−0.085 to +0.003) |

On these regions the probe with Borzoi is 0.18 above the detector for accessible chromatin, 0.12 below it for start sites, and not resolved for enhancer candidates. Borzoi still saw the rest of the mouse genome, with its repeats and gene families. What this check rules out is memory of the regions scored.

The same holds in human. Of the 45 test blocks, 7 touch no training input of Borzoi (12,600 tiles). On them the probe with Borzoi exceeds the detector for distal accessible chromatin by +0.333 (+0.217 to +0.415), against +0.301 on all tiles. For enhancer candidates it is level with the detector (+0.032, −0.035 to +0.113).

Far from mammals the track model brings no consistent gain. In *Dimorphilus* and *Oikopleura* the probe with Borzoi is below the detector by 0.23 and 0.12 for start sites. For distal accessible chromatin it differs from the detector by +0.057 (+0.020 to +0.104) in *Dimorphilus* and −0.064 (−0.076 to −0.049) in *Oikopleura*.

## 5. AlphaGenome with its mouse setting

**Would AlphaGenome do better outside human with its mouse setting? No. The mouse setting is no better on the leave-one-out species and slightly worse on the independent test species.**

AlphaGenome takes the organism as an input, human or mouse, and every other AlphaGenome number in these documents uses the human setting. Probes were trained on the vectors of each setting, on tiles of the other species, and compared. Human and mouse are left out, since AlphaGenome was trained on both. Each cell is the mean difference in AP, mouse setting minus human setting.

| Mouse setting minus human setting | Leave-one-out (6) | Independent (3) |
| --- | ---: | ---: |
| start sites | −0.005 (−0.014 to +0.010) | −0.021 (−0.040 to −0.003) |
| accessible, distal | −0.002 (−0.011 to +0.006) | −0.028 (−0.038 to −0.016) |
| enhancer candidates | +0.007 (−0.001 to +0.015) | −0.007 (−0.031 to +0.013) (cattle only) |

No difference is resolved on the six leave-one-out species. On the independent test species the mouse setting is 0.02 to 0.03 lower for start sites and accessible chromatin.
