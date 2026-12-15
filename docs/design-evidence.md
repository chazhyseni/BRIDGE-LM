# Evidence behind the design

This page answers which measurements support BRIDGE-LM's design choices; use the question index to find a decision, then compare results within its stated setting and fitting recipe. **What was scored.** Frozen probes, fine-tuned detectors and score combinations were tested on sampled reference windows, genome tiles or chromosome calls, as specified below. Labels identify promoters, accessible chromatin or enhancer candidates; enhancer-candidate labels are not measurements of enhancer activity. The bundled recipe uses layer-13 GENERator with flanking sequence; frozen-probe evidence and bundled-detector accuracy are separate measurements.
- [Which layer and pooling?](design-evidence-encoders.md#which-layer-and-pooling) Layer-13 last-token pooling improved sampled frozen-probe promoter AP over final-layer mean pooling.
- [Does a hidden layer help?](design-evidence-encoders.md#does-a-hidden-layer-help) Mean precision changes were mixed, paired intervals were not retained, and honeybee AUROC fell.
- [What does assay pre-training contribute?](design-evidence-encoders.md#what-does-assay-pre-training-contribute) Direct Borzoi assay scores already rank the measured amniote elements well.
- [Which encoders lead the region benchmark?](design-evidence-encoders.md#which-encoders-lead-the-region-benchmark) Winners vary by target and species; joining GENERator with Borzoi improves mean AUROC.
- [Do larger or alternative encoders help?](design-evidence-encoders.md#do-larger-or-alternative-encoders-help) Larger models gave small mean AUROC gains; the alternative frozen encoders below did not improve mean promoter AP.
- [Do Evo 2 and AlphaGenome help on genome tiles?](design-evidence-encoders.md#do-evo-2-and-alphagenome-help-on-genome-tiles) Evo 2 depends on layer choice; AlphaGenome beats Borzoi in full-tile mean AP, but does not generally beat the fine-tuned detector.
- [Fine-tuning or a frozen probe?](#fine-tuning-or-a-frozen-probe) Earlier fine-tuned recipes improved promoter ranking in the pilot and larger sampled-window run.
- [How much flanking sequence?](#how-much-flanking-sequence) Adding the bundled flank length improved start-site AP in every tested species.
- [Would more training windows help?](#would-more-training-windows-help) The tested larger tile tables gave no resolved start-site or cattle enhancer-candidate AP gain.
- [Do recipe or table changes raise distal accuracy?](#do-recipe-or-table-changes-raise-distal-accuracy) No tested change gave a resolved accessibility gain in both rat and cattle.
- [Do related training species help?](#do-related-training-species-help) Adding grass relatives improved frozen grass probes.
- [Does plant-specific pre-training help?](#does-plant-specific-pre-training-help) PlantCaduceus exceeded the compared frozen GENERator probes in the plant-only tests.
- [Can a few target-species labels help?](#can-a-few-target-species-labels-help) Adaptation improved many, but not all, transferred probes.
- [Joined encoders or averaged ranks?](#joined-encoders-or-averaged-ranks) Joined features remained competitive; rank averaging did not generally replace a strong single probe.
- [Fine-tuned scores with track probes?](#fine-tuned-scores-with-track-probes) Rank averaging helped some mammalian groups but reduced precision in the measured non-mammalian groups.
- [Can labels choose better weights?](#can-labels-choose-better-weights) Same-label weight selection raised AP, with optimistic evaluation bias.
- [Which threshold transfers?](#which-threshold-transfers) Stored thresholds can call implausibly much sequence; calibrate on the scanned genome.
- [Should repeats be filtered?](#should-repeats-be-filtered) Filtering helped Borzoi promoter calls but not consistently fine-tuned GENERator.
- [What do calls add to annotation?](#what-do-calls-add-to-annotation) Promoter calls recovered fewer reference starts; accessibility calls found additional distal reference regions.
- [How uncertain are ranking differences?](#how-uncertain-are-ranking-differences) Small single-species differences often remain unresolved.
- [Do enhancer-candidate scores distinguish accessible chromatin?](#do-enhancer-candidate-scores-distinguish-accessible-chromatin) Separation was modest; a separate mouse scan supports subtracting promoter calls from accessibility calls.
- [What does GENEB tell us?](#what-does-geneb-tell-us) It informs within-task encoder selection, a different question from transfer or genome calls.
- [What does scanning cost?](#what-does-scanning-cost) Dense-trunk scoring was faster in the measured workload; bundled fine-tuned timings were not measured here.
- [What remains unexplained?](#what-remains-unexplained) The mechanisms behind the measured differences remain open.

## How to read this file

Four settings answer different questions; their populations and fitting recipes set the meaning of each number.
- **Sampled ranking:** up to 500 positive windows and 1,500 uniformly drawn background windows per species; 15 species for promoters, 8 for accessible chromatin and 6 for enhancer candidates. The grass accessibility extension has 12 species. Reweighting to 1% positives gives random AP 0.01. Test species supply no fitting windows except in target-label adaptation.
- **Genome tiles:** non-overlapping 500 bp scored windows, called tiles, at the scored population's own positive share. Chromosome assemblies use randomly placed test blocks; budding yeast and *Candida albicans* are tiled whole. Scaffold assemblies use every sequence of at least 100 kb, tiled whole. See [lattice sampling](protocol.md#blocks-tiles-and-lattices) for subsets and exclusions.
- **Chromosome scans:** merged calls in selected chromosomes or regions, at their reference coverage and calling threshold. Ranking measures describe neither merged calls nor their boundaries.
- **GENEB:** external within-task classification, rather than a species-transfer test. Average precision, **AP**, summarises the precision–recall curve on a scale of 0 to 1; higher is better. **Top-1% precision** is the positive fraction among the highest-scoring 1% of windows after Sampled-ranking reweighting, also on a scale of 0 to 1 with higher better and random precision 0.01. It differs from **top-ranked share**: of the N highest-scoring tiles, where N is the number of tiles labelled positive, the percentage labelled positive; random ranking gives the percentage of all scored tiles labelled positive. **AUROC** measures how often a random positive outranks a random background window; higher is better on a scale of 0 to 1. **Call precision** is the fraction of calls matching the reference; **recall** is the fraction of reference elements found, both on a scale of 0 to 1 with higher better. Parentheses below contain only 95% intervals; other intervals are labelled “reported interval”. “Resolved” means the 95% interval excludes zero. Missing values use “not measured”, “no reference” or “not applicable”; see the [glossary](glossary.md).

**Selection and exposure.** Every Sampled-ranking species informed read-out selection; mouse, thale cress, *Arabidopsis thaliana*, and fruit fly, *Drosophila melanogaster*, also informed fine-tuning settings. Fitting exclusion therefore differs from independent design selection. Genome-tile results use refitted detectors excluding each of the eight [cross-validation species](glossary.md#leave-one-out-species) and its fold partner, and bundled fine-tuned files on the other six. The independent test species are cattle, sea anemone, *Nematostella vectensis*, and *Candida*; the species absent from pre-training are *Dimorphilus*, *Oikopleura* and *Klebsormidium*. Track-model human/mouse assay exposure is stated beside the relevant experiment. **Probe recipes.** Read-out, track-feature, training-relative and alternative-encoder Sampled-ranking tests use a fixed linear fit on precomputed vectors; see the [recipe and region benchmark](protocol.md#sampled-ranking-and-region-benchmark). Genome-tile GENERator probes use layer 13, last-token pooling and fixed-recipe AdamW fitting. Bundled `*-generator` and `*-generator-borzoi` probes instead use final-layer mean pooling and package logistic regression; these constructions are not interchangeable. Package `bridge train` and `bridge crossval` fit logistic regression to convergence. Package-command AP can differ from fixed-recipe AP by up to 0.19 within one species: chicken promoter AP was 0.77 against 0.58. See [probe reproducibility](reference-detectors.md#reproducing).

## Which encoder and read-out?

Layer-13 last-token GENERator is supported by the sampled promoter probes and a separate fine-tuning pilot; frozen encoder choice also depends on target and species. The comparisons are on their own page: [which encoder and read-out](design-evidence-encoders.md).

## Why fine-tune, and with how much context and data?

The tested recipe uses fine-tuning and 500 bp flanks; separate experiments support those choices and test larger tables.

### Fine-tuning or a frozen probe?

Fine-tuning improved promoter AP in the three-species pilot. **Setting:** Sampled ranking; centred 500 bp reference windows without flanks, in the three setting-selection species, rather than bundled tile-trained files. Rank-16 adapters on GENERator-v2 1.2B attention projections and a linear output trained for 3 epochs. Fine-tuning chose the best validation-AUROC checkpoint using a random 5% of non-target rows; frozen probes held out a validation species and selected weight decay by validation loss. The convolutional control used the same window pool for at least 12 epochs, not 3.

| Pilot construction | Mouse promoter AP ↑ | *Arabidopsis* promoter AP ↑ | Fly promoter AP ↑ |
| --- | ---: | ---: | ---: |
| GENERator frozen, final mean | 0.66 | 0.36 | 0.05 |
| GENERator frozen, layer-13 last token | 0.73 | 0.54 | 0.17 |
| GENERator fine-tuned, layer-13 last token | 0.81 | 0.68 | 0.43 |
| GENERator fine-tuned, all 26 layers, mean | 0.80 | 0.62 | 0.43 |
| Nucleotide Transformer v2 500M, fine-tuned | 0.76 | 0.32 | 0.21 |
| Convolutional network, no pre-training | 0.58 | 0.03 | 0.02 |

The truncated last-token model is numerically similar to or above full-depth mean pooling here; both depth and pooling change, and no interval was reported, so a general absence of accuracy loss is not established. Fitting and validation also differ between frozen and fine-tuned recipes; the convolutional comparison changes architecture and pre-training jointly.

#### Does the larger sampled run support fine-tuning?

Fine-tuning ranked promoters best in 14 species in the full run, whose measure is top-1% precision rather than AP. **Setting:** Sampled ranking; 15 species, adding twelve to the pilot; frozen final-layer-mean GENERator fitted with package logistic regression versus the 3-epoch no-flank layer-13 fine-tuned detector. Each cell below is top-1% precision.

| Promoter population | Frozen-probe top-1% precision ↑ | Fine-tuned-detector top-1% precision ↑ |
| --- | ---: | ---: |
| All species, mean | 0.38 | 0.53 |
| Zebrafish | 0.46 | 0.72 |
| Fly | 0.16 | 0.46 |
| Fission yeast | 0.17 | 0.39 |
| *Plasmodium* | 0.01 | 0.08 |

The larger comparison changes fitting and read-out; the pilot also changes validation splits. *Plasmodium* remains poor.

#### Does fine-tuning improve sampled accessibility?

Fine-tuning raised accessibility AP in the pilot, while mammalian top-1% precision in the full run remained below Borzoi's. **Setting:** Sampled ranking; pilot AP excludes grasses; full-run precision uses human, mouse and rat. These are centred-window no-flank folds, separate from bundled 2-epoch genome-tile detectors in [results](results.md).

| Population | Measure | Frozen GENERator, stated measure | Fine-tuned GENERator, stated measure | GENERator+Borzoi in pilot; Borzoi alone in full run, stated measure | GENERator+AlphaGenome, stated measure |
| --- | --- | ---: | ---: | ---: | ---: |
| Mouse, pilot | AP ↑ | 0.21 | 0.34 | 0.68 | 0.79 |
| *Arabidopsis*, pilot | AP ↑ | 0.02 | 0.08 | not measured | not measured |
| Fly, pilot | AP ↑ | 0.04 | 0.09 | not measured | not measured |
| Human, mouse, rat, full run | Minimum species top-1% precision ↑ | not measured | 0.24 | 0.40 | not measured |
| Human, mouse, rat, full run | Maximum species top-1% precision ↑ | not measured | 0.34 | 0.46 | not measured |

The pilot reference is GENERator joined with Borzoi or AlphaGenome; the full-run reference is the frozen Borzoi trunk. The fine-tuned mouse pilot is below both joined references.

### How much flanking sequence?

Adding 500 bp flanks improved start-site AP in all fourteen tested species. **Setting:** Genome tiles; 2-epoch detectors from the same sampled central tiles; bundled `flank=500` reads up to 500 bp either side of a 500 bp tile. Cross-validation fits exclude species and fold partner; the other six species supply no fitting labels. Differences below are AP with 500 bp flanks minus AP for the tile alone; positive favours flanks.

| Target | Test population | AP: flanks minus tile alone | Reported interval |
| --- | --- | ---: | --- |
| Start sites | Cross-validation species | +0.134 | +0.124 to +0.145 |
| Start sites | Independent test species | +0.149 | +0.122 to +0.175 |
| Start sites | Species absent from pre-training | +0.163 | +0.155 to +0.170 |
| Distal accessibility | Cross-validation species | +0.062 | +0.047 to +0.077 |
| Distal accessibility | Independent test species | +0.026 | +0.011 to +0.038 |
| Distal accessibility | Species absent from pre-training | +0.008 | −0.001 to +0.018 |
| Distal enhancer candidates | Cross-validation species | +0.073 | +0.059 to +0.085 |
| Distal enhancer candidates | Cattle only | +0.060 | +0.032 to +0.086 |
| Distal enhancer candidates | Species absent from pre-training | no reference | no reference |

Sequence de-duplication after extension retains slightly different rows: the flanked human+fly promoter fold has two more training negatives, and the rat+*Arabidopsis* enhancer fold one more. Enhancer-candidate AP fell from 0.65 to 0.52 in human and 0.85 to 0.71 in fly. Predicted genes add +0.012 AP to the flanked detector versus +0.095 to tile-only in cross-validation under the [non-nested combiner protocol](protocol.md#training-and-selection). Independent-species results informed flank choice because both settings were scored there; they are fitting-independent, not blind selection tests.

#### Do still longer flanks help?

The 2,000 bp/3-epoch recipe improved several distal AP estimates and took about three times as long. **Setting:** Genome tiles; one fold excludes rat and *Arabidopsis*, and cattle supplies no fitting labels. The comparison changes both flank length and training duration: AP for 2,000 bp flanks at 3 epochs minus AP for 500 bp flanks at 2 epochs; positive favours the longer recipe.

| Target | Species | AP: longer recipe minus shorter recipe | Reported interval |
| --- | --- | ---: | --- |
| Distal accessibility | Rat | +0.022 | +0.009 to +0.036 |
| Distal accessibility | *Arabidopsis* | +0.022 | +0.007 to +0.033 |
| Distal accessibility | Cattle | +0.046 | +0.021 to +0.069 |
| Distal enhancer candidates | Rat | +0.035 | +0.024 to +0.046 |
| Distal enhancer candidates | *Arabidopsis* | +0.098 | +0.056 to +0.147 |
| Distal enhancer candidates | Cattle | +0.015 | −0.007 to +0.039 |

The 2,000 bp recipe is not bundled; start sites and other species were not measured. The epoch difference prevents attributing the change to flanks alone. A separate 500 bp run searched 4 epochs and restored the best validation-AP checkpoint rather than testing the final 4-epoch state; it does not remove this confounding.

### Would more training windows help?

Larger tile tables gave no resolved start-site or cattle enhancer-candidate AP gain, so they were not adopted. **Setting:** Genome tiles; tile-only detectors, not bundled flank-500 files; up to 30,000 rather than 3,000 positives per species supplied 3× the promoter examples and 8× the enhancer-candidate examples. Positive AP differences favour larger tables.

| Target | Test population | AP: larger minus original tables | Reported interval |
| --- | --- | ---: | --- |
| Start sites | Six species outside fitting | +0.001 | −0.006 to +0.008 |
| Enhancer candidates | Cattle | −0.014 | −0.040 to +0.008 |
| Accessible chromatin | not measured | not measured | not measured |

In a separate Sampled-ranking frozen GENERator+Borzoi test, halving training windows changed mean top-1% promoter precision from 0.38 to 0.36 and accessibility precision from 0.24 to 0.25. Neither test establishes that extra data cannot help the bundled flanked detector.

### Do recipe or table changes raise distal accuracy?

No tested change produced a resolved distal-accessibility AP gain in both rat and cattle. **Setting:** Genome tiles; one detector fold excludes rat and *Arabidopsis*, uses mouse validation, and receives no cattle fitting labels. The accessibility reference is a new 2-epoch flank-500 baseline fit, not the bundled file: AP 0.277 in rat and 0.286 in cattle. Cells give paired-bootstrap mean AP differences from [`lablate.py`](../scripts/lattice/lablate.py); positive favours the changed recipe.

| Changed recipe versus new baseline | Rat AP: changed minus baseline | Rat 95% interval | Cattle AP: changed minus baseline | Cattle 95% interval |
| --- | ---: | --- | ---: | --- |
| Search 4 epochs; restore best validation AP, versus final 2-epoch state | +0.006 | (−0.002 to +0.015) | +0.004 | (−0.009 to +0.018) |
| Adapter rank 64, alpha 128, versus rank 16, alpha 32 | −0.004 | (−0.014 to +0.006) | −0.001 | (−0.016 to +0.010) |
| MLP adapters added to attention adapters | +0.005 | (−0.006 to +0.015) | −0.001 | (−0.012 to +0.011) |
| Resampled tables restricted to distal tiles where starts are available | −0.012 | (−0.022 to −0.001) | −0.043 | (−0.066 to −0.022) |
| Distal tables; half the negatives G+C-matched; original baseline reference | −0.027 | (−0.043 to −0.011) | −0.071 | (−0.113 to −0.030) |
| Original tables; vertebrate fitting species only | +0.016 | (+0.008 to +0.024) | −0.012 | (−0.026 to +0.004) |
| Vertebrate-only distal matched-negative tables, up to 10,000 positives per species | −0.007 | (−0.024 to +0.009) | −0.059 | (−0.101 to −0.018) |

Among negative-labelled distal rat tiles, accessibility-score Spearman correlation with G+C was 0.76 for baseline and 0.63 for distal matched-negative tables. That joint change lowered AP, without separating biological signal from a shortcut. One fold cannot establish that adapter size, training length or checkpoint choice cannot limit accuracy; the combined recipe's bundled-detector accuracy in other species was not measured.

The enhancer-candidate comparisons use different reference constructions in rat and cattle. **Setting:** Genome tiles; enhancer-candidate AP, changed recipe minus named reference; positive favours the change. Rat uses the matching fold; cattle uses the bundled file, whose training exclusions also differ, including *Arabidopsis* and mouse.

| Changed recipe | Species | Reference | AP: changed minus reference | Reported interval |
| --- | --- | --- | ---: | --- |
| Distal tables, half the negatives G+C-matched | Rat | Matching fold | +0.003 | −0.021 to +0.026 |
| Distal tables, half the negatives G+C-matched | Cattle | Bundled file | −0.065 | −0.119 to −0.014 |
| Original tables, vertebrates only | Rat | Matching fold | +0.005 | −0.002 to +0.011 |
| Original tables, vertebrates only | Cattle | Bundled file | −0.002 | −0.026 to +0.020 |

These enhancer results do not isolate negative matching or species restriction.

## Which species should supply the labels?

Labelled relatives and target-label adaptation helped the tested frozen probes; the evidence does not establish an optimal panel or guarantee improvement.

### Do related training species help?

Adding grass relatives improved frozen grass accessibility probes. **Setting:** Sampled ranking grass extension; frozen GENERator-v2 1.2B; accessibility AP. The original eight-species panel is human, mouse, rat, zebrafish, fly, *C. elegans*, budding yeast and *Arabidopsis*. Added PlantDeepSEA peaks use the same element definitions for maize, sorghum, *Setaria italica* and *Brachypodium distachyon*. Each test grass is excluded from fitting; source-panel membership is distinct from the protocol's validation exclusions.

| Available source panel, test grass excluded | Maize AP ↑ | Sorghum AP ↑ | *Setaria* AP ↑ | *Brachypodium* AP ↑ |
| --- | ---: | ---: | ---: | ---: |
| Original eight species | 0.03 | 0.08 | 0.07 | 0.05 |
| Original eight and the other three grasses | 0.26 | 0.46 | 0.26 | 0.21 |

The grass gain exceeds the measured read-out changes in that panel; *Arabidopsis* changed from 0.02 to 0.07, while zebrafish and *C. elegans*, which gained no close relative, changed by 0.04 to 0.06. Bundled `open_chromatin-generator-ft` uses genome tiles from the grass source genomes, not these centred-window probe tables; other bundled accessibility probes retain the original eight-species panel with recorded validation/test exclusions.

Removing distant species gave no consistent gain for the tested frozen pre-trained encoders. In the Sampled-ranking region benchmark, mammal-only, vertebrate-only and non-vertebrate-only fitting were compared with every-other-species fitting on identical held-out species. Mammal-only k-mer fitting raised mammalian accessibility/enhancer-candidate AUROC by 0.06 to 0.10; DNABERT-2, GENERator-v2 1.2B and Borzoi mean changes ranged from −0.02 to +0.04. The separate grass extension gave four- to eight-fold AP gains; neither experiment establishes an optimal fine-tuning panel.
<a id="taxon-matched-pre-training"></a>

### Does plant-specific pre-training help?

PlantCaduceus frozen probes exceeded the compared frozen final-layer-mean GENERator probes in every plant test below. **Setting:** Sampled ranking; fixed-recipe plant-only probes at 1% positives, random AP 0.01. Accessibility fits use two other grasses and a third for validation when testing a grass; *Arabidopsis* uses three grasses and a fourth for validation. Promoter fits use the one other plant, with a random 20% validation subset from that plant.

| Target | Held-out plant | Fitting/validation plants | `plantcaduceus-l32` AP ↑ | `generator-v2-1.2b` AP ↑ | `generator-v2-3b` AP ↑ |
| --- | --- | --- | ---: | ---: | ---: |
| Accessible chromatin | Maize | Two other grasses fit; third validates | 0.57 | 0.37 | 0.36 |
| Accessible chromatin | Sorghum | Two other grasses fit; third validates | 0.55 | 0.48 | 0.46 |
| Accessible chromatin | *Setaria* | Two other grasses fit; third validates | 0.47 | 0.37 | 0.33 |
| Accessible chromatin | *Brachypodium* | Two other grasses fit; third validates | 0.39 | 0.14 | 0.17 |
| Accessible chromatin | *Arabidopsis* | Three grasses fit; fourth validates | 0.15 | 0.06 | 0.07 |
| Promoters | *Arabidopsis* | Maize fitting and validation rows | 0.53 | 0.23 | 0.29 |
| Promoters | Maize | *Arabidopsis* fitting and validation rows | 0.73 | 0.23 | 0.33 |

PlantCaduceus has 225M parameters; the compared GENERator models are five and thirteen times its size. Its grass accessibility AP of 0.39 to 0.57 overlaps fine-tuned GENERator's 0.39 to 0.55, without establishing equivalence. Promoter AP was 0.73 versus fine-tuned GENERator's 0.65 in maize and 0.53 versus 0.60 in *Arabidopsis*.

Architecture, scale and pre-training corpus differ, so these tests do not isolate taxon matching. The fine-tuned comparison also changes fitting species and recipe. PlantCaduceus was not fine-tuned; bundled-detector performance, fine-tuned PlantCaduceus accuracy and transfer outside the tested plants were not measured.

### Can a few target-species labels help?

Adaptation improved many, but not all, transferred probes, with more improvements at larger target-label budgets. **Setting:** Sampled ranking; package probe fitting, not fixed AdamW or bundled fine-tuned adaptation. Half the target windows are held out for testing. From the remaining half, k positives and 3k background windows are drawn three times, then split two thirds for fitting and the rest for threshold selection. Available positives below are before that split. A fresh probe is newly fitted on the same target labels with the encoder unchanged.

The 22 cases are GENERator+Borzoi promoters in honeybee, fly, mouse, zebrafish, *Arabidopsis*, maize, budding yeast and *Plasmodium*; accessibility in zebrafish, fly, mouse, *C. elegans*, *Arabidopsis* and budding yeast; enhancer candidates in zebrafish, mouse, fly and *C. elegans*; and GENERator-3B promoters in honeybee, fly, *Arabidopsis* and maize.

Adaptation more often improves than worsens AP relative to the unchanged transferred probe at each budget.

| Target positives available | Median AP: adapted minus transfer | Minimum case AP change | Maximum case AP change |
| --- | ---: | ---: | ---: |
| 8 | +0.002 | −0.13 | +0.14 |
| 32 | +0.05 | −0.003 | +0.22 |
| 128 | +0.12 | −0.01 | +0.38 |

AP changes are averaged over the three draws, then summarised across cases; positive favours adaptation. Case extrema are not intervals.

More cases improve than worsen at every budget; “equal” means within ±0.005 AP of the unchanged transferred probe.

| Target positives available | AP gain above +0.005, cases | AP change within ±0.005, cases | AP change below −0.005, cases |
| --- | ---: | ---: | ---: |
| 8 | 10 | 10 | 2 |
| 32 | 19 | 3 | 0 |
| 128 | 21 | 0 | 1 |

Adaptation also matches or exceeds a fresh target-only probe within the stated tolerance in many cases.

| Target positives available | Cases with adapted AP at least fresh AP minus 0.005, count |
| --- | ---: |
| 8 | 19 |
| 32 | 14 |
| 128 | 16 |

The denominator is 22 cases for each row. At 0, 32 and 128 labelled elements, honeybee promoter AP was 0.10, 0.30 and 0.45; maize promoter AP was 0.22, 0.27 and 0.42; zebrafish accessibility AP was 0.09, 0.25 and 0.33. The command warns below 30 positive examples; improvement is not guaranteed. See [adaptation methodology](methodology.md).

## What is worth combining?

Joined features can help, but no averaged detector is bundled; weights chosen using target labels are a label-informed method.

### Joined encoders or averaged ranks?

Joined representations remained competitive; rank averaging did not generally replace a strong single probe. **Setting:** Sampled ranking; fixed-recipe mean AP over each feature's panel; no test-species fitting labels. Joining concatenates vectors under one probe; rank averaging combines fitted probes using their ranks on test-species windows. The “single reference” is layer-13 GENERator for promoters and AlphaGenome for accessibility and enhancer candidates, rather than one universal encoder.

| Target and single-reference probe | Single-reference mean AP ↑ | GENERator+AlphaGenome joined mean AP ↑ | GENERator+Borzoi+AlphaGenome mean-rank, mean AP ↑ |
| --- | ---: | ---: | ---: |
| Promoters; layer-13 GENERator | 0.46 | 0.47 | 0.44 |
| Accessibility; AlphaGenome | 0.28 | 0.32 | 0.27 |
| Enhancer candidates; AlphaGenome | 0.29 | 0.28 | 0.26 |

Neither averaging scheme over the larger probe set reaches those target-specific single-reference means.

| Target | Mean-rank of 11 probes, mean AP ↑ | Agreement-weighted 11 probes, mean AP ↑ |
| --- | ---: | ---: |
| Promoters | 0.35 | 0.33 |
| Accessible chromatin | 0.20 | 0.19 |
| Enhancer candidates | 0.17 | 0.16 |

The three-probe mean exceeded its best component's promoter AP in human, 0.66 to 0.71; rat, 0.83 to 0.85; and zebrafish, 0.62 to 0.68. It fell below the best component in *Arabidopsis*, 0.54 to 0.43, and fly, 0.17 to 0.09, where track models are near random. Mutual-agreement weights, following Parisi et al., *PNAS* 2014, were nearly uniform and highest for weak probes; agreement did not identify the most capable model.

### Fine-tuned scores with track probes?

Rank averaging helped some mammalian groups but did not generally improve on fine-tuning alone. **Setting:** Sampled ranking; mean top-1% precision, not AP. Fine-tuned GENERator scores use 3-epoch centred-window no-flank folds, not bundled tile-trained detectors; track probes use the fixed recipe. Human/mouse track-model assay exposure remains relevant.

| Target | Test group | Fine-tuned GENERator top-1% precision ↑ | AlphaGenome-probe top-1% precision ↑ | Mean-rank GENERator + AlphaGenome top-1% precision ↑ | Mean-rank GENERator + Borzoi + AlphaGenome top-1% precision ↑ |
| --- | --- | ---: | ---: | ---: | ---: |
| Promoters | Human, mouse, rat | 0.70 | 0.70 | 0.78 | 0.76 |
| Promoters | Macaque, dog, chicken, zebrafish | 0.75 | 0.59 | 0.72 | 0.67 |
| Promoters | Eight non-vertebrates | 0.36 | 0.09 | 0.27 | 0.22 |
| Accessible chromatin | Human, mouse | 0.29 | 0.66 | 0.54 | 0.57 |
| Accessible chromatin | Rat | 0.27 | 0.39 | 0.43 | 0.47 |
| Accessible chromatin | Five non-mammals | 0.24 | 0.08 | 0.18 | 0.16 |
| Enhancer candidates | Human, mouse | 0.24 | 0.55 | 0.47 | 0.50 |
| Enhancer candidates | Rat | 0.23 | 0.42 | 0.41 | 0.46 |
| Enhancer candidates | Three non-mammals | 0.16 | 0.05 | 0.14 | 0.11 |

Paired resampling uses identical windows and 95% intervals. Mean-rank GENERator + AlphaGenome minus fine-tuning alone raised mean promoter precision in human, mouse and rat by 0.08 (0.01 to 0.13), with no resolved single-species difference, and lowered it in the other twelve species by 0.07 (0.04 to 0.10). Rat accessibility's three-way mean exceeds the best single detector by an unresolved 0.05 (−0.07 to 0.12); outside mammals, averaging lowered accessibility precision from fine-tuning alone by 0.08 (0.06 to 0.11).

Grass comparisons use AP rather than precision and were not resampled: PlantCaduceus AP was 0.34 to 0.53, versus 0.27 to 0.53 joined with GENERator and 0.27 to 0.49 rank-averaged with a GENERator probe.

### Can labels choose better weights?

Choosing weights on the evaluation labels raised AP, but those gains are optimistically biased rather than transfer evidence. **Setting:** Sampled ranking; better component of a centred-window no-flank fine-tuned GENERator detector and the named frozen track probe, versus their best same-label rank-averaging grid result. Weights run from 0 to 1 in steps of 0.1.

| Target | Track probe | Better-component mean AP ↑ | Best same-label grid mean AP ↑ |
| --- | --- | ---: | ---: |
| Promoters | AlphaGenome or Borzoi; track-probe choice not distinguished in this summary | 0.53 | 0.56 |
| Accessible chromatin | AlphaGenome | 0.36 | 0.38 |
| Accessible chromatin | Borzoi | 0.31 | 0.36 |
| Enhancer candidates | AlphaGenome | 0.33 | 0.35 |
| Enhancer candidates | Borzoi | 0.25 | 0.31 |

Grass gains were at most 0.01. The same-label grid is neither an independent test nor a mathematical upper bound; its weights were not adopted for unlabelled transfer. This tests that grid, not other combinations or bundled detectors.

## How should scores become calls?

Calibrate thresholds on the scanned genome and assess repeat filtering separately for each detector. **Scan scope:** all calling experiments below use centred-window probes or earlier centred-window no-flank fine-tuned detectors. Bundled genome-tile flank-500 call accuracy, thresholds, repeat filtering and annotation complementarity were not established by these tests. Accessibility calls minus promoter calls test an enhancer-candidate heuristic on one mouse reference, not enhancer activity.

### Which threshold transfers?

A stored threshold can call implausibly much sequence after transfer; calibrate the score distribution on the target genome. **Setting:** Chromosome scans and separate Sampled-ranking reference scores. The fixed-recipe final-layer-mean GENERator+Borzoi promoter probe has mean AUROC 0.91 over 15 species and AP 0.40 at 1% positives, distinct from frozen layer-13 or bundled fine-tuned models. With 99% background, AUROC does not describe the background tail. Window call fractions and merged reference base coverage have different denominators.

| Region or detector | Quantity | Reported value |
| --- | --- | ---: |
| Mouse chromosome 19 | Reference promoter base coverage, % | 0.6% |
| Fly arm 2L | Reference promoter base coverage, % | 6% |
| *Arabidopsis* chromosome 4 | Reference promoter base coverage, % | 9% |
| Mouse chromosome 19 | Reference accessibility base coverage, % | 2% |
| Fly arm 2L | Reference accessibility base coverage, % | 7% |
| *Arabidopsis* chromosome 4 | Reference accessibility base coverage, % | 16% |
| Fly-excluding k-mer promoter detector, stored threshold, fly 2L | Calls, count | 2,386 |
| Same k-mer scan | Base-pair precision ↑ | 0.06 |
| Same k-mer scan | Median boundary error, kb, lower is better | 6.8 |

At 1% call fraction, measured compact-genome scans miss most elements; reference base coverage motivates considering a larger window fraction without determining it, because support and merging form calls. Stored GENERator accessibility thresholds called 36% to 49% of a 6 Mb fly region, and k-mer calls merged over most of the arm; scans report called sequence fraction and warn above 25%.

Target-excluding frozen GENERator promoter scans with `--call-fraction 0.05` on 6 Mb of *Arabidopsis* chromosome 4 gave call precision of 75% to 80%, versus Sampled-ranking top-1% precision 0.36. On 6 Mb of fly 2L, call precision was 47% to 59%, versus sampled precision 0.16. These examples support calibration, not a universal best fraction; see [scan settings](reference-detectors.md).

### Should repeats be filtered?

Repeat filtering helped Borzoi promoter calls but had no consistent benefit for fine-tuned GENERator. **Setting:** Chromosome scans; filters remove calls after scanning or mask windows before scoring, as named. Both exclude items with more than half their sequence soft-masked; soft-masking marks repetitive sequence. Precision and recall below are element measures.

| Detector, region and filter stage | Target and threshold | Precision before ↑ | Precision after ↑ | Recall before ↑ | Recall after ↑ |
| --- | --- | ---: | ---: | ---: | ---: |
| Borzoi, mouse chr19, post-call filter | Promoters, stored | 0.56 | 0.76 | 0.69 | 0.68 |
| Borzoi, mouse chr19, post-call filter | Promoters, `--call-fraction 0.01` | 0.49 | 0.68 | 0.73 | 0.72 |
| Borzoi, mouse chr19, post-call filter | Accessible chromatin, stored | 0.53 | 0.56 | 0.49 | 0.45 |
| K-mer, mouse chr19, window mask `--max-masked-fraction 0.5` | Promoters, stored | 0.40 | 0.50 | 0.53 | 0.53 |
| K-mer, mouse chr19, same window mask | Promoters, `--call-fraction 0.01` | 0.38 | 0.54 | 0.55 | 0.50 |
| K-mer, rat chr20, same window mask | Promoters | 0.20 | 0.24 | not measured | not measured |
| K-mer, rat chr20, same window mask | Accessible chromatin | 0.15 | 0.17 | not measured | not measured |
| Fine-tuned GENERator, quarter mouse chr19, same window mask | Promoters, `--call-fraction 0.01` | 0.34 | 0.38 | not measured | not measured |
| Fine-tuned GENERator, quarter mouse chr19, same window mask | Promoters, stored | 0.77 | 0.68 | not measured | not measured |
| Fine-tuned GENERator, quarter mouse chr19, same window mask | Accessible chromatin, `--call-fraction 0.01` | 0.54 | 0.51 | not measured | not measured |
| Fine-tuned GENERator, quarter mouse chr19, same window mask | Accessible chromatin, stored | 0.49 | 0.42 | not measured | not measured |

Borzoi mouse promoter calls fell from 831 to 603. The cost includes losing repeat-derived reference elements: 3% of reference promoters and 13% of reference accessible chromatin in that comparison. Mouse Borzoi promoter calls matched EPDnew in 56% of cases, with another 10% matching RefSeq starts or ENCODE elements absent from EPDnew; `bridge evaluate-calls --also NAME=BED` reports these tiers separately.

Among the remaining third, three quarters, 202 of 273, lay in L1 elements; 186 were in young L1Md_T, _A and _F families. Median divergence was 3% versus 19% for all chromosome repeats. Young-L1 calls were 23% to 39% of mouse Borzoi-based promoter calls, 36% to 39% for GENERator+Borzoi, and none for GENERator alone. Full-length L1 has a promoter at its 5′ end, but these calls' activity was not tested; fine-tuned GENERator does not produce these L1 calls.

### What do calls add to annotation?

Promoter detector calls recovered fewer EPDnew reference starts than annotation-centred calls in these scans. **Setting:** Chromosome scans; earlier centred-window no-flank fine-tuned GENERator promoter detectors versus intervals extending 250 bp either side of transcript starts. Annotation is RefSeq for mouse/fly and RefSeq on TAIR10.1 for *Arabidopsis*; both methods are evaluated against EPDnew. Precision and recall are element fractions.

| Region | Call source and threshold | Element precision ↑ | Element recall ↑ |
| --- | --- | ---: | ---: |
| Mouse chr19 | Annotation-centred | 0.74 | 0.80 |
| Mouse chr19 | Fine-tuned GENERator, stored | 0.77 | 0.53 |
| Fly 2L | Annotation-centred | 0.82 | 1.00 |
| Fly 2L | Fine-tuned GENERator, `--call-fraction 0.1` | 0.49 | 0.73 |
| *Arabidopsis* chr4 | Annotation-centred | 0.65 | 0.92 |
| *Arabidopsis* chr4 | Fine-tuned GENERator, `--call-fraction 0.1` | 0.71 | 0.79 |

Away from starts, none of the 12 mouse or 561 fly promoter calls matched the reference; the 207 *Arabidopsis* calls had precision 0.06 and recall 0.01. EPDnew is built around annotated genes and cannot credit unannotated-gene promoters. These transcript-informed annotations were compared, not sequence-predicted gene models; general annotation replacement or complementarity is not established.

Accessibility calls found additional distal reference regions, with detector identity and thresholds varying by species. **Setting:** Chromosome scans; the same annotation-centred baseline against each species' accessibility reference; precision and recall are element fractions.

| Region | Call source and threshold | Element precision ↑ | Element recall ↑ |
| --- | --- | ---: | ---: |
| Mouse chr19 | Annotation-centred | 0.63 | 0.09 |
| Mouse chr19 | Frozen GENERator+Borzoi, stored | 0.65 | 0.47 |
| Fly 2L | Annotation-centred | 0.48 | 0.35 |
| Fly 2L | Fine-tuned GENERator, 5% call fraction | 0.57 | 0.22 |
| *Arabidopsis* chr4 | Annotation-centred | 0.62 | 0.46 |
| *Arabidopsis* chr4 | Fine-tuned GENERator, 5% call fraction | 0.80 | 0.22 |

Away from starts, mouse had 381 calls with precision 0.61 and recall 0.37; fly had 442 with precision 0.52 and recall 0.15; *Arabidopsis* had 165 with precision 0.77 and recall 0.05. Mouse CpG islands alone gave promoter precision 0.61 and recall 0.46. Whole phastCons conserved elements gave precision 0.01 to 0.09; including coding exons makes this a crude baseline, not a test of conservation.

## How uncertain are ranking differences?

Small single-species Sampled-ranking differences often remain unresolved because very few background windows enter the top-ranked fraction. **Setting:** Sampled ranking; resampling fine-tuned windows from species excluded from fitting; top-1% precision. Median 95% interval widths were 0.16 for promoters, 0.13 for accessibility and 0.10 for enhancer candidates; paired-difference median widths were about 0.2 for promoters and 0.12 to 0.16 for the other targets.

With 1,500 background windows, the top-scoring 1% of fine-tuned promoter predictions contained 3 to 14 background windows; precision 0.5 versus 0.9 differs by about six windows. Single-species differences resolve only above roughly 0.06 to 0.10 in this experiment, not at a universal cutoff: use the comparison's paired interval. Single-window resampling and one training run per fold omit window dependence and between-run variation.

## Do enhancer-candidate scores distinguish accessible chromatin?

Separation was modest: the frozen combined probe's mean AUROC against other accessible windows was 0.65, with species values from 0.46 to 0.76. **Setting:** Sampled ranking; frozen final-layer-mean GENERator+Borzoi probes on centred windows with H3K27ac-based labels, distinct from bundled fine-tuned tile tables. Removing negative accessibility windows overlapping sampled promoter windows gave AUROC 0.64; it changed neither positives nor all promoter-proximal negatives. Fine-tuning, longer windows, and final atlas or ENCODE V4 labels were not tested for this contrast.

### Does subtracting promoter calls help in the mouse scan?

Accessibility calls minus promoter calls had higher enhancer-candidate precision at the two measured recall levels. **Setting:** Chromosome scans; quarter of mouse chromosome 19; GENERator+Borzoi probes; element precision at matched recall, with higher better.

| Scoring/calling method | Precision at recall 0.54, stored thresholds ↑ | Precision at recall 0.35, `--call-fraction 0.01` ↑ |
| --- | ---: | ---: |
| Enhancer-candidate probe | 0.20 | 0.25 |
| Accessibility probe calls excluding promoter calls | 0.24 | 0.32 |

This supports [subtracting promoter calls from accessibility calls](usage.md#candidate-enhancers) for these probes on this reference, not filtering enhancer-detector calls by promoter proximity. The reference is not an activity assay; other enhancer-candidate definitions were not tested.
<a id="comparison-with-geneb"></a>

## What does GENEB tell us?

GENEB informs within-task encoder selection; BRIDGE-LM's tests ask about transfer and genome calls. **Setting:** GENEB, Ledneva et al., 2026; probes of 40 frozen DNA models on 100 tasks. Matthews correlation coefficient, MCC, is 1 for perfect classification and 0 at chance, not precision.

| GENEB task | Leading model | MCC ↑ |
| --- | --- | ---: |
| Promoters | GENERator-3B | 0.774 |
| Promoters, next compared model | GENERator-1.2B | 0.768 |
| Enhancer candidates | Enformer | 0.539 |
| Regulatory tasks | Enformer | 0.604 |

Matched comparisons favour multi-species over human-only pre-training, most for accessibility at +0.076 MCC; plant models exceed human models on plant long non-coding RNA by 0.18. With ten labelled examples per class, mean MCC falls from 0.49 to 0.25. These observations concern fresh probe fitting, separate from transferred-probe adaptation; BRIDGE-LM likewise favours GENERator for promoters and track models for mammalian chromatin.

GENEB fits/tests within each labelled task; BRIDGE-LM tests transfer, such as fitting on 14 species and testing on a 15th. GENEB establishes neither transfer/scan accuracy nor precision at 1% prevalence. It ranks Omni-DNA 1B among the first three models for promoters, mouse enhancer candidates and accessibility; LucaOne and GENA-LM large are within 0.08 MCC on those tasks, without establishing cross-species transfer.

The benchmarks use different model sets and protocols: GENEB's Evo is prokaryotic Evo-1, not Evo 2; Nucleotide Transformer v2 500M, Borzoi and AlphaGenome are absent. GENA-LM-Large-T2T is human-trained despite its multi-species grouping. Layer, truncation, strand handling, probe penalty and threshold are set in code but unstated in the paper; appendix rank correlation falls to 0.44 between penalties with full data. Fine-tuning and pooling comparisons are explicitly untested.
<a id="scan-cost"></a>

## What does scanning cost?

Borzoi's dense trunk scanned the measured region faster than all-layer GENERator on the same hardware. **Setting:** A10G timings for the named constructions; a dense encoder scores a 65 to 197 kb core per run. These timings cover neither bundled layer-13 flank-500 detector scans nor training on their larger tile tables.

| Workload | Model and context | Hardware | Measured or estimated quantity | Value |
| --- | --- | --- | --- | ---: |
| Scan 61 Mb | Borzoi dense trunk | A10G | Measured time, minutes, lower is better | 4.5 |
| Scan 61 Mb | All-layer GENERator-v2 1.2B | A10G | Measured time, hours, lower is better | 3.7 |
| Window embeddings | LucaOne | A10G | Measured windows per second, higher is better | 4.5 |
| Region benchmark embeddings | LucaOne; 84,611 distinct 500 bp windows | A10G | Estimated GPU hours, lower is better | six |
| Fine-tuning about 25,000 windows, 3 epochs | Earlier layer-13 GENERator-v2 1.2B, centred windows, no flanks | A10G | Measured time, minutes, lower is better | 11 |

LucaOne throughput is about an eighth of GENERator's. LucaOne was not benchmarked for accuracy, and no validation result is retained for it ([verification](encoders.md#verification)); the six GPU hours are an extrapolation.
<a id="open-questions"></a>

## What remains unexplained?

The measurements establish comparisons; the mechanisms behind them remain untested.
- Why does GENERator's middle-layer last token transfer better? The [causal-context explanation](design-evidence-encoders.md#which-layer-and-pooling) is an interpretation.
- What do the [young-L1 promoter calls](#should-repeats-be-filtered) represent? Their activity and the reason for the signal are unknown.
- Why does [fine-tuning](#fine-tuning-or-a-frozen-probe) improve promoters more than accessibility?
- Why do [flanks](#how-much-flanking-sequence) lower human and fly enhancer-candidate AP?
- What limits distal mammalian accuracy? The tested [recipe and table changes](#do-recipe-or-table-changes-raise-distal-accuracy) gave no resolved accessibility gain in both rat and cattle for one fold; gains elsewhere remain possible. Tissue-specific labels, more related species and track-model inputs remain untested with fine-tuning here.
