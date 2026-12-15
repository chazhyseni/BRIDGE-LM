# Evidence behind the design
This page answers which measurements support BRIDGE-LM's design choices; use the question index to find a decision, then compare results within its stated setting and fitting recipe. **What was scored.** Frozen probes, fine-tuned detectors and score combinations were tested on sampled reference windows, genome tiles or chromosome calls, as specified below. Labels identify promoters, accessible chromatin or enhancer candidates; enhancer-candidate labels are not measurements of enhancer activity. The bundled recipe uses layer-13 GENERator with flanking sequence; frozen-probe evidence and bundled-detector accuracy are separate measurements.
- [Which layer and pooling?](#which-layer-and-pooling) Layer-13 last-token pooling improved sampled frozen-probe promoter AP over final-layer mean pooling.
- [Does a hidden layer help?](#does-a-hidden-layer-help) Mean precision changes were mixed, paired intervals were not retained, and honeybee AUROC fell.
- [What does assay pre-training contribute?](#what-does-assay-pre-training-contribute) Direct Borzoi assay scores already rank the measured amniote elements well.
- [Which encoders lead the region benchmark?](#which-encoders-lead-the-region-benchmark) Winners vary by target and species; joining GENERator with Borzoi improves mean AUROC.
- [Do larger or alternative encoders help?](#do-larger-or-alternative-encoders-help) Larger models gave small mean AUROC gains; the alternative frozen encoders below did not improve mean promoter AP.
- [Do Evo 2 and AlphaGenome help on genome tiles?](#do-evo-2-and-alphagenome-help-on-genome-tiles) Evo 2 depends on layer choice; AlphaGenome beats Borzoi in full-tile mean AP, but does not generally beat the fine-tuned detector.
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
Layer-13 last-token GENERator is supported by the sampled promoter probes and a separate fine-tuning pilot; frozen encoder choice also depends on target and species.
### Which layer and pooling?
Layer-13 last-token pooling gave higher sampled frozen-probe promoter AP than final-layer mean pooling. **Setting:** Sampled ranking; fixed-recipe frozen GENERator-v2 1.2B probes; mean AP over 15 promoter, 8 accessibility and 6 enhancer-candidate species; random AP 0.01.
| GENERator read-out | Promoter mean AP ↑ | Accessibility mean AP ↑ | Enhancer-candidate mean AP ↑ |
| --- | ---: | ---: | ---: |
| Final, mean | 0.32 | 0.12 | 0.08 |
| Final, last token | 0.39 | 0.13 | 0.07 |
| Final, max | 0.31 | 0.08 | 0.05 |
| Layer 20, last token | 0.41 | 0.14 | 0.10 |
| Layer 13, mean | 0.37 | 0.16 | 0.09 |
| Layer 13, last token | 0.46 | 0.16 | 0.10 |
| Layer 6, last token | 0.34 | 0.13 | 0.08 |

Pooling reduces token vectors to a window vector. GENERator-v2 1.2B has 26 causal layers, so a token sees preceding sequence only; Nucleotide Transformer v2 500M has 29 bidirectional layers, so each token sees the whole window. Both were tested at four depths with mean and last-token pooling, plus final-layer max pooling, with encoder weights frozen.

Changing GENERator's final-layer mean to layer-13 last token raised promoter AP from 0.58 to 0.72 in vertebrates, 0.24 to 0.45 in plants, 0.05 to 0.16 in invertebrates, and 0.06 to 0.14 in fungi and *Plasmodium*. Nucleotide Transformer's change was at most 0.02, from 0.22 at the final layer to 0.24 at best. Layer 13 runs half of GENERator's 26 transformer layers; end-to-end scan time need not halve. [Layer and pooling options](encoders.md#options) expose the read-out; final-layer specialisation in next-token prediction remains an untested explanation.
### Does a hidden layer help?
A hidden layer gave mixed mean precision changes, without retained paired intervals, and was not adopted. **Setting:** Sampled ranking; frozen final-layer-mean GENERator joined with Borzoi; mean top-1% precision, not AP; linear probe versus a 512-unit hidden layer. Dropout and tested weight-decay values also change.
| Target | Linear-probe mean top-1% precision ↑ | Hidden-layer mean top-1% precision ↑ |
| --- | ---: | ---: |
| Promoters | 0.38 | 0.42 |
| Accessible chromatin | 0.24 | 0.29 |
| Enhancer candidates | 0.23 | 0.22 |

No paired interval was stored, so resolution is not established. Honeybee promoter [AUROC](glossary.md#area-under-the-roc-curve-auroc) fell from 0.79 to 0.64; architecture and fitting alternatives were not exhaustively tested.
### What does assay pre-training contribute?
Direct Borzoi assay scores already rank the measured amniote elements well; trunk probes do not uniformly improve them. **Setting:** Sampled ranking; AP for direct window-mean assay scores versus fitted probes of the trunk, the model body before assay-specific outputs. Promoter amniotes are human, mouse, rat, dog, macaque and chicken; accessibility amniotes are human, mouse and rat. The direct promoter score averages 1,276 human cap analysis of gene expression, CAGE, tracks; accessibility averages 906 human DNase and transposase-accessible chromatin, ATAC, tracks. Species ranges are minimum and maximum AP, not uncertainty.
| Target and Borzoi score | Amniote minimum species AP ↑ | Amniote maximum species AP ↑ | Zebrafish AP ↑ | Fly AP ↑ | *Arabidopsis* AP ↑ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Promoters, direct CAGE | 0.64 | 0.78 | 0.16 | 0.02 | 0.02 |
| Promoters, trunk probe | 0.66 | 0.83 | 0.31 | 0.03 | 0.09 |
| Accessibility, direct DNase+ATAC | 0.48 | 0.73 | 0.04 | 0.03 | 0.01 |
| Accessibility, trunk probe | 0.40 | 0.55 | 0.04 | 0.06 | 0.02 |

Borzoi pre-training includes human and mouse RNA-seq coverage, CAGE, DNase hypersensitivity, ATAC and chromatin immunoprecipitation, ChIP; Borzoi and AlphaGenome therefore carry prior assay signal, and human/mouse are exposed controls. The measured mammalian and chicken-promoter results describe these probes, not all mammals or birds or the bundled GENERator+Borzoi files; they do not isolate pre-training causally.

Direct accessibility scores exceed trunk-probe AP in the measured amniotes. Promoter signal persists in zebrafish but is weak in fly and *Arabidopsis*. AlphaGenome accessibility AP follows the same pattern: 0.75 in mouse, 0.05 in zebrafish and 0.03 in fly.

The broader search of 40 encoders and combinations reached best accessibility AP outside human, mouse and rat of 0.29 in budding yeast, 0.23 in *C. elegans*, 0.13 in zebrafish, 0.11 in *Arabidopsis* and 0.08 in fly. Best enhancer-candidate AP was 0.16 in *C. elegans*, 0.11 in zebrafish and 0.03 in fly; see [detector selection](reference-detectors.md#which-detector-for-which-genome). Predicted tracks or penultimate-layer Borzoi features did not improve on the trunk: across 15 promoter species, mean AP was 0.33 versus trunk AP 0.34, or 0.38 versus 0.40 when joined with GENERator.
<a id="region-benchmark"></a>
### Which encoders lead the region benchmark?
Single-encoder winners vary by species and target; joining GENERator with Borzoi improves mean AUROC. **Setting:** Region benchmark; 19 single frozen encoders and one combined encoder; identical held-out species and windows, with G+C-matched and uniformly drawn genomic background; [per-encoder tables](encoder-benchmark.md). These are frozen probes, separate from genome tiles and the fine-tuned training panel's chicken accessibility and enhancer-candidate data; bird and reptile chromatin were not compared.
| Comparison | Measure | Result |
| --- | --- | --- |
| GENERator+Borzoi join minus better component | Mean AUROC gain ↑, minimum across targets | 0.01 |
| GENERator+Borzoi join minus better component | Mean AUROC gain ↑, maximum across targets | 0.03 |
| AlphaGenome minus join, G+C-matched enhancer candidates | Mean AUROC gain ↑ | 0.003 |
| Better component minus join, individual species with genomic background, except zebrafish candidates | Maximum AUROC deficit, smaller is better | 0.014 |
| GENERator minus join, zebrafish enhancer candidates, genomic background | AUROC deficit, smaller is better | 0.03 |

The join has the highest mean AUROC for every genomic-background target and every G+C-matched target except enhancer candidates. Among single encoders, promoter genomic-background AUROC was highest for GENERator-v2 1.2B in one species, GENERator-v2 3B in five, Evo 2 in three, AlphaGenome in the five mammals and Borzoi in chicken. Dense trunks led accessibility and enhancer candidates in human, mouse and rat, and fly enhancer candidates; GENERator-v2 3B or Evo 2 led elsewhere, except HyenaDNA-large-1m for fly accessibility.

About 500 positives per species were used, versus 2,000 in the reference tables. On identical mouse windows, benchmark-fitted DNABERT-2 was within 0.007 AUROC of the full-table bundled probe; the k-mer probe lost 0.03 to 0.07. These fitting-pool checks do not turn region scores into genome-tile accuracy.
### Do larger or alternative encoders help?
The alternative frozen encoders below did not improve mean promoter AP over final-layer GENERator. **Setting:** Sampled ranking; fixed-recipe frozen probes; mean AP over the same 15, 8 and 6 species panels for promoters, accessibility and enhancer candidates; random AP 0.01.
| Frozen encoder | Promoter mean AP ↑ | Accessibility mean AP ↑ | Enhancer-candidate mean AP ↑ |
| --- | ---: | ---: | ---: |
| GENERator-v2 1.2B, final layer | 0.32 | 0.12 | 0.08 |
| Omni-DNA 1B | 0.27 | 0.12 | 0.07 |
| GENA-LM large T2T | 0.24 | 0.09 | 0.06 |

Omni-DNA is causal and multi-species; GENA-LM large T2T is bidirectional and human-trained. The separate region benchmark measures AUROC: NT-v2-500m did not beat NT-v2-250m in the mean, GENERator-v2 3B gained at most 0.03 over 1.2B, and Evo 2's mean was close to theirs. Similar means do not establish equivalent accuracy in every species, or which encoder would lead after fine-tuning.

Joining Omni-DNA to layer-13 GENERator lowered mean promoter AP relative to GENERator alone. **Setting:** Sampled ranking; fixed-recipe probes of concatenated frozen vectors, not averaged detector scores; mean AP on the same panels, at 1% positives.
| Frozen representation | GENERator read-out | Promoter mean AP ↑ | Accessibility mean AP ↑ | Enhancer-candidate mean AP ↑ |
| --- | --- | ---: | ---: | ---: |
| GENERator alone, reference | Layer 13, last token | 0.46 | 0.16 | 0.10 |
| Layer-13 GENERator + Omni-DNA | Layer 13, last token | 0.41 | 0.15 | 0.10 |
| Final-layer-mean GENERator-v2-1.2b + Borzoi | Final, mean | 0.40 | 0.24 | 0.25 |
| Omni-DNA-1b + Borzoi | not applicable | 0.36 | 0.21 | 0.19 |
| GENA-LM-large-t2t + Borzoi | not applicable | 0.34 | 0.26 | 0.24 |

Other Sampled-ranking comparisons are narrower: GENERator-v2 3B promoter AP was 0.33 versus 1.2B's 0.32, with plant AP 0.31 versus 0.24 and no gain elsewhere. Evo 2 7B promoter AP was 0.25 alone; joining it to GENERator-3B changed AP from 0.33 to 0.32. GENERator joined with AlphaGenome reached mouse accessibility AP 0.79 versus 0.68 with Borzoi, with weak transfer outside amniotes and non-commercial AlphaGenome weights.

Omni-DNA, GENA-LM, GENERator-v2 3B and [PlantCaduceus](#taxon-matched-pre-training) are available without bundled detectors. LucaOne has 1.8B parameters and encodes nucleic acid and protein; it was validated but not benchmarked. Its [timing estimate](#scan-cost) identifies the workload.
### Do Evo 2 and AlphaGenome help on genome tiles?
Evo 2's result depends on its layer; AlphaGenome exceeds Borzoi in full-tile mean AP but does not generally exceed the fine-tuned detector. **Setting:** Genome tiles; frozen linear reference-table probes trained on other species, compared with a fine-tuned detector trained on different tile tables and species splits. Frozen GENERator-v2 has 1.2 billion parameters, layer 13 and last-token pooling; Evo 2 has 7 billion parameters and initially uses layer 28 mean pooling, following its authors' embedding example. Both read unflanked 500 bp tiles; the detector reads 500 bp flanks. “Joined Evo 2” concatenates frozen vectors under one fixed-recipe probe and is not bundled. **Population key:** the figure, individual-species values and layer-28 Evo 2 differences use a fixed-seed subset of 12 of 45 blocks or 10 of 20 blocks, with both yeasts whole, in eleven species from the [inventory](results.md#1-what-was-tested). AlphaGenome difference tables use every eligible tile. Layer selection and layer-26 evaluation use the separate subsets named below. [Full-tile detector results](results.md#1-what-was-tested) therefore use a different scoring population from the figure.

The figure reports AP for each model and species on the common Evo 2 subset; its highest point estimates do not establish resolved differences.

![Average precision, AP from 0 to 1 with higher better, for the fine-tuned detector and frozen GENERator-v2, Evo 2, Borzoi and AlphaGenome probes on the common eleven-species Evo 2 subset](figures/accuracy-encoders.svg)

The fitted systems differ in training tables, species exclusions and context, so their differences do not isolate encoder choice or fine-tuning. AlphaGenome uses frozen `all_folds` trunk features with 262,144 bp input; the release trained on human/mouse assays over every interval of both genomes, with none held out. Those species are exposure examples, not AlphaGenome tests, and are excluded from its mean differences; non-commercial terms require separate review before reuse.
#### Does layer-28 Evo 2 improve on frozen GENERator?
Layer-28 Evo 2 has lower mean start-site AP in both groups; joining its vectors gives no general gain. **Setting:** Evo 2 fixed-seed subset; reference-table frozen probes exclude one test species. Differences are mean AP, first method minus reference; positive favours the first method.
| Compared method | Reference | Test population | Target | Mean AP: first minus reference | 95% interval |
| --- | --- | --- | --- | ---: | --- |
| Evo 2, layer 28 | GENERator-v2 probe | Cross-validation species | Start sites | −0.186 | (−0.208 to −0.161) |
| Evo 2, layer 28 | GENERator-v2 probe | Cross-validation species | Distal accessibility | −0.024 | (−0.049 to −0.007) |
| Evo 2, layer 28 | GENERator-v2 probe | Cross-validation species | Distal enhancer candidates | −0.045 | (−0.059 to −0.032) |
| Evo 2, layer 28 | GENERator-v2 probe | Independent test species | Start sites | −0.245 | (−0.273 to −0.219) |
| Evo 2, layer 28 | GENERator-v2 probe | Independent test species | Distal accessibility | +0.025 | (+0.013 to +0.037) |
| Evo 2, layer 28 | GENERator-v2 probe | Cattle only | Distal enhancer candidates | +0.003 | (−0.103 to +0.059) |
| GENERator-v2 joined with Evo 2 | GENERator-v2 probe | Cross-validation species | Start sites | −0.009 | (−0.019 to −0.002) |
| GENERator-v2 joined with Evo 2 | GENERator-v2 probe | Cross-validation species | Distal accessibility | −0.018 | (−0.035 to +0.006) |
| GENERator-v2 joined with Evo 2 | GENERator-v2 probe | Cross-validation species | Distal enhancer candidates | −0.018 | (−0.031 to −0.009) |

Layer-28 Evo 2 is below GENERator-v2 for start sites in all eleven species. Accessibility exceptions are zebrafish, 0.33 versus 0.21; sea anemone, 0.04 versus 0.02; and *Candida*, 0.47 versus 0.38. It is behind in the other eight species, and joining vectors adds nothing.
#### Does AlphaGenome improve full-tile AP?
AlphaGenome exceeds Borzoi in mean AP for each target, while its join with GENERator has mixed results against the fine-tuned detector. **Setting:** Every eligible tile; reference-table probes exclude one species, whereas fine-tuned detectors exclude it and its fold partner. Cross-validation means exclude human and mouse. Differences are mean AP, first method minus reference; positive favours the first method.
| Compared method | Reference | Test population | Target | Mean AP: first minus reference | 95% interval |
| --- | --- | --- | --- | ---: | --- |
| AlphaGenome probe | Borzoi probe | Cross-validation without human/mouse | Start sites | +0.034 | (+0.022 to +0.046) |
| AlphaGenome probe | Borzoi probe | Cross-validation without human/mouse | Distal accessibility | +0.037 | (+0.023 to +0.053) |
| AlphaGenome probe | Borzoi probe | Cross-validation without human/mouse | Distal enhancer candidates | +0.028 | (+0.016 to +0.040) |
| AlphaGenome probe | Borzoi probe | Independent test species | Start sites | +0.073 | (+0.053 to +0.098) |
| AlphaGenome probe | Borzoi probe | Independent test species | Distal accessibility | +0.021 | (+0.0004 to +0.041) |
| AlphaGenome probe | Borzoi probe | Cattle only | Distal enhancer candidates | +0.068 | (+0.026 to +0.111) |
| GENERator-v2 joined with AlphaGenome | Fine-tuned detector | Cross-validation without human/mouse | Start sites | −0.214 | (−0.231 to −0.195) |
| GENERator-v2 joined with AlphaGenome | Fine-tuned detector | Cross-validation without human/mouse | Distal accessibility | −0.145 | (−0.175 to −0.112) |
| GENERator-v2 joined with AlphaGenome | Fine-tuned detector | Cross-validation without human/mouse | Distal enhancer candidates | −0.112 | (−0.133 to −0.091) |
| GENERator-v2 joined with AlphaGenome | Fine-tuned detector | Independent test species | Start sites | −0.152 | (−0.198 to −0.094) |
| GENERator-v2 joined with AlphaGenome | Fine-tuned detector | Independent test species | Distal accessibility | −0.011 | (−0.034 to +0.010) |
| GENERator-v2 joined with AlphaGenome | Fine-tuned detector | Cattle only | Distal enhancer candidates | +0.164 | (+0.095 to +0.216) |

The following individual-species APs use the Evo 2 subset, not the full-tile means. AlphaGenome's human/mouse accessibility AP, 0.72 and 0.63, reflects assay-training exposure, not an independent test or a significance mark. In rat it exceeds the detector for accessibility, 0.38 versus 0.28, and enhancer candidates, 0.35 versus 0.28. In cattle it exceeds detector enhancer-candidate AP, 0.49 versus 0.31; accessibility AP does not differ. Outside mammals it is below the accessibility detector: zebrafish 0.22 versus 0.48, fly 0.12 versus 0.42, worm 0.06 versus 0.32, and *Arabidopsis* 0.25 versus 0.78. Transfer behaviour is similar to Borzoi.
#### Which Evo 2 layer works better?
Layer 26 gives substantially higher start-site AP than layer 28 in the lattice-trained layer-selection experiment. **Setting:** Genome tiles, layer-selection subset; five blocks each of fly and *Arabidopsis*, six each of human and zebrafish. Seven Evo 2 layers were compared using probes fitted on sampled lattice tiles of other species with a rotating validation species, rather than the reference-table probes above; cells are mean AP.
| Frozen encoder layer | Start-site mean AP ↑ | Distal-accessibility mean AP ↑ | Distal-enhancer-candidate mean AP ↑ |
| --- | ---: | ---: | ---: |
| Evo 2, 8 | 0.29 | 0.13 | 0.33 |
| Evo 2, 14 | 0.23 | 0.11 | 0.29 |
| Evo 2, 20 | 0.19 | 0.13 | 0.30 |
| Evo 2, 24 | 0.13 | 0.13 | 0.34 |
| Evo 2, 26 | 0.33 | 0.16 | 0.32 |
| Evo 2, 28 | 0.15 | 0.10 | 0.31 |
| Evo 2, 30 | 0.04 | 0.06 | 0.23 |
| GENERator-v2, 13 | 0.35 | 0.15 | 0.29 |

Layer 28 is `blocks.28.mlp.l3`; this result selects an alternative read-out, not a fine-tuned Evo 2 detector.
#### Does layer 26 remove the Evo 2 deficit?
Layer 26 removes the large layer-28 start-site deficit, without establishing equivalence to GENERator or a gain from joining. **Setting:** Genome tiles, layer-26 evaluation subset; every tile of human, mouse, rat and zebrafish plus the fly and *Arabidopsis* selection blocks. Mouse and rat did not inform layer selection. Differences are mean AP, first method minus reference; positive favours the first method.
| Compared method | Reference | Test population | Target | Mean AP: first minus reference | 95% interval |
| --- | --- | --- | --- | ---: | --- |
| Evo 2, layer 26 | Evo 2, layer 28 | Six species | Start sites | +0.247 | (+0.222 to +0.265) |
| Evo 2, layer 26 | Evo 2, layer 28 | Six species | Distal accessibility | +0.054 | (+0.042 to +0.066) |
| Evo 2, layer 26 | Evo 2, layer 28 | Six species | Distal enhancer candidates | +0.003 | (−0.013 to +0.020) |
| Evo 2, layer 26 | GENERator-v2 probe | Six species | Start sites | +0.005 | (−0.012 to +0.021) |
| Evo 2, layer 26 | GENERator-v2 probe | Six species | Distal accessibility | −0.004 | (−0.012 to +0.006) |
| Evo 2, layer 26 | GENERator-v2 probe | Six species | Distal enhancer candidates | −0.031 | (−0.045 to −0.017) |
| Evo 2, layer 26 | GENERator-v2 probe | Mouse and rat | Start sites | −0.014 | (−0.034 to +0.002) |
| Evo 2, layer 26 | GENERator-v2 probe | Mouse and rat | Distal accessibility | −0.010 | (−0.020 to +0.0003) |
| Evo 2, layer 26 | GENERator-v2 probe | Mouse and rat | Distal enhancer candidates | −0.014 | (−0.022 to −0.007) |
| GENERator-v2 joined with layer 26 | GENERator-v2 probe | Six species | Start sites | +0.011 | (−0.0003 to +0.023) |
| GENERator-v2 joined with layer 26 | GENERator-v2 probe | Six species | Distal accessibility | +0.002 | (−0.004 to +0.009) |
| GENERator-v2 joined with layer 26 | GENERator-v2 probe | Six species | Distal enhancer candidates | −0.014 | (−0.025 to −0.006) |
| Evo 2, layer 26 | Fine-tuned detector | Six species | Start sites | −0.233 | (−0.253 to −0.210) |
| Evo 2, layer 26 | Fine-tuned detector | Six species | Distal accessibility | −0.236 | (−0.256 to −0.207) |
| Evo 2, layer 26 | Fine-tuned detector | Six species | Distal enhancer candidates | −0.129 | (−0.163 to −0.095) |

Evo 2 layer 26 minus GENERator intervals include zero for start sites and accessibility; this is not equivalence. Evo 2 remains below GENERator for enhancer candidates and below the fine-tuned detector for every target. No gain from joining is resolved. The [layer option](encoders.md#options) exposes this alternative; the three independent test species were not scored at layer 26.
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
| Population | Measure | Frozen GENERator | Fine-tuned GENERator | GENERator+Borzoi or Borzoi reference | GENERator+AlphaGenome reference |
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
| Target positives available | Better than transfer, cases | Equal to transfer, cases | Worse than transfer, cases |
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
| Target and single-reference probe | Single-reference mean AP ↑ | GENERator+AlphaGenome joined mean AP ↑ | Three-probe mean-rank mean AP ↑ |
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
| Promoters | AlphaGenome or Borzoi | 0.53 | 0.56 |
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

LucaOne throughput is about an eighth of GENERator's. LucaOne was validated but not benchmarked for accuracy; the six GPU hours are an extrapolation.
<a id="open-questions"></a>
## What remains unexplained?
The measurements establish comparisons; the mechanisms behind them remain untested.
- Why does GENERator's middle-layer last token transfer better? The [causal-context explanation](#which-layer-and-pooling) is an interpretation.
- What do the [young-L1 promoter calls](#should-repeats-be-filtered) represent? Their activity and the reason for the signal are unknown.
- Why does [fine-tuning](#fine-tuning-or-a-frozen-probe) improve promoters more than accessibility?
- Why do [flanks](#how-much-flanking-sequence) lower human and fly enhancer-candidate AP?
- What limits distal mammalian accuracy? The tested [recipe and table changes](#do-recipe-or-table-changes-raise-distal-accuracy) gave no resolved accessibility gain in both rat and cattle for one fold; gains elsewhere remain possible. Tissue-specific labels, more related species and track-model inputs remain untested with fine-tuning here.
