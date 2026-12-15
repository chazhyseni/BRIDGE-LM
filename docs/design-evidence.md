# Evidence behind the design

The bundled fine-tuned recipe reads layer-13 GENERator with flanking sequence. Frozen-probe experiments motivated that read-out, but do not by themselves establish a fine-tuning advantage. Each comparison below identifies its construction; [genome-tile accuracy](results.md) is measured separately.

## How to read this file

Which measurements support these decisions? Compare methods within the same setting; the measurement populations differ.

- **Sampled ranking:** up to 500 positive windows and 1,500 uniformly drawn background windows per species. The panel has 15 species for promoters, 8 for accessible chromatin and 6 for enhancer candidates. The grass extension has 12 species for accessible chromatin. Windows are reweighted to 1% positives, giving a random level of AP 0.01. A test species supplies no fitting windows except in the target-label experiment.
- **Genome tiles:** non-overlapping tiles at each genome's own share of positives. Chromosome assemblies use randomly placed test blocks, except budding yeast and *Candida albicans*, which are tiled whole. Scaffold assemblies use every sequence of at least 100 kb, tiled whole. Subsets and exclusions are stated beside each comparison; see [lattice sampling](protocol.md#blocks-tiles-and-lattices).
- **Chromosome scans:** calls in selected chromosomes or chromosome regions, at their own reference coverage and the stated calling threshold. Ranking measures do not describe merged calls or their boundaries.
- **GENEB:** an external within-task classification benchmark, not a species-transfer test.

Average precision (AP) summarises the precision–recall curve. Top-1% precision instead measures the fraction of positives among the highest-scoring 1% of windows, after reweighting in Sampled ranking. Call precision measures the fraction of calls matching the reference; recall measures the fraction of reference elements found. Other terms are defined in the [glossary](glossary.md); “not measured” means no result is available.

Every Sampled ranking species informed read-out selection. Mouse, *Arabidopsis* and fly also informed fine-tuning settings. Excluding a species from fitting does not make it independent of those choices. Genome-tile results use refitted detectors on the eight [cross-validation species](glossary.md#leave-one-out-species) and bundled fine-tuned files on the other six. The refitted detectors exclude both the scored species and its fold partner. Sampled-ranking and frozen genome-tile probes are not interchangeable with bundled probes: the genome-tile GENERator probes use layer 13 and last-token pooling with fixed-recipe AdamW fitting, while bundled `*-generator` and `*-generator-borzoi` probes use final-layer mean pooling and package logistic regression.

Read-out, track-feature, training-relative and alternative-encoder comparisons in **Sampled ranking** use a fixed linear fit on precomputed encoder vectors; the full [fitting recipe and region benchmark](protocol.md#sampled-ranking-and-region-benchmark) specify the experiment.

The package's `bridge train` and `bridge crossval` instead fit logistic regression to convergence. Across individual species in those Sampled ranking comparisons, package-command AP can differ from fixed-recipe AP by up to 0.19 (chicken promoters, 0.77 against 0.58). Compare values within one fitting recipe; see [probe reproducibility](reference-detectors.md#reproducing).

## Which encoder and read-out?

Frozen probes favour layer-13, last-token GENERator for promoters on the sampled species panel. The fine-tuning pilot below provides a separate three-species comparison. Track-model probe results apply to the measured mammalian and chicken-promoter panels, not to every genome in those clades.

### Which layer and pooling?

For the sampled frozen-probe promoter task, GENERator's middle-layer last token outperformed its final-layer mean. Pooling reduces token vectors to a window vector. GENERator-v2 1.2B has 26 layers and is causal, so each token sees only preceding sequence. Nucleotide Transformer v2 500M has 29 layers and is bidirectional, so each token sees the whole window. Both encoders were tested at four depths with mean and last-token pooling, plus final-layer max pooling. This read-out experiment did not fine-tune either encoder.

Setting: **Sampled ranking**. Rows compare GENERator-v2 1.2B read-outs; columns give mean AP for promoters in 15 species, accessible chromatin in 8 and enhancer candidates in 6.

| Read-out | Promoters | Accessible chromatin | Enhancer candidates |
| --- | ---: | ---: | ---: |
| Final, mean | 0.32 | 0.12 | 0.08 |
| Final, last token | 0.39 | 0.13 | 0.07 |
| Final, max | 0.31 | 0.08 | 0.05 |
| Layer 20, last token | 0.41 | 0.14 | 0.10 |
| Layer 13, mean | 0.37 | 0.16 | 0.09 |
| Layer 13, last token | 0.46 | 0.16 | 0.10 |
| Layer 6, last token | 0.34 | 0.13 | 0.08 |

Changing final-layer mean to layer-13 last-token pooling raised promoter AP from 0.58 to 0.72 in vertebrates. The corresponding changes were 0.24 to 0.45 in plants, 0.05 to 0.16 in invertebrates, and 0.06 to 0.14 in fungi and *Plasmodium*. Nucleotide Transformer's promoter AP changed by at most 0.02, from 0.22 at the final layer to 0.24 at best. Layer 13 runs half of GENERator's 26 transformer layers, not necessarily half the end-to-end scan time; the encoder exposes [layer and pooling options](encoders.md#options). The idea that final layers specialise in next-token prediction was not tested here.

A non-linear read-out was not adopted. Setting: **Sampled ranking**. Rows compare mean top-1% precision for frozen final-layer-mean GENERator joined with Borzoi, using either a linear probe or a 512-unit hidden layer. The network also changes dropout and the tested weight-decay values, so this is not an isolated test of linearity.

| Feature | Linear | Hidden layer |
| --- | ---: | ---: |
| Promoters | 0.38 | 0.42 |
| Accessible chromatin | 0.24 | 0.29 |
| Enhancer candidates | 0.23 | 0.22 |

No paired interval was stored for this architecture comparison, so the table does not establish whether its differences are resolved. For honeybee promoters, [AUROC](glossary.md#area-under-the-roc-curve-auroc) fell from 0.79 with the linear probe to 0.64 with the hidden layer. Not every architecture or fitting method was tested.

### What does assay pre-training contribute?

On the sampled panel, track-model probes perform better in the measured mammals and in chicken promoters than in the measured fly and plant examples. This does not measure every mammal or bird, nor the bundled GENERator+Borzoi files. Borzoi and AlphaGenome already carry assay signal from training, so human and mouse are not unexposed controls. Borzoi was trained on human and mouse RNA-seq coverage, cap analysis of gene expression (CAGE), DNase hypersensitivity, transposase-accessible chromatin (ATAC) and chromatin immunoprecipitation (ChIP). Direct scores below average predicted signal over each window, without classifier fitting. The promoter score uses 1,276 human CAGE tracks; the accessible-chromatin score uses 906 human DNase and ATAC tracks.

Setting: **Sampled ranking**. Rows compare Borzoi's direct assay scores with trained trunk probes using AP; the trunk is the model body before assay-specific outputs. Amniotes are human, mouse, rat, dog, macaque and chicken for promoters, and human, mouse and rat for accessible chromatin.

| Feature and score | Amniotes | Zebrafish | Fly | *Arabidopsis* |
| --- | ---: | ---: | ---: | ---: |
| Promoters, CAGE | 0.64–0.78 | 0.16 | 0.02 | 0.02 |
| Promoters, trunk probe | 0.66–0.83 | 0.31 | 0.03 | 0.09 |
| Accessible chromatin, DNase+ATAC | 0.48–0.73 | 0.04 | 0.03 | 0.01 |
| Accessible chromatin, trunk probe | 0.40–0.55 | 0.04 | 0.06 | 0.02 |

Direct assay scores approach probe AP in amniotes and exceed probe AP for accessible chromatin. Promoter signal persists in zebrafish but is weak in fly and *Arabidopsis*. AlphaGenome shows the same pattern for accessible chromatin, with AP 0.75 in mouse, 0.05 in zebrafish and 0.03 in fly.

Across 40 encoders and combinations, the best accessible-chromatin AP outside human, mouse and rat was 0.29 in budding yeast. The other best values were 0.23 in *C. elegans*, 0.13 in zebrafish, 0.11 in *Arabidopsis* and 0.08 in fly. Best enhancer-candidate AP was 0.16 in *C. elegans*, 0.11 in zebrafish and 0.03 in fly. See [detector selection](reference-detectors.md#which-detector-for-which-genome).

Borzoi's predicted tracks or penultimate layer did not improve on trunk features. In Sampled ranking over 15 promoter species, mean AP was 0.33 for those features versus 0.34 for the trunk. Joined with GENERator, AP was 0.38 versus 0.40 for trunk features.

### Region benchmark

The region benchmark compares frozen-encoder probes, not fine-tuned detectors. They use identical held-out species and windows under the [region-benchmark protocol](protocol.md#sampled-ranking-and-region-benchmark). It includes both G+C-matched and uniformly drawn genomic background; it is not the genome-tile evaluation. There is no bird or reptile chromatin comparison here; chicken accessibility and enhancer-candidate data belong to the separate [fine-tuned training panel](reference-detectors.md#training-data).

The per-encoder tables, for the 19 single encoders and the combined encoder, are in [encoder-benchmark.md](encoder-benchmark.md). Their main results are these.

Among the 19 single encoders, the highest promoter AUROC against genomic background belonged to GENERator-v2 1.2B in one held-out species, GENERator-v2 3B in five, Evo 2 in three, AlphaGenome in the five mammals and Borzoi in chicken. A dense trunk had the highest accessible-chromatin and enhancer-candidate AUROC in human, mouse and rat, and for fly enhancer candidates. GENERator-v2 3B or Evo 2 led in the others, except that HyenaDNA-large-1m led for fly accessible chromatin.

Joining GENERator with Borzoi raised mean AUROC by 0.01–0.03 over the better component. The combined encoder had the highest mean AUROC for every genomic-background feature. Against G+C-matched background it led except for enhancer candidates, where AlphaGenome was 0.003 ahead. Per held-out species against genomic background, the combined AUROC was at most 0.014 below the better component, except zebrafish enhancer candidates, where it was 0.03 below GENERator.

The region benchmark uses about 500 positives per species rather than the reference tables' 2,000. On identical mouse windows, a DNABERT-2 probe fitted on benchmark data was within 0.007 AUROC of the bundled probe fitted on the full tables; the k-mer probe lost 0.03–0.07.

### Do larger or alternative encoders help?

These frozen-probe comparisons do not establish which encoder would be best after fine-tuning. In the region benchmark, NT-v2-500m did not beat NT-v2-250m in mean AUROC. GENERator-v2 3B gained no more than 0.03 mean AUROC over 1.2B. Evo 2's mean was close to theirs, not a test of equivalent accuracy in every species. Setting: **Sampled ranking**. Rows compare mean AP for alternative frozen encoders; promoter means cover 15 species, accessible-chromatin means 8 and enhancer-candidate means 6.

| Encoder | Promoters | Accessible chromatin | Enhancer candidates |
| --- | ---: | ---: | ---: |
| GENERator-v2 1.2B, final layer | 0.32 | 0.12 | 0.08 |
| Omni-DNA 1B | 0.27 | 0.12 | 0.07 |
| GENA-LM large T2T | 0.24 | 0.09 | 0.06 |

Omni-DNA is causal and multi-species; GENA-LM large T2T is bidirectional and human-trained. Joining Omni-DNA to layer-13 GENERator lowered promoter AP relative to GENERator alone; the joined values are below. Both alternatives are available encoders, without bundled detectors.

Setting: **Sampled ranking**, fixed recipe, 1% positive prevalence. Rows compare joined frozen representations; columns give mean AP over the same 15, 8 and 6 species panels.

| Joined encoder | Promoters | Accessible chromatin | Enhancer candidates |
| --- | ---: | ---: | ---: |
| Layer-13 GENERator + Omni-DNA | 0.41 | 0.15 | 0.10 |
| Final-layer-mean GENERator-v2-1.2b + Borzoi | 0.40 | 0.24 | 0.25 |
| Omni-DNA-1b + Borzoi | 0.36 | 0.21 | 0.19 |
| GENA-LM-large-t2t + Borzoi | 0.34 | 0.26 | 0.24 |

Other Sampled ranking comparisons answer narrower questions:

- **GENERator-v2 3B:** mean promoter AP was 0.33 versus 0.32 for 1.2B. Plant AP was 0.31 versus 0.24, with no gain elsewhere. The encoder is available without a bundled detector.
- **Evo 2 7B:** promoter AP was 0.25 alone. Joining Evo 2 to GENERator-3B changed AP from 0.33 to 0.32.
- **AlphaGenome:** joined with GENERator, mouse accessible-chromatin AP was 0.79 versus 0.68 for Borzoi joined with GENERator. Transfer was weak outside amniotes; the weights are non-commercial.
- **PlantCaduceus:** consider this plant-trained frozen encoder using the [AP comparison below](#taxon-matched-pre-training). It is available without a bundled detector.
- **LucaOne:** the nucleic-acid and protein encoder has 1.8B parameters. It was validated but not benchmarked; the [timing estimate](#scan-cost) identifies the workload.

### Do Evo 2 and AlphaGenome help on genome tiles?

In the tested genome-tile settings, fine-tuned GENERator exceeds frozen Evo 2 probes. This does not compare fine-tuning the two encoders, and the fits also differ in training tables, species, splits and context. AlphaGenome was tested as a frozen probe only; its non-commercial terms require separate review before reuse. Evo 2's comparison depends strongly on its read-out layer.

Setting: **Genome tiles**. The figure and all individual-species AP values quoted in this question, including AlphaGenome and fine-tuned-detector values, use the Evo 2 subset: a fixed-seed random selection of 12 of 45 blocks or 10 of 20 blocks, with both yeasts tiled whole. They therefore differ from AP on all tiles in [results.md](results.md#1-what-was-tested). The layer-selection and layer-26 comparisons below use their separately stated subsets.

Frozen linear probes were fitted on the other species' reference tables and scored on eleven test species from the [inventory](results.md#1-what-was-tested). Evo 2 has 7 billion parameters and initially uses layer 28 with mean pooling, following its authors' embedding example. GENERator-v2 has 1.2 billion parameters and uses layer 13 with last-token pooling. Both read 500 bp tiles without flanks; the fine-tuned detector reads 500 bp flanks and was fitted on different genome-tile tables and species splits. “Joined Evo 2” concatenates its vectors with GENERator-v2 vectors under one fixed-recipe probe, not a bundled detector.

AlphaGenome uses the frozen `all_folds` trunk with 262,144 bp input. That release was trained on human and mouse assays over every interval of both genomes, with none held out. Human and mouse values are not a test of AlphaGenome and are excluded from its mean differences.

Each cell of the figure is the AP of one model in one species, and the highest value of each row is bold.

![Table of average precision for the fine-tuned detector and for linear probes on frozen GENERator-v2, Evo 2, Borzoi and AlphaGenome, in eleven species and three kinds of element](figures/accuracy-encoders.svg)

For Evo 2 read at layer 28, rows identify comparisons and species groups; columns give mean AP differences with 95% intervals on the fixed-seed Evo 2 subset.

| Comparison and species | Start sites | Distal accessible chromatin | Distal enhancer candidates |
| --- | ---: | ---: | ---: |
| Evo 2 − GENERator-v2; Cross-validation species, probes leave one species out | −0.186 (−0.208 to −0.161) | −0.024 (−0.049 to −0.007) | −0.045 (−0.059 to −0.032) |
| Evo 2 − GENERator-v2; Independent test species | −0.245 (−0.273 to −0.219) | +0.025 (+0.013 to +0.037) | +0.003 (−0.103 to +0.059), cattle |
| Joined Evo 2 − GENERator-v2; Cross-validation species, probes leave one species out | −0.009 (−0.019 to −0.002) | −0.018 (−0.035 to +0.006) | −0.018 (−0.031 to −0.009) |

For AlphaGenome minus Borzoi, rows identify comparisons and species groups; columns give mean AP differences with 95% intervals on every tile, excluding human and mouse from the cross-validation-species means.

| Comparison and species | Start sites | Distal accessible chromatin | Distal enhancer candidates |
| --- | ---: | ---: | ---: |
| AlphaGenome − Borzoi; Cross-validation species without human and mouse, probes leave one species out | +0.034 (+0.022 to +0.046) | +0.037 (+0.023 to +0.053) | +0.028 (+0.016 to +0.040) |
| AlphaGenome − Borzoi; Independent test species | +0.073 (+0.053 to +0.098) | +0.021 (+0.0004 to +0.041) | +0.068 (+0.026 to +0.111), cattle |

For GENERator-v2 with AlphaGenome minus the fine-tuned detector, rows identify comparisons and species groups; columns give mean AP differences with 95% intervals on every tile, excluding human and mouse from the cross-validation-species means. Frozen probes exclude a single species; fine-tuned detectors exclude it and its fold partner.

| Comparison and species | Start sites | Distal accessible chromatin | Distal enhancer candidates |
| --- | ---: | ---: | ---: |
| GENERator-v2 with AlphaGenome − detector; Cross-validation species without human and mouse | −0.214 (−0.231 to −0.195) | −0.145 (−0.175 to −0.112) | −0.112 (−0.133 to −0.091) |
| GENERator-v2 with AlphaGenome − detector; Independent test species | −0.152 (−0.198 to −0.094) | −0.011 (−0.034 to +0.010) | +0.164 (+0.095 to +0.216), cattle |

At layer 28, Evo 2 ranks start sites below frozen GENERator-v2 in all eleven species. For accessible chromatin, Evo 2 exceeds GENERator-v2 in zebrafish, at 0.33 versus 0.21. The corresponding comparisons are 0.04 versus 0.02 in *Nematostella* and 0.47 versus 0.38 in *Candida*. Evo 2 is behind in the other eight species, and joining its vectors adds nothing.

Setting: **Genome tiles**, layer-selection subset. Seven Evo 2 layers were compared on five blocks each of fly and *Arabidopsis*, and six each of human and zebrafish. Unlike the reference-table probes above, these probes trained on sampled lattice tiles of the other species, with a rotating validation species; columns give mean AP for each target.

| Encoder layer | Start sites | Distal accessible chromatin | Distal enhancer candidates |
| --- | ---: | ---: | ---: |
| Evo 2, 8 | 0.29 | 0.13 | 0.33 |
| Evo 2, 14 | 0.23 | 0.11 | 0.29 |
| Evo 2, 20 | 0.19 | 0.13 | 0.30 |
| Evo 2, 24 | 0.13 | 0.13 | 0.34 |
| Evo 2, 26 | 0.33 | 0.16 | 0.32 |
| Evo 2, 28 | 0.15 | 0.10 | 0.31 |
| Evo 2, 30 | 0.04 | 0.06 | 0.23 |
| GENERator-v2, 13 | 0.35 | 0.15 | 0.29 |

Changing Evo 2 from layer 28 (`blocks.28.mlp.l3`) to layer 26 raised start-site AP substantially in this lattice-trained probe experiment. Setting: **Genome tiles**, layer-26 evaluation subset. Layer 26 was scored on every tile of human, mouse, rat and zebrafish, plus the fly and *Arabidopsis* blocks above. Mouse and rat did not inform layer selection. Rows give mean AP differences and intervals.

For Evo 2 layer selection, rows identify the comparison and species; columns give mean AP differences with 95% intervals on the layer-26 evaluation subset.

| Comparison and species | Start sites | Distal accessible chromatin | Distal enhancer candidates |
| --- | ---: | ---: | ---: |
| Layer 26 − layer 28; Six species | +0.247 (+0.222 to +0.265) | +0.054 (+0.042 to +0.066) | +0.003 (−0.013 to +0.020) |
| Layer 26 − GENERator-v2; Six species | +0.005 (−0.012 to +0.021) | −0.004 (−0.012 to +0.006) | −0.031 (−0.045 to −0.017) |
| Layer 26 − GENERator-v2; Mouse and rat | −0.014 (−0.034 to +0.002) | −0.010 (−0.020 to +0.0003) | −0.014 (−0.022 to −0.007) |

For joining Evo 2 or comparing with fine-tuning, rows identify the comparison and species; columns give mean AP differences with 95% intervals on the layer-26 evaluation subset.

| Comparison and species | Start sites | Distal accessible chromatin | Distal enhancer candidates |
| --- | ---: | ---: | ---: |
| GENERator-v2 with layer 26 − GENERator-v2; Six species | +0.011 (−0.0003 to +0.023) | +0.002 (−0.004 to +0.009) | −0.014 (−0.025 to −0.006) |
| Layer 26 − fine-tuned detector; Six species | −0.233 (−0.253 to −0.210) | −0.236 (−0.256 to −0.207) | −0.129 (−0.163 to −0.095) |

At layer 26, the intervals for Evo 2 minus GENERator-v2 include zero for start sites and accessible chromatin; this does not establish equivalence. Evo 2 is below GENERator for enhancer candidates and below the fine-tuned detector for all three targets in this six-species comparison. No gain from joining Evo 2 to GENERator is resolved. The [Evo 2 layer option](encoders.md#options) exposes this alternative. The three independent test species were not scored at layer 26.

On all tiles, AlphaGenome exceeds Borzoi in mean AP for every target, with similar transfer behaviour. The individual-species values that follow instead use the Evo 2 subset defined above. Its human and mouse accessible-chromatin AP values, 0.72 and 0.63, carry an asterisk in the figure because those genomes were used for assay training. In rat, AlphaGenome exceeds the fine-tuned detector for accessible chromatin, at 0.38 versus 0.28, and enhancer candidates, at 0.35 versus 0.28. In cattle, AlphaGenome exceeds the fine-tuned detector for enhancer candidates, at 0.49 versus 0.31; accessible-chromatin AP does not differ. Outside mammals, AlphaGenome is below the fine-tuned detector for accessible chromatin. The comparisons are 0.22 versus 0.48 in zebrafish, 0.12 versus 0.42 in fly, 0.06 versus 0.32 in worm, and 0.25 versus 0.78 in *Arabidopsis*.

## Why fine-tune, and with how much context and data?

The matched genome-tile comparison supports 500 bp flanks for start-site ranking in the fourteen scored species. Fine-tuning, larger tables and longer flanks were tested under the different constructions below; their results should not be treated as single-factor tests unless the inputs and fitting settings match.

### Fine-tuning or a frozen probe?

The pilot compares fine-tuned and frozen representations on centred 500 bp reference windows, not the bundled tile-trained files. Rank-16 adapters on GENERator-v2 1.2B attention projections and a linear output layer trained for 3 epochs. Fine-tuning chose the best validation AUROC checkpoint using a random 5% of non-target rows, whereas frozen probes held out a whole validation species and selected weight decay by validation loss. Thus the same held-out test windows do not make the fitting comparison single-factor. Setting: **Sampled ranking**. Rows give promoter AP in the three setting-selection species. The convolutional control used the same window pool but trained for at least 12 epochs, not 3.

| Detector | Mouse | *Arabidopsis* | Fly |
| --- | ---: | ---: | ---: |
| Frozen, final mean | 0.66 | 0.36 | 0.05 |
| Frozen, layer-13 last token | 0.73 | 0.54 | 0.17 |
| Fine-tuned, layer-13 last token | 0.81 | 0.68 | 0.43 |
| Fine-tuned, all 26 layers, mean | 0.80 | 0.62 | 0.43 |
| Nucleotide Transformer v2 500M, fine-tuned | 0.76 | 0.32 | 0.21 |
| Convolutional network, no pre-training | 0.58 | 0.03 | 0.02 |

The truncated, last-token fine-tuned model was numerically similar to or above the full-depth mean-pooled model in these three species. Both depth and pooling changed, and no interval for that difference was reported. This does not establish no accuracy loss generally. The convolutional control compares architectures and pre-training jointly; it does not isolate the effect of pre-training.

The full Sampled ranking run adds twelve species and changes the reported measure to **top-1% precision**, not AP. Across 15 species, mean promoter precision was 0.38 for the frozen final-layer-mean GENERator probe fitted with package logistic regression and 0.53 for the 3-epoch, no-flank layer-13 fine-tuned detector. This changes fitting and read-out; the pilot above also has validation-split differences. The fine-tuned detector ranked best in 14 species. Frozen-to-fine-tuned precision changed from 0.46 to 0.72 in zebrafish, 0.16 to 0.46 in fly and 0.17 to 0.39 in fission yeast. *Plasmodium* remained poor, at 0.01 versus 0.08.

For accessible chromatin, the pilot excluded grasses and measured AP. Fine-tuning raised AP from 0.21 to 0.34 in mouse, 0.02 to 0.08 in *Arabidopsis* and 0.04 to 0.09 in fly. Mouse remained below GENERator joined with Borzoi at 0.68 or AlphaGenome at 0.79.

In the full Sampled ranking run, accessible-chromatin top-1% precision in human, mouse and rat was 0.24–0.34 for fine-tuning versus 0.40–0.46 for the Borzoi trunk. These centred-window, no-flank fine-tuned folds are not the bundled 2-epoch genome-tile detectors. Their separate evaluation is in [results.md](results.md).

### How much flanking sequence?

The bundled recipe reads up to 500 bp on either side of each 500 bp tile (`flank=500`). Setting: **Genome tiles**. The compared detectors start from the same sampled central tiles and use 2-epoch settings, but sequence de-duplication after extension retains slightly different examples: for example, the flanked human+fly promoter fold has two more training negatives, and the rat+*Arabidopsis* enhancer fold one more. Each cross-validation species and its fold partner are excluded from fitting; the other six species use fits with no labels from those species. Rows give AP differences, flanks minus tile alone, with intervals.

| Target | Cross-validation species | Independent test species | Species absent from pre-training |
| --- | ---: | ---: | ---: |
| Start sites | +0.134 (+0.124 to +0.145) | +0.149 (+0.122 to +0.175) | +0.163 (+0.155 to +0.170) |
| Distal accessible chromatin | +0.062 (+0.047 to +0.077) | +0.026 (+0.011 to +0.038) | +0.008 (−0.001 to +0.018) |
| Distal enhancer candidates | +0.073 (+0.059 to +0.085) | +0.060 (+0.032 to +0.086), cattle | no labels |

Start-site AP rose in all fourteen species. Enhancer-candidate AP fell from 0.65 to 0.52 in human and from 0.85 to 0.71 in fly. On the cross-validation species, predicted genes add +0.012 AP to the flanked detector, versus +0.095 to the tile-only detector, under the [non-nested combiner protocol](protocol.md#training-and-selection). The independent test species were scored with both flank settings and are not blind tests of the adopted choice.

A 2,000 bp flank is not bundled. Start sites and other species were not measured, and the comparison also changes training length. Setting: **Genome tiles**. One fold trained without rat and *Arabidopsis* compares 2,000 bp flanks at 3 epochs with 500 bp flanks at 2 epochs on distal tiles; cells give AP differences and intervals. Cattle is not a fitting species.

| Target | Rat | *Arabidopsis* | Cattle |
| --- | ---: | ---: | ---: |
| Accessible chromatin | +0.022 (+0.009 to +0.036) | +0.022 (+0.007 to +0.033) | +0.046 (+0.021 to +0.069) |
| Enhancer candidates | +0.035 (+0.024 to +0.046) | +0.098 (+0.056 to +0.147) | +0.015 (−0.007 to +0.039) |

Longer-flank scoring took about three times as long in this experiment. The epoch difference prevents attributing AP changes to flanks alone. A separate 500 bp run searched 4 epochs and restored the best validation-AP checkpoint, rather than testing the final 4-epoch state; it does not remove that confounding ([recipe changes](#do-recipe-or-table-changes-raise-distal-accuracy)).

### Would more training windows help?

Larger training tables were not adopted on the available measurements. In **Genome tiles**, up to 30,000 positives per species instead of 3,000 supplied 3× the promoter examples and 8× the enhancer-candidate examples. This comparison used tile-only detectors, not the bundled flank-500 files. Across six species outside fitting, start-site AP changed by +0.001 (−0.006 to +0.008); cattle enhancer-candidate AP changed by −0.014 (−0.040 to +0.008). No accessible-chromatin result was available for this test. In **Sampled ranking**, halving frozen GENERator+Borzoi probe training windows changed mean top-1% promoter precision from 0.38 to 0.36 and accessibility precision from 0.24 to 0.25. Neither experiment establishes that extra data cannot help the bundled fine-tuned detectors.

### Do recipe or table changes raise distal accuracy?

No tested change produced a resolved distal accessible-chromatin AP gain in both rat and cattle. Setting: **Genome tiles**, one detector fold excluding rat and *Arabidopsis*, with mouse validation data. Cattle supplies no fitting labels. The accessibility baseline is a new 2-epoch fit of the bundled flank-500 recipe, not the bundled file; its AP is 0.277 in rat and 0.286 in cattle. Cells give mean paired-bootstrap AP differences and 95% intervals from [`lablate.py`](../scripts/lattice/lablate.py). Several rows change more than one factor, as specified below.

| Change, accessible chromatin | Rat | Cattle |
| --- | ---: | ---: |
| Search 4 epochs and restore the best validation-AP checkpoint, instead of the final 2-epoch state | +0.006 (−0.002 to +0.015) | +0.004 (−0.009 to +0.018) |
| Adapter rank 64 and alpha 128, instead of rank 16 and alpha 32 | −0.004 (−0.014 to +0.006) | −0.001 (−0.016 to +0.010) |
| Adapters on MLP layers as well as attention | +0.005 (−0.006 to +0.015) | −0.001 (−0.012 to +0.011) |
| Resampled training tables restricted to distal tiles where starts are available | −0.012 (−0.022 to −0.001) | −0.043 (−0.066 to −0.022) |
| Distal tables and half the negatives G+C-matched, versus the original baseline | −0.027 (−0.043 to −0.011) | −0.071 (−0.113 to −0.030) |
| Original tables restricted to vertebrate species | +0.016 (+0.008 to +0.024) | −0.012 (−0.026 to +0.004) |

For enhancer candidates, distal tables with half the negatives G+C-matched changed AP by +0.003 (−0.021 to +0.026) in rat and −0.065 (−0.119 to −0.014) in cattle. Restricting the original tables to vertebrates changed AP by +0.005 (−0.002 to +0.011) and −0.002 (−0.026 to +0.020). These compare with the matching fold for rat but the bundled file for cattle. The latter baseline also differs in training exclusions, including *Arabidopsis* and mouse, so it does not isolate negative matching or species restriction.

Among negative-labelled distal rat tiles, the accessibility score's Spearman correlation with G+C was 0.76 for the baseline and 0.63 for the distal, matched-negative variant. That joint change lowered AP; it does not establish whether G+C is a necessary biological signal or a shortcut. None of the architecture or checkpoint variants gave a resolved gain here, but one fold does not establish that adapter size, training length or checkpoint choice cannot limit accuracy. The combined vertebrate-only, distal, matched-negative run with up to 10,000 positives per species changed accessibility AP by −0.007 (−0.024 to +0.009) in rat and −0.059 (−0.101 to −0.018) in cattle. Its bundled-detector accuracy in other species was not measured.

## Which species should supply the labels?

Use labelled relatives when available, and consider adapting a transferred probe when target-species labels exist. Neither comparison establishes an optimal species panel or guarantees improvement.

### Do related training species help?

Related-species training improved frozen accessible-chromatin probes in the grass comparison, not fine-tuned detectors. The original eight-species panel contains human, mouse, rat, zebrafish, fly, *C. elegans*, budding yeast and *Arabidopsis*. The extension uses PlantDeepSEA peaks and the same element definitions for maize, sorghum, *Setaria italica* and *Brachypodium distachyon*. Setting: **Sampled ranking**, grass extension. Each grass is excluded from frozen GENERator-v2 1.2B fitting; columns give accessibility AP.

| Training panel | Maize | Sorghum | *Setaria* | *Brachypodium* |
| --- | ---: | ---: | ---: | ---: |
| Eight species | 0.03 | 0.08 | 0.07 | 0.05 |
| Panel and three grasses | 0.26 | 0.46 | 0.26 | 0.21 |

Adding grass relatives improved frozen grass probes more than the measured read-out changes in that panel. This does not establish an optimal panel for other clades. *Arabidopsis* changed from 0.02 to 0.07; zebrafish and *C. elegans*, which gained no close relative, changed by 0.04–0.06. The bundled `open_chromatin-generator-ft` uses genome tiles from the grass source genomes, not these centred-window probe tables; the other bundled accessibility probes retain the original eight-species panel with their recorded validation and test exclusions.

Removing distant species gave no consistent gain for the tested frozen pre-trained encoders; that does not establish the optimal fine-tuning panel. Setting: **Sampled ranking**, region benchmark. Mammal-only, vertebrate-only and non-vertebrate-only probes were compared with fitting on every other species, on identical held-out species. Mammal-only k-mer fitting raised mammalian accessibility and enhancer-candidate AUROC by 0.06–0.10. For DNABERT-2, GENERator-v2 1.2B and Borzoi, mean changes ranged from −0.02 to +0.04. The separate grass extension raised held-out grass AP four- to eight-fold; grass-only values are in the [plant comparison](#taxon-matched-pre-training).

### Taxon-matched pre-training

PlantCaduceus frozen probes exceeded the compared frozen final-layer-mean GENERator probes on each plant test below. Model architecture, scale and pre-training corpus all differ; this is not an isolated test of taxon-matched pre-training. For accessibility, one of the other grass species supplies validation rather than weight fitting. For promoters, the one other plant supplies both fitting rows and a random 20% validation subset. This does not measure a bundled detector or fine-tuned PlantCaduceus.

Setting: **Sampled ranking**, fixed recipe, plant-only fitting. Rows report AP at 1% positive prevalence for each held-out plant and feature; columns compare frozen encoders.

| Held-out plant, AP at 1% | `plantcaduceus-l32` | `generator-v2-1.2b` | `generator-v2-3b` |
| --- | --- | --- | --- |
| open chromatin, maize (2 other grasses fit, a third validates) | 0.57 | 0.37 | 0.36 |
| open chromatin, sorghum | 0.55 | 0.48 | 0.46 |
| open chromatin, *Setaria* | 0.47 | 0.37 | 0.33 |
| open chromatin, *Brachypodium* | 0.39 | 0.14 | 0.17 |
| open chromatin, *Arabidopsis* (3 grasses fit, a fourth validates) | 0.15 | 0.06 | 0.07 |
| promoter, *Arabidopsis* (trained on maize) | 0.53 | 0.23 | 0.29 |
| promoter, maize (trained on *Arabidopsis*) | 0.73 | 0.23 | 0.33 |

The 225M-parameter PlantCaduceus exceeded the frozen GENERator models five and thirteen times its size in these tests. Its grass accessibility AP range of 0.39–0.57 overlaps the fine-tuned GENERator range of 0.39–0.55; overlapping ranges do not establish equivalence. For promoters, PlantCaduceus reached 0.73 against fine-tuned GENERator's 0.65 in maize, and 0.53 against 0.60 in *Arabidopsis*.

The fine-tuned comparison uses different training species and a different fitting recipe, so it is not a matched test of the two encoders. PlantCaduceus was not fine-tuned here. These plant-only probe measurements do not establish its fine-tuned accuracy or its performance outside the tested plants.

### Can a few target-species labels help?

Target-label adaptation improved many, but not all, transferred probes in the measured cases; this does not measure adaptation of a bundled fine-tuned detector. Setting: **Sampled ranking**, target-label adaptation using package probe fitting rather than the fixed AdamW recipe. Half the target windows were reserved for testing. From the remaining half, k positives and 3k background windows were drawn three times, with two thirds for fitting and the rest for threshold selection.

The 22 cases cover GENERator+Borzoi promoters in honeybee, fly, mouse, zebrafish, *Arabidopsis*, maize, budding yeast and *Plasmodium*. They also cover accessible chromatin in zebrafish, fly, mouse, *C. elegans*, *Arabidopsis* and budding yeast; enhancer candidates in zebrafish, mouse, fly and *C. elegans*; and GENERator-3B promoters in honeybee, fly, *Arabidopsis* and maize.

Rows give the number of target positives available for adaptation. AP changes compare the adapted probe with the unchanged transferred probe, averaged over three draws and summarised across cases by median and range. Better/equal/worse counts use ±0.005 as the equality range. “At least fresh” allows the same 0.005 tolerance when comparing adaptation with a fresh probe fitted on the same target labels.

| Positives | Median change | Range | Better | Equal | Worse | At least fresh |
| --- | ---: | --- | ---: | ---: | ---: | --- |
| 8 | +0.002 | −0.13 to +0.14 | 10 | 10 | 2 | 19 of 22 |
| 32 | +0.05 | −0.003 to +0.22 | 19 | 3 | 0 | 14 of 22 |
| 128 | +0.12 | −0.01 to +0.38 | 21 | 0 | 1 | 16 of 22 |

At 0, 32 and 128 labelled elements, honeybee promoter AP was 0.10, 0.30 and 0.45. Maize promoter AP was 0.22, 0.27 and 0.42; zebrafish accessible-chromatin AP was 0.09, 0.25 and 0.33. The command warns below 30 positive examples; improvement is not guaranteed. See [methodology](methodology.md) for the adaptation method.

## What is worth combining?

Joined features can help, but no averaged detector is bundled. Target-label-informed weights are not an unlabelled transfer method.

### Joined encoders or averaged ranks?

Keep joined encoders as an option, not rank averaging as a general replacement for a single detector. A joined encoder concatenates vectors under one probe; rank averaging combines fitted probes using ranks on the test species' windows. Setting: **Sampled ranking**. Test species supply no fitting labels; columns give fixed-recipe mean AP for each feature's panel. The best single probe is layer-13 GENERator for promoters and AlphaGenome otherwise.

| Combination | Promoters | Accessible chromatin | Enhancer candidates |
| --- | ---: | ---: | ---: |
| Best single | 0.46 | 0.28 | 0.29 |
| GENERator with AlphaGenome, joined | 0.47 | 0.32 | 0.28 |
| GENERator, Borzoi, AlphaGenome, mean rank | 0.44 | 0.27 | 0.26 |
| Mean rank of 11 probes | 0.35 | 0.20 | 0.17 |
| Agreement-weighted 11 probes | 0.33 | 0.19 | 0.16 |

The three-probe mean exceeded its best component's promoter AP in human, from 0.66 to 0.71. The corresponding changes were 0.83 to 0.85 in rat and 0.62 to 0.68 in zebrafish. The mean fell below its best component in *Arabidopsis*, from 0.54 to 0.43, and fly, from 0.17 to 0.09, where track models are near the random level. Mutual-agreement weights (Parisi et al., *PNAS* 2014) were nearly uniform and highest for weak probes. Agreement did not identify the most capable model.

### Fine-tuned scores with track probes?

Rank averaging with track probes did not provide a general improvement over fine-tuning alone. Setting: **Sampled ranking**. Fine-tuned scores here come from the 3-epoch, centred-window, no-flank folds, not bundled tile-trained detectors. Rows give mean top-1% precision after rank averaging those folds with fixed-recipe frozen probes. FT denotes fine-tuned GENERator, A denotes AlphaGenome and B denotes Borzoi.

| Feature | Species | FT | A | FT+A | FT+B+A |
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

Paired resampling used identical windows for each detector and 95% intervals. Averaging with AlphaGenome raised promoter precision over fine-tuning alone in human, mouse and rat by 0.08 (0.01 to 0.13), without a resolved single-species difference. The average lowered promoter precision in the other twelve species by 0.07 (0.04 to 0.10). For rat accessible chromatin, the three-way mean exceeded the best single detector by an unresolved 0.05 (−0.07 to 0.12). Outside mammals, averaging lowered accessible-chromatin precision from fine-tuning alone by 0.08 (0.06 to 0.11). On the grass extension, AP was 0.34–0.53 for PlantCaduceus, 0.27–0.53 joined with GENERator and 0.27–0.49 averaged with a GENERator probe. The grass comparisons were not resampled.

### Can labels choose better weights?

Label-informed weights were not adopted as an unlabelled transfer method. The comparator is the better of a centred-window, no-flank fine-tuned GENERator detector and a frozen track-model probe. Trying weights from 0 to 1 in steps of 0.1 on the same target labels used for scoring gives an optimistic best-of-grid result, not a mathematical upper bound or an independent test. In Sampled ranking, mean promoter AP rose from 0.53 for the better component to 0.56 with either track model. Accessibility AP rose from 0.36 to 0.38 with AlphaGenome and from 0.31 to 0.36 with Borzoi. Enhancer-candidate AP rose from 0.33 to 0.35 and from 0.25 to 0.31, respectively. Grass gains were at most 0.01. These tests concern this rank-averaging grid, not other combinations or the bundled detectors.

## How should scores become calls?

The chromosome-scan comparisons below used centred-window probes and earlier centred-window, no-flank fine-tuned detectors, not the bundled genome-tile fine-tuned recipe. Their thresholds, repeat filtering and annotation comparisons do not establish performance of the bundled flank-500 files. Accessible-chromatin calls minus promoter calls test an enhancer-candidate heuristic on one mouse reference, not enhancer activity.

### Which threshold transfers?

The stored-threshold experiment supports calibrating the scanned genome when those thresholds give implausible coverage, not a universal best call fraction. In Sampled ranking, fixed-recipe final-layer-mean GENERator+Borzoi promoter probes had mean AUROC 0.91 over 15 species and AP 0.40 at 1% positives. This is not the frozen layer-13 probe or the bundled fine-tuned detector. AUROC measures how often a random positive outranks a random background window; it does not describe the background tail when 99% of windows are background.

In Chromosome scans, reference promoters cover 0.6% of mouse chromosome 19, 6% of fly arm 2L and 9% of *Arabidopsis* chromosome 4. Accessible chromatin covers 2%, 7% and 16% in those regions. The measured 1% call-fraction scans miss most elements in the compact genomes. Reference base coverage motivates considering a larger window fraction, but does not numerically determine it because window support and merging form the final calls.

Frozen GENERator promoter probes trained without the target and scanned with `--call-fraction 0.05` gave 75–80% call precision on 6 Mb of *Arabidopsis* chromosome 4, versus Sampled ranking top-1% precision 0.36. On 6 Mb of fly 2L, call precision was 47–59%, versus Sampled ranking top-1% precision 0.16. See [scan settings](reference-detectors.md).

On fly 2L, a k-mer promoter detector trained without fly produced 2,386 calls at its stored threshold. The calls merged over most of the arm, with base-pair precision 0.06 and median boundary error 6.8 kb. Stored GENERator accessible-chromatin thresholds called 36–49% of a 6 Mb region there. Scans report called sequence fraction and warn above 25%.

### Should repeats be filtered?

Repeat filtering helped Borzoi promoter calls, but had no consistent benefit for fine-tuned GENERator. In Chromosome scans of mouse chromosome 19, 56% of Borzoi promoter calls matched EPDnew. Another 10% matched RefSeq transcript starts or ENCODE elements absent from EPDnew. `bridge evaluate-calls --also NAME=BED` reports reference tiers separately. Of the remaining third, three quarters (202 of 273) lay in L1 elements, 186 of them in the young families L1Md_T, _A and _F. Median divergence from consensus was 3%, versus 19% for all repeats on the chromosome. Across Borzoi-based detectors in mouse, 23–39% of promoter calls lay in young L1 elements. Young-L1 calls made up 36–39% of joined GENERator+Borzoi promoter calls and none for GENERator alone. A full-length L1 has its own promoter at its 5′ end, but these calls' activity was not tested. Soft-masking marks repetitive genome sequence; the following filters exclude calls or windows with more than half their sequence soft-masked. Filtering also loses repeat-derived reference elements, including 3% of the reference promoters and 13% of the reference accessible chromatin in that comparison.

- **Borzoi, mouse chromosome 19, filtering after scanning:** promoter calls fell from 831 to 603. Precision rose from 0.56 to 0.76 and recall changed from 0.69 to 0.68. With `--call-fraction 0.01`, precision rose from 0.49 to 0.68 and recall changed from 0.73 to 0.72. Accessible-chromatin precision changed from 0.53 to 0.56 and recall from 0.49 to 0.45.
- **K-mer windows, `--max-masked-fraction 0.5`:** mouse chromosome 19 promoter precision rose from 0.40 to 0.50 at recall 0.53. With `--call-fraction 0.01`, precision rose from 0.38 to 0.54 and recall changed from 0.55 to 0.50. Rat chromosome 20 promoter precision rose from 0.20 to 0.24; accessible-chromatin precision rose from 0.15 to 0.17.
- **Fine-tuned GENERator, `--max-masked-fraction 0.5`, a quarter of mouse chromosome 19:** promoter precision rose from 0.34 to 0.38 with `--call-fraction 0.01`, but fell from 0.77 to 0.68 with the stored threshold. Accessible-chromatin precision fell from 0.54 to 0.51 and from 0.49 to 0.42 under those thresholds. These detectors do not produce the L1 calls.

### What do calls add to annotation?

This comparison concerns centred-window, no-flank fine-tuned GENERator promoter detectors, not the bundled tile-trained files. It does not establish that detector calls generally complement or replace annotation. Setting: **Chromosome scans**. Annotation calls extend 250 bp either side of transcript starts using RefSeq in mouse and fly, and RefSeq on TAIR10.1 in *Arabidopsis*. Rows compare annotation-centred calls with detector calls against EPDnew; columns give element precision and recall. Mouse uses the stored threshold; fly and *Arabidopsis* use `--call-fraction 0.1`.

| Promoter region | Annotation precision | Annotation recall | Detector precision | Detector recall |
| --- | ---: | ---: | ---: | ---: |
| Mouse chr19 | 0.74 | 0.80 | 0.77 | 0.53 |
| Fly 2L | 0.82 | 1.00 | 0.49 | 0.73 |
| *Arabidopsis* chr4 | 0.65 | 0.92 | 0.71 | 0.79 |

Away from annotated starts, none of the 12 mouse or 561 fly promoter calls matched the reference. The 207 *Arabidopsis* calls away from starts had precision 0.06 and recall 0.01. EPDnew is built around annotated genes and cannot credit promoters of unannotated genes. The annotations use transcript data; sequence-predicted gene models were not compared.

Setting: **Chromosome scans**, the same annotation-centred baseline against each species' accessible-chromatin reference. Rows identify the scanned regions; columns give element precision and recall. Mouse uses the GENERator+Borzoi probe at its stored threshold; fly and *Arabidopsis* use fine-tuned GENERator detectors with a 5% call fraction.

| Accessible-chromatin region | Annotation precision | Annotation recall | Detector precision | Detector recall |
| --- | ---: | ---: | ---: | ---: |
| Mouse chr19 | 0.63 | 0.09 | 0.65 | 0.47 |
| Fly 2L | 0.48 | 0.35 | 0.57 | 0.22 |
| *Arabidopsis* chr4 | 0.62 | 0.46 | 0.80 | 0.22 |

Away from starts, mouse had 381 calls with precision 0.61 and recall 0.37. Fly had 442 calls with precision 0.52 and recall 0.15; *Arabidopsis* had 165 with precision 0.77 and recall 0.05. Mouse CpG islands alone gave promoter precision 0.61 and recall 0.46. Whole phastCons conserved elements gave precision 0.01–0.09. Including coding exons makes the phastCons comparison a crude baseline, not a test of conservation.

## How uncertain are ranking differences?

Small single-species differences in Sampled ranking need not be resolved. With 1,500 background windows, the top-scoring 1% of the fine-tuned promoter predictions contained 3 to 14 background windows. Precision 0.5 and 0.9 differ by about six windows. Resampling fine-tuned windows from species excluded from fitting gave 95% top-1% precision intervals with median widths 0.16 for promoters, 0.13 for accessible chromatin and 0.10 for enhancer candidates. Paired-difference median widths were about 0.2 for promoters and 0.12–0.16 for the other features. Single-species differences resolve only above roughly 0.06–0.10. Single-window resampling and one training run per fold omit window dependence and variation between training runs.

## Do enhancer-candidate scores distinguish accessible chromatin?

In **Sampled ranking**, frozen final-layer-mean GENERator+Borzoi probes separated enhancer-candidate windows from other accessibility windows with mean AUROC 0.65 (0.46–0.76 across species). Removing negative accessibility windows that overlapped sampled promoter windows gave 0.64; it did not remove all promoter-proximal windows or alter the positives. These centred-window tables and H3K27ac-based labels differ from the bundled fine-tuned detectors' tile tables. Fine-tuning, longer windows and final atlas or ENCODE V4 labels were not tested for this contrast.

Setting: **Chromosome scans**, a quarter of mouse chromosome 19. The GENERator+Borzoi enhancer-candidate probe gave precision 0.20 at recall 0.54 with stored thresholds. Accessible-chromatin calls from the GENERator+Borzoi probe excluding promoter calls gave precision 0.24 at that recall. With `--call-fraction 0.01`, enhancer-candidate probe precision was 0.25 versus 0.32 for accessible-chromatin calls excluding promoter calls, at recall 0.35. This supports [subtracting promoter calls from accessible-chromatin calls](usage.md#candidate-enhancers) for these probe detectors on this reference, not filtering enhancer-detector calls by promoter proximity. The reference is not an enhancer-activity assay. These results do not establish behaviour under other enhancer-candidate definitions.

## Comparison with GENEB

GENEB supports feature- and clade-specific encoder selection, but does not establish BRIDGE-LM's transfer or scan accuracy. GENEB (Ledneva et al., 2026) probes 40 frozen DNA models on 100 tasks. In the GENEB setting, Matthews correlation coefficient (MCC) is 1 for perfect classification and 0 at chance; MCC is not precision. Multi-species generative models lead on promoters, with GENERator-3B at 0.774 and GENERator-1.2B at 0.768. Enformer leads on enhancer candidates at 0.539 and regulatory tasks at 0.604. BRIDGE-LM's ranking tests likewise favour GENERator for promoters and track models for mammalian chromatin.

In the GENEB setting, matched comparisons favour multi-species over human-only pre-training, most for accessibility at +0.076 MCC. Plant models exceed human models on plant long non-coding RNA tasks by 0.18. With ten labelled examples per class, mean MCC falls from 0.49 to 0.25. Those observations distinguish fitting a fresh probe from adapting a transferred probe.

GENEB fits and tests within each labelled task; BRIDGE-LM tests transfer, such as fitting on 14 species and testing on a 15th. GENEB does not establish precision at 1% prevalence.

GENEB ranks Omni-DNA 1B among its first three models for promoters, mouse enhancer candidates and accessibility. LucaOne and GENA-LM large are within 0.08 MCC of Omni-DNA on those tasks. Those within-task ranks do not establish cross-species transfer.

Its Evo is prokaryotic Evo-1, not Evo 2; Nucleotide Transformer v2 500M, Borzoi and AlphaGenome are absent. Its GENA-LM-Large-T2T is human-trained despite its multi-species grouping. Layer, truncation, strand handling, probe penalty and threshold are set in its code but not stated in the paper. Its appendix shows rank correlation as low as 0.44 between penalties with full data. Fine-tuning and pooling comparisons are explicitly untested, so the benchmarks do not share a fixed protocol.

## Scan cost

Dense-trunk scan timings apply to the measured hardware and construction, not every encoder or detector. A dense encoder scores a 65–197 kb core per run; scanning 61 Mb took 4.5 minutes with Borzoi against 3.7 hours with all-layer GENERator-v2 1.2B on an A10G. These are not timings for the bundled layer-13, flank-500 fine-tuned detectors.

LucaOne processed 4.5 windows per second on an A10G, about an eighth of GENERator's throughput. Embedding the region benchmark's 84,611 distinct 500 bp windows would take an estimated six GPU hours. LucaOne was validated but not benchmarked for accuracy.

An earlier centred-window, no-flank GENERator-v2 1.2B fine-tuning run at layer 13 on about 25,000 windows for 3 epochs took 11 minutes on an A10G. This does not time training the larger bundled genome-tile tables.

## Open questions

The measurements establish comparisons, not the mechanisms behind them. These questions remain untested:

- Why does GENERator's middle-layer last token transfer better? The [causal-context explanation](#which-layer-and-pooling) is an interpretation.
- What do the [young-L1 promoter calls](#should-repeats-be-filtered) represent? Their promoter activity and the reason for the signal are unknown.
- Why does [fine-tuning](#fine-tuning-or-a-frozen-probe) improve promoters more than accessible chromatin?
- Why do [flanks](#how-much-flanking-sequence) lower enhancer-candidate AP in human and fly?
- What limits distal accuracy in mammals? The tested [recipe and table changes](#do-recipe-or-table-changes-raise-distal-accuracy) gave no resolved accessibility gain in both rat and cattle for one fold. That does not rule out gains from these changes elsewhere. Labels kept per tissue, more related species and track-model inputs remain untested with fine-tuning here.
