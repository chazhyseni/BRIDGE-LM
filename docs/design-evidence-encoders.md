# Design evidence: which encoder and read-out

This page holds the encoder and read-out comparisons behind the choices in [design-evidence.md](design-evidence.md). The four measurement settings named here (sampled ranking, genome tiles, chromosome scans, GENEB) are defined in [How to read this file](design-evidence.md#how-to-read-this-file).

Layer-13 last-token GENERator is supported by the sampled promoter probes and a separate fine-tuning pilot; frozen encoder choice also depends on target and species.

## Which layer and pooling?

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

## Does a hidden layer help?

A hidden layer gave mixed mean precision changes, without retained paired intervals, and was not adopted. **Setting:** Sampled ranking; frozen final-layer-mean GENERator joined with Borzoi; mean top-1% precision, not AP; linear probe versus a 512-unit hidden layer. Dropout and tested weight-decay values also change.

| Target | Linear-probe mean top-1% precision ↑ | Hidden-layer mean top-1% precision ↑ |
| --- | ---: | ---: |
| Promoters | 0.38 | 0.42 |
| Accessible chromatin | 0.24 | 0.29 |
| Enhancer candidates | 0.23 | 0.22 |

Honeybee promoter [AUROC](glossary.md#area-under-the-roc-curve-auroc) fell from 0.79 to 0.64. No paired interval was stored, so the difference's resolution is unknown; the measured architecture and fitting alternatives cover only the settings tested here.

## What does assay pre-training contribute?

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

## Which encoders lead the region benchmark?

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

## Do larger or alternative encoders help?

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

Omni-DNA, GENA-LM, GENERator-v2 3B and [PlantCaduceus](design-evidence.md#taxon-matched-pre-training) are available without bundled detectors. LucaOne has 1.8B parameters and encodes nucleic acid and protein; its accuracy was not benchmarked. The retained record is a job submission on an A10G; no validation result is retained ([verification](encoders.md#verification)). Its [timing estimate](design-evidence.md#scan-cost) identifies the workload.

## Do Evo 2 and AlphaGenome help on genome tiles?

Evo 2's result depends on its layer; AlphaGenome exceeds Borzoi in full-tile mean AP but does not generally exceed the fine-tuned detector. **Setting:** Genome tiles; frozen linear reference-table probes trained on other species, compared with a fine-tuned detector trained on different tile tables and species splits. Frozen GENERator-v2 has 1.2 billion parameters, layer 13 and last-token pooling; Evo 2 has 7 billion parameters and initially uses layer 28 mean pooling, following its authors' embedding example. Both read unflanked 500 bp tiles; the detector reads 500 bp flanks. “Joined Evo 2” concatenates frozen vectors under one fixed-recipe probe and is not bundled. **Population key:** the figure, individual-species values and layer-28 Evo 2 differences use a fixed-seed subset of 12 of 45 blocks or 10 of 20 blocks, with both yeasts whole, in eleven species from the [inventory](results.md#1-what-was-tested). AlphaGenome difference tables use every eligible tile. Layer selection and layer-26 evaluation use the separate subsets named below. [Full-tile detector results](results.md#1-what-was-tested) therefore use a different scoring population from the figure.

The figure reports AP for each model and species on the common Evo 2 subset; its highest point estimates do not establish resolved differences.

![Average precision, AP from 0 to 1 with higher better, for the fine-tuned detector and frozen GENERator-v2, Evo 2, Borzoi and AlphaGenome probes on the common eleven-species Evo 2 subset](figures/accuracy-encoders.svg)

The fitted systems differ in training tables, species exclusions and context, so their differences combine those changes with encoder choice and fine-tuning. AlphaGenome uses frozen `all_folds` trunk features with 262,144 bp input; the release trained on human/mouse assays over every interval of both genomes, with none held out. Human and mouse therefore illustrate performance within its assay-training species and are excluded from its mean differences. Review its non-commercial terms separately before reuse.

### Does layer-28 Evo 2 improve on frozen GENERator?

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

### Does AlphaGenome improve full-tile AP?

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

### Which Evo 2 layer works better?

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

### Does layer 26 remove the Evo 2 deficit?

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
