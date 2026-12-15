# Results: what the top-ranked windows contain

This page continues [results.md](results.md), which defines the species groups, measures and detector constructions used here.

**What does AP 0.3 for a distal element mean here? Top-ranked tiles can be strongly enriched even when many lack a reference label.**

The top-ranked selection contains N distal tiles, with N equal to the count of target-labelled distal tiles; precision then equals recall. Target share counts the requested label. Any-reference share includes that target plus start-site, accessibility or enhancer-candidate labels, so the columns overlap. It is not applicable to human and mouse enhancer candidates because tiles touching another registry element are excluded. Fractions run from 0 to 1, higher is better. AUROC is the chance that a labelled tile outscores an unlabelled tile, with ties counting half. All rows reuse the same detector constructions, atlas selection and human/fly anomaly as the AP tables.

| Species | Element | Random-ranking target share, fraction | Top-ranked target share, fraction | Top-ranked any-reference share, includes target |
| --- | --- | --- | --- | --- |
| human | accessible | 0.02 | 0.32 | 0.57 |
| human | enhancer candidate | 0.23 | 0.49 | not applicable |
| mouse | accessible | 0.009 | 0.40 | 0.54 |
| mouse | enhancer candidate | 0.05 | 0.51 | not applicable |
| rat | accessible | 0.02 | 0.32 | 0.39 |
| rat | enhancer candidate | 0.04 | 0.34 | 0.36 |
| zebrafish | accessible | 0.09 | 0.52 | 0.54 |
| zebrafish | enhancer candidate | 0.04 | 0.38 | 0.61 |
| fly | accessible | 0.04 | 0.41 | 0.55 |
| fly | enhancer candidate | 0.53 | 0.71 | 0.71 |
| worm | accessible | 0.02 | 0.41 | 0.63 |
| worm | enhancer candidate | 0.22 | 0.71 | 0.71 |
| Arabidopsis | accessible | 0.11 | 0.70 | 0.70 |
| Arabidopsis | enhancer candidate | 0.03 | 0.51 | 0.69 |
| budding yeast | accessible | 0.01 | 0.28 | 0.39 |
| cattle | accessible | 0.005 | 0.33 | 0.36 |
| cattle | enhancer candidate | 0.006 | 0.28 | 0.34 |
| sea anemone | accessible | 0.02 | 0.02 | 0.02 |
| Candida | accessible | 0.17 | 0.43 | 0.43 |
| marine annelid | accessible | 0.005 | 0.12 | 0.12 |
| tunicate | accessible | 0.09 | 0.27 | 0.27 |

Whole-ranking AUROC is a different measure from top-ranked share; higher is better. Whole-ranking AUROC by species, 0 to 1 and higher-is-better: human: accessible 0.88, enhancer candidate 0.76. mouse: accessible 0.95, enhancer candidate 0.92. rat: accessible 0.90, enhancer candidate 0.84. zebrafish: accessible 0.90, enhancer candidate 0.86. fly: accessible 0.84, enhancer candidate 0.74. worm: accessible 0.86, enhancer candidate 0.92. Arabidopsis: accessible 0.95, enhancer candidate 0.95. budding yeast: accessible 0.92. cattle: accessible 0.95, enhancer candidate 0.95. sea anemone: accessible 0.61. Candida: accessible 0.79. marine annelid: accessible 0.87. tunicate: accessible 0.71.

**AUROC is 0.84 to 0.95 in 16 of the 21 rows.** The exceptions are enhancer candidates in human and fly and accessible chromatin in sea anemone, Candida and tunicate. The data do not establish why these rows differ. **Cattle shows enrichment despite a rare positive label.** In cattle 0.5% of distal tiles are accessible, and 33% of the top-ranked tiles are, which is 62 times the random share. In rat the enrichment is 21-fold. **Some top tiles have reference labels for another element.** Of the top tiles for accessible chromatin in human, 32% are accessible and a further 25% have an enhancer-candidate or start-site label. In zebrafish, 23% of the top enhancer-candidate tiles have accessibility labels but no candidate label. An unlabelled tile is not thereby shown to be an element.

Candidate recovery increases with retained-context count in five of six species; fly is the exception. Each recovered fraction uses candidate tiles within its own context-count stratum as denominator, and the same top N selection as above. Contexts are tissues, cell types or stages selected using accessibility labels on these evaluation tiles. The Arabidopsis five-or-more-context result is not measured because that stratum has fewer than 20 tiles.

| Species | Retained contexts labelling tile | Candidate tiles in stratum, count | Stratum share recovered among top N, fraction |
| --- | --- | --- | --- |
| rat | two | 1,775 | 0.23 |
| rat | three or four | 852 | 0.43 |
| rat | five or more | 288 | 0.70 |
| zebrafish | two | 1,623 | 0.31 |
| zebrafish | three or four | 923 | 0.45 |
| zebrafish | five or more | 295 | 0.56 |
| fly | two | 2,097 | 0.70 |
| fly | three or four | 2,262 | 0.67 |
| fly | five or more | 2,073 | 0.75 |
| worm | two | 1,149 | 0.60 |
| worm | three or four | 986 | 0.75 |
| worm | five or more | 387 | 0.90 |
| Arabidopsis | two | 175 | 0.42 |
| Arabidopsis | three or four | 90 | 0.66 |
| Arabidopsis | five or more | fewer than 20 | not measured |
| cattle | two | 295 | 0.24 |
| cattle | three or four | 146 | 0.31 |
| cattle | five or more | 26 | 0.58 |

This association does not identify tissue specificity as the cause of errors; relabelling and alternative context selections were not evaluated.

**Start-site top-ranked share.** These percentages use N equal to the number of reference-start tiles, not the scan threshold. Distance scores and full combiners retain their definitions above. Intervals resample genome blocks; see [`scripts/lattice/ltop.py`](../scripts/lattice/ltop.py).

| Species | Random-ranking share, % | Annotation-distance top-ranked share, % | Predicted-start-distance top-ranked share, % |
| --- | --- | --- | --- |
| human | 0.5% | 61% | 57% |
| mouse | 0.4% | 63% | 48% |
| rat | 0.2% | 62% | 40% |
| zebrafish | 0.4% | 52% | 22% |
| fly | 5.7% | 81% | 76% |
| worm | 3.6% | 14% | 16% |
| Arabidopsis | 11% | 60% | 78% |
| budding yeast | 23% | 81% | 79% |
| cattle | 0.2% | 22% | 36% |
| sea anemone | 1.3% | 30% | 26% |
| Candida | 24% | 82% | 78% |
| marine annelid | 5.7% | 57% | 40% |
| tunicate | 6.8% | 39% | 23% |
| green alga | 2.3% | 32% | 17% |

The following methods use the same reference-sized selection; top-ranked share is a percentage, higher is better.

**Cross-validation species**. These reference-sized selections measure top-ranked share, not AP; percentages are higher-is-better.

| Species | Detector top-ranked share, % | 95% block interval | Predicted-gene combiner share, % | 95% block interval | Annotation combiner share, % | 95% block interval |
| --- | --- | --- | --- | --- | --- | --- |
| human | 62% | (59% to 66%) | 66% | (62% to 70%) | 72% | (68% to 76%) |
| mouse | 63% | (57% to 67%) | 61% | (56% to 67%) | 73% | (68% to 78%) |
| rat | 64% | (52% to 71%) | 65% | (53% to 72%) | 73% | (65% to 77%) |
| zebrafish | 48% | (42% to 53%) | 46% | (40% to 51%) | 57% | (51% to 63%) |
| fly | 70% | (67% to 73%) | 77% | (75% to 79%) | 81% | (79% to 83%) |
| worm | 34% | (32% to 36%) | 36% | (34% to 39%) | 37% | (34% to 39%) |
| Arabidopsis | 84% | (82% to 86%) | 84% | (82% to 86%) | 82% | (80% to 84%) |
| budding yeast | 87% | (86% to 87%) | 84% | (83% to 85%) | 87% | (86% to 87%) |

**Independent test species**. These reference-sized selections measure top-ranked share, not AP; percentages are higher-is-better.

| Species | Detector top-ranked share, % | 95% block interval | Predicted-gene combiner share, % | 95% block interval | Annotation combiner share, % | 95% block interval |
| --- | --- | --- | --- | --- | --- | --- |
| cattle | 63% | (58% to 69%) | 64% | (59% to 69%) | 67% | (60% to 72%) |
| sea anemone | 54% | (49% to 57%) | 56% | (53% to 59%) | 65% | (62% to 68%) |
| Candida | 87% | (86% to 88%) | 84% | (83% to 85%) | 86% | (84% to 87%) |

**Species absent from pre-training, based on inferred nuclear-genome absence**. These reference-sized selections measure top-ranked share, not AP; percentages are higher-is-better.

| Species | Detector top-ranked share, % | 95% block interval | Predicted-gene combiner share, % | 95% block interval | Annotation combiner share, % | 95% block interval |
| --- | --- | --- | --- | --- | --- | --- |
| marine annelid | 66% | (64% to 68%) | 67% | (65% to 69%) | 76% | (74% to 77%) |
| tunicate | 43% | (41% to 45%) | 46% | (44% to 48%) | 56% | (54% to 57%) |
| green alga | 30% | (28% to 32%) | 37% | (35% to 39%) | 43% | (41% to 45%) |

Joined with an annotation, the detector has a higher share than the detector alone in eleven of the fourteen species and a higher share than the annotation alone in thirteen ; fly has 81% against 81%.
