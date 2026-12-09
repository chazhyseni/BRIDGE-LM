# Evaluation protocol

How the accuracy of BRIDGE-LM is measured. The results are in
[results.md](results.md). Every rule below was fixed before the models it
governs were scored: the label rules for a species before any model was run
on that species, and the comparison to be made on the sealed species before
their first score. The dated record is the history of this file.

## 1. The question

A genome has been assembled and no functional assay has been run on the
species. How well can its transcription start sites, its accessible chromatin
and its candidate enhancers be located, and does evidence of different kinds,
combined, locate them better than the best single kind?

## 2. Tiers: what a run may use

| Tier | Inputs for the target genome |
| --- | --- |
| T0 | the assembly |
| T1 | T0 and gene models: predicted from the assembly, or an existing annotation (reported separately) |
| T2 | T1 and the genomes, annotations or functional data of other species |

No tier uses functional data of the target species. Every result names its
tier, and a method is compared with baselines of the same tier. T2 was not
evaluated.

## 3. Unit: tiles on a test lattice

The unit is a **tile**: one of the non-overlapping 500 bp windows that cover a
block of genome. Tiles with more than 10% N are left out.

For each species, blocks of 1 Mb are placed at random (fixed seed) on the
assembled chromosomes, without overlap, and cut into tiles: 45 blocks for
genomes above 500 Mb and 20 blocks for smaller ones. Budding yeast and
*Candida albicans* are tiled whole, because 20 blocks do not fit in their
genomes. Tiles keep the genome's own share of positives; nothing is
reweighted. This set of tiles is the **lattice** of the species, and its
blocks are the units of resampling (§7).

## 4. Targets and labels

| Target | Positive tile | Left out of scoring | Negative tile |
| --- | --- | --- | --- |
| transcription start | contains a reference start site | no start inside, but one within 250 bp | every other tile |
| accessible chromatin | at least 250 bp inside regions open in two or more experiments | any other overlap with a region open in one or more experiments | no overlap |
| enhancer candidate | at least 250 bp inside candidate enhancers of two or more contexts | any other overlap with a candidate enhancer | no overlap |

Accessible chromatin and enhancer candidates are scored on **distal** tiles:
those more than 1 kb from every reference start site and every annotated
transcript start. Accessible chromatin is also scored on all tiles. For
zebrafish one experiment suffices for a positive tile, because its reference
is a developmental series with one experiment per stage.

**Reference start sites.** For the development species (§5) they are the
[EPDnew](https://epd.expasy.org/epd/) promoters: one start per gene promoter,
chosen from mapped 5′ ends of transcripts. For the sealed species the same
kind of label is built from measured start clusters and the annotation. For
every annotated transcript start, the cluster of highest expression on the
same strand that lies from 1,000 bp upstream to 100 bp downstream is the
reference start, if its expression is at least 1 tag per million and, where
the source lists samples, at least two samples show it. A tile that holds a
measured cluster which is not a reference start is left out. Because this
label leans on the annotation, a second one is reported beside it for the
sealed species: a tile is positive if it holds any measured start that passes
the expression and sample rule.

**Enhancer candidates.** An enhancer is a sequence that raises transcription
from a promoter at a distance. Only a reporter assay tests that directly, and
no species has such tests genome-wide. The enhancer target therefore has two
grades, and a claim names its grade.

*Candidates, on the lattice.* A candidate enhancer is an interval called from
chromatin and transcription assays, not a tested one. The source is the
per-context consensus of
[EnhancerAtlas 3.0](http://singlecelldb.com/EnhancerAtlas3/downloadv3.php),
where a **context** is one tissue, cell type or developmental stage:

- a context is used only if at least 30 tiles lie in its intervals and those
  tiles are accessible (table above) at least twice as often as tiles in
  general ([results.md §2](results.md#2-labels));
- intervals longer than 5 kb are not positives, and tiles they touch are left
  out;
- a negative tile overlaps no interval of any context, used or not.

Human and mouse are the exception. Their atlas has hundreds of contexts, and
tiles named by two of them make up half of the human lattice and a third of
the mouse one. For these two species the candidate label is the distal
enhancer-like element of the ENCODE registry of candidate cis-regulatory
elements (version 4): positive with at least 250 bp inside such an element,
negative with no overlap with any registry element.

The share of positive tiles depends on how many contexts a species has been
studied in, so average precision is not comparable between species. Methods
are compared within a species, and means over species are means of
differences. Budding yeast is kept out of the mean: four fifths of its tiles
lie within 1 kb of a gene start. Candidate labels share assays with the
accessible-chromatin label, so the two targets are not independent.

*Reporter-tested sequences, off the lattice.* Two sets in which inactive
sequences were tested too, scored by detectors that saw no label of the
species the sequence comes from:

| Set | Sequences | Measure |
| --- | --- | --- |
| [VISTA](https://enhancer.lbl.gov/) | human and mouse elements tested in mouse embryos at day 11.5: 1,205 active and 1,078 inactive human, 674 and 660 mouse | area under the ROC curve and average precision for active against inactive; an element's score is the highest of its 500 bp windows, stepped by 250 bp |
| [DeepSTARR](https://doi.org/10.1038/s41588-022-01048-5) | 20,593 fly sequences of 249 bp from the held-out chromosome arm, activity measured in S2 cells with two core promoters | rank correlation of the score with measured activity |

A gain on candidates without a gain on reporter-tested sequences means the
assay consensus was learned, not enhancer activity, and is reported so.

## 5. Species

**Development species** are the eight with reference start sites and
accessible chromatin on one assembly: human, mouse, rat, zebrafish, fly, the
nematode *C. elegans*, *Arabidopsis* and budding yeast. Every choice of
method was made on them, so results on them are development results.

**Sealed species** are species whose functional data were not read until the
methods were fixed. Their labels were built under §4 from the label files
alone, and each was scored once.

| Sealed species | Start sites | Accessible chromatin | Enhancer candidates |
| --- | --- | --- | --- |
| cattle | RAMPAGE of four livers ([Goszczynski et al. 2021](https://doi.org/10.1101/gr.267336.120)) | two livers, GEO series GSE158414 | EnhancerAtlas 3.0, eight contexts |
| the sea anemone *Nematostella vectensis* | two replicates, GEO series GSE307384 | two replicates, same series | none |
| the yeast *Candida albicans* | [YeasTSS](http://www.yeastss.org/) clusters | three parental controls of GEO series GSE284528 | none |

No plant is sealed: for barley and rice the start sites and the accessible
regions are on different assemblies. Chicken and pig are not eligible,
because their data are in training.

## 6. Splits

A detector or combiner scored on a development species was not trained on
labels of that species. Detectors are trained with the species held out.
Combiners are trained on the tiles of the other development species, and
every input score of a tile comes from a model that did not see the tile's
species.

On the sealed species the shipped models are scored: detectors trained on all
development species, and combiners trained on the lattice tiles of all eight.
No label of a sealed species entered training. Pig was added to training as a
relative of cattle.

Where a model was trained by others on data of a scored species, the result
is marked as **exposed** and kept out of statements about transfer. That
concerns Borzoi, trained on human and mouse tracks, and the gene predictor
Helixer, trained or validated on the annotation of every development and
sealed species ([results.md §8](results.md#8-exposure)).

## 7. Measures and uncertainty

Primary endpoints, per species and as the mean over species:

1. transcription starts: average precision on the lattice;
2. accessible chromatin on distal tiles: average precision on the lattice;
3. enhancer candidates on distal tiles: average precision on the lattice,
   reported beside the measures on reporter-tested sequences (§4).

**Average precision** (AP) is the mean of the precision over the positive
tiles, taken down the ranking from the highest score. Precision is the share
of tiles above a threshold that are positive, so AP equals the share of
positive tiles for a random ranking and 1 for a perfect one.

Secondary: AP on all tiles for accessible chromatin; recall at a precision of
0.5; precision of the 1,000 highest-scoring tiles. Tiles with equal scores
share one threshold, so no measure depends on the order of tied tiles.

Intervals are 95% percentile intervals from 1,000 resamples of blocks. A
difference between two methods is resampled on the same blocks for both.
Combiners are trained with several seeds and the spread is reported; each
fine-tuned detector exists as one run.

## 8. Baselines

| Tier | Baselines |
| --- | --- |
| T0 | G+C content; CpG observed/expected; a probe on 6-mer counts; a probe on each frozen sequence model |
| T1 | distance to the nearest predicted gene start; distance to the nearest annotated transcript start |

## 9. When a combination counts

A combination is accepted for a target when, on the sealed species, the
interval of its difference from the best single input of the same tier lies
above zero for the mean over species. Which single input is best, and which
combination is tested, are chosen on the development species only. On the
development species the same comparison is reported as a development result.
