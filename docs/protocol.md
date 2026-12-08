# Evaluation protocol

Fixed on 2026-12-08, before any of the work it governs. It replaces the ranking
test of [methodology.md §8](methodology.md#8-evaluation-what-each-number-means) as the basis
for claims about new work; the reasons are in
[findings.md §9](findings.md#9-what-the-evaluation-hid). Results measured under
it are recorded in [results.md](results.md) whatever they are. A change to
this file after that date is listed at its end with its reason.

## 1. What is being asked

Can evidence of different kinds, combined, locate regulatory elements in a
genome that has no functional data better than the best single kind? The kinds
are sequence models, gene structure, and the genomes of relatives. A
combination of sequence models alone was tested and did not help
([findings.md §8](findings.md#8-what-was-tried-and-did-not-help)).

## 2. Tiers: what a run is allowed to use

| Tier | Inputs for the target genome |
| --- | --- |
| T0 | the assembly |
| T1 | T0 and gene models: predicted from the assembly, or an existing annotation (reported separately) |
| T2 | T1 and the genomes, annotations or functional data of other species |

No tier may use functional data of the target species. Every result names its
tier, and a method is compared with baselines of the same tier.

## 3. Targets and labels

The unit is a **tile**: one of the non-overlapping 500 bp windows that cover a
block of genome (§4). Tiles with more than 10% N are left out.

| Target | Positive tile | Left out of scoring | Negative tile |
| --- | --- | --- | --- |
| transcription start | contains a reference start site (EPDnew) | no start inside, but one within 250 bp | every other tile |
| accessible chromatin | at least 250 bp inside regions open in two or more experiments | any other overlap with a region open in one or more experiments | no overlap |
| enhancer candidate | at least 250 bp inside candidate enhancers of two or more contexts | any other overlap with a candidate enhancer | no overlap |

Accessible chromatin and enhancer candidates are scored on **distal** tiles:
those more than 1 kb from every reference start site and every annotated
transcript start. Accessible chromatin is also scored on all tiles.
Each tile also carries its G+C content, the share of soft-masked bases, and
its distance to the nearest annotated transcript start, for the strata of §7.

### Enhancers: two grades of evidence

An enhancer is a sequence that raises transcription from a promoter at a
distance. Only a reporter assay tests that directly, and no species has such
tests genome-wide, so the enhancer target has two grades and a claim names
its grade.

**Candidates (assay consensus), on the lattice.** A candidate enhancer is an
interval called from chromatin and transcription assays, not a tested one.
The source is the per-context consensus of
[EnhancerAtlas 3.0](http://singlecelldb.com/EnhancerAtlas3/downloadv3.php),
where a **context** is one tissue, cell type or developmental stage. Three
rules, fixed before any model was scored on these labels:

- a context is used only if at least 30 tiles lie in its intervals and those
  tiles are accessible (previous table) at least twice as often as tiles in
  general; the numbers kept and dropped are in
  [results.md §2](results.md#2-enhancer-labels);
- intervals longer than 5 kb are not positives, and tiles they touch are
  left out;
- a negative tile overlaps no interval of any context, kept or dropped.

Human and mouse are the exception. Their atlas has hundreds of contexts, and
tiles named by two of them make up half of the human lattice and a third of
the mouse one, so the rule above marks nothing out. For these two species the
candidate label is the distal enhancer-like element of the ENCODE registry
(version 4): positive with at least 250 bp inside such an element, negative
with no overlap with any registry element. The atlas label is reported
beside it.

The share of positive tiles depends on how many contexts a species has been
studied in, so average precision is not comparable between species; methods
are compared within a species, and means over species are means of
differences. Budding yeast is reported but kept out of the mean: four fifths
of its tiles lie within 1 kb of a gene start, so it has almost no distal
class. Candidate labels share assays with the accessible-chromatin label, so
the two targets are not independent.

**Reporter-tested sequences, off the lattice.** Two sets in which inactive
sequences were tested too, scored by detectors that saw no label of the
species the sequence comes from:

| Set | Sequences | Measure |
| --- | --- | --- |
| [VISTA](https://enhancer.lbl.gov/) | human and mouse elements tested in mouse embryos at day 11.5: 1,205 active and 1,078 inactive human, 674 and 660 mouse | area under the ROC curve and average precision for active against inactive; an element's score is the highest of its 500 bp windows, stepped by 250 bp |
| [DeepSTARR](https://doi.org/10.1038/s41588-022-01048-5) | 20,593 fly sequences of 249 bp from the held-out chromosome arm, activity measured in S2 cells with two core promoters | rank correlation of the score with measured activity |

A gain on candidates without a gain on reporter-tested sequences means the
assay consensus was learned, not enhancer activity, and is reported so.

## 4. Test lattice

For each species, blocks of 1 Mb are placed at random (fixed seed) on the
assembled chromosomes, without overlap, and cut into tiles: 45 blocks for
genomes above 500 Mb, 20 blocks for smaller ones, and every chromosome whole
for budding yeast. Tiles keep the genome's own share of positives; nothing is
reweighted. The blocks are the units of resampling (§7).

## 5. Species

**Development species** are those of the existing reference tables. Every
choice made so far was made on them, so results on them are development
results. The lattice is built for the eight that have both targets: human,
mouse, rat, zebrafish, fly, worm, *Arabidopsis*, budding yeast.

**Sealed species** are species whose functional data this project has not yet
read. Their labels are built once the methods are fixed, and are scored once.
Fixed: cattle (liver transcription starts and liver accessible chromatin on
one assembly, candidate enhancers of eight contexts), the sea anemone
*Nematostella vectensis* (starts and accessible chromatin from one study),
and the yeast *Candida albicans*. A plant is added once its start sites and
accessible regions are on one assembly: barley, else rice. Chicken is not
eligible, because its start sites were used in training. The label rules
for the sealed species are in the last entry of [Changes](#changes).

## 6. Splits

A detector or combiner scored on a species has not been trained on labels of
that species. Combiners are trained on the tiles of the other development
species, with every input score produced by a model that did not see the
species the tile belongs to. Two regimes are reported: one species left out,
and a whole clade left out (the three mammals together). Where a model was
trained by others on data of a development species (Borzoi on human and mouse
tracks, a gene predictor on that species' annotation), the result is marked
as exposed and kept out of the transfer summary.

## 7. Measures and uncertainty

Primary endpoints, per species and as the mean over species:

1. transcription starts: average precision on the lattice;
2. accessible chromatin on distal tiles: average precision on the lattice;
3. enhancer candidates on distal tiles: average precision on the lattice,
   reported beside the measures on reporter-tested sequences (§3).

Secondary: average precision on all tiles for accessible chromatin; recall at
a precision of 0.5; precision of the 1,000 highest-scoring tiles; the same
within strata of G+C, of soft-masked share, and of distance to a gene start.
Tiles with equal scores share one threshold, so no measure depends on the
order of tied tiles.

Intervals are 95% percentile intervals from 1,000 resamples of blocks.
A difference between two methods is resampled on the same blocks for both.
Methods with random initialisation are run five times and the spread
reported; the fine-tuned detectors exist as one run each and are marked so.

## 8. Baselines

| Tier | Baselines |
| --- | --- |
| T0 | G+C content; CpG observed/expected; a 6-mer probe; a convolutional network trained on the same tables; each sequence model alone |
| T1 | tiles at predicted gene starts; tiles at annotated transcript starts |
| T2 | conserved non-coding sequence; elements of a relative carried over through an alignment |

## 9. When a combination counts

A combination is accepted for a target when, on the sealed species, the
interval of its difference from the best single input of the same tier lies
above zero for the mean over species. "Best single input" is chosen on the
development species only. On development species the same comparison is
reported as a development result. If no combination passes on the sealed
species, the documentation says so and describes the package as a set of
detectors with their baselines.

## 10. Exposure ledger

For every model used, [results.md](results.md) records which species'
genomes it was pre-trained on, which species' functional data or annotations
it was trained on, and therefore for which species its results count as
transfer.

## Changes

**2026-12-08, before any model was scored on enhancer labels.**

- Enhancers are a target again (§3, §7). The first version dropped them
  because the labels in hand had no evidence of enhancer function. Dropping
  the element left the package short of its purpose; the remedy is labels
  with stated evidence, so the target now has a candidate grade and a
  reporter-tested grade.
- Zebrafish accessible chromatin counts a tile as positive when it is open
  in one or more developmental stages, not two: the zebrafish reference is a
  developmental series with one experiment per stage.
- The sealed species are named (§5).
- The gene predictor used for tier T1 (Helixer) was trained or validated on
  the annotation of every development species and of every sealed species
  named in §5, so its results on all of them are exposed (§6). Transfer of
  predicted gene starts can only be claimed from a species outside its
  training whose start sites have been mapped; until one is scored, no such
  claim is made.

**2026-12-08, after the first results were recorded.**

- Tied scores share one threshold (§7). The first scoring code ranked tied
  tiles by their position in the genome and counted each as a threshold of
  its own, so a score with many ties, such as the distance to a gene start,
  got an AP that depended on tile order. Every table in
  [results.md](results.md) was recomputed. What changed is in
  [results.md §10](results.md#10-how-the-numbers-were-produced).

**2026-12-08, before any model was scored on a sealed species.** These rules
were set from the label files alone; no detector had been run on a sealed
genome.

- **Reference start sites of the sealed species.** Each has measured start
  clusters and an annotation. For every annotated transcript start, the
  cluster of highest expression on the same strand that lies from 1,000 bp
  upstream to 100 bp downstream is the reference start, if its expression is
  at least 1 (tags per million) and, where the source lists samples, at
  least two samples show it. This is how EPDnew, the source for the
  development species, arrives at one validated start per gene. A tile that
  holds a measured cluster which is not a reference start is left out.
  Because this label leans on the annotation, a second one is reported
  beside it: a tile is positive if it holds any measured start that passes
  the expression and sample rule.
- **Sources.** Cattle starts come from RAMPAGE of four livers
  ([Goszczynski et al. 2021](https://doi.org/10.1101/gr.267336.120)), not
  from the liver CAGE track first intended: that track gives neither a
  dominant position nor a count per cluster, and the initiator dinucleotide
  (a pyrimidine followed by a purine) is found at 20% of its cluster
  midpoints, the level of shifted positions, against 63% of the RAMPAGE
  5′ ends. Cattle accessible chromatin is two livers of GEO series
  GSE158414. *Nematostella* starts and accessible chromatin are the two
  replicates each of GSE307384. *Candida* starts are the YeasTSS clusters,
  and its accessible chromatin the three parental controls of GSE284528; the
  other samples of that series are drug-adapted strains.
- ***Candida* is tiled whole**, like budding yeast: 20 padded megabase blocks
  do not fit in 14 Mb.
- **No plant is sealed.** Barley and rice still have their start sites and
  accessible regions on different assemblies.
- **What the sealed test compares.** The detectors scored on the sealed
  species are trained on all development species, and the combiner on the
  lattice tiles of all eight. Which single input is "best" and which
  combination is tested were fixed on the development species
  ([results.md](results.md)).
- **Training data changed on the development side.** The detectors are now
  fine-tuned on tiles drawn from whole genomes under the label rules of §3,
  with more species: five yeasts with measured starts, and pig, chicken and
  four dicots with measured accessible chromatin. Pig was added as a
  relative of cattle; no label of a sealed species entered training.
