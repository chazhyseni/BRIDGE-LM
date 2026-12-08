# Evaluation protocol

Fixed on 2026-12-08, before any of the work it governs. It replaces the ranking
test of [methodology.md §8](methodology.md#8-evaluation-what-each-number-means) as the basis
for claims about new work; the reasons are in
[findings.md §9](findings.md#9-what-the-evaluation-hid). Results measured under
it are added to [findings.md](findings.md) whatever they are. A change to this
file after that date is listed at its end with its reason.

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

Accessible chromatin is also scored on **distal** tiles alone: those more than
1 kb from every reference start site and every annotated transcript start.
Regions marked "enhancer" are not a target: the reference has no evidence of
enhancer function ([findings.md §10](findings.md#10-the-enhancer-detectors-do-not-separate-enhancers-from-other-open-chromatin)).
Each tile also carries its G+C content, the share of soft-masked bases, and
its distance to the nearest annotated transcript start, for the strata of §7.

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
Candidates, subject to the data being usable: pig, cattle and chicken
(accessible chromatin), rice and barley, a second *Drosophila* species, a
second fungus. The final list is recorded here before scoring.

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
2. accessible chromatin on distal tiles: average precision on the lattice.

Secondary: average precision on all tiles for accessible chromatin; recall at
a precision of 0.5; precision of the 1,000 highest-scoring tiles; the same
within strata of G+C, of soft-masked share, and of distance to a gene start.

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

For every model used, [findings.md](findings.md) records which species'
genomes it was pre-trained on, which species' functional data or annotations
it was trained on, and therefore for which species its results count as
transfer.
