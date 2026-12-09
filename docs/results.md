# Results under the evaluation protocol

Every number here was measured under [protocol.md](protocol.md). Terms used
throughout:

- **tile**: one of the non-overlapping 500 bp windows that cover a block;
- **lattice**: the tiles of the randomly placed 1 Mb blocks of one genome,
  with the genome's own share of positives;
- **average precision (AP)**: the mean, over the positive tiles, of the share
  of positives among the tiles scored at least as high. A random score has an
  AP equal to the share of positive tiles, shown beside each result;
- **interval**: 95% percentile interval from 1,000 resamples of the blocks.

Results on the eight species below are development results: choices were
made on them. No sealed species has been scored.

## 1. The lattice

| Species | Assembly | Blocks | Tiles | Start sites | Accessible | Accessible, distal | Enhancer candidates, distal |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | hg38 | 45 | 90,000 | 488 (0.5%) | 2,235 (2.8%) | 1,544 (2.0%) | 13,449 (22.8%) |
| mouse | mm10 | 45 | 88,224 | 332 (0.4%) | 1,051 (1.3%) | 710 (0.9%) | 3,534 (4.9%) |
| rat | rn6 | 45 | 85,570 | 154 (0.2%) | 1,477 (1.8%) | 1,209 (1.5%) | 2,915 (4.0%) |
| zebrafish | danRer11 | 45 | 89,281 | 337 (0.4%) | 7,846 (9.5%) | 6,921 (8.6%) | 2,841 (3.9%) |
| fly | dm6 | 20 | 39,979 | 2,170 (5.7%) | 2,103 (6.9%) | 902 (3.8%) | 6,432 (52.8%) |
| worm | ce11 | 20 | 40,000 | 1,402 (3.6%) | 1,428 (4.4%) | 312 (2.3%) | 2,522 (22.0%) |
| *Arabidopsis* | TAIR10 | 20 | 39,996 | 4,110 (11.4%) | 6,336 (20.9%) | 1,326 (11.0%) | 276 (3.0%) |
| budding yeast | sacCer3 | 16 | 24,134 | 4,698 (23.3%) | 1,938 (9.5%) | 57 (1.2%) | 328 (7.3%) |

Tiles are those with at most 10% N. Each count is of positive tiles, and the
percentage is their share of the tiles scored for that target, which leaves
out the tiles the protocol sets aside. Yeast blocks are whole chromosomes, and
its annotation gives coding starts, not transcript starts.

The shares differ between species for reasons that are not biology. Human
start sites are 0.5% of tiles and yeast ones 23%, because the genomes differ
250-fold in size. Enhancer candidates are 3% of scored tiles in *Arabidopsis*
and 53% in fly, because the label depends on how many contexts were studied
(§2). AP is therefore compared between methods within a species, never
between species.

## 2. Enhancer labels

The candidate label comes from EnhancerAtlas 3.0, an atlas of enhancers
called per context (tissue, cell type or stage) from the agreement of
several assays. All 1,639 per-context files of its 26 species were
downloaded. What the files contain, measured on the lattice:

| Species | Contexts | Kept | Dropped: not enriched in accessible tiles | Dropped: fewer than 30 tiles | Tiles in two or more kept contexts |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 822 | 747 | 32 | 68 | 51.8% |
| mouse | 574 | 523 | 20 | 44 | 37.0% |
| rat | 18 | 16 | 0 | 2 | 3.5% |
| zebrafish | 20 | 14 | 3 | 4 | 3.4% |
| fly | 50 | 34 | 16 | 0 | 17.9% |
| worm | 12 | 11 | 1 | 0 | 12.3% |
| *Arabidopsis* | 23 | 6 | 17 | 0 | 1.3% |
| budding yeast | 26 | 16 | 7 | 6 | 5.4% |

A context can fail both checks. Four findings set the label rules of the
protocol:

1. **Contexts differ in what they hold.** In some, nine tiles in ten are
   accessible chromatin (zebrafish brain 87%, zebrafish shield-stage embryo
   92%). In others
   the intervals are accessible no more often than the genome, or less: 17 of
   the 23 *Arabidopsis* contexts fail the check, and tiles of the rosette-leaf
   context are accessible in 3% of cases against 21% for all tiles. An
   interval set that avoids accessible chromatin is not a set of enhancers by
   any definition in use, so such contexts are dropped.
2. **With hundreds of contexts the union is half the genome.** Tiles named by
   two or more kept contexts are 52% of the human lattice and 37% of the
   mouse one. For these two species the candidate label is the distal
   enhancer-like element of the ENCODE registry instead: 13,449 human and
   3,534 mouse tiles.
3. **Some intervals are too long to be elements.** 247,827 human intervals
   exceed 5 kb and touch 57% of the human tiles; the longest fly interval
   spans 445 kb. Intervals over 5 kb are not used as positives.
4. **Assemblies are as stated, but must be matched.** The rat files are on
   rn7 and the lattice on rn6. Taken as given, rat enhancer tiles were
   accessible at the genome's rate (1.8–2.7%); lifted to rn6, at 8–26%. The
   lift loses 10.8% of rat intervals. The fly files agree with dm6 as given.

Candidates and accessible chromatin overlap but are not the same label. In
zebrafish 68% of candidate tiles are accessible and 34% of accessible tiles
are candidates; in rat 29% and 64%; in human 12% and 98%, because the
registry draws on far more experiments than the accessible-chromatin
reference does.

None of these labels is a tested enhancer. The atlas and the registry call
intervals from chromatin and transcription assays. Tested activity enters
through the two reporter sets of [protocol.md §3](protocol.md#enhancers-two-grades-of-evidence).

## 3. Baselines

AP on the lattice, with the share of positives a random score would reach.
**Annotated start** scores a tile by its closeness to the nearest transcript
start of the species' curated annotation (tier T1). The other three use the
sequence alone (tier T0): G+C content, the ratio of observed to expected CpG,
and a linear probe on 6-mer counts trained on the reference tables of the
other species.

Transcription starts:

| Species | Random | G+C | CpG | 6-mer probe | Annotated start |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 0.005 | 0.20 | 0.19 | 0.29 (0.24–0.34) | 0.50 (0.44–0.55) |
| mouse | 0.004 | 0.32 | 0.23 | 0.36 (0.28–0.44) | 0.54 (0.46–0.63) |
| rat | 0.002 | 0.19 | 0.11 | 0.22 (0.13–0.32) | 0.52 (0.42–0.58) |
| zebrafish | 0.004 | 0.01 | 0.02 | 0.01 (0.01–0.02) | 0.39 (0.33–0.45) |
| fly | 0.057 | 0.06 | 0.11 | 0.09 (0.07–0.11) | 0.81 (0.79–0.84) |
| worm | 0.036 | 0.05 | 0.04 | 0.06 (0.05–0.07) | 0.12 (0.10–0.13) |
| *Arabidopsis* | 0.114 | 0.12 | 0.21 | 0.17 (0.14–0.20) | 0.59 (0.52–0.65) |
| budding yeast | 0.233 | 0.23 | 0.28 | 0.30 (0.29–0.32) | 0.81 (0.80–0.82) |

Accessible chromatin on distal tiles:

| Species | Random | G+C | CpG | 6-mer probe | Annotated start |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 0.020 | 0.06 | 0.03 | 0.06 (0.05–0.07) | 0.03 |
| mouse | 0.009 | 0.06 | 0.02 | 0.03 (0.02–0.04) | 0.01 |
| rat | 0.015 | 0.07 | 0.03 | 0.07 (0.06–0.09) | 0.02 |
| zebrafish | 0.086 | 0.18 | 0.08 | 0.15 (0.12–0.17) | 0.08 |
| fly | 0.038 | 0.07 | 0.03 | 0.08 (0.07–0.10) | 0.04 |
| worm | 0.023 | 0.09 | 0.02 | 0.10 (0.07–0.15) | 0.02 |
| *Arabidopsis* | 0.110 | 0.10 | 0.20 | 0.12 (0.09–0.14) | 0.12 |
| budding yeast | 0.012 | 0.03 | 0.03 | 0.06 (0.03–0.12) | 0.01 |

What the baselines say:

- **A curated annotation is the bar for transcription starts.** It reaches
  0.39–0.81 in seven species. In mammals G+C content alone reaches 0.19–0.32
  at a random level of 0.002–0.005, which is the CpG-island signal. Outside
  mammals no sequence baseline exceeds 0.30, and none is more than 0.10
  above its random level.
- **Worm is the exception** (0.12), and the reason lies in the reference.
  Of the worm tiles that hold an annotated start, 14% hold a reference start
  site (52–81% in the other seven species): the worm reference lists 7,120
  start sites, and the lattice alone has 6,293 tiles with an annotated start
  against 1,402 with a reference one. An annotated start that the reference
  lacks counts as an error, so worm AP understates any method that finds
  such starts.
- **Distal accessible chromatin has no cheap baseline.** Gene position is at
  the random level by construction, and G+C content or 6-mers reach 0.03–0.18.

## 4. Sequence models alone

The detectors score a tile from its 500 bp, or, for the track model, from
the 524 kb around it. None was trained on a reference label of the species
it is scored on; what each model saw of a species is in §9.

- **Fine-tuned language model**: GENERator fine-tuned on the reference tables
  of the other species.
- **Probe, language model**: a linear classifier on layer 13 of the frozen
  GENERator.
- **Probe, track model**: the same on the frozen Borzoi, a model trained by
  its authors to predict human and mouse assay tracks.
- **Probe, both**: one probe on the two representations joined.
- **Combined**: gradient-boosted trees over all the scores above, G+C, CpG
  and the soft-masked share, each also as its rank within the genome. The
  trees are trained on the lattice tiles of the other seven species.

Transcription starts:

| Species | Random | G+C | 6-mer probe | Fine-tuned language model | Probe, language model | Probe, track model | Probe, both | Combined |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.005 | 0.20 | 0.29 | 0.49 | 0.54 | 0.54 | 0.56 | 0.57 (0.53–0.60) |
| mouse | 0.004 | 0.32 | 0.36 | 0.46 | 0.53 | 0.50 | 0.55 | 0.60 (0.55–0.65) |
| rat | 0.002 | 0.19 | 0.22 | 0.47 | 0.46 | 0.49 | 0.50 | 0.52 (0.41–0.60) |
| zebrafish | 0.004 | 0.01 | 0.01 | 0.21 | 0.26 | 0.12 | 0.18 | 0.35 (0.29–0.42) |
| fly | 0.057 | 0.06 | 0.09 | 0.41 | 0.37 | 0.13 | 0.35 | 0.40 (0.37–0.43) |
| worm | 0.036 | 0.05 | 0.06 | 0.15 | 0.16 | 0.17 | 0.18 | 0.19 (0.16–0.22) |
| *Arabidopsis* | 0.114 | 0.12 | 0.17 | 0.60 | 0.72 | 0.38 | 0.72 | 0.62 (0.58–0.65) |
| budding yeast | 0.233 | 0.23 | 0.30 | 0.69 | 0.61 | 0.32 | 0.66 | 0.63 (0.61–0.65) |

Accessible chromatin on distal tiles:

| Species | Random | G+C | 6-mer probe | Fine-tuned language model | Probe, language model | Probe, track model | Probe, both | Combined |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.020 | 0.06 | 0.06 | 0.18 | 0.14 | 0.46 | 0.58 (0.53–0.62) | 0.42 (0.38–0.46) |
| mouse | 0.009 | 0.06 | 0.03 | 0.17 | 0.10 | 0.37 | 0.61 (0.57–0.65) | 0.52 (0.48–0.56) |
| rat | 0.015 | 0.07 | 0.07 | 0.15 | 0.13 | 0.36 | 0.38 (0.33–0.41) | 0.33 (0.30–0.36) |
| zebrafish | 0.086 | 0.18 | 0.15 | 0.29 | 0.21 | 0.18 | 0.19 (0.15–0.24) | 0.22 (0.17–0.27) |
| fly | 0.038 | 0.07 | 0.08 | 0.27 | 0.14 | 0.13 | 0.15 (0.12–0.18) | 0.16 (0.12–0.19) |
| worm | 0.023 | 0.09 | 0.10 | 0.31 | 0.33 | 0.08 | 0.27 (0.22–0.32) | 0.30 (0.25–0.35) |
| *Arabidopsis* | 0.110 | 0.10 | 0.12 | 0.39 | 0.36 | 0.21 | 0.32 (0.26–0.38) | 0.28 (0.23–0.34) |
| budding yeast | 0.012 | 0.03 | 0.06 | 0.30 | 0.35 | 0.03 | 0.19 (0.12–0.31) | 0.36 (0.26–0.46) |

Differences between methods, resampled on the same blocks; "above zero"
counts the species whose own interval lies above zero:

| Comparison | Mean difference in AP | Species above zero | Species below zero |
| --- | ---: | ---: | ---: |
| combined, minus the best single input (probe on both models) | +0.022 (+0.010 to +0.034) | 3 of 8 | 2 of 8 |
| combined without the track model, minus the language-model probe | −0.010 (−0.019 to +0.000) | 3 of 8 | 3 of 8 |
| language-model probe, minus the fine-tuned language model | +0.019 (+0.007 to +0.030) | 4 of 8 | 2 of 8 |

| Comparison | Mean difference in AP | Species above zero | Species below zero |
| --- | ---: | ---: | ---: |
| combined, minus the best single input (probe on both models) | −0.010 (−0.024 to −0.000) | 3 of 8 | 4 of 8 |
| sequence and predicted genes, minus combined sequence inputs | −0.012 (−0.024 to +0.005) | 4 of 8 | 3 of 8 |
| language-model probe, minus the fine-tuned language model | −0.036 (−0.052 to −0.021) | 0 of 8 | 4 of 8 |

- **Sequence models find transcription starts far above every cheap
  baseline**: 0.50–0.56 in mammals against 0.19–0.36 for G+C and 6-mers, and
  0.72 in *Arabidopsis* against 0.21 for the CpG ratio.
- **For starts, fine-tuning did not beat a probe on the frozen model** at the
  genome's own share of positives (probe +0.019). For accessible chromatin
  it did (probe −0.036). The ranking test of
  [design-evidence.md](design-evidence.md) had put the fine-tuned model ahead for both.
- **Combining sequence models gains little or nothing.** For starts the mean
  gain over the best single input is +0.022, with three species up and two
  down; without the track model there is none (−0.010). For distal
  accessible chromatin there is no gain. This agrees with what score
  averaging showed before
  ([design-evidence.md §7](design-evidence.md#7-options-measured-and-not-adopted)).
- **Distal accessible chromatin in mammals needs the track model**: 0.58 and
  0.61 in human and mouse, whose tracks it was trained on, and 0.38 in rat,
  which it never saw, against 0.10–0.18 for the language model.

## 5. Gene models as a second kind of evidence

A gene model says where genes lie, which a sequence model of 500 bp cannot
see. Two sources were tested. **Predicted genes** come from Helixer, a
network that predicts gene structure from the assembly alone, run on the
blocks. **Annotated genes** are the species' curated annotation.

- **Predicted gene start** and **annotated start** score a tile by its
  closeness to the nearest 5′ end of a gene.
- **Gene models combined** gives the trees the gene geometry of a tile and
  its base composition, but no sequence-model score. The geometry is the
  distance and side of the nearest gene start, the distance to the nearest
  coding start, the shares of the tile in a gene, coding sequence, 5′ UTR
  and intron, the distance to the nearest gene, and the number of genes
  within 50 kb.
- **Sequence and predicted genes**, **sequence and annotation** give the
  trees both kinds.

| Species | Random | Best sequence input | Predicted gene start | Gene models combined | Sequence and predicted genes | Annotated start | Sequence and annotation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.005 | 0.56 | 0.46 | 0.60 | 0.64 (0.59–0.68) | 0.50 | 0.68 (0.64–0.73) |
| mouse | 0.004 | 0.55 | 0.30 | 0.51 | 0.62 (0.57–0.68) | 0.54 | 0.77 (0.72–0.81) |
| rat | 0.002 | 0.50 | 0.31 | 0.50 | 0.56 (0.46–0.64) | 0.52 | 0.67 (0.57–0.74) |
| zebrafish | 0.004 | 0.18 | 0.17 | 0.30 | 0.42 (0.35–0.48) | 0.39 | 0.51 (0.44–0.59) |
| fly | 0.057 | 0.35 | 0.70 | 0.79 | 0.75 (0.73–0.78) | 0.81 | 0.81 (0.79–0.82) |
| worm | 0.036 | 0.18 | 0.13 | 0.22 | 0.26 (0.22–0.29) | 0.12 | 0.24 (0.21–0.27) |
| *Arabidopsis* | 0.114 | 0.72 | 0.75 | 0.82 | 0.82 (0.79–0.85) | 0.59 | 0.80 (0.76–0.82) |
| budding yeast | 0.233 | 0.66 | 0.77 | 0.77 | 0.77 (0.75–0.78) | 0.81 | 0.83 (0.81–0.84) |

| Comparison | Mean difference in AP | Species above zero | Species below zero |
| --- | ---: | ---: | ---: |
| sequence and predicted genes, minus predicted gene start | +0.158 (+0.145 to +0.174) | 7 of 8 | 0 of 8 |
| sequence and predicted genes, minus the best sequence input | +0.144 (+0.131 to +0.157) | 8 of 8 | 0 of 8 |
| sequence and predicted genes, minus combined sequence inputs | +0.122 (+0.111 to +0.133) | 6 of 8 | 0 of 8 |
| sequence and predicted genes, minus gene models combined | +0.043 (+0.034 to +0.053) | 6 of 8 | 1 of 8 |
| sequence and annotation, minus annotated start | +0.128 (+0.114 to +0.144) | 7 of 8 | 0 of 8 |
| sequence and annotation, minus annotation combined | +0.083 (+0.067 to +0.098) | 7 of 8 | 0 of 8 |
| sequence and annotation, minus sequence and predicted genes | +0.057 (+0.045 to +0.069) | 6 of 8 | 2 of 8 |

- **The two kinds of evidence together beat each alone.** Sequence models
  with predicted genes exceed the predicted gene start in 7 of 8 species
  (mean +0.158), the best sequence input in 8 of 8 (+0.144), the combined
  sequence inputs in 6 (+0.122) and the combined gene models in 6 (+0.043;
  fly is lower).
  This is the first combination in this project that passes the test of
  [protocol.md §9](protocol.md#9-when-a-combination-counts) on development
  species.
- **Sequence evidence improves on a curated annotation**: +0.128 over the
  annotated start, in 7 of 8 species (not fly). One reading: an annotation lists every
  transcript start, and the sequence models indicate which of them are used.
- **Most of the gain over the raw predicted start is in how gene geometry is
  read**: the trees on gene models and base composition alone add about
  0.12, and the sequence models a further 0.04.
- **Gene models do not help distal accessible chromatin** (−0.012), as
  expected of tiles chosen to be away from genes.
- Five runs of the combiner with different seeds: AP 0.61–0.66 in human,
  0.61–0.62 in mouse, 0.56–0.59 in rat, 0.40–0.42 in zebrafish, 0.74–0.77 in
  fly, 0.23–0.26 in worm, 0.82 in *Arabidopsis*, 0.76–0.77 in yeast.

**What limits these results.** Helixer was trained or validated on the
annotation of all eight species, so the predicted-gene rows show what gene
models contribute, not what a genome new to Helixer would get. Human and
mouse rows include the track model, which saw their tracks. The combiner
never sees a label of the held-out species; its inputs for a training tile
come from models that did not see that tile's species but did see the
held-out one, and this second-order path was not removed.

## 6. Enhancer candidates

The shipped enhancer detectors were trained on the old enhancer tables. The
question was whether labels with stated evidence (§2) change the result.
**Candidate labels** means a probe trained on the lattice tiles of the other
species, labelled as in §2. **Combined** is the trees of §4, trained on the
same candidate labels, over the scores of the old detectors.

| Species | Random | G+C | Fine-tuned language model | Probe, both, old labels | Probe, language model, candidate labels | Probe, both, candidate labels | Combined | Sequence and predicted genes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.228 | 0.46 | 0.60 | 0.53 | 0.53 | 0.56 (0.47–0.64) | 0.74 | 0.74 |
| mouse | 0.049 | 0.18 | 0.33 | 0.46 | 0.39 | 0.76 (0.72–0.80) | 0.58 | 0.62 |
| rat | 0.040 | 0.10 | 0.16 | 0.41 | 0.18 | 0.40 (0.34–0.45) | 0.36 | 0.40 |
| zebrafish | 0.039 | 0.10 | 0.18 | 0.22 | 0.21 | 0.22 (0.19–0.26) | 0.30 | 0.29 |
| fly | 0.528 | 0.44 | 0.70 | 0.69 | 0.76 | 0.77 (0.74–0.81) | 0.75 | 0.81 |
| worm | 0.220 | 0.23 | 0.44 | 0.37 | 0.51 | 0.50 (0.45–0.56) | 0.43 | 0.64 |
| *Arabidopsis* | 0.030 | 0.02 | – | 0.12 | 0.24 | 0.34 (0.26–0.44) | 0.17 | 0.34 |
| budding yeast | 0.073 | 0.05 | – | 0.36 | 0.12 | 0.10 (0.07–0.13) | 0.48 | 0.82 |

| Comparison | Mean difference in AP | Species above zero | Species below zero |
| --- | ---: | ---: | ---: |
| probe on both models: candidate labels, minus old labels | +0.106 (+0.091 to +0.120) | 4 of 7 | 0 of 7 |
| language-model probe on candidate labels, minus the fine-tuned language model | +0.027 (+0.016 to +0.038) | 5 of 6 | 1 of 6 |
| adding the track model to the probe on candidate labels | +0.103 (+0.092 to +0.115) | 3 of 7 | 0 of 7 |
| combined, minus the probe on both models with candidate labels | −0.031 (−0.047 to −0.017) | 2 of 7 | 4 of 7 |
| sequence and predicted genes, minus the same probe | +0.040 (+0.027 to +0.056) | 4 of 7 | 1 of 7 |

- **The labels matter.** The same probe on the same two representations
  gains 0.106 when trained on candidate labels instead of the old tables:
  0.46 to 0.76 in mouse, 0.37 to 0.50 in worm, 0.12 to 0.34 in
  *Arabidopsis*, with no species lower.
- **The track model carries the mammals**: adding it to the language-model
  probe lifts mouse from 0.39 to 0.76 and rat from 0.18 to 0.40. Mouse is
  exposed, since the registry labels and the track model's training tracks
  draw on largely the same body of experiments; rat is transfer.
- **Combining the old detectors does not beat one probe trained on the right
  labels** (−0.031). Adding predicted genes does (+0.040): human and worm gain
  most, mouse loses.
- Budding yeast is shown for completeness. Its candidates follow gene
  geometry (0.82), which is consistent with promoter-proximal elements, not
  with distal enhancers.

## 7. Reporter-tested sequences

Candidate labels come from chromatin assays. These two sets measure
activity, and include sequences that were tested and found inactive
([protocol.md §3](protocol.md#enhancers-two-grades-of-evidence)).

VISTA, active against inactive elements, area under the ROC curve (0.5 is
random):

| Score | Human elements | Mouse elements |
| --- | ---: | ---: |
| element length | 0.57 | 0.41 |
| G+C | 0.58 | 0.52 |
| fine-tuned enhancer detector (old labels) | 0.64 (0.62–0.66) | 0.66 (0.63–0.68) |
| language-model probe, old labels | 0.64 (0.62–0.66) | 0.64 (0.61–0.67) |
| language-model probe, candidate labels | 0.65 (0.63–0.67) | 0.67 (0.64–0.70) |
| the same, no mammal in training | 0.62 (0.60–0.64) | 0.62 (0.59–0.65) |
| probe trained on the other species' VISTA elements | 0.55 (0.53–0.57) | 0.66 (0.63–0.69) |

DeepSTARR, rank correlation of the score with activity measured in fly
cells (0 is random):

| Score | Developmental promoter | Housekeeping promoter |
| --- | ---: | ---: |
| CpG observed/expected | 0.17 | 0.22 |
| fine-tuned enhancer detector (old labels) | 0.10 | 0.07 |
| language-model probe on accessible chromatin, old labels | 0.15 (0.14–0.17) | 0.13 (0.12–0.14) |
| language-model probe, candidate labels | 0.22 (0.21–0.23) | 0.18 (0.17–0.20) |

- **Enhancer activity is predicted weakly by every detector.** On VISTA the
  best reach 0.65–0.67, and the intervals of old and new labels overlap. In
  fly the candidate labels raise the correlation from 0.15 to 0.22, yet a
  single number, the CpG ratio, reaches 0.17–0.22.
- **Training on reporter results of another species did not help** at this
  scale: a probe trained on about 1,200 mouse elements scores 0.55 on human
  elements, and runs with different seeds range from 0.47 to 0.56.
- By the rule of the protocol, the gain on candidates (§6) is a gain in
  predicting the assay consensus. It is not shown to be a gain in predicting
  enhancer activity.

## 8. What is and is not established

Established on the eight development species, with intervals:

1. Sequence models and gene models together locate transcription starts
   better than either alone, and sequence models improve on a curated
   annotation (§5).
2. Combining sequence models with each other gains little for starts and
   nothing for distal accessible chromatin (§4).
3. Enhancer detectors trained on labels with stated evidence rank candidate
   enhancers better than those trained on the old tables (§6).

Not established:

1. Any of this on a sealed species. None has been scored, so by
   [protocol.md §9](protocol.md#9-when-a-combination-counts) no combination
   is accepted yet.
2. What predicted genes contribute in a genome Helixer has not seen.
3. Prediction of enhancer activity, as opposed to enhancer-like chromatin
   (§7).

## 9. Exposure ledger

| Model | Labels or annotations it was trained on | Development species for which its result is transfer |
| --- | --- | --- |
| GENERator, frozen | none; pre-trained on eukaryotic genomes, and which of the eight they include was not checked | all eight |
| GENERator, fine-tuned | reference tables of the other species | all eight |
| Borzoi, frozen | human and mouse assay tracks | the six other than human and mouse |
| probes on frozen models | reference tables of the other species | as the model under them |
| probes on candidate labels | lattice tiles of the other species | as the model under them |
| Helixer | gene annotations of all eight species | none |
| combiners | lattice tiles of the other seven species | as their inputs |

## 10. How the numbers were produced

The scripts are in [`scripts/lattice/`](../scripts/lattice). They read and
write under the directory named by `BRIDGE_BENCH`. The steps that run models
on a GPU were run as jobs; everything after them runs on a CPU.

| Step | Script | What it does |
| --- | --- | --- |
| lattice | `lattice_build.py` | places the blocks, cuts the tiles, labels start sites and accessible chromatin |
| enhancer labels | `enh_labels.py` | context check and candidate labels from the atlas and the registry (§2) |
| sequence models | `lattice_job.py`, `kmer_embed.py` | frozen representations and scores of the held-out fine-tuned detectors, per tile |
| gene models | `genegeo.py` | gene geometry per tile from the Helixer predictions |
| probes | `lprobe.py`, `ltrain.py` | probes trained on the reference tables, and on lattice tiles of the other species |
| combiner | `lstack.py` | gradient-boosted trees, one species left out |
| scoring | `leval.py`, `base0.py`, `lres.py`, `lcompare.py`, `lpairs.py`, `lseeds.py`, `lreport.py` | AP, block resampling, paired differences, tables |
| reporter sets | `func_windows.py`, `func_job.py`, `lfunc.py`, `lvista.py` | windows, model runs and scores for VISTA and DeepSTARR |

Gene prediction used Helixer 0.3.8 with HelixerPost 0.4.0 and the released
models `vertebrate_v0.3_m_0080`, `invertebrate_v0.3_m_0100`,
`land_plant_v0.3_a_0080` and `fungi_v0.3_a_0100`, on each block with 200 kb
of flanking sequence. The fine-tuned detectors are the leave-one-species-out
folds of [design-evidence.md](design-evidence.md). Atlas files were taken from
`http://singlecelldb.com/EnhancerAtlas3/DataProcess/download/enhancer/` and
registry files from `https://downloads.wenglab.org/Registry-V4/` on
2026-12-08.

**Correction to the first version of this page.** Its AP ranked tied tiles
by genome position and counted each as a separate threshold. Tied tiles now
share a threshold, as in the usual definition, and
`tests/test_lattice_eval.py` checks that no measure depends on their order.
Of 722 scored method, species and target combinations, 17 moved by more
than 0.005 AP. All 17 are distances to an annotated or predicted gene
start, which tie in many tiles; the largest move is the predicted gene start
in rat, 0.37 to 0.31. The mean gain of the combination over the predicted
gene start went from +0.143 to +0.158 and over the annotated start from
+0.113 to +0.128. No other mean difference moved by more than 0.002, and no
count of species above or below zero changed.
