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
| human | 0.005 | 0.20 | 0.19 | 0.29 (0.24–0.34) | 0.51 (0.42–0.56) |
| mouse | 0.004 | 0.32 | 0.23 | 0.36 (0.28–0.44) | 0.60 (0.50–0.70) |
| rat | 0.002 | 0.20 | 0.11 | 0.22 (0.13–0.32) | 0.56 (0.41–0.65) |
| zebrafish | 0.004 | 0.01 | 0.02 | 0.01 (0.01–0.02) | 0.41 (0.34–0.49) |
| fly | 0.057 | 0.06 | 0.11 | 0.09 (0.07–0.11) | 0.80 (0.77–0.83) |
| worm | 0.036 | 0.05 | 0.04 | 0.06 (0.05–0.07) | 0.12 (0.11–0.13) |
| *Arabidopsis* | 0.114 | 0.12 | 0.21 | 0.17 (0.14–0.20) | 0.60 (0.53–0.66) |
| budding yeast | 0.233 | 0.23 | 0.28 | 0.30 (0.29–0.32) | 0.81 (0.78–0.82) |

Accessible chromatin on distal tiles:

| Species | Random | G+C | CpG | 6-mer probe | Annotated start |
| --- | ---: | ---: | ---: | ---: | ---: |
| human | 0.020 | 0.06 | 0.03 | 0.06 (0.05–0.07) | 0.03 |
| mouse | 0.009 | 0.06 | 0.02 | 0.03 (0.02–0.04) | 0.01 |
| rat | 0.015 | 0.07 | 0.04 | 0.07 (0.06–0.09) | 0.02 |
| zebrafish | 0.086 | 0.18 | 0.08 | 0.15 (0.12–0.17) | 0.08 |
| fly | 0.038 | 0.07 | 0.03 | 0.08 (0.07–0.10) | 0.04 |
| worm | 0.023 | 0.09 | 0.02 | 0.10 (0.07–0.15) | 0.02 |
| *Arabidopsis* | 0.111 | 0.11 | 0.20 | 0.12 (0.09–0.14) | 0.12 |
| budding yeast | 0.012 | 0.03 | 0.03 | 0.06 (0.03–0.11) | 0.01 |

What the baselines say:

- **A curated annotation is the bar for transcription starts.** It reaches
  0.41–0.81 in seven species. In mammals G+C content alone reaches 0.20–0.32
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
