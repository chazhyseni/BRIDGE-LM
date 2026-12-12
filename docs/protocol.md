# Evaluation protocol

How the accuracy of BRIDGE-LM is measured: which inputs a method may use,
what counts as a true element, which genomes are tested, and how methods are
compared. The results are in [results.md](results.md), and the terms in the
[glossary](glossary.md).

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

![Random megabases of a test genome are cut into 500 bp tiles, the tiles are labelled from experiments, each method ranks them, and the ranking is summarised as average precision](figures/evaluation.svg)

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

**Reference start sites.** For the leave-one-out species (§5) they are the
[EPDnew](https://epd.expasy.org/epd/) promoters: one start per gene promoter,
chosen from mapped 5′ ends of transcripts. For the independent test species
the same kind of label is built from measured start clusters and the
annotation. For every annotated transcript start, the cluster of highest
expression on the same strand that lies from 1,000 bp upstream to 100 bp
downstream is the reference start, if its expression is at least 1 tag per
million and, where the source lists samples, at least two samples show it. A
tile that holds a measured cluster which is not a reference start is left out.
Because this label leans on the annotation, a second one is reported beside it
for the independent test species: a tile is positive if it holds any measured
start that passes the expression and sample rule.

**Enhancer candidates.** An enhancer is a sequence that raises transcription
from a promoter at a distance. A reporter assay tests that directly, but only in
the cells and conditions assayed, and few species have one. The enhancer target therefore has two
grades, and a claim names its grade.

*Candidates, on the lattice.* A candidate enhancer is an interval called mainly
from chromatin and transcription assays; inclusion does not mean it was tested in a reporter assay. The source is the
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

### Why the enhancer rules are what they are

Four findings on the atlas files, measured on the lattices
([results.md §2](results.md#2-labels) has the counts per species):

1. **Contexts differ in what they hold.** In some, nine tiles in ten are
   accessible chromatin (zebrafish brain 87%, zebrafish shield-stage embryo
   92%). In others the intervals are accessible no more often than the genome,
   or less: 17 of the 23 *Arabidopsis* contexts fail the check, and tiles of the
   rosette-leaf context are accessible in 3% of cases against 21% for all tiles.
   Such a context is dropped as an unreliable source of labels; this does not
   show that its intervals have no enhancer activity.
2. **With hundreds of contexts the union is half the genome.** Tiles named by
   two or more kept contexts are 52% of the human lattice and 37% of the mouse
   one. For these two species the candidate label is the distal enhancer-like
   element of the ENCODE registry instead: 13,449 human and 3,534 mouse tiles.
3. **Some intervals are too long to be elements.** 247,827 human intervals
   exceed 5 kb and touch 57% of the human tiles; the longest fly interval
   spans 445 kb. Intervals over 5 kb are not used as positives.
4. **Assemblies are as stated, but must be matched.** The rat files are on
   rn7 and the lattice on rn6. Taken as given, rat enhancer tiles were
   accessible at the genome's rate (1.8–2.7%); lifted to rn6, at 8–26%. The
   lift loses 10.8% of rat intervals. The fly files agree with dm6 as given.

*Reporter-tested sequences, off the lattice.* Two sets in which inactive
sequences were tested too, scored by detectors that saw no label of the
species the sequence comes from:

| Set | Sequences | Measure |
| --- | --- | --- |
| [VISTA](https://enhancer.lbl.gov/) | human and mouse reference elements tested in mouse embryos at day 11.5, one entry per element, the four with contradictory experiments left out: 1,205 active and 1,078 inactive human, 674 and 660 mouse | area under the ROC curve and average precision for active against inactive; an element's score is the highest of its 500 bp windows, stepped by 250 bp |
| [DeepSTARR](https://doi.org/10.1038/s41588-022-01048-5) | 20,593 fly sequences of 249 bp from the held-out chromosome arm, activity measured in S2 cells with two core promoters | rank correlation of the score with measured activity |

A gain on candidates without a gain on reporter-tested sequences shows
better agreement with the candidate labels, not better prediction of
enhancer activity, and is reported so.

## 5. Species

Fourteen species are tested, in three groups.

**Leave-one-out species** are the eight with reference start sites and
accessible chromatin on one assembly: human, mouse, rat, zebrafish, fly, the
nematode *C. elegans*, *Arabidopsis* and budding yeast. To test one of them,
it is removed from training and the models are retrained. The design of the
tool (which models, which settings, which combination) was chosen from
results on these eight, so those results can be optimistic.

**Independent test species** took no part in the design, and no detector or
combiner of BRIDGE-LM was trained on them. They are tested with the bundled models, and show what to
expect on a new genome. One choice was made after they had been scored: the
detectors were first tested reading each tile alone, and the 500 bp flanks
were adopted when a detector reading them scored higher on the species
outside training, these three among them. The three species absent from
pre-training were part of that comparison too.

| Independent test species | Start sites | Accessible chromatin | Enhancer candidates |
| --- | --- | --- | --- |
| cattle | RAMPAGE of four livers ([Goszczynski et al. 2021](https://doi.org/10.1101/gr.267336.120)) | two livers, GEO series GSE158414 | EnhancerAtlas 3.0, eight contexts |
| the sea anemone *Nematostella vectensis* | two replicates, GEO series GSE307384 | two replicates, same series | none |
| the yeast *Candida albicans* | [YeasTSS](http://www.yeastss.org/) clusters | three parental controls of GEO series GSE284528 | none |

No plant is among them: for barley the start sites (EPDnew, assembly
MorexV3) and the accessible regions (GEO series GSE128434, assembly IBSC_v2)
are on different assemblies. Chicken and pig are in
training and so cannot serve.

**Species absent from pre-training.** The eleven species above are in the
pre-training corpus of the language model and in the species lists of the
gene predictor ([results.md §8](results.md#8-what-the-models-had-seen-of-the-test-species)).
Three species are in no training set of BRIDGE-LM and not in those lists;
two are absent from the corpus by genus, and for the third the corpus holds
plastid genomes and no nuclear sequence. They are tested with the bundled
models, like the independent test species. Their assemblies are scaffolds,
so every sequence of at least 100 kb is tiled whole and the sequences are
the units of resampling.

| Species absent from pre-training | Start sites | Accessible chromatin |
| --- | --- | --- |
| the annelid *Dimorphilus gyrociliatus* | CAGE clusters found in both of two replicates ([Martín-Durán et al. 2021](https://doi.org/10.1038/s41559-020-01327-6)) | the authors' peaks reproducible between two replicates; one file, so one suffices for a positive tile |
| the tunicate *Oikopleura dioica* | CAGE of six developmental stages, GEO series GSE78794 ([Danks et al. 2018](https://doi.org/10.1186/s12864-018-4504-5)); clusters with at least 1 tag per million in two stages | peaks called here from the reads of the two tailbud replicates of GEO series GSE155772 (18 million read pairs each, MACS3, q < 0.01); the series publishes signal tracks only |
| the alga *Klebsormidium nitens* | CAGE in four growth conditions ([Tounosu et al. 2023](https://doi.org/10.1038/s41598-023-36500-x)), reads mapped here; clusters with at least 1 tag per million in two conditions | none found |

## 6. Splits

A detector or combiner tested on a leave-one-out species was trained without
any label of that species. Detectors are retrained with the species removed.
Combiners are trained on the tiles of the other seven species, and every
detector score on a training tile comes from a detector trained without that
tile's species.

The independent test species are scored with the bundled models: detectors
trained on all training species, and combiners trained on the tiles of the
eight leave-one-out species. Pig, a relative of cattle, is among the
training species.

Two models used here were trained by others, on data that include test
species. Borzoi learned from human and mouse assay tracks. Helixer, the
genome annotation tool that predicted the gene models, was built from
published annotations: four test species were among those it was trained
on, and the other seven were used to choose which trained model to release.
A result that depends on either model does not show how it performs in a
species new to it, and is marked where it appears
([results.md §8](results.md#8-what-the-models-had-seen-of-the-test-species)).

## 7. Measures and uncertainty

Primary endpoints, per species and as the mean over species:

1. transcription starts: average precision on the lattice;
2. accessible chromatin on distal tiles: average precision on the lattice;
3. enhancer candidates on distal tiles: average precision on the lattice,
   reported beside the measures on reporter-tested sequences (§4).

**Average precision** (AP) is the mean of the precision over the positive
tiles, taken down the ranking from the highest score. Precision is the share
of tiles above a threshold that are positive, so AP is close to the share of
positive tiles for a random ranking and 1 for a perfect one.

Secondary: AP on all tiles for accessible chromatin; recall at a precision of
0.5; precision of the 1,000 highest-scoring tiles; for distal elements, the
area under the ROC curve and the labelled share of the highest-scoring tiles
([checks.md §8](checks.md#8-reading-the-scores-for-distal-elements)). Tiles
with equal scores share one threshold, so no measure depends on their order.

Intervals are 95% percentile intervals from 1,000 resamples of blocks. A
difference between two methods is resampled on the same blocks for both.
Combiners are trained with several seeds and the spread is reported. Each
bundled detector is one run; for detectors that read the tile alone, four
further seeds were scored on the species outside training
([checks.md §1](checks.md#1-training-seed)).

## 8. Baselines

| Tier | Baselines |
| --- | --- |
| T0 | G+C content; CpG observed/expected; a probe on 6-mer counts; a probe on each frozen sequence model |
| T1 | distance to the nearest predicted gene start; distance to the nearest annotated transcript start |

## 9. When a combination counts

A combination of evidence is said to work for a target when it beats the
best single input of the same tier on the independent test species: the 95%
interval of the difference, averaged over those species, must lie above zero.
The best single input and the combination to be tested are the ones that did
best on the leave-one-out species.

## 10. Scripts and versions

The scripts are in [`scripts/lattice/`](../scripts/lattice), and those that
draw the figures in [`scripts/figures/`](../scripts/figures). They read and
write under the directory named by `BRIDGE_BENCH`. Steps that run models on
a GPU were run as jobs; everything after them runs on a CPU.

| Step | Script | What it does |
| --- | --- | --- |
| lattice | `lattice_layout.py`, `lattice_build.py`, `tss_reference.py` | places the blocks, cuts the tiles, applies the reference-start rule, labels accessible chromatin |
| enhancer labels | `enh_labels.py` | context check and candidate labels ([results.md §2](results.md#2-labels)) |
| training tables | `tilelab.py`, `train_tiles.py`, `flank_tables.py` | labels the tiles of the training species, samples the tables, and adds 500 bp of genome on either side of each tile |
| detectors | `ft2_job.py` | fine-tunes one detector per feature with a species left out, or on all, and scores lattice tiles, each with its flanks (`FLANK=0` with `TABLES=train2/tables`: the tile alone) |
| frozen models | `lattice_job.py`, `kmer_embed.py` | representations per tile |
| gene models | `genegeo.py` | gene columns per tile, through `bridge.genes`; `TOOL=augustus` reads the gene models of another predictor, and `lstack.py` with `GENES=augustus` gives them to the combiner |
| probes | `lprobe.py`, `ltrain.py` | probes on the reference tables and on lattice tiles of the other species |
| combiners | `lstack.py`, `export_combiners.py` | gradient-boosted trees with one species left out; the bundled combiners |
| scoring | `leval.py`, `base0.py`, `lres.py`, `lcompare.py`, `lpairs.py`, `lseeds.py`, `lreport.py`, `ldistal.py` | AP, block resampling, paired differences, seed spread, the tables of [results.md](results.md), the reading of distal scores in [checks.md §8](checks.md#8-reading-the-scores-for-distal-elements) |
| independent test species | `lsealed.py` | the methods and comparisons of results.md §7; with `unseen`, those of the three species absent from pre-training |
| Borzoi's held-out fold | `lborzoi.py`; `lattice_build.py` with `HELD_OUT` | human and mouse tiles outside Borzoi's training regions; mouse blocks placed inside them ([checks.md §4](checks.md#4-borzoi-on-mouse-sequence-it-was-not-trained-on)) |
| other encoders | `lattice_job.py` with `PARTS=evo2` or `PARTS=alphagenome`, `lprobe.py`, `lenc.py` | probes on frozen Evo 2 and AlphaGenome ([design-evidence.md §11](design-evidence.md#11-evo-2-and-alphagenome-on-the-test-tiles)) |
| reporter sets | `func_windows.py`, `func_job.py`, `func2_job.py`, `lfunc.py`, `lvista.py` | windows, model runs and scores for VISTA and DeepSTARR |
| activity probe | `activity_job.py`, `lactivity.py` | ridge regression on frozen vectors, trained on measured fly enhancer activity ([checks.md §6](checks.md#6-predicting-enhancer-activity)) |
| reusable tables | `export_dataset.py` | training tables, labelled tiles of the training genomes and test tiles as Parquet |

Gene prediction used Helixer 0.3.8 with HelixerPost 0.4.0 and the released
models `vertebrate_v0.3_m_0080`, `invertebrate_v0.3_m_0100`,
`land_plant_v0.3_a_0080` and `fungi_v0.3_a_0100`, on each block with 200 kb
of flanking sequence (whole scaffolds for the three species absent from
pre-training). AUGUSTUS 3.5.0 was run with `--UTR=off` and the parameter
sets named in [checks.md §3](checks.md#3-gene-models-from-another-predictor). The other encoders were Evo 2 `evo2_7b`, read at
`blocks.28.mlp.l3` (other layers with `EVO2_LAYERS`), and AlphaGenome `all_folds` through `alphagenome_research`
at commit `3eecf48`. Atlas files were taken from
`http://singlecelldb.com/EnhancerAtlas3/DataProcess/download/enhancer/`
(project: <https://github.com/EvansGao/EnhancerAtlas3>) and
registry files from `https://downloads.wenglab.org/Registry-V4/` on
2026-12-08. AP gives tied tiles one shared threshold, and
`tests/test_lattice_eval.py` checks that no measure depends on their order.
