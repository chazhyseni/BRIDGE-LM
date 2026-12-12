# Measurements behind the design

This appendix records the measurements supporting BRIDGE-LM's design choices.
It separates ranking tests on sampled windows from calls in scanned sequence.
Terms and measures (AUROC, average precision, probe, adapter) are explained
in the [glossary](glossary.md); a dash in a table means not measured.

## 1. How these numbers were measured

A held-out species contributes no windows to classifier fitting, except in the
label-adaptation experiment in [section 6](#6-a-few-labels-from-the-target-species).
The ranking benchmark contains 15 species for promoters, 8 for open chromatin
(12 with the grasses in section 5), and 6 for enhancers. Each species contributes
up to 500 positive windows and 1,500 uniformly drawn background windows
([reference data](reference-detectors.md#the-probe-detectors)).

Average precision (AP) summarises the precision–recall curve. Here, windows are
reweighted to a prevalence of 1% positives; random ranking gives AP 0.01.
Top-1% precision is the fraction of positives among the highest-scoring 1% of
windows at that same prevalence. Precision measures the fraction of calls that
match the reference; recall measures the fraction of reference elements found.
These ranking measures do not describe merged calls or their boundaries.

Every species of this benchmark also informed the design: the read-out was
selected on all of them. Fine-tuning settings were selected on mouse, *Arabidopsis* and
fly. Leaving a species out of fitting does not make it independent of those
design choices. The evaluation on whole stretches of genome in
[protocol.md](protocol.md) and [results.md](results.md) is the basis of accuracy
claims for the bundled detectors.

The read-out, track-feature, training-relative and alternative-encoder tests
use a fixed fitting recipe on precomputed embeddings, the numeric vectors
returned by an encoder. Features are standardised on training species. A linear
layer is fitted with AdamW, learning rate 0.001, batches of 1,024 and at most
40 epochs. Training stops after four epochs without validation-loss improvement.
Weight decay is 0.1 or 1, selected on a validation species; the seed is 0.
The package's `bridge train` and `bridge crossval` use logistic regression
fitted to convergence. Their AP can differ by up to 0.1 for a single species.
Compare values within a table; package-command results and reproducibility are
specified in [reference-detectors.md](reference-detectors.md).

## 2. Read-out: layer and pooling

**Question.** Which layer and reduction of token vectors best support transfer?
Pooling reduces the vectors of tokens, the sequence units read by a language
model, to a window vector. GENERator-v2 1.2B has 26 layers and is causal: each
token sees only preceding sequence. Nucleotide Transformer v2 500M has 29 layers
and is bidirectional: each token sees the whole window. Both were tested at
four depths with mean and last-token pooling, plus final-layer max pooling.

| GENERator-v2 1.2B, AP at 1% | promoter (15 species) | open chromatin (8) | enhancer (6) |
| --- | --- | --- | --- |
| final layer, mean | 0.32 | 0.12 | 0.08 |
| final layer, last token | 0.39 | — | — |
| final layer, max | 0.31 | — | — |
| layer 20, last token | 0.41 | 0.14 | 0.10 |
| layer 13, mean | 0.37 | — | — |
| layer 13, last token | 0.46 | 0.16 | 0.10 |
| layer 6, last token | 0.34 | — | — |

For promoters, final-layer mean → layer-13 last token gave vertebrates
0.58 → 0.72, plants 0.24 → 0.45, invertebrates 0.05 → 0.16, and fungi and
*Plasmodium* 0.06 → 0.14. Nucleotide Transformer's promoter AP changed by at
most 0.02: 0.22 at the final layer and 0.24 at best.

Layer 13 with last-token pooling is the starting read-out for fine-tuned
GENERator detectors. The encoder exposes [layer and pooling options](encoders.md#options).
Skipping layers 14–26 halves scan cost. **Interpretation:** the causal model's
last token contains the whole window, while its final layers serve next-token
prediction. This mechanism was not tested.

## 3. Fine-tuning against a frozen probe

**Question.** Does adapting the encoder improve transfer beyond a linear probe
on fixed embeddings? Low-rank adapters of rank 16 on GENERator-v2 1.2B's
attention projections and a linear output layer were trained for 3 epochs.
Each test species was held out. Controls used Nucleotide Transformer v2 500M
and a small convolutional network trained without pre-training on the same windows.

| Promoters, AP at 1% | mouse | *Arabidopsis* | fly |
| --- | --- | --- | --- |
| frozen probe, final layer, mean | 0.66 | 0.36 | 0.05 |
| frozen probe, layer 13, last token | 0.73 | 0.54 | 0.17 |
| fine-tuned, layer 13, last token | 0.81 | 0.68 | 0.43 |
| fine-tuned, all 26 layers, mean | 0.80 | 0.62 | 0.43 |
| Nucleotide Transformer v2 500M, fine-tuned | 0.76 | 0.32 | 0.21 |
| convolutional network without pre-training | 0.58 | 0.03 | 0.02 |

These three species determined the fine-tuning settings. The package's full
leave-one-species-out run includes twelve other species. Across 15 species,
top-1% promoter precision was 0.38 for the frozen final-layer detector and 0.53
for the fine-tuned layer-13 detector. This comparison changes both fitting and
read-out. The fine-tuned detector ranked best among all detectors in 14 species:
zebrafish 0.46 → 0.72, fly 0.16 → 0.46 and fission yeast 0.17 → 0.39.
*Plasmodium* remained poor at 0.01 → 0.08. The table isolates the two effects.

For open chromatin, the pilot excluded grasses. Fine-tuning raised AP from
0.21 to 0.34 in mouse, 0.02 to 0.08 in *Arabidopsis*, and 0.04 to 0.09 in fly.
Mouse remained below GENERator joined with Borzoi (0.68) or AlphaGenome (0.79).
In the full run, top-1% precision in human, mouse and rat was 0.24–0.34 for
fine-tuning and 0.42–0.58 for the Borzoi trunk, the model body before its
assay-specific outputs.

These results support `bridge finetune` and the `*-generator-ft` reference
detectors ([methodology](methodology.md)). Layer-13 truncation halves training
and scanning cost without an accuracy loss in the pilot. The convolutional
control supports adapting a pre-trained representation. It does not establish
why promoter gains exceed open-chromatin gains.

**Flanking sequence.** A detector reading each 500 bp tile with up to 500 bp
of the genome on either side (`flank=500`) was compared with one reading the
tile alone: same examples and settings, scored species held out ([results.md](results.md)).

| Flanks minus tile alone | Leave-one-out species | Independent species | Absent from pre-training |
| --- | ---: | ---: | ---: |
| start sites | +0.134 (+0.124 to +0.145) | +0.149 (+0.122 to +0.175) | +0.163 (+0.155 to +0.170) |
| accessible chromatin, distal | +0.062 (+0.047 to +0.077) | +0.026 (+0.011 to +0.038) | +0.008 (−0.001 to +0.018) |
| enhancer candidates, distal | +0.073 (+0.059 to +0.085) | +0.060 (+0.032 to +0.086), cattle | no labels |

Start sites rose in all fourteen species. Enhancer candidates fell in human
(0.65 to 0.52) and fly (0.85 to 0.71). On the leave-one-out species predicted
genes add +0.012 to this detector, against +0.095 to the other. The choice was
made after the independent species had been scored: not a blind test of it.

## 4. What an encoder was trained on

**Question.** How much signal in a track-model probe is already present in the
model's assay predictions? Borzoi was trained on human and mouse RNA-seq
coverage together with tracks of cap analysis of gene expression (CAGE), DNase
hypersensitivity, transposase-accessible chromatin (ATAC) and chromatin
immunoprecipitation (ChIP).
Its mean predicted signal over each window was scored without classifier
training: the 1,276 human CAGE output tracks for promoters, the 906 human DNase and ATAC tracks for open chromatin.

| AP at 1% | amniotes held out | zebrafish | fly | *Arabidopsis* |
| --- | --- | --- | --- | --- |
| promoter: Borzoi predicted CAGE, no classifier fitting | 0.64–0.78 | 0.16 | 0.02 | 0.02 |
| promoter: trained probe on Borzoi trunk | 0.66–0.83 | 0.31 | 0.03 | 0.09 |
| open chromatin: predicted DNase+ATAC, no classifier fitting | 0.48–0.73 | 0.04 | 0.03 | 0.01 |
| open chromatin: trained probe on Borzoi trunk | 0.40–0.55 | 0.04 | 0.06 | 0.02 |

Amniotes here are human, mouse, rat, dog, macaque and chicken for promoters;
human, mouse and rat for open chromatin. Direct track scores approach probe
performance in amniotes and exceed it for open chromatin. Promoter signal
persists in zebrafish but is weak in fly and *Arabidopsis*. AlphaGenome shows
the same pattern: open-chromatin AP is 0.75 in mouse, 0.05 in zebrafish and
0.03 in fly.

Outside human, mouse and rat, the best open-chromatin AP among 40 encoders and
combinations was 0.29 in budding yeast, 0.23 in *C. elegans*, 0.13 in zebrafish,
0.11 in *Arabidopsis* and 0.08 in fly. Best enhancer AP was 0.16, 0.11 and
0.03 in *C. elegans*, zebrafish and fly, respectively.

Track-model detectors are recommended for mammalian genomes and, for promoters,
also birds ([detector selection](reference-detectors.md#which-detector-for-which-genome)).
Human and mouse are held out of probe fitting, not track-model training.
These results do not establish useful chromatin transfer outside mammals.

## 5. Training species related to the target

**Question.** Does adding relatives improve open-chromatin transfer? The
eight-species panel contains human, mouse, rat, zebrafish, fly, *C. elegans*,
yeast and *Arabidopsis*. For most targets, the nearest training species is
hundreds of millions of years distant. Tables using PlantDeepSEA peaks and the
same element definitions were built for maize, sorghum, *Setaria italica* and
*Brachypodium distachyon*. Each grass was held out of frozen GENERator fitting.

| Held-out grass, AP at 1% (GENERator-v2 1.2B) | maize | sorghum | *Setaria* | *Brachypodium* |
| --- | --- | --- | --- | --- |
| eight-species panel (one plant, *Arabidopsis*) | 0.03 | 0.08 | 0.07 | 0.05 |
| panel plus the three other grasses | 0.26 | 0.46 | 0.26 | 0.21 |
| the three other grasses only | 0.37 | 0.48 | 0.37 | 0.14 |

*Arabidopsis*, about 160 million years from grasses, gained little (0.02 → 0.07).
Zebrafish and *C. elegans*, which gained no relative, changed by 0.04–0.06.
Adding relatives had a larger effect than the measured frozen-model encoder or
read-out changes. Relatives alone performed comparably to the full panel;
this does not establish an optimal training panel for other clades.

The grass tables are reference data. `open_chromatin-generator-ft` uses them;
the other bundled open-chromatin detectors retain the eight-species panel.
These measurements support training with labelled relatives when available.

## 6. A few labels from the target species

**Question.** Can a transferred probe use a small labelled sample from its target?
The experiment covers 22 cases: GENERator+Borzoi promoters in honeybee, fly,
mouse, zebrafish, *Arabidopsis*, maize, budding yeast and *Plasmodium*;
open chromatin in zebrafish, fly, mouse, *C. elegans*, *Arabidopsis* and budding
yeast; enhancers in zebrafish, mouse, fly and *C. elegans*; and GENERator-3B
promoters in honeybee, fly, *Arabidopsis* and maize.

Half the target species' windows were reserved for testing. From the other
half, k positives and 3k background windows were drawn three times to adjust
the transferred probe. Each result is mean AP at 1% over those draws; changes
within ±0.005 count as the same. Target labels are used here, unlike the other
species-transfer ranking tests.

| Labelled elements | change in AP, median (range) | better / same / worse | adjusted at least as good as a fresh probe |
| --- | --- | --- | --- |
| 8 | +0.00 (−0.13 to +0.14) | 10 / 10 / 2 | 19 of 22 |
| 32 | +0.05 (−0.00 to +0.22) | 19 / 3 / 0 | 14 of 22 |
| 128 | +0.12 (−0.01 to +0.38) | 21 / 0 / 1 | 16 of 22 |

At 0 → 32 → 128 elements, honeybee promoter AP was 0.10 → 0.30 → 0.45;
maize promoters, 0.22 → 0.27 → 0.42; zebrafish open chromatin,
0.09 → 0.25 → 0.33. These results support `bridge train --start-from DETECTOR`
([methodology](methodology.md)). The command warns below 30 positive examples.
Improvement is not guaranteed, particularly with the smallest samples.

## 7. Options measured and not adopted

These comparisons use held-out species and the shared ranking setting unless
another measure is specified. AP means AP at 1% positives.

| Option | Measurement | Design conclusion |
| --- | --- | --- |
| one-hidden-layer network replacing a GENERator+Borzoi linear probe | mean top-1% precision: promoter 0.38 → 0.42, open chromatin 0.24 → 0.29, enhancer 0.23 → 0.22; honeybee AUROC 0.79 → 0.64 | within ranking uncertainty; not adopted |
| half the training windows, same detector and metric | promoter 0.38 → 0.36, open chromatin 0.24 → 0.25 | little change |
| up to 30,000 positives per species in place of 3,000 (3× the promoter examples, 8× the enhancer examples) | fine-tuned detector on six species outside training, start-site AP: +0.001 (−0.006 to +0.008); cattle enhancer candidates −0.014 (−0.040 to +0.008) | no gain; not adopted |
| 2,000 bp of flank in place of 500, detectors trained without rat and *Arabidopsis* | AP on distal tiles in rat, *Arabidopsis*, cattle: accessible chromatin +0.022 (+0.009 to +0.036), +0.022 (+0.007 to +0.033), +0.046 (+0.021 to +0.069); enhancer candidates +0.035 (+0.024 to +0.046), +0.098 (+0.056 to +0.147), +0.015 (−0.007 to +0.039); scoring takes three times as long | a gain in five of six cases; start sites and the other species were not measured, so it is not bundled |
| Borzoi predicted tracks or penultimate layer as features | promoter AP, mean of 15 species: 0.33 vs trunk 0.34; joined with GENERator 0.38 vs 0.40 | no gain over trunk embeddings |
| convolutional network without pre-training | promoter AP: mouse 0.58, *Arabidopsis* 0.03, fly 0.02 | supports pre-training for transfer in this comparison |
| GENERator-v2 3B | promoter AP, mean of 15 species: 0.33 vs 1.2B 0.32; plants 0.31 vs 0.24, no gain elsewhere | available encoder; no bundled detector |
| Evo 2 7B | promoter AP 0.25 alone; joining to GENERator-3B changes 0.33 → 0.32 | no gain |
| AlphaGenome replacing Borzoi | mouse open-chromatin AP 0.79 vs 0.68, each joined with GENERator; weak outside amniotes | available encoder; non-commercial weights |
| other Nucleotide Transformer layers | promoter AP changes within 0.02 | no gain |
| Omni-DNA 1B (causal, multi-species), GENA-LM large T2T (bidirectional, human) | promoter / open-chromatin / enhancer AP: 0.27 / 0.12 / 0.07 and 0.24 / 0.09 / 0.06, vs final-layer GENERator 0.32 / 0.12 / 0.08; Omni-DNA joined to layer-13 GENERator 0.41 vs 0.46 alone | available encoders; no bundled detectors |
| LucaOne (nucleic acids and proteins, 1.8B) | 4.5 windows per second on an A10G; estimated six hours to embed benchmark | validated encoder, not benchmarked |
| PlantCaduceus, plant-only pre-training | frozen probe matches fine-tuned GENERator on grasses; requires CUDA-only package, scans at a third of the speed | available encoder; no bundled detector |

The [encoder guide](encoders.md#taxon-matched-pre-training) describes the plant comparison.
Larger models and non-linear probes gave no general gain; not every architecture or fitting method was tested.

**Combining fitted probes.** A joined encoder concatenates representations
under one probe. Rank averaging instead combines finished probes. Each test
species supplied no fitting labels; ranks used its own windows. Fixed-recipe
mean AP at 1%:

| Combination | promoter (15) | open chromatin (8) | enhancer (6) |
| --- | --- | --- | --- |
| best single probe: layer-13 GENERator for promoters, AlphaGenome otherwise | 0.46 | 0.28 | 0.29 |
| one probe on layer-13 GENERator joined with AlphaGenome | 0.47 | 0.32 | 0.28 |
| mean rank: GENERator, Borzoi, AlphaGenome | 0.44 | 0.27 | 0.26 |
| mean rank of 11 probes | 0.35 | 0.20 | 0.17 |
| 11 probes weighted by mutual agreement (Parisi et al., *PNAS* 2014) | 0.33 | 0.19 | 0.16 |

The three-probe mean exceeded its best component for promoters in human
(0.66 → 0.71), rat (0.83 → 0.85) and zebrafish (0.62 → 0.68). It fell below
that component in *Arabidopsis* (0.54 → 0.43) and fly (0.17 → 0.09), where track
models are near chance. Agreement weights were nearly uniform and highest for
weak probes. Agreement did not identify the most capable model.

**Fine-tuned scores with track probes.** Fine-tuned folds were rank-averaged
with fixed-recipe track probes on each held-out species. Values are mean
top-1% precision over the species in each row, at 1% positives.

| Held-out species | fine-tuned GENERator | AlphaGenome probe | fine-tuned with AlphaGenome | fine-tuned with Borzoi and AlphaGenome |
| --- | --- | --- | --- | --- |
| promoter: human, mouse, rat | 0.70 | 0.70 | 0.78 | 0.76 |
| promoter: macaque, dog, chicken, zebrafish | 0.75 | 0.59 | 0.72 | 0.67 |
| promoter: eight non-vertebrates | 0.36 | 0.09 | 0.27 | 0.22 |
| open chromatin: human, mouse | 0.29 | 0.66 | 0.54 | 0.57 |
| open chromatin: rat | 0.27 | 0.39 | 0.43 | 0.47 |
| open chromatin: five non-mammals | 0.24 | 0.08 | 0.18 | 0.16 |
| enhancer: human, mouse | 0.24 | 0.55 | 0.47 | 0.50 |
| enhancer: rat | 0.23 | 0.42 | 0.41 | 0.46 |
| enhancer: three non-mammals | 0.16 | 0.05 | 0.14 | 0.11 |

Paired resampling used the same windows for each detector, with 95% intervals.
Averaging with AlphaGenome raised promoter precision in human, mouse and rat
by 0.08 (0.01 to 0.13; no single species resolved). It lowered precision in
the other twelve by 0.07 (0.04 to 0.10). For rat chromatin, the three-way mean
led the best single detector by 0.05 (−0.07 to 0.12), an unresolved difference.
Outside mammals, averaging lowered open-chromatin precision from fine-tuning
alone by 0.08 (0.06 to 0.11). Held-out-grass AP was 0.34–0.53 for PlantCaduceus,
0.27–0.53 joined with GENERator, and 0.27–0.49 averaged with a GENERator probe;
these grass comparisons were not resampled. No averaged detector is bundled.

Choosing weights with each target species' own labels gives an upper bound
for the tested two-detector weighted averages. Mean AP rose 0.53 → 0.56 for
promoters, 0.36 → 0.38 for open chromatin with AlphaGenome (0.31 → 0.36 with
Borzoi), and 0.33 → 0.35 for enhancers (0.25 → 0.31 with Borzoi). Grass gains
were at most 0.01. These label-informed weights are not an unlabelled transfer
method. The tests do not cover joint fine-tuning with another representation,
training on another model's confident target calls, or combining called regions.
They constrain score averaging, not the models' possible complementary information.

## 8. Calls in a scanned genome

**Question.** Which ranking results carry over to genomic calls? Area under the
receiver operating characteristic curve (AUROC) measures how often a random
positive outranks a random background window. Promoter detectors with mean
AUROC 0.93 over 15 species had AP 0.40 at 1%. AUROC 0.9 means a positive
outranks a background window nine times in ten; it does not measure the
highest-scoring background tail, which matters when background is 99%.

**Prevalence and thresholds.** Reference promoters cover 0.6% of mouse
chromosome 19, 6% of fly chromosome arm 2L and 9% of *Arabidopsis* chromosome 4;
open chromatin covers 2%, 7% and 16%, respectively. A 1% call fraction misses
most elements in the compact genomes. Frozen GENERator promoter probes trained
without the target, scanned with `--call-fraction 0.05`, had call precision
75–80% on 6 Mb of *Arabidopsis* chromosome 4 and 47–59% on 6 Mb of fly 2L.
Their ranking precision at 1% was 0.36 and 0.16, respectively
([scan settings](reference-detectors.md#scans-of-a-held-out-chromosome)).

On fly 2L, a k-mer promoter detector trained without fly produced 2,386 calls
at its stored threshold. They merged over most of the arm: base-pair precision
0.06 and median boundary error 6.8 kb. Stored GENERator open-chromatin thresholds
called 36–49% of a 6 Mb region there. Scans report called sequence fraction
and warn above 25%; a threshold from another genome can be unsuitable.

**Reference coverage and repeats.** On mouse chromosome 19, 56% of Borzoi
promoter calls matched EPDnew; another 10% lay at RefSeq transcript starts or
ENCODE elements absent from EPDnew. `bridge evaluate-calls --also NAME=BED`
reports these reference tiers separately. Of the remaining third, three quarters
(202 of 273) lay in young L1 repeat families L1Md_T, _A and _F. Median divergence
from consensus was 3%, against 19% for all repeats on the chromosome. Such calls
made up 36–39% of joined GENERator+Borzoi promoter calls and none for GENERator
alone. A full-length L1 has its own promoter at its 5′ end, but the activity of
these calls was not tested.

Soft-masking marks repetitive sequence in the genome. Excluding calls or windows
with more than half their sequence soft-masked gave these results:

- Borzoi promoter calls filtered after scanning: 831 → 603 calls, precision
  0.56 → 0.76, recall 0.69 → 0.68. With `--call-fraction 0.01`, precision
  0.49 → 0.68 and recall 0.73 → 0.72. Open-chromatin precision was 0.53 → 0.56,
  recall 0.49 → 0.45.
- K-mer windows skipped with `--max-masked-fraction 0.5`: mouse chromosome 19
  promoter precision 0.40 → 0.50 at recall 0.53. With `--call-fraction 0.01`,
  precision 0.38 → 0.54, recall 0.55 → 0.50. Rat chromosome 20 promoter
  precision was 0.20 → 0.24; open-chromatin precision was 0.14 → 0.17.
- Fine-tuned GENERator, same option on a quarter of mouse chromosome 19:
  promoter precision 0.34 → 0.38 with `--call-fraction 0.01`, but 0.77 → 0.68
  with the stored threshold; open-chromatin precision 0.54 → 0.51 and
  0.49 → 0.42. These detectors do not produce the L1 calls. Repeat filtering
  had no consistent benefit for them.

**Gene-annotation baseline.** Windows extending 250 bp either side of annotated
transcript starts were scored as calls: RefSeq in mouse and fly, and RefSeq on
the TAIR10.1 assembly in *Arabidopsis*. Entries give element precision / recall.
"10% called" marks a scan run with `--call-fraction 0.1`.

| Region, feature | Annotated starts | Detector | Detector calls away from annotated starts |
| --- | --- | --- | --- |
| mouse chr19, promoters | 0.74 / 0.80 | 0.77 / 0.53 (fine-tuned) | 12 calls, none right |
| fly 2L, promoters | 0.82 / 1.00 | 0.49 / 0.73 (fine-tuned, 10% called) | 561 calls, none right |
| *Arabidopsis* chr4, promoters | 0.65 / 0.92 | 0.71 / 0.79 (fine-tuned, 10% called) | 207 calls, 0.06 / 0.01 |
| mouse chr19, open chromatin | 0.63 / 0.09 | 0.65 / 0.47 (GENERator+Borzoi) | 381 calls, 0.61 / 0.37 |
| fly 2L, open chromatin | 0.48 / 0.35 | 0.57 / 0.22 (fine-tuned, 5% called) | 442 calls, 0.52 / 0.15 |
| *Arabidopsis* chr4, open chromatin | 0.62 / 0.46 | 0.80 / 0.22 (fine-tuned, 5% called) | 165 calls, 0.77 / 0.05 |

Promoter detectors recover annotated starts with lower recall. EPDnew is
built around annotated genes, so it cannot credit promoters of unannotated ones.
The annotations use transcript data; sequence-predicted gene models were not
compared. Open-chromatin calls add regions away from starts in mouse and few in
the compact genomes. Mouse CpG islands alone gave promoter precision / recall
0.61 / 0.46. Whole phastCons conserved elements gave precision 0.01–0.09;
including coding exons makes this a crude baseline, not a test of conservation.

**Ranking uncertainty.** With 1,500 background windows, the top-scoring 1%
contains 0–6 background windows. Precision 0.5 and 0.9 can differ by two or
three windows. Resampling fine-tuned held-out windows gave 95% top-1% precision
intervals with median widths 0.16 for promoters, 0.13 for open chromatin and
0.10 for enhancers. Paired-difference median widths were about 0.2 for promoters
and 0.12–0.16 for the other features. Single-species differences resolve only
above roughly 0.06–0.10. Single-window resampling and one training run per fold
omit dependence between windows and variation between training runs.

## 9. Enhancer scores and open chromatin

**Question.** Do detectors trained on the benchmark's region tables distinguish
its enhancer labels from other open chromatin? Probes on 500 bp windows gave
held-out-species AUROC 0.65 (0.46–0.76), or 0.64 after removing promoter-proximal
windows. This is weak separation of these tables' H3K27ac-based labels
(acetylation of histone H3 lysine 27). Longer windows and fine-tuning for this
contrast were not tested.

On a quarter of mouse chromosome 19, the region-table enhancer detector gave
precision 0.20 at recall 0.54. Open-chromatin calls excluding promoter calls gave
0.24 at that recall; with `--call-fraction`, the comparison was 0.25 vs 0.32
at recall 0.35. This supports the [candidate-enhancer heuristic](usage.md#candidate-enhancers)
for these detectors on this reference: subtract promoter calls from open-chromatin
calls. The annotation is not an enhancer-activity assay. These results do not
establish the behaviour of detectors trained on other enhancer definitions.

## 10. Comparison with GENEB

GENEB (Ledneva et al., 2026) probes 40 frozen DNA models on 100 tasks. Its
Matthews correlation coefficient (MCC) is 1 for perfect classification and 0
at chance; it is not precision. Multi-species generative models lead on
promoters: GENERator-3B 0.774 and GENERator-1.2B 0.768. Enformer leads on
enhancers and regulatory tasks at 0.539 and 0.604. BRIDGE-LM's ranking tests
likewise favour GENERator for promoters and track models for mammalian chromatin.

GENEB's matched comparisons favour multi-species over human-only pre-training,
most for accessibility (+0.076 MCC). Plant models exceed human models on plant
long non-coding RNA tasks by 0.18. With ten labelled examples per class, mean MCC
falls from 0.49 to 0.25. These observations motivate feature- and clade-specific model
selection and distinguish fitting a fresh probe from adapting a transferred one.

GENEB trains and tests within each labelled task. BRIDGE-LM instead measures
transfer such as fitting on 14 species and testing on a 15th. GENEB's
tasks do not establish precision at 1% prevalence or scan accuracy.
Its Evo is prokaryotic Evo-1, not Evo 2; Nucleotide Transformer v2 500M, Borzoi
and AlphaGenome are absent. Its GENA-LM-Large-T2T is human-trained, despite its
multi-species grouping. Layer, truncation, strand handling, probe penalty and
threshold are set in its code but not stated in the paper; its appendix shows rank correlation as low as 0.44
between penalties with full data. Fine-tuning and pooling comparisons are
explicitly untested. The benchmarks therefore do not share a fixed protocol.

## 11. Evo 2 and AlphaGenome on the test tiles

**Question.** Would a larger language model, or a newer track model, do
better than the encoders the bundled detectors use? Sections 4 and 7 compare
them on windows sampled around known elements. Here they are scored as the
detectors are in [results.md](results.md): on the tiles of the eleven test
species of its §4–§7, at the genome's own share of positives. A linear probe
was fitted on the frozen vectors of each encoder, on the reference tables of
the other species.

![Average precision of linear probes on frozen GENERator-v2, Evo 2, Borzoi and AlphaGenome, and of the fine-tuned detector, for start sites, accessible chromatin and enhancer candidates in eleven species](figures/accuracy-encoders.svg)

| Mean difference in AP (95% interval) | Start sites | Accessible chromatin, distal | Enhancer candidates, distal |
| --- | ---: | ---: | ---: |
| Evo 2 minus GENERator-v2, leave-one-out species | −0.186 (−0.208 to −0.161) | −0.024 (−0.049 to −0.007) | −0.045 (−0.059 to −0.032) |
| Evo 2 minus GENERator-v2, independent species | −0.245 (−0.273 to −0.219) | +0.025 (+0.013 to +0.037) | +0.003 (−0.103 to +0.059), cattle |
| GENERator-v2 with Evo 2 minus GENERator-v2, leave-one-out | −0.009 (−0.019 to −0.002) | −0.018 (−0.035 to +0.006) | −0.018 (−0.031 to −0.009) |
| AlphaGenome minus Borzoi, leave-one-out without human and mouse | +0.034 (+0.022 to +0.046) | +0.037 (+0.023 to +0.053) | +0.028 (+0.016 to +0.040) |
| AlphaGenome minus Borzoi, independent species | +0.073 (+0.053 to +0.098) | +0.021 (+0.000 to +0.041) | +0.068 (+0.026 to +0.111), cattle |
| GENERator-v2 with AlphaGenome minus detector, leave-one-out without human and mouse | −0.214 (−0.231 to −0.195) | −0.145 (−0.175 to −0.112) | −0.112 (−0.133 to −0.091) |
| GENERator-v2 with AlphaGenome minus detector, independent species | −0.152 (−0.198 to −0.094) | −0.011 (−0.034 to +0.010) | +0.164 (+0.095 to +0.216), cattle |

**Evo 2** (7 billion parameters, frozen, read at layer 28) ranks start sites
below the frozen GENERator-v2 (1.2 billion) in all eleven species, and
joining its vectors to GENERator's adds nothing. For accessible chromatin it is ahead in zebrafish
(0.33 against 0.21), *Nematostella* (0.04 against 0.02) and *Candida* (0.47
against 0.38) and behind in the other eight. Two limits: Evo 2 was read at
the layer its authors use for embeddings, with mean pooling, whereas
GENERator's layer and pooling were chosen in this project (section 2); and
Evo 2 was run on a subset of each lattice, drawn at random with a fixed
seed (12 of 45 blocks, 10 of 20, the two yeasts whole). The figure and the
values quoted here are computed on that subset; the differences without
Evo 2 in the table use every tile.

**Most of Evo 2's deficit is the layer.** Layer 28 (`blocks.28.mlp.l3`) is
the one its authors use in their embedding example. Seven layers were
compared on blocks of four leave-one-out species (five of fly and of
*Arabidopsis*, six of human and of zebrafish), with probes trained on tiles
of the other species. Mean average precision:

| Evo 2 layer | 8 | 14 | 20 | 24 | 26 | 28 | 30 | GENERator-v2, layer 13 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| start sites | 0.29 | 0.23 | 0.19 | 0.13 | 0.33 | 0.15 | 0.04 | 0.35 |
| accessible chromatin, distal | 0.13 | 0.11 | 0.13 | 0.13 | 0.16 | 0.10 | 0.06 | 0.15 |
| enhancer candidates, distal | 0.33 | 0.29 | 0.30 | 0.34 | 0.32 | 0.31 | 0.23 | 0.29 |

Layer 26 was then run on every tile of human, mouse, rat and zebrafish and
compared on those and on the blocks of fly and *Arabidopsis*. Mouse and rat
took no part in choosing the layer and are also given alone:

| Mean difference in AP | Start sites | Accessible chromatin, distal | Enhancer candidates, distal |
| --- | ---: | ---: | ---: |
| layer 26 minus layer 28, six species | +0.247 (+0.222 to +0.265) | +0.054 (+0.042 to +0.066) | +0.003 (−0.013 to +0.020) |
| layer 26 minus GENERator-v2, six species | +0.005 (−0.012 to +0.021) | −0.004 (−0.012 to +0.006) | −0.031 (−0.045 to −0.017) |
| layer 26 minus GENERator-v2, mouse and rat | −0.014 (−0.034 to +0.002) | −0.010 (−0.020 to +0.000) | −0.014 (−0.022 to −0.007) |
| GENERator-v2 with layer 26 minus GENERator-v2, six species | +0.011 (−0.000 to +0.023) | +0.002 (−0.004 to +0.009) | −0.014 (−0.025 to −0.006) |
| layer 26 minus fine-tuned detector, six species | −0.233 (−0.253 to −0.210) | −0.236 (−0.256 to −0.207) | −0.129 (−0.163 to −0.095) |

Read at layer 26, Evo 2 is level with GENERator-v2 for start sites and
accessible chromatin and slightly behind for enhancer candidates. It stays
below the fine-tuned detector, and joining it to GENERator-v2 adds nothing.
To use it, pass `--encoder-option layer=blocks.26.mlp.l3`. The run at layer
26 covers these six species only; the three independent test species were
not scored at that layer.

**AlphaGenome** (frozen trunk of the `all_folds` release, 262,144 bp of
input) is ahead of Borzoi in the mean for every target, and behaves like it.
It was trained on human and mouse assays, and `all_folds` on every interval
of both genomes with none held out, so its human and mouse values
(hollow in the figure; 0.72 and 0.63 for accessible chromatin) are not a
test. In rat it exceeds the fine-tuned detector for accessible chromatin
(0.38 against 0.28) and enhancer candidates (0.35 against 0.28), and in
cattle for enhancer candidates (0.49 against 0.31); for accessible chromatin
in cattle the two do not differ. Outside mammals it is below the detector
for accessible chromatin: zebrafish 0.22 against 0.48, fly 0.12 against
0.42, worm 0.06 against 0.32, *Arabidopsis* 0.25 against 0.78. Its terms are
non-commercial and restrict training models on its outputs, so no detector
is bundled with it.

## 12. Open questions

- Why does GENERator's middle-layer last token transfer better (promoter AP 0.32
  to 0.46)? The causal-context explanation in section 2 is not a tested mechanism.
- What do the track models' young-L1 promoter calls in mouse represent (section
  8)? Neither their promoter activity nor the reason for the signal is known.
- Why does fine-tuning improve promoters more than open chromatin (section 3),
  and why do the flanks lower enhancer candidates in human and fly? Untested.
