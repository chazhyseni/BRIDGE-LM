# How BRIDGE-LM works, and why

This document follows a genome through the pipeline. For every step it says what
is computed, why it is done that way, what was measured to justify it, and what
the step hands to the next one. The measurements behind the design choices are
in [design-evidence.md](design-evidence.md), the accuracy of the bundled detectors
in [results.md](results.md), and the terms in the [glossary](glossary.md).

## 1. The problem and the plan

**The problem.** A genome has been assembled; nobody has run CAGE, ATAC-seq or
ChIP-seq on the species. Where are its transcription start sites, its
accessible chromatin, its enhancers?

**The plan.** In species that have been profiled, such elements are known. A
model that learns what they look like where labels exist can be applied where
they do not, if what it learned is shared between species. That transfer is
what BRIDGE-LM does and what is measured: every accuracy figure is for a
species left out of training.

Two kinds of evidence are used. The first is the DNA sequence of the element
itself, read by a DNA language model that is fine-tuned for one kind of element
(§2–3). The second is the position of the sequence among the genes of its
genome, taken from gene models (§7): a promoter lies at the 5′ end of a gene.
Gene models can be predicted from the assembly alone, so both kinds are
available for a genome without functional data.

| Part | Question it answers | Where it fails |
| --- | --- | --- |
| a representation (§2) | what does the model see in 500 bp of DNA? | the representation does not contain the feature, or not in a form the classifier can read |
| a classifier on it (§3) | which windows look like the labelled ones? | too few or unrepresentative labels; shortcuts such as base composition |
| training species (§4) | whose elements does it learn from? | the scanned species has no relative among them |
| a calling rule (§5–6) | which scores become calls in this genome? | thresholds tuned in one genome call nothing, or everything, in another |
| gene models and a combiner (§7) | what does the position among genes add? | gene models are wrong or missing; the element is not tied to genes |

A **detector** is the result of the first three: an encoder, optionally a small
set of weight updates to it, a linear model on its output, and thresholds. A
**scan** applies the fourth. A **combiner** joins the scores of detectors with
gene models.

![A detector is learned from labelled tiles of species with experiments, then applied to the windows of a new genome, where the threshold is taken from the genome itself](figures/detector.svg)

**Not in scope.** BRIDGE-LM does not discover element classes without labels,
does not predict in which cell type an element is active (the same sequence gets
the same score everywhere), and does not model variants or expression.

## 2. The representation: encoders

An *encoder* turns a stretch of DNA into a list of numbers, called a *vector* or
an *embedding*; the classifier of §3 learns which combinations of those numbers
mark an element. Three kinds are supported, because they see different things
and none is best everywhere (§2.3).

**Window encoders** give one vector per window. The k-mer encoder counts the
6-letter words in the window. A DNA language model reads the window as a series
of *tokens* (single bases or short words), computes a vector for each token, and
these are reduced to one vector (§2.1). A genome is scanned with overlapping
windows.

**Dense encoders** give a row of vectors along a much longer stretch. They are
the *trunks* of models that were trained to predict assay tracks from sequence
(Enformer, Borzoi, AlphaGenome): the body of the model, without its
track-specific outputs. A trunk reads 131–524 kb at once and returns one vector
per 32 or 128 bp *bin* of the central *core*; the flanks only supply context.
One run of the model scores a whole core, so a megabase takes seconds instead of
minutes, at the price of memory. `bridge train --pool-bp` averages neighbouring
bins before the classifier so that each score describes a window; the pooling is
stored in the detector.

**Combined encoders** (`WINDOW+DENSE`, e.g. `generator-v2-1.2b+borzoi`) describe
a window twice: by the window encoder's vector and by the mean of the dense
encoder's bins over it. The two vectors are joined end to end. *Why:* a
language model sees only the 500 bp; a track model sees the surroundings but
was trained on two mammals ([encoders.md](encoders.md#measured-comparison)).

### 2.1 Which layer, and how tokens are pooled

A language model works in *layers*, each of which recomputes the vector of every
token, and a window needs a single vector. Which layer is read, and how its
token vectors are reduced to one (*pooling*), is the *read-out*. Most benchmarks
take the mean over tokens of the final layer. The read-out was measured, and
for the model used by the reference detectors it matters:

- **GENERator** is a *causal* model: each token sees only what precedes it. Its
  final layer is specialised for predicting the next token, and a mean mixes
  tokens that have seen almost nothing with tokens that have seen the whole
  window. Reading the **last token of layer 13 of 26** instead of the final-layer
  mean raised the average precision of promoter probes from 0.32 to 0.46 (mean
  of 15 held-out species, 1% of windows positive;
  [design-evidence.md §2](design-evidence.md#2-read-out-layer-and-pooling)).
  Average precision is defined in §9. The explanation is an interpretation; the
  gain is measured.
- **Nucleotide Transformer v2** is *bidirectional*: every token sees the whole
  window. Layer and pooling changed the same number by at most 0.02.

Hence two encoder options for the GENERator models: `layer=N` uses the first N
layers (the rest are not computed, so `layer=13` also halves the cost) and
`pooling=mean|last` chooses the reduction. The defaults are the released
behaviour (final layer, mean); the fine-tuned reference detectors use
`layer=13`, `pooling=last`.

### 2.2 Strand, ambiguous bases, pinned weights

- **Strand.** A stretch of DNA and its reverse complement are the same locus, so
  a detector should score them alike. Language-model encoders therefore average
  the vectors of a window and its reverse complement by default
  (`--no-rc-average` halves the cost). The k-mer encoders count canonical
  k-mers, and Caduceus-PS is reverse-complement equivariant by construction. Dense trunks read
  the given strand unless `--rc-average`.
- **Ambiguous bases.** Input is normalised to `ACGTN`; other characters are an
  error. Windows and bins with more than 10% `N` are skipped when scanning and
  when building training data.
- **Pinned weights.** Checkpoints loaded through Transformers or safetensors are
  pinned to a Hub revision, so that the model code run on load is the code that
  was validated. Evo 2 and AlphaGenome use their own packages, which take no
  revision ([encoders.md](encoders.md#requirements)).

### 2.3 Which encoder: the measured answer

No encoder wins everywhere, which is why the encoder is a parameter. What
decides is **what the encoder was trained on, relative to the species scanned**
([design-evidence.md §4](design-evidence.md#4-what-an-encoder-was-trained-on)).
Track-model trunks carry what human and mouse assays taught them. Beyond those
two species it transferred for promoters to rat, dog, macaque and chicken, and
for open chromatin to rat (no bird or reptile has chromatin data here); in
zebrafish and beyond it is largely gone. Language models trained on many
eukaryotes know less about chromatin but do not stop at the amniotes, and they
are what fine-tuning (§3.2) improves. 6-mer composition is a real baseline: in
mammals G+C content alone matches it, so every detector is compared with it
(§8). The choice, step by step: [encoders.md](encoders.md#choosing-an-encoder).

## 3. The classifier: three ways to make a detector

### 3.1 A probe on a frozen encoder (`bridge train`)

**What.** A regularised linear model on the embeddings: logistic regression for
classes, ridge regression for quantitative targets. The encoder is unchanged.

**Why.** It is cheap (seconds on a laptop once embeddings exist), convex (no
seeds or schedules), needs few examples, and works with every encoder, including
those that cannot be fine-tuned on a single GPU. It is also the protocol of the
public benchmarks, so results are comparable in kind.

**Its limit, measured.** A probe can use only what the frozen encoder already
makes linearly readable. A one-hidden-layer network in place of the linear
model, or half the training windows, moved the result within its uncertainty
([design-evidence.md §7](design-evidence.md#7-options-measured-and-not-adopted));
changing the representation (§2.1, §3.2) moved it several-fold.

**How.** The *training* split of the table fits the weights, the *validation*
split chooses settings and thresholds, and the *test* split measures the result
after every choice is fixed. Features are standardised with the training mean
and standard deviation. An L2-regularised logistic regression is fitted for
each strength `C` in `{0.01, 0.1, 1, 10}`, and the `C` with the lowest log loss
on the validation split is kept, without class re-weighting. Thresholds are
chosen on the validation split (§5).

*Overlapping classes* (`--multilabel`): one independent logistic regression per
class; an example whose status for a class is unknown is left out for that class
only. *Quantitative targets*: one ridge regression per target, penalty from `{1,
10, ..., 1e5}` by validation error; no thresholds.

### 3.2 Fine-tuning the encoder (`bridge finetune`)

**What.** The encoder itself is adjusted to the feature. For every attention
projection `W` of the language model two small matrices are trained whose
product is added to it, `W + BA` (low-rank adaptation, LoRA; Hu et al., 2021),
together with a linear output layer. The released weights are not touched.

**Why.** It removes the limit of §3.1: the model is allowed to make the feature
readable. With the read-out fixed at layer 13, fine-tuning raised the average
precision for promoters of a held-out species from 0.73 to 0.81 in mouse, 0.54
to 0.68 in *Arabidopsis* and 0.17 to 0.43 in fly (1% of windows positive;
[design-evidence.md §3](design-evidence.md#3-fine-tuning-against-a-frozen-probe)).
A small convolutional network trained from nothing on the same windows was near
chance in the last two, so the gain comes from adapting a pre-trained model, not
from these windows alone. On whole stretches of genome, the fine-tuned
detectors reach a higher mean average precision for start sites than any probe
on a frozen model ([results.md §4](results.md#4-detectors-on-held-out-species)).

**How.**

1. *What is trained:* matrices of rank 16 on the query, key, value and output
   projections of every layer in use, and the output layer: 2.7 million numbers
   for 13 layers of GENERator-v2 1.2B, 0.2% of the model's size.
2. *On what:* the training split of the window table — the same table `bridge
   train` takes. Each window is shown on a random strand if the encoder averages
   strands.
3. *Schedule:* 3 epochs by default (the reference detectors: 2), batches of 32, AdamW, learning rate rising to 2e-4
   (output layer 1e-3) over the first tenth and decaying after; gradients
   clipped at norm 1. These are fixed defaults, not tuned per feature.
4. *What is kept:* the low-rank matrices, in half precision, as `adapter.npz` in
   the detector directory (5 MB for 13 layers of GENERator-v2 1.2B). The output
   layer becomes the detector's probe.
5. *Then exactly as `bridge train`:* thresholds from the validation split,
   metrics on the test split, the k-mer baseline.

**What a scan pays.** Nothing: loading a detector adds `BA` to `W` once, so an
adapted encoder runs at the speed of the released one. The detector records the
SHA-256 of its adapter and refuses another file.

**When not.** Fine-tuning needs a GPU that holds the model (for GENERator-v2
1.2B with `layer=13`, 25,000 windows and 3 epochs take 11 minutes on an A10G),
several thousand labelled windows, and a language model whose attention
projections the adapters can reach. Every result here is for `generator-v2-*`;
`nt-v2-*` and `gena-lm-large-t2t` were checked to run; `dnabert2` and the
HyenaDNA, Caduceus and Evo 2 models are refused with an error. Dense and
combined encoders take a probe.

### 3.3 Adapting a detector to your species (`bridge train --start-from`)

**What.** If a few elements of the feature *are* known in the species to be
scanned (a handful of validated promoters, a small ATAC experiment), a bundled
or trained detector can be adjusted to them instead of being used unchanged or
discarded.

**Why.** Measured on 22 combinations of feature, detector and held-out species
([design-evidence.md §6](design-evidence.md#6-a-few-labels-from-the-target-species)): with 32
labelled elements of the target species, adjusting the transferred detector
raised its average precision in 19 cases and lowered it in none (median +0.05;
with 128 elements +0.12; honeybee promoters 0.10 → 0.30 → 0.45). A probe fitted
on the same elements alone, without the transferred detector, was worse than the
adjusted one in most cases.

**How.** Only the probe changes; the encoder and its adapter stay as they are.
The new probe is fitted with a penalty on its distance *from the starting probe*
rather than from zero, so with few examples it stays close to what was
transferred. Candidates of increasing freedom are fitted, and five-fold
cross-validated log loss on the new examples chooses among them, preferring
the one that departs least when several are within one standard error. With
fewer than about 30 positive examples the result is unreliable (with 8: median
change 0.00, range −0.13 to +0.14), and the command says so.

## 4. Training data

### 4.1 Positives and background

Input is a table of `sequence,label[,group][,species][,split]`; `bridge
make-dataset` builds one from a genome and BED files.

- **Positives** are fixed-length windows centred on each element's midpoint
  (`--window`, 500 bp in everything reported here).
- **Background** is real genomic sequence of the same genome, drawn uniformly,
  at least one window away from every element. *Why real sequence:* shuffled
  sequence differs from real DNA in its higher-order structure, so a classifier
  can separate the two without learning what distinguishes an element from its
  genome. `--negatives shuffle` exists as a control and its output is flagged.
- **G+C matching** (the default of `make-dataset`) draws background with the G+C
  distribution of the positives, which removes the cheapest shortcut when
  encoders are compared. The reference detectors are trained on unmatched
  background, because that is what a scan sees (§5).
- Sequences are de-duplicated across the table, a sequence and its reverse
  complement counting as one; a sequence with two labels is removed.

### 4.2 Splits

By chromosome (`--val-chroms`, `--test-chroms`), by group, or **by whole
species** (`--val-species`, `--test-species`), which is the split the question
of this package calls for. A random split is made only with a warning:
neighbouring or homologous windows on both sides inflate test metrics. The
detector records whether any group occurs in more than one split.

### 4.3 Which species to train on

**Why it matters more than the encoder.** Holding a grass out and training
open-chromatin probes on eight species without a grass gave an average precision
of 0.03–0.08; adding three *other* grasses gave 0.21–0.46 — a four- to
eight-fold gain from relatives alone, with the same encoder and the same
held-out species. Training on the three grasses only was about as good as
training on everything ([design-evidence.md §5](design-evidence.md#5-training-species-related-to-the-target)).

**Consequence.** The first question for a new genome is which training species
are related to it ([reference-detectors.md](reference-detectors.md#training-data)).
If labelled elements exist in a relative of your species, train with them (§3):
for the grasses that was worth more than any change of encoder.

### 4.4 The tables of the reference detectors

The fine-tuned reference detectors are trained on **tiles**: the non-overlapping
500 bp windows that cover a genome. A tile is a positive, a negative or left
out by the label rules that the evaluation uses
([protocol.md §4](protocol.md#4-targets-and-labels)), applied to whole
chromosomes. Up to 3,000 positive tiles per species and three negative tiles
for each are drawn uniformly, so the negatives are what a scan mostly sees.
*Why tiles and not windows centred on elements:* a scan meets elements at any
offset within its window, and a detector trained on centred elements has not.
Each tile is read with 500 bp of the genome on either side (`flank=500`), which
raised the promoter detector by 0.08–0.27 in each of fourteen held-out species
([results.md §4](results.md#4-detectors-on-held-out-species)).
Species and sources: [reference-detectors.md](reference-detectors.md#training-data).

## 5. From scores to calls in a genome never seen

A classifier returns a probability per window. A scan needs a threshold, and the
threshold is where transfer between species breaks most visibly.

**Thresholds from validation data.** *Precision* is the share of called
windows that are labelled positive; *recall* is the share of positive windows
that are called; the *prevalence* π is the share of all windows that carry the
feature. For every class two thresholds are stored: `call` gives the best
balance of precision and recall (F1) on the validation split, and `screen` is
the highest threshold that still recovers 95% of the validation positives. The
best-balanced threshold depends on π, and a training table is far richer in
positives than a genome. Every detector therefore stores its validation curve,
from which the threshold of highest expected F1 at an assumed π is derived
(`--prevalence π`).

**Why that is not enough.** Scores shift between genomes: base composition alone
moves them. Measured: with its stored threshold, a k-mer promoter detector
trained without fly called 2,386 merged stretches that covered most of fly
chromosome arm 2L ([design-evidence.md §8](design-evidence.md#8-calls-in-a-scanned-genome)).

**Thresholds from the scanned genome (`--call-fraction q`).** The scan first
scores a uniform sample of the sequence it is about to scan: up to 20,000
non-overlapping windows for a window detector, the bins of up to 64 chunks for a
dense one. Per class, it takes the 1 − q quantile of those scores as the
threshold. Since elements are rare, the sample is essentially the genome's own
background; the detector is used as a *ranking* and the genome supplies the
scale. `q` is the share of *windows* allowed to pass, not the share of sequence
that ends up called: elements are still formed by window support and merging
(§6). And it cannot tell whether the feature is really that common.

**Choosing q.** Start from the fraction of the genome the feature is expected
to cover, which depends on how compact the genome is: reference promoters cover
0.6% of mouse chromosome 19, 6% of fly chromosome arm 2L and 9% of *Arabidopsis*
chromosome 4. `0.01` suits a mammal-sized genome; a compact genome needs
several times more. Every scan reports the fraction of the sequence it called.
Without `--call-fraction`, a scan that calls more than 25% warns that the
stored thresholds probably do not fit the genome.

**Repeats (`--max-masked-fraction`).** In a soft-masked FASTA, windows that are
mostly lower-case can be skipped, in the scan and in the calibration sample
alike. *Why:* in mouse, 24–39% of the promoter calls of Borzoi-based detectors
lay in young L1 elements; without the calls that were mostly masked their
precision rose from 0.56 to 0.76 at unchanged recall, and the option raised that
of the k-mer detector from 0.40 to 0.50 ([design-evidence.md
§8](design-evidence.md#8-calls-in-a-scanned-genome)). *Why optional:* 3% of the reference
promoters and 13% of the reference open chromatin there derive from repeats and
are lost, and GENERator detectors did not gain.

## 6. Scanning and element calling

**Window detectors.** Windows of the training length are taken every `stride` bp
(default a quarter of the window). Each window is classified with the `call`
threshold. For every stride-sized bin the scan records the **score** (mean
probability of the windows containing the bin) and the **support** (the fraction
of those windows that were classified as the class). A bin is called when its
support reaches `min_support` (default 0.5). *Why support and not a threshold on
the mean:* thresholds were tuned on single windows; averaged probabilities have
a different distribution.

**Dense detectors.** Chunks are tiled so that their cores partition the
sequence. A bin is called when the probability of its most probable class
reaches that class's threshold.

**From bins to elements.** Consecutive called bins form a run; runs separated by
at most `merge_gap` (default one bin) are merged; elements shorter than
`min_length` are dropped. Each element reports its highest and mean bin score
and its summit. Boundaries are multiples of the bin size.

**Screening.** A cheaper window detector (typically k-mer) can serve as a first
pass: only windows near its positives are embedded by the main detector. It can
lose calls, by the screen's miss rate, but cannot create one. **Multilabel
detectors** apply the rules per class; **regression detectors** return a track.

## 7. Gene models and the combiner (`bridge combine`)

![For each tile the combiner receives three detector scores, three sequence descriptors and nine gene-model columns, each as value and as rank within the genome, and returns a start-site score](figures/combiner.svg)

**What.** `bridge combine` scores every tile of a genome for transcription
start sites from three kinds of columns: the probabilities of the three
fine-tuned detectors, sequence descriptors (G+C, CpG observed/expected, share
of soft-masked bases), and the position of the tile among gene models. Gene
models come from a predictor run on the same assembly (`--genes`, a GFF3 or
GTF file) or from an existing annotation (`--annotation`).

**Why.** A gene predictor delimits transcripts and does not recognise active
promoters. On eight species held out in turn, joining the two raised average
precision for start sites by 0.22 over the predicted gene starts and 0.01 over
the detector; with an annotation, by 0.19 and 0.06
([results.md §5](results.md#5-combining-evidence)). On three further species
the gain over the detector was unresolved with predicted genes and 0.07 with an
annotation ([results.md §7](results.md#7-independent-test-species)). Joining
the detectors without gene models did not help: no combiner for sequence alone.

**The columns.** For predicted gene models, nine per tile: the distance to the
nearest gene 5′ end, the same signed along the gene's strand, the distance to
the nearest 5′-facing end of a coding segment, the tile's share inside a gene,
inside coding sequence, a 5′ untranslated region and an intron, the distance to
the nearest gene for tiles outside every gene, and the number of genes that
start within 50 kb. For an existing annotation, one: the distance to the
nearest annotated transcript start. Every column is given a second time as its
rank within the genome, which needs no label and makes genomes of different
composition and gene density comparable.

**The combiner** is an ensemble of gradient-boosted trees (200 trees of at most
15 leaves, three seeds averaged), trained on the tiles of the eight
leave-one-out species of [protocol.md §5](protocol.md#5-species). Each training tile carries detector scores from a
detector that did not see the tile's species, so the combiner learns how much
to trust a detector on a genome it was not trained on. The trees are stored as
arrays and evaluated with NumPy.

**What the next step receives.** Per target a bedGraph track of tile scores, a
BED file of the highest-scoring share of tiles (`--call-fraction`, neighbours
merged), and a table of every tile with its columns.

## 8. The composition baseline

For every detector on a learned encoder two more probes are fitted on the same
examples: 6-mer frequencies alone, and 6-mer frequencies joined with the
embedding. The detector stores, per class, on the test split: the k-mer probe's
AUROC and AUPRC; `encoder − k-mer` AUPRC and `(k-mer + encoder) − k-mer` AUPRC,
each with a paired bootstrap 95% interval.

**Why.** Published comparisons find 6-mer frequencies competitive with many
frozen DNA models (Civale et al., 2026). If the first interval includes zero,
the test data do not show that the encoder adds anything to 6-mer composition;
the k-mer detector is then the one to prefer, since it needs no GPU.

## 9. Evaluation: what each number means

The accuracy of the reference detectors and combiners is measured on whole
stretches of genome of held-out species, at the genome's own share of
positives ([protocol.md](protocol.md), [results.md](results.md)). The commands
of the package report the numbers below for any detector, on the user's data.

| Number | Command | What it answers | Why it is reported |
| --- | --- | --- | --- |
| AUROC | `train`, `evaluate`, `crossval` | is a random positive ranked above a random negative? | comparable with the literature; **insensitive to the false positives that matter when positives are 1%** |
| average precision at prevalence π | same | from the strictest threshold to the most lenient, how precise are the calls on average as more of the real windows are recovered? | one number for the whole precision–recall curve instead of one threshold; computed by re-weighting the test examples so that a fraction π is positive |
| precision and recall of the top π | `crossval`, `train` | if the top-scoring π of windows are called, how many are right, how many are found? | the rule `--call-fraction` applies, with no threshold from other data |
| its range and `top_false_positives` | same | on how many background windows does that precision rest? | with 0–6 false positives among a few thousand background windows, a precision of 0.5 and of 0.9 are not distinguishable; the Jeffreys interval says so |
| element precision, recall, bp Jaccard, boundary error | `evaluate-calls` | do the called *elements* of a scan match a reference? | the only numbers that describe a scan |
| `calls_outside_reference` | `evaluate-calls --also NAME=BED` | what are the calls the reference does not confirm? | references are incomplete: a call at an ENCODE element that the reference lacks is not the same error as a call in a repeat |

**Unseen species (`bridge crossval`).** Every species is held out once; the
probe is fitted on the others except one used for regularisation and thresholds.
Reported per fold and as mean, minimum and maximum. For fine-tuned detectors the
same is done with one `bridge finetune` run per held-out species.

**Reading a precision.** Precision is agreement with one reference, which is
incomplete, and it depends on prevalence. Compare it with the base rate, the
precision of calling at random.

## 10. Descriptive annotation

Annotations are attached to calls and never influence them: motif matches
(JASPAR/MEME matrices, log-odds against a uniform background, per-position
p-value threshold, both strands, uncorrected for multiple testing) and the
distance to the nearest annotated start site.

## 11. What is verified

`pytest` runs every workflow on synthetic genomes with planted elements.
`bridge validate ENCODER` checks that an encoder behaves as the pipeline
assumes: shape, finite values, determinism, strand invariance, tolerance of
`N`. Both show that the software works, not that it is accurate.

## 12. Limitations

1. **Measured accuracy covers the bundled detectors and combiners**, on the species and labels of
   [results.md](results.md). Any other detector is as good as its held-out
   metrics on the user's data.
2. **Labels define the task.** Element catalogues are assay-, threshold- and
   cell-type-dependent and incomplete; a detector cannot be better than the
   definition it was trained on.
3. **Distance from the training species decides.** Outside the clades
   represented in training, precision is low for chromatin features with every
   method tried (§4.3).
4. **Sequence only.** A locus gets one score for all cell types and conditions.
5. **Enhancer calls are candidates.** The enhancer detector is trained on
   regions called from chromatin assays. On sequences tested in reporter assays
   it separates active from inactive ones weakly
   ([results.md §6](results.md#6-reporter-tested-sequences)).
6. **Models trained by others.** GENERator-v2 was pre-trained on gene
   regions of eleven of the fourteen test genomes, Helixer was trained or
   validated on annotations of the same eleven, and Borzoi was trained on
   human and mouse assays. Three species new to them were tested for start
   sites ([results.md §8](results.md#8-what-the-models-had-seen-of-the-test-species)).
7. **Homology.** Splits by chromosome do not separate paralogues or repeat
   families; exact duplicates are removed, near-duplicates are not. Related
   species share orthologous elements, which is the transfer being measured.
8. **Fine-tuning settings were fixed, not searched**, and they and the read-out
   were chosen on the species they are tested on by leave-one-out
   ([design-evidence.md §1](design-evidence.md#1-how-these-numbers-were-measured)).
9. **Licences.** Several checkpoints are non-commercial
   ([encoders.md](encoders.md)); read a checkpoint's terms before using or
   sharing a detector built on it.

## References

- Civale et al. What DNA Foundation Models Learn Beyond Sequence Composition.
  arXiv:2610.15711 (2026).
- Hu et al. LoRA: Low-Rank Adaptation of Large Language Models. arXiv:2106.09685
  (2021).
- Ledneva et al. GENEB: Why Genomic Models Are Hard to Compare. ICML 2026.
  arXiv:2606.04525.

Model references are in [encoders.md](encoders.md).
