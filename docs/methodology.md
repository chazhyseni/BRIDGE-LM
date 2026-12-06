# How BRIDGE-LM works, and why

This document follows a genome through the pipeline. For every step it says
what is computed, **why it is done that way**, what was measured to justify
it, and what the step hands to the next one. The measurements behind the
choices are in [findings.md](findings.md); the accuracy of the shipped
detectors is in [reference-detectors.md](reference-detectors.md).

## 1. The problem and the plan

**The problem.** A genome has been assembled; nobody has run CAGE, ATAC-seq
or ChIP-seq on the species. Where are its promoters, its open chromatin, its
enhancers?

**The plan.** In species that *have* been profiled, such elements are known.
If the sequence properties that make a promoter a promoter are shared between
species, a model that learns them where labels exist can be applied where
they do not. Everything in BRIDGE-LM serves that transfer, and the transfer
is what is measured: every accuracy figure for the reference detectors is
for a species left out of their training.

The plan has four parts, and each can fail on its own:

| Part | Question it answers | Where it fails |
| --- | --- | --- |
| a representation (§2) | what does the model see in 500 bp of DNA? | the representation does not contain the feature, or not in a form the classifier can read |
| a classifier on it (§3) | which windows look like the labelled ones? | too few or unrepresentative labels; shortcuts such as base composition |
| training species (§4) | whose elements does it learn from? | the scanned species has no relative among them |
| a calling rule (§5–6) | which scores become calls in *this* genome? | thresholds tuned in one genome call nothing, or everything, in another |

A **detector** is the result of the first three: an encoder, optionally a
small set of weight updates to it, a linear model on its output, and
thresholds. A **scan** applies the fourth.

**Not in scope.** BRIDGE-LM does not discover element classes without
labels, does not predict in which cell type an element is active (the same
sequence gets the same score everywhere), and does not model variants,
expression or 3D contacts.

## 2. The representation: encoders

An *encoder* turns DNA into vectors. Three kinds are supported, because they
see different things and none is best everywhere (§2.4).

**Window encoders** map one window to one vector. The k-mer baseline counts
6-mers; a DNA language model reads the window and its token representations
are pooled into one vector. A genome is scanned with overlapping windows.

**Dense encoders** are the trunks of sequence-to-function models (Enformer,
Borzoi, AlphaGenome). They read 131–524 kb at once and return one vector per
32 or 128 bp bin of the central *core*; the flanks are context. One forward
pass scores a whole core, so a megabase takes seconds rather than minutes, at
the price of memory. `bridge train --pool-bp` averages neighbouring bins
before the classifier so that each score describes a window; the pooling is
stored in the detector.

**Combined encoders** (`WINDOW+DENSE`, e.g. `generator-v2-1.2b+borzoi`)
describe a window twice: by the window encoder's vector for the window
alone, and by the mean of the dense encoder's bins over it, read where the
window lies on its chromosome. The vectors are concatenated. *Why:* the two
parts err differently — a language model sees only the 500 bp, a track model
sees context but was trained on two mammals — and joined they were at least
as good as the better part in nearly every held-out species
([encoders.md](encoders.md#measured-comparison)).

### 2.1 Which layer, and how tokens are pooled

A language model has many layers and one vector per token; a window needs one
vector. The first version of BRIDGE-LM took the mean over tokens of the
**final** layer for every model, as most benchmarks do. That choice was
tested instead of assumed, and it was wrong for the model that mattered most:

- For **GENERator** (a causal model: each token sees only what precedes it)
  the final layer is specialised for predicting the next token, and the mean
  mixes tokens that have seen almost nothing with tokens that have seen the
  whole window. The **last token of layer 13 of 26** raised the precision of
  promoter probes on held-out species from 0.32 to 0.46 (average precision
  with 1% of windows positive, mean of 15 species; [findings.md
  §3](findings.md#3-the-representation-was-read-at-the-wrong-place)). The
  explanation is an interpretation; the gain is measured.
- For **Nucleotide Transformer v2** (bidirectional: every token sees the
  whole window) layer and pooling changed the same number by at most 0.02.

Hence the two encoder options `layer=N` (use the first N layers; the rest are
not computed, so `layer=13` also halves the cost of GENERator) and
`pooling=mean|last`, available for the GENERator models. The defaults are the
released behaviour (final layer, mean); the fine-tuned reference detectors
use `layer=13`, `pooling=last`.

### 2.2 Strand, ambiguous bases, pinned weights

- **Strand.** An element is the same element on either strand. Language-model
  encoders therefore average the vectors of a window and its reverse
  complement by default (`--no-rc-average` halves the cost). The k-mer
  encoders count canonical k-mers, and Caduceus-PS is strand-symmetric by
  construction. Dense trunks read the given strand unless `--rc-average`.
- **Ambiguous bases.** Input is normalised to `ACGTN`; other characters are
  an error. Windows and bins with more than 10% `N` are skipped when scanning
  and when building training data.
- **Pinned weights.** Checkpoints are pinned to a Hub revision: several ship
  custom code that runs on load, and pinning ensures the code that runs is
  the code that was validated. Evo 2 and AlphaGenome are fetched by their
  own packages, which take no revision.

### 2.3 What the next step receives

A matrix: one row per training window (or bin), one column per embedding
dimension. Embeddings of a table are cached by content, so trying another
classifier costs seconds.

### 2.4 Which encoder: the measured answer

No encoder wins everywhere, and that is the reason the encoder is a
parameter. What decides is **what the encoder was trained on, relative to the
species scanned** ([findings.md §5](findings.md#5-where-the-vertebrate-numbers-came-from)):

- Track-model trunks carry promoter and chromatin knowledge of human and
  mouse. It transfers to other amniotes (rat for chromatin; rat, dog,
  macaque and chicken for promoters — the species that have the data) and
  weakens sharply beyond: the precision of the top 1% of a Borzoi-trunk
  open-chromatin probe falls from 0.39–0.53 in mammals to 0.05–0.14 in
  zebrafish, fly, *C. elegans*, *Arabidopsis* and yeast.
- Language models trained on many eukaryotes carry less about chromatin but
  do not stop at the amniotes; they are the only basis for a detector
  elsewhere, and the one that fine-tuning (§3.2) improves most.
- 6-mer composition is a real baseline, not a strawman: in mammals G+C
  content alone, untrained, matches the k-mer detectors. Every detector is
  therefore compared with it (§7).

## 3. The classifier: three ways to make a detector

### 3.1 A probe on a frozen encoder (`bridge train`)

**What.** A regularised linear model on the embeddings: logistic regression
for classes, ridge regression for quantitative targets. Nothing in the
encoder changes.

**Why.** It is cheap (seconds on a laptop once embeddings exist), convex (no
seeds or schedules), needs few examples, and works with every encoder,
including those that cannot be fine-tuned on a single GPU. It is also the
protocol of the public benchmarks, so results are comparable in kind.

**Its limit, measured.** A probe can use only what the frozen encoder already
makes linearly readable. Replacing the linear model by a one-hidden-layer
network, or halving the number of training windows, moved the result by
amounts within its uncertainty and in both directions
([findings.md §8](findings.md#8-what-was-tried-and-did-not-help)), whereas
changing the representation (§2.1, §3.2) moved it several-fold. Other
classifiers and larger training sets were not tried.

**How.** Given training embeddings `X` and labels `y` (class 0 is
background):

1. features are standardised with the training mean and standard deviation;
2. an L2-regularised logistic regression is fitted for each `C` in
   `{0.01, 0.1, 1, 10}`; the `C` with the lowest **validation** log loss is
   kept. No class re-weighting;
3. thresholds are chosen on the **validation** split (§5).

The test split is never used to fit or choose anything.

*Overlapping classes* (`--multilabel`): one independent logistic regression
per class; an example whose status for a class is unknown is left out for
that class only. *Quantitative targets*: one ridge regression per target,
penalty from `{1, 10, ..., 1e5}` by validation error; no thresholds.

### 3.2 Fine-tuning the encoder (`bridge finetune`)

**What.** The encoder itself is adjusted to the feature. For every attention
projection `W` of the language model two small matrices are trained whose
product is added to it, `W + BA` (low-rank adaptation, LoRA; Hu et al.,
2021), together with a linear output layer. The released weights are not
touched.

**Why.** It removes the limit of §3.1: the model is allowed to make the
feature readable. Measured on species held out of training — the first
release's frozen detector (final layer, mean) against the fine-tuned one
(layer 13, last token):

| Promoters, held-out species | frozen probe | fine-tuned |
| --- | --- | --- |
| mouse | 0.60 | 0.71 |
| zebrafish | 0.46 | 0.72 |
| *Arabidopsis* | 0.36 | 0.54 |
| fruit fly | 0.16 | 0.46 |

(precision of the top 1% with 1% of windows positive; GENERator-v2 1.2B; all
species in [reference-detectors.md](reference-detectors.md#per-held-out-species)).
The read-out alone accounts for part of this; with the read-out fixed at
layer 13, fine-tuning still raised average precision from 0.73 to 0.81
(mouse), 0.54 to 0.68 (*Arabidopsis*) and 0.17 to 0.43 (fly), and a small
convolutional network trained from nothing on the same windows was near
chance in the last two ([findings.md §4](findings.md#4-the-encoder-was-frozen)):
the gain comes from adapting a pre-trained model.

**How.**

1. *What is trained:* matrices of rank 16 on the query, key, value and output
   projections of every layer in use, and the output layer: 2.7 million
   numbers for 13 layers of GENERator-v2 1.2B, 0.2% of the model's size.
2. *On what:* the training split of the window table — the same table
   `bridge train` takes. Each window is shown on a random strand if the
   encoder averages strands.
3. *Schedule:* 3 epochs, batches of 32, AdamW, learning rate rising to 2e-4
   (output layer 1e-3) over the first tenth and decaying after; gradients
   clipped at norm 1. These are fixed defaults, not tuned per feature.
4. *What is kept:* the low-rank matrices, in half precision, as
   `adapter.npz` in the detector directory (5 MB for 13 layers of
   GENERator-v2 1.2B). The output layer becomes the detector's probe.
5. *Then exactly as `bridge train`:* thresholds from the validation split,
   metrics on the test split, the k-mer baseline.

**What a scan pays.** Nothing: loading a detector adds `BA` to `W` once, so
an adapted encoder runs at the speed of the released one. The detector
records the SHA-256 of its adapter and refuses another file.

**When not.** Fine-tuning needs a GPU with the model in memory (GENERator-v2
1.2B: an A10G handles 25,000 windows, 3 epochs, in 11 minutes with
`layer=13`, an L40S in 4), several thousand labelled windows, and a language
model whose attention projections the adapters can reach: every result here
is for `generator-v2-*`; `nt-v2-*` and `gena-lm-large-t2t` were checked to
run; the others are refused with an error (`dnabert2`, the HyenaDNA, Caduceus
and Evo 2 models). For those, for dense and combined encoders, and for a
first look, use a probe.

### 3.3 Adapting a detector to your species (`bridge train --start-from`)

**What.** If a few elements of the feature *are* known in the species to be
scanned — a handful of validated promoters, a small ATAC experiment —
a shipped or trained detector can be adjusted to them instead of being used
unchanged or discarded.

**Why.** Measured on 22 combinations of feature, detector and held-out
species ([findings.md §7](findings.md#7-a-few-labels-from-the-target-species)):
with 32 labelled elements of the target species, adjusting the transferred
detector raised its average precision in 19 cases and lowered it in none
(median +0.05; with 128 elements +0.12; honeybee promoters 0.10 → 0.30 →
0.45). A probe fitted on the same elements alone, without the transferred
detector, was worse than the adjusted one in most cases.

**How.** The new probe is fitted with a penalty on its distance *from the
starting detector* rather than from zero, so with few examples it stays
close to what was transferred and with many it moves away. Candidates are
the starting probe with only its offset and scale refitted, prior-centred
fits of five strengths, and a fresh probe; five-fold cross-validated log loss
on the new examples chooses among them, preferring the candidate that departs
least when several are within one standard error. With fewer than about 30
positive examples the result is unreliable (with 8: median change 0.00,
range −0.13 to +0.14), and the command says so.

### 3.4 What the next step receives

A directory: `probe.npz` (means, scales, weights), `probe.json` (classes,
thresholds, the exact encoder specification, hashes of the training data,
metrics, library versions) and, if fine-tuned, `adapter.npz`. Prediction
needs only NumPy on top of the encoder; loading never unpickles code.

## 4. Training data

### 4.1 Positives and background

Input is a table of `sequence,label[,group][,species][,split]`; `bridge
make-dataset` builds one from a genome and BED files.

- **Positives** are fixed-length windows centred on each element's midpoint
  — 500 bp in everything reported here, about a core promoter with its
  flanks. `--window` takes other lengths; none was compared.
- **Background** is real genomic sequence of the same genome, drawn
  uniformly, at least one window away from every element.
  *Why real sequence:* a detector's task in a scan is to tell elements from
  the rest of the genome. Shuffled sequence differs from real DNA in its
  higher-order structure, so a classifier can separate the two without
  learning what distinguishes an element from its genome. `--negatives
  shuffle` exists as a control and its output is flagged.
- **G+C matching** (the default of `make-dataset`) draws background with the
  G+C distribution of the positives. *Why:* it removes the cheapest shortcut
  and makes a comparison of encoders harder to win by composition. *Why the
  shipped detectors were nevertheless trained on unmatched genomic
  background:* that is what a scan sees, and thresholds and precision
  estimates are only meaningful against it (§5).
- Sequences are de-duplicated across the table, a sequence and its reverse
  complement counting as one; a sequence with two labels is removed.

### 4.2 Splits

By chromosome (`--val-chroms`, `--test-chroms`), by group, or — for the
question this package exists for — **by whole species** (`--val-species`,
`--test-species`). A random split is made only with a warning: neighbouring
or homologous windows on both sides inflate test metrics. The detector
records whether any group occurs in more than one split.

### 4.3 Which species to train on

**Why it matters more than the encoder.** Holding a grass out and training
open-chromatin probes on eight species without a grass gave an average
precision of 0.03–0.08; adding three *other* grasses gave 0.21–0.46 — a four-
to eight-fold gain from relatives alone, with the same encoder and the same
held-out species. Training on the three grasses only was about as good as
training on everything ([findings.md §6](findings.md#6-the-training-species-had-no-relatives-of-the-target)).

**Consequence.** The reference tables were extended by four grasses, and the
first question for a new genome is which training species are related to it
([reference-detectors.md](reference-detectors.md#which-detector-for-which-genome)).
If labelled elements exist in a relative of your species, train with them
(§3): for the grasses that was worth more than any change of encoder.

### 4.4 Dense detectors

Input is a genome, one BED file per class and three disjoint chromosome
lists. A bin takes the class that covers at least half of it, is background
if no element touches it, and is left out if partly covered or `N`-rich.
Training subsamples background bins per chunk (default 10 per element bin);
validation and test keep every labelled bin, which preserves the genomic
class balance. `--multilabel` and `--signal` work as for windows.

## 5. From scores to calls in a genome never seen

A classifier returns a probability per window. A scan needs a threshold, and
the threshold is where transfer between species breaks most visibly.

**Thresholds from validation data.** For every class two thresholds are
stored: `call` maximises F1 on the validation split, `screen` is the highest
threshold that still recovers 95% of the validation positives. Because an
F1-optimal threshold depends on how common the class is, and a training table
is far richer in positives than a genome, every detector also stores its
validation curve, from which the threshold of highest *expected* F1 at an
assumed fraction π of positive windows is derived (`--prevalence π`), with

    expected precision = π · recall / (π · recall + (1 − π) · FPR).

**Why that is not enough.** Scores shift between genomes: base composition
alone moves them. Measured: with its stored threshold, a k-mer promoter
detector trained without fly called 2,386 merged stretches that covered most
of fly chromosome arm 2L ([findings.md §9](findings.md#9-what-the-evaluation-hid)).

**Thresholds from the scanned genome (`--call-fraction q`).** The scan first
scores a uniform sample of the sequence it is about to scan — up to 20,000
non-overlapping windows for a window detector, the bins of up to 64 chunks
for a dense one — and takes, per class, the 1 − q quantile of the scores as
the threshold. Since elements are rare, the sample is essentially the
genome's own background; the detector is used as a *ranking* and the genome
supplies the scale. `q` is the share of *windows* allowed to pass, not the
share of sequence that ends up called: elements are still formed by window
support and merging (§6). And it cannot tell whether the feature is really
that common.

**Choosing q.** No rule gives it exactly. Start from the fraction of the
genome the feature is expected to cover, which depends on how compact the
genome is: reference promoters cover 0.6% of mouse chromosome 19, 6% of fly
chromosome arm 2L and 9% of *Arabidopsis* chromosome 4; reference open
chromatin 2%, 7% and 16%. `0.01` suits a mammal-sized genome; a compact
genome needs several times more. Then compare the called fraction the scan
reports with what you expected.

**A warning instead of silence.** Every scan reports the fraction of the
sequence it called. Above 25% without `--call-fraction`, it warns that the
stored thresholds probably do not fit the genome.

**Repeats (`--max-masked-fraction`).** In a soft-masked FASTA, windows that
are mostly lower-case can be skipped, in the scan and in the calibration
sample alike. *Why:* in mouse, 24–39% of the promoter calls of Borzoi-based
detectors lay in young L1 elements; without the calls that were mostly
masked their precision rose from 0.56 to 0.76 at unchanged recall, and the
option raised that of the k-mer detector from 0.40 to 0.50
([findings.md §9](findings.md#9-what-the-evaluation-hid)). *Why optional:*
3% of the reference promoters and 13% of the reference open chromatin there
derive from repeats and are lost, and GENERator detectors did not gain.

## 6. Scanning and element calling

**Window detectors.** Windows of the training length are taken every `stride`
bp (default a quarter of the window). Each window is classified with the
`call` threshold. For every stride-sized bin the scan records the **score**
(mean probability of the windows containing the bin) and the **support** (the
fraction of those windows that were classified as the class). A bin is called
when its support reaches `min_support` (default 0.5). *Why support and not a
threshold on the mean:* thresholds were tuned on single windows; averaged
probabilities have a different distribution.

**Dense detectors.** Chunks are tiled so that their cores partition the
sequence. A bin is called when the probability of its most probable class
reaches that class's threshold.

**From bins to elements.** Consecutive called bins form a run; runs separated
by at most `merge_gap` (default one bin) are merged; elements shorter than
`min_length` are dropped. Each element reports its highest and mean bin
score and its summit. Boundaries are multiples of the bin size.

**Screening.** A cheaper window detector (typically k-mer) can serve as a
first pass: only windows near its positives are embedded by the main
detector, the rest count as background votes. Screening only removes work: it
can lose calls (by the screen's miss rate) but cannot create one.

**Multilabel detectors** apply the rules per class; **regression detectors**
call nothing and return a track.

**What the next step receives.** BED (calls with scores and summits), TSV,
JSON (statistics, thresholds used, called fraction) and optional bedGraph
tracks.

## 7. The composition baseline

For every detector on a learned encoder two more probes are fitted on the
same examples: 6-mer frequencies alone, and 6-mer frequencies joined with the
embedding. The detector stores, per class, on the test split: the k-mer
probe's AUROC and AUPRC; `encoder − k-mer` AUPRC and `(k-mer + encoder) −
k-mer` AUPRC, each with a paired bootstrap 95% interval.

**Why.** Published comparisons find 6-mer frequencies competitive with many
frozen DNA models (Civale et al., 2026), and here G+C content alone matched
the k-mer detectors in mammals. If the first interval includes zero, the
test data do not show that the encoder adds anything to 6-mer composition;
the k-mer detector is then the one to prefer, since it needs no GPU.

## 8. Evaluation: what each number means

The first version reported AUROC and one precision figure. Both flattered
([findings.md §9](findings.md#9-what-the-evaluation-hid)); the evaluation now
states what a user of a scan will see.

| Number | Command | What it answers | Why it is reported |
| --- | --- | --- | --- |
| AUROC | `train`, `evaluate`, `crossval` | is a random positive ranked above a random negative? | comparable with the literature; **insensitive to the false positives that matter when positives are 1%** |
| average precision at prevalence π | same | how pure are the top-ranked windows when a fraction π of windows is positive? | this is the quantity a scan lives by; computed by re-weighting the test examples to π |
| precision and recall of the top π | `crossval`, `train` | if the top-scoring π of windows are called, how many are right, how many are found? | the rule `--call-fraction` applies, with no threshold from other data |
| its range and `top_false_positives` | same | on how many background windows does that precision rest? | with 0–6 false positives among a few thousand background windows, a precision of 0.5 and of 0.9 are not distinguishable; the Jeffreys interval says so |
| element precision, recall, bp Jaccard, boundary error | `evaluate-calls` | do the called *elements* of a scan match a reference? | the only numbers that describe a scan |
| `calls_outside_reference` | `evaluate-calls --also NAME=BED` | what are the calls the reference does not confirm? | references are incomplete: a call at an ENCODE element that the reference lacks is not the same error as a call in a repeat |

**Unseen species (`bridge crossval`).** Every species is held out once; the
probe is fitted on the others except one used for regularisation and
thresholds. Reported per fold and as mean, minimum and maximum. For
fine-tuned detectors the same is done with one `bridge finetune` run per
held-out species.

**Reading a precision.** Precision is agreement with one reference. Elements
the reference lacks make right calls count as wrong; errors in the reference
work the other way. It also depends on prevalence: the same detector has a
higher precision in a genome where the feature is commoner. Compare it with
the base rate — the precision of calling at random.

## 9. Descriptive annotation

Annotations are attached to calls and never influence them: motif matches
(JASPAR/MEME matrices, log-odds against a uniform background, per-position
p-value threshold, both strands; not corrected for multiple testing) and the
nearest annotated start site with its distance, which is not evidence of regulation.

## 10. What is verified

- `pytest` runs complete window, dense, fine-tuning and adaptation workflows
  on synthetic genomes with planted elements, with exact expectations.
- `bridge validate ENCODER` checks on the current machine that an encoder
  honours its contract — shape, finiteness, determinism, independence from
  batch composition, strand invariance, tolerance of `N`.
- Both establish that the software works, not that it is accurate: synthetic
  data carries no biology.

## 11. Limitations

1. **Measured accuracy covers the reference detectors**, on the species and
   annotations of [reference-detectors.md](reference-detectors.md). Any other
   detector is as good as its held-out metrics on the user's data.
2. **Labels define the task.** Element catalogues are assay-, threshold- and
   cell-type-dependent and incomplete; a detector cannot be better than the
   definition it was trained on.
3. **Distance from the training species decides.** Outside the clades
   represented in training, precision is low for chromatin features with
   every method tried (§4.3).
4. **Sequence only.** A locus gets one score for all cell types and conditions.
5. **"Enhancer" is not separable from other open chromatin by these
   detectors** (AUROC 0.65 in held-out species): an enhancer call is an
   open-chromatin call away from a promoter
   ([findings.md §10](findings.md#10-the-enhancer-detectors-do-not-separate-enhancers-from-other-open-chromatin)).
6. **Leakage through pre-training.** Language models have seen the reference
   genomes they are probed on (without labels). Track models were trained on
   human and mouse functional data: for those species their detectors are not
   tested on novel sequence.
7. **Leakage through homology.** Splits by chromosome do not separate
   paralogues or repeat families; exact duplicates are removed, near-
   duplicates are not. Related species share orthologous elements — which
   is the transfer being measured.
8. **Fine-tuning defaults were fixed, not searched**, and they and the
   read-out were chosen on species of the benchmark itself
   ([findings.md §2](findings.md#2-how-to-read-the-numbers)).
9. **Confidence intervals** resample examples independently; neighbouring
   windows are correlated, so true uncertainty across loci is larger.
10. **Licences.** Several checkpoints are non-commercial
    ([encoders.md](encoders.md)); detectors built on them inherit that.

## References

- Civale et al. What DNA Foundation Models Learn Beyond Sequence Composition. arXiv:2610.15711 (2026).
- Hu et al. LoRA: Low-Rank Adaptation of Large Language Models. arXiv:2106.09685 (2021).
- Ledneva et al. GENEB: Why Genomic Models Are Hard to Compare. ICML 2026. arXiv:2606.04525.

Model references are in [encoders.md](encoders.md).
