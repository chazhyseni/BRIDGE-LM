# How BRIDGE-LM works

This page explains how BRIDGE-LM learns sequence scores, applies them across an assembly, and turns supported scores into genomic calls.

**What was scored.** The reported genome evaluation ranks labelled, non-overlapping tiles, each a 500 bp scored window, against the [protocol's experimental references](protocol.md). Detector ranking uses species-and-partner-excluding refits for the eight cross-validation species and corresponding bundled weights for the other six, divided into independent test species and species absent from pre-training. A package scan instead scores overlapping windows or dense-output bins and merges supported bins into elements. The [evaluated-constructions table](protocol.md#training-and-selection) separately identifies frozen probes and combiners.

- [The approach in brief](#the-approach-in-brief)
- [Scope, inputs and outputs](#scope-inputs-and-outputs)
- [Training data](#training-data)
- [Representations](#representations)
- [Fitting a detector](#fitting-a-detector)
- [From scores to thresholds](#from-scores-to-thresholds)
- [Scanning and element calling](#scanning-and-element-calling)
- [Gene models and the combiner](#gene-models-and-the-combiner)
- [The composition baseline](#the-composition-baseline)
- [Evaluation measures](#evaluation-measures)
- [Descriptive annotation](#descriptive-annotation)
- [What is verified](#what-is-verified)
- [Limitations](#limitations)
- [References](#references)

## The approach in brief

BRIDGE-LM learns from species with experimentally mapped elements, then scores sequence in another assembled genome. Separate detectors predict transcription start sites, accessible chromatin and enhancer candidates; a combiner adds gene information for start-site prediction.

The bundled workflow separates sequence scoring, threshold selection and element calling.

| Step | What it does | Why it is used | Supporting evidence |
| --- | --- | --- | --- |
| Read sequence | Fine-tuned GENERator-v2 encoder and linear output model | Learn sequence features associated with each element's labels | [Read-out comparison](design-evidence-encoders.md#which-layer-and-pooling) |
| Include flanks | Read sequence on either side of the scored tile | Supply context while keeping the scored coordinates fixed | [Flank comparison](design-evidence.md#how-much-flanking-sequence) |
| Learn from genome tiles | Fit tiled labels with uniformly sampled negatives and a feature-specific species panel | Train on the window geometry encountered across a genome | [Training-table comparison](results.md#2-transcription-start-sites) |
| Add gene information | Combine detector scores, sequence descriptors and gene positions | Use complementary evidence for start sites | [Combiner comparison](results.md#3-gene-models-and-annotations) |
| Select a threshold | `--call-fraction` uses the scanned genome's score distribution | Set a threshold without target-genome labels | [Threshold transfer](design-evidence.md#which-threshold-transfers) |
| Call elements | Require window support, then merge and filter bins | Turn overlapping scores into genomic regions | [Calling procedure](#scanning-and-element-calling) |

Supporting experiments measure distinct constructions. The start-site fine-tuning comparison also changes tables, species, validation splits and context. The centred-window versus tile comparison changes example counts and species. The flank comparison starts from the same sampled central tiles before sequence de-duplication; start-site AP rises in all fourteen species, but its 2 kb alternative also changes training from 2 to 3 epochs. These comparisons measure the stated constructions rather than isolated effects.

The frozen centred-window read-out experiment improves mean start-site AP with the selected read-out. AP runs from 0 to 1, higher is better; the [sampled-reference protocol](protocol.md#sampled-ranking-and-region-benchmark) specifies its reweighted prevalence. This is supporting probe evidence, not bundled fine-tuned-detector accuracy.

| Frozen-probe read-out comparison | Mean start-site AP |
| --- | ---: |
| Final layer, mean pooling | 0.32 |
| Layer 13 with last-token pooling | 0.46 |

The [three-species pilot](design-evidence-encoders.md#which-layer-and-pooling) tests fine-tuned read-outs separately. Frozen joined probes, including GENERator-v2 with Borzoi, were also tested. Their layer-13 last-token GENERator read-out and fitting recipe differ from bundled `*-generator-borzoi` probes, which use final-layer mean pooling. The threshold-transfer experiment used centred-window detectors. Each experiment's object and exclusions are recorded in the [protocol](protocol.md#training-and-selection).

## Scope, inputs and outputs

A detector scores a DNA window for a labelled element class. A scan applies it across an assembly and calls regions; a combiner scores non-overlapping tiles for start sites using detector scores and gene information.

Prediction requires an assembled genome. Training also requires labelled windows from species with experiments. A combiner additionally accepts predicted gene models or an existing annotation; gene models can be predicted from sequence without functional data.

An **encoder** converts DNA into a numerical vector, or embedding. A **detector** contains encoder settings, any fitted encoder updates, a linear output model and thresholds. A **window** is the stretch being scored; a **tile** is a fixed non-overlapping window used in training, evaluation or the combiner. A scan uses overlapping windows.

![A detector learns from labelled tiles with flanks, then scores overlapping windows in a new genome; a target-score threshold and window support determine which bins are merged into calls](figures/detector.svg)

One sequence receives one score across cell types and conditions. The labelled tasks locate elements; discovering element classes without labels, modelling variants and predicting expression are outside these tasks. Transfer evaluation withholds the scored species' labels from detector fitting; [target-species adaptation](#adapting-a-detector) deliberately uses some target labels.

## Training data

Training tables supply sequences and labels; splits separate weight fitting, validation and testing. The bundled evaluated recipe uses tiled chromosomes, while `bridge make-dataset` builds custom tables centred on labelled elements.

### Training windows of the bundled detectors

Bundled fine-tuned detectors learn from non-overlapping chromosome tiles labelled positive, negative or excluded by the [protocol rules](protocol.md#targets-and-label-rules).

The settings below distinguish the scored tile, its context and the number of sampled examples.

| Bundled training setting | Value | Unit or meaning |
| --- | ---: | --- |
| Scored tile length | 500 | bp |
| Positive sampling cap per species | 3,000 | tiles |
| Uniform negative sampling cap per species | 9,000 | tiles |
| Maximum central-tile N fraction | 10% | bases, before flanks are added |
| Flank on each side, maximum | 500 | bp, clipped at chromosome ends |

Training sampling excludes tiles overlapping padded evaluation blocks, except for the whole-genome budding-yeast evaluation: its training-table coordinates are not spatially disjoint from evaluation coordinates. Species-excluding detector folds still exclude the scored species' fitting labels, as specified in the [construction table](protocol.md#training-and-selection).

The N filter applies to the central tile, not the extended sequence. [`flank=500`](results.md#2-transcription-start-sites) records the bundled context setting. The [detector catalogue](reference-detectors.md#training-data) lists species and label sources and gives sampling details.

<a id="positives-and-background"></a>

### Building custom training tables

`bridge make-dataset` extracts labelled windows and background from a genome and BED files. Its defaults serve custom centred-window training; they differ from the bundled tiled construction.

| Dataset component | Custom `make-dataset` construction | Bundled fine-tuned construction |
| --- | --- | --- |
| Positive geometry | Fixed-length windows centred on element midpoints | Whole-chromosome tiles under evaluation label rules |
| Background | Real sequence drawn uniformly at least one window from every element | Uniformly sampled negative tiles |
| G+C distribution | G+C-matched to positives by default | Unmatched, as encountered by a scan |
| Duplicate rule | Sequence and reverse complement count as one; duplicates removed across the table and conflicting labels removed | Sequence de-duplication also affects comparisons of tile and flanked tables |

`--window` controls centred-window length; the reported centred-window experiments use 500 bp. `--negatives shuffle` remains a flagged control. [Probe results](probe-results.md#how-much-is-base-composition) compares genomic and G+C-matched background.

The table requires `sequence` and `label` columns. Optional `group` keeps related examples together, `species` records their source, and `split` assigns training, validation or test rows.

### Splits

Splits separate chromosomes, related groups or whole species so that test scores answer the intended transfer question. A random split is made only with a warning; the detector records any group present in more than one split.

`--val-chroms` and `--test-chroms` specify chromosome splits; `--val-species` and `--test-species` specify species splits. Whole-species splits test transfer instead of recovery of neighbouring windows; [design evidence](design-evidence.md#how-to-read-this-file) distinguishes these experiments. Chromosome splits retain some homology, as described under [limitations](#limitations).

Training rows fit weights, validation rows select probe penalties and thresholds, and test rows measure the fitted detector. Fine-tuning selects validation checkpoints only with `--select-best`; bundled detectors retain the final checkpoint.

## Representations

Encoders turn DNA into features for the linear output model. Window encoders produce one vector per window, dense encoders produce vectors along a longer sequence, and combined encoders concatenate the two kinds.

### Window, dense and combined encoders

A window encoder reads each window separately. A k-mer encoder counts 6-letter words. A DNA language model reads base or short-word tokens and computes a vector for each token.

A dense encoder reads a long sequence and returns features for a shorter central **core**, divided into adjacent **bins**. Surrounding context supplies input but has no output bins. The **trunk** is the model body before assay-specific outputs; one trunk run returns one vector per core bin.

Dense models separate input length from output-bin width.

| Dense geometry | Value | Unit or scope |
| --- | ---: | --- |
| Borzoi output-bin width | 32 | bp |
| Enformer, AlphaGenome and default kmer-bins output-bin width | 128 | bp |
| Input-length lower end | 131 | kb across Enformer, Borzoi and AlphaGenome |
| Input-length upper end | 524 | kb across Enformer, Borzoi and AlphaGenome |

`bridge train --pool-bp` averages neighbouring bins and stores the pooling width. A combined encoder, `WINDOW+DENSE`, such as `generator-v2-1.2b+borzoi`, concatenates a window vector with the mean of dense bins overlapping that window. [Encoder configuration](encoders.md#choosing-a-mode-and-an-encoder) describes the modes.

### Read-out layer and pooling

Read-out selects a language-model layer; pooling averages its token vectors or selects the last token. Each layer transforms the preceding layer's token vectors. GENERator is causal, so tokens see only preceding tokens; Nucleotide Transformer v2 is bidirectional, so every token sees the whole window.

For GENERator, `layer=N` computes only the first N layers, and `pooling=mean|last` chooses the reduction. Encoder defaults use the final layer with mean pooling.

The bundled fine-tuned settings use an intermediate layer with last-token pooling.

| Bundled encoder setting | Value |
| --- | --- |
| Encoder | GENERator-v2 1.2B |
| Read-out layer | 13 |
| Pooling | Last token |

The [read-out experiment](design-evidence-encoders.md#which-layer-and-pooling) supplies the supporting comparisons.

### Strands, ambiguous bases and pinned weights

Language-model encoders average a window vector with its reverse-complement vector by default. `--no-rc-average` disables averaging and halves the cost. K-mer encoders treat each word and its reverse complement as the same canonical k-mer.

Caduceus-PS is reverse-complement equivariant: reversing and complementing the input transforms positional features correspondingly. Dense trunks read the supplied strand unless `--rc-average` is enabled.

Input is normalised to `ACGTN`; other characters cause an error. Scans filter the scored window or bin at 10% `N`; the bundled training filter uses the central tile before flanks, as specified above.

Transformers and safetensors checkpoints are pinned to a Hub revision. Evo 2 and AlphaGenome use packages that take no revision; see [encoder requirements](encoders.md#requirements).

## Fitting a detector

Three fitting routes change different parts of the detector: a probe fits only the output model, fine-tuning learns encoder adapters too, and adaptation adjusts an existing output model using target-species labels. Each route uses the training-table interface above.

### A probe on a frozen encoder

`bridge train` fits a regularised linear model on fixed encoder features. Classification uses L2-regularised logistic regression and quantitative targets use ridge regression. Features are standardised with the training mean and standard deviation.

Classification selects regularisation by validation log loss, without class re-weighting; validation also supplies thresholds. The candidates below use `C`, the inverse regularisation strength, so smaller values impose a stronger penalty.

| Logistic-regression candidate | Inverse regularisation strength, C |
| --- | ---: |
| Candidate strength | 0.01 |
| Candidate strength | 0.1 |
| Candidate strength | 1 |
| Candidate strength | 10 |

With `--multilabel`, each class receives an independent logistic regression; an example with unknown class status is omitted only for that class. Each quantitative target receives a ridge regression whose penalty is selected from `{1, 10, ..., 1e5}` by validation error. Regression has no thresholds.

A probe changes the output model while preserving encoder representations. [Design evidence](design-evidence.md#why-fine-tune-and-with-how-much-context-and-data) compares probes with fine-tuning.

### Fine-tuning the encoder

`bridge finetune` freezes the pre-trained encoder's base matrices and learns low-rank adapters plus a linear output layer. Low-rank adaptation, or LoRA, represents each update with matrices `A` and `B`, whose product changes an attention weight from `W` to `W + BA`; see Hu et al., 2021.

Adapters modify query, key, value and output attention projections. A training window is shown on a random strand when the encoder averages strands.

The bundled LoRA recipe fits a small fraction of the encoder and retains the final training state.

| Bundled fine-tuning setting or size | Value | Unit or meaning |
| --- | ---: | --- |
| Adapter rank | 16 | low-rank dimension |
| Encoder layers used | 13 | layers of the bundled encoder |
| Fitted adapters and output layer | 2.7 | million fitted numbers |
| Fitted share of model size | 0.2% | parameters |
| Training duration | 2 | epochs |
| Stored adapter size, approximately | 5 | MB in half precision |

AdamW training uses warm-up, learning-rate decay and gradient clipping. Rat provides validation data for thresholds, not weight fitting; a chromosome group from another training species supplies the required internal test split. That internal test measures held-out chromosomes, not species transfer. [Usage](usage.md#fine-tune-a-detector) distinguishes configurable defaults from bundled settings.

Adapters are stored in half precision as `adapter.npz`; the output layer becomes the linear output model. Threshold selection and test metrics follow `bridge train`, with an optional k-mer comparison. Loading merges the scaled adapter into each base weight once, avoiding per-token adapter computation. The detector records the adapter's SHA-256 and refuses a different file.

Fine-tuning requires several thousand labelled windows, a GPU holding the model and accessible attention projections. Bundled detectors use `generator-v2-*`; a Nucleotide Transformer pilot is in [design evidence](design-evidence.md#fine-tuning-or-a-frozen-probe). `nt-v2-*` and `gena-lm-large-t2t` were checked to run. `dnabert2`, HyenaDNA, Caduceus and Evo 2 are refused with an error. Dense and combined encoders take a probe. See [resource guidance](usage.md#compute-requirements), the [frozen-probe comparison](design-evidence.md#why-fine-tune-and-with-how-much-context-and-data) and [genome-tile accuracy](results.md#summary).

### Adapting a detector

`bridge train --start-from` adjusts an existing output model with labelled target-species windows; the encoder and any adapter remain fixed.

The starting candidate recalibrates output-weight scale and intercept while preserving ranking. Other candidates penalise squared distance from those recalibrated weights; larger `strength` permits a larger departure. Fresh probes fitted only to target windows are also candidates.

Cross-validated log loss selects among candidates using up to five folds. Candidates within one standard error of the best paired loss favour the least departure. With fewer than about 30 positives, adaptation is unreliable and the command warns. The [target-label experiment](design-evidence.md#can-a-few-target-species-labels-help) measures this setting.

## From scores to thresholds

A classification detector returns a probability score per window; a scan compares scores with class thresholds. Validation data or the target genome's score distribution can supply those thresholds.

### Validation thresholds and prevalence

`call` maximises validation F1, the harmonic mean of precision and recall. `screen` is the highest threshold recovering 95% of validation positives and retains a broader screening set. Precision is the positive share of called windows; recall is the share of positive windows called.

Prevalence π is the share of windows carrying the feature. `--prevalence π` uses the stored validation curve to choose the threshold with highest expected F1 at that assumed prevalence. [Threshold evidence](design-evidence.md#how-should-scores-become-calls) describes the adjustment.

<a id="calibration-on-the-target-genome"></a>

### Target-genome quantile thresholding

`--call-fraction q` sets a score threshold from the requested share of sampled windows or bins, before support voting and merging. It uses the 1 − q score quantile from a uniform sample of the sequence about to be scanned.

The sampling unit depends on the encoder mode.

| Mode | Sampling limit | Unit |
| --- | ---: | --- |
| Window detector | 20,000 | non-overlapping windows |
| Dense detector | 64 | chunks supplying bins |
| Combined encoder | 64 | chunks supplying windows with genomic context |

The requested fraction determines threshold eligibility, not final called-base coverage, true feature prevalence or target-species probability calibration. Window support and merging determine coverage; every scan reports the fraction called. Without `--call-fraction`, calling more than 25% triggers a warning that stored thresholds probably do not fit the genome. [Design evidence](design-evidence.md#how-should-scores-become-calls) gives threshold-selection guidance.

### Repeat filtering

`--max-masked-fraction` skips windows with too many lower-case bases in a soft-masked FASTA. Applying the same filter to the scan and its calibration sample keeps their scored populations aligned. [Design evidence](design-evidence.md#how-should-scores-become-calls) measures effects on calls and reference elements.

## Scanning and element calling

A scan scores windows or dense cores, calls supported bins, then merges and filters those bins. Boundaries describe the called bins, not the encoder's full input context.

### Window length, flanks and stride

A window detector steps along the genome using the scored length recorded in training. The default stride is a quarter of that length; stride applies to scored windows, not their flanks.

Scored windows and context have different roles in a flanked detector.

| Flanked-detector geometry | Value | Unit or role |
| --- | ---: | --- |
| Scored window | 500 | bp defining the output coordinates |
| Flank on each side | 500 | bp supplying context |

Training-table sequences must include the scored window and both flanks. Flanks do not extend output coordinates.

For each stride-sized bin, the scan averages probabilities from windows covering it and separately counts **support**, the fraction reaching the class's `call` threshold. A bin is called when support reaches `min_support`, default 0.5. The mean probability is reported, but support determines the call.

<a id="dense-bins-and-merged-elements"></a>

### Dense outputs and common element merging

Dense cores partition the sequence. A dense bin is called when its most probable class reaches that class's threshold; multilabel calling applies independently to each class, as described below.

Called bins from either scoring route form consecutive runs. Runs within `merge_gap` are merged, with a default gap of one bin; elements shorter than `min_length` are dropped. Each element reports its highest and mean bin score and summit. Boundaries are multiples of bin size.

### Screening and other target types

A cheaper window detector, typically k-mer, can screen the genome so that the main detector embeds only windows near screen positives. Screening can lose calls at its miss rate, but cannot create calls.

Multilabel detectors apply calling independently per class. Regression detectors return a track instead of calls.

## Gene models and the combiner

`bridge combine` scores non-overlapping tiles for transcription start sites by joining detector probabilities, sequence descriptors and gene positions.

### Prediction inputs

`--genes` supplies predicted gene models in GFF3 or GTF; `--annotation` supplies a curated annotation. Sequence-derived inputs are the three bundled fine-tuned detector probabilities, G+C content, CpG observed/expected and soft-masked-base share.

![The combiner receives detector scores, sequence descriptors and predicted-gene position and overlap features, each as a value and within-genome rank, and returns a start-site tile score](figures/combiner.svg)

Unsigned start distances use the nearest base of the tile interval, giving zero for a start inside it. Signed distance uses the tile midpoint, the integer part of `(start + end) / 2`, and the gene start nearest that midpoint. Negative is upstream and positive downstream along the gene strand; larger genomic coordinates are downstream on the plus strand and upstream on the minus strand.

The predicted-gene combiner uses nine gene-position features; the last row counts left genomic boundaries regardless of strand, not strand-oriented gene starts.

| Feature | Exact coordinate statistic | Unit |
| --- | --- | --- |
| Gene start | Unsigned distance from tile interval to nearest gene 5′ end | bp |
| Signed start | Tile midpoint minus nearest gene 5′ coordinate on plus strand; reverse subtraction on minus strand | bp |
| Coding start | Unsigned distance to leftmost base of a plus-strand coding segment or rightmost base of a minus-strand coding segment | bp |
| Gene overlap | Tile bases inside union of gene bodies divided by tile bases | fraction |
| Coding overlap | Tile bases inside union of coding segments divided by tile bases | fraction |
| UTR overlap | Tile bases inside union of 5′ untranslated regions divided by tile bases | fraction |
| Intron overlap | Tile bases inside gene bodies with exon records, excluding exonic bases, divided by tile bases | fraction |
| Outside distance | Zero for gene overlap; otherwise nearest gene-boundary distance using the half-open right boundary | bp |
| Nearby starts | Count of gene left boundaries within 50 kb on either side of tile midpoint, irrespective of strand | count |

A curated annotation supplies one gene-position feature: unsigned distance from tile interval to nearest annotated transcript start. Every input also enters as its within-genome rank, computed without target labels.

### Fitting and evaluated splits

The combiner averages seeded gradient-boosted classifiers fitted to the eight [cross-validation species](glossary.md#leave-one-out-species).

The same tree-size limits apply to each seeded classifier.

| Combiner setting | Value | Unit |
| --- | ---: | --- |
| Seeded classifiers averaged | 3 | classifiers |
| Boosting iterations, maximum | 200 | iterations |
| Leaves per tree, maximum | 15 | leaves |

Each training row receives detector scores from a fold excluding its species and its fold partner. Combiner cross-validation excludes the scored species from tree fitting but is non-nested: detectors scoring other training species can have used the eventual test species' labels. Independent test species and species absent from pre-training supply no labels at either fitting stage. The [protocol construction table](protocol.md#training-and-selection) defines these populations.

### Bundled files and outputs

The bundled combiners are `tss-genes` and `tss-annotation`; no sequence-only combiner is provided. [Results §3](results.md#3-gene-models-and-annotations) reports the selection comparisons. Trees are stored as arrays and evaluated with NumPy.

The start-site combiner outputs a bedGraph tile-score track, a BED of the highest-scoring tile share selected by `--call-fraction` with neighbours merged, and a table containing every tile and its columns.

## The composition baseline

The composition baseline tests what an encoder adds beyond short-word frequencies on matched examples. Package training compares learned-encoder probes with probes on 6-mer frequencies alone and on frequencies concatenated with embeddings. `--no-baseline` disables this comparison and was used for the bundled fine-tuned detectors.

When enabled, it stores test-split AUROC and AP. The output field `auprc`, displayed as AUPRC, contains average precision rather than trapezoidal precision-recall area. It also stores encoder minus k-mer AP and joined k-mer-plus-encoder minus k-mer AP, with paired bootstrap 95% intervals. Parentheses used for numerical uncertainty denote 95% intervals. An interval containing zero leaves a gain unresolved. Bundled fine-tuned detectors contain no baseline measurements; [frozen-probe comparisons](design-evidence.md#what-is-worth-combining) are separate.

## Evaluation measures

Window-ranking commands and `evaluate-calls` answer different questions: ranking quality and agreement of merged elements with references. Genome-tile AP in [results](results.md) does not measure merged scan-call accuracy; [the protocol](protocol.md#tile-scores-are-not-scan-calls) gives the scoring distinction.

The ranking outputs below describe user-supplied test windows. Fractions run from 0 to 1; higher is better except for the false-positive count at the same selection fraction and test set. The output names retain π; in top-π outputs it is the selected ranking fraction, while AP at prevalence π is a separate reweighted output.

| Output | Commands | Definition and denominator | Unit / direction |
| --- | --- | --- | --- |
| AUROC | `train`, `evaluate`, `crossval` | Probability that a random positive outranks a random negative | fraction; higher |
| Average precision, AP | `train`, `evaluate`, `crossval` | Precision averaged as positives are recovered | fraction; higher |
| Top-π precision | `crossval`, `train` | Positive test windows in top-ranked fraction divided by windows in that fraction | fraction; higher |
| Top-π recall | `crossval`, `train` | Positive test windows in top-ranked fraction divided by all positive test windows | fraction; higher |
| Precision interval | `crossval`, `train` | Jeffreys interval for top-π precision from finite labelled-window sampling | interval; not applicable |
| `top_false_positives` | `crossval`, `train` | Reference-negative windows among top-π selected windows | count; lower |

AP uses the test data's prevalence. AP at prevalence π reweights examples so that fraction π is positive; its random level is π. Top-π outputs use the ranking rule underlying `--call-fraction`, separately from any prevalence reweighting.

Call-agreement outputs assess merged elements or bases against an incomplete reference; they establish reference agreement, not confirmed biological activity.

| Output | Command | Definition and denominator | Unit / direction |
| --- | --- | --- | --- |
| Element precision | `evaluate-calls` | Called elements matching any reference divided by all called elements | fraction; higher |
| Element recall | `evaluate-calls` | Reference elements matched by any call divided by all reference elements | fraction; higher |
| bp Jaccard | `evaluate-calls` | Shared called/reference bases divided by their union | fraction; higher |
| Start boundary error | `evaluate-calls` | Median absolute start error, using the best-overlapping call per matched reference | bp; lower |
| End boundary error | `evaluate-calls` | Median absolute end error, using the best-overlapping call per matched reference | bp; lower |
| `calls_outside_reference` | `evaluate-calls --also NAME=BED` | Counts of calls matching no primary reference, assigned to the first matching additional reference; remaining calls counted as `unexplained` | counts; not applicable |

A call matches a reference when overlap covers at least `min_overlap` of the shorter interval, default 0.5.

`bridge crossval` withholds each species in turn, fits on the others except a validation species, and reports fold metrics plus their mean, minimum and maximum. These single-species folds differ from the genome-tile detector's paired exclusions; see [training and selection](protocol.md#training-and-selection).

## Descriptive annotation

Descriptive annotations attached after scoring leave predictions and boundaries unchanged. This differs from supplying a curated annotation as a combiner input.

Outputs can attach motif matches and distance to the nearest annotated start. Motifs use JASPAR/MEME matrices with log-odds against a uniform background. Both strands are tested at a per-position p-value threshold, without multiple-testing correction.

## What is verified

Software checks establish pipeline behaviour; experimental-reference evaluation establishes measured accuracy. Tests include synthetic genomes with planted elements. `bridge validate ENCODER` checks output shape, finite values, determinism, strand invariance and tolerance of `N`.

## Limitations

Accuracy applies to the [named evaluated construction](protocol.md#training-and-selection); other detectors require their own metrics. The following limits affect interpretation and new use.

- **Labels and conditions:** catalogues are incomplete and depend on assay, threshold and cell type. A detector learns that definition and assigns one sequence score across conditions.
- **Enhancer candidates:** chromatin-derived labels define candidate status; the [reporter test in results §7](results.md#7-enhancer-activity) separately measures activity.
- **Training relatives:** the [related-species experiment](design-evidence.md#do-related-training-species-help) tests frozen probes, not fine-tuned detectors.
- **Prior exposure:** excluding detector-fitting labels leaves encoder pre-training and gene-predictor development as separate exposures, recorded in the [protocol](protocol.md#species-and-prior-exposure).
- **Homology:** chromosome splits retain paralogues and repeat families. Exact duplicates are removed but near-duplicates remain; related species share orthologous elements, the transfer being measured.
- **Design selection:** the bundled recipe was fixed for its reported runs; optimality was not established. Later [recipe comparisons](design-evidence.md#do-recipe-or-table-changes-raise-distal-accuracy) test selected alternatives on one fold. Cross-validation species informed read-out choice; independent test species and species absent from pre-training also informed flank choice. Every group therefore contributed to some design decision.
- **Licences:** several checkpoints are non-commercial. Read their terms before using or sharing a detector; see the [encoder catalogue](encoders.md).

## References

These publications support the composition baseline, low-rank adaptation and external benchmark.

- Civale et al. What DNA Foundation Models Learn Beyond Sequence Composition. arXiv:2610.15711, 2026.
- Hu et al. LoRA: Low-Rank Adaptation of Large Language Models. arXiv:2106.09685, 2021.
- Ledneva et al. GENEB: Why Genomic Models Are Hard to Compare. ICML 2026. arXiv:2606.04525.

Model references are in [encoders.md](encoders.md).
