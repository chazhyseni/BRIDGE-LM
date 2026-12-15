# How BRIDGE-LM works

What does BRIDGE-LM compute? It learns scores for labelled DNA windows, applies them across an assembly, and converts supported scores into genomic calls. [Design evidence](design-evidence.md) explains the choices, and the [evaluation protocol](protocol.md) defines the accuracy tests.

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

**Objective.** Predict where transcription start sites, accessible chromatin and enhancer candidates lie in a genome for which only the assembled sequence exists.

**Approach.** Learn scores in species where experiments have mapped each element, then apply the detector to windows of a new genome. The table distinguishes the bundled recipe from the experiments that motivated it. A result on frozen probes or another training table does not measure the bundled detector.

| Question | Choice | Why |
| --- | --- | --- |
| What reads the sequence? | The bundled fine-tuned detectors use GENERator-v2 1.2B at layer 13 with last-token pooling | Frozen probes on centred 500 bp windows raised promoter AP from 0.32 to 0.46 with this read-out. That is not a comparison between fine-tuned read-outs; the three-species pilot addresses that narrower question ([evidence](design-evidence.md#which-layer-and-pooling)) |
| Frozen model or fine-tuned? | Fine-tuned, one detector per element | The genome-tile start-site comparison favours fine-tuning, but also changes training tables, training species, validation splits and context relative to the frozen probe ([results.md §2](results.md#2-transcription-start-sites)) |
| How much sequence per window? | The 500 bp window with 500 bp on either side | The flank comparison uses the same sampled central tiles before sequence de-duplication and raises start-site AP in all fourteen scored species. The 2 kb comparison also changes training from 2 to 3 epochs ([evidence](design-evidence.md#how-much-flanking-sequence)) |
| What is it trained on? | Whole-genome tiles under the evaluation label rules, with uniformly sampled negatives and the feature-specific species panel | The centred-window comparison also changes example counts and species. It is not an isolated test of window placement ([results.md §2](results.md#2-transcription-start-sites)) |
| How is gene knowledge used? | A combiner joins detector scores with positions among predicted genes or an existing annotation | The eight cross-validation species use non-nested cross-fitting; independent species use the bundled files. These are separate evidence populations ([combiner fitting](#gene-models-and-the-combiner)) |
| When is a track model added? | Frozen joined probes were tested, including GENERator-v2 with Borzoi | The genome-tile joined probe uses layer-13 last-token GENERator. Bundled `*-generator-borzoi` detectors instead use final-layer mean pooling and a different fitting recipe; the probe comparison is not their measured accuracy ([evidence](design-evidence.md#what-does-assay-pre-training-contribute)) |
| How do scores become calls without labels? | `--call-fraction` sets a threshold from the scanned genome's score distribution | The threshold-transfer experiment used centred-window detectors, not the bundled tile-trained fine-tuned detectors ([evidence](design-evidence.md#which-threshold-transfers)) |
| How is accuracy measured? | Genome-tile ranking in fourteen species, under the exclusions stated in the protocol | Tile ranking is not merged-call accuracy. The eight cross-validation species use refitted detectors; the other six use bundled files ([protocol](protocol.md#training-and-selection)) |

## Scope, inputs and outputs

What are the inputs and outputs? A detector scores DNA windows for a labelled class of regulatory element. A scan applies the detector across a genome and turns scores into called regions. A combiner joins detector scores with sequence descriptors and gene positions to score transcription start sites.

The sequence input is an assembled genome. Training also needs labels from species with experiments; the combiner additionally accepts predicted gene models or an existing annotation. Gene models can be predicted from the assembly without functional data.

An encoder converts DNA into a vector of numbers, also called an embedding. A detector contains the encoder settings, any fitted encoder weight updates, a linear output model and thresholds. A window is the stretch the detector scores. A tile is a non-overlapping 500 bp window used in training, evaluation or the combiner.

![A detector is learned from labelled tiles of species with experiments, then applied to the windows of a new genome, where the threshold is taken from the genome itself](figures/detector.svg)

One sequence gets one score across cell types and conditions. BRIDGE-LM does not discover element classes without labels, model variants or predict expression. Transfer evaluation withholds the test species' labels from detector fitting; target-species adaptation instead uses some target labels, as described under [adapting a detector](#adapting-a-detector).

## Training data

What data fit a detector? A table supplies sequences and labels. The training split fits weights, the validation split selects probe penalties and thresholds, and the test split measures the fitted detector. Fine-tuning uses validation checkpoint selection only when requested with `--select-best`; the bundled detectors do not use it.

The input table requires `sequence` and `label` columns. An optional `group` identifies related examples that should stay in the same split, and `species` identifies their source species. An optional `split` assigns rows to training, validation or test data. `bridge make-dataset` builds the table from a genome and BED files.

### Positives and background

Which windows supply positives and background? User-built datasets contain fixed-length windows centred on labelled elements and background windows from the same genome. The bundled fine-tuned detectors instead use windows that tile chromosomes, as described below.

- **Positives:** windows centred on each element's midpoint (`--window`, 500 bp in the reported centred-window experiments).
- **Background:** real genomic sequence drawn uniformly, at least one window away from every element.
- **G+C matching:** the default of `make-dataset` draws background with the positives' G+C distribution. The bundled detectors use unmatched background, as a scan encounters.
- **Duplicates:** a sequence and its reverse complement count as one sequence. Sequences are de-duplicated across the table; a sequence with two labels is removed.

`--negatives shuffle` remains available as a control, and its output is flagged. The comparison of genomic background with G+C-matched background is in [probe-results.md](probe-results.md#how-much-is-base-composition).

### Splits

How are examples separated? Splits can separate chromosomes, groups or whole species. A random split is made only with a warning, and the detector records whether a group occurs in more than one split.

Chromosome splits use `--val-chroms` and `--test-chroms`; whole-species splits use `--val-species` and `--test-species`. Whole-species splits test transfer rather than recovery of neighbouring windows ([design-evidence.md](design-evidence.md#how-to-read-this-file)). Chromosome splits do not remove all homology, as the limitations explain.

### Training windows of the bundled detectors

Which windows train the bundled fine-tuned detectors? They use non-overlapping 500 bp windows across whole chromosomes. Each window is positive, negative or excluded under the tile label rules in [protocol.md](protocol.md#targets-and-label-rules).

Up to 3,000 positive tiles and up to 9,000 uniformly drawn negative tiles are used per species ([details](reference-detectors.md#training-data)). Tiles overlapping the padded evaluation blocks are excluded from sampling, except for the whole-genome budding-yeast evaluation, whose training tiles are not spatially disjoint. The 10% N filter applies to the central 500 bp tile before flank extension, not to the extended sequence. Each tile is then read with up to 500 bp of genome on either side (`flank=500`), clipped at chromosome ends. [Results.md §2](results.md#2-transcription-start-sites) reports the flank comparison.

The species and label sources are in the [detector catalogue](reference-detectors.md#training-data).

## Representations

How does sequence become a model input? Encoders turn sequence into numerical features for the linear output model. Window encoders produce one vector per window, dense encoders produce vectors along a longer sequence, and combined encoders concatenate both.

### Window, dense and combined encoders

How do the encoder modes differ? A window encoder reads each window separately. The k-mer encoder counts 6-letter words. A DNA language model reads tokens, which are bases or short words, and computes a vector for each token.

A dense encoder reads a long sequence and returns features for a shorter central region, the **core**. The core is divided into **bins**, adjacent intervals of 32 or 128 bp. The surrounding sequence supplies context but has no output bins. Enformer, Borzoi and AlphaGenome read 131–524 kb at once. Their **trunk** is the model body before the assay-specific outputs. One run of the trunk returns one vector per core bin. `bridge train --pool-bp` averages neighbouring bins before fitting the linear model, and the detector stores the pooling width.

A combined encoder (`WINDOW+DENSE`, e.g. `generator-v2-1.2b+borzoi`) concatenates the window encoder's vector with the mean of the dense encoder's bins over the window. Configuration is described in [encoders.md](encoders.md#choosing-a-mode-and-an-encoder).

### Read-out layer and pooling

How are token vectors reduced to one window vector? The read-out selects a language-model layer, then pooling takes the token vectors' mean or selects the last token. Each layer transforms the preceding layer's token vectors.

GENERator is causal, so each token sees only preceding tokens. Nucleotide Transformer v2 is bidirectional, so every token sees the whole window. The read-out comparison is in [design-evidence.md](design-evidence.md#which-layer-and-pooling).

For GENERator models, `layer=N` computes only the first N layers, and `pooling=mean|last` selects the reduction. Encoder defaults use the final layer and mean pooling. The bundled fine-tuned detectors use `layer=13` and `pooling=last`.

### Strands, ambiguous bases and pinned weights

How are strand and model identity handled? Language-model encoders average a window's vector with its reverse complement's vector by default. Sequence normalisation and pinned weights determine the bases and released model used.

- **Strands:** `--no-rc-average` disables that averaging and halves the cost. K-mer encoders count each word and its reverse complement as the same canonical k-mer. Caduceus-PS is reverse-complement equivariant: reversing and complementing the input transforms its positional features in the corresponding way. Dense trunks read the supplied strand unless `--rc-average`.
- **Ambiguous bases:** input is normalised to `ACGTN`; other characters cause an error. Scans filter the scored window or bin at 10% `N`. Bundled training tables filter the central tile before adding flanks, so this does not guarantee at most 10% `N` in the extended input.
- **Weights:** checkpoints loaded through Transformers or safetensors are pinned to a Hub revision. Evo 2 and AlphaGenome use packages that take no revision ([encoders.md](encoders.md#requirements)).


## Fitting a detector

How can a detector be fitted? It can fit a probe on a frozen encoder, fine-tune a language model, or adapt an existing detector to target-species labels. All three routes use the training table described above.

### A probe on a frozen encoder

What changes when fitting a probe? `bridge train` fits a regularised linear model without changing the encoder. Classification uses logistic regression; quantitative targets use ridge regression.

Features are standardised with the training mean and standard deviation. Classification fits an L2-regularised logistic regression for each strength `C` in `{0.01, 0.1, 1, 10}`. Validation log loss selects `C`, without class re-weighting. The validation split also supplies thresholds.

With `--multilabel`, each class gets an independent logistic regression. An example with unknown status for a class is omitted only for that class. Quantitative targets get one ridge regression each, with penalty selected from `{1, 10, ..., 1e5}` by validation error; regression has no thresholds.

A probe changes only the linear output model, not the encoder's representation. The comparison with fine-tuning is in [design-evidence.md](design-evidence.md#why-fine-tune-and-with-how-much-context-and-data).

### Fine-tuning the encoder

What does fine-tuning learn? `bridge finetune` learns small updates to the language model together with a linear output layer. The released weights stay fixed during fitting. Each update is represented by two small matrices, `A` and `B`, whose product is added to an attention projection `W`: `W + BA` (low-rank adaptation, LoRA; Hu et al., 2021).

The adapters modify the query, key, value and output projections that compute attention between tokens. With rank 16 and 13 layers of GENERator-v2 1.2B, the adapters and output layer contain 2.7 million fitted numbers, or 0.2% of the model's size. Each training window is shown on a random strand if the encoder averages strands.

Training uses AdamW, with a warm-up followed by learning-rate decay and gradient clipping. Bundled fine-tuned detectors ran for 2 epochs and retain the final state, without validation checkpoint selection. Rat supplies validation data for thresholds, not weight fitting; one chromosome group from another training species supplies the required internal test split. That internal test is not a species-transfer test. Configurable defaults and bundled settings are in [usage.md](usage.md#fine-tune-a-detector).

The fitted matrices are stored in half precision as `adapter.npz` in the detector directory, occupying about 5 MB for 13 layers of GENERator-v2 1.2B. The output layer becomes the detector's linear output model. Threshold selection and test metrics follow `bridge train`; the k-mer comparison is optional. Loading merges the scaled adapter update into each base weight once, without per-token adapter computation. The detector records the adapter's SHA-256 and refuses a different file.

The comparison with frozen probes is in [design-evidence.md](design-evidence.md#why-fine-tune-and-with-how-much-context-and-data), and genome-tile accuracy is in [results.md](results.md#summary).

Fine-tuning requires several thousand labelled windows and a GPU that holds the model. The adapters must be able to reach the language model's attention projections. The bundled fine-tuned detectors use `generator-v2-*`; a Nucleotide Transformer fine-tuning pilot is reported in [design-evidence.md](design-evidence.md#fine-tuning-or-a-frozen-probe). `nt-v2-*` and `gena-lm-large-t2t` were checked to run. `dnabert2`, HyenaDNA, Caduceus and Evo 2 are refused with an error. Dense and combined encoders take a probe. Resource guidance is in [usage.md](usage.md#compute-requirements).

### Adapting a detector

What changes during target-species adaptation? `bridge train --start-from` adjusts an existing detector using labelled target-species windows. Only the linear output model changes; the encoder and any adapter remain fixed.

The starting candidate recalibrates the output weights' scale and intercept without changing the ranking. Further candidates penalise the squared distance of the output-weight vector from those recalibrated weights. Increasing the `strength` parameter allows a larger departure. Fresh probes fitted only to the target windows are also candidates. Cross-validated log loss selects among them using up to five folds. Candidates within one standard error of the best paired loss favour the least departure. With fewer than about 30 positive examples, adaptation is unreliable and the command warns.

The target-label experiment is in [design-evidence.md](design-evidence.md#can-a-few-target-species-labels-help).

## From scores to thresholds

How does a score become a call? A classification detector returns a probability per window, and a scan compares it with a threshold for each class. Thresholds can come from validation data or from the score distribution of the target genome.

### Validation thresholds and prevalence

What are the stored thresholds for? `call` selects windows for calls by maximising validation F1, the harmonic mean of precision and recall. `screen` keeps a broader set for screening: it is the highest threshold that recovers 95% of validation positives. Precision is the share of called windows labelled positive. Recall is the share of positive windows called.

How does assumed prevalence change the threshold? Prevalence π is the share of windows carrying the feature. The detector stores a validation curve from which `--prevalence π` derives the threshold of highest expected F1 at an assumed prevalence. The evidence for prevalence adjustment is in [design-evidence.md](design-evidence.md#how-should-scores-become-calls).

### Calibration on the target genome

How is a threshold calibrated without target labels? `--call-fraction q` sets each class's threshold to the 1 − q quantile of scores from a uniform sample of the sequence about to be scanned. For window detectors, the sample contains up to 20,000 non-overlapping windows. For dense detectors, it contains bins from up to 64 chunks. A combined encoder, which reads each window in its genomic surroundings, is sampled on the windows of up to 64 chunks.

`q` is the sampled share of windows or bins allowed to pass, not the share of bases ultimately called. Window support and merging determine the latter. The call fraction cannot establish how common the feature really is. Threshold-selection guidance and evidence are in [design-evidence.md](design-evidence.md#how-should-scores-become-calls). Every scan reports the fraction of sequence called. Without `--call-fraction`, a scan that calls more than 25% warns that stored thresholds probably do not fit the genome.

### Repeat filtering

How does repeat filtering affect scoring? `--max-masked-fraction` skips windows with too many lower-case bases in a soft-masked FASTA. Filtering applies both to the scan and to its calibration sample. The measured effects on calls and reference elements are in [design-evidence.md](design-evidence.md#how-should-scores-become-calls).

## Scanning and element calling

How are scored regions merged into elements? A scan places windows or dense cores along the sequence, scores them, and merges supported bins into elements. Reported boundaries describe those bins, not the full context read by the encoder.

### Window length, flanks and stride

Which sequence is scored and which supplies context? A window detector steps through the genome every `stride` bp, using the scored window length recorded during training. The default step is a quarter of that window length.

For a detector with `flank=500`, each scored 500 bp window is read with 500 bp on either side. Its training-table sequences must contain the scored window plus both flanks. The scan stride applies to scored windows, not their context. Flanks do not extend the output coordinates.

For each stride-sized bin, the scan averages the probabilities of windows that cover the bin. It separately computes support, the fraction of those windows whose probability reaches the class's `call` threshold. A bin is called when support reaches `min_support`, whose default is 0.5. The mean probability is reported, but support determines the call.

### Dense bins and merged elements

How do dense bins become merged elements? Dense chunks are tiled so their cores partition the sequence, and consecutive called bins are merged into runs. A dense bin is called when its most probable class reaches that class's threshold.

Consecutive called bins form a run. Runs separated by at most `merge_gap` are merged; the default gap is one bin. Elements shorter than `min_length` are dropped. Each element reports its highest and mean bin score and its summit. Boundaries are multiples of the bin size.

### Screening and other target types

Can a cheaper model limit expensive scoring? A cheaper window detector, typically k-mer, can screen the genome before the main detector embeds windows near the screen's positives. Screening can lose calls at the screen's miss rate, but cannot create calls.

Multilabel detectors apply calling rules independently per class. Regression detectors return a track rather than calls.

## Gene models and the combiner

What does the combiner score? `bridge combine` scores each genomic tile for transcription start sites using detector probabilities, sequence descriptors and gene positions. Predicted gene models come from `--genes`, a GFF3 or GTF file; a curated annotation comes from `--annotation`.

![For each tile the combiner receives three detector scores, three sequence descriptors and nine gene-model columns, each as value and as rank within the genome, and returns a start-site score](figures/combiner.svg)

The sequence inputs are probabilities from the three bundled fine-tuned detectors, G+C content, CpG observed/expected and the share of soft-masked bases.

Which tile coordinate defines a distance? Unsigned start distances use the nearest base of the tile interval and are zero when the start lies inside it. The signed feature instead uses the tile midpoint, calculated as the integer part of `(start + end) / 2`, and chooses the gene start nearest that midpoint. It is negative upstream and positive downstream along the gene's strand. Thus moving toward larger genomic coordinates is downstream for a plus-strand gene and upstream for a minus-strand gene.

The table gives the nine gene-position features computed from predicted gene models for each tile; distances are in bp and overlaps are fractions of tile bases.

| Feature | Value |
| --- | --- |
| Gene start | Unsigned distance from the tile to the nearest gene 5′ end |
| Signed start | Midpoint minus nearest gene 5′ coordinate on the plus strand; the reverse subtraction on the minus strand |
| Coding start | Unsigned distance to the leftmost base of a plus-strand coding segment or the rightmost base of a minus-strand coding segment |
| Gene overlap | Tile fraction inside the union of gene bodies |
| Coding overlap | Tile fraction inside the union of coding segments |
| UTR overlap | Tile fraction inside the union of 5′ untranslated regions |
| Intron overlap | Tile fraction inside gene bodies with exon records, excluding exonic bases |
| Outside distance | Zero when a gene overlaps the tile; otherwise distance to the nearest gene boundary, using the half-open right boundary |
| Nearby starts | Number of gene left boundaries within 50 kb of the tile midpoint, irrespective of strand |

A curated annotation instead supplies one gene-position feature, the unsigned distance from the tile interval to the nearest annotated transcript start. Every input column also enters as its rank within the genome. Ranks are computed from the target genome without target labels.

The combiner averages three seeded gradient-boosted classifiers, each configured for at most 200 boosting iterations and 15 leaves per tree. Its training rows come from the eight [cross-validation species](glossary.md#leave-one-out-species). Each row receives detector scores from a fold excluding its species and its fold partner. Combiner cross-validation removes the scored species' rows from tree fitting, but does not refit every upstream detector without that species: detectors scoring other training species can have used its labels. This is non-nested cross-fitting, not an end-to-end target-label exclusion. Independent test species and species absent from pre-training supply no labels at either stage and use the bundled combiners. Trees are stored as arrays and evaluated with NumPy.

The bundled combiners are `tss-genes` and `tss-annotation`; no sequence-only combiner is provided. The comparisons supporting that selection are in [results.md §3](results.md#3-gene-models-and-annotations).

For each target, the output contains a bedGraph track of tile scores, a BED file of the highest-scoring share of tiles selected by `--call-fraction` with neighbours merged, and a table of every tile and its columns.

## The composition baseline

Why compute a composition baseline? It tests whether an encoder adds information beyond short-word frequencies. By default, package training compares a learned encoder with probes fitted to 6-mer frequencies alone and to frequencies concatenated with embeddings, using the same examples. `--no-baseline` disables this comparison and was used for the bundled fine-tuned detectors.

When enabled, the baseline stores test-split AUROC and average precision (AP). The literal output field is `auprc` (displayed as AUPRC), but contains AP rather than trapezoidal area. It also stores `encoder − k-mer` AP and `(k-mer + encoder) − k-mer` AP with paired bootstrap 95% intervals. An interval including zero does not establish a gain. The bundled fine-tuned detectors do not contain these baseline measurements. Separate frozen-probe comparisons are in [design-evidence.md](design-evidence.md#what-is-worth-combining).

## Evaluation measures

What do evaluation commands measure? They report either window ranking or agreement between called elements and a reference. The benchmark procedure, species and labels are in [protocol.md](protocol.md), including [how benchmark tile scoring differs from package scans](protocol.md#tile-scores-are-not-scan-calls). Genome-tile results in [results.md](results.md) are not measurements of merged scan calls.

The table describes command outputs on user-supplied test data, not one benchmark setting; `auprc` is AP at the prevalence of the test data, and AP at a stated prevalence π is a separate output.

| Measure | Commands | Meaning |
| --- | --- | --- |
| AUROC | `train`, `evaluate`, `crossval` | Probability a random positive outranks a random negative |
| Average precision (AP) | `train`, `evaluate`, `crossval` | Precision averaged as positives are recovered |
| Top-π precision | `crossval`, `train` | Positive share of the highest-scoring fraction π of windows |
| Top-π recall | `crossval`, `train` | Positive windows recovered in that fraction π |
| Precision interval | `crossval`, `train` | Jeffreys interval for top-π precision |
| `top_false_positives` | `crossval`, `train` | Background windows among the top-π calls |
| Element precision | `evaluate-calls` | Share of called elements matching any reference element under the overlap rule below |
| Element recall | `evaluate-calls` | Share of reference elements matched by any call under that rule |
| bp Jaccard | `evaluate-calls` | Shared bases divided by the union of called and reference bases |
| Boundary error | `evaluate-calls` | Separate median absolute start and end errors in bp, using the best-overlapping call for each matched reference element |
| `calls_outside_reference` | `evaluate-calls --also NAME=BED` | Calls assessed against additional reference sets |

Window metrics do not describe the merged elements produced by a scan. AP at prevalence π reweights test examples so that a fraction π is positive; its random level is π. Top-π measures use the ranking rule underlying `--call-fraction`. The Jeffreys interval expresses uncertainty in top-π precision from the finite number of labelled test windows.

A call and a reference element match when their overlap covers at least `min_overlap` of the shorter interval; the default is 0.5. Precision measures agreement with an incomplete reference, not confirmed biological activity. Additional references distinguish calls supported elsewhere from calls that remain unconfirmed.

`bridge crossval` withholds each species in turn, fits on the others except one validation species, and reports fold metrics and their mean, minimum and maximum. That command's single-species folds differ from the paired exclusions used for the genome-tile fine-tuned detectors; see [training and selection](protocol.md#training-and-selection).

## Descriptive annotation

Can descriptive annotation change a prediction? No: descriptive annotations attached after scoring never influence scores or boundaries. This differs from a curated annotation supplied as an input to the combiner. Descriptive outputs can attach motif matches and distance to the nearest annotated start site. Motifs use JASPAR/MEME matrices with log-odds against a uniform background. Matching tests both strands at a per-position p-value threshold, without correction for multiple testing.

## What is verified

What do software checks establish? They test pipeline behaviour, not biological accuracy. Tests include synthetic genomes with planted elements. `bridge validate ENCODER` checks output shape, finite values, determinism, strand invariance and tolerance of `N`.

## Limitations

Where do the accuracy claims apply? Results must distinguish a bundled file scored directly, a refitted detector with test species excluded, and a different construction. [Results.md](results.md) reports these settings; the frozen layer-13 probes are not the bundled final-layer-mean probes. Other detectors require their own test metrics.

- **Labels:** catalogues depend on assay, threshold and cell type, and remain incomplete. A detector learns that label definition.
- **Training relatives:** the related-species experiment used frozen probes, not fine-tuned detectors; its scope is stated in [design-evidence.md](design-evidence.md#do-related-training-species-help).
- **Enhancer candidates:** training labels come from chromatin assays, not reporter activity; the activity test is in [results.md §7](results.md#7-enhancer-activity).
- **Pre-training:** exclusion from detector fitting does not remove prior exposure by the encoder or gene predictor; [protocol.md](protocol.md#species-and-prior-exposure) records those exposures.
- **Homology:** chromosome splits do not separate paralogues or repeat families. Exact duplicates are removed, but near-duplicates remain. Related species share orthologous elements, the transfer being measured.
- **Design selection:** the bundled fine-tuning recipe was fixed for its reported runs, not established as optimal. Later [recipe comparisons](design-evidence.md#do-recipe-or-table-changes-raise-distal-accuracy) test selected alternatives on one fold. The cross-validation species informed the read-out; the independent test species and species absent from pre-training also informed the flank choice. None of these groups is untouched by every design decision.
- **Licences:** several checkpoints are non-commercial. Read the terms before using or sharing a detector built on them ([encoders.md](encoders.md)).

## References

Which publications support these methods? The references below cover the composition baseline, low-rank adaptation and the external benchmark.

- Civale et al. What DNA Foundation Models Learn Beyond Sequence Composition. arXiv:2610.15711 (2026).
- Hu et al. LoRA: Low-Rank Adaptation of Large Language Models. arXiv:2106.09685 (2021).
- Ledneva et al. GENEB: Why Genomic Models Are Hard to Compare. ICML 2026. arXiv:2606.04525.

Model references are in [encoders.md](encoders.md).
