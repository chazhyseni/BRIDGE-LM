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

**Approach.** Learn what each element looks like in species where experiments have mapped it, then score every 500 bp window of the new genome with that model. Each row below is one design question, the choice made, and the measurement that decided it. The alternatives that were measured and not adopted are in [design-evidence.md](design-evidence.md).

| Question | Choice | Why |
| --- | --- | --- |
| What reads the sequence? | The DNA language model GENERator-v2 (1.2 billion parameters), read at layer 13 with last-token pooling | The layer-13 read-out raised promoter AP from 0.32 to 0.46 and halves scan cost ([evidence](design-evidence.md#which-layer-and-pooling)). Among 40 encoders and combinations tested as frozen probes, larger models gave no general advantage: GENERator-v2 3B gained at most 0.03 AUROC over 1.2B ([evidence](design-evidence.md#do-larger-or-alternative-encoders-help)) |
| Frozen model or fine-tuned? | Fine-tuned, one detector per element | The fine-tuned detector is above a probe on the frozen model in every test species for start sites ([results.md §2](results.md#2-transcription-start-sites)) |
| How much sequence per window? | The 500 bp window with 500 bp on either side | The flanks raise start-site AP by 0.08 to 0.27 in all fourteen test species; 2 kb flanks, measured for distal elements only and with one more training epoch, added 0.015 to 0.098 AP at three times the scoring time ([evidence](design-evidence.md#how-much-flanking-sequence)) |
| What is it trained on? | Tiles drawn from whole genomes under the label rules of the evaluation, with negatives sampled uniformly from the genome, from every species with data | A model fine-tuned on windows centred on elements was 0.12 to 0.22 AP lower across the three elements, a comparison that also changes the number of examples and species ([results.md §2](results.md#2-transcription-start-sites)) |
| How is gene knowledge used? | A combiner joins the detector scores with the position of each window among gene models | With an existing annotation it adds 0.06 to 0.15 AP on average; with predicted genes about 0.01 in species the gene predictor had seen ([results.md §3](results.md#3-gene-models-and-annotations)) |
| When is a track model added? | Probes that join GENERator-v2 with Borzoi, for mammals | In rat, AP for distal accessible chromatin is 0.38 against 0.28; in the leave-one-out species outside mammals the fine-tuned detector leads ([results.md §4](results.md#4-accessible-chromatin-away-from-genes)) |
| How do scores become calls without labels? | The threshold is set from the score distribution of the scanned genome (`--call-fraction`) | Thresholds stored from training species do not transfer: in fly they called 36–49% of a region ([evidence](design-evidence.md#which-threshold-transfers)) |
| How is accuracy measured? | Every tile of held-out genomes ranked at the genome's own share of positives, in fourteen species that the detectors were not trained on | A scan scores every window, and positives are rare. Ranking measures on sampled windows hide this: promoter detectors with a mean AUROC of 0.93 had an AP of 0.40 at 1% positives ([evidence](design-evidence.md#which-threshold-transfers)). The procedure is in [protocol.md](protocol.md) |

## Scope, inputs and outputs

What are the inputs and outputs? A detector scores DNA windows for a labelled class of regulatory element. A scan applies the detector across a genome and turns scores into called regions. A combiner joins detector scores with sequence descriptors and gene positions to score transcription start sites.

The sequence input is an assembled genome. Training also needs labels from species with experiments; the combiner additionally accepts predicted gene models or an existing annotation. Gene models can be predicted from the assembly without functional data.

An encoder converts DNA into a vector of numbers, also called an embedding. A detector contains the encoder settings, any fitted encoder weight updates, a linear output model and thresholds. A window is the stretch the detector scores. A tile is a non-overlapping 500 bp window used in training, evaluation or the combiner.

![A detector is learned from labelled tiles of species with experiments, then applied to the windows of a new genome, where the threshold is taken from the genome itself](figures/detector.svg)

One sequence gets one score across cell types and conditions. BRIDGE-LM does not discover element classes without labels, model variants or predict expression. Transfer evaluation withholds the test species' labels from detector fitting; target-species adaptation instead uses some target labels, as described under [adapting a detector](#adapting-a-detector).

## Training data

What data fit a detector? A table supplies sequences and labels. The training split fits weights, the validation split selects settings and thresholds, and the test split measures the detector after those choices are fixed.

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

Up to 3,000 positive tiles and up to 9,000 uniformly drawn negative tiles are used per species ([details](reference-detectors.md#training-data)). Each window is read with 500 bp of genome on either side (`flank=500`). [Results.md §2](results.md#2-transcription-start-sites) reports the flank comparison.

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
- **Ambiguous bases:** input is normalised to `ACGTN`; other characters cause an error. Windows and bins with more than 10% `N` are skipped in scans and when building training data.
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

Training uses AdamW, with a warm-up followed by learning-rate decay and gradient clipping. Configurable defaults and the bundled training settings are in [usage.md](usage.md#fine-tune-a-detector).

The fitted matrices are stored in half precision as `adapter.npz` in the detector directory, occupying 5 MB for 13 layers of GENERator-v2 1.2B. The output layer becomes the detector's linear output model. Threshold selection, test metrics and the k-mer baseline follow `bridge train`. Loading adds `BA` to `W` once, so a scan runs at the released encoder's speed. The detector records the adapter's SHA-256 and refuses a different file.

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

The combiner averages three seeded ensembles of gradient-boosted trees. Each ensemble has 200 trees with at most 15 leaves. Training uses tiles of the eight leave-one-out species in [protocol.md](protocol.md#species-and-prior-exposure). Each training tile receives scores from a detector fitted without that tile's species. The trees are stored as arrays and evaluated with NumPy.

The bundled combiners are `tss-genes` and `tss-annotation`; no sequence-only combiner is provided. The comparisons supporting that selection are in [results.md §3](results.md#3-gene-models-and-annotations).

For each target, the output contains a bedGraph track of tile scores, a BED file of the highest-scoring share of tiles selected by `--call-fraction` with neighbours merged, and a table of every tile and its columns.

## The composition baseline

Why compute a composition baseline? It tests whether an encoder adds information beyond short-word frequencies. Every detector using a learned encoder is compared with probes fitted to 6-mer frequencies alone and to 6-mer frequencies concatenated with embeddings. All probes use the same examples.

For each class, the detector stores test-split AUROC and average precision (AP) for the k-mer probe. The literal output field is named `auprc` (displayed as AUPRC), but it contains the AP calculation, not a separate trapezoidal area measure. The detector also stores `encoder − k-mer` AP and `(k-mer + encoder) − k-mer` AP, each with a paired bootstrap 95% interval. If the `encoder − k-mer` interval includes zero, the test data do not establish that the encoder adds information beyond 6-mer composition. The baseline comparisons are in [design-evidence.md](design-evidence.md#what-is-worth-combining).

## Evaluation measures

What do evaluation commands measure? They report either window ranking or agreement between called elements and a reference. The benchmark procedure, species and labels are specified in [protocol.md](protocol.md); bundled-detector results are in [results.md](results.md).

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

`bridge crossval` withholds each species in turn, fits on the others except one validation species, and reports each fold plus the mean, minimum and maximum. Fine-tuned evaluation uses one `bridge finetune` run per test species.

## Descriptive annotation

Can descriptive annotation change a prediction? No: descriptive annotations attached after scoring never influence scores or boundaries. This differs from a curated annotation supplied as an input to the combiner. Descriptive outputs can attach motif matches and distance to the nearest annotated start site. Motifs use JASPAR/MEME matrices with log-odds against a uniform background. Matching tests both strands at a per-position p-value threshold, without correction for multiple testing.

## What is verified

What do software checks establish? They test pipeline behaviour, not biological accuracy. `pytest` runs every workflow on synthetic genomes with planted elements. `bridge validate ENCODER` checks output shape, finite values, determinism, strand invariance and tolerance of `N`.

## Limitations

Where do the accuracy claims apply? They apply to the bundled detectors and bundled combiners on the species and labels in [results.md](results.md). Other detectors require test metrics on the user's data.

- **Labels:** catalogues depend on assay, threshold and cell type, and remain incomplete. A detector learns that label definition.
- **Training relatives:** transfer depends on the available training species; the measurements are in [design-evidence.md](design-evidence.md#do-related-training-species-help).
- **Enhancer candidates:** training labels come from chromatin assays, not reporter activity; the activity test is in [results.md §7](results.md#7-enhancer-activity).
- **Pre-training:** exclusion from detector fitting does not remove prior exposure by the encoder or gene predictor; [protocol.md](protocol.md#species-and-prior-exposure) records those exposures.
- **Homology:** chromosome splits do not separate paralogues or repeat families. Exact duplicates are removed, but near-duplicates remain. Related species share orthologous elements, the transfer being measured.
- **Design selection:** fine-tuning settings were fixed rather than searched. Those settings and the read-out were chosen using the leave-one-out species, so those species are not independent of design choices ([design-evidence.md](design-evidence.md#how-to-read-this-file)).
- **Licences:** several checkpoints are non-commercial. Read the terms before using or sharing a detector built on them ([encoders.md](encoders.md)).

## References

Which publications support these methods? The references below cover the composition baseline, low-rank adaptation and the external benchmark.

- Civale et al. What DNA Foundation Models Learn Beyond Sequence Composition. arXiv:2610.15711 (2026).
- Hu et al. LoRA: Low-Rank Adaptation of Large Language Models. arXiv:2106.09685 (2021).
- Ledneva et al. GENEB: Why Genomic Models Are Hard to Compare. ICML 2026. arXiv:2606.04525.

Model references are in [encoders.md](encoders.md).
