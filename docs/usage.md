# Usage

How do you run BRIDGE-LM for a particular task? Choose the recipe below for scanning DNA, combining scores with gene models, training a detector or measuring predictions. The [glossary](glossary.md) defines the terms; [methodology.md](methodology.md) explains what the commands compute.

## Find your task

Which command fits your task?

| Task | Command | Recipe |
| --- | --- | --- |
| Install and check model access | `bridge validate` | [Installation](#install-and-check-access) |
| List bundled detectors | `bridge detectors` | [Detector catalogue](reference-detectors.md#catalogue) |
| Scan a genome | `bridge scan` | [Scanning](#scan-a-genome) |
| Combine scores with gene models | `bridge combine` | [Start sites](#combine-detector-scores-with-gene-models) |
| Find enhancer candidates | `bridge scan` | [Enhancer candidates](#candidate-enhancers) |
| Build labelled inputs | `bridge make-dataset` | [Training inputs](#prepare-training-inputs) |
| Adapt a detector to known elements | `bridge train --start-from` | [Adaptation](#adapt-a-detector) |
| Train a probe on a frozen encoder | `bridge train` | [Probes](#train-a-probe) |
| Fine-tune an encoder | `bridge finetune` | [Fine-tuning](#fine-tune-a-detector) |
| Train dense detectors or regression tracks | `bridge train` | [Dense detectors](#train-a-dense-detector-or-regression-track) |
| Measure predictions | `bridge evaluate`, `bridge crossval`, `bridge evaluate-calls` | [Measurement](#measure-a-detector) |
| Read output files | `bridge info` | [Files](#output-files) |
| Plan compute | GPU requirements | [Compute](#compute-requirements) |
| Serve a detector over HTTP | `bridge serve` | [HTTP](#http-api) |
| Call BRIDGE-LM from Python | Python API | [Python](#python-api) |

Everything runs through `bridge`; `python -m bridge` is equivalent. Commands print JSON on standard output, except `bridge encoders`, `bridge detectors` and `bridge combiners`, which print tables. Use `-v` for progress on standard error and `bridge COMMAND --help` for all options.

## Install and check access

How do you install BRIDGE-LM and check model access? Install the extras needed for your task, then validate the encoder on your machine. Python 3.9 or later is required.

```bash
pip install "bridge-lm @ git+https://github.com/chazhyseni/BRIDGE-LM"              # k-mer encoders only
pip install "bridge-lm[models] @ git+https://github.com/chazhyseni/BRIDGE-LM"      # + PyTorch encoders
pip install "bridge-lm[models,api] @ git+https://github.com/chazhyseni/BRIDGE-LM"  # + HTTP server
```

The core install needs NumPy, SciPy, scikit-learn and pyfaidx. See [encoder requirements](encoders.md#requirements) for additional dependencies. Weights download from the Hugging Face Hub on first use. For a gated checkpoint, request access on its Hub page and log in with `hf auth login` or provide `HF_TOKEN`.

```bash
bridge validate kmer kmer-bins                       # the installation
bridge validate generator-v2-1.2b --device cuda      # an encoder you intend to use
```

Use `bridge encoders` to list encoder modes, licences and requirements.

## Scan a genome

Which detector should scan your genome? Start from the [species-specific evidence](../README.md#how-accurate-it-is), then choose a threshold on the genome being scanned. Measurements of refitted detectors or tile rankings do not establish the accuracy of the bundled file's merged scan calls.

```bash
bridge detectors                                     # the bundled detectors, and what each is for
bridge info --model promoter-generator-ft            # metadata and stored split metrics, not unseen-species guarantees

bridge scan --model promoter-generator-ft --fasta genome.fa --out calls/promoters \
    --call-fraction 0.01 --bedgraph
```

A bundled detector name works wherever a detector directory is accepted. See [output files](#output-files) for the BED calls and score tracks.

### Choose thresholds

Which threshold should a scan use? `--call-fraction` uses the scanned genome's score distribution instead of transferring a stored validation threshold. The bundled fine-tuned detectors used rat for threshold selection; other detectors can have different validation data ([threshold calculation](methodology.md#from-scores-to-thresholds)).

These options set classification thresholds, either from the scanned genome, from validation data, or by hand.

| Option | Threshold source |
| --- | --- |
| `--call-fraction Q` | Random sample of scanned windows, or bins for dense detectors |
| `--prevalence P` | Stored validation curve at positive share `P` |
| `--threshold LABEL=P` | Manual threshold for one class |

`--call-fraction Q` sets each class threshold at a quantile of sampled window or bin scores. Ties can make more than `Q` pass, and mutually exclusive positive classes compete with one another for each window or bin. `Q` is not a share of bases and is not a measured precision target. The 0.01 in the example is a starting choice, not an optimum established for every mammalian genome. Merging and length filters change the final coverage, reported as `called_fraction`.

Use `--prevalence P` only for a genome that scores like the validation species. The command prints the recall and precision expected from that validation curve. `--prevalence` and `--call-fraction` are mutually exclusive; combining them is an error. `--threshold LABEL=P` overrides either calibration method for the named class. Classes without an explicit threshold use the selected calibration method, or their stored thresholds when neither method is requested.

Every classification scan reports `called_fraction`, the share of sequence called for each class that has calls, and warns above 25% unless `--call-fraction` was given.

### Choose what to scan

Which sequence will be scored? The default is whole FASTA records; regions and masking restrict the input. A first-pass detector can screen windows before the main detector scores them.

The options below control the scanned sequence.

| Option | Effect |
| --- | --- |
| `--regions regions.bed` | Scan intervals of an indexed genome instead of whole records |
| `--max-masked-fraction F` | Skip windows, or dense bins, with a lower-case share above `F` |
| `--screen DETECTOR` | Use a cheap window detector as a first pass |

Masking applies to both scanning and threshold calibration. Calls can still touch repeats through windows below the masking limit. Masking excludes elements inside the skipped sequence; its detector-specific benefits and limits are in [the repeat-filtering evidence](design-evidence.md#how-should-scores-become-calls).

### Control how calls are built

How are scores turned into calls? Window spacing, support, merging and minimum length control the intervals returned. Annotation options describe calls without changing the detector.

These options control call construction and optional annotations or tracks.

| Option | Effect |
| --- | --- |
| `--stride` | Step between windows in bp, at most the window length; by default a quarter of it |
| `--min-support` | Window detectors only: share of windows covering a bin that must pass, default 0.5 |
| `--min-length` | Shortest call retained, in bp |
| `--merge-gap` | Largest gap in bp across which calls of one class are joined |
| `--motifs motifs.meme` | Annotate calls with motifs |
| `--genes annotation.gtf` | Annotate calls with gene information |
| `--bedgraph` | Write per-bin probability tracks |

A smaller stride scores more overlapping windows. It changes call boundaries, but improved boundary accuracy is not guaranteed. See [scanning and element calling](methodology.md#scanning-and-element-calling) for the mechanism.

## Combine detector scores with gene models

How do you add gene information to start-site scores? Use `bridge combine` with detector scores and gene models or a curated annotation. Supply the whole assembly, not a chromosome or region, because genome-wide ranks affect the scores.

```bash
bridge combiners                                     # the bundled combiners, and what each needs

# gene models predicted from the assembly itself, for example by Helixer
bridge combine --fasta genome.fa --genes helixer.gff3 --out calls/tss

# or an existing annotation of the same assembly
bridge combine --fasta genome.fa --annotation annotation.gff3 --out calls/tss
```

Which gene-file mode should you use? The rows distinguish the inputs and the bundled combiner selected for each mode.

| Input | Combiner | Features read |
| --- | --- | --- |
| `--genes GFF3_OR_GTF` | `tss-genes` | Exons, coding sequence and 5′ UTR from one transcript per gene |
| `--annotation GFF3_OR_GTF` | `tss-annotation` | The 5′ end of every transcript, from transcript rows or from exon, CDS and UTR rows that carry a transcript identifier |

Use `--genes` for predicted gene models and `--annotation` for a curated annotation. See [the combiner mechanism](methodology.md#gene-models-and-the-combiner) for how detector scores and gene features are joined.

- **Match sequence names.** FASTA and gene files must use the same names. The run stops if none match and warns if only some match. Rows without a strand are ignored.
- **Check gene-model provenance.** `--genes` accepts the supported GFF3 and GTF structures from Helixer, AUGUSTUS, BRAKER, NCBI and Ensembl. The bundled combiner was trained on Helixer output from padded test blocks. An AUGUSTUS comparison also used padded blocks, not full-assembly prediction ([checks.md §3](checks.md#3-gene-models-from-another-predictor)). Accuracy with the other listed sources is not measured.
- **Check the selected transcript and gene features.** See [gene-model parsing and combiner features](methodology.md#gene-models-and-the-combiner).
- **Compare with the detector alone.** In the test-lattice evaluations, predicted gene models did not give a resolved mean average-precision gain across cattle, sea anemone and *Candida*, and reduced average precision in cattle. Their mean gain was resolved across the annelid, tunicate and alga. An annotation gave a larger mean gain in both groups. The eight cross-validation species used detectors refitted without the species and its fold partner, and combiners refitted without the scored species. The other six used all-species fits. Ranks were computed over each test lattice, not a full assembly. These results do not measure merged calls from `bridge combine` on a whole genome ([results.md §3](results.md#3-gene-models-and-annotations)).

Only complete 500 bp tiles with at most 10% N are scored. An absent tile was not scored; absence is not a negative prediction.

`--call-fraction Q`, default 0.01, calls tiles at or above the score reached by the top share `Q` of tiles. Ties can make the called share exceed `Q`. Choose `Q` with the genome's start-site coverage in mind ([results.md §1](results.md#1-what-was-tested)). See [combiner output files](#combiner-files) for the output specification.

## Candidate enhancers

How do you find enhancer candidates rather than established enhancer activity? Use `enhancer-generator-ft` away from gene starts; its score predicts a chromatin-assay label ([what is predicted](reference-detectors.md#what-is-predicted)).

```bash
bridge scan --model enhancer-generator-ft --fasta genome.fa --out calls/enhancer --call-fraction 0.02
bridge scan --model promoter-generator-ft --fasta genome.fa --out calls/promoter --call-fraction 0.01
bedtools window -v -w 1000 -a calls/enhancer.bed -b calls/promoter.bed > calls/distal_enhancer.bed
```

The bundled fine-tuned enhancer detector was trained on tiles more than 1 kb from available reference and annotated starts. The last command removes calls within 1 kb of promoter calls; it does not reproduce the evaluation's exclusion around all reference and annotated starts. With an annotation, also remove calls near annotated start sites. Accuracy of this exact call-filtering recipe is not measured. Reporter-assay measurements used species-excluded refits, not every bundled detector ([results.md §7](results.md#7-enhancer-activity)).

The bundled `enhancer-generator-borzoi` is not recommended: in cattle, the one mammal where both bundled files were scored, its average precision for distal enhancer candidates is 0.166 against 0.218 for `enhancer-generator-ft` ([check 6](checks.md#6-the-bundled-files-through-the-scan-path)). The rat and cattle tile results used frozen layer-13, last-token GENERator plus Borzoi embeddings and standardised AdamW heads fitted without the scored species. Those Borzoi embeddings used padded blocks with block-relative cores; the bundled file uses final-layer mean pooling, a logistic head and whole-chromosome context. The two constructions are different ([results.md §5](results.md#5-enhancer-candidates), [context geometry](methodology.md#representations)).

Another experiment ranked accessible-chromatin and promoter reference windows with refitted probes; it did not measure enhancer scanning followed by the proximity filter above. Running `open_chromatin-generator-borzoi` and `promoter-generator-borzoi` and subtracting their BED calls is also not that experiment: the bundled read-outs, fitted heads, window placement, thresholds and interval calling differ. The measured comparison and its scope are in [design evidence](design-evidence.md#do-enhancer-candidate-scores-distinguish-accessible-chromatin).

## Prepare training inputs

Which inputs does training need? Window and combined encoders use labelled tables; dense encoders use a genome with intervals or signal tracks.

```bash
bridge make-dataset --genome genome.fa \
    --elements enhancer=enhancers.bed --elements promoter=promoters.bed \
    --window 500 --val-chroms chr8,chr9 --test-chroms chr1,chr2 --out windows.csv.gz
```

For table-based training, the rows distinguish required columns and labels; every mode uses the table-split options below.

| Mode | Required table columns | Labels and background | Additional input |
| --- | --- | --- | --- |
| Window probe | `sequence`, `label` | Classes and background | None |
| Adaptation | `sequence`, `label` | Known elements and background | Starting detector |
| Fine-tuning | `sequence`, `label` | One class or multilabel, with background | None |
| Combined probe | `sequence`, `label`, `name` | Classes and background | Genome; names as `CHROM:START-END` |
| Window regression | `sequence`, targets | Numeric targets; no class-based background | None |

For genome-based training, the rows distinguish labels and background; both modes split by chromosome and require no table.

| Mode | Required inputs | Labels and background |
| --- | --- | --- |
| Dense classification | Genome and BED via `--elements` | Background sampled from genome |
| Dense regression | Genome and track via `--signal` | Numeric targets; no class-based background |

`make-dataset` writes `sequence,label,group,split,name`; `group` is the chromosome, prefixed by the species when `--species` is given. Tables made elsewhere may also include `species`. Numeric labels `0` and `1` mean background and `--positive`. Separate files can be supplied through `--train`, `--val` and `--test`.

- **Splits:** `split` values are `train`, `val` and `test`. Use chromosome splits or a `split` column for adaptation, as for other training. Whole-species splits use a `species` column with `--val-species` and `--test-species`. The test split reports performance on examples not used for training.
- **Coordinates:** combined encoders require `name` as `CHROM:START-END` and `--genome`, because a window must be embedded where it lies. Chromosome names must match the FASTA. Starts count from 0 and ends are excluded.
- **Overlapping classes:** `--multilabel` gives a window every class whose element covers its centre, written `enhancer|promoter`. A label can list classes separated by `|`; `?class` marks an unknown class.
- **Numeric targets:** `--signal NAME=FILE` adds the mean bigWig or bedGraph signal over each window. Choose `--transform log1p`, `asinh` or `none`; bigWig needs `pip install pyBigWig`. `bridge train --targets NAME[,NAME2]` fits a regression detector on numeric columns.
- **Species:** `--species NAME` adds a `species` column. Repeated `--data` accepts tables from several genomes. Include labelled relatives of the target species ([design-evidence.md](design-evidence.md#do-related-training-species-help)).

Choose background windows to match the purpose of the experiment. These `make-dataset` options differ in sampling and G+C matching.

| Option | Background |
| --- | --- |
| `--negatives genomic` | Real windows away from elements, G+C-matched in 5%-wide bins where available; unmatched quotas are omitted; default |
| `--negatives uniform` | Real windows drawn uniformly away from elements on the same chromosomes |
| `--negatives shuffle` | Dinucleotide-shuffled positives; a control only |

Use `genomic` when the comparison should control G+C content as far as the available background permits; the command reports matching shortfalls. Use `uniform` for a baseline intended to scan genomic background. The bundled fine-tuned detectors use uniformly sampled eligible genome tiles from `scripts/lattice/train_tiles.py`, not element-centred `make-dataset` tables. Do not treat shuffled-background performance as genome-scanning accuracy.

## Adapt a detector

How do known elements adapt an existing detector? `--start-from` fits or recalibrates only its probe on target-genome elements and background windows, leaving the encoder and adapter unchanged. It can select an unchanged ranking, a shifted probe or a fresh probe; improvement is not guaranteed ([adaptation mechanism](methodology.md#adapting-a-detector)).

```bash
bridge make-dataset --genome genome.fa --elements promoter=known_promoters.bed --window 1500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
bridge scan --model models/promoter-adapted --fasta genome.fa --out calls/promoters --call-fraction 0.01
```

The 1500 bp inputs are required here: `promoter-generator-ft` reads a central 500 bp window and 500 bp on each side. A 500 bp training input leaves no central window and is rejected. For another starting detector, match its stored flank and window geometry. `--ratio 3` requests three background windows per positive window; deduplication and sampling shortfalls can reduce the final count. Keep the splits described in [training inputs](#prepare-training-inputs). The command warns below 30 positive training-plus-validation windows. The [few-label measurements](design-evidence.md#can-a-few-target-species-labels-help) adapted frozen reference-table probes, not the bundled fine-tuned detector or its 1500 bp inputs; a consistent gain for this recipe is not measured.

## Train a probe

Which probe should you train first? Start with `kmer`, which runs without a GPU, then compare a learned encoder on the same labelled table. A learned encoder still computes embeddings when frozen and can be slow on a CPU.

```bash
bridge train --encoder kmer              --data windows.csv.gz --out models/kmer
bridge train --encoder generator-v2-1.2b --data windows.csv.gz --out models/generator --cache .embeddings \
    --encoder-option layer=13 --encoder-option pooling=last
```

The summary reports validation and test metrics per class. Unless `--no-baseline` is given, learned encoders also record the comparison with a k-mer probe in `metrics.baseline`. Encoder options use `--encoder-option KEY=VALUE`; unknown options are rejected ([encoder options](encoders.md#options)).

For whole-species splits, supply a table with a `species` column.

```bash
bridge train --encoder kmer --data promoters.tsv --val-species mouse --test-species zebrafish \
    --prevalence 0.01 --out models/promoter
```

`--prevalence` stores thresholds for the specified share of positive windows rather than the table's class balance.

For a combined encoder, supply the genome and coordinate-bearing table described in [training inputs](#prepare-training-inputs).

```bash
bridge train --encoder generator-v2-1.2b+borzoi --data windows.csv.gz --genome genome.fa --out models/combined
```

## Fine-tune a detector

How do you fine-tune a detector with 500 bp flanks? Build 1500 bp training windows, then set `flank=500` so the central 500 bp is scored with 500 bp of context on each side.

```bash
bridge make-dataset --genome genome.fa --elements promoter=known_promoters.bed \
    --window 1500 --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 \
    --out promoters1500.csv.gz
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --encoder-option flank=500 --data promoters1500.csv.gz --prevalence 0.01 \
    --out models/promoter-ft --device cuda
bridge scan --model models/promoter-ft --fasta genome.fa --out calls/promoters --call-fraction 0.01
```

`--encoder-option flank=N` reads `N` bp on each side of every scanned window. The training table must contain the scored window plus both flanks. The bundled `*-generator-ft` detectors use `flank=500` ([flank evidence](design-evidence.md#why-fine-tune-and-with-how-much-context-and-data)).

Use a GPU that holds the model for fine-tuning. The implementation requires a padding-capable token language-model encoder with supported attention projections and no existing adapter; accepting an architecture is not evidence of its accuracy. Fine-tuning accepts the same tables and split options as `bridge train`. It supports one positive class or `--multilabel`. Defaults are `--epochs` 3, `--batch-size` 32, `--rank` 16 and `--learning-rate` 2e-4; the three bundled `*-generator-ft` detectors use these settings with `--epochs 2`, layer 13, last-token pooling and 500 bp flanks. They use `generator-v2-1.2b`; the example above retains the default three epochs and does not reproduce their training data. See [fine-tuning](methodology.md#fine-tuning-the-encoder) for the mechanism.

The adapter and output-layer training state are saved before evaluation. If evaluation is interrupted, repeating the same command with the same inputs and retained `finetune_state.npz` resumes evaluation without repeating training. After completion, keep the detector directory together, including `adapter.npz`.

## Train a dense detector or regression track

How do you train a dense detector? Supply a genome and BED intervals directly, not a window table. The encoder stays frozen while a probe learns from bin embeddings.

```bash
bridge train --encoder borzoi --genome genome.fa \
    --elements enhancer=enhancers.bed --elements promoter=promoters.bed \
    --train-chroms chr3,chr4,chr5,chr6,chr7 --val-chroms chr8 --test-chroms chr1 \
    --max-train-chunks 400 --max-eval-chunks 100 --pool-bp 500 --out models/borzoi
bridge scan --model models/borzoi --fasta chr1.fa --out calls/chr1_borzoi
```

A classification bin is positive if the merged intervals of a class cover at least half of it, and background if no class touches it. Partly covered bins and N-rich bins are excluded. Per training chunk, the background quota is ten times the positive-bin count by default, with a minimum quota of 16; fewer bins are kept if fewer are available. Validation and test randomly retain each usable bin with probability `min(1, 2048 / bins_per_chunk)` within the selected chunks. They preserve class balance in expectation, not by retaining every bin. `--multilabel` allows overlapping classes.

`--max-*-chunks` bounds the randomly chosen chunks embedded per split. `--pool-bp 500` pools neighbouring bin embeddings across 16 × 32 bp = 512 bp for Borzoi, except at scored-core edges, where the averaging span is clipped. Scores remain assigned to each original bin; this does not change the bin labels or turn the detector into a 500 bp window detector. See [dense encoders](methodology.md#representations) for the geometry.

For a regression track, replace `--elements` with `--signal NAME=FILE`. The input can be bigWig or bedGraph.

```bash
bridge train --encoder borzoi --genome genome.fa --signal atac=atac.bw --transform log1p \
    --train-chroms chr3,chr4,chr5 --val-chroms chr8 --test-chroms chr1 --out models/atac
bridge scan --model models/atac --fasta chr1.fa --out tracks/chr1      # writes tracks/chr1.atac.bedgraph
```

Regression writes tracks, not element calls, in the transformed training units. `kmer-bins` is the composition-only dense encoder and runs without a GPU.

## Measure a detector

Which evaluation matches your question? Window-table metrics measure ranking; scan metrics measure called intervals.

### Measure unseen windows

How do you measure ranking on unseen windows? `bridge train` and `bridge finetune` report test-split metrics. Use `bridge evaluate --model DETECTOR --data other.tsv` for another labelled table; a `species` column produces per-species results. Combined encoders need genomic positions and do not support `bridge evaluate`; use `bridge evaluate-calls` instead ([combined encoders](encoders.md#combined-encoders)).

### Measure transfer to unseen species

How do you measure transfer to species without training labels? Use `bridge crossval` to train and test a probe on each held-out species. The command measures the frozen encoder named on the command line, not a detector trained earlier.

```bash
bridge crossval --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data promoters.tsv --by species --prevalence 0.01 --cache .embeddings --jobs 8 --json loso.json
```

Each species is held out once. The remaining species fit the probe, with one used to tune regularisation and thresholds. The summary reports the mean, minimum and maximum across held-out species and the difference from a k-mer probe in the same folds. `--by group` instead holds out values of `group`, such as clades.

For a fine-tuned detector, run once per held-out species `S`, using another species `V` for threshold selection.

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data promoters.tsv --val-species V --test-species S --prevalence 0.01 --no-baseline --out folds/S
```

### Measure called intervals

How do you measure called intervals? Scan a test-split chromosome or a held-out species, then restrict the reference to the scanned sequence. A reference element outside the scanned sequence counts as missed. By default, `bridge evaluate-calls` matches intervals sharing at least half the shorter interval's length; `--min-overlap` changes that fraction.

```bash
bridge evaluate-calls --pred calls/chr1.bed --truth reference.chr1.bed --label promoter \
    --also refseq_tss=refseq_tss.bed --also repeats=repeats.bed
```

`--label promoter` filters both `--pred` and `--truth` by the BED interval name. If reference intervals have gene names instead, select the desired reference intervals first and omit `--label`.

The command reports element precision and recall, base-pair precision and recall, and the Jaccard index. Boundary error is the median distance in bp between reference endpoints and the endpoints of the call with the largest overlap. With `--also`, a call matching no reference element is counted under the first other annotation it matches in `calls_outside_reference`. A call at an annotated start site absent from the reference differs from a call in a repeat. See [measure definitions](methodology.md#evaluation-measures).

## Output files

Which files hold predictions? Classification scans write intervals; regression scans write tracks. Combiner output is a directory, while scan output uses a file prefix.

### Scan files

What does a scan write? `bridge scan --out PREFIX` writes the files below.

- `PREFIX.bed` is six-column BED, `chrom, start, end, label, score×1000, .`, with 0-based, half-open coordinates.
- `PREFIX.narrowPeak` contains the same calls in ENCODE narrowPeak format. It adds peak probability and summit offset from the start. For the UCSC browser, add `track type=narrowPeak` as the first line.
- `PREFIX.tsv` has columns `chrom, start, end, label, score, mean_score, summit, length, nearest_gene, tss_distance, motifs`. `score` is the highest finite bin score and `mean_score` the mean of finite bin scores within the call. `summit` is the midpoint of the leftmost highest-scoring bin or contiguous plateau, not necessarily an experimentally mapped base. With `--genes`, `tss_distance` is the distance in bp to the nearest annotated gene start, zero inside the call, negative upstream and positive downstream along the gene's strand; `--gene-feature` changes the feature type read. With `--motifs`, `motifs` lists motif counts in the call.
- `PREFIX.json` contains calls, thresholds and how thresholds were set, including `called_fraction` per class. Scan statistics include bases, windows or chunks scored, elements and, when soft-mask filtering is set, the soft-masked share of the sequence. The file also records the encoder specification.
- `PREFIX.<label>.bedgraph`, requested with `--bedgraph`, gives per-bin probability.

Multilabel detectors call each class independently, so classes can overlap. Regression detectors call no elements and write `PREFIX.<target>.bedgraph` for each target in the transformed training units.

### Combiner files

What does a combiner write? `bridge combine --out DIR` writes scores for every scored tile and merged calls. An absent tile was not scored, not predicted negative.

- `DIR/TARGET.bedgraph` contains each tile's score.
- `DIR/TARGET.bed` has `chrom, start, end, target, highest score, strand` for called tiles, with neighbours merged. The score is the interval's highest score on a scale from 0 to 1000. Strand is the strand of the gene start inside the interval, or `.` when there is none or starts on both strands.
- `DIR/tiles.tsv.gz` contains every scored tile with combined scores, detector probabilities, sequence descriptors and gene-model columns.
- `DIR/combine.json` records tile count, threshold and call count per target.

For start sites, these target files are `tss.bedgraph` and `tss.bed`.

### Detector files

Which files must stay together? Keep each detector directory intact so scans can rebuild its encoder. The directory contains `probe.npz`, `probe.json` and, after fine-tuning, `adapter.npz`.

`probe.json` records the pinned encoder revision, options and adapter SHA-256. It also records classes, thresholds, window or bin geometry, example counts, metrics, fine-tuning or adaptation records and library versions. Window detectors record split hashes and the count of groups shared across splits. Dense detectors record split chromosomes and hashes of the genome sequence dictionary and element sets.

## Compute requirements

The bundled start-site combiners run three fine-tuned detectors. Stored A100 jobs processed 90,000 non-overlapping 500 bp tiles in roughly 600 seconds per detector, about 40 seconds per megabase for the three jobs' scoring sections together. These sections include sequence extraction and a full-precision check on 3,000 tiles, but exclude model loading, gene prediction, combiner feature preparation, rank calculation, tree prediction and final output writing. This is not a timing of the `bridge combine` command or of the default overlapping-window `bridge scan`; whole-command runtime is not measured by those jobs.

## HTTP API

How do you serve scan requests? Use `bridge serve` to hold one detector in memory. The server runs one scan at a time and performs no authentication.

```bash
bridge serve --model models/generator --screen models/kmer --port 8000    # --model also takes a bundled name
```

The endpoints below provide health, detector metadata and predictions.

| Endpoint | Returns |
| --- | --- |
| `GET /health` | Liveness and version |
| `GET /v1/model` | Encoder, classes, thresholds, stored metrics and request size limit |
| `POST /v1/scan` | Scan statistics and called elements, or regression `tracks` |

Submit `POST /v1/scan` with body `{"sequence": "...", "name": "...", "stride": ..., "thresholds": {...}, "min_support": ..., "min_length": ..., "merge_gap": ...}`. The server rejects sequences above `--max-bases`, default 2 Mb. It binds to `127.0.0.1`; put it behind a gateway before exposing it.

## Python API

How do you return calls from Python? Load a detector and pass a sequence with `ScanConfig` to scan. This scan/call example prints only returned elements with their genomic coordinates, labels and scores, not scores for every input window.

```python
from bridge import Detector, ScanConfig, scan_sequence
from bridge.sequence import normalize

detector = Detector.load("promoter-generator-ft", device="cuda")
result = scan_sequence(detector, normalize(sequence), "chr1", config=ScanConfig(stride=100))
for element in result.elements:
    print(element.chrom, element.start, element.end, element.label, element.score)
```

`bridge.combine.run(fasta, out, ["tss-genes"], genes="helixer.gff3")` is the Python form of `bridge combine`. For encoder use outside the detector workflow, call `bridge.encoders.build_encoder(name)`. Its `embed(sequences)` method for window encoders or `embed_chunks(chunks)` method for dense encoders returns NumPy arrays.
