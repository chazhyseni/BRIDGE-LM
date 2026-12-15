# Usage

This page explains how to run BRIDGE-LM, choose a cutoff and interpret the files it writes.

**What was scored**

- **Commands:** `bridge scan` scores windows or dense bins and builds intervals; `bridge combine` scores start-site tiles using detector scores and gene information.
- **Species:** the commands accept your assembly; the [named-species accuracy measurements](../README.md#how-accurate-it-is) cover the stated detector constructions and test settings, not measured precision for an arbitrary new genome.
- **Labels:** start-site, accessible-chromatin and enhancer-candidate scores predict their training references. Regression predicts the supplied numeric targets. Merged-call accuracy for the example recipes is not measured by the tile-ranking tests.

Use the [glossary](glossary.md) for definitions and [methodology](methodology.md) for how scores become calls.

## Find your task

Choose a recipe by the task you need to complete.

| Task | Command, file or interface | Recipe |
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
| Read predicted intervals and scores | `PREFIX.tsv` or `PREFIX.bed` | [Files](#output-files) |
| Inspect detector settings and stored metrics | `bridge info --model NAME` | [Scanning](#scan-a-genome) |
| Plan compute | Compute guidance | [Compute](#compute-requirements) |
| Serve a detector over HTTP | `bridge serve` | [HTTP](#http-api) |
| Call BRIDGE-LM from Python | Python API | [Python](#python-api) |

Everything runs through `bridge`; `python -m bridge` is equivalent. Commands print JSON on standard output, except `bridge encoders`, `bridge detectors` and `bridge combiners`, which print tables. Use `-v` for progress on standard error and `bridge COMMAND --help` for all options.

## Install and check access

Install the extras needed for your task, then validate access to the encoder. Python 3.9 or later is required.

```bash
pip install "bridge-lm @ git+https://github.com/chazhyseni/BRIDGE-LM"              # k-mer encoders only
pip install "bridge-lm[models] @ git+https://github.com/chazhyseni/BRIDGE-LM"      # + PyTorch encoders
pip install "bridge-lm[models,api] @ git+https://github.com/chazhyseni/BRIDGE-LM"  # + HTTP server
```

The core install needs NumPy, SciPy, scikit-learn and pyfaidx. Weights download from the Hugging Face Hub on first model use. The fine-tuned scan recipes use [GENERator-v2-1.2b](https://huggingface.co/GenerTeam/GENERator-v2-eukaryote-1.2b-base/blob/main/README.md); see [encoder requirements](encoders.md#requirements) for dependencies and access. A gated checkpoint requires approval on its Hub page, followed by `hf auth login` or the `HF_TOKEN` credential. `cuda` selects an NVIDIA GPU. The first validation below checks the core installation; the second checks model access and execution on that device.

```bash
bridge validate kmer kmer-bins                       # the installation
bridge validate generator-v2-1.2b --device cuda      # an encoder you intend to use
```

Use `bridge encoders` to list encoder modes, licences and requirements.

## Scan a genome

Start with the [detector choice and named-species results](../README.md#which-detector-for-which-genome), then choose a cutoff on the genome being scanned.

```bash
bridge detectors                                     # the bundled detectors, and what each is for
bridge info --model promoter-generator-ft            # metadata and stored split metrics, not unseen-species guarantees

bridge scan --model promoter-generator-ft --fasta genome.fa --out calls/promoters \
    --call-fraction 0.01 --bedgraph
```

A bundled detector name works wherever a detector directory is accepted. See [output files](#output-files) for the BED calls and score tracks.

### Choose thresholds

Use `--call-fraction` for a cutoff based on the scanned genome's scores. The bundled fine-tuned detectors selected stored thresholds in rat; other detectors can use different validation data ([threshold calculation](methodology.md#from-scores-to-thresholds)).

The three options control different quantities; choose the one that matches the information you have.

| Use when | Option | Meaning of the argument and threshold source |
| --- | --- | --- |
| Set an exploratory passing share from this genome | `--call-fraction Q` | `Q` is a fraction of sampled windows, or dense bins, used to choose a score quantile |
| Assume a positive-window share and use the validation curve | `--prevalence P` | `P` is the assumed fraction labelled positive; thresholds come from the stored validation curve |
| Supply a class's score cutoff directly | `--threshold LABEL=S` | `S` is a model-score threshold for that class, not prevalence or precision |

For the bundled single-element detectors, `--call-fraction Q` chooses the score at which roughly the highest-scoring share `Q` passes. Tied scores can increase that share. With mutually exclusive positive classes, each window or bin can take only one class, so the classes also compete for it.

The example 0.01 is an exploratory cutoff, not an established optimum for your species. It specifies neither precision nor a share of bases. If the positive-window share is unknown, compare candidate sets at several stated fractions and retain the chosen cutoff with the results; this comparison alone cannot establish biological accuracy. Merging and length filters change base coverage, reported as `called_fraction`.

Use `--prevalence P` only for a genome that scores like the validation species. The command prints recall and precision expected from that validation curve. `--prevalence` and `--call-fraction` are mutually exclusive; combining them is an error. `--threshold LABEL=S` overrides either method for the named class. Other classes use the selected calibration method, or stored thresholds when neither method is requested.

Always inspect `called_fraction`, the share of scanned sequence covered by final calls for each class with calls. Scans warn above 25% unless `--call-fraction` was given; absence of a warning does not validate the coverage.

### Choose what to scan

Scan whole FASTA records by default, or restrict them with regions and masking. A first-pass detector can screen windows before the main detector scores them.

The options below control the scanned sequence.

| Option | Effect |
| --- | --- |
| `--regions regions.bed` | Scan BED intervals whose sequence names match the FASTA; starts are 0-based and ends are excluded |
| `--max-masked-fraction F` | Skip windows, or dense bins, with a lower-case share above `F` |
| `--screen DETECTOR` | Apply a cheap window detector first; anything it rejects is unavailable to the main detector |

Region scanning uses an indexed FASTA. BRIDGE-LM creates the `.fai` index if missing, so the FASTA location must permit index creation. A screening detector can discard real elements before the main model sees them; assess that loss when choosing it.

Masking applies to both scanning and threshold calibration. Calls can still touch repeats through windows below the masking limit. Masking excludes elements inside the skipped sequence; its detector-specific benefits and limits are in [the repeat-filtering evidence](design-evidence.md#how-should-scores-become-calls).

### Control how calls are built

Window spacing, support, merging and minimum length control the returned intervals. Annotation options describe calls without changing the detector.

For window detectors, an output bin is one stride wide; overlapping windows vote on whether that bin is called.

| Option | Effect |
| --- | --- |
| `--stride` | Step between windows in bp, at most the window length; by default a quarter of it |
| `--min-support` | Window detectors only: fraction of covering windows that must reach their class score threshold to call a bin; default 0.5, meaning at least half |
| `--min-length` | Shortest call retained, in bp |
| `--merge-gap` | Largest gap in bp across which calls of one class are joined |
| `--motifs motifs.meme` | Annotate calls with motifs |
| `--genes annotation.gtf` | Annotate calls with gene information |
| `--bedgraph` | Write per-bin model probability scores for ranking, not measured confidence in a new species |

A smaller stride scores more overlapping windows and changes call boundaries; improved boundary accuracy is not guaranteed. Bin scores average the probabilities of covering windows, while `--min-support` controls the passing-window vote. See [scanning and element calling](methodology.md#scanning-and-element-calling).

## Combine detector scores with gene models

Start with the sequence detector alone; gene information is optional. To add it, use predicted gene models or a curated annotation with `bridge combine`. Supply the whole assembly, because genome-wide ranks affect the scores. Without reference start-site labels, comparing output sets cannot establish which is more accurate.

```bash
bridge combiners                                     # the bundled combiners, and what each needs

# gene models predicted from the assembly itself, for example by Helixer
bridge combine --fasta genome.fa --genes helixer.gff3 --out calls/tss

# or an existing annotation of the same assembly
bridge combine --fasta genome.fa --annotation annotation.gff3 --out calls/tss
```

Choose the mode by how the file was produced, not whether its filename says “annotation”.

| Gene-file origin | Flag | Bundled combiner | Features read |
| --- | --- | --- | --- |
| Sequence-predicted gene models, for example Helixer output | `--genes GFF3_OR_GTF` | `tss-genes` | Exons, coding sequence and 5′ UTR from one selected transcript per gene |
| Curated annotation of this assembly | `--annotation GFF3_OR_GTF` | `tss-annotation` | The 5′ end of every transcript, from transcript rows or exon, CDS and UTR rows carrying a transcript identifier |

The predicted-gene mode selects the transcript with the longest coding sequence, using exon length to break ties. Other transcript starts from that gene therefore do not supply separate gene-model features. See [the combiner mechanism](methodology.md#gene-models-and-the-combiner).

- **Match sequence names.** FASTA and gene files must use the same names. The run stops if none match and warns if only some match. Rows without a strand are ignored.
- **Check gene-model provenance.** `--genes` accepts the supported GFF3 and GTF structures from Helixer, AUGUSTUS, BRAKER, NCBI and Ensembl. The bundled combiner was trained on Helixer output from padded test blocks. An AUGUSTUS comparison also used padded blocks, not full-assembly prediction ([checks.md §3](checks.md#3-gene-models-from-another-predictor)). Accuracy with the other listed sources is not measured.
- **Check the selected transcript and gene features.** See [gene-model parsing and combiner features](methodology.md#gene-models-and-the-combiner).
- **Interpret the ranking evidence by input type.** Predicted gene models gave no resolved mean AP gain across cattle, sea anemone and *Candida*, and reduced AP in cattle; their mean gain was resolved across marine annelid, tunicate and green alga. An annotation gave a larger mean gain in both groups. AP is a whole-ranking score; “resolved” means its difference's 95% interval excludes zero.

The eight cross-validation species used detectors refitted without the species and its fold partner, and combiners refitted without the scored species. The other six used all-species fits. Ranks were computed over each test lattice, not a full assembly ([results](results.md#3-gene-models-and-annotations)).

Scoring includes complete 500 bp tiles with at most 10% N, the unknown-base symbol. Missing tiles were not scored; they are not negative predictions.

`--call-fraction Q`, default 0.01, selects a cutoff reached by the top share `Q` of scored tiles before merging. Ties can increase the passing share; final base coverage and precision are separate quantities. Choose `Q` with start-site coverage in mind, or compare stated exploratory cutoffs when it is unknown ([test coverage](results.md#1-what-was-tested)). Open the [combiner output files](#combiner-files) to inspect the result.

## Candidate enhancers

Use `enhancer-generator-ft` to prioritise enhancer-like chromatin labels ([prediction target](reference-detectors.md#what-is-predicted)). This recipe keeps candidates away from predicted promoter calls; its accuracy is not measured and it does not reproduce the benchmark's distal labels.

```bash
bridge scan --model enhancer-generator-ft --fasta genome.fa --out calls/enhancer --call-fraction 0.02
bridge scan --model promoter-generator-ft --fasta genome.fa --out calls/promoter --call-fraction 0.01
bedtools window -v -w 1000 -a calls/enhancer.bed -b calls/promoter.bed > calls/enhancers_away_from_predicted_promoters.bed
```

The bundled fine-tuned enhancer detector trained on tiles more than 1 kb from available reference and annotated starts. The filter above instead measures distance from predicted promoter intervals, whose locations and boundaries can differ from those starts.

With a curated annotation, export strand-aware transcript 5′ ends as BED and also filter against them. These are transcript starts, not coding start codons. BRIDGE-LM's annotation parser supplies the same transcript-start interpretation used by the annotation combiner:

```bash
python - <<'PY' > calls/annotated_starts.bed
from bridge.genes import read_stranded_starts

for chrom, start, strand in read_stranded_starts("annotation.gff3"):
    print(chrom, start, start + 1, sep="\t")
PY
bedtools window -v -w 1000 -a calls/enhancers_away_from_predicted_promoters.bed \
    -b calls/annotated_starts.bed > calls/enhancers_away_from_predicted_and_annotated_starts.bed
```

Both filters produce candidates, not established enhancer activity or a reproduction of filtering against all experimental reference starts. Reporter-assay measurements used species-excluded refits, not every bundled detector ([activity results](results.md#7-enhancer-activity)).

The bundled Borzoi enhancer file scored lower than `enhancer-generator-ft` in cattle, the one mammal with both bundled files measured: distal-enhancer AP was 0.166 versus 0.218, with higher AP better ([check 6](checks.md#6-the-bundled-files-through-the-scan-path)).

<details>
<summary>Why the separate probe experiments do not validate this recipe</summary>

The rat and cattle tile results used frozen layer-13, last-token GENERator plus Borzoi embeddings and standardised AdamW output heads fitted without the scored species. Their Borzoi embeddings used padded blocks with block-relative cores. The bundled file instead uses final-layer mean pooling, a logistic output head and whole-chromosome context ([enhancer results](results.md#5-enhancer-candidates), [context geometry](methodology.md#representations)).

A separate experiment ranked accessible-chromatin and promoter reference windows with refitted probes. Enhancer scanning followed by the proximity filter above was not measured. Subtracting `open_chromatin-generator-borzoi` and `promoter-generator-borzoi` BED calls also changes the read-outs, fitted heads, window placement, thresholds and interval calling. See [the measured comparison](design-evidence.md#do-enhancer-candidate-scores-distinguish-accessible-chromatin).

</details>

## Prepare training inputs

Skip training if you only have genome sequence and want to use an existing detector. For training, window and combined encoders use labelled tables; dense encoders use a genome with intervals or signal tracks.

```bash
bridge make-dataset --genome genome.fa \
    --elements enhancer=enhancers.bed --elements promoter=promoters.bed \
    --window 500 --val-chroms chr8,chr9 --test-chroms chr1,chr2 --out windows.csv.gz
```

Table-based training uses the fields below; `sequence` and `label` are literal column names, while regression targets have user-chosen names.

| Training task | Required table columns | Labels or targets | Additional input |
| --- | --- | --- | --- |
| Window probe | `sequence`, `label` | Classes and background | Encoder choice |
| Adaptation | `sequence`, `label` | Known elements and background | `--start-from` detector |
| Fine-tuning | `sequence`, `label` | One class or multilabel, with background | Encoder choice |
| Combined probe | `sequence`, `label`, `name` | Classes and background | Genome and encoder choice; names as `CHROM:START-END` |
| Window regression | `sequence`, user-named numeric columns | Numeric targets; no class-based background | Encoder choice |

Dense training takes genome-based inputs and chromosome splits, with no table; its output units are encoder bins.

| Training task | FASTA input | Label or target input | Background |
| --- | --- | --- | --- |
| Dense classification | `--genome` | BED via `--elements` | Sampled from genome |
| Dense regression | `--genome` | Track via `--signal` | not applicable |

`make-dataset` writes `sequence,label,group,split,name`; `group` is the chromosome, prefixed by species when `--species` is given. Tables made elsewhere may also include `species`. For numeric binary labels, `0` means background and `1` means the positive class named by `--positive`. Separate files can be supplied through `--train`, `--val` and `--test`.

For example, `bridge train --encoder kmer --data windows.csv.gz --positive promoter --out models/promoter` names numeric label `1` as `promoter`; the default positive-class name is `element`.

- **Splits:** `split` values are `train`, `val` and `test`. Use chromosome splits or a `split` column for adaptation, as for other training. Whole-species splits use a `species` column with `--val-species` and `--test-species`. The test split reports performance on examples not used for training.
- **Coordinates:** combined encoders require `name` as `CHROM:START-END` and `--genome`, because a window must be embedded where it lies. Chromosome names must match the FASTA. Starts count from 0 and ends are excluded.
- **Overlapping classes:** `--multilabel` gives a window every class whose element covers its centre, written `enhancer|promoter`. A label can list classes separated by `|`; `?class` marks an unknown class.
- **Numeric targets:** `--signal NAME=FILE` adds the mean bigWig or bedGraph signal over each window. Choose `--transform log1p`, `asinh` or `none`; bigWig needs `pip install pyBigWig`. `bridge train --targets NAME[,NAME2]` fits a regression detector on numeric columns.
- **Species:** `--species NAME` adds a `species` column. Repeated `--data` accepts tables from several genomes. Include labelled relatives of the target species ([design-evidence.md](design-evidence.md#do-related-training-species-help)).

Choose background windows for the comparison you want; the default is not a recommendation for every task.

| Option | Background |
| --- | --- |
| `--negatives genomic` | Real windows away from elements, matched in 5-percentage-point G+C bins where available; requested matches without available background are omitted; default |
| `--negatives uniform` | Real windows drawn uniformly away from elements on the same chromosomes |
| `--negatives shuffle` | Dinucleotide-shuffled positives; a control only |

Use `genomic` to control G+C content as far as available background permits; the command reports matching shortfalls. Use `uniform` for a baseline facing genomic background. The bundled fine-tuned detectors use uniformly sampled eligible tiles from `scripts/lattice/train_tiles.py`, not element-centred `make-dataset` tables. Shuffled-background performance measures the control, not genome-scanning accuracy.

## Adapt a detector

Adaptation refits or recalibrates the detector's small scoring model, its probe, on target-genome elements and background. The encoder and adapter stay unchanged. Selection can retain the unchanged ranking, shift the probe or fit a fresh probe; evaluate on separate chromosomes because improvement is not guaranteed ([mechanism](methodology.md#adapting-a-detector)).

```bash
bridge make-dataset --genome genome.fa --elements promoter=known_promoters.bed --window 1500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
bridge scan --model models/promoter-adapted --fasta genome.fa --out calls/promoters --call-fraction 0.01
```

The 1500 bp inputs preserve a central 500 bp scoring window and 500 bp on each side. A 500 bp training input leaves no central window and is rejected. For another starting detector, match its stored flank and window geometry. `--ratio 3` requests three background windows per positive window; deduplication and sampling shortfalls can reduce the count.

Keep the [training splits](#prepare-training-inputs). The command warns below 30 positive training-plus-validation windows; this warning is not a demonstrated sufficiency threshold. The [few-label measurements](design-evidence.md#can-a-few-target-species-labels-help) adapted frozen reference-table probes rather than the bundled fine-tuned detector with 1500 bp inputs. A consistent gain for this exact recipe is not measured.

## Train a probe

Start with `kmer`, which runs without a GPU, then compare a learned encoder on the same labelled table. A frozen learned encoder still computes embeddings and can be slow on a CPU.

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

Build 1500 bp training windows and set `flank=500` to score the central 500 bp with 500 bp of context on each side.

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

This is a new-training example, not a reproduction of the bundled training data. It retains the default three epochs; the three bundled `*-generator-ft` detectors use two. Fine-tuning accepts the same tables and split options as `bridge train`, with one positive class or `--multilabel`. Use a GPU that holds the model; a required GPU-memory figure is not supplied here.

Defaults are `--epochs` 3, `--batch-size` 32, `--rank` 16 and `--learning-rate` 2e-4. Bundled detectors retain these settings except `--epochs 2`, with `generator-v2-1.2b`, layer 13, last-token pooling and 500 bp flanks.

**Encoder compatibility:** fine-tuning requires a padding-capable token language-model encoder with supported attention projections and no existing adapter. Architecture compatibility establishes that training can run, not its accuracy. See [fine-tuning](methodology.md#fine-tuning-the-encoder) for the mechanism.

The adapter and output-layer training state are saved before evaluation. If evaluation is interrupted, repeating the same command with the same inputs and retained `finetune_state.npz` resumes evaluation without repeating training. After completion, keep the detector directory together, including `adapter.npz`.

## Train a dense detector or regression track

Supply a genome and BED intervals directly for dense classification. The encoder stays frozen while a probe learns from bin embeddings.

```bash
bridge train --encoder borzoi --genome genome.fa \
    --elements enhancer=enhancers.bed --elements promoter=promoters.bed \
    --train-chroms chr3,chr4,chr5,chr6,chr7 --val-chroms chr8 --test-chroms chr1 \
    --max-train-chunks 400 --max-eval-chunks 100 --pool-bp 500 --out models/borzoi
bridge scan --model models/borzoi --fasta chr1.fa --out calls/chr1_borzoi
```

**Labels:** a classification bin is positive if merged intervals of a class cover at least half of it, and background if no class touches it. Partly covered and N-rich bins are excluded. `--multilabel` allows overlapping classes.

**Training sample:** each chunk's background quota defaults to ten times its positive-bin count, with a minimum of 16; fewer bins are kept if fewer are available. `--max-*-chunks` bounds the randomly chosen chunks embedded per split.

**Evaluation sample:** validation and test retain each usable bin with probability `min(1, 2048 / bins_per_chunk)` within selected chunks. This preserves class balance in expectation, not every bin.

**Output resolution:** Borzoi scores remain on its original 32 bp bins. `--pool-bp 500` averages neighbouring representations over 16 × 32 bp = 512 bp, clipped at scored-core edges. That context span changes neither the bin labels nor the detector into a 500 bp window detector ([dense geometry](methodology.md#representations)).

For a regression track, replace `--elements` with `--signal NAME=FILE`. The input can be bigWig or bedGraph.

```bash
bridge train --encoder borzoi --genome genome.fa --signal atac=atac.bw --transform log1p \
    --train-chroms chr3,chr4,chr5 --val-chroms chr8 --test-chroms chr1 --out models/atac
bridge scan --model models/atac --fasta chr1.fa --out tracks/chr1      # writes tracks/chr1.atac.bedgraph
```

Regression writes tracks, not element calls, in the transformed training units. `kmer-bins` is the composition-only dense encoder and runs without a GPU.

## Measure a detector

Use window-table metrics for ranking and scan metrics for called intervals.

### Measure unseen windows

`bridge train` and `bridge finetune` report test-split rankings. Use `bridge evaluate --model DETECTOR --data other.tsv` for another labelled table; a `species` column adds per-species results. Combined encoders require genomic positions and do not support `bridge evaluate`; use `bridge evaluate-calls` instead ([combined encoders](encoders.md#combined-encoders)).

### Measure transfer to unseen species

`bridge crossval` measures transfer to species with reference labels excluded from probe fitting. It requires labelled test data and cannot estimate accuracy for an unlabelled assembly. The command trains fresh probes on the named frozen encoder, not a detector trained earlier.

```bash
bridge crossval --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data promoters.tsv --by species --prevalence 0.01 --cache .embeddings --jobs 8 --json loso.json
```

Each species is held out once. The remaining species fit the probe, with one used to tune regularisation and thresholds. The summary reports the mean, minimum and maximum across held-out species and the difference from a k-mer probe in the same folds. `--by group` instead holds out values of `group`, such as clades.

For a fine-tuned detector, run once per held-out species `S`, using another species `V` for threshold selection. To test the geometry above, `promoters.tsv` must contain 1500 bp sequences from the species being split; preserve `flank=500` in every fold. This is an illustrative single-species-exclusion procedure with two epochs, not a reproduction of the paired-species benchmark.

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --encoder-option flank=500 --epochs 2 --data promoters.tsv --val-species V --test-species S \
    --prevalence 0.01 --no-baseline --out folds/S
```

### Measure called intervals

Scan a test-split chromosome or held-out species, then restrict the truth and every `--also` annotation to the scanned sequence. Reference elements outside it count as missed. By default, `bridge evaluate-calls` matches intervals sharing at least half the shorter interval's length; `--min-overlap` changes that fraction.

Use `--label promoter` only when both BED name columns contain the class name `promoter`. For gene-named references, select the intended reference elements first and omit that flag.

```bash
bridge evaluate-calls --pred calls/chr1.bed --truth reference.chr1.bed --label promoter \
    --also refseq_tss=refseq_tss.chr1.bed --also repeats=repeats.chr1.bed
```

For a selected reference whose BED names are gene identifiers, run:

```bash
bridge evaluate-calls --pred calls/chr1.bed --truth reference.chr1.bed
```

The command reports element precision and recall, base-pair precision and recall, and the Jaccard index. Boundary error is the median distance in bp between reference endpoints and the endpoints of the call with the largest overlap. With `--also`, a call matching no target reference is counted under the first other annotation it matches in `calls_outside_reference`. This distinguishes a call at an annotated start absent from the reference from one in a repeat; it does not validate either as the target element. See [measure definitions](methodology.md#evaluation-measures).

## Output files

Open a classification scan's TSV to inspect candidate intervals and scores, or its BED with the matching assembly in a genome browser. Regression writes tracks. Scans use a file prefix; combiners write a directory.

**Scores rank candidates.** A model probability, a BED score or a combiner score is not measured precision in your species and is not the README's top-ranked share. Regression values retain their transformed training units.

### Scan files

`bridge scan --out PREFIX` writes the following files; for the start-site scan example, replace `PREFIX` with `calls/promoters`.

- `PREFIX.bed` is six-column BED, `chrom, start, end, label, score×1000, .`, with 0-based, half-open coordinates.
- `PREFIX.narrowPeak` contains the same calls in ENCODE narrowPeak format. It adds peak probability and summit offset from the start. For the UCSC browser, add `track type=narrowPeak` as the first line.
- `PREFIX.tsv` lists the fields below. `score` and `mean_score` use unscaled model probabilities; neither establishes the chance that a new-species call is correct.
- `PREFIX.json` contains calls, thresholds and how thresholds were set, including `called_fraction` per class. Scan statistics include bases, windows or chunks scored, elements and, when soft-mask filtering is set, the soft-masked share of the sequence. The file also records the encoder specification.
- `PREFIX.<label>.bedgraph`, requested with `--bedgraph`, gives per-bin model probability scores.

The TSV separates interval coordinates, peak score, average score and optional annotations.

| Field | Meaning |
| --- | --- |
| `chrom`, `start`, `end` | Sequence and 0-based, end-exclusive interval coordinates |
| `label`, `length` | Predicted class and interval length in bp |
| `score` | Highest bin score with a numeric value inside the call; BED scales this value by 1000 |
| `mean_score` | Mean of bin scores with numeric values inside the call |
| `summit` | Midpoint of the leftmost highest-scoring bin or contiguous plateau; a score peak, not an experimentally mapped start base |
| `nearest_gene`, `tss_distance` | With `--genes`, nearest annotated gene start and its distance in bp; zero inside the call, negative upstream and positive downstream along the gene's strand |
| `motifs` | With `--motifs`, motif counts within the call |

`--gene-feature` changes the feature type used for gene annotation. The original TSV field order is `chrom, start, end, label, score, mean_score, summit, length, nearest_gene, tss_distance, motifs`. To view the scan in a browser, select this FASTA's assembly and load the BED and requested label-specific bedGraph together. For narrowPeak in UCSC, use the track line described above.

Multilabel detectors call each class independently, so classes can overlap. Regression detectors call no elements and write `PREFIX.<target>.bedgraph` for each target in the transformed training units.

### Combiner files

For start sites, open `DIR/tss.bed` for merged intervals and `DIR/tss.bedgraph` for tile scores. `bridge combine --out DIR` also retains every scored tile. Missing tiles were not scored; they are not low-score or negative predictions.

- `DIR/TARGET.bedgraph` contains each tile's score.
- `DIR/TARGET.bed` has `chrom, start, end, target, highest score, strand` for called tiles, with neighbours merged. The score is the interval's highest score on a scale from 0 to 1000. Strand is the strand of the gene start inside the interval, or `.` when there is none or starts on both strands.
- `DIR/tiles.tsv.gz` contains every scored tile with combined scores, detector probabilities, sequence descriptors and gene-model columns.
- `DIR/combine.json` records tile count, threshold and call count per target.

The `TARGET` in the paths above is `tss` for start sites. BED strand comes from gene starts inside the interval, not an independent start-site strand prediction by the sequence detector.

### Detector files

Keep each detector directory intact so scans can rebuild its encoder. It contains `probe.npz`, `probe.json` and, after fine-tuning, `adapter.npz`.

`probe.json` records the pinned encoder revision, options and adapter SHA-256. It also records classes, thresholds, window or bin geometry, example counts, metrics, fine-tuning or adaptation records and library versions. Window detectors record split hashes and the count of groups shared across splits. Dense detectors record split chromosomes and hashes of the genome sequence dictionary and element sets.

## Compute requirements

Whole-command scan/combine runtime and required GPU memory are not reported by the stored timing. The bundled start-site combiners run three fine-tuned detectors; their A100 jobs processed 90,000 non-overlapping 500 bp tiles in roughly 600 seconds per detector, about 40 seconds per megabase for the three scoring sections together.

Those sections include sequence extraction and a full-precision check on 3,000 tiles. They exclude model loading, gene prediction, combiner feature preparation, rank calculation, tree prediction and final writing, and do not time default overlapping `bridge scan`.

Before a large scan, validate the chosen encoder on your intended device and time a small region with `--regions` using the same model and options. This checks feasibility on your hardware; it does not supply a published whole-genome runtime. Keep the whole-assembly requirement for `bridge combine`, whose genome-wide ranks change on a subset.

## HTTP API

Use `bridge serve` to hold one detector in memory. The local server runs one scan at a time and performs no authentication.

```bash
bridge serve --model models/generator --screen models/kmer --port 8000    # --model also takes a bundled name
```

The endpoints report server liveness, detector metadata or scan predictions; health alone does not establish successful model scanning or accuracy.

| Endpoint | Returns |
| --- | --- |
| `GET /health` | Liveness and version |
| `GET /v1/model` | Encoder, classes, thresholds, stored metrics and request size limit |
| `POST /v1/scan` | Scan statistics and called elements, or regression `tracks` |

Submit `POST /v1/scan` with body `{"sequence": "...", "name": "...", "stride": ..., "thresholds": {...}, "min_support": ..., "min_length": ..., "merge_gap": ...}`. The server rejects sequences above `--max-bases`, default 2 Mb. It binds to `127.0.0.1`; put it behind a gateway before exposing it.

## Python API

Load a detector and pass a DNA string with `ScanConfig` to scan it. In the example, load your sequence into `sequence` first. It prints returned intervals, coordinates, labels and scores, not every input window's score or the whole-genome file outputs.

```python
from bridge import Detector, ScanConfig, scan_sequence
from bridge.sequence import normalize

detector = Detector.load("promoter-generator-ft", device="cuda")
result = scan_sequence(detector, normalize(sequence), "chr1", config=ScanConfig(stride=100))
for element in result.elements:
    print(element.chrom, element.start, element.end, element.label, element.score)
```

`bridge.combine.run(fasta, out, ["tss-genes"], genes="helixer.gff3")` is the Python form of `bridge combine`. For encoder use outside the detector workflow, call `bridge.encoders.build_encoder(name)`. Its `embed(sequences)` method for window encoders or `embed_chunks(chunks)` method for dense encoders returns NumPy arrays.
