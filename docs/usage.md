# Usage

Everything runs through the `bridge` command (`python -m bridge` is equivalent).
Commands print JSON on standard output (`bridge encoders` and `bridge detectors`
print tables); `-v` logs progress to standard error; `bridge COMMAND --help`
lists every option. Why each step is built the way it is:
[methodology.md](methodology.md). The terms used here (encoder, probe,
fine-tuning, adapter, detector, combiner) are defined in the
[glossary](glossary.md).

## Which path

| You have | Do this | Section |
| --- | --- | --- |
| a genome, nothing else | scan it with a reference detector chosen for its clade | [1](#1-scan-a-genome-with-a-reference-detector) |
| a genome and gene models for it, predicted or annotated | score transcription start sites from the detectors and the gene models together | [1](#transcription-start-sites-with-gene-models) |
| a genome and a few dozen known elements in it | adapt a reference detector to them, then scan | [2](#2-adapt-a-detector-to-a-few-known-elements) |
| labelled elements in the species or its relatives, and a GPU | fine-tune a language model on them | [3](#3-train-your-own-detector) |
| labelled elements and no GPU | train a `kmer` probe; a probe on a learned encoder still has to compute its embeddings, which is slow on a CPU | [3](#3-train-your-own-detector) |
| labelled elements and a dense or combined encoder | train a probe on the frozen encoder | [3](#3-train-your-own-detector) |
| a detector and a reference annotation | measure it: windows, held-out species, called elements | [4](#4-measure-a-detector) |

| Command | Purpose |
| --- | --- |
| `bridge detectors` | list the reference detectors and what each is for |
| `bridge combiners` | list the combiners and the inputs each needs |
| `bridge combine` | score transcription start sites from the fine-tuned detectors and gene models |
| `bridge encoders` | list encoders, their mode, licence and requirements |
| `bridge validate` | self-test encoders on this machine with synthetic data |
| `bridge make-dataset` | build a labelled window table from a genome and BED, bigWig or bedGraph files |
| `bridge train` | train a probe on a frozen encoder, or adapt a detector (`--start-from`); evaluate on held-out data |
| `bridge finetune` | fine-tune a language-model encoder into a detector; evaluate on held-out data |
| `bridge crossval` | leave-one-species-out (or group-out) evaluation of a window encoder |
| `bridge evaluate` | evaluate a window detector on another labelled table |
| `bridge scan` | scan FASTA records or regions; call elements or write predicted tracks |
| `bridge evaluate-calls` | compare called elements with reference intervals |
| `bridge info` | print a detector's metadata and stored metrics |
| `bridge serve` | serve a detector over HTTP |

## Installation

```bash
pip install "bridge-lm @ git+https://github.com/chazhyseni/BRIDGE-LM"              # k-mer encoders only
pip install "bridge-lm[models] @ git+https://github.com/chazhyseni/BRIDGE-LM"      # + PyTorch encoders
pip install "bridge-lm[models,api] @ git+https://github.com/chazhyseni/BRIDGE-LM"  # + HTTP server
```

Python 3.9 or later. The core install needs NumPy, SciPy, scikit-learn and
pyfaidx. Encoders with further requirements are listed in
[encoders.md](encoders.md#requirements). Weights are downloaded from the Hugging
Face Hub on first use; for a gated checkpoint, request access on
its Hub page and log in (`hf auth login` or `HF_TOKEN`).

```bash
bridge validate kmer kmer-bins                       # the installation
bridge validate generator-v2-1.2b --device cuda      # an encoder you intend to use
```

## 1. Scan a genome with a reference detector

```bash
bridge detectors                                     # the bundled detectors, and what each is for
bridge info --model promoter-generator-ft            # thresholds, training species, held-out metrics

bridge scan --model promoter-generator-ft --fasta genome.fa --out calls/promoters \
    --call-fraction 0.01 --bedgraph
```

Which detector for which genome is decided by clade:
[reference-detectors.md](reference-detectors.md#which-detector-for-which-genome).
A bundled detector is used by name wherever a detector directory is accepted.

**Set the thresholds from the genome being scanned.** Stored thresholds were
tuned on rat; in a genome unlike the training species they can call nothing or
nearly everything ([methodology.md
§5](methodology.md#5-from-scores-to-calls-in-a-genome-never-seen)).

| Option | What it does | When |
| --- | --- | --- |
| `--call-fraction Q` | scores a random sample of windows (dense detectors: bins) of the scanned sequence and sets each class threshold so that a fraction `Q` of them passes. `Q` is a share of windows, not of bases: calls are then formed by window support, merging and the length filter, so read the reported `called_fraction` separately | any genome not among the training species. Start with `Q` ≈ the fraction of the genome the feature covers: about 0.01 for promoters in a mammal-sized genome, 0.05–0.1 in a compact one |
| `--prevalence P` | picks each threshold from the validation curve stored in the detector, for sequence with a fraction `P` of positive windows, and prints the recall and precision to expect | a genome that scores like the validation species |
| `--threshold LABEL=P` | sets one class threshold by hand | when you know it |
| `--max-masked-fraction F` | skips windows (dense detectors: bins) of which more than `F` is lower-case (soft-masked), in the scan and in the calibration sample; calls can still touch a repeat through windows that are less masked | soft-masked assemblies, with k-mer and Borzoi-based detectors: in mouse their false promoter calls were concentrated in young repeats. GENERator detectors did not gain. Elements inside repeats are then missed |

Every scan with a classifying detector reports `called_fraction`, the share of
the sequence it called, and warns above 25% if no calibration was requested.

Further options: `--regions regions.bed` (scan intervals of an indexed genome
instead of whole records), `--stride` (step between windows in bp, at most the
window length; smaller is slower and sharper), `--min-support` (share of the
windows covering a position that must pass the threshold, default 0.5),
`--min-length` (shortest call kept, bp), `--merge-gap` (calls of one class at
most this many bp apart are joined), `--screen
DETECTOR` (a cheap window detector as a first pass), `--motifs motifs.meme` and
`--genes annotation.gtf` (annotate calls), `--bedgraph` (per-bin probability
tracks).

### Transcription start sites with gene models

A promoter lies at the 5′ end of a gene, so gene models are evidence about
start sites that a sequence detector does not have. `bridge combine` joins the
two. It cuts the genome into non-overlapping 500 bp tiles, scores each tile
with the three fine-tuned detectors, adds the tile's position among the gene
models, and gives every tile one score
([methodology.md §7](methodology.md#7-gene-models-and-the-combiner-bridge-combine)).

```bash
bridge combiners                                     # the bundled combiners, and what each needs

# gene models predicted from the assembly itself, for example by Helixer
bridge combine --fasta genome.fa --genes helixer.gff3 --out calls/tss

# or an existing annotation of the same assembly
bridge combine --fasta genome.fa --annotation annotation.gff3 --out calls/tss
```

| Input | Combiner | Reads from the file |
| --- | --- | --- |
| `--genes GFF3_OR_GTF` | `tss-genes` | each gene with the exons, coding sequence and 5′ UTR of one transcript |
| `--annotation GFF3_OR_GTF` | `tss-annotation` | the 5′ end of every transcript |

The output directory holds `tss.bedgraph` (the score of every scored tile),
`tss.bed` (the highest-scoring tiles, neighbours merged; the fifth column is
the highest score of the interval, from 0 to 1000, and the sixth the strand
of the gene start inside it, or `.` if there is none or one on each strand),
`tiles.tsv.gz`
(every scored tile with its inputs) and `combine.json`. A tile is scored if
it is a complete 500 bp and at most 10% N; a tile absent from the output was
not scored, which is not a negative prediction. `--call-fraction Q` (default
0.01) calls every tile at or above the score that the top share `Q` of tiles
reaches, so tied scores can make the called share exceed `Q`. Start from the share
of the genome that start sites cover: reference start sites lie in 0.2–0.5%
of the tiles of a mammal or zebrafish, 1–6% in fly, nematode and sea anemone,
and 11–24% in *Arabidopsis* and two yeasts
([results.md §1](results.md#1-the-lattices)).

Four things to know:

- **Gene files of other tools are read; accuracy with them is unmeasured.** `--genes`
  reads GFF3 and GTF as written by Helixer, AUGUSTUS, BRAKER, NCBI and
  Ensembl. One transcript stands for each gene, the one with the longest
  coding sequence; the gene's start and end are that transcript's. Its 5′
  UTR is taken from the file if the file states
  5′ UTRs, and otherwise is the exon sequence upstream of its first coding
  base. The bundled combiner was trained on Helixer's output, and its
  accuracy with the gene models of another tool has not been measured.
- **Give the whole assembly.** Half of the combiner's inputs are ranks within
  the genome, so a single chromosome or a region is scored differently.
- **Sequence names must match** between the FASTA file and the gene models.
  If none match the run stops; if some do not, a warning names them. Rows
  without a strand are ignored.
- **Measured gain, and where it failed.** With an annotation, average
  precision rose by 0.06–0.07 in the mean over `promoter-generator-ft`
  alone, and fell in no species by more than 0.01. With predicted gene
  models the mean gain was 0.01 and not resolved on species outside training:
  it rose in the sea anemone (+0.09) and fell in cattle (−0.05)
  ([results.md §7](results.md#7-independent-test-species)). Without an
  annotation, compare with `promoter-generator-ft` alone.

The three detectors need a GPU. An A100 scored about 150 tiles per second
and detector, which is 40 seconds per megabase for the three, or eleven
hours per gigabase.

### Candidate enhancers

`enhancer-generator-ft` scores a window for being an enhancer candidate: a
region away from gene starts that chromatin assays mark as enhancer-like in a
training species
([reference-detectors.md](reference-detectors.md#what-is-predicted)).

```bash
bridge scan --model enhancer-generator-ft --fasta genome.fa --out calls/enhancer --call-fraction 0.02
bridge scan --model promoter-generator-ft --fasta genome.fa --out calls/promoter --call-fraction 0.01
bedtools window -v -w 1000 -a calls/enhancer.bed -b calls/promoter.bed > calls/distal_enhancer.bed
```

The detector was trained on tiles more than 1 kb from gene starts, so the last
line removes calls next to promoter calls; with a gene annotation, remove calls
near annotated start sites as well. A call is a candidate, not a tested
enhancer: on sequences tested in reporter assays every detector here separates
active from inactive ones weakly
([results.md §6](results.md#6-reporter-tested-sequences)). In rat and cattle,
a probe on the language model joined with the Borzoi track model ranked
candidates better (0.41 against 0.21, and 0.32 against 0.16 in average
precision; [results.md §4](results.md#4-detectors-on-held-out-species) and
[§7](results.md#7-independent-test-species)). `enhancer-generator-borzoi` is the
bundled detector on those two encoders; the probe of that test was trained
the same way with the tested species left out.

## 2. Adapt a detector to a few known elements

If some elements of the feature are known in the genome to be scanned, put them
and background windows into a table (`bridge make-dataset`, below) and adapt a
detector to it:

```bash
bridge make-dataset --genome genome.fa --elements promoter=known_promoters.bed --window 500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
bridge scan --model models/promoter-adapted --fasta genome.fa --out calls/promoters --call-fraction 0.01
```

`--ratio 3` draws three background windows for each window with an element.

Adapting changes only the probe, the classifier on the encoder's output; the
encoder and its adapter are left as they are. Three kinds of candidate are
fitted: the detector's probe with only its scores re-scaled, probes shifted
towards the new examples by one of five amounts, and a fresh probe on the same
encoder. Cross-validation on the new examples chooses, and among candidates that
validate equally well the one closest to the original is kept ([methodology.md
§3.3](methodology.md#33-adapting-a-detector-to-your-species-bridge-train---start-from)).
With 32 elements this improved the transferred detector in 19 of 22 measured
cases; below about 30 the command warns that the outcome is unreliable. The
table needs a `split` column or chromosome splits like any training table; the
test split reports how the adapted detector does on elements it did not see.

## 3. Train your own detector

### Build a table

```bash
bridge make-dataset --genome genome.fa \
    --elements enhancer=enhancers.bed --elements promoter=promoters.bed \
    --window 500 --val-chroms chr8,chr9 --test-chroms chr1,chr2 --out windows.csv.gz
```

The table has the columns `sequence,label,group,split,name`; `group` is the
chromosome. Tables made elsewhere work too: `sequence` and `label` are required;
`group`, `species` and `split` (`train`/`val`/`test`) are optional; numeric
labels `0`/`1` are read as background and `--positive`. Separate files per split
can be passed as `--train/--val/--test`.

| Option | Effect |
| --- | --- |
| `--negatives genomic` (default) | real background windows of the same chromosomes, away from all elements, matched in G+C content to the positives in 5%-wide bins. G+C content alone then barely separates the classes (other composition still can); use it to compare encoders |
| `--negatives uniform` | real background windows drawn uniformly from the same chromosomes, away from all elements. This is what a scan sees, and how the reference detectors were trained |
| `--negatives shuffle` | shuffled copies of the positives. A control only, not a background for a detector that will scan a genome |
| `--multilabel` | a window gets every class with an element over its centre, written `enhancer\|promoter` |
| `--signal NAME=FILE` | a numeric column: the mean of a bigWig or bedGraph track over the window (`--transform log1p`, `asinh`, `none`; bigWig needs `pip install pyBigWig`) |
| `--species NAME` | adds a `species` column, so that tables of several genomes can be merged with repeated `--data` |

A label may list several classes separated by `|`; `?class` marks a class as
unknown for that row. `bridge train --targets NAME[,NAME2]` fits a regression
detector on numeric columns.

**Which species.** Include every related species that has labels: relatives in
the training table were the largest single effect measured ([design-evidence.md
§5](design-evidence.md#5-training-species-related-to-the-target)).

### A probe on a frozen encoder

```bash
bridge train --encoder kmer              --data windows.csv.gz --out models/kmer
bridge train --encoder generator-v2-1.2b --data windows.csv.gz --out models/generator --cache .embeddings \
    --encoder-option layer=13 --encoder-option pooling=last
```

Train the `kmer` detector first: it takes seconds and shows how hard the task
is. The summary lists validation and test metrics per class and, for learned
encoders, the comparison with the k-mer baseline (`metrics.baseline`).

To hold out whole species, give a table with a `species` column:

```bash
bridge train --encoder kmer --data promoters.tsv --val-species mouse --test-species zebrafish \
    --prevalence 0.01 --out models/promoter
```

`--prevalence` stores thresholds for sequence in which that fraction of windows
is positive instead of for the table's class balance.

Encoder options are passed as `--encoder-option KEY=VALUE`
([encoders.md](encoders.md#options)); unknown options are rejected.

A combined encoder (`WINDOW+DENSE`, such as `generator-v2-1.2b+borzoi`) embeds
every window where it lies, so it needs the genome and a table whose `name`
column holds `CHROM:START-END` (as `make-dataset` writes; chromosome name as
in the FASTA file, start counted from 0, end not included):

```bash
bridge train --encoder generator-v2-1.2b+borzoi --data windows.csv.gz --genome genome.fa --out models/combined
```

### Fine-tuning a language model

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data promoters.tsv --val-species rat --test-species mouse --prevalence 0.01 \
    --out models/promoter-ft --device cuda
```

Takes the same tables and split options as `bridge train` and writes the same
kind of detector, with one more file (`adapter.npz`, the trained weight
updates). Works with `generator-v2-*` (what every result here used), `nt-v2-*`
and `gena-lm-large-t2t`; other encoders are refused. One positive class, or
`--multilabel`. Defaults: `--epochs` 3, `--batch-size` 32, `--rank` 16,
`--learning-rate` 2e-4. The three bundled `*-generator-ft` detectors used
these with `--epochs 2`. It needs a GPU that holds the model: 11 minutes on an A10G for 25,000
windows with the options above. What it does and what it gained: [methodology.md
§3.2](methodology.md#32-fine-tuning-the-encoder-bridge-finetune).

Training is saved in the output directory before the evaluation starts. If
the run is interrupted after that, the same command resumes at the evaluation.

`--encoder-option flank=N` makes the detector read `N` bp of the genome on
each side of every window it scans. The training table must then hold windows
of the scanned length plus both flanks: for 500 bp windows with `flank=500`,
build it with `bridge make-dataset --window 1500`. Each window costs three
times the sequence to read. The bundled `*-generator-ft` detectors use
`flank=500`; measured effect:
[design-evidence.md §3](design-evidence.md#3-fine-tuning-against-a-frozen-probe).

A fine-tuned detector is used like any other; keep its directory together.

### Dense detectors

A detector on a dense encoder is trained from a genome and BED files directly,
not from a table of windows. The encoder stays frozen; a probe is fitted on the
vectors of its bins:

```bash
bridge train --encoder borzoi --genome genome.fa \
    --elements enhancer=enhancers.bed --elements promoter=promoters.bed \
    --train-chroms chr3,chr4,chr5,chr6,chr7 --val-chroms chr8 --test-chroms chr1 \
    --max-train-chunks 400 --max-eval-chunks 100 --pool-bp 500 --out models/borzoi
bridge scan --model models/borzoi --fasta chr1.fa --out calls/chr1_borzoi
```

A bin takes the class that covers at least half of it, is background if no
element touches it, and is left out if it is partly covered or rich in `N`.
Training samples the background bins of each chunk (10 per element bin by
default); validation and test keep every labelled bin, which preserves the class
balance of the genome.

`--max-*-chunks` bounds the chunks embedded per split (chosen at random).
`--pool-bp 500` averages the embeddings of the bins within about 500 bp around
each bin (a whole number of bins: 16 × 32 bp = 512 bp for Borzoi), so that a
score describes a window of that size, not one bin. `--multilabel` lets classes
overlap. `--signal NAME=FILE` instead of `--elements` trains a regression
detector for a bigWig or bedGraph track:

```bash
bridge train --encoder borzoi --genome genome.fa --signal atac=atac.bw --transform log1p \
    --train-chroms chr3,chr4,chr5 --val-chroms chr8 --test-chroms chr1 --out models/atac
bridge scan --model models/atac --fasta chr1.fa --out tracks/chr1      # writes tracks/chr1.atac.bedgraph
```

`kmer-bins` is the composition-only dense encoder and runs without a GPU.

## 4. Measure a detector

**On windows it has not seen.** `bridge train` and `bridge finetune` report
test-split metrics; `bridge evaluate --model DETECTOR --data other.tsv` reports
the same on another table, per species if it has a `species` column.

**On species it has not seen.**

```bash
bridge crossval --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data promoters.tsv --by species --prevalence 0.01 --cache .embeddings --jobs 8 --json loso.json
```

This measures a *probe on the frozen encoder named on the command line*, with
the options given — not a detector trained earlier. Every species is held out
once; the probe is trained on the others, one of which tunes regularisation and
thresholds. The summary gives mean, minimum and maximum over the held-out
species and the difference from a k-mer probe in the same folds. `--by group`
holds out values of the `group` column (clades, for example). For a fine-tuned
detector, one run per held-out species `S`, with another species `V` for the
thresholds:

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data promoters.tsv --val-species V --test-species S --prevalence 0.01 --no-baseline --out folds/S
```

**On a scan.** Scan a chromosome of the test split, or of a held-out species,
and compare the calls with a reference *restricted to what was scanned* (a
reference element outside the scanned sequence would count as missed):

```bash
bridge evaluate-calls --pred calls/chr1.bed --truth reference.chr1.bed --label promoter \
    --also refseq_tss=refseq_tss.bed --also repeats=repeats.bed
```

It reports element precision and recall, base-pair precision, recall and Jaccard
index (bases in both call and reference, divided by bases in either), and
boundary errors (median bp between the ends of a reference element and of
the call that overlaps it most). With `--also`, calls that match no reference element
are counted under the first other annotation they match
(`calls_outside_reference`): a call at an annotated start site the reference
lacks is not the same kind of error as a call in a repeat. Which number answers
which question: [methodology.md
§9](methodology.md#9-evaluation-what-each-number-means).

## Output files

`bridge scan --out PREFIX` writes:

- `PREFIX.bed`: standard six-column BED, `chrom, start, end, label,
  score×1000, .` (0-based, half-open);
- `PREFIX.narrowPeak`: the same calls in ENCODE narrowPeak format, which adds
  the peak probability and the summit as an offset from the start. For the
  UCSC browser, put `track type=narrowPeak` on a first line;
- `PREFIX.tsv`: `chrom, start, end, label, score, mean_score, summit, length,
  nearest_gene, tss_distance, motifs`. `score` is the highest and
  `mean_score` the mean score within the call; `summit` is the position of
  the highest score (0-based); `tss_distance`, with `--genes`, is the bp
  from the call to the nearest annotated gene start: 0 if the start is
  inside the call, negative if the call lies upstream of it, positive if
  downstream; `motifs`, with `--motifs`, lists the motifs found in the call;
- `PREFIX.json`: the calls, the thresholds used and how they were set (with
  `called_fraction` per class), scan statistics (bases, windows or chunks
  scored, elements, the soft-masked share of the sequence) and the encoder
  specification;
- `PREFIX.<label>.bedgraph` (with `--bedgraph`): per-bin probability.

Multilabel detectors call each class on its own, so elements of different
classes may overlap. Regression detectors call no elements and write one
`PREFIX.<target>.bedgraph` per target in the transformed units they were trained
on.

`bridge combine --out DIR` writes, per target, `DIR/TARGET.bedgraph` (score of
every tile) and `DIR/TARGET.bed` (`chrom, start, end, target, highest score, strand` of
the called tiles, neighbours merged), and once `DIR/tiles.tsv.gz` (every tile
with its combined scores, detector probabilities, sequence descriptors and
gene-model columns) and `DIR/combine.json` (tile count, threshold and number
of calls per target).

A detector directory contains `probe.npz`, `probe.json` and, if fine-tuned,
`adapter.npz`. The JSON file records the encoder specification (pinned revision,
options, the adapter's SHA-256), classes, thresholds, window or bin geometry,
example counts, every metric, the fine-tuning or adaptation record and library
versions. Window detectors record a hash of each split and the number of groups
shared between splits; dense detectors the chromosomes of each split and hashes
of the genome's sequence dictionary and element sets.

## HTTP API

```bash
bridge serve --model models/generator --screen models/kmer --port 8000    # --model also takes a bundled name
```

| Endpoint | Description |
| --- | --- |
| `GET /health` | liveness and version |
| `GET /v1/model` | encoder, classes, thresholds, stored metrics, request size limit |
| `POST /v1/scan` | body `{"sequence": "...", "name": "...", "stride": ..., "thresholds": {...}, "min_support": ..., "min_length": ..., "merge_gap": ...}`; returns scan statistics and called elements, or for a regression detector the predicted `tracks` |

The server holds one model, runs one scan at a time, rejects sequences above
`--max-bases` (default 2 Mb) and performs no authentication. It binds to
`127.0.0.1`; put it behind a gateway before exposing it.

## Python API

```python
from bridge import Detector, ScanConfig, scan_sequence
from bridge.sequence import normalize

detector = Detector.load("promoter-generator-ft", device="cuda")
result = scan_sequence(detector, normalize(sequence), "chr1", config=ScanConfig(stride=100))
for element in result.elements:
    print(element.chrom, element.start, element.end, element.label, element.score)
```

`bridge.combine.run(fasta, out, ["tss-genes"], genes="helixer.gff3")` is the
Python form of `bridge combine`.

`bridge.encoders.build_encoder(name)` returns an encoder whose
`embed(sequences)` (window) or `embed_chunks(chunks)` (dense) method yields
NumPy arrays, for use outside the detector workflow.
