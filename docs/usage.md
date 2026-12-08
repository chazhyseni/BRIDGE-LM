# Usage

Everything runs through the `bridge` command (`python -m bridge` is equivalent).
Commands print JSON on standard output (`bridge encoders` and `bridge detectors`
print tables); `-v` logs progress to standard error; `bridge COMMAND --help`
lists every option. Why each step is built the way it is:
[methodology.md](methodology.md). The terms used here (encoder, probe,
fine-tuning, adapter, detector) are defined in the
[README](../README.md#what-is-new-here-and-what-is-not).

## Which path

| You have | Do this | Section |
| --- | --- | --- |
| a genome, nothing else | scan it with a reference detector chosen for its clade | [1](#1-scan-a-genome-with-a-reference-detector) |
| a genome and a few dozen known elements in it | adapt a reference detector to them, then scan | [2](#2-adapt-a-detector-to-a-few-known-elements) |
| labelled elements in the species or its relatives, and a GPU | fine-tune a language model on them | [3](#3-train-your-own-detector) |
| labelled elements and no GPU | train a `kmer` probe; a probe on a learned encoder still has to compute its embeddings, which is slow on a CPU | [3](#3-train-your-own-detector) |
| labelled elements and a dense or combined encoder | train a probe on the frozen encoder | [3](#3-train-your-own-detector) |
| a detector and a reference annotation | measure it: windows, held-out species, called elements | [4](#4-measure-a-detector) |

| Command | Purpose |
| --- | --- |
| `bridge detectors` | list the reference detectors and the clades they were measured in |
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
Face Hub on first use; gated checkpoints need `HF_TOKEN`.

```bash
bridge validate kmer kmer-bins                       # the installation
bridge validate generator-v2-1.2b --device cuda      # an encoder you intend to use
```

## 1. Scan a genome with a reference detector

```bash
bridge detectors                                     # what ships, and for which clades it was measured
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
instead of whole records), `--stride` (at most the window length; smaller is
slower and sharper), `--min-support`, `--min-length`, `--merge-gap`, `--screen
DETECTOR` (a cheap window detector as a first pass), `--motifs motifs.meme` and
`--genes annotation.gtf` (annotate calls), `--bedgraph` (per-bin probability
tracks).

### Candidate enhancers

The enhancer detectors do not separate enhancers from other open chromatin
([findings.md
§10](findings.md#10-the-enhancer-detectors-do-not-separate-enhancers-from-other-open-chromatin)).
Candidate distal elements are better obtained as open-chromatin calls away from
promoter calls:

```bash
bridge scan --model open_chromatin-generator-ft --fasta genome.fa --out calls/open     --call-fraction 0.03
bridge scan --model promoter-generator-ft       --fasta genome.fa --out calls/promoter --call-fraction 0.01
bedtools window -v -w 1000 -a calls/open.bed -b calls/promoter.bed > calls/distal_open.bed
```

With a gene annotation, also remove calls within a kilobase or two of annotated
start sites.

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
the training table were the largest single effect measured ([findings.md
§6](findings.md#6-the-training-species-had-no-relatives-of-the-target)).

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
column holds `CHROM:START-END` (as `make-dataset` writes):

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
`--multilabel`. `--epochs` (3), `--batch-size` (32), `--rank` (16) and
`--learning-rate` (2e-4) have the defaults the reference detectors were trained
with. It needs a GPU that holds the model: 11 minutes on an A10G for 25,000
windows with the options above. What it does and what it gained: [methodology.md
§3.2](methodology.md#32-fine-tuning-the-encoder-bridge-finetune).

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
index, and boundary errors. With `--also`, calls that match no reference element
are counted under the first other annotation they match
(`calls_outside_reference`): a call at an annotated start site the reference
lacks is not the same kind of error as a call in a repeat. Which number answers
which question: [methodology.md
§8](methodology.md#8-evaluation-what-each-number-means).

## Output files

`bridge scan --out PREFIX` writes:

- `PREFIX.bed`: `chrom, start, end, label, score×1000, ., peak probability, mean
  probability, summit` (0-based, half-open);
- `PREFIX.tsv`: `chrom, start, end, label, score, mean_score, summit, length,
  nearest_gene, tss_distance, motifs`;
- `PREFIX.json`: the calls, the thresholds used and how they were set (with
  `called_fraction` per class), scan statistics (bases, windows or chunks
  scored, elements, the soft-masked share of the sequence) and the encoder
  specification;
- `PREFIX.<label>.bedgraph` (with `--bedgraph`): per-bin probability.

Multilabel detectors call each class on its own, so elements of different
classes may overlap. Regression detectors call no elements and write one
`PREFIX.<target>.bedgraph` per target in the transformed units they were trained
on.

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

`bridge.encoders.build_encoder(name)` returns an encoder whose
`embed(sequences)` (window) or `embed_chunks(chunks)` (dense) method yields
NumPy arrays, for use outside the detector workflow.
