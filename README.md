# BRIDGE-LM

**Find promoters, open chromatin and candidate enhancers in a genome that has
no functional data, from its DNA sequence alone — and know how far to trust
the result.**

A species has been sequenced; nobody has run CAGE or ATAC-seq on it. BRIDGE-LM
trains a classifier on species where such elements are known, on top of a DNA
sequence model, and scans the new genome with it. Every accuracy reported
for its reference detectors was measured on a species left out of their
training.

**Goal.** One tested procedure that takes labelled elements of some species
and a genome of another, and returns called elements with a measured
expectation of how many are right — for any sequence model, so that the
choice of model is settled by measurement on held-out species and not by a
leaderboard.

**Outcome.** Promoters transfer across eukaryotes; chromatin transfers
within a clade. With each species held out of training in turn, the
top-ranked 1% of windows of the fine-tuned promoter detector were promoters
in 65–79% of cases in seven vertebrates, 54–55% in two plants and 23–46% in
two insects, a nematode and two yeasts (chance: 1%); on *Plasmodium* it
failed (8%). Scanning 6 Mb of *Arabidopsis* and of fly with detectors that
never saw them, 71% and 49% of the promoter calls were annotated promoters,
and 79% and 73% of the annotated promoters were called. Open chromatin is
harder: 39–48% in grasses when other grasses are in training, 12–33%
elsewhere outside mammals, and in mammals only a detector built on a model
that was itself trained on mammalian chromatin tracks does well (42–58%).
Enhancers are not told apart from other open chromatin. What was wrong with
the first design, and what each correction bought, is in
[docs/findings.md](docs/findings.md).

## What is new here, and what is not

**Not new.** Probing frozen DNA language models with logistic regression
(the protocol of GENEB and other benchmarks). Low-rank fine-tuning (LoRA).
The sequence models themselves — GENERator, Nucleotide Transformer, Borzoi,
AlphaGenome and the others are used as released. Training regulatory
classifiers on several species and testing on one left out (Kaplow et al.
2022, among others). The annotations: EPDnew, ChIP-Atlas, DANIO-CODE,
PlantDeepSEA, ENCODE.

**What this adds.**

1. **One protocol for every model, judged where it matters.** 24 encoders
   — 6-mer composition, DNA language models, the trunks of sequence-to-
   function models, and combinations — sit behind one interface, and 22 of
   them went through the same training and evaluation on species held out
   of training, against ordinary genomic sequence at the rarity elements
   have in a genome; the detectors that ship were also run over
   chromosomes. Published benchmarks test each model within a task; they do
   not test transfer to an unprofiled species, which is the use.
2. **A measured account of what makes transfer work and what does not**
   ([docs/findings.md](docs/findings.md)). Fine-tuning the model instead of
   probing it, reading a causal model at a middle layer, and having
   relatives of the target among the training species each raised held-out
   precision: the first two by about 40% on average, and all three two- to
   eight-fold where the first design was weakest. A non-linear classifier,
   larger models and added models did not. The good vertebrate results of
   track-supervised models were inherited from their training on human and
   mouse, and end at the amniotes.
3. **Calling that survives a change of genome.** Thresholds are set on the
   genome being scanned, repeats can be left out, and every scan reports how
   much it called. Stored thresholds from another species called most of a
   fly chromosome arm.
4. **Reference detectors with their measured limits**, ready to run, chosen
   per clade, and adaptable to a few known elements of the target species.

## How it fits

BRIDGE-LM answers one question for genomes without assays: *where are the
regulatory elements of this genome?* Its output is BED intervals with
scores. Where assays exist, use them: a peak set from the species' own
ATAC-seq is better evidence than any call made here. The calls are
candidates for what comes next: choosing regions to test, to compare across
species, or to analyse with models of element activity.

| Step | Consumes | Writes | What the next step does with it |
| --- | --- | --- | --- |
| `bridge make-dataset` | genome FASTA, BED of known elements (any species that has them) | table of windows (500 bp throughout this work): positives, background, a chromosome split, the species name | training reads sequences and labels; its split — by chromosome, or by whole species — decides what counts as unseen |
| `bridge finetune` *or* `bridge train` | the table, an encoder name | a detector directory: classifier weights, thresholds, held-out metrics, baseline comparison (and `adapter.npz` if fine-tuned) | the scan loads it by path or name |
| `bridge crossval` | the table | per-species held-out metrics | tells you whether the detector transfers before you rely on it |
| `bridge train --start-from` (optional) | a detector, a few labelled elements of the target genome | an adapted detector | scanned like any other |
| `bridge scan` | a detector, the target genome | BED/TSV/JSON of called elements, score tracks, the fraction of sequence called | downstream tools read the BED; `evaluate-calls` reads it for testing |
| `bridge evaluate-calls` | calls, a reference annotation (in a species that has one) | precision, recall, boundary error, what the unconfirmed calls are | the only numbers that describe a scan |

Why each step is built the way it is: [docs/methodology.md](docs/methodology.md).

## Components

| Part | What it is | Why it exists |
| --- | --- | --- |
| encoder | turns DNA into vectors: `kmer`; language models (GENERator, NT, DNABERT-2, Evo 2, Caduceus, ...); track-model trunks (Enformer, Borzoi, AlphaGenome); `WINDOW+DENSE` combinations | the representation decides what can be found; no one model is best for every feature and clade |
| adapter | low-rank updates of a language model's attention weights, a 5 MB file | fine-tuning: the largest gain measured, at no cost to scanning |
| probe | a regularised linear model on the encoder's output | the classifier; with a frozen encoder it is all that is trained |
| detector | encoder specification + adapter + probe + thresholds + its own held-out metrics | the unit that is shipped, loaded and scanned with |
| calibration | thresholds taken from the scanned genome (`--call-fraction`), repeats skipped (`--max-masked-fraction`) | scores shift between genomes; stored thresholds do not transfer |
| k-mer baseline | a 6-mer probe fitted next to every detector | says whether the model adds anything to base composition |

## Which detector for which genome

| Your genome | Promoters | Open chromatin |
| --- | --- | --- |
| mammal | `promoter-generator-ft` | `open_chromatin-generator-borzoi` (whole genomes: `open_chromatin-borzoi`) |
| fish, plant, insect, nematode, fungus | `promoter-generator-ft` | `open_chromatin-generator-ft` |
| bird, reptile, amphibian | `promoter-generator-ft` | not measured: no chromatin data for these clades |
| any, without a GPU | `promoter-kmer` | `open_chromatin-kmer` |
| no relative among the training species | none is reliable | none is reliable |

`bridge detectors` lists all 25 and what each is for. In a
genome that is not a training species, take the thresholds from the genome
itself (`--call-fraction`). The reasons, and candidate enhancers:
[docs/reference-detectors.md](docs/reference-detectors.md#which-detector-for-which-genome).

## Results

All numbers are for species held out of training
([per species, with AUROC and average precision](docs/reference-detectors.md#per-held-out-species)).

**Windows.** Precision of the top-scoring 1% of windows when 1% of windows
carry the feature (chance 0.01), mean over the held-out species of a clade.
`-kmer`: 6-mer composition. `-generator`: probe on the frozen language model
(the first design). `-generator-borzoi`: the same joined with the Borzoi
trunk. `-generator-ft`: the language model fine-tuned.

| promoter: held-out species | `-kmer` | `-generator` | `-generator-borzoi` | `-generator-ft` |
| --- | --- | --- | --- | --- |
| mammals (5) | 0.51 | 0.65 | 0.69 | **0.72** |
| chicken, zebrafish | 0.26 | 0.56 | 0.65 | **0.75** |
| fly, honeybee, *C. elegans* | 0.02 | 0.14 | 0.20 | **0.32** |
| *Arabidopsis*, maize | 0.04 | 0.27 | 0.37 | **0.54** |
| two yeasts | 0.02 | 0.20 | 0.21 | **0.38** |
| *Plasmodium* | 0.02 | 0.01 | 0.01 | **0.08** |

| open chromatin: held-out species | `-kmer` | `-generator` | `-generator-borzoi` | `-generator-ft` |
| --- | --- | --- | --- | --- |
| mammals (3) | 0.08 | 0.20 | **0.48** | 0.28 |
| zebrafish | 0.01 | 0.10 | 0.15 | **0.28** |
| fly, *C. elegans* | 0.05 | 0.14 | 0.15 | **0.23** |
| *Arabidopsis* | 0.01 | 0.11 | 0.09 | **0.12** |
| four grasses | 0.16 | 0.36 | — | **0.44** |
| budding yeast | 0.07 | 0.17 | 0.23 | **0.33** |

Human and mouse, two of the mammals, were in Borzoi's own training data.
Enhancers follow open chromatin at a lower level (mammals 0.37 with the
Borzoi trunk, 0.24 fine-tuned; elsewhere 0.16–0.17 fine-tuned).

**Scans.** Calls against the reference annotation of the scanned region.

| Scan | calls | precision | recall | base-pair precision | base rate |
| --- | --- | --- | --- | --- | --- |
| *Arabidopsis* chr 4, 6 Mb: promoters, `--call-fraction 0.10` | 1,432 | 0.71 | 0.79 | 0.64 | 0.11 |
| *Arabidopsis* chr 4, 6 Mb: open chromatin, `0.05` | 677 | 0.80 | 0.22 | 0.67 | 0.19 |
| fly 2L, 6 Mb: promoters, `0.10` | 1,240 | 0.49 | 0.73 | 0.45 | 0.08 |
| fly 2L, 6 Mb: open chromatin, `0.05` | 580 | 0.57 | 0.22 | 0.42 | 0.07 |
| mouse chr 19, 14.6 Mb: promoters, `promoter-generator-ft`, stored threshold | 64 | 0.77 | 0.55 | 0.56 | 0.003 |
| mouse chr 19, 14.6 Mb: open chromatin, `open_chromatin-generator-borzoi`, stored threshold | 446 | 0.65 | 0.47 | 0.41 | 0.015 |

Precision and recall count elements. Base-pair precision is the share of
called bases that lie inside reference elements; the base rate is what
calling at random would give for it.

No detector was trained on windows of the species it scans here. The Borzoi
trunk, however, was trained on mouse chromatin tracks; on rat chromosome 20,
which it never saw, a Borzoi probe called 3,497 open regions at a precision
of 0.46 and a recall of 0.36. A 6-mer detector on the same *Arabidopsis*
region reached a base-pair precision of 0.20 for promoters and 0.30 for
open chromatin.

## Limits

- **Distance from the training species decides.** *Plasmodium*, which has no
  relative among the training species, is not served. Open chromatin outside
  mammals and grasses is enriched but not delimited (a fifth of the
  reference recovered in fly and *Arabidopsis*). Birds, reptiles and
  amphibians have no chromatin data here at all.
- **Sequence only.** A locus gets one score for every cell type; activity
  that depends on cellular context cannot be predicted from this input.
- **Enhancers are not separable from other open chromatin** by these
  detectors (AUROC 0.65). Candidate enhancers are open-chromatin calls away
  from promoters ([docs/usage.md](docs/usage.md#candidate-enhancers)).
- **A reference is not the truth.** Precision is agreement with one
  annotation, and annotations are incomplete and assay-dependent.
- **Track-model detectors have seen human and mouse.** Their accuracy there
  is not accuracy on novel sequence.
- Everything else: [docs/methodology.md §11](docs/methodology.md#11-limitations).

## Installation

```bash
pip install "bridge-lm @ git+https://github.com/chazhyseni/BRIDGE-LM"            # k-mer encoders, CPU
pip install "bridge-lm[models] @ git+https://github.com/chazhyseni/BRIDGE-LM"    # + PyTorch encoders
bridge validate kmer kmer-bins                                                    # check the installation
```

Python 3.9 or later.

## Quick start

Scan a genome with a reference detector; thresholds come from the genome
itself:

```bash
bridge detectors
bridge scan --model promoter-generator-ft --fasta genome.fa --out calls/promoters \
    --call-fraction 0.01 --bedgraph
```

No GPU: `--model promoter-kmer --max-masked-fraction 0.5` (soft-masked
FASTA; it leaves out windows that are mostly repeat). Know a few dozen promoters of the species?
Adapt the detector first:

```bash
bridge make-dataset --genome genome.fa --elements promoter=known.bed --window 500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
```

Have labelled elements in related species? Train your own and measure it on
a species held out:

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data elements.tsv --val-species sorghum --test-species maize --prevalence 0.01 --out models/mine
bridge scan --model models/mine --fasta genome.fa --out calls/mine --call-fraction 0.05
```

Every command, option and file format: [docs/usage.md](docs/usage.md).

## Documentation

| Document | Read it to learn |
| --- | --- |
| [docs/methodology.md](docs/methodology.md) | how each step works, **why** it is built that way, what it hands to the next |
| [docs/findings.md](docs/findings.md) | what was wrong with the first design, every experiment that tested it, what did not help, what GENEB does and does not show |
| [docs/reference-detectors.md](docs/reference-detectors.md) | what ships, the data, accuracy per held-out species and per scanned chromosome, which detector for which genome |
| [docs/encoders.md](docs/encoders.md) | the 24 encoders, their options, measured comparison, requirements, licences |
| [docs/usage.md](docs/usage.md) | commands, options, formats, HTTP and Python APIs |

## Development

```bash
pip install -e ".[dev,signal]"
ruff check .
pytest              # unit and end-to-end tests on synthetic data, no downloads
pytest -m slow      # validates every real encoder this machine can run
```

## Licence

Code: MIT ([LICENSE](LICENSE)). Model weights are downloaded from their
publishers under their own licences ([docs/encoders.md](docs/encoders.md));
detectors built on non-commercial weights inherit that restriction. The
reference detectors were derived from EPDnew, ChIP-Atlas, DANIO-CODE,
PlantDeepSEA and ENCODE data
([sources](docs/reference-detectors.md#data)); cite them when you publish
results obtained with the detectors.

## Contact

[GitHub Issues](https://github.com/chazhyseni/BRIDGE-LM/issues) or
chaz.hyseni@gmail.com.
