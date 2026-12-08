# BRIDGE-LM

**Find promoters and open chromatin in a genome that has no functional data,
from its DNA sequence alone, with accuracy measured on species left out of
detector training.**

BRIDGE-LM is for an assembled genome of a species on which nobody has run CAGE,
ATAC-seq or ChIP-seq, the assays that locate promoters and open chromatin. It
learns what such elements look like from species in which they have been mapped,
scans the new genome, and writes scored BED intervals: predicted promoters and
predicted open chromatin, from which candidate distal enhancers can be selected.

**Goal.** A bridge between DNA sequence models: for each prediction job, use the
models best suited to it, and combine them where together they find what none of
them finds alone. Which model, and which combination, is settled by measurement
on species left out of training, not by a leaderboard.

**Outcome.** Promoters transfer across eukaryotes; chromatin transfers within a
clade. Every figure below is for a species left out of training.

- **Promoters, ranking test.** When 1% of windows are promoters, the top-scoring
  1% of the fine-tuned detector were promoters in 65–79% of cases in seven
  vertebrates, 54–55% in two plants and 23–46% in two insects, a nematode and
  two yeasts. Chance is 1%. *Plasmodium* failed (8%).
- **Promoters, genome scans.** In 6 Mb of *Arabidopsis* and 6 Mb of fly, 71% and
  49% of the promoter calls were annotated promoters, and 79% and 73% of the
  annotated promoters were called.
- **Open chromatin, ranking test.** By the same measure (the share of the
  top-scoring 1% that is open chromatin when 1% of windows are): 39–48% in
  grasses when other grasses are in training, and 12–33% in the other species
  outside mammals. In mammals only a detector built on a model that was itself
  trained on mammalian chromatin tracks does well (42–58%).
- **Enhancers** are not told apart from other open chromatin by the shipped
  detectors, which were trained on labels with no evidence of enhancer
  function.
- **Combining models.** While the models were frozen, one probe on a language
  model joined with a track model beat both of its parts for promoters
  (zebrafish: 0.46 and 0.42 alone, 0.59 joined; maize: 0.19 and 0.19, 0.33
  joined), and it is the best shipped detector for mammalian open chromatin
  (0.42–0.58, against 0.18–0.22 for the language model alone). Once the language
  model is fine-tuned, averaging detectors adds little: its scores averaged with
  those of a track-model probe raised promoter precision in human, mouse and rat
  (0.70 → 0.78, resolved only for the three together) and lowered it in 11 of
  the other 12 species, and the mean of 11 detectors was far below the best
  single one. Only averages of scores and probes on joined representations were
  tested; training two models jointly was not. Each job is therefore given to
  the best-suited model, by feature and clade ([docs/findings.md
  §8](docs/findings.md#8-what-was-tried-and-did-not-help)).

These figures describe transfer to the species that were tested. They are not a
guarantee for a new genome, whose calls cannot be checked. What was wrong with
the first design, and what each correction bought, is in
[docs/findings.md](docs/findings.md).

**Measured since, on whole stretches of genome.** The figures above come from
windows drawn for a ranking test. The work in
[docs/results.md](docs/results.md) scores every 500 bp tile of megabase blocks
placed at random in eight genomes, under rules fixed beforehand
([docs/protocol.md](docs/protocol.md)). The measure is average precision
(AP): the mean, over the true elements, of the share of true elements among
the tiles scored at least as high. The eight are the species the methods
were developed on. The species set aside for a final test have not been
scored, so nothing below is a claim about a new genome yet, and the
combinations are scripts ([`scripts/lattice/`](scripts/lattice)), not
installed commands.

- **Sequence models and gene models together find transcription starts
  better than either alone.** With genes predicted from the assembly, AP rose
  over the predicted gene start in 7 of 8 species (mean +0.16) and over the
  best sequence model in all 8 (+0.14). With a curated annotation in place of
  predicted genes, the combination beat the annotation alone in 7 of 8
  (+0.13). The gene predictor had seen the annotation of all eight species.
- **Combining sequence models with each other still gains little:** +0.02
  for transcription starts, nothing for open chromatin away from genes.
- **Enhancer labels were part of the problem.** A probe trained on enhancer
  candidates from EnhancerAtlas 3.0 and the ENCODE registry, after the checks
  of [docs/results.md §2](docs/results.md#2-enhancer-labels), ranks candidate
  enhancers better than the same probe trained on the old labels (+0.11 AP).
  Candidates are intervals called from chromatin assays. Against enhancers
  tested in reporter assays every detector stays weak: an area under the ROC
  curve of 0.55–0.67 on VISTA, where 0.5 is random.

## What you can and cannot do with it

| Use | Verdict | Evidence, species held out of training |
| --- | --- | --- |
| promoters of a vertebrate or a plant | works, but an existing gene annotation does better (below) | scans: *Arabidopsis* 71% of calls right, 79% of promoters found; mouse 77% and 55% |
| promoters of an insect, nematode or yeast | a ranked list of candidates, not an annotation | fly scan: 49% of calls right, 73% of promoters found |
| open chromatin of a mammal | works, through Borzoi's training on human and mouse | mouse scan: 65% of calls right, 47% of regions found; rat, which Borzoi never saw: 46% and 36% |
| open chromatin of a grass | a ranking that is enriched when other grasses are in training; no grass was scanned | ranking test: 39–48% of the top-scoring 1% are open chromatin |
| open chromatin of a compact genome (*Arabidopsis*, fly) | a short list that is mostly right and misses most elements | *Arabidopsis* scan: 80% of calls right, 22% of regions found; fly: 57% and 22% |
| enhancers | does not work | fly scan: 5% of calls right; mouse: 27% at best |
| a clade with no annotated relative | does not work | *Plasmodium* promoters: 8% in the ranking test |

What the package is for, given that:

1. **Calling promoters** in a vertebrate or plant genome that has neither
   transcription-start data nor a gene annotation.
2. **Shortlisting regions for experiments.** In the ranking test the top
   promoter windows were 23 to 79 times richer in promoters than random windows
   (*Plasmodium* excepted), and the top open-chromatin windows 12 to 58 times.
3. **Training a detector for your own clade** when related species have
   annotations, and measuring it on a held-out species before relying on it.
   Relatives in training were the largest effect measured: adding three other
   grasses raised the average precision for open chromatin of a held-out grass
   from 0.03–0.08 to 0.21–0.46 (average precision summarises all thresholds, not
   only the top 1%; chance is again 0.01).
4. **Combining models for one job.** A window model can be joined with a dense
   model in one detector (`WINDOW+DENSE`), a cheap detector can screen for an
   expensive one (`--screen`), and the detector is chosen by feature and clade.
   Every model sits behind the same interface and goes through the same test, so
   a combination is compared with its parts on equal terms.

Two things to weigh against this:

- **In mammals the promoter detector adds little to base composition.** In the
  ranking test the fine-tuned detector reached 0.72 and a detector on 6-mer
  frequencies 0.51, and by AUROC G+C content alone does as well as the 6-mers.
  The gain over 6-mers is where composition fails: from 0.04 to 0.72 in
  zebrafish, 0.04 to 0.54 in *Arabidopsis*, 0.05 to 0.46 in fly.
- **A gene annotation gives better promoters.** In the three scanned regions,
  calling 250 bp either side of every annotated transcript start was right for
  65–82% of calls and found 80–100% of the reference promoters. The detector
  found 53–79% at similar or lower precision, and its calls away from annotated
  starts were almost all wrong (0 of 12 in mouse, 0 of 561 in fly, 6% of 207 in
  *Arabidopsis*). Two reservations: these annotations were built with transcript
  data from the species itself, which a new genome lacks, and the reference
  lists only promoters of annotated genes, so it cannot credit a promoter the
  annotation misses. Predicted gene models, and either kind of gene model
  combined with the sequence models, were measured later
  ([docs/results.md §5](docs/results.md#5-gene-models-as-a-second-kind-of-evidence)).
- **Open chromatin away from genes is where a detector adds something.** In
  mouse, calls away from annotated starts were right 61% of the time and held
  37% of all reference regions. In *Arabidopsis* and fly they held 5% and 15%,
  while annotated starts alone held 46% and 35% ([docs/findings.md
  §9](docs/findings.md#9-what-the-evaluation-hid)).
- **Projection from a related species was not compared:** carrying its elements
  over through a genome alignment.

## What is new here, and what is not

**Terms.** An *encoder* turns DNA into numbers that describe it: 6-mer counts,
or the internal representation of a DNA sequence model. A *probe* is the linear
model that turns those numbers into a score; with a *frozen* encoder the probe
is all that is trained. *Fine-tuning* also adjusts the encoder; the adjustments
are kept in a small *adapter* file (low-rank adaptation, LoRA). A *trunk* is the
body of a model that was trained to predict assay tracks (Enformer, Borzoi,
AlphaGenome), used here as an encoder. A *detector* is what is shipped and
scanned with: the encoder specification, the adapter if there is one, the probe,
and calling thresholds.

**Not new.** Training a linear classifier on a frozen DNA language model (the
protocol of GENEB and other benchmarks). Low-rank fine-tuning. The sequence
models themselves: GENERator, Nucleotide Transformer, Borzoi, AlphaGenome and
the others are used as released. Training regulatory classifiers on several
species and testing on one left out (Kaplow et al. 2022, among others). The
annotations: EPDnew, ChIP-Atlas, DANIO-CODE, PlantDeepSEA, ENCODE.

**What this adds.**

1. **One interface, so that models can be combined and compared.** 24 encoders
   sit behind it: 6-mer composition, DNA language models, the trunks of
   track-predicting models, and joined pairs of a window model and a dense
   model. 22 of them went through the same training and the same test: species
   held out of training, against ordinary genomic sequence, with elements as
   rare as they are in a genome. The detectors that ship were also run over
   chromosomes. Published benchmarks test each model within a task; they do not
   test transfer to an unprofiled species.
2. **A measured account of what makes transfer work**
   ([docs/findings.md](docs/findings.md)). Three changes raised accuracy on
   held-out species. Reading GENERator at a middle layer instead of its last
   raised the mean average precision for promoters from 0.32 to 0.46.
   Fine-tuning it, with that read-out, raised the mean precision of the top 1%
   from 0.38 for the first design to 0.53. Adding three related grasses to
   training raised the average precision for open chromatin of a held-out grass
   four- to eight-fold. A non-linear classifier, larger models and additional
   models did not help. The good vertebrate results of track-trained models were
   inherited from their training on human and mouse, and stop at the amniotes.
3. **Calling that survives a change of genome.** Thresholds are set on the
   genome being scanned, repeats can be left out, and every scan reports how
   much it called. Stored thresholds from another species called most of a fly
   chromosome arm.
4. **Reference detectors with their measured limits**, ready to run, chosen per
   clade, and adaptable to a few known elements of the target species.

## How it fits

BRIDGE-LM answers one question for genomes without assays: *where are the
regulatory elements of this genome?* Its output is BED intervals with scores.
Where assays exist, use them: a peak set from the species' own ATAC-seq is
better evidence than any call made here. The calls are candidates for what comes
next: choosing regions to test, to compare across species, or to analyse with
models of element activity.

| Step | Consumes | Writes | What the next step does with it |
| --- | --- | --- | --- |
| `bridge make-dataset` | genome FASTA, BED of known elements (any species that has them) | table of windows (500 bp throughout this work): positives, background, a chromosome split, the species name | training reads sequences and labels; the split, by chromosome or by whole species, decides what counts as unseen |
| `bridge finetune` *or* `bridge train` | the table, an encoder name | a detector directory: classifier weights, thresholds, held-out metrics, baseline comparison (and `adapter.npz` if fine-tuned) | the scan loads it by path or name |
| `bridge crossval` | the table, an encoder name | accuracy on each species when it is held out, from probes fitted for the purpose | tells you whether this encoder and these training species transfer, before you rely on a detector made from them |
| `bridge train --start-from` (optional) | a detector, a few labelled elements of the target genome | an adapted detector | scanned like any other |
| `bridge scan` | a detector, the target genome | BED/TSV/JSON of called elements, score tracks, the fraction of sequence called | downstream tools read the BED; `evaluate-calls` reads it for testing |
| `bridge evaluate-calls` | calls, a reference annotation (in a species that has one) | precision, recall, boundary error, what the unconfirmed calls are | the only numbers that describe a scan |

Why each step is built the way it is:
[docs/methodology.md](docs/methodology.md).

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

`bridge detectors` lists all 25 and what each is for. In a genome that is not a
training species, take the thresholds from the genome itself
(`--call-fraction`). The reasons, and candidate enhancers:
[docs/reference-detectors.md](docs/reference-detectors.md#which-detector-for-which-genome).

## Results

All numbers are for species held out of training ([per species, with AUROC and
average precision](docs/reference-detectors.md#per-held-out-species)).

**The ranking test.** Windows of a held-out species are scored, and the test
asks how many of the top-scoring 1% carry the feature when 1% of all windows do
(chance 0.01). The tables give the mean over the held-out species of a clade for
four detectors. `-kmer`: 6-mer composition. `-generator`: a probe on the frozen
language model (the first design). `-generator-borzoi`: the same joined with the
Borzoi trunk. `-generator-ft`: the language model fine-tuned.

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
Enhancers follow open chromatin at a lower level (mammals 0.37 with the Borzoi
trunk, 0.24 fine-tuned; elsewhere 0.16–0.17 fine-tuned).

**Scans.** Calls against the reference annotation of the scanned region. The
*Arabidopsis* and fly detectors are fine-tuned detectors trained without the
scanned species; `0.10` and `0.05` are the `--call-fraction` used ([what it
does](docs/usage.md#1-scan-a-genome-with-a-reference-detector)).

| Region scanned | Feature | Detector and thresholds | calls | precision | recall | base-pair precision | base rate |
| --- | --- | --- | --- | --- | --- | --- | --- |
| *Arabidopsis* chr 4, 6 Mb | promoters | fine-tuned, `0.10` | 1,432 | 0.71 | 0.79 | 0.64 | 0.11 |
| *Arabidopsis* chr 4, 6 Mb | open chromatin | fine-tuned, `0.05` | 677 | 0.80 | 0.22 | 0.67 | 0.19 |
| fly 2L, 6 Mb | promoters | fine-tuned, `0.10` | 1,240 | 0.49 | 0.73 | 0.45 | 0.08 |
| fly 2L, 6 Mb | open chromatin | fine-tuned, `0.05` | 580 | 0.57 | 0.22 | 0.42 | 0.07 |
| mouse chr 19, 14.6 Mb | promoters | `promoter-generator-ft`, stored threshold | 64 | 0.77 | 0.55 | 0.56 | 0.003 |
| mouse chr 19, 14.6 Mb | open chromatin | `open_chromatin-generator-borzoi`, stored threshold | 446 | 0.65 | 0.47 | 0.41 | 0.015 |

Precision is the share of calls that match a reference element; recall is the
share of reference elements that are called. Base-pair precision is the share of
called bases that lie inside reference elements, and the base rate is what
calling at random would give for it.

No detector was trained on windows of the species it scans here. The Borzoi
trunk, however, was trained on mouse chromatin tracks. On rat chromosome 20,
which it never saw, a Borzoi probe called 3,497 open regions at a precision of
0.46 and a recall of 0.36. For comparison, a 6-mer detector on the same
*Arabidopsis* region reached a base-pair precision of 0.20 for promoters and
0.30 for open chromatin.

## Limits

- **Distance from the training species decides.** *Plasmodium*, which has no
  relative among the training species, is not served. Open chromatin outside
  mammals and grasses is enriched but not delimited (a fifth of the reference
  recovered in fly and *Arabidopsis*). Birds, reptiles and amphibians have no
  chromatin data here at all.
- **Sequence only.** A locus gets one score for every cell type; activity that
  depends on cellular context cannot be predicted from this input.
- **Enhancers are not separable from other open chromatin** by these detectors
  (AUROC 0.65). Candidate enhancers are open-chromatin calls away from promoters
  ([docs/usage.md](docs/usage.md#candidate-enhancers)).
- **A reference is not the truth.** Precision is agreement with one annotation,
  and annotations are incomplete and assay-dependent.
- **Track-model detectors have seen human and mouse.** Their accuracy there is
  not accuracy on novel sequence.
- **Not compared with annotation- or alignment-based alternatives.** The 5′ ends
  of annotated genes, and elements projected from a related species through a
  genome alignment, were not measured against these detectors.
- Everything else: [docs/methodology.md
  §11](docs/methodology.md#11-limitations).

## Installation

```bash
pip install "bridge-lm @ git+https://github.com/chazhyseni/BRIDGE-LM"            # k-mer encoders, CPU
pip install "bridge-lm[models] @ git+https://github.com/chazhyseni/BRIDGE-LM"    # + PyTorch encoders
bridge validate kmer kmer-bins                                                    # check the installation
```

Python 3.9 or later.

## Quick start

Scan a genome with a reference detector; thresholds come from the genome itself:

```bash
bridge detectors
bridge scan --model promoter-generator-ft --fasta genome.fa --out calls/promoters \
    --call-fraction 0.01 --bedgraph
```

No GPU: `--model promoter-kmer --max-masked-fraction 0.5` (soft-masked FASTA; it
leaves out windows that are mostly repeat). Know a few dozen promoters of the
species? Adapt the detector first:

```bash
bridge make-dataset --genome genome.fa --elements promoter=known.bed --window 500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
```

Have labelled elements in related species? Train your own and measure it on a
species held out:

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
| [docs/protocol.md](docs/protocol.md) | the evaluation fixed for new work: tiers of input, targets, test lattice, sealed species, baselines, when a combination counts |
| [docs/results.md](docs/results.md) | what has been measured under that protocol: baselines, sequence models, gene models as a second kind of evidence, enhancer candidates, reporter-tested enhancers, what is and is not established |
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
PlantDeepSEA and ENCODE data ([sources](docs/reference-detectors.md#data)); cite
them when you publish results obtained with the detectors.

## Contact

[GitHub Issues](https://github.com/chazhyseni/BRIDGE-LM/issues) or
chaz.hyseni@gmail.com.
