# BRIDGE-LM

**Locate transcription start sites, accessible chromatin and candidate
enhancers in a genome that has no functional data, from its DNA sequence and
its gene models.**

BRIDGE-LM is for an assembled genome of a species on which nobody has run
CAGE, ATAC-seq or ChIP-seq, the assays that map these elements. It learns what
the elements look like from species in which they have been mapped, scores
every 500 bp of the new genome, and writes BED intervals and score tracks.

It joins three kinds of model, each for the job it does best:

- a **DNA language model**, fine-tuned once per kind of element on labelled
  genomes of up to 20 species, reads the sequence of each window;
- **gene models**, predicted from the same assembly or taken from an existing
  annotation, say where the window lies among genes;
- a **track model** trained on human and mouse assays adds what it knows
  about chromatin, for mammalian genomes.

Accuracy is measured on whole stretches of genome of species left out of
training, and on three further species that were set aside until every method
was fixed.

## What it predicts

| Element | A positive 500 bp window | Labelled species | Run |
| --- | --- | --- | --- |
| transcription start site (promoter) | holds a start site supported by mapped 5′ ends of transcripts | 20 (19 to fit, rat for thresholds): 15 from EPDnew, 5 yeasts from YeasTSS | `bridge scan --model promoter-generator-ft`, or `bridge combine` with gene models |
| accessible chromatin | lies in a region open in two or more ATAC-seq or DNase-seq experiments, or in the only experiment of a species that has one | 18 (17 to fit, rat for thresholds): animals, plants, yeast | `bridge scan --model open_chromatin-generator-ft` |
| enhancer candidate | lies away from gene starts in a region that chromatin assays mark as enhancer-like | 9 (8 to fit, rat for thresholds): ENCODE registry and EnhancerAtlas 3.0 | `bridge scan --model enhancer-generator-ft` |

An enhancer candidate is a region called from assays, not a sequence tested
for enhancer activity ([Limits](#limits)).

## How it works

```mermaid
flowchart LR
    G[genome FASTA] --> D[fine-tuned detectors:<br/>start site, accessible chromatin,<br/>enhancer candidate]
    G --> H[gene predictor<br/>or existing annotation]
    D -->|probability per 500 bp| S[bridge scan:<br/>calls and tracks]
    D --> C[combiner]
    H -->|gene models| C
    C --> T[bridge combine:<br/>start-site score per 500 bp]
    G --> B[track model Borzoi,<br/>joined with the language model]
    B -->|mammals: distal elements| S
```

| Term | Meaning |
| --- | --- |
| encoder | a model that turns a stretch of DNA into a vector of numbers; here mostly GENERator-v2, a DNA language model pre-trained on eukaryotic genomes |
| fine-tuning | adjusting the encoder to one kind of element with a small set of added weights (an *adapter*, 5 MB) |
| probe | a linear model fitted on the output of an encoder; with a frozen encoder it is the only part that is trained |
| detector | an encoder, a probe on its output, and thresholds; it scores a window for one kind of element. A fine-tuned detector also holds an adapter |
| gene models | the positions of genes, exons and coding sequence on the genome, from a predictor such as Helixer or from an annotation |
| combiner | gradient-boosted trees that join detector scores with gene models into one score per window |
| tile | one of the non-overlapping 500 bp windows that cover a genome; the unit of the evaluation and of `bridge combine` |

1. **Detectors.** The three `*-generator-ft` detectors are the language
   model fine-tuned on labelled tiles of many species. Fine-tuning, the layer
   that is read, and the training species were each chosen by measurement
   ([docs/design-evidence.md](docs/design-evidence.md)). The other 22
   detectors are probes on frozen encoders, among them the track model.
2. **Gene models.** A promoter lies at the 5′ end of a gene. A gene predictor
   finds genes from sequence alone, so this evidence exists for any assembly.
3. **Combiner.** For start sites, detector scores and gene models are joined.
   Neither is enough alone: the detector does not know where genes are, and
   the predicted 5′ end of a gene falls in the same tile as a mapped start
   site for only 41–83% of the start sites, depending on the species.

Why each step is built the way it is:
[docs/methodology.md](docs/methodology.md).

## Accuracy

Every figure is for a species that the detectors and combiners were not trained
on; two models trained by others have seen some of the species
([Limits](#limits)). The measure is **average precision** (AP) over all tiles
of 20 to 45 randomly placed megabases per genome (the whole genome for the two
yeasts), with the genome's own share of positive tiles: 1 is a perfect ranking,
and a random ranking scores the share of positive tiles (column "random").
Protocol: [docs/protocol.md](docs/protocol.md). All results with intervals:
[docs/results.md](docs/results.md).

**Transcription start sites.**

| Species | Random | Detector | Predicted gene start | Detector and predicted genes | Annotated start | Detector and annotation |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.005 | 0.56 | 0.46 | 0.63 | 0.50 | 0.69 |
| mouse | 0.004 | 0.56 | 0.30 | 0.59 | 0.54 | 0.75 |
| rat | 0.002 | 0.57 | 0.31 | 0.57 | 0.52 | 0.68 |
| zebrafish | 0.004 | 0.27 | 0.17 | 0.40 | 0.39 | 0.50 |
| fly | 0.057 | 0.49 | 0.70 | 0.80 | 0.81 | 0.85 |
| worm | 0.036 | 0.18 | 0.13 | 0.28 | 0.12 | 0.25 |
| *Arabidopsis* | 0.114 | 0.72 | 0.75 | 0.85 | 0.59 | 0.83 |
| budding yeast | 0.233 | 0.85 | 0.77 | 0.84 | 0.81 | 0.88 |
| cattle † | 0.002 | 0.57 | 0.30 | 0.47 | 0.22 | 0.53 |
| *Nematostella* † | 0.013 | 0.29 | 0.21 | 0.48 | 0.30 | 0.61 |
| *Candida* † | 0.242 | 0.82 | 0.78 | 0.88 | 0.81 | 0.88 |

The first eight species were each held out of training in turn. The three
marked † were sealed: no model was run on them until the methods were fixed,
and they were scored once, with the models that ship.

- The detector finds start sites far above chance in every species, from
  sequence alone.
- Joining it with predicted gene models raised AP by 0.095 on average over
  the development species (95% interval 0.085–0.106), with a resolved gain in
  six of them and a loss of 0.01 in budding yeast. Over the sealed species
  the mean gain is 0.049 (0.023–0.075), which meets the criterion fixed in
  advance. **In cattle the combination was worse than the detector alone**
  (−0.10, interval −0.16 to −0.04).
- With an existing annotation in place of predicted genes, the combination
  beats the annotated start sites themselves in all eleven species (sealed
  mean +0.23, interval 0.21–0.26).

**Accessible chromatin and enhancer candidates, away from gene starts.**

| Species | Accessible: random | detector | probe with track model | Enhancer candidates: random | detector | probe with track model |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.020 | 0.24 | 0.58 ‡ | 0.228 | 0.65 | 0.53 ‡ |
| mouse | 0.009 | 0.31 | 0.61 ‡ | 0.049 | 0.47 | 0.46 ‡ |
| rat | 0.015 | 0.22 | 0.38 | 0.040 | 0.21 | 0.41 |
| zebrafish | 0.086 | 0.29 | 0.19 | 0.039 | 0.20 | 0.22 |
| fly | 0.038 | 0.31 | 0.15 | 0.528 | 0.85 | 0.69 |
| worm | 0.023 | 0.32 | 0.27 | 0.220 | 0.59 | 0.37 |
| *Arabidopsis* | 0.110 | 0.70 | 0.32 | 0.030 | 0.20 | 0.12 |
| budding yeast | 0.012 | 0.32 | 0.19 | – | – | – |
| cattle † | 0.005 | 0.24 | 0.30 | 0.006 | 0.16 | 0.32 |
| *Nematostella* † | 0.022 | 0.03 | 0.03 | – | – | – |
| *Candida* † | 0.168 | 0.44 | 0.46 | – | – | – |

- Accessible chromatin is uneven across clades. *Arabidopsis*, with a
  crucifer and three other dicots in training, reaches 0.70. In the sea
  anemone, whose phylum has no training species, the detector is at the
  random level (0.03 against 0.02), and in *Candida* G+C content alone ranks
  open regions better than the detector (0.59 against 0.44).
- In mammals, a probe that joins the language model with the Borzoi track
  model is better for distal elements in rat and cattle, the two mammals
  whose data Borzoi never saw (the difference for accessible chromatin in
  cattle is within its interval). Detectors on the same two encoders ship as
  `*-generator-borzoi`; the probes of this table were trained for the test,
  with the scored species left out. ‡ Borzoi was trained on human and mouse
  assays, so those four figures are not a test of transfer.
- Enhancer candidates are ranked well above chance, but candidates are not
  tested enhancers (next section).

## Limits

- **Enhancer activity is not predicted.** On human and mouse sequences tested
  in mouse embryos (VISTA), the enhancer detector separates active from
  inactive ones with an area under the ROC curve of 0.63, where 0.5 is
  random; no model tested here exceeds 0.67
  ([docs/results.md §6](docs/results.md#6-reporter-tested-sequences)).
- **Accessible chromatin does not transfer everywhere.** It was at the random
  level in the sea anemone and below G+C content in *Candida*. Which
  training species are related to a new genome is listed in
  [docs/reference-detectors.md](docs/reference-detectors.md#training-data);
  relatedness alone did not guarantee transfer (*Candida* has yeasts in
  training).
- **The combination can lose.** It lowered AP in cattle, whose start sites
  were mapped in liver only. Whether the single tissue explains the loss was
  not tested.
- **Sequence only.** A locus gets one score for every cell type; activity that
  depends on cellular context cannot be predicted from this input.
- **A reference is not the truth.** AP is agreement with one set of assays,
  which is incomplete and tissue-dependent.
- **Models trained by others have seen some of the test species.** Borzoi was
  trained on human and mouse assays, and the gene predictor Helixer on the
  annotations of many species, including all eleven scored here. Its gene
  models are therefore not a test of gene prediction in a new clade
  ([docs/results.md §8](docs/results.md#8-exposure)).
- **One run each.** Each fine-tuned detector was trained once, so the effect
  of the training seed is not measured.

## Installation

```bash
pip install "bridge-lm @ git+https://github.com/chazhyseni/BRIDGE-LM"            # k-mer encoders, CPU
pip install "bridge-lm[models] @ git+https://github.com/chazhyseni/BRIDGE-LM"    # + PyTorch encoders
bridge validate kmer kmer-bins                                                    # check the installation
```

Python 3.9 or later. The fine-tuned detectors are practical on a GPU: the
three together take about 16 s per megabase on one NVIDIA L40S.

## Quick start

Scan a genome with a detector; thresholds come from the genome itself:

```bash
bridge detectors
bridge scan --model promoter-generator-ft --fasta genome.fa --out calls/promoters \
    --call-fraction 0.01 --bedgraph
```

Add gene models for start sites, predicted from the assembly (for example
with [Helixer](https://github.com/weberlab-hhu/Helixer)) or from an existing
annotation:

```bash
bridge combine --fasta genome.fa --genes helixer.gff3 --out calls/tss
bridge combine --fasta genome.fa --annotation annotation.gff3 --out calls/tss
```

Know a few dozen promoters of the species? Adapt the detector to them first:

```bash
bridge make-dataset --genome genome.fa --elements promoter=known.bed --window 500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
```

Have labelled elements in related species? Train your own detector and
measure it on a species held out:

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data elements.tsv --val-species sorghum --test-species maize --prevalence 0.01 --out models/mine
bridge scan --model models/mine --fasta genome.fa --out calls/mine --call-fraction 0.05
```

Every command, option and file format: [docs/usage.md](docs/usage.md).

## Which detector for which genome

| Your genome | Start sites | Accessible chromatin | Enhancer candidates |
| --- | --- | --- | --- |
| mammal | `promoter-generator-ft` | `open_chromatin-generator-borzoi` | `enhancer-generator-borzoi` |
| other vertebrate, invertebrate, plant, fungus | `bridge combine` with gene models; without them `promoter-generator-ft` | `open_chromatin-generator-ft` | `enhancer-generator-ft` |
| any, without a GPU | `promoter-kmer` | `open_chromatin-kmer` | `enhancer-kmer` |
| phylum absent from the training species | `bridge combine` with gene models | at the random level in the one such species tested | not tested |

The evidence for each row, and all 25 detectors:
[docs/reference-detectors.md](docs/reference-detectors.md#which-detector-for-which-genome).

## Documentation

| Document | Read it to learn |
| --- | --- |
| [docs/usage.md](docs/usage.md) | commands, options, file formats, HTTP and Python APIs |
| [docs/methodology.md](docs/methodology.md) | how each step works, why it is built that way, what it hands to the next |
| [docs/reference-detectors.md](docs/reference-detectors.md) | what ships, what each detector predicts, the training data, which detector for which genome |
| [docs/protocol.md](docs/protocol.md) | how accuracy is measured: inputs allowed, labels, test genomes, sealed species, baselines |
| [docs/results.md](docs/results.md) | the measured accuracy, per species and with intervals, and how to reproduce it |
| [docs/design-evidence.md](docs/design-evidence.md) | the measurements behind each design choice |
| [docs/encoders.md](docs/encoders.md) | the 24 encoders, their options, requirements and licences |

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
reference detectors were derived from public data
([sources](docs/reference-detectors.md#training-data)); cite the sources when
you publish results obtained with the detectors.

## Contact

[GitHub Issues](https://github.com/chazhyseni/BRIDGE-LM/issues) or
chaz.hyseni@gmail.com.
