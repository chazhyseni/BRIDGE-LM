# BRIDGE-LM

**Find transcription start sites, accessible chromatin and candidate
enhancers in a genome for which no functional data exist.**

Mapping these elements normally takes CAGE, ATAC-seq or ChIP-seq experiments
on the species. BRIDGE-LM predicts them from the assembled genome instead. It
has learned what the elements look like in species where they have been
mapped, scores every 500 bp of your genome, and writes BED intervals and
score tracks that load into a genome browser.

| It predicts | Meaning | Trained on |
| --- | --- | --- |
| transcription start sites (promoters) | where transcripts begin | 19 species, animals to plants and yeasts |
| accessible chromatin | regions open in ATAC-seq or DNase-seq | 17 species |
| enhancer candidates | regions away from gene starts that chromatin assays mark as enhancer-like | 8 species |

## Installation

```bash
pip install "bridge-lm[models] @ git+https://github.com/chazhyseni/BRIDGE-LM"
bridge validate kmer kmer-bins      # checks the installation
```

Python 3.9 or later. The recommended detectors need a GPU; on one NVIDIA
L40S the three together take about 16 s per megabase. Without a GPU, install
without `[models]` and use the `-kmer` detectors.

## Quick start

**Scan a genome.** One detector per kind of element:

```bash
bridge scan --model promoter-generator-ft       --fasta genome.fa --out calls/promoter  --call-fraction 0.01 --bedgraph
bridge scan --model open_chromatin-generator-ft --fasta genome.fa --out calls/open      --call-fraction 0.05 --bedgraph
bridge scan --model enhancer-generator-ft       --fasta genome.fa --out calls/enhancer  --call-fraction 0.02 --bedgraph
```

Each run writes the called intervals as BED and the score of every window as
bedGraph. `--call-fraction` is the share of the genome to call; set it near
the share you expect the element to cover
([how to choose it](docs/usage.md#1-scan-a-genome-with-a-reference-detector)).

**Add gene models for better start sites.** Gene models can be predicted from
the same assembly, for example with
[Helixer](https://github.com/weberlab-hhu/Helixer), or taken from an
annotation you already have:

```bash
bridge combine --fasta genome.fa --genes helixer.gff3      --out calls/tss
bridge combine --fasta genome.fa --annotation genes.gff3   --out calls/tss
```

**Know a few dozen promoters of your species?** Adapt the detector to them:

```bash
bridge make-dataset --genome genome.fa --elements promoter=known.bed --window 500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
```

**Have mapped elements in related species?** Train a detector of your own and
test it on a species left out of training:

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data elements.tsv --val-species sorghum --test-species maize --prevalence 0.01 --out models/mine
```

All commands, options and file formats: [docs/usage.md](docs/usage.md).

## Which detector for which genome

| Your genome | Start sites | Accessible chromatin | Enhancer candidates |
| --- | --- | --- | --- |
| mammal | `promoter-generator-ft` | `open_chromatin-generator-borzoi` | `enhancer-generator-borzoi` |
| other vertebrate, invertebrate, plant, fungus | `bridge combine` with gene models; without them `promoter-generator-ft` | `open_chromatin-generator-ft` | `enhancer-generator-ft` |
| any, without a GPU | `promoter-kmer` | `open_chromatin-kmer` | `enhancer-kmer` |
| animal phylum with no species in training | `bridge combine` with gene models | not reliable: random-level in the one such species tested | untested |

`bridge detectors` lists all 25 detectors. What each one is and the evidence
behind this table:
[docs/reference-detectors.md](docs/reference-detectors.md#which-detector-for-which-genome).

## How it works

```mermaid
flowchart LR
    G[genome FASTA] --> D[detectors:<br/>start site, accessible chromatin,<br/>enhancer candidate]
    G --> H[gene predictor<br/>or existing annotation]
    D -->|score per 500 bp| S[bridge scan:<br/>BED calls and bedGraph tracks]
    D --> C[combiner]
    H -->|gene models| C
    C --> T[bridge combine:<br/>start-site calls and track]
```

1. **Detectors read the sequence.** A detector is a DNA language model
   (GENERator-v2, pre-trained on eukaryotic genomes) that has been fine-tuned
   to recognise one kind of element, using genomes of many species in which
   that element has been mapped. It gives every 500 bp window a score.
2. **Gene models say where genes are.** A promoter sits at the 5′ end of a
   gene, and genes can be predicted from sequence alone, so this information
   is available for any assembly.
3. **A combiner joins the two for start sites.** Each is incomplete alone:
   the detector does not know where genes are, and a predicted gene start
   lands in the same 500 bp window as the true start site for only 41–83% of
   start sites, depending on the species.

For mammals there are additional detectors that include Borzoi, a model
trained on human and mouse assay tracks.

The reasoning behind each step: [docs/methodology.md](docs/methodology.md).

## How accurate it is

Accuracy was measured on eleven species. The detectors and combiners of
BRIDGE-LM were never trained on the species they were tested on: for the
first eight species in the tables, the species was removed from training and
the models were retrained, and cattle, the sea anemone *Nematostella* and the
yeast *Candida* (marked †) were not in the training data at all.

Two models that BRIDGE-LM builds on were trained by others and are not
covered by this: Borzoi was trained on human and mouse assays, and the gene
predictor Helixer on annotations of all eleven species. Values that depend
on them are marked or discussed below.

In each genome, 20 to 45 Mb chosen at random (the whole genome for the two
yeasts) were cut into 500 bp windows, and each method ranked the windows. The
tables give **average precision** (AP): 1.0 means every window with a true
element is ranked above every window without one, and a random ranking scores
the share of windows that hold an element (column "Random").

**Transcription start sites**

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

"Predicted gene start" and "Annotated start" rank windows only by their
distance to the nearest gene start. The predicted genes come from Helixer,
which was trained on annotations of all eleven species, so the two columns
that use them may be better here than on a genome Helixer has not seen.

- The detector finds start sites from sequence alone in every species.
- Adding predicted gene models helps in most species: by 0.10 on average in
  the first eight and by 0.05 in the three marked †. It changed nothing in
  rat and budding yeast (within 0.01), and **in cattle it was worse than the
  detector alone** (0.47 against 0.57).
- If you already have an annotation, combining it with the detector is more
  accurate than the annotated start sites alone in all eleven species.

**Accessible chromatin and enhancer candidates, more than 1 kb from a gene start**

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

"Probe with track model" is a detector of the same design as the
`*-generator-borzoi` detectors, which also use Borzoi. ‡ Borzoi was
trained on human and mouse data, so these values overstate what to expect in
another mammal; rat and cattle are the fair test.

- Accessible chromatin is predicted well in some groups and not in others.
  *Arabidopsis* reaches 0.70. In the sea anemone, an animal phylum with no
  species in training, the prediction is no better than random, and in
  *Candida* plain G+C content ranks open regions better than the detector
  (0.59 against 0.44).
- In rat and cattle a detector that includes Borzoi does better for both
  kinds of element. Outside mammals it brings no clear gain.
- Enhancer candidates are ranked far above random in every species tested.

Full results with confidence intervals: [docs/results.md](docs/results.md).
How the test is set up: [docs/protocol.md](docs/protocol.md).

## What it cannot do

- **It does not predict enhancer activity.** Enhancer candidates are regions
  that look like enhancers in chromatin assays. On human and mouse sequences
  tested in transgenic mouse embryos (VISTA), the enhancer detector separates
  active from inactive sequences only weakly (area under the ROC curve 0.63,
  where 0.5 is random).
- **It does not know about cell types.** Every locus gets one score. Whether
  an element is active in a given tissue cannot be read from sequence alone.
- **Accuracy depends on the species.** Accessible chromatin failed in the sea
  anemone and in *Candida*. Check which training species are related to
  yours ([training data](docs/reference-detectors.md#training-data)), and
  treat predictions for a distant group with caution.
- **Adding gene models can hurt**, as it did in cattle. For a mammal, use the
  promoter detector alone.
- **The accuracy figures are agreement with assays**, which are themselves
  incomplete: a start site that is real but silent in the tissues assayed
  counts as an error.
- **Gene models were not tested on an unfamiliar genome.** Helixer, the gene
  predictor used in the tests, was itself trained on annotations of all
  eleven test species, so the benefit of predicted genes in a group Helixer
  has not seen is unknown.

## Documentation

| Document | Contents |
| --- | --- |
| [docs/usage.md](docs/usage.md) | commands, options, file formats, HTTP and Python APIs |
| [docs/reference-detectors.md](docs/reference-detectors.md) | the detectors and combiners, what each predicts, their training data |
| [docs/methodology.md](docs/methodology.md) | how each step works and why |
| [docs/results.md](docs/results.md) | accuracy per species, with confidence intervals |
| [docs/protocol.md](docs/protocol.md) | how accuracy is measured |
| [docs/design-evidence.md](docs/design-evidence.md) | measurements behind the design choices |
| [docs/encoders.md](docs/encoders.md) | the 24 sequence models that can be used, with requirements and licences |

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
