# BRIDGE-LM

**Find transcription start sites, accessible chromatin and candidate enhancers in a genome for which no functional data exist.**

Mapping these elements normally takes experiments on the species: CAGE for transcription starts, ATAC-seq for accessible chromatin, ChIP-seq for enhancer marks. BRIDGE-LM predicts them from the assembled genome instead. It has learned what the elements look like in species where they have been mapped, scores every 500 bp of your genome, and writes BED intervals and score tracks that load into a genome browser.

| It predicts | Meaning | Fine-tuned detector trained on |
| --- | --- | --- |
| transcription start sites (promoters) | where transcripts begin | 19 species, animals to plants and yeasts |
| accessible chromatin | regions open in ATAC-seq or DNase-seq | 17 species |
| enhancer candidates | regions away from gene starts that chromatin assays mark as enhancer-like | 8 species |

## Installation

```bash
pip install "bridge-lm[models] @ git+https://github.com/chazhyseni/BRIDGE-LM"
bridge validate kmer kmer-bins      # checks the installation
```

Python 3.9 or later. The recommended detectors need a GPU; on one NVIDIA A100 the three together take about 40 s per megabase. Without a GPU, install without `[models]` and use the `-kmer` detectors.

## Quick start

**Scan a genome.** One detector per kind of element:

```bash
bridge scan --model promoter-generator-ft       --fasta genome.fa --out calls/promoter  --call-fraction 0.01 --bedgraph
bridge scan --model open_chromatin-generator-ft --fasta genome.fa --out calls/open      --call-fraction 0.05 --bedgraph
bridge scan --model enhancer-generator-ft       --fasta genome.fa --out calls/enhancer  --call-fraction 0.02 --bedgraph
```

Each run writes the called intervals as BED and the score along the genome as bedGraph. `--call-fraction` sets the score threshold so that about this share of windows passes; set it near the share of the genome you expect the element to cover ([how to choose it](docs/usage.md#scan-a-genome)).

**Have an annotation? Add it for better start sites.** Joined with a curated annotation the detector finds start sites more accurately on average. Gene models predicted from the sequence, for example by [Helixer](https://github.com/weberlab-hhu/Helixer), add little on average and helped most in species far from every training species ([when to use which](#how-accurate-it-is)):

```bash
bridge combine --fasta genome.fa --annotation genes.gff3   --out calls/tss
bridge combine --fasta genome.fa --genes helixer.gff3      --out calls/tss
```

**Know a few dozen promoters of your species?** Adapt the detector to them:

```bash
bridge make-dataset --genome genome.fa --elements promoter=known.bed --window 500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
```

`--ratio 3` draws three background windows for each promoter window.

**Have mapped elements in related species?** Train a detector of your own and test it on a species left out of training:

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data elements.tsv --val-species sorghum --test-species maize --prevalence 0.01 --out models/mine
```

`--prevalence 0.01` sets the calling thresholds for a genome in which 1% of windows hold the element.

All commands, options and file formats: [docs/usage.md](docs/usage.md).

## Which detector for which genome

| Your genome | Start sites | Accessible chromatin | Enhancer candidates |
| --- | --- | --- | --- |
| mammal | `promoter-generator-ft` | `open_chromatin-generator-borzoi` | `enhancer-generator-borzoi`; in human and mouse, `enhancer-generator-ft` |
| other vertebrate, invertebrate, plant, fungus | `promoter-generator-ft`; with an annotation, `bridge combine` | `open_chromatin-generator-ft` | `enhancer-generator-ft` |
| any, without a GPU | `promoter-kmer` | `open_chromatin-kmer` | `enhancer-kmer` |
| animal phylum with no species in training | `bridge combine` with predicted gene models or an annotation | not reliable: random-level in the one such species tested | untested |

`bridge detectors` lists all 25 detectors. What each one is and the evidence behind this table: [docs/reference-detectors.md](docs/reference-detectors.md#which-detector-for-which-genome).

## How it works

![A genome is read by three sequence detectors and, for start sites, joined with gene models by a combiner; bridge scan and bridge combine write BED and bedGraph files](docs/figures/overview.svg)

1. **Detectors read the sequence.** A fine-tuned detector starts from a DNA language model (GENERator-v2), which was pre-trained on eukaryotic genome sequence without experimental labels. Fine-tuning then teaches it to recognise one kind of element, using genomes of many species in which that element has been mapped. It gives every 500 bp window a score, reading the window together with the 500 bp on either side of it.
2. **Gene models say where genes are.** A promoter sits at the 5′ end of a gene, and genes can be predicted from sequence alone, so this information is available for any assembly.
3. **A combiner joins the two for start sites.** A predicted gene start lands in the same 500 bp window as the true start site for only 41–83% of start sites, depending on the species, so gene models alone are far less accurate than the detector. Joined with it, an existing annotation improves the result on average; predicted genes do so only in some species.

The figure below shows the detector, the gene models and the combiner on real data: 80 kb of the fruit fly genome, scored by models trained without fly. The grey bands mark the windows that hold a start site mapped by experiment.

![Four tracks over 80 kb of fly chromosome X: mapped start sites, predicted genes, the score of the sequence detector, and the score of the detector joined with the gene models](docs/figures/example-locus.svg)

1. The detector scores a true start site low. A predicted gene begins there, and the combination raises it.
2. The detector scores a window highly where no gene begins. The combination lowers it.
3. A mapped start site lies inside a predicted gene, far from any predicted gene start. Neither method finds it.
4. A gene is predicted to begin where no start site was mapped. Both score it highly, which counts as an error in the tests.

This stretch was picked because the average precision of the detector and of the combiner on it is close to their average precision over all the fly test windows, not because it looks good.

For mammals there are additional detectors that include Borzoi, a model trained on human and mouse assay tracks. How each step works and why: [docs/methodology.md](docs/methodology.md).

## How accurate it is

**In human, 1 window in 185 holds a transcription start site. Of the windows the detector ranks highest, 62 in 100 do.** The detector had never seen a human sequence with a label: accuracy was measured in fourteen species, and never in a species the detector was trained on.

**How to read the table.** Say a genome has 500 mapped start sites. Take the 500 windows the detector scores highest. A cell gives the share of those windows that hold a mapped start site, and in brackets the share that a random pick would give. The same share of all mapped start sites is found. "Mapped" means found by experiment in that species (CAGE, ATAC-seq or DNase-seq, chromatin marks), and "distal" means more than 1 kb from every gene start.

| Species | Start sites | Start sites, with an annotation | Accessible chromatin, distal | Enhancer candidates, distal |
| --- | --- | --- | --- | --- |
| **Left out of training, one species at a time** | | | | |
| human | 62% (0.5%) | 72% | 32% (2.0%) | 49% (23%) |
| mouse | 63% (0.4%) | 73% | 40% (0.9%) | 51% (4.9%) |
| rat | 64% (0.2%) | 73% | 32% (1.5%) | 34% (4.0%) |
| zebrafish | 48% (0.4%) | 57% | 52% (8.6%) | 38% (3.9%) |
| fruit fly | 70% (5.7%) | 81% | 41% (3.8%) | 71% (53%) |
| nematode worm | 34% (3.6%) | 37% | 41% (2.3%) | 71% (22%) |
| *Arabidopsis* | 84% (11%) | 82% | 70% (11%) | 51% (3.0%) |
| budding yeast | 87% (23%) | 87% | 28% (1.2%) | no data |
| **Never in training** | | | | |
| cattle | 63% (0.2%) | 67% | 33% (0.5%) | 28% (0.6%) |
| sea anemone | 54% (1.3%) | 65% | 2.2% (2.2%) | no data |
| *Candida* yeast | 87% (24%) | 86% | 43% (17%) | no data |
| **Never in training, and new to the pre-trained models** | | | | |
| marine annelid | 66% (5.7%) | 76% | 12% (0.5%) | no data |
| tunicate | 43% (6.8%) | 56% | 27% (9.1%) | no data |
| green alga | 30% (2.3%) | 43% | no data | no data |

The three groups differ in how strict the test is. A species in the first group was removed from training and the detector retrained without it. The species in the second group never supplied training data. Those in the third are, in addition, absent from the data of the language model and of the gene predictor that BRIDGE-LM builds on.

![Bar chart, per species, of the share of top-ranked windows that hold a true transcription start site: the detector alone, joined with predicted gene models, and joined with an existing annotation, with the share expected from a random ranking marked](docs/figures/accuracy-start-sites.svg)

**Start sites are found in every species tested**, at 4 to 350 times the random share. The weakest results are the green alga (30%, random 2.3%) and the nematode worm (34%, random 3.6%).

- **If you have an annotation, combine it with the detector.** This raises the share in eleven of the fourteen species, for example from 54% to 65% in the sea anemone and from 30% to 43% in the alga. In *Arabidopsis* and the two yeasts, where the detector alone reaches 84% or more, it changes the share by 2 points or less. The combination also beats the start sites of the annotation used on their own in thirteen of the fourteen species: on their own they give 22% in cattle and 14% in the worm.
- **If you do not, use the detector alone.** Gene models predicted from the sequence by Helixer move the share by a few points in either direction: up 7 points in the fruit fly and the alga, down 3 points in the two yeasts.

![Bar charts, per species, of the share of top-ranked windows that hold accessible chromatin or an enhancer candidate more than 1 kb from a gene start: the detector beside the G+C content of the window, with the share expected from a random ranking marked](docs/figures/accuracy-distal.svg)

**Accessible chromatin and enhancer candidates away from gene starts are harder**, because they are rare and vary between tissues. The detector still finds accessible chromatin at 3 to 62 times the random share in twelve of the thirteen species with data.

- **Many of the other top-ranked windows are regulatory too.** In human, 32% of the top-ranked windows are mapped as accessible, and 57% are mapped as accessible chromatin, a start site or an enhancer candidate.
- **What it misses are elements active in few tissues.** In rat the detector finds 23% of the enhancer candidates recorded in two tissues or cell types and 70% of those recorded in five or more. One score per window cannot say in which tissue an element is active.
- **In a mammal, add Borzoi.** Borzoi is a model trained to predict thousands of human and mouse assay tracks. The `*-generator-borzoi` detectors read the sequence with Borzoi as well as with the language model. In rat, which Borzoi was not trained on, this pairing reached 41% for accessible chromatin and 44% for enhancer candidates, against 32% and 34% for the fine-tuned detectors. In cattle it reached 35% and 37%, against 33% and 28%. These values are not measurements of the bundled files: the tested pairing was refitted without the test species and reads the language model at layer 13, where the bundled detectors read its final layer. A Borzoi probe without the language model reached the same four values to within one point, so the gain comes from Borzoi. For enhancer candidates in human and mouse the two are within 5 points of each other, so keep the fine-tuned detector there.
- **Where it fails.** In the sea anemone the detector does no better than a random pick for accessible chromatin (2.2% against 2.2%). In *Candida* and the tunicate it finds accessible chromatin, but the G+C content of the window alone does better (60% against 43%, and 31% against 27%). All three are far from every training species.

Every result with its 95% interval, the comparisons behind these statements, and the same results as average precision: [docs/results.md](docs/results.md).

## What it cannot do

- **It does not predict enhancer activity.** Enhancer candidates are regions that look like enhancers in chromatin assays. On sequences tested in transgenic mouse embryos the enhancer detector separates active from inactive ones only weakly: an active sequence outranks an inactive one 62 to 64% of the time, where 50% is random ([results](docs/results.md#7-enhancer-activity)).
- **It does not know about cell types.** Every window gets one score. Whether an element is active in a given tissue cannot be read from it.
- **Accuracy depends on how close your species is to the training species.** Check which were used ([training data](docs/reference-detectors.md#training-data)), and treat predictions for a distant group with caution, above all for accessible chromatin.
- **The accuracy figures are agreement with assays**, which are themselves incomplete: an element that is real but silent in the tissues assayed counts as an error.
- **On genomes new to every model, only start sites are well tested.** Two of the three such species have accessible-chromatin data, and the detector was weak in both. Enhancer candidates were not tested in such a species ([what was tested](docs/results.md#1-what-was-tested)).

## Documentation

| Document | Contents |
| --- | --- |
| [docs/usage.md](docs/usage.md) | commands, options, file formats, HTTP and Python APIs |
| [docs/reference-detectors.md](docs/reference-detectors.md) | the detectors and combiners, what each predicts, their training data |
| [docs/methodology.md](docs/methodology.md) | how each step works |
| [docs/results.md](docs/results.md) | how accurate the tool is, by question, with every species and confidence intervals |
| [docs/checks.md](docs/checks.md) | five checks on those results: training seed, the cattle reference, another gene predictor, regions Borzoi was not trained on, AlphaGenome's organism setting |
| [docs/glossary.md](docs/glossary.md) | every term used in these documents |
| [docs/protocol.md](docs/protocol.md) | how accuracy was tested: species, labels, splits, measures, scripts |
| [docs/design-evidence.md](docs/design-evidence.md) | why each design choice was made, with the measurements |
| [docs/encoders.md](docs/encoders.md) | the 24 sequence models that can be used, with requirements and licences |
| [docs/probe-results.md](docs/probe-results.md) | ranking tests and chromosome scans of the bundled probes |
| [docs/encoder-benchmark.md](docs/encoder-benchmark.md) | twenty encoders (nineteen single models and the GENERator-v2 with Borzoi combination) compared as frozen probes |

## Development

```bash
pip install -e ".[dev,signal]"
ruff check .
pytest              # unit and end-to-end tests on synthetic data, no downloads
pytest -m slow      # validates every real encoder this machine can run
```

## Licence

Code: MIT ([LICENSE](LICENSE)). Model weights are downloaded from their publishers under their own licences ([docs/encoders.md](docs/encoders.md)); detectors built on non-commercial weights inherit that restriction. The bundled detectors were derived from public data ([sources](docs/reference-detectors.md#training-data)); cite the sources when you publish results obtained with the detectors.

## Contact

[GitHub Issues](https://github.com/chazhyseni/BRIDGE-LM/issues) or chaz.hyseni@gmail.com.
