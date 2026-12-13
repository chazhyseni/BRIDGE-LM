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

Accuracy was measured on fourteen species, and no detector or combiner was tested on a species it was trained on. In each genome, 500 bp windows were ranked by each method and compared with elements mapped by experiment.

- **Leave-one-out species** (eight): each was removed from training in turn and the models were retrained.
- **Independent test species** (three: cattle, a sea anemone, the yeast *Candida*): never in the training of a detector or combiner.
- **Species absent from pre-training** (three: an annelid, a tunicate, a green alga): also new to the language model and the gene predictor that BRIDGE-LM builds on.

The table gives **average precision**: 1 means every window with a true element is ranked above every window without one, and a random ranking scores the share of windows that hold an element. Distal means more than 1 kb from every gene start. Where a cell lists single species, the order is cattle, sea anemone, *Candida*, and annelid, tunicate, green alga.

| Element | Random | Leave-one-out species | Independent test species | Species absent from pre-training |
| --- | --- | --- | --- | --- |
| start sites, detector | 0.002–0.24 | mean 0.66 | mean 0.71 | 0.73, 0.41, 0.22 |
| start sites, detector with an annotation | 0.002–0.24 | mean 0.72 | mean 0.78 | 0.83, 0.56, 0.41 |
| accessible chromatin, distal | 0.005–0.17 | mean 0.40 | 0.29, 0.03, 0.46 | 0.06, 0.24 (no data for the alga) |
| enhancer candidates, distal | 0.006–0.53 | 0.30–0.76 | 0.22 (cattle) | not measured |

![Bar chart of average precision for transcription start sites in fourteen species: the sequence detector alone, joined with predicted gene models, and joined with an existing annotation, with the random level marked](docs/figures/accuracy-start-sites.svg)

**Start sites** are found from sequence alone in all fourteen species. The detector is weakest in the alga (0.22, where random is 0.02), whose nearest training species are flowering plants.

- **With an annotation, combine it with the detector.** The combination is more accurate than the annotated start sites alone in all fourteen species, and more accurate than the detector alone by 0.06 to 0.15 on average.
- **Without one, use the detector alone in most genomes.** Predicted gene models add about 0.01 on average in the eleven species the gene predictor had seen. They helped in the sea anemone (0.50 to 0.59) and the alga (0.22 to 0.34), and they hurt in cattle (0.70 to 0.66). Use gene models that include untranslated regions.

![Bar charts of average precision for accessible chromatin and enhancer candidates more than 1 kb from a gene start: G+C content alone, the sequence detector, and a probe that adds the Borzoi track model, with the random level marked](docs/figures/accuracy-distal.svg)

**Accessible chromatin and enhancer candidates more than 1 kb from a gene start** (distal) are harder, and the average precision is lower.

- **A low average precision still means strong enrichment.** These elements are rare. In cattle 0.5% of windows are accessible, and of the detector's top-ranked windows 33% are, sixty times the random share. In most species, though, more than half of the top-ranked windows are not labelled.
- **What it misses are elements seen in few tissues.** In rat the detector finds 23% of the enhancer candidates recorded in two tissues or cell types and 70% of those recorded in five or more. One score per window cannot say in which tissue an element is active.
- **In a mammal, use the detectors that add Borzoi** (`*-generator-borzoi`), except for enhancer candidates in human and mouse. The evidence comes from probes that join the same two encoders (purple bars), not from the bundled files. In rat, a mammal Borzoi was not trained on, probes that join the same two encoders reach 0.38 for accessible chromatin and 0.41 for enhancer candidates, against 0.28 and 0.30 for the fine-tuned detectors. In cattle they are level for accessible chromatin and 0.10 higher for enhancer candidates. Borzoi was trained on human and mouse, so its values for those two species (hatched bars) do not show what to expect in another mammal. For enhancer candidates in human and mouse the fine-tuned detector is as accurate or better (0.52 against 0.53 in human, 0.53 against 0.46 in mouse).
- **In a clade with no species in training, do not rely on it.** In the sea anemone accessible chromatin is ranked close to random, and in *Candida* and the tunicate plain G+C content does better than the detector.

Every result, with confidence intervals and the comparisons behind these statements: [docs/results.md](docs/results.md).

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
