# BRIDGE-LM

**Find transcription start sites, accessible chromatin and enhancer candidates in a genome for which no functional data exist.**

Mapping these elements normally takes experiments on the species: CAGE for transcription starts, ATAC-seq for accessible chromatin, ChIP-seq for enhancer marks. BRIDGE-LM predicts assay labels from the assembled genome instead. It has learned from species where the elements have been mapped, scores 500 bp windows, and writes BED intervals and score tracks that load into a genome browser. Transfer accuracy is measured only in the species and scoring settings [below](#how-accurate-it-is).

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

Python 3.9 or later. A GPU is recommended for the learned encoders. Without one, install without `[models]` and use the `-kmer` composition baselines; their accuracy on an arbitrary new genome is not measured. [Compute requirements](docs/usage.md#compute-requirements) distinguish measured tile-scoring time from scan time.

## Quick start

**Scan a genome.** One detector per kind of element:

```bash
bridge scan --model promoter-generator-ft       --fasta genome.fa --out calls/promoter  --call-fraction 0.01 --bedgraph
bridge scan --model open_chromatin-generator-ft --fasta genome.fa --out calls/open      --call-fraction 0.05 --bedgraph
bridge scan --model enhancer-generator-ft       --fasta genome.fa --out calls/enhancer  --call-fraction 0.02 --bedgraph
```

Each run writes the called intervals as BED and the score along the genome as bedGraph. `--call-fraction` sets the score threshold so that about this share of windows passes; set it near the share of the genome you expect the element to cover ([how to choose it](docs/usage.md#scan-a-genome)).

**Have an annotation? Compare a start-site combiner.** In the [genome-tile tests below](#how-accurate-it-is), joining detector scores with an annotation improved average precision on average. Gene models predicted from sequence, for example by [Helixer](https://github.com/weberlab-hhu/Helixer), did not give a resolved mean gain on the three independent test species. These tests do not measure the merged calls from the commands below.

```bash
bridge combine --fasta genome.fa --annotation genes.gff3   --out calls/tss
bridge combine --fasta genome.fa --genes helixer.gff3      --out calls/tss
```

**Know promoters of your species?** Adapt the detector's probe to them and evaluate on separate chromosomes. For the bundled detector, include its 500 bp flanks in each training sequence:

```bash
bridge make-dataset --genome genome.fa --elements promoter=known.bed --window 1500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
```

`--ratio 3` requests three background windows for each promoter window. The 1500 bp inputs preserve the detector's central 500 bp scoring window and two 500 bp flanks. The published few-label adaptation results used different, frozen probes, not this bundled fine-tuned detector ([scope](docs/usage.md#adapt-a-detector)).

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
| mammal | `promoter-generator-ft` | `open_chromatin-generator-ft` | `enhancer-generator-ft` |
| zebrafish, fruit fly, nematode worm, *Arabidopsis* | `promoter-generator-ft` | `open_chromatin-generator-ft` | `enhancer-generator-ft` |
| tested yeasts, sea anemone, marine annelid, tunicate, green alga | `promoter-generator-ft` | `open_chromatin-generator-ft` where data exist; see failures below | not measured |
| other genome | the fine-tuned detectors are transfer candidates, not a measured recommendation for this genome | same limit | same limit |
| without a GPU | `promoter-kmer`, a composition baseline | `open_chromatin-kmer`, a composition baseline | `enhancer-kmer`, a composition baseline |

The first three rows refer to [the species and scoring settings below](#how-accurate-it-is), not every member of their clades. An annotation-based combiner improved start-site ranking in eleven of the fourteen species. The bundled `*-generator-borzoi` detectors are not recommended: on the tiles of cattle, sea anemone and *Candida* the accessibility and enhancer files scored lower than the fine-tuned detectors in cattle and were not better elsewhere ([check 6](docs/checks.md#6-the-bundled-files-through-the-scan-path)). CPU compatibility of the k-mer baselines is not evidence of accuracy in every genome.

`bridge detectors` lists all 25 detectors. What each one is and the evidence behind this table: [docs/reference-detectors.md](docs/reference-detectors.md#which-detector-for-which-genome).

## How it works

![A genome is read by three sequence detectors and, for start sites, joined with gene models by a combiner; bridge scan and bridge combine write BED and bedGraph files](docs/figures/overview.svg)

1. **Detectors read the sequence.** A fine-tuned detector starts from a DNA language model (GENERator-v2), which was pre-trained on eukaryotic genome sequence without experimental labels. Fine-tuning then teaches it to recognise one kind of element, using genomes of many species in which that element has been mapped. It gives every 500 bp window a score, reading the window together with the 500 bp on either side of it.
2. **Gene models describe predicted transcripts.** Their 5′ ends provide candidate start positions. Sequence-only gene predictors can supply these inputs, but their accuracy in a new clade is not guaranteed.
3. **A combiner joins the evidence for start sites.** In the tested Helixer outputs, a predicted gene start lands in the same 500 bp tile as a mapped start site for 41–83% of start-site tiles, depending on the species. This is a positional recall measure, not a comparison of ranking accuracy. The annotation-based combiner improves ranking on average in the tested species; predicted gene models help only in some species ([scope and results](#how-accurate-it-is)).

The figure below shows 80 kb of the fruit fly test lattice: the promoter detector was trained without human and fly, and the combiner without fly. The grey bands mark tiles that hold a start site mapped by experiment. These are test-lattice scores, not output from the bundled files run on the whole assembly.

![Four tracks over 80 kb of fly chromosome X: mapped start sites, predicted genes, the score of the sequence detector, and the score of the detector joined with the gene models](docs/figures/example-locus.svg)

1. The detector scores a true start site low. A predicted gene begins there, and the combination raises it.
2. The detector scores a window highly where no gene begins. The combination lowers it.
3. A mapped start site lies inside a predicted gene, far from any predicted gene start. Neither method finds it.
4. A gene is predicted to begin in a tile without a reference start, and both scores are high. This tile is near a mapped start and is excluded from the start-site evaluation, not counted as an error.

Among eligible tiles in this stretch, average precision is 0.752 for the detector and 0.830 for the combiner, compared with 0.756 and 0.831 over all fly test tiles. The fixed stretch in the figure-producing script does not establish how it was originally selected.

For mammals there are additional detectors that include Borzoi, a model trained on human and mouse assay tracks. How each step works and why: [docs/methodology.md](docs/methodology.md).

## How accurate it is

**In the human test tiles, about 1 in 185 holds a reference transcription start site. Of the tiles the cross-validation detector ranks highest, 62.5 in 100 do.** That detector was trained without human and its fold partner, fly. It is not the bundled promoter detector, whose training includes human.

**What was scored.** The detector columns use GENERator-v2-1.2b at layer 13 with last-token pooling, 500 bp tiles, 500 bp flanks and two fine-tuning epochs. For the eight [cross-validation species](docs/glossary.md#cross-validation-species), each detector was refitted without the scored species and its fold partner. The other six species were scored with the same adapter and probe weights as the bundled `*-generator-ft` files. The evaluation job read padded-block substrings under GPU bfloat16 autocast. Run through the package's scan path at one window per tile, the bundled accessibility file gave the same average precision to within 0.001 in cattle, sea anemone and *Candida*, the bundled promoter file did so in the sea anemone and *Candida* (it was not checked in cattle), and the bundled enhancer file did so in cattle, the only one of the three with an enhancer reference ([check 6](docs/checks.md#6-the-bundled-files-through-the-scan-path)). Ordinary `bridge scan` also averages overlapping windows by default, which is not measured. The annotation column uses a combiner refitted without each cross-validation species, or on all eight for the other six, with ranks computed over the test lattice rather than a whole assembly. These are tile-ranking measurements, not accuracy measurements of merged BED calls from `bridge scan` or `bridge combine` ([scoring protocol](docs/protocol.md#blocks-tiles-and-lattices)).

**How to read the table.** If there are 500 positive test tiles, take the 500 tiles ranked highest. The bold number in a cell is the detector's result: the share of those tiles labelled positive. The number after "random" is what a random ranking would give, for comparison. Human distal accessible chromatin reads: 32% of the detector's top tiles are accessible, against 2.0% by chance. Ties at the cut share the remaining places. The same share of all positive tiles is recovered. Values are rounded. Start-site labels use reference starts; accessible-chromatin labels use ATAC-seq or DNase-seq; enhancer-candidate labels use chromatin catalogues with species-specific rules. "Distal" means more than 1 kb from every reference and annotated start. Ambiguous or ineligible tiles are excluded, so the random shares describe the evaluated tiles, not necessarily the whole genome ([label rules](docs/protocol.md#targets-and-label-rules)).

| Species | Start sites | Start sites, with an annotation | Accessible chromatin, distal | Enhancer candidates, distal |
| --- | --- | --- | --- | --- |
| **Cross-validation species, each detector trained without its species and fold partner** | | | | |
| human | **62%** (random 0.5%) | 72% | **32%** (random 2.0%) | **49%** (random 23%) |
| mouse | **63%** (random 0.4%) | 73% | **40%** (random 0.9%) | **51%** (random 4.9%) |
| rat | **64%** (random 0.2%) | 73% | **32%** (random 1.5%) | **34%** (random 4.0%) |
| zebrafish | **48%** (random 0.4%) | 57% | **52%** (random 8.6%) | **38%** (random 3.9%) |
| fruit fly | **70%** (random 5.7%) | 81% | **41%** (random 3.8%) | **71%** (random 53%) |
| nematode worm | **34%** (random 3.6%) | 37% | **41%** (random 2.3%) | **71%** (random 22%) |
| *Arabidopsis* | **84%** (random 11%) | 82% | **70%** (random 11%) | **51%** (random 3.0%) |
| budding yeast | **87%** (random 23%) | 87% | **28%** (random 1.2%) | no data |
| **Never in training** | | | | |
| cattle | **63%** (random 0.2%) | 67% | **33%** (random 0.5%) | **28%** (random 0.6%) |
| sea anemone | **54%** (random 1.3%) | 65% | **2.2%** (random 2.2%) | no data |
| *Candida* yeast | **87%** (random 24%) | 86% | **43%** (random 17%) | no data |
| **Additional test species outside detector training** | | | | |
| marine annelid | **66%** (random 5.7%) | 76% | **12%** (random 0.5%) | no data |
| tunicate | **43%** (random 6.8%) | 56% | **27%** (random 9.1%) | no data |
| green alga | **30%** (random 2.3%) | 43% | no data | no data |

The independent test species are cattle, sea anemone (*Nematostella*) and *Candida*. The additional species are the marine annelid *Dimorphilus*, tunicate *Oikopleura* and green alga *Klebsormidium*. Their nuclear-genome pre-training provenance and the limits of their independence from design choices are described in the [evaluation protocol](docs/protocol.md#species-absent-from-pre-training); they are not a blind estimate for every unrepresented clade.

![Bar chart, per species, of the share of top-ranked windows that hold a true transcription start site: the detector alone, joined with predicted gene models, and joined with an existing annotation, with the share expected from a random ranking marked](docs/figures/accuracy-start-sites.svg)

**The tested fine-tuned detectors rank start-site tiles above random in every species tested**, at about 4 to 350 times the random share. The weakest top-positive shares are the green alga (30%, random 2.3%) and the nematode worm (34%, random 3.6%).

- **An annotation can improve ranking.** In these tile tests, the annotation-based combiner raises the top-positive share in eleven of fourteen species, for example from 54% to 65% in the sea anemone and from 30% to 43% in the alga. In *Arabidopsis* and the two yeasts it lowers that share by at most 2.4 percentage points. It exceeds ranking by distance to an annotated start in thirteen species; that baseline gives 22% in cattle and 14% in the worm. Neither comparison measures whole-assembly combiner calls.
- **Without an annotation, start with the detector alone and evaluate any added gene models.** Helixer-based combinations change the top-positive share in either direction: up about 7 points in the fruit fly and alga, down about 3 in the two yeasts. Their mean average-precision gain is not resolved across cattle, sea anemone and *Candida*, but is resolved across the annelid, tunicate and alga ([comparison](docs/results.md#3-gene-models-and-annotations)).

![Bar charts, per species, of the share of top-ranked windows that hold accessible chromatin or an enhancer candidate more than 1 kb from a gene start: the detector beside the G+C content of the window, with the share expected from a random ranking marked](docs/figures/accuracy-distal.svg)

**Accessible chromatin and enhancer candidates away from gene starts have uneven ranking accuracy.** The tested fine-tuned detectors rank accessible-chromatin tiles at about 3 to 62 times the random share in twelve of thirteen species with data. These comparisons do not test why accuracy varies.

- **Some other top-ranked tiles carry another reference label.** In the human cross-validation result, 32% of the highest-ranked accessible-chromatin tiles have the target label, and 57% carry accessible-chromatin, start-site or enhancer-candidate labels. This does not establish the status of the remaining tiles.
- **Recovery varies with the number of assayed contexts.** In the rat cross-validation result, 23% of enhancer-candidate tiles recorded in two tissues or cell types are recovered, compared with 70% of those recorded in five or more. This association does not show that context count explains every missed element. One score per tile cannot identify the active tissue.
- **The bundled Borzoi detectors do not improve on the fine-tuned ones where measured.** In cattle, 26% of the tiles `open_chromatin-generator-borzoi` ranks highest are distal accessible chromatin, against 33% for `open_chromatin-generator-ft`; for enhancer candidates the shares are 25% and 28%. Both differences in average precision are resolved. In the sea anemone the Borzoi accessibility file is lower over all tiles and not resolved on distal tiles, and in *Candida* the two are not resolved ([check 6](docs/checks.md#6-the-bundled-files-through-the-scan-path)). Probes of a different construction, fitted without the scored species, did reach 41% and 44% in rat and 35% and 37% in cattle. They read GENERator at layer 13, use a different head and give Borzoi its context differently, and they are not bundled, so these values say nothing about the bundled files.
- **Where the fine-tuned construction fails.** In the sea anemone it gives a top-positive share close to random for accessible chromatin (2.2% against 2.2%). In *Candida* and the tunicate it finds accessible chromatin, but G+C content ranks these labels better (60% against 43%, and 31% against 27%).

Every result with its 95% interval, the comparisons behind these statements, and the same results as average precision: [docs/results.md](docs/results.md).

## What it cannot do

- **It does not establish enhancer activity.** Enhancer candidates carry chromatin-assay labels, not necessarily activity. On human and mouse sequences tested in transgenic mouse embryos, enhancer detectors refitted without the source species and its fold partner achieved AUROC 0.619 and 0.638, respectively. These are not measurements of the bundled enhancer file ([results](docs/results.md#7-enhancer-activity)).
- **It does not know about cell types.** Every window gets one score. Whether an element is active in a given tissue cannot be read from it.
- **Transfer is not guaranteed outside tested species.** Check the [training data](docs/reference-detectors.md#training-data) and the species-specific results, especially for accessible chromatin. Distance from training species alone does not explain every outcome.
- **The accuracy figures measure agreement with the stated references**, not all biological elements: a genuine element absent from those references can count as an error.
- **Only start sites have measurements in all three additional test species.** Accessible-chromatin data exist for the annelid and tunicate, with top-positive shares of 12% and 27%; enhancer candidates were not measured in any of the three ([what was tested](docs/results.md#1-what-was-tested)).

## Documentation

| Document | Contents |
| --- | --- |
| [docs/usage.md](docs/usage.md) | commands, options, file formats, HTTP and Python APIs |
| [docs/reference-detectors.md](docs/reference-detectors.md) | the detectors and combiners, what each predicts, their training data |
| [docs/methodology.md](docs/methodology.md) | how each step works |
| [docs/results.md](docs/results.md) | how accurate the tool is, by question, with every species and confidence intervals |
| [docs/checks.md](docs/checks.md) | six checks on those results: training seed, the cattle reference, another gene predictor, regions Borzoi was not trained on, AlphaGenome's organism setting, the bundled files through the scan path |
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
