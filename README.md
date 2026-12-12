# BRIDGE-LM

**Find transcription start sites, accessible chromatin and candidate
enhancers in a genome for which no functional data exist.**

Mapping these elements normally takes experiments on the species: CAGE for
transcription starts, ATAC-seq for accessible chromatin, ChIP-seq for
enhancer marks. BRIDGE-LM predicts them from the assembled genome instead. It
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
A100 the three together take about 40 s per megabase. Without a GPU, install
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

**Add gene models for better start sites.** If the genome has no annotation,
predict its genes first with a genome annotation tool that needs only the
DNA sequence, such as [Helixer](https://github.com/weberlab-hhu/Helixer). If
it has one, use that:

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

`--ratio 3` draws three background windows for each promoter window.

**Have mapped elements in related species?** Train a detector of your own and
test it on a species left out of training:

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data elements.tsv --val-species sorghum --test-species maize --prevalence 0.01 --out models/mine
```

`--prevalence 0.01` sets the calling thresholds for a genome in which 1% of
windows hold the element.

All commands, options and file formats: [docs/usage.md](docs/usage.md).

## Which detector for which genome

| Your genome | Start sites | Accessible chromatin | Enhancer candidates |
| --- | --- | --- | --- |
| mammal | `promoter-generator-ft` | `open_chromatin-generator-borzoi` | `enhancer-generator-borzoi` |
| other vertebrate, invertebrate, plant, fungus | `promoter-generator-ft`; with an annotation, `bridge combine` | `open_chromatin-generator-ft` | `enhancer-generator-ft` |
| any, without a GPU | `promoter-kmer` | `open_chromatin-kmer` | `enhancer-kmer` |
| animal phylum with no species in training | `bridge combine` with gene models, predicted or annotated | not reliable: random-level in the one such species tested | untested |

`bridge detectors` lists all 25 detectors. What each one is and the evidence
behind this table:
[docs/reference-detectors.md](docs/reference-detectors.md#which-detector-for-which-genome).

## How it works

![A genome is read by three sequence detectors and, for start sites, joined with gene models by a combiner; bridge scan and bridge combine write BED and bedGraph files](docs/figures/overview.svg)

1. **Detectors read the sequence.** A detector is a DNA language model
   (GENERator-v2, pre-trained on eukaryotic genomes) that has been fine-tuned
   to recognise one kind of element, using genomes of many species in which
   that element has been mapped. It gives every 500 bp window a score, reading
   the window together with the 500 bp on either side of it.
2. **Gene models say where genes are.** A promoter sits at the 5′ end of a
   gene, and genes can be predicted from sequence alone, so this information
   is available for any assembly.
3. **A combiner joins the two for start sites.** A predicted gene start
   lands in the same 500 bp window as the true start site for only 41–83% of
   start sites, depending on the species, so gene models alone are far less
   accurate than the detector. Joined with it, an existing annotation
   improves the result; predicted genes do so only in some species.

The figure below shows the three on real data: 80 kb of the fruit fly genome,
scored by models trained without fly. The grey bands mark the windows that
hold a start site mapped by experiment.

![Four tracks over 80 kb of fly chromosome X: mapped start sites, predicted genes, the score of the sequence detector, and the score of the detector joined with the gene models](docs/figures/example-locus.svg)

1. The detector scores a true start site low. A predicted gene begins there,
   and the combination raises it.
2. The detector scores a window highly where no gene begins. The combination
   lowers it.
3. A mapped start site lies inside a predicted gene, far from any predicted
   gene start. Neither method finds it.
4. A gene is predicted to begin where no start site was mapped. Both score
   it highly, which counts as an error in the tests.

This stretch was picked because both methods are as accurate on it as on the
fly genome as a whole, not because it looks good.

For mammals there are additional detectors that include Borzoi, a model
trained on human and mouse assay tracks. How each step works and why:
[docs/methodology.md](docs/methodology.md).

## How accurate it is

Accuracy was measured on fourteen species. The detectors and combiners of
BRIDGE-LM were never trained on the species they were tested on. Eight
species were each removed from training in turn, with the models retrained;
cattle, a sea anemone (*Nematostella*) and the yeast *Candida* were not in
their training data at all. A marine annelid (*Dimorphilus*), a tunicate
(*Oikopleura*) and a freshwater alga (*Klebsormidium*) are, in addition,
absent from the data that the language model and the gene predictor were
themselves built from.

In each genome, 20 to 45 Mb chosen at random (the whole genome for the two
yeasts, every sequence of at least 100 kb for the last three species) were
cut into 500 bp windows, and each method ranked the windows. The
figures give **average precision**: 1 means every window with a true element
is ranked above every window without one, and a random ranking scores the
share of windows that hold an element (grey tick). The test is drawn step by
step in [docs/protocol.md](docs/protocol.md).

![Average precision for transcription start sites in fourteen species: random ranking, distance to the nearest gene start, the sequence detector, and the detector joined with gene models](docs/figures/accuracy-start-sites.svg)

- The detector finds start sites from sequence alone in all fourteen
  species. It is weakest in the alga (0.23, where random is 0.02), whose
  nearest training species are flowering plants.
- **Predicted gene models add little to the detector**: 0.01 on average in
  the eight species removed in turn, and nothing resolved in the three never
  in training. They helped in the sea anemone (0.50 to 0.59) and the alga
  (0.23 to 0.34), and **in cattle the combination was worse than the
  detector alone** (0.66 against 0.70).
- These results use Helixer. With gene models from AUGUSTUS run without
  untranslated regions the combination was below the detector alone.
- If you already have an annotation, combining it with the detector is more
  accurate than the annotated start sites alone in all fourteen species, and
  more accurate than the detector alone by 0.06 to 0.15 on average.
- The detector reads 500 bp on either side of each window. Without them it
  was 0.08 to 0.27 lower in every species, and predicted genes then added
  0.10 on average in the eight species removed in turn.
- The first eleven species were known to the models BRIDGE-LM builds on: the
  language model had read their gene regions, and the gene predictor
  (Helixer) was trained or selected on their annotations. In the annelid and
  the tunicate, which neither had seen, the detector reached 0.73 and 0.41
  (random 0.06 and 0.07), and predicted genes added 0.01 and 0.03.

![Average precision for accessible chromatin and enhancer candidates more than 1 kb from a gene start: random ranking, G+C content, the sequence detector, and a detector that adds the Borzoi track model](docs/figures/accuracy-distal.svg)

Away from genes the task is harder. The table covers windows more than 1 kb
from a gene start. **Random** is the share of windows that hold an element,
which is what a random ranking scores. **Detector** is the average precision
of the bundled design, trained without the species tested. **Top windows**
is the share that hold an element among the highest-scoring windows, taking
as many as the reference has elements.

| Species | Accessible chromatin: random | detector | top windows | Enhancer candidates: random | detector | top windows |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| human | 0.02 | 0.28 | 0.32 | 0.23 | 0.52 | 0.49 |
| mouse | 0.009 | 0.37 | 0.40 | 0.05 | 0.53 | 0.51 |
| rat | 0.02 | 0.28 | 0.32 | 0.04 | 0.30 | 0.34 |
| zebrafish | 0.09 | 0.47 | 0.52 | 0.04 | 0.32 | 0.38 |
| fruit fly | 0.04 | 0.39 | 0.41 | 0.53 | 0.71 | 0.71 |
| worm (*C. elegans*) | 0.02 | 0.37 | 0.41 | 0.22 | 0.76 | 0.71 |
| *Arabidopsis* | 0.11 | 0.78 | 0.70 | 0.03 | 0.53 | 0.51 |
| budding yeast | 0.01 | 0.28 | 0.28 | – | – | – |
| cattle | 0.005 | 0.29 | 0.33 | 0.006 | 0.22 | 0.28 |
| sea anemone | 0.02 | 0.03 | 0.02 | – | – | – |
| *Candida* | 0.17 | 0.46 | 0.43 | – | – | – |
| marine annelid | 0.005 | 0.06 | 0.12 | – | – | – |
| tunicate | 0.09 | 0.24 | 0.27 | – | – | – |

- **What the detectors were trained on.** The language model was fine-tuned
  for each kind of element. The training data cover accessible regions of 18
  species and candidate enhancers of nine: the ENCODE registry for human and
  mouse, and EnhancerAtlas 3.0 for rat, zebrafish, fruit fly, worm,
  *Arabidopsis*, pig and chicken
  ([sources](docs/reference-detectors.md#training-data)).
- **Elements are rare, so a low average precision still means strong
  enrichment.** In cattle 0.5% of windows are accessible. Of the detector's
  439 highest-scoring windows 33% are, sixty times the random share, and an
  accessible window outscores an inaccessible one 95 times in 100. In the
  four mammals, 28 to 51% of the top windows hold a labelled element.
- **In most species more than half of the top windows are not labelled.**
  Some of those are labelled by another reference: of the top windows for
  accessible chromatin in human, 32% are accessible and a further 25% are
  enhancer candidates or start sites. The rest are not shown to be elements.
- **What it misses are candidates seen in few tissues.** In rat the detector
  finds 23% of the candidates recorded in two tissues or cell types and 70%
  of those recorded in five or more (cattle 24% and 58%, worm 60% and 90%).
  One score per window cannot say in which tissue an element is active.
- **A model trained on the assays themselves reaches 0.6 to 0.7 only in its
  own training species.** AlphaGenome, a track model trained on human and
  mouse assays, reaches 0.69 and 0.62 for accessible chromatin in those two
  species. In rat it reaches 0.40 and in cattle 0.28, where the detector
  reaches 0.28 and 0.29. Outside mammals it is below the detector in every
  species tested (zebrafish 0.22 against 0.47, *Arabidopsis* 0.24 against
  0.78). Its terms are non-commercial, so no detector is bundled with it.
- **In a mammal, use the detectors that add Borzoi**
  (`*-generator-borzoi`, purple triangles). In rat they reach 0.38 and 0.41
  against 0.28 and 0.30, and in cattle 0.32 against 0.22 for enhancer
  candidates; for accessible chromatin in cattle the two are level. Outside
  mammals they bring no clear gain. Borzoi was trained on human and mouse
  data, so its values for those two species (open triangles) do not show
  what to expect in another mammal.
- **Where it fails.** In the sea anemone, an animal phylum with no species
  in training, accessible chromatin is ranked close to random (0.03 against
  0.02). In *Candida* and the tunicate plain G+C content ranks open regions
  better than the detector (0.59 against 0.46, 0.28 against 0.24). In the
  marine annelid the detector is above random but low.
- **Reading the flanks lowered enhancer candidates in human and fruit fly**
  (0.52 and 0.71, against 0.65 and 0.85 for a detector reading the window
  alone) and raised them in the other six species.
- **A longer flank helps a little.** Detectors reading 2 kb on each side,
  tried in rat, *Arabidopsis* and cattle, gained 0.02 to 0.05 for accessible
  chromatin and 0.04 and 0.10 for enhancer candidates in rat and
  *Arabidopsis* (cattle unresolved), at three times the scan time
  ([measurement](docs/design-evidence.md#7-options-measured-and-not-adopted)).
  The bundled detectors read 500 bp; pass `--encoder-option flank=2000` to
  `bridge finetune` to train one that reads more.
- **What did not raise these numbers:** more training examples per species
  ([eight times as many for enhancer candidates](docs/design-evidence.md#7-options-measured-and-not-adopted)),
  a larger language model
  ([Evo 2, 7 billion parameters against 1.2 billion](docs/design-evidence.md#11-evo-2-and-alphagenome-on-the-test-tiles)),
  and gene models ([results](docs/results.md#5-combining-evidence)).

How these scores read, with every species:
[docs/checks.md](docs/checks.md#8-reading-the-scores-for-distal-elements).
Every number, with confidence intervals: [docs/results.md](docs/results.md).

## What it cannot do

- **It does not predict enhancer activity.** Enhancer candidates are regions
  that look like enhancers in chromatin assays. On human and mouse sequences
  tested in transgenic mouse embryos (VISTA), the enhancer detector separates
  active from inactive sequences only weakly: an active sequence outranks an
  inactive one 62 to 64% of the time, where 50% is random. A model trained on
  measured activity in fly did better in fly and was close to random on
  those mammalian sequences (53% for human ones, 41% for mouse ones;
  [checks](docs/checks.md#6-predicting-enhancer-activity)).
- **It does not know about cell types.** Every locus gets one score. Whether
  an element is active in a given tissue cannot be read from sequence alone.
- **Accuracy depends on the species.** Accessible chromatin failed in the sea
  anemone, in *Candida* and in the tunicate, and start sites were found
  least well in the alga. Check which training species are related to yours
  ([training data](docs/reference-detectors.md#training-data)), and treat
  predictions for a distant group with caution.
- **Adding predicted gene models can hurt.** It did in cattle, where the
  reference came from one tissue; against start sites of six tissues the
  loss disappeared and no gain appeared
  ([checks](docs/checks.md#2-the-cattle-reference)). Without an annotation,
  use the promoter detector alone unless your species is far from every
  training species. Use gene models that include untranslated regions.
- **The accuracy figures are agreement with assays**, which are themselves
  incomplete: a start site that is real but silent in the tissues assayed
  counts as an error.
- **On genomes new to every model, only start sites are well tested.** The
  language model (GENERator-v2) was pre-trained, without regulatory labels,
  on gene regions of annotated eukaryotic genomes of about 13,000 genera
  ([corpus](https://huggingface.co/datasets/GenerTeam/pretrain_data_eukaryote)),
  and the gene predictor (Helixer) was built from published annotations
  ([species lists](https://github.com/usadellab/Helixer/blob/main/docs/model_overview.md)).
  Eleven of the fourteen test species are in both: fruit fly, nematode worm,
  *Arabidopsis* and budding yeast were Helixer training species, and the
  other seven were validation species, used to choose which trained model to
  release. The three species in neither were tested for start sites (for the
  alga, plastid genomes are in the language model's corpus and the nuclear
  genome is not). Two have accessible-chromatin data, and the detector was
  weak in both. Enhancer candidates were not tested in such a species.

## Documentation

| Document | Contents |
| --- | --- |
| [docs/usage.md](docs/usage.md) | commands, options, file formats, HTTP and Python APIs |
| [docs/reference-detectors.md](docs/reference-detectors.md) | the detectors and combiners, what each predicts, their training data |
| [docs/methodology.md](docs/methodology.md) | how each step works and why |
| [docs/results.md](docs/results.md) | accuracy per species, with confidence intervals |
| [docs/checks.md](docs/checks.md) | seven checks on those results: training seed, the cattle reference, another gene predictor, held-out mouse regions, enhancer activity, a distant species |
| [docs/glossary.md](docs/glossary.md) | every term used in these documents |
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
