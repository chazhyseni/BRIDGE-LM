# BRIDGE-LM

**Find transcription start sites, accessible chromatin and enhancer candidates in a genome that has no functional data.**

Mapping these elements normally takes experiments in the species: CAGE for transcription starts, ATAC-seq for accessible chromatin, ChIP-seq for enhancer marks. BRIDGE-LM predicts them from the assembled genome sequence alone. It scans the genome in 500 bp windows, merges the high-scoring stretches into candidate intervals, and writes them as BED files with score tracks that load into a genome browser.

It learned what each element looks like from species in which the element has been mapped:

| Element | What a high score means | Number of species it learned from |
| --- | --- | --- |
| Transcription start sites | a transcript is likely to start somewhere in this window, rather than at a specified base | 19 |
| Accessible chromatin | the DNA is likely to be open in ATAC-seq or DNase-seq | 17 |
| Enhancer candidates | DNA away from gene starts that is likely to carry enhancer marks in chromatin assays; activity is not tested | 8 |

## How accurate it is

**Start sites are ranked well above the random level in every species tested. For accessible chromatin and enhancer candidates far from gene starts the result depends on the species, and in the sea anemone accessible chromatin far from gene starts is ranked no better than a random pick.**

How to read the numbers. In each test species the true elements are known from experiments. Suppose a species has 500 windows that hold a true start site. Take the 500 windows the detector scores highest and count how many are true: that percentage is the **top-ranked share**. The "random" column is what the same count gives when the windows are picked at random. It shows how rare the element is; it is not a result of the detector.

Two details. Tiles tied at the cut share the remaining places, and the percentages are rounded. The same percentage of all positively labelled test tiles is recovered at that cut. Both readings count tiles, not elements: a tile is labelled positive when it holds a reference start site or meets the coverage rule for the element ([label rules](docs/protocol.md#targets-and-label-rules)).

Each species was tested with a detector fitted without its labels. These numbers rank non-overlapping 500 bp windows, called tiles; accuracy of whole-genome calls after merging was not measured.

### Start sites

In human, 62% of the detector's top-ranked tiles hold a true start site, where a random pick gives 0.5%. Adding an existing annotation raises this to 72%.

| Species | Detector: top-ranked share | Detector with an annotation: top-ranked share | Random pick |
| --- | --- | --- | --- |
| human | 62% | 72% | 0.5% |
| mouse | 63% | 73% | 0.4% |
| rat | 64% | 73% | 0.2% |
| zebrafish | 48% | 57% | 0.4% |
| fruit fly | 70% | 81% | 5.7% |
| nematode worm | 34% | 37% | 3.6% |
| *Arabidopsis* | 84% | 82% | 11% |
| budding yeast | 87% | 87% | 23% |
| cattle | 63% | 67% | 0.2% |
| sea anemone, *Nematostella* | 54% | 65% | 1.3% |
| *Candida* yeast | 87% | 86% | 24% |
| marine annelid, *Dimorphilus* | 66% | 76% | 5.7% |
| tunicate, *Oikopleura* | 43% | 56% | 6.8% |
| green alga, *Klebsormidium* | 30% | 43% | 2.3% |

### Elements far from gene starts

"Distal" means more than 1 kb from every reference and annotated transcription start. In human, 32% of the detector's top-ranked tiles are accessible chromatin, where a random pick gives 2.0%. In the sea anemone the detector does no better than a random pick.

| Species | Accessible chromatin, detector: top-ranked share | Accessible chromatin, random pick | Enhancer candidates, detector: top-ranked share | Enhancer candidates, random pick |
| --- | --- | --- | --- | --- |
| human | 32% | 2.0% | 49% | 23% |
| mouse | 40% | 0.9% | 51% | 4.9% |
| rat | 32% | 1.5% | 34% | 4.0% |
| zebrafish | 52% | 8.6% | 38% | 3.9% |
| fruit fly | 41% | 3.8% | 71% | 53% |
| nematode worm | 41% | 2.3% | 71% | 22% |
| *Arabidopsis* | 70% | 11% | 51% | 3.0% |
| budding yeast | 28% | 1.2% | not measured | not measured |
| cattle | 33% | 0.5% | 28% | 0.6% |
| sea anemone | 2.2% | 2.2% | no reference | no reference |
| *Candida* yeast | 43% | 17% | no reference | no reference |
| marine annelid | 12% | 0.5% | no reference | no reference |
| tunicate | 27% | 9.1% | no reference | no reference |
| green alga | no reference | no reference | no reference | no reference |

**What was scored**

- **Construction:** ranked 500 bp test tiles, using GENERator-v2 detectors trained further on mapped elements; the annotation column adds a start-site combiner, which joins detector scores with gene information. The tests did not measure the accuracy of merged intervals written by `bridge scan` or `bridge combine`.
- **Species:** the first eight rows are [cross-validation species](docs/glossary.md#cross-validation-species), each scored by a detector trained without it and its fold partner. Cattle, sea anemone and *Candida* are the independent test species. The annelid, tunicate and alga are additional test species with [inferred nuclear-genome absence from pre-training](docs/protocol.md#species-absent-from-pre-training). The groups record which fitting labels were withheld and what is known about pre-training exposure. They do not establish accuracy for every unrepresented clade or independence from all design choices.
- **Labels:** reference transcript starts; ATAC-seq or DNase-seq accessibility; species-specific chromatin catalogues for enhancer candidates. Distal tiles are more than 1 kb from every reference and annotated start. Ambiguous or ineligible tiles are excluded, so random shares describe eligible test tiles, not necessarily the whole genome.

<details>
<summary>Exact scoring construction and comparison with package scanning</summary>

The detector columns use GENERator-v2-1.2b at [layer 13 with last-token pooling](docs/glossary.md#read-out), 500 bp tiles, 500 bp flanks and two fine-tuning epochs, meaning two passes over the training examples. Cattle, sea anemone, *Candida*, marine annelid, tunicate and green alga use the same [adapter](docs/glossary.md#adapter) and [probe](docs/glossary.md#probe) weights as the bundled `*-generator-ft` files. The evaluation job read substrings from padded evaluation blocks under GPU bfloat16 autocast, a numerical-precision setting.

Average precision, AP, summarises the full ranking. Through the package's scanning implementation at one window per tile, the bundled accessibility file matched evaluation AP to within 0.001 in cattle, sea anemone and *Candida*. The bundled promoter file did so in sea anemone and *Candida*; it was not checked in cattle. The bundled enhancer file did so in cattle, the only one of these three with an enhancer reference. The default overlapping-window scan writes merged calls; its accuracy remains unmeasured ([check 6](docs/checks.md#6-the-bundled-files-through-the-scan-path)).

The annotation combiner is refitted without each cross-validation species, or on all eight for the other six species. Its ranks are computed over the test lattice, the evaluated collection of tiles, rather than a whole assembly. See the [scoring protocol](docs/protocol.md#blocks-tiles-and-lattices) for construction and pre-training provenance.

</details>

In the human test tiles, about 1 in 185 holds a reference start site; among the selected top tiles, 62.5 in 100 do before rounding. This detector was trained without human and its fold partner, fruit fly. The bundled promoter detector includes human in training.

The start-site figure shows ranking above random in all fourteen tested species, comparing the detector with predicted-gene and annotation combiners.

![Start-site top-ranked share by species for the detector and two combiners, with random ranking shown separately](docs/figures/accuracy-start-sites.svg)

Start-site detector shares are about 4 to 350 times the random share. The weakest are green alga at 30% against random 2.3%, and nematode worm at 34% against random 3.6%.

- **A curated annotation often improves ranking.** Its combiner raises top-ranked share in eleven of fourteen species, including sea anemone from 54% to 65% and green alga from 30% to 43%. In *Arabidopsis* and the two yeasts it lowers that share by at most 2.4 percentage points. It exceeds ranking by distance to an annotated start in thirteen species; that baseline gives 22% in cattle and 14% in the worm.
- **Predicted gene models help less consistently.** Helixer-based combinations raise top-ranked share by about 7 points in fruit fly and green alga and lower it by about 3 in the two yeasts. Average precision, AP, summarises the full ranking. Their mean AP gain is unresolved across cattle, sea anemone and *Candida*, but resolved across annelid, tunicate and alga. Here, “resolved” means the 95% interval excludes zero ([comparison](docs/results.md#3-gene-models-and-annotations)).

The distal-element figure shows how ranking depends on species and target, comparing each detector with G+C content and random ranking.

![Distal accessibility and enhancer-candidate top-ranked shares by species, compared with G+C content and random ranking](docs/figures/accuracy-distal.svg)

Accessible-chromatin detector shares are about 3 to 62 times random in twelve of thirteen species with data. These comparisons measure ranking variation, not its cause.

- **Count each predicted target against its own reference.** In human, 32% of the selected accessibility tiles match the accessibility reference. Counting accessibility, start-site or enhancer-candidate labels gives 57%; the extra labels do not establish accessibility, and the remaining tiles' biological status is unknown.
- **Rat enhancer recovery is higher for labels seen in more assayed contexts.** The detector recovers 23% of enhancer-candidate tiles recorded in two tissues or cell types, compared with 70% of those recorded in five or more. The causes of missed elements remain incompletely explained, and each tile has a single score shared across tissues rather than a tissue-specific activity prediction.
- **Use the fine-tuned files before the bundled Borzoi alternatives.** In cattle, accessibility top-ranked shares are 26% for `open_chromatin-generator-borzoi` and 33% for `open_chromatin-generator-ft`; enhancer shares are 25% and 28%, respectively. Both AP differences are resolved. The Borzoi accessibility file is lower over all sea-anemone tiles, unresolved on its distal tiles, and unresolved against the fine-tuned file in *Candida* ([check 6](docs/checks.md#6-the-bundled-files-through-the-scan-path)).
- **Accessibility needs particular care in sea anemone, *Candida* and tunicate.** Sea anemone gives 2.2% against random 2.2%. G+C content outperforms the detector in *Candida*, 60% against 43%, and tunicate, 31% against 27%.

<details>
<summary>Separate Borzoi probe measurements</summary>

Probes fitted without the scored species reached accessibility and enhancer top-ranked shares of 41% and 44% in rat, and 35% and 37% in cattle. They read GENERator at layer 13, use a different output head and supply Borzoi's context differently. These unbundled probes are a different construction and do not measure the bundled files.

</details>

Every result with its 95% interval, the comparisons behind these statements, and AP results: [docs/results.md](docs/results.md).

## Which detector for which genome

If you have no GPU, use the CPU-only row. Otherwise, start with the fine-tuned detector for your element and use the evidence column to judge how closely the measurements match your genome.

| Your situation | Action | Evidence scope |
| --- | --- | --- |
| human, mouse, rat or cattle | Run the fine-tuned scan commands below for the element you need | Named-species tile rankings above; other mammals have no measured target-species accuracy |
| zebrafish, fruit fly, nematode worm or *Arabidopsis* | Run the fine-tuned scan commands below | Named-species tile rankings; other fish or clades are untested |
| tested yeasts, sea anemone, marine annelid, tunicate or green alga | Start with `promoter-generator-ft`; inspect the accessibility results before trying `open_chromatin-generator-ft` | Enhancer ranking is not measured; accessibility has the failures and missing references shown above |
| any untested genome, including an unlisted mammal or fish | Try the fine-tuned detectors as transfer candidates | Accuracy in your genome is not measured |
| CPU only | Use `promoter-kmer`, `open_chromatin-kmer` or `enhancer-kmer` for the corresponding element | Composition baselines run without a GPU; accuracy in an arbitrary new genome is not measured |

An annotation-based combiner improved start-site ranking in eleven of the fourteen species. Start with the fine-tuned files rather than the bundled `*-generator-borzoi` alternatives: the direct bundled-file comparison found lower accessibility and enhancer AP in cattle, lower all-tile accessibility AP in sea anemone, and no resolved improvement in the other sea-anemone or *Candida* comparisons.

`bridge detectors` lists all 25 detectors. The [detector catalogue](docs/reference-detectors.md#which-detector-for-which-genome) separates these starting choices from other experiments.

## Installation

```bash
pip install "bridge-lm[models] @ git+https://github.com/chazhyseni/BRIDGE-LM"
bridge validate kmer kmer-bins      # checks the installation
```

Python 3.9 or later is required. A GPU is recommended for learned encoders, the models that turn DNA into numeric features. CPU-only users can omit `[models]` and use the `-kmer` baselines, which score sequence composition. [Compute requirements](docs/usage.md#compute-requirements) distinguish measured tile-scoring time from unmeasured whole-command time and GPU-memory requirements.

## Quick start

**Scan the assembly with the detector for your element.** Replace `genome.fa` with your FASTA file:

```bash
bridge scan --model promoter-generator-ft       --fasta genome.fa --out calls/promoter  --call-fraction 0.01 --bedgraph
bridge scan --model open_chromatin-generator-ft --fasta genome.fa --out calls/open      --call-fraction 0.05 --bedgraph
bridge scan --model enhancer-generator-ft       --fasta genome.fa --out calls/enhancer  --call-fraction 0.02 --bedgraph
```

For a CPU-only run, replace the model name with the corresponding `-kmer` name from the choice table.

**Read `calls/promoter.tsv` first for start-site candidates; load `calls/promoter.bed` and `calls/promoter.<label>.bedgraph` into a genome browser for this assembly, replacing `<label>` with the predicted class name.** The TSV lists coordinates and scores; BED holds called intervals; `--bedgraph` requests a score track for the small genomic bins used by the scan. Precision is the share of called intervals matching a reference; high scores rank candidates rather than establishing that share in your species. See [output columns and score meaning](docs/usage.md#output-files).

`--call-fraction` selects roughly that fraction of sampled windows by score. Ties can increase the passing fraction; when positive classes are mutually exclusive, each window can receive only one class. The option specifies neither precision nor final base coverage. The example fractions are starting cutoffs, not measured optima for your genome. Open the scan's JSON file, for example `calls/promoter.json`, and inspect `called_fraction`, the share of scanned bases covered by final calls, even when no warning appears ([choosing thresholds](docs/usage.md#choose-thresholds)).

### Optional: add gene information for start sites

**Use `--annotation` for a curated annotation, or `--genes` for sequence-predicted gene models.** The scans above need no annotation. Predicted models, for example from [Helixer](https://github.com/weberlab-hhu/Helixer), gave no resolved mean AP gain in the three independent test species. Reference labels are needed to measure which of two output sets is more accurate.

```bash
bridge combine --fasta genome.fa --annotation genes.gff3   --out calls/tss
bridge combine --fasta genome.fa --genes helixer.gff3      --out calls/tss
```

These commands write merged calls; the ranking tests above do not measure their call accuracy.

### Optional: train with known elements

**If your only input is genome sequence, skip training.** With known promoters, adaptation changes the detector's small scoring model, or probe, while keeping its DNA representation fixed; evaluate it on separate chromosomes. Preserve the bundled detector's flanks:

```bash
bridge make-dataset --genome genome.fa --elements promoter=known.bed --window 1500 \
    --negatives uniform --ratio 3 --val-chroms chr2 --test-chroms chr1 --out known.csv.gz
bridge train --start-from promoter-generator-ft --data known.csv.gz --out models/promoter-adapted
```

`--ratio 3` requests three background windows for each promoter window. The 1500 bp inputs preserve the central 500 bp scoring window and two 500 bp flanks. Published few-label adaptation results used different probes with frozen encoders, not this bundled fine-tuned detector ([scope](docs/usage.md#adapt-a-detector)).

With mapped elements in related species, train a detector and test it on a species excluded from fitting. The model options below specify the layer and pooling used to form its sequence representation:

```bash
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data elements.tsv --val-species sorghum --test-species maize --prevalence 0.01 --out models/mine
```

`--prevalence 0.01` chooses calling thresholds from the validation curve assuming that 1% of windows hold the element. The 1% is an assumed positive-window share, not a target accuracy or final base coverage.

All commands, options and file formats: [docs/usage.md](docs/usage.md).

## How it works

The overview shows the sequence-only route and the optional start-site combiner that also uses gene information.

![Sequence detectors score the genome; an optional start-site combiner adds gene information; commands write candidate intervals and score tracks](docs/figures/overview.svg)

1. **Detectors read DNA.** GENERator-v2 was pre-trained on eukaryotic genome sequence without experimental labels. Fine-tuning teaches a detector to recognise one element using species with mapped examples. Every 500 bp scoring window is read with the 500 bp on either side.
2. **Gene models describe predicted transcripts.** Their 5′ ends supply candidate transcript starts. Sequence-only predictors can supply these inputs; their accuracy in a new clade is not guaranteed.
3. **The combiner joins evidence for start sites.** Predicted gene starts overlap 41–83% of reference start-site tiles in the tested Helixer outputs. This is positional recall, the share of reference locations receiving a predicted start, rather than ranking accuracy or call precision. Annotation improves ranking on average; predicted gene models help in some species.

The locus figure shows predicted gene models raising some start-site scores and leaving others low over 80 kb of fruit fly test tiles; grey bands mark reference-positive tiles and hatching marks tiles excluded from evaluation.

![Fruit fly test-tile scores illustrate how predicted genes can raise or lower start-site rankings](docs/figures/example-locus.svg)

The detector was trained without human and fruit fly, and the combiner without fruit fly.

1. A low-scoring reference start-site tile receives a higher combined score where a predicted gene begins.
2. A high detector score is reduced where the gene model supplies no start support.
3. Both methods give a low score to a mapped start inside a predicted gene, far from its predicted start.
4. Both scores are high where a gene is predicted to begin without a reference start inside the tile. This tile is near a mapped start and is excluded from start-site evaluation, not counted as an error.

Average precision, on a scale from zero to one with higher better, is 0.752 for the detector and 0.830 for the combiner among eligible tiles here, compared with 0.756 and 0.831 over all fruit fly test tiles. AP summarises the full ranking, not top-ranked share or call precision. The figure illustrates a fixed region whose original selection procedure is unknown, so its representativeness is not established.

Additional mammalian detectors include Borzoi, a model trained on human and mouse assay tracks. See [how the components work](docs/methodology.md).

<a id="what-it-cannot-do"></a>

## How to interpret candidates

- **Enhancer output prioritises chromatin-labelled candidates.** Activity was tested separately on human and mouse sequences in transgenic mouse embryos: species-excluded enhancer refits achieved AUROC 0.619 and 0.638, respectively. AUROC measures ranking, with random at 0.5 and perfect at 1; these are not measurements of the bundled enhancer file ([results](docs/results.md#7-enhancer-activity)).
- **Each window has one score across cell types.** The score does not identify the tissue in which an element is active.
- **Transfer evidence covers the named species and settings.** Check the [training data](docs/reference-detectors.md#training-data), especially for accessibility; distance from training species alone does not explain every outcome.
- **Accuracy measures reference agreement.** A genuine element absent from the stated references can count as an error.
- **Start sites are the only target measured in all three additional test species.** Accessibility data exist for annelid and tunicate, with top-ranked shares of 12% and 27%; none of the three has an enhancer-candidate reference ([test coverage](docs/results.md#1-what-was-tested)).

## Documentation

Choose a page by the question you need answered.

| Your next question | Read |
| --- | --- |
| What command should I run, and what do its files mean? | [docs/usage.md](docs/usage.md), including HTTP and Python APIs |
| Which detector or combiner should I use, and what trained it? | [docs/reference-detectors.md](docs/reference-detectors.md) |
| How accurate is it by species, including confidence intervals? | [docs/results.md](docs/results.md) |
| What do the terms mean? | [docs/glossary.md](docs/glossary.md) |
| How does each step work? | [docs/methodology.md](docs/methodology.md) |
| What did the six checks test? | [docs/checks.md](docs/checks.md): training seed, cattle reference, another gene predictor, regions Borzoi was not trained on, AlphaGenome's organism setting and bundled files through package scanning |
| How were species, labels, splits and measures chosen? | [docs/protocol.md](docs/protocol.md), including scripts |
| Why was each design choice made? | [docs/design-evidence.md](docs/design-evidence.md) |
| Which of the 24 sequence models can I run, and under what licence? | [docs/encoders.md](docs/encoders.md), including requirements |
| What measured the bundled probes' rankings and chromosome scans? | [docs/probe-results.md](docs/probe-results.md) |
| How do twenty frozen-encoder constructions compare? | [docs/encoder-benchmark.md](docs/encoder-benchmark.md): nineteen single models and GENERator-v2 with Borzoi |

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
