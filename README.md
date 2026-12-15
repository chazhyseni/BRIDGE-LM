# BRIDGE-LM

BRIDGE-LM ranks genome sequence for transcription start sites, accessible chromatin and enhancer candidates, then writes candidate intervals and score tracks for a genome browser.

**Start with sequence alone.** The input is an assembled genome; no functional data or gene annotation is required. Each score describes a 500 bp window, called a tile when windows do not overlap. A start-site prediction therefore identifies a window containing a possible transcript start, not its exact base. Enhancer scores predict chromatin-assay labels; enhancer activity requires separate evidence.

Experimental mapping normally uses CAGE for transcript starts, ATAC-seq for accessible chromatin and ChIP-seq for enhancer marks; BRIDGE-LM predicts these assay labels from assembled DNA.

The three fine-tuned detectors learned from mapped elements in the training species listed here.

| Prediction | What a high-scoring window suggests | Species supplying detector-training labels, count |
| --- | --- | --- |
| Start-site window, called a promoter by the detector | A transcript may begin in the window | 19 |
| Accessible chromatin | DNA may be accessible in ATAC-seq or DNase-seq | 17 |
| Enhancer candidate | DNA away from gene starts may carry enhancer-like chromatin labels | 8 |

The start-site training species span animals, plants and yeasts. These counts describe training coverage; use the named-species measurements below to judge transfer evidence.

## How accurate it is

**Start-site ranking beats random ranking in every tested species; distal-element ranking varies much more.** Accuracy for an untested genome and for the final merged BED calls is not measured.

**Top-ranked share** is the percentage labelled positive among the N highest-scoring tiles, where N is the number of tiles labelled positive; a random ranking gives the percentage of all scored tiles that are labelled positive.

If there are 500 positive test tiles, take the 500 tiles ranked highest. Ties at the cut share the remaining places, and the same share of all positive tiles is recovered. Values below are rounded percentages; higher detector or combiner shares are better. Selection fractions differ across species, so these are not equal-cutoff comparisons. Average precision, or AP, is a separate whole-ranking measure used in [the results tables](docs/results.md).

An annotation combiner joins detector scores, sequence descriptors and curated transcript positions into one start-site score per tile.

The start-site detector ranks labelled tiles above random in every species shown. For human, the detector's top-ranked share is 62%, the annotation combiner's is 72%, and random ranking gives 0.5%.

| Species | Detector top-ranked share, % | Annotation combiner top-ranked share, % | Random ranking, % |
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

Distal accessibility ranges from random-level ranking in sea anemone to stronger enrichment in other species, while enhancer measurements cover fewer species. In human, **32%** of the detector's top-ranked accessibility tiles have that label, compared with **2.0%** for random ranking.

| Species | Accessibility detector top-ranked share, % | Accessibility random ranking, % | Enhancer detector top-ranked share, % | Enhancer random ranking, % |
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

- **Construction:** ranked 500 bp test tiles, using fine-tuned GENERator-v2 detectors and, for the annotation column, a start-site combiner. Merged calls from `bridge scan` and `bridge combine` were not measured.
- **Species:** the first eight rows are [cross-validation species](docs/glossary.md#cross-validation-species), each scored by a detector trained without it and its fold partner. Cattle, sea anemone and *Candida* are the independent test species. The annelid, tunicate and alga are additional test species with [inferred nuclear-genome absence from pre-training](docs/protocol.md#species-absent-from-pre-training). These groups describe fitting exclusions and provenance, not blind estimates for every unrepresented clade or independence from all design choices.
- **Labels:** reference transcript starts; ATAC-seq or DNase-seq accessibility; species-specific chromatin catalogues for enhancer candidates. Distal tiles are more than 1 kb from every reference and annotated start. Ambiguous or ineligible tiles are excluded, so random shares describe eligible test tiles, not necessarily the whole genome.

<details>
<summary>Exact scoring construction and comparison with package scanning</summary>

The detector columns use GENERator-v2-1.2b at layer 13 with last-token pooling, 500 bp tiles, 500 bp flanks and two fine-tuning epochs. The other six species use the same adapter and probe weights as the bundled `*-generator-ft` files. The evaluation job read padded-block substrings under GPU bfloat16 autocast.

Through the package's scanning implementation at one window per tile, the bundled accessibility file matched evaluation AP to within 0.001 in cattle, sea anemone and *Candida*. The bundled promoter file did so in sea anemone and *Candida*; it was not checked in cattle. The bundled enhancer file did so in cattle, the only one of these three with an enhancer reference. Default overlapping-window scanning remains unmeasured ([check 6](docs/checks.md#6-the-bundled-files-through-the-scan-path)).

The annotation combiner is refitted without each cross-validation species, or on all eight for the other six species. Its ranks are computed over the test lattice, the evaluated collection of tiles, rather than a whole assembly. See the [scoring protocol](docs/protocol.md#blocks-tiles-and-lattices) for construction and pre-training provenance.

</details>

In the human test tiles, about 1 in 185 holds a reference start site; among the selected top tiles, 62.5 in 100 do before rounding. This detector was trained without human and its fold partner, fruit fly. The bundled promoter detector includes human in training.

The start-site figure shows ranking above random in all fourteen tested species, comparing the detector with predicted-gene and annotation combiners.

![Start-site top-ranked share by species for the detector and two combiners, with random ranking shown separately](docs/figures/accuracy-start-sites.svg)

Start-site detector shares are about 4 to 350 times the random share. The weakest are green alga at 30% against random 2.3%, and nematode worm at 34% against random 3.6%.

- **A curated annotation often improves ranking.** Its combiner raises top-ranked share in eleven of fourteen species, including sea anemone from 54% to 65% and green alga from 30% to 43%. In *Arabidopsis* and the two yeasts it lowers that share by at most 2.4 percentage points. It exceeds ranking by distance to an annotated start in thirteen species; that baseline gives 22% in cattle and 14% in the worm.
- **Predicted gene models help less consistently.** Helixer-based combinations raise top-ranked share by about 7 points in fruit fly and green alga and lower it by about 3 in the two yeasts. Their mean AP gain is unresolved across cattle, sea anemone and *Candida*, but resolved across annelid, tunicate and alga. Here, “resolved” means the 95% interval excludes zero ([comparison](docs/results.md#3-gene-models-and-annotations)).

The distal-element figure shows how ranking depends on species and target, comparing each detector with G+C content and random ranking.

![Distal accessibility and enhancer-candidate top-ranked shares by species, compared with G+C content and random ranking](docs/figures/accuracy-distal.svg)

Accessible-chromatin detector shares are about 3 to 62 times random in twelve of thirteen species with data. These comparisons measure ranking variation, not its cause.

- **Other reference labels do not validate the target label.** In human, 32% of the selected accessibility tiles match the accessibility reference. Counting accessibility, start-site or enhancer-candidate labels gives 57%; the extra labels do not establish accessibility, and the remaining tiles' biological status is unknown.
- **Rat enhancer recovery is higher for labels seen in more assayed contexts.** The detector recovers 23% of enhancer-candidate tiles recorded in two tissues or cell types, compared with 70% of those recorded in five or more. This association does not explain every missed element. A tile's single score cannot identify its active tissue.
- **Use the fine-tuned files before the bundled Borzoi alternatives.** In cattle, accessibility top-ranked shares are 26% for `open_chromatin-generator-borzoi` and 33% for `open_chromatin-generator-ft`; enhancer shares are 25% and 28%, respectively. Both AP differences are resolved. The Borzoi accessibility file is lower over all sea-anemone tiles, unresolved on its distal tiles, and unresolved against the fine-tuned file in *Candida* ([check 6](docs/checks.md#6-the-bundled-files-through-the-scan-path)).
- **Accessibility needs particular care in sea anemone, *Candida* and tunicate.** Sea anemone gives 2.2% against random 2.2%. G+C content outperforms the detector in *Candida*, 60% against 43%, and tunicate, 31% against 27%.

<details>
<summary>Separate Borzoi probe measurements</summary>

Probes fitted without the scored species reached accessibility and enhancer top-ranked shares of 41% and 44% in rat, and 35% and 37% in cattle. They read GENERator at layer 13, use a different output head and supply Borzoi's context differently. These unbundled probes are a different construction and do not measure the bundled files.

</details>

Every result with its 95% interval, the comparisons behind these statements, and AP results: [docs/results.md](docs/results.md).

## Which detector for which genome

Start with the fine-tuned detector for your element and use the evidence column to judge how closely the measurements match your genome.

| Your situation | Action | Evidence scope |
| --- | --- | --- |
| human, mouse, rat or cattle | Run the fine-tuned scan commands below for the element you need | Named-species tile rankings above; other mammals have no measured target-species accuracy |
| zebrafish, fruit fly, nematode worm or *Arabidopsis* | Run the fine-tuned scan commands below | Named-species tile rankings; other fish or clades are untested |
| tested yeasts, sea anemone, marine annelid, tunicate or green alga | Start with `promoter-generator-ft`; inspect the accessibility results before trying `open_chromatin-generator-ft` | Enhancer ranking is not measured; accessibility has the failures and missing references shown above |
| any untested genome, including an unlisted mammal or fish | Try the fine-tuned detectors as transfer candidates and retain the chosen cutoff with the output | Accuracy in your genome is not measured |
| CPU only | Use `promoter-kmer`, `open_chromatin-kmer` or `enhancer-kmer` for the corresponding element | Composition baselines run without a GPU; accuracy in an arbitrary new genome is not measured |

An annotation-based combiner improved start-site ranking in eleven of the fourteen species. The bundled `*-generator-borzoi` detectors are not recommended: the direct bundled-file comparison found lower accessibility and enhancer AP in cattle and no improvement elsewhere in sea anemone or *Candida*.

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

**Read `calls/promoter.tsv` first for start-site candidates; load `calls/promoter.bed` and the label-specific bedGraph track into a genome browser for this assembly.** The TSV lists coordinates and scores; BED holds called intervals; `--bedgraph` requests the per-bin score track. High scores rank candidates but do not establish precision in your species. See [output columns and score meaning](docs/usage.md#output-files).

`--call-fraction` selects roughly that fraction of sampled windows by score, subject to ties and class competition. It specifies neither precision nor final base coverage. The example fractions are starting cutoffs, not measured optima for your genome. Inspect `called_fraction` in the JSON output even when no warning appears ([choosing thresholds](docs/usage.md#choose-thresholds)).

### Optional: add gene information for start sites

**Use `--annotation` for a curated annotation, or `--genes` for sequence-predicted gene models.** No annotation is needed for the scans above. Predicted models, for example from [Helixer](https://github.com/weberlab-hhu/Helixer), gave no resolved mean AP gain in the three independent test species. Comparing two output sets without reference labels cannot establish which is more accurate.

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

`--prevalence 0.01` sets calling thresholds assuming 1% of windows hold the element; it is not a target accuracy or final base coverage.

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

Average precision, on a scale from zero to one with higher better, is 0.752 for the detector and 0.830 for the combiner among eligible tiles here, compared with 0.756 and 0.831 over all fruit fly test tiles. AP summarises the full ranking, not top-ranked share or call precision. This is an illustrative region whose original selection procedure is unknown; the fixed stretch in the figure script does not establish its representativeness.

Additional mammalian detectors include Borzoi, a model trained on human and mouse assay tracks. See [how the components work](docs/methodology.md).

<a id="what-it-cannot-do"></a>
## How to interpret candidates

- **Enhancer output prioritises chromatin-labelled candidates.** Activity was tested separately on human and mouse sequences in transgenic mouse embryos: species-excluded enhancer refits achieved AUROC 0.619 and 0.638, respectively. AUROC measures ranking, with random at 0.5 and perfect at 1; these are not measurements of the bundled enhancer file ([results](docs/results.md#7-enhancer-activity)).
- **Each window has one score across cell types.** The score does not identify the tissue in which an element is active.
- **Transfer evidence covers the named species and settings.** Check the [training data](docs/reference-detectors.md#training-data), especially for accessibility; distance from training species alone does not explain every outcome.
- **Accuracy measures reference agreement.** A genuine element absent from the stated references can count as an error.
- **Start sites are the only target measured in all three additional test species.** Accessibility data exist for annelid and tunicate, with top-ranked shares of 12% and 27%; enhancer candidates were not measured in any of the three ([test coverage](docs/results.md#1-what-was-tested)).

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
