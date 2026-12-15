# Bundled detectors and combiners

This page identifies every bundled detector and combiner, the labels used to fit it, and the evidence that supports choosing it.

### What was scored

Fine-tuned detectors learn labels on genome-wide tiles, each a 500 bp scored window; frozen-encoder probes learn labels on element-centred windows. [Genome-tile AP](results.md) and [probe ranking and chromosome-scan results](probe-results.md) answer these different questions. AP means average precision over a ranking. The eight [cross-validation species](glossary.md#leave-one-out-species) are each scored by a detector trained without that species and its fold partner. Cattle, the sea anemone *Nematostella* and the yeast *Candida* are independent test species and supply no fitting labels. Detailed species panels and label rules are below.

- [Which detector for which genome](#which-detector-for-which-genome)
- [Catalogue](#catalogue)
- [What is predicted](#what-is-predicted)
- [Combiners](#combiners)
- [Training data](#training-data)
- [Limits](#limits)
- [Reproducing](#reproducing)

## Which detector for which genome

Start with the target's fine-tuned detector where the tile tests support it; use the catalogue to find optional probe comparisons and CPU baselines. “Recommended” below means a starting point within the linked measurements, “alternative” means another supported input mode or a CPU baseline, and “comparison only” means that the evidence does not establish a deployment preference. A poor transfer result is marked “not recommended” for that species only.

The choices below separate tile-ranking evidence from historical chromosome scans.

| Target and genome | Detector to try | Status and measured workload |
| --- | --- | --- |
| Start sites, species in [the tile results](results.md#2-transcription-start-sites) | `promoter-generator-ft` | recommended starting point; per-species AP, using refits for cross-validation; compare gene inputs with [combiner AP differences](results.md#3-gene-models-and-annotations) |
| Accessible chromatin, mouse | `open_chromatin-generator-borzoi` | comparison only; [historical chromosome-scan precision and recall](probe-results.md#scans-of-a-held-out-chromosome), with mouse excluded from probe fitting but included in Borzoi assay training |
| Accessible chromatin, measured non-mammalian species | `open_chromatin-generator-ft` | recommended starting point in zebrafish, fruit fly, nematode worm *C. elegans*, thale cress *Arabidopsis* and budding yeast; [distal-tile AP](results.md#4-accessible-chromatin-away-from-genes); not recommended for the poor independent Candida result |
| Enhancer candidates, rat or cattle | `enhancer-generator-borzoi` | comparison only; the [historical candidate-AP comparison](results.md#5-enhancer-candidates) establishes no bundled winner because its encoder reading and head differ; see the [direct bundled-file check](checks.md#6-the-bundled-files-through-the-scan-path) |
| Enhancer candidates, other measured species | `enhancer-generator-ft` | recommended starting point within the [per-species candidate AP](results.md#5-enhancer-candidates); rankings vary by species |
| Any target, without a GPU | `promoter-kmer`, `open_chromatin-kmer`, `enhancer-kmer` | alternative CPU composition baselines; [probe measurements](probe-results.md#accuracy-on-held-out-species) use different training tables and do not measure an arbitrary genome |

The direct bundled-file check finds lower AP for the combined Borzoi files than for fine-tuned files in cattle and, for accessibility over all tiles, in the sea anemone. Historical tile-probe comparisons concern different fitted models from the bundled frozen probes.

The evidence families use the following configurations.

| Evidence family | Encoder reading | Fitted model | Species excluded from fitting |
| --- | --- | --- | --- |
| Fine-tuned tile results | GENERator layer 13, last token, with flank | fine-tuned detector | scored cross-validation species and fold partner; independent test species supply no labels |
| Historical tile probes in results.md | GENERator layer 13, last token, alone or joined with Borzoi; k-mer comparator; DNABERT-2 not included | standardised AdamW-trained linear head, including the k-mer comparator | scored species alone |
| Bundled classification probes | GENERator final layer, mean pooling, no GENERator flank; other families below | standardised logistic regression | mouse and rat; rat selects thresholds and regularisation |

Bundled probes have separate [ranking and chromosome-scan evidence](probe-results.md#accuracy-on-held-out-species), with any refitting or training-table changes identified there. Independent-test-species measurements exist for fine-tuned detectors and combiners; historical probe scores describe only their stated fitted models.

For a phylum absent from the training panel, the sea-anemone results support start-site detection and comparison with a gene-model combiner. Accessible-chromatin transfer is poor there, and enhancer candidates were not measured; see [start sites](results.md#2-transcription-start-sites), [accessibility](results.md#4-accessible-chromatin-away-from-genes) and [enhancer candidates](results.md#5-enhancer-candidates).

For threshold calibration, masking and adaptation, use the [scan recipes](usage.md#scan-a-genome) and [adaptation recipe](usage.md#adapt-a-detector).

## Catalogue

`bridge detectors` lists 25 bundled detectors and `bridge combiners` lists two bundled combiners. Every loadable name appears below; use a name wherever a detector or combiner directory is accepted. A probe is a linear model on a frozen encoder, whose weights stay fixed during probe fitting.

Training abbreviations in the catalogues link to the full species lists: **tile panel** means the [fine-tuned label-source panel](#fine-tuned-training-panel), with rat used only to set thresholds; **region panel** and **reference panel** mean the [probe species panel](#probe-training-panel-and-splits), with mouse excluded from fitting and reserved for stored test metrics, and rat used for validation, thresholds and regularisation. No independent test species contributes fitting labels. “Transfer AP” links to per-species results, not an assurance for every genome.

### Fine-tuned detectors

These detectors read GENERator-v2 1.2B at layer 13 with last-token pooling, a rank-16 adapter per detector, and a 500 bp flank on each side of the tile. GPU use is recommended; CPU scoring is slower. They train for two epochs on the tile panel, and their stored test metrics concern a held-back human chromosome.

| Loadable name | Element | Encoder and reading | Trained on | Measured where and by what | Status |
| --- | --- | --- | --- | --- | --- |
| `promoter-generator-ft` | start sites | fine-tuned GENERator, as above | tile-panel start-site labels | [transfer AP by species](results.md#2-transcription-start-sites); [scan-path check](checks.md#6-the-bundled-files-through-the-scan-path) in sea anemone and Candida; cattle scan path not measured | recommended starting point |
| `open_chromatin-generator-ft` | accessible chromatin | fine-tuned GENERator, as above | tile-panel accessibility labels | [distal transfer AP](results.md#4-accessible-chromatin-away-from-genes); scan-path check in cattle, sea anemone and Candida | recommended starting point in the measured non-mammalian cross-validation species; not recommended for Candida transfer |
| `enhancer-generator-ft` | enhancer candidates | fine-tuned GENERator, as above | tile-panel candidate labels | [distal candidate AP](results.md#5-enhancer-candidates); scan-path AP in cattle; sea anemone and Candida have no reference | recommended starting point within per-species evidence |

### GENERator–Borzoi probes

These GPU probes join frozen GENERator-v2 1.2B final-layer mean-pooled embeddings to the Borzoi trunk, which encodes sequence before the output heads. Combined probes need genomic coordinates because Borzoi reads the surrounding chromosome sequence.

| Loadable name | Element | Encoder and reading | Trained on | Measured where and by what | Status |
| --- | --- | --- | --- | --- | --- |
| `promoter-generator-borzoi` | start sites | frozen GENERator mean + Borzoi trunk | region-panel promoter windows | [species-held-out AUROC and top-1% precision; mouse scan precision and recall](probe-results.md) | comparison only |
| `open_chromatin-generator-borzoi` | accessible chromatin | frozen GENERator mean + Borzoi trunk | region-panel accessibility windows | [ranking and mouse scans](probe-results.md); [bundled-file tile AP](checks.md#6-the-bundled-files-through-the-scan-path) in independent test species | comparison only; cattle tile AP is lower than fine-tuned |
| `enhancer-generator-borzoi` | enhancer candidates | frozen GENERator mean + Borzoi trunk | region-panel candidate windows | [ranking and mouse scans](probe-results.md); bundled-file candidate AP in cattle | comparison only; cattle tile AP is lower than fine-tuned |
| `openness-generator-borzoi` | quantitative openness | frozen GENERator mean + Borzoi trunk | region-panel measured openness | [species-held-out Pearson correlation](probe-results.md#openness-regression) | comparison only |

### Borzoi probes

These GPU probes read the frozen Borzoi trunk densely. Human and mouse supplied Borzoi assay-training data even when omitted from probe fitting.

| Loadable name | Element | Encoder and reading | Trained on | Measured where and by what | Status |
| --- | --- | --- | --- | --- | --- |
| `promoter-borzoi` | start sites | frozen Borzoi trunk, dense | region-panel promoter windows | [species-held-out ranking and mouse scans](probe-results.md) | comparison only |
| `open_chromatin-borzoi` | accessible chromatin | frozen Borzoi trunk, dense | region-panel accessibility windows | [species-held-out ranking and mouse scans](probe-results.md); bundled tile AP not measured | comparison only |
| `enhancer-borzoi` | enhancer candidates | frozen Borzoi trunk, dense | region-panel candidate windows | [species-held-out ranking and mouse scans](probe-results.md); bundled tile AP not measured | comparison only |
| `openness-borzoi` | quantitative openness | frozen Borzoi trunk, dense | region-panel measured openness | [species-held-out Pearson correlation](probe-results.md#openness-regression) | comparison only |

Dense Borzoi scanning averages 16 bins covering 512 bp. Training and reference-window ranking average every bin overlapping a 500 bp window, giving 16 or 17 bins depending on alignment.

### GENERator probes

These GPU probes read frozen GENERator-v2 1.2B final-layer mean-pooled embeddings, without a GENERator flank.

| Loadable name | Element | Encoder and reading | Trained on | Measured where and by what | Status |
| --- | --- | --- | --- | --- | --- |
| `promoter-generator` | start sites | frozen GENERator final-layer mean | region-panel promoter windows | [species-held-out ranking; mouse and compact-genome scans](probe-results.md) | comparison only |
| `open_chromatin-generator` | accessible chromatin | frozen GENERator final-layer mean | region-panel accessibility windows | [species-held-out ranking; mouse and compact-genome scans](probe-results.md); bundled tile AP not measured | comparison only |
| `enhancer-generator` | enhancer candidates | frozen GENERator final-layer mean | region-panel candidate windows | [species-held-out ranking; mouse and fly scans](probe-results.md); bundled tile AP not measured | comparison only |
| `openness-generator` | quantitative openness | frozen GENERator final-layer mean | region-panel measured openness | [species-held-out Pearson correlation](probe-results.md#openness-regression) | comparison only |

### DNABERT-2 probes

These GPU probes read frozen DNABERT-2 final-layer mean-pooled embeddings. Their bundled training table is larger than the region benchmark used for the refitted comparisons.

| Loadable name | Element | Encoder and reading | Trained on | Measured where and by what | Status |
| --- | --- | --- | --- | --- | --- |
| `promoter-dnabert2` | start sites | frozen DNABERT-2 final-layer mean | reference-panel promoter windows | [region-benchmark refit AUROC and top-1% precision](probe-results.md); stored mouse metrics via `bridge info` | comparison only |
| `open_chromatin-dnabert2` | accessible chromatin | frozen DNABERT-2 final-layer mean | reference-panel accessibility windows | region-benchmark refit ranking; stored mouse metrics; bundled tile AP not measured | comparison only |
| `enhancer-dnabert2` | enhancer candidates | frozen DNABERT-2 final-layer mean | reference-panel candidate windows | region-benchmark refit ranking; stored mouse metrics; bundled tile AP not measured | comparison only |
| `openness-dnabert2` | quantitative openness | frozen DNABERT-2 final-layer mean | reference-panel measured openness | [region-benchmark refit Pearson correlation](probe-results.md#openness-regression); stored mouse metrics | comparison only |
| `regulatory-dnabert2` | overlapping regulatory labels | frozen DNABERT-2 final-layer mean | reference-panel measured feature labels | stored mouse metrics via `bridge info`; no transfer result reported here | comparison only |

### K-mer probes

These CPU composition baselines use canonical 6-mer frequencies, which combine reverse complements.

| Loadable name | Element | Encoder and reading | Trained on | Measured where and by what | Status |
| --- | --- | --- | --- | --- | --- |
| `promoter-kmer` | start sites | canonical k-mer frequencies | reference-panel promoter windows | [region-benchmark refit ranking and compact scans; historical mouse scan](probe-results.md) | alternative CPU baseline |
| `open_chromatin-kmer` | accessible chromatin | canonical k-mer frequencies | reference-panel accessibility windows | region-benchmark refit ranking and compact scans; historical mouse scan; bundled tile AP not measured | alternative CPU baseline |
| `enhancer-kmer` | enhancer candidates | canonical k-mer frequencies | reference-panel candidate windows | region-benchmark refit ranking; historical mouse scan; bundled tile AP not measured | alternative CPU baseline |
| `openness-kmer` | quantitative openness | canonical k-mer frequencies | reference-panel measured openness | [region-benchmark refit Pearson correlation](probe-results.md#openness-regression); stored mouse metrics | comparison only |
| `regulatory-kmer` | overlapping regulatory labels | canonical k-mer frequencies | reference-panel measured feature labels | stored mouse metrics via `bridge info`; no transfer result reported here | comparison only |

### Shared probe inputs and licences

Probe windows span 500 bp. GENERator and DNABERT-2 probes average forward and reverse-complement embeddings; Borzoi does not. All models can run on CPU, slowly where GPU use is recommended.

Scanning requires a genome FASTA; combined probes read each window in its genomic surroundings. Probe training additionally needs a labelled sequence table; combined probes also need a genome and coordinate-bearing window names. See [required training inputs](usage.md#prepare-training-inputs).

Fine-tuned GENERator weights are MIT. Combined GENERator–Borzoi weights carry both MIT and CC BY 4.0 licences. All encoder weight licences, including DNABERT-2's checkpoint-card caveat, are in the [encoder catalogue](encoders.md#encoder-catalogue).

## What is predicted

Fine-tuned detector scores rank tile labels; probe scores rank labels on element-centred windows. These distinct label definitions determine which results apply to each family.

The [tile and lattice definitions](glossary.md#scoring-geometry) distinguish the non-overlapping units used by the combiner from overlapping windows in [genome scanning](usage.md#scan-a-genome).

### Fine-tuned detector labels

The fine-tuned detectors use the chromosome-wide tile rules of [the protocol](protocol.md#targets-and-label-rules).

- **`promoter-generator-ft`:** a positive tile contains a reference transcription start site. A negative tile has no reference start within 250 bp; where additional measured start clusters are available, tiles touching a non-reference cluster are also excluded.
- **`open_chromatin-generator-ft`:** at least 250 bp of a positive tile is accessible in two or more samples; zebrafish developmental stages and the four dicots' published leaf sets require one sample or set instead. A negative tile overlaps no accessible region from any sample.
- **`enhancer-generator-ft`:** a positive tile lies more than 1 kb from every reference and annotated gene start. At least 250 bp of the tile must overlap enhancer candidates in each of two or more retained contexts, meaning tissues, cell types or developmental stages. A negative tile satisfies the same distance rule and overlaps no enhancer candidate from any context.

Ambiguous tiles and N-rich tiles are excluded under [the protocol's label rules](protocol.md#targets-and-label-rules).

An enhancer candidate is an assay-derived interval; reporter-tested activity is a separate target. Human and mouse use ENCODE distal enhancer-like elements instead of the general context-count rule; other species use filtered EnhancerAtlas contexts, with [label definitions and exceptions](protocol.md#targets-and-label-rules). Enhancer scores next to gene starts are undefined by training because the training examples are distal; [usage.md](usage.md#candidate-enhancers) explains how to use these scores.

### The probe detectors

Probes use centred windows, with quantitative `openness` and overlapping `regulatory` targets.

- **`promoter`:** the window is centred on an EPDnew reference transcription start site.
- **`open_chromatin`:** an accessibility peak covers at least half of the central 200 bp in at least two panel samples. Assays are ATAC-seq, assay for transposase-accessible chromatin sequencing, or DNase-seq for some plants. Zebrafish requires one of five replicate-reproducible developmental stages.
- **`enhancer`:** the window is centred on an accessible region beyond 2 kb of every start in the combined EPDnew and available RefSeq start set, or 1 kb in fly and worm. Accessibility must cover at least half of the central 200 bp in at least one sample. H3K27ac marks acetylated histone H3 lysine 27. Its peaks must cover at least 100 bp of the 500 bp window in each of two experiments. Zebrafish instead requires an active-enhancer chromatin state at one stage or more.
- **`openness`:** the quantitative target is the fraction of panel samples in which the window is open, from 0 to 1.
- **`regulatory`:** each window has one label per feature. The `promoter` label requires its centre within 100 bp of an EPDnew start site. Other labels follow the rules above, except a promoter window cannot also be an enhancer candidate. Partial evidence or missing species data leaves labels undecided.

Probe enhancer candidates are distal accessible regions supported by an active histone mark. Specificity against other accessible chromatin and reporter-tested activity require separate measurements.

Bundled binary classification probes use uniformly sampled genomic backgrounds, not inaccessible-only negatives. The enhancer-candidate genomic background excludes H3K27ac peaks and their flanks but can include accessible or start-proximal sequence; its separate G+C-matched background has stricter exclusions. Openness and regulatory tasks retain measured targets on uniformly sampled windows rather than assigning every such window the background label.

## Combiners

Use `tss-genes` for predicted gene models and `tss-annotation` for a curated annotation. Both require the genome and the three fine-tuned detectors; neither uses a Borzoi-joined probe.

The combiners differ in gene input and the information extracted from it.

| Loadable name | Element | Encoder inputs and gene information | Trained on | Measured where and by what | Status |
| --- | --- | --- | --- | --- | --- |
| `tss-genes` | start sites | three fine-tuned detector scores; predicted GFF3/GTF genes; one transcript selected per gene, exons, coding sequence and explicit or inferred 5′ UTR | eight cross-validation species, using Helixer genes | [combiner AP differences](results.md#3-gene-models-and-annotations); [AUGUSTUS substitution](checks.md#3-gene-models-from-another-predictor) | alternative when predicted genes are available; compare the per-species result |
| `tss-annotation` | start sites | three fine-tuned detector scores; curated GFF3/GTF annotation; 5′ end of every transcript | eight cross-validation species | [combiner AP differences](results.md#3-gene-models-and-annotations) | alternative when curated annotation is available |

Files from Helixer, AUGUSTUS, BRAKER, NCBI and Ensembl are read. The bundled gene-model combiner was trained on Helixer; AUGUSTUS without untranslated regions was also measured in [checks.md §3](checks.md#3-gene-models-from-another-predictor). Accuracy with the other listed sources is not measured. Supply the whole assembly because genome-wide feature ranks affect scores; transcript selection, UTR inference and the derived feature inventory are defined in [methodology.md](methodology.md#gene-models-and-the-combiner).

The combiners train on tiles of the eight cross-validation species using [`scripts/lattice/export_combiners.py`](../scripts/lattice/export_combiners.py). Each training tile carries scores from fine-tuned detectors trained without its species and fold partner. Cross-validation trees are refitted without the scored species; deployment and independent-test-species scoring use trees fitted on all eight.

Combiner test species are excluded from tree fitting, but need not be excluded from every detector used to produce the trees' training features. This makes the cross-validation a partly nested detector-and-combiner evaluation; [methodology.md](methodology.md#gene-models-and-the-combiner) gives the fold dependencies.

## Training data

Fine-tuned detectors and probes use different species panels and splits. In the source lists below, rat supplies threshold-setting data only, not detector weight-fitting rows. For probes, rat also selects regularisation, while mouse supplies stored test metrics and no fitting rows.

The species figure describes supervised fitting and evaluation of fine-tuned detectors only, not the probe panel or encoder pre-training. Probe provenance is listed [separately](#probe-training-panel-and-splits).

![Species and assay-source matrix for fine-tuned detectors only](figures/species.svg)

### Fine-tuned training panel

Fine-tuned training draws up to 3,000 positive tiles and up to 9,000 uniformly sampled negative tiles per species. Four negatives per positive are drawn before those caps, so the ratio is three per positive when both caps apply and four with fewer positives; small genomes with few negative tiles have fewer. Every tile is stored with up to 500 bp on either side by [`scripts/lattice/flank_tables.py`](../scripts/lattice/flank_tables.py). Test megabases and a margin are excluded from training under [the protocol](protocol.md#blocks-tiles-and-lattices); budding yeast is tested whole and has no such exclusion.

**Promoter label sources, including threshold-only rat:** the following species and assemblies supply [EPDnew](https://epd.expasy.org) promoter collections.

- human, hg38
- macaque, rheMac8
- mouse, mm10
- rat, rn6
- dog, canFam3
- chicken, galGal5
- zebrafish, danRer11, lifted from danRer7
- fruit fly, dm6
- honeybee, Amel_4.5
- nematode worm *C. elegans*, ce11, lifted from ce6
- thale cress *Arabidopsis*, TAIR10
- maize, B73 RefGen_v3
- budding yeast, sacCer3
- fission yeast, ASM294v2
- malaria parasite *Plasmodium falciparum*, ASM276v2

YeasTSS supplies additional CAGE start clusters, as described by [McMillan et al. 2019](https://doi.org/10.1093/database/baz048) and [YeasTSS](http://www.yeastss.org). For each annotated gene, training uses the strongest cluster from 1,000 bp upstream to 100 bp downstream if expression reaches 1 tag per million.

- *Kluyveromyces lactis*, ASM251v1
- *Yarrowia lipolytica*, ASM252v1
- *Saccharomyces paradoxus*, ASM207905v1
- *Naumovozyma castellii*, ASM23734v1
- *Schizosaccharomyces japonicus*, SJ5

**Accessible-chromatin label sources, including threshold-only rat:** the source groups below identify species, assemblies and assays.

- human, mouse, rat, fruit fly, *C. elegans*, ce11, and budding yeast: [ChIP-Atlas](https://chip-atlas.org) ATAC-seq peaks from MACS2 with q < `1e-5` and 24 experiments per species.
- zebrafish, danRer11: [DANIO-CODE](https://danio-code.irb.hr) reproducible ATAC-seq regions of five developmental stages.
- *Arabidopsis*; maize, B73 RefGen_v4; sorghum, NCBIv3; *Setaria italica*, v2.0; *Brachypodium distachyon*, v3.0: [PlantDeepSEA](https://xielab.hzau.edu.cn/PlantDeepSEA/) peaks of 9 to 19 ATAC-seq and DNase-seq samples per species. PlantDeepSEA labels Brachypodium Bd21-3 v1.1, but its chromosome lengths are those of v3.0.
- pig, Sscrofa11.1: ATAC-seq peaks of eight tissues in two animals, GEO series GSE158414.
- chicken, GRCg6a: 34 ATAC-seq peak sets with 17 tissue labels and two samples each from the FAANG chicken atlas, Figshare article 20032103.
- *Eutrema salsugineum*, Eutsalg1_0; soybean, Glycine_max_v2.0; common bean, PhaVulg1_0; poplar, Pop_tri_v3: the published set of leaf accessible regions of each species, GEO series GSE128434, Lu et al. 2019.

**Enhancer-candidate label sources, including threshold-only rat:** human and mouse use distal enhancer-like elements from the [ENCODE registry](https://screen.wenglab.org), version 4. Rat, zebrafish, fruit fly, *C. elegans*, *Arabidopsis*, pig and chicken use [EnhancerAtlas 3.0](http://singlecelldb.com/EnhancerAtlas3/downloadv3.php) consensus enhancer candidates from contexts that passed the check.

Twenty species supply start sites, eighteen accessible chromatin and nine enhancer candidates. These source counts include rat, which only sets thresholds. Pig is a relative of cattle. Cattle, *Nematostella* and *Candida* are the independent test species of [results.md §1](results.md#1-what-was-tested).

Bundled fine-tuned detectors train on the table species except rat, using the configuration in [the catalogue](#fine-tuned-detectors) and the [training script](../scripts/lattice/ft2_job.py). Stored call thresholds assume 1% positive windows; use `--call-fraction` in a new genome.

Transfer accuracy in [results.md](results.md) is estimated using matched two-epoch training runs with each scored cross-validation species and its fold partner removed, and the bundled fine-tuned detectors on independent test species. Seed sensitivity for tile-only detectors is in [checks.md §1](checks.md#1-training-seed). Related-species effects are in [design-evidence.md](design-evidence.md#do-related-training-species-help); a relative does not guarantee transfer, as Candida accessible chromatin shows.

### Probe training panel and splits

Bundled probes train on all species of their table except rat and mouse. Rat selects thresholds and regularisation; stored mouse metrics are available through `bridge info`. Stored classification thresholds assume 1% positive windows; openness regression has no call thresholds. Mouse is excluded from probe fitting, while Borzoi pre-training includes mouse.

The source groups below give the probe panel's species, assemblies and assays.

- promoter: human, hg38; macaque, rheMac8; mouse, mm10; rat, rn6; dog, canFam3; chicken, galGal5; zebrafish, danRer7; fruit fly, dm6; honeybee, Amel_4.5; *C. elegans*, ce6; *Arabidopsis*, TAIR10; maize, B73 RefGen_v3; budding yeast, sacCer3; fission yeast, ASM294v2; *Plasmodium falciparum*, ASM276v2. [EPDnew](https://epd.expasy.org) promoter collections.
- open chromatin, openness: human, mouse, rat, fruit fly, *C. elegans*, ce11, and budding yeast. [ChIP-Atlas](https://chip-atlas.org) ATAC-seq peaks from MACS2 with q < `1e-5` and 24 experiments per species.
- zebrafish, danRer11. [DANIO-CODE](https://danio-code.irb.hr) reproducible ATAC-seq regions of five developmental stages.
- *Arabidopsis*. [PlantDeepSEA](https://xielab.hzau.edu.cn/PlantDeepSEA/) peaks of 14 ATAC-seq and 5 DNase-seq samples.
- enhancer: human, mouse, rat, fruit fly, *C. elegans*. ChIP-Atlas H3K27ac peaks of 16 experiments per species, with the accessibility panels above and RefSeq transcript starts from UCSC `refGene`.
- zebrafish. DANIO-CODE chromatin states, RefSeq transcript starts.
- regulatory: the eight species with the accessible-chromatin panels listed above.

Human and mouse open-chromatin backgrounds and G+C-matched enhancer backgrounds exclude ENCODE candidate cis-regulatory elements, registry V3; genomic enhancer backgrounds and promoter backgrounds do not apply that exclusion. Uniformly sampled openness and regulatory windows carry their measured values or labels rather than being forced to background. ChIP-Atlas experiments are used only with at least 60% mapped reads and a genome-specific minimum peak count. Selection cycles through cell-type classes to avoid tissue dominance under [the panel rules](../scripts/reference/panels.json).

Reference tables from `build.py` contain up to 2,000 positives per species and feature, as many G+C-matched windows and three times as many genomic background windows. They train bundled `-kmer` and `-dnabert2` probes and support the [base-composition control](probe-results.md#how-much-is-base-composition).

The region benchmark from `regions.py` contains random 114,688 bp regions with up to 500 positive and 1,500 genomic background windows per species and target. It trains bundled `-generator`, `-borzoi` and `-generator-borzoi` probes. The [held-out-species ranking tests](probe-results.md#accuracy-on-held-out-species) refit each encoder on this smaller benchmark, including `kmer` and `dnabert2`, whose bundled versions instead train on the larger reference tables. Grass rows additionally change the training panel.

## Limits

Scores describe sequence-based reference labels, with one score per locus shared across cell types. Enhancer detectors rank assay-derived candidates; reporter-tested activity is a separate measurement in [results.md §7](results.md#7-enhancer-activity).

Probe ranking evidence covers element-centred windows and a smaller species panel than fine-tuned training. Historical tile-probe results use the distinct encoder readings and head recipes in [the evidence-family table](#which-detector-for-which-genome), including the non-mammalian distal-accessibility comparison in [results.md §4](results.md#4-accessible-chromatin-away-from-genes). Borzoi-based detectors include human and mouse assay exposure.

## Reproducing

Rebuild fine-tuned detector and combiner inputs with [the protocol scripts](protocol.md#scripts-versions-and-data-sources). Probe detectors use the tables written by [`scripts/reference/`](../scripts/reference).

```bash
python scripts/reference/build.py   --cache CACHE --out TABLES     # reference tables: downloads 22 GB of genomes
python scripts/reference/regions.py --cache CACHE --out BENCH      # region benchmark
```

