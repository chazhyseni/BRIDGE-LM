# Evaluation protocol

This page explains what BRIDGE-LM reads at prediction time, how the evaluated models were fitted, and which experimental labels and measures test their accuracy.

## Scope

**What was scored.** The genome evaluation ranks non-overlapping tiles, each a 500 bp scored window, for transcription start sites, accessible chromatin and enhancer candidates. It covers eight cross-validation species, three independent test species and three species absent from pre-training, defined below. Labels measure agreement with experimental references; reporter-tested sequences separately measure activity in the assayed cells and conditions. Genome-tile ranking and merged `bridge scan` calls are different evaluation objects.

The transfer question is how well these constructions locate elements from an assembled genome and whether a combiner improves on the best single input. Prediction inputs, fitting labels, evaluation labels and prior model exposure are specified separately below. [Results](results.md) reports accuracy, [checks](checks.md) tests robustness, and the [glossary](glossary.md) defines terms.

- [Prediction-time inputs and baselines](#permitted-inputs-and-baselines)
- [How benchmark scoring differs from a scan](#tile-scores-are-not-scan-calls)
- [Training and selection](#training-and-selection)
- [Species and prior exposure](#species-and-prior-exposure)
- [Evaluation tiles](#blocks-tiles-and-lattices)
- [Targets and label rules](#targets-and-label-rules)
- [Measures and uncertainty](#measures-and-uncertainty)
- [When a combination counts](#when-a-combination-counts)
- [Scripts, versions and data sources](#scripts-versions-and-data-sources)

<a id="permitted-inputs-and-baselines"></a>

## Prediction-time inputs and baselines

The input tiers describe information supplied for prediction on the target genome, separately from data used to fit or pre-train a model. Functional assays from that species supply evaluation labels, not permitted prediction inputs. Comparisons use baselines from the same tier.

Sequence-only prediction uses the assembly; the two gene-informed modes add either predicted genes or an existing annotation.

| Prediction-time tier | Target-genome inputs | Matched baselines | Evaluation status |
| --- | --- | --- | --- |
| T0, sequence only | Assembly | G+C content, CpG observed/expected, probes | Evaluated |
| T1, predicted genes | Assembly and predicted gene models | Distance to the nearest predicted gene start | Evaluated |
| T1, annotation | Assembly and an existing annotation, reported separately | Distance to the nearest annotated transcript start | Evaluated |
| T2, additional other-species information | T1 inputs plus genomes, annotations or functional data from other species | not measured | not measured |

T0 probes are linear models fitted to fixed numerical representations, either 6-mer counts or vectors from an encoder whose weights stay fixed during probe fitting. The tier labels do not describe encoder pre-training or detector-fitting resources; those are recorded under [training and selection](#training-and-selection).

<a id="tile-scores-are-not-scan-calls"></a>

### How benchmark scoring differs from a scan

Benchmark scoring ranks individual tiles; `bridge scan` uses overlapping windows to call and merge supported regions.

| Operation | Genome-tile benchmark | Package scan |
| --- | --- | --- |
| Scored object | Non-overlapping tile | Overlapping window or dense-output bin |
| Detector output | Direct output-model score for each tile | Scores combined into window-support votes and called bins |
| Thresholding and boundaries | Ranking, without threshold calibration, support voting or element merging | Threshold calibration, window support and element merging |
| Fine-tuned sequence context | Tile and available flanks inside a padded evaluation block | Scored window and chromosome context |
| Dense-feature geometry | Cores laid from each padded block's start; overlapping bins averaged per tile | Cores anchored to the chromosome; chromosome context read |

[`ft2_job.py`](../scripts/lattice/ft2_job.py) extracts each central tile with up to 500 bp on each side, embeds that substring under CUDA bfloat16 autocast, and applies the detector's output model directly. Independent-species detector scores use the `all` fit; its stored adapter and output weights match the bundled fine-tuned files.

[`lattice_job.py`](../scripts/lattice/lattice_job.py) computes the block-based Borzoi and AlphaGenome features. Identical encoder weights therefore do not make benchmark embeddings identical to package scan embeddings. Genome-tile probes also use a different GENERator read-out and fitting recipe from bundled probes, as specified below.

## Training and selection

Fine-tuned detector refits, frozen probes and combiners have different training examples and exclusion rules. Validation selects thresholds or probe settings; model and recipe selection are separate uses of the species panels.

The constructions below identify which examples fit each model and how the scored species is excluded.

| Evaluated construction | Fitting examples | Scored-species exclusion | Validation or selection |
| --- | --- | --- | --- |
| Fine-tuned detector, cross-validation species | Genome tiles from the feature-specific species panel | Scored species and its fold partner excluded from weight fitting | Mouse validates when rat is held out; otherwise rat validates |
| Fine-tuned detector, other species groups | Bundled fit's genome-tile training table | No fitting labels from the independent test species or species absent from pre-training | Rat's validation labels and one internal chromosome test group excluded from weight fitting |
| Frozen reference-window probe | Centred reference windows from feature-specific species panels; no flanks | Scored species excluded singly | Rotating validation species; fixed AdamW recipe |
| Frozen lattice-tile probe | Lattice tiles from other species | Scored species excluded singly | Probe-fitting construction, separate from bundled package logistic regression |
| Combiner, cross-validation species | Tiles from the other seven cross-validation species | Scored species excluded from tree fitting; upstream detector fitting is non-nested | Combination choices informed by cross-validation results |
| Combiner, other species groups | Tiles from all eight cross-validation species | No detector or tree fitting labels from the other six species | These species also informed the flank choice |

The bundled detector recipe runs for 2 epochs and retains the final checkpoint. Validation sets thresholds without selecting a checkpoint. Probe-versus-detector comparisons also change training tables, training species, validation splits and context, so they measure the complete constructions rather than fine-tuning alone.

For a cross-validation combiner, every training tile receives detector scores from the fixed fold excluding that tile's species and its partner. Detectors scoring the other species can therefore have used labels from the final test species. The path is test-species labels → other-species detector-score features → tree fitting. Excluding the test species from tree fitting leaves this upstream path intact.

Independent test species and species absent from pre-training use detector weights corresponding to the bundled fine-tuned files. Their combiner scores are the three-seed fitting pipeline's outputs; bundled combiners are exported from the same fitting construction and seeds, but scoring those files after reload was not measured by this benchmark. These groups supply no detector or combiner fitting labels; their results informed the flank choice.

Frozen genome-tile probes use GENERator layer 13 with last-token pooling. Bundled `*-generator` and `*-generator-borzoi` probes use final-layer mean pooling and package logistic regression. The frozen-probe genome-tile results measure the former construction, not the bundled probe files.

## Species and prior exposure

The fourteen test species fall into groups defined by fitting and design exposure. Exclusion from detector fitting does not establish absence from encoder pre-training or gene-predictor development.

Each group has its own fitting-label and design-selection history.

| Species group | Members | Fitting-label use | Design-selection use |
| --- | --- | --- | --- |
| Cross-validation species | Human, mouse, rat, zebrafish, fly, nematode *C. elegans*, thale cress *Arabidopsis*, budding yeast | Species-and-partner exclusion for detector scores; single-species exclusion for probes and combiner trees | Model, setting and combination choices |
| Independent test species | Cattle, sea anemone *Nematostella vectensis*, yeast *Candida albicans* | No detector or combiner fitting labels | Results informed the flank choice; cattle also appears in later recipe comparisons |
| Species absent from pre-training | Annelid *Dimorphilus gyrociliatus*, tunicate *Oikopleura dioica*, alga *Klebsormidium nitens* | No BRIDGE-LM fitting labels | Results informed the flank choice |

<a id="leave-one-out-species"></a>

### Cross-validation species

Each cross-validation species has reference start sites and accessible-chromatin labels on one assembly. The eight species informed model and recipe choices; each detector excludes the scored species and its fold partner, while frozen probes exclude the scored species singly. [Combiner fitting](#training-and-selection) is non-nested.

### Independent test species

Cattle, sea anemone and *Candida* test transfer without detector or combiner fitting labels. Their detector scores use the weights and [tile-scoring procedure](#tile-scores-are-not-scan-calls) described above, rather than merged package scans.

No plant qualifies as an independent test species in this test. Barley's EPDnew start sites use assembly MorexV3, while its accessible regions in GEO series GSE128434 use IBSC_v2. Chicken and pig are training species.

### Species absent from pre-training

This group's name denotes inferred nuclear-genome absence from the stored genus-level inventory of the published GENERator-v2 corpus. It is inventory-based evidence, not a complete audit of pre-training sequences. The three species also appear in neither Helixer's published training nor model-selection lists.

The inventory has no *Dimorphilus*, its former name *Dinophilus*, or *Oikopleura* entry. Its seven *Klebsormidium* accessions are chloroplast or plastid genomes in their GenBank records. These species use the detector weights and combiner construction in the [tile-scoring procedure](#tile-scores-are-not-scan-calls) and [fitting table](#training-and-selection).

### Exposure of the encoders and gene predictor

Underlying models have exposure histories separate from the detector and combiner splits.

| Model | Development stage | Data used | Test-species exposure |
| --- | --- | --- | --- |
| GENERator-v2 | Pre-training | Gene-centric regions of annotated eukaryotic genomes, without regulatory labels | Matching genera for the eleven cross-validation and independent test species in the stored inventory; exact species-level exposure not independently established |
| Borzoi | Training | Human and mouse assay tracks | Human and mouse |
| Helixer | Training | Published annotations | Exact species: fly, *C. elegans*, *Arabidopsis* and budding yeast |
| Helixer | Model selection | Published annotations used to select released models | Exact species: human, mouse, rat, zebrafish, cattle, *Nematostella* and *Candida* |

Borzoi and Helixer results on species in their training or selection data measure performance with that prior exposure. Helixer's [released-model overview](https://github.com/usadellab/Helixer/blob/main/docs/model_overview.md) separates the lists. The [GENERator-v2 report](https://doi.org/10.64898/2026.01.27.702015) describes gene-centric pre-training. [Results §1](results.md#1-what-was-tested) summarises the exposure qualification.

Detector training also includes relatives of test species. Pig is a relative of cattle, and *Eutrema* is a relative of *Arabidopsis*. Budding yeast and four yeasts of its subphylum are relatives of *Candida*. No training species is closer to *Nematostella* than another animal phylum.

<a id="blocks-tiles-and-lattices"></a>

## Evaluation tiles

A species' **lattice** is its collection of evaluation tiles. Sampling uses random blocks for most chromosome assemblies, whole genomes for the two yeasts, and long sequences for scaffold assemblies. The lattice retains the genome's share of positive tiles without reweighting.

![Eligible genome tiles are labelled from experiments, ranked by each method and summarised with average precision; sampled blocks, whole yeast genomes and long scaffolds supply different evaluation layouts](figures/evaluation.svg)

Each layout defines where tiles are collected; target-specific exclusions then define which tiles are scored.

| Assembly group | Sampling rule | Setting | Value | Unit |
| --- | --- | --- | ---: | --- |
| Chromosome assemblies | Random, non-overlapping blocks with a fixed seed | Block length | 1 | Mb |
| Larger chromosome assemblies | Sample blocks | Genome-size boundary, above | 500 | Mb |
| Larger chromosome assemblies | Sample blocks | Blocks per genome | 45 | blocks |
| Smaller chromosome assemblies | Sample blocks | Blocks per genome | 20 | blocks |
| Budding yeast and *Candida albicans* | Tile the whole genome because the smaller-genome block allocation does not fit | Whole-genome layout | not applicable | not applicable |
| Species absent from pre-training | Tile every scaffold sequence meeting the length threshold | Minimum sequence length | 100 | kb |

Blocks are resampling units for chromosome-based lattices; sequences are resampling units for scaffold-based lattices.

Tiles with more than 10% N in the central 500 bp are excluded. Training-table construction applies this filter before flank extension, so it does not filter the N fraction of the extended input.

## Targets and label rules

Evaluation labels are assigned in order: apply exclusions, assign positives, then assign negatives. Accessible chromatin and enhancer candidates use **distal** tiles, more than 1 kb from every reference start site and every annotated transcript start; accessibility is also evaluated on all tiles.

A **context** is one tissue, cell type or developmental stage. Kept atlas contexts pass the [context checks](#enhancer-candidate-rules). Intervals from dropped contexts still prevent negative labels.

The common rules below distinguish same-base experiment support from coverage in separate contexts.

| Target | Exclude first | Positive if retained | Negative if retained |
| --- | --- | --- | --- |
| Transcription start site | No reference start inside but one within the start buffer; for annotation-matched references, also an eligible measured start not selected, unless a reference start is inside | Contains a reference start | Every remaining tile |
| Accessible chromatin | Some open-region overlap but too few bases meet the experiment-support rule | Meets the same-base support rule below | No overlap with any open region |
| Atlas enhancer candidate | Touches an atlas interval but fails the per-context coverage rule below | Meets the coverage rule separately in enough kept contexts; qualifying bases may differ between contexts | No overlap with any interval from any context, kept or dropped |

The numerical rules apply to different units: bases, experiments and contexts are counted separately.

| Label rule | Required value | Unit and meaning |
| --- | ---: | --- |
| Start buffer | 250 | bp from a tile lacking a reference start |
| Accessibility supported coverage | 250 | tile bases, each meeting the experiment-support requirement |
| Accessibility experiment support | 2 | experiments covering the same base, or more; species exceptions below |
| Atlas candidate coverage per context | 250 | bp in the union of eligible intervals within each kept context |
| Atlas candidate context support | 2 | kept contexts meeting their own coverage requirement, or more |

Accessibility support counts experiments, not necessarily biological replicates, per base before summing covered tile bases. Atlas coverage is calculated separately within each context. Candidate and accessibility labels share assays and are not independent targets.

### Accessibility experiment panels

Accessibility labels measure support within a selected assay panel, not accessibility in every tissue or condition. For ChIP-Atlas species, [`sources.py`](../scripts/reference/sources.py) requires at least 60% mapped reads and assembly-specific minimum peak counts, removes descriptions containing spike-in evidence, and tries experiments until up to 24 usable ATAC-seq files are obtained.

Cell-type classes and their cell types are visited in sorted, interleaved order; experiment IDs within each cell type are shuffled with a fixed seed. This is not a random tissue sample. Download failures or too few peaks can skip an experiment. [`panels.json`](../scripts/reference/panels.json) pins the IDs; zebrafish, plants and independent test species use the separate sources listed here and in the [detector catalogue](reference-detectors.md#training-data).

The human panel's 24 IDs include 11 tumour-associated contexts: A2780, AU565, 143B, 1205Lu, 697, AN3 CA, 22Rv1, A549, AGS, epithelioid sarcoma and 93T449. Other entries include 293 and 16HBE14o- cell lines, organoids, differentiated stem cells and some tissues.

### Reference start sites

Cross-validation species use [EPDnew](https://epd.expasy.org/epd/) promoters, selected from mapped transcript 5′ ends. Other species use measured start clusters, groups of nearby transcript 5′ ends; cap analysis of gene expression, or CAGE, is one assay measuring these ends.

Each cluster becomes one reference coordinate: its dominant start position, or in cattle, where only cluster spans are supplied, the cluster's strand-specific 5′ end. It is stored as the BED start of a one-base interval, rather than the original span's midpoint.

Annotation matching selects the highest-expression eligible cluster for each annotated transcript start.

| Selection requirement | Value | Unit or rule |
| --- | ---: | --- |
| Strand | not applicable | Cluster and annotated transcript must share a strand |
| Search upstream of annotated start | 1,000 | bp |
| Search downstream of annotated start | 100 | bp |
| Minimum expression | 1 | tag per million |
| Minimum sample support where samples are listed | 2 | samples |

Independent test species also have an annotation-independent label retaining every measured start that passes the expression and sample rules above. This alternate label omits annotation matching and its unmatched-cluster exclusion.

The alternate start-site label uses qualifying measured starts, after the common unknown-base exclusion.

| Label | Exclude first | Positive if retained | Negative if retained |
| --- | --- | --- | --- |
| Annotation-independent measured start | No qualifying measured start inside, but one within the start buffer | Contains any measured start passing the expression and sample-support rules | Every remaining tile, with no qualifying measured start within the buffer |

#### Reference-start agreement

Reference-start agreement with annotation is lower in cattle and sea anemone than in seven cross-validation species; higher percentages mean more agreement. Counts below describe full reference BED files before sampling; percentages use annotated-start evaluation tiles as their denominator, not those counts. This is reference agreement, not detector accuracy.

| Species | Reference starts in full BED, count | Annotated-start evaluation tiles with a reference start within 250 bp, % |
| --- | ---: | ---: |
| Cattle | 10,912 | 26% |
| Sea anemone | 8,127 | 33% |
| *Candida* | 5,176 | not reported |

The cattle reference covers liver only. Agreement is 54 to 83% in seven cross-validation species and 19% in *C. elegans*. This proximity test differs from both starts lying inside the same tile, reported in [results §2](results.md#2-transcription-start-sites).

### Enhancer-candidate rules

Enhancer-candidate labels use the ENCODE registry for human and mouse and filtered atlas intervals for other species with a candidate reference. Candidates are called mainly from chromatin and transcription assays; reporter assays separately test enhancer activity.

Atlas labels use the per-context consensus from [EnhancerAtlas 3.0](http://singlecelldb.com/EnhancerAtlas3/downloadv3.php). Eligible intervals are no longer than 5 kb. A kept context must cover at least 30 accessibility-scored tiles by at least 250 bp of eligible intervals, and those tiles must be accessible at least twice as often as all accessibility-scored tiles.

Long intervals supply no positive support. A tile they touch is unscored unless eligible intervals in kept contexts independently make it positive. Negative tiles overlap no atlas interval, including long intervals and those from dropped contexts.

Context selection uses accessibility labels on the same species' evaluation lattice, including cattle, before detector scores are examined. Atlas candidate references are therefore conditioned on accessibility enrichment in the evaluated regions. Gains against them establish agreement with that construction, not gains on an independently selected enhancer reference.

Human and mouse use version 4 of the ENCODE candidate cis-regulatory-element registry. After common unknown-base and distal exclusions, a positive tile has at least 250 bp in the union of distal enhancer-like elements. A tile overlapping any registry element without enough distal enhancer-like coverage is unscored; a negative tile overlaps no registry element.

### Species-specific label rules

Species-specific rules change the required support unit; one processed reference file can already combine replicated experiments.

| Species | Element | Minimum expression, tags per million | Required support, count | Support unit or other rule |
| --- | --- | ---: | ---: | --- |
| *Dimorphilus* | Start site | not applicable | 2 | CAGE replicates; cluster present in both |
| *Oikopleura* | Start site | 1 | 2 | Developmental stages; no within-stage replicates |
| *Klebsormidium* | Start site | 1 | 2 | Growth conditions; no within-condition replicates |
| Zebrafish | Accessible chromatin | not applicable | 1 | Experiment for base-level support |
| *Dimorphilus* | Accessible chromatin | not applicable | 1 | Supplied reproducible-peak file, combining two replicates |
| Human and mouse | Enhancer candidate | not applicable | not applicable | [ENCODE registry rule](#enhancer-candidate-rules) |
| Rat | Enhancer candidate | not applicable | not applicable | Lift rn7 intervals to rn6, then apply atlas rules |
| Sea anemone and *Candida* | Enhancer candidate | no reference | no reference | no reference |

Accessible positives still require the supported-coverage amount defined above. The main fine-tuned-detector enhancer-candidate comparison excludes budding yeast; the AlphaGenome mouse-setting check includes it in a different probe panel, as reported in [checks §5](checks.md#5-alphagenome-with-its-mouse-setting). AP comparisons average within-species differences; descriptive AP means summarise a fixed group, as defined under [measures](#measures-and-uncertainty).

#### Label-source limitations

The sources differ in assay support and annotation dependence. *Oikopleura* accessibility is enriched 1.7-fold at start sites, a weak enrichment. Four fifths of budding-yeast tiles lie within 1 kb of a gene start, limiting the distal scoring set.

The *Dimorphilus* annotation was refined with the same CAGE data, favouring annotated starts. *Oikopleura* CAGE excludes trans-spliced transcripts. Its accessibility peaks require calling from reads because the source publishes signal tracks only. Stages and conditions in the *Oikopleura* and *Klebsormidium* CAGE sources supply the support described above, rather than replicates.

### Why the enhancer rules are what they are

Context enrichment, interval coverage and assembly matching determine which source intervals can supply labels. Dropping a context as an unreliable label source does not show that its intervals lack enhancer activity.

#### Context filtering and candidate prevalence

Atlas files differ in accessibility enrichment and minimum tile coverage; failure sets overlap. The download contains 1,639 per-context files covering 26 species, whereas the atlas reports 1,627 biological contexts. Files and biological contexts are different inventories.

This table counts atlas files passing or failing each check on cross-validation lattices; failures in the last two columns can overlap. For human, 822 files are tested and 747 kept; the two failure counts are not a partition of the remainder.

| Species | Atlas files tested, count | Files kept, count | Files failing enrichment, count | Files below minimum tile coverage, count |
| --- | ---: | ---: | ---: | ---: |
| Human | 822 | 747 | 32 | 68 |
| Mouse | 574 | 523 | 20 | 44 |
| Rat | 18 | 16 | 0 | 2 |
| Zebrafish | 20 | 14 | 3 | 4 |
| Fly | 50 | 34 | 16 | 0 |
| *C. elegans* | 12 | 11 | 1 | 0 |
| *Arabidopsis* | 23 | 6 | 17 | 0 |
| Budding yeast | 26 | 16 | 7 | 6 |

Atlas candidate shares vary across species; these percentages describe non-N-excluded tiles covered in enough kept atlas contexts, not the final distal scored-tile population. Human and mouse final labels instead use ENCODE.

| Species | Atlas candidate share of non-N-excluded tiles, % |
| --- | ---: |
| Human | 51.8% |
| Mouse | 37.0% |
| Rat | 3.5% |
| Zebrafish | 3.4% |
| Fly | 17.9% |
| *C. elegans* | 12.3% |
| *Arabidopsis* | 1.3% |
| Budding yeast | 5.4% |

Accessible tiles account for 87% of zebrafish brain candidate tiles and 92% of shield-stage embryo candidate tiles. In *Arabidopsis*, 17 of 23 contexts fail the check: only 3% of rosette-leaf context tiles are accessible, against 21% of all tiles. Seven of cattle's eight atlas contexts pass.

#### Atlas coverage and interval lengths

Repeated-context atlas coverage occupies much of the human and mouse lattices, and some intervals span large genomic regions. Two or more kept contexts cover 52% of the human lattice and 37% of the mouse lattice. Replacing these labels with ENCODE yields 13,449 human and 3,534 mouse candidate tiles.

In human, 247,827 atlas intervals exceed 5 kb and touch 57% of lattice tiles. The longest fly interval spans 445 kb.

#### Assembly matching

Rat atlas intervals require conversion from rn7 to the lattice's rn6 assembly; fly intervals match dm6 without conversion. Across the 16 retained rat contexts, accessibility covers 2.3% of context-overlapping tiles before conversion, close to 1.8% of all scored rat tiles. After conversion the share is 23%, ranging from 8% to 89% by context. Conversion loses 9.7% of rat intervals.

#### Candidate and accessibility overlap

Candidate and accessibility labels overlap but are not interchangeable. The two columns below reverse the denominator: in zebrafish, 68% of candidate tiles are accessible, while 34% of accessible tiles are candidates. These are reference-label overlaps, not detector scores.

| Species | Of candidate tiles, accessible, % | Of accessible tiles, candidates, % |
| --- | ---: | ---: |
| Zebrafish | 68% | 34% |
| Rat | 29% | 64% |
| Human | 12% | 98% |

The human registry draws on far more experiments than the accessibility reference.

### Reporter-tested sequences

Reporter assays measure activity in their assayed cells and conditions, with both active and inactive sequences in each set. Fine-tuned scores exclude the sequence species and its fold partner; frozen probes exclude the sequence species singly.

[VISTA](https://enhancer.lbl.gov/) tests human- and mouse-origin reference elements in mouse embryos at day 11.5. One entry per element is used, excluding four elements with contradictory experiments.

Both sequence-origin species contribute active and inactive unique VISTA elements.

| Sequence-origin species | Active unique elements, count | Inactive unique elements, count |
| --- | ---: | ---: |
| Human | 1,205 | 1,078 |
| Mouse | 674 | 660 |

An element's score is the highest among windows up to 500 bp long, stepped by 250 bp with a final window anchored at its end. Fine-tuned detectors receive up to 500 bp of context on either side from inside the assayed element, not the surrounding genome. Evaluation uses area under the ROC curve and AP for active against inactive elements.

[DeepSTARR](https://doi.org/10.1038/s41588-022-01048-5) contains 20,593 fly sequences of 249 bp from a held-out chromosome arm, assayed in S2 cells with two core promoters. These inputs supply neither a full tile nor genomic flanks. Evaluation uses rank correlation with measured activity.

A candidate-label gain without a reporter gain means better agreement with candidate labels, not better prediction of enhancer activity.

## Measures and uncertainty

Average precision, or AP, measures ranking separately for each method and species. It averages precision as the score threshold moves down the ranking; precision is the positive share above a threshold. Tied scores enter at one threshold, so their order does not affect the measure, as checked by `tests/test_lattice_eval.py`. Perfect ranking gives AP of 1; random-ranking AP is close to the positive share among scored tiles.

The primary endpoints use start-site AP on all eligible lattice tiles and accessibility and candidate AP on distal lattice tiles; candidate AP is reported beside reporter-tested measures.

Comparisons first subtract the methods' AP within each species, then average those paired differences over the stated species group. Descriptive means in [results](results.md) instead average one method's AP over a fixed group. With identical species and equal weights, subtracting descriptive means equals the mean paired difference before rounding. Differences in positive prevalence prevent interpreting raw AP across species as directly comparable accuracy.

Uncertainty uses 95% percentile intervals from 1,000 resamples of blocks, or sequences for scaffold-based lattices. Paired differences resample the same units for both methods; each group-mean resample averages the within-species differences over the fixed species group. These intervals describe sampled-region variation conditional on the fits and species, separately from seed spread. Parentheses, where used for numerical uncertainty, denote 95% intervals. A difference is **resolved** when its interval excludes zero; an interval containing zero leaves its sign unresolved rather than establishing equivalence.

Combiner training uses several seeds and reports their spread. Each bundled detector is one run. Tile-only detectors were also scored with four further seeds on species outside training; see [checks §1](checks.md#1-training-seed).

Secondary measures include all-tile accessibility AP, recall at precision 0.5 and precision among the 1,000 highest-scoring tiles. Distal secondary measures include area under the ROC curve and **top-ranked share**: among the N highest-scoring tiles, where N is the number labelled positive, the percentage labelled positive. A random ranking gives the percentage of all scored tiles labelled positive. [Results §6](results.md#6-what-the-top-ranked-windows-contain) reports this measure separately from AP.

## When a combination counts

A combination counts as working when it beats the best single input of the same tier on the independent test species, with the entire 95% interval for their mean paired AP difference above zero. The combination and comparator are chosen by their performance on the cross-validation species.

[Results §3](results.md#3-gene-models-and-annotations) reports the combiner comparisons and their uncertainty.

## Scripts, versions and data sources

Evaluation scripts in [`scripts/lattice/`](../scripts/lattice) implement these constructions; [`scripts/figures/`](../scripts/figures) contains figure scripts. Both use the directory named by `BRIDGE_BENCH`.

### Evaluation scripts

The scripts below link each evaluation step to its implementation. Inline settings name comparison alternatives.

- **Lattices and start labels:** `lattice_layout.py`, `lattice_build.py`, `tss_reference.py` place blocks, cut tiles, apply the reference-start rule and label accessibility.
- **Enhancer-candidate labels:** `enh_labels.py` applies context checks and candidate rules ([label rules](#targets-and-label-rules)).
- **Training tables:** `tilelab.py`, `train_tiles.py`, `flank_tables.py` label training tiles, sample tables and add 500 bp on each side.
- **Fine-tuned detectors:** `ft2_job.py` fits species-pair-excluding detectors or the bundled fit with rat validation and an internal chromosome test split. Bundled launch settings use 2 epochs and no `SELECT_BEST`; the script default is 3 epochs. Scoring uses flanks; `FLANK=0` with `TABLES=train2/tables` uses the tile alone.
- **Frozen encoders:** `lattice_job.py`, `kmer_embed.py` compute tile representations.
- **Gene models:** `genegeo.py` computes tile columns through `bridge.genes`. `TOOL=augustus` reads another predictor's models; `lstack.py` with `GENES=augustus` supplies them to the combiner.
- **Probes:** `lprobe.py`, `ltrain.py` fit probes on reference tables and lattice tiles from other species.
- **Combiners:** `lstack.py`, `export_combiners.py` fit species-excluding trees and export bundled combiners.
- **Measures:** `leval.py`, `base0.py`, `lres.py`, `lcompare.py`, `lpairs.py`, `lseeds.py`, `lreport.py`, `ldistal.py`, `ltop.py`, `lablate.py`, `lshipped.py` compute AP, block resamples, paired differences and seed spread for [results](results.md) and its [distal-score analysis](results.md#6-what-the-top-ranked-windows-contain).
- **Independent test species:** `lsealed.py` evaluates [independent test species](results.md#1-what-was-tested); `unseen` selects species absent from pre-training.
- **Borzoi held-out regions:** `lborzoi.py` and `lattice_build.py` with `HELD_OUT` select tiles outside Borzoi training regions. Mouse blocks lie inside held-out regions ([checks §4](checks.md#4-borzoi-on-mouse-sequence-it-was-not-trained-on)).
- **Other encoders:** `lattice_job.py` with `PARTS=evo2` or `PARTS=alphagenome`, `lprobe.py`, `lenc.py` evaluate frozen Evo 2 and AlphaGenome ([design evidence](design-evidence-encoders.md#do-evo-2-and-alphagenome-help-on-genome-tiles)).
- **Reporter sets:** `func_windows.py`, `func_job.py`, `func2_job.py`, `lfunc.py`, `lvista.py` prepare windows, run models and score VISTA and DeepSTARR.
- **Activity probe:** `activity_job.py`, `lactivity.py` fit ridge regression on frozen vectors using measured fly activity ([results §7](results.md#7-enhancer-activity)).
- **Reusable tables:** `export_dataset.py` exports training tables, labelled training-genome tiles and test tiles as Parquet.

<a id="sampled-ranking-and-region-benchmark"></a>

### Sampled-reference ranking

Sampled-reference comparisons of read-out, track features, training relatives and alternative encoders fit frozen-vector probes with a fixed AdamW recipe. Scores are reweighted to a common positive prevalence. This is separate from the package logistic-regression region benchmark below.

Sample counts and fitting settings define the sampled-reference experiment.

| Setting | Value | Unit or scope |
| --- | ---: | --- |
| Positive windows per species, maximum | 500 | windows |
| Uniform background per species, maximum | 1,500 | windows |
| Reweighted positive prevalence | 1% | scored examples |
| Start-site panel | 15 | species |
| Accessibility panel | 8 | species |
| Candidate panel | 6 | species |
| Accessibility grass extension | 12 | species |
| AdamW learning rate | 0.001 | step size |
| Batch size | 1,024 | examples |
| Training duration, maximum | 40 | epochs |
| Stop without validation-loss improvement | 4 | epochs |
| Weight-decay candidate | 0.1 | selected on a validation species |
| Weight-decay candidate | 1 | selected on a validation species |
| Seed | 0 | fixed training seed |

Features are standardised on the training species. `bridge train` and `bridge crossval` instead fit logistic regression to convergence; [design evidence](design-evidence.md#how-to-read-this-file) reports the effect of that fitting difference.

### Region-matched encoder benchmark

The region benchmark gives every encoder the same sampled regions and labelled windows, then fits package probes with `bridge crossval --by species`. Each fold scores a species excluded from its probe fitting.

[`scripts/reference/regions.py`](../scripts/reference/regions.py) uses the [reference-table definitions](reference-detectors.md#the-probe-detectors); the settings below count regions and windows separately.

| Sampling setting | Value | Unit or scope |
| --- | ---: | --- |
| Random regions sampled | 5,162 | regions |
| Region length | 114,688 | bp |
| Source assemblies | 17 | assemblies |
| Regions containing a window | 5,101 | regions |
| Positive windows per species and feature, maximum | 500 | windows |
| G+C-matched background, maximum | Same count as positive windows | windows per species and feature |
| Uniform windows from sampled regions | 1,500 | windows |
| Uniform windows for openness | 1,000 | windows |
| Distinct windows in total | 84,611 | windows |
| Window length | 500 | bp |
| AlphaGenome input length | 262,144 | bp |

Window encoders average both strands. Dense encoders embed each region once and average bins overlapping each window. Combined encoders concatenate those vectors.

### Model versions and settings

Primary detector settings and cross-validation reference sources are in the [detector catalogue](reference-detectors.md#training-data); encoder identities and requirements are in the [encoder catalogue](encoders.md). The settings here identify additional gene-predictor and encoder configurations.

Helixer 0.3.8 with HelixerPost 0.4.0 uses `vertebrate_v0.3_m_0080`, `invertebrate_v0.3_m_0100`, `land_plant_v0.3_a_0080` and `fungi_v0.3_a_0100`. Prediction reads each block with 200 kb of flanking sequence, or whole scaffolds for species absent from pre-training, beyond the detector's 500 bp flanks.

AUGUSTUS 3.5.0 uses `--UTR=off` and the [parameter sets in checks §3](checks.md#3-gene-models-from-another-predictor).

Evo 2 uses `evo2_7b`, read at `blocks.28.mlp.l3`; `EVO2_LAYERS` selects other layers. AlphaGenome uses `all_folds` through `alphagenome_research` at commit `3eecf48`.

### Experimental references

Start-site, accessibility and candidate sources below supply evaluation labels, separately from prediction inputs and fitting data. Cross-validation sources are in the [detector catalogue](reference-detectors.md#training-data).

Independent test species have both start-site and accessibility sources; only cattle has a candidate reference.

| Species | Start-site reference source | Accessibility reference source | Candidate-reference source |
| --- | --- | --- | --- |
| Cattle | RAMPAGE of four livers, [Goszczynski et al. 2021](https://doi.org/10.1101/gr.267336.120) | Two livers, GSE158414 | EnhancerAtlas 3.0, eight contexts |
| Sea anemone | Two replicates, GSE307384 | Two replicates, GSE307384 | no reference |
| *Candida* | [YeasTSS](http://www.yeastss.org/) clusters | Three parental controls, GSE284528 | no reference |

Species absent from pre-training have start-site references supported by replicate experiments, developmental stages or growth conditions, as named in each row.

| Species | Start-site source and support unit | Accessibility source and processing |
| --- | --- | --- |
| *Dimorphilus* | Two CAGE replicates, [Martín-Durán et al. 2021](https://doi.org/10.1038/s41559-020-01327-6) | Authors' reproducible peaks from two replicates |
| *Oikopleura* | Six developmental stages, GSE78794, [Danks et al. 2018](https://doi.org/10.1186/s12864-018-4504-5) | Two tailbud replicates, GSE155772; peaks called from reads |
| *Klebsormidium* | Four growth conditions, [Tounosu et al. 2023](https://doi.org/10.1038/s41598-023-36500-x) | no reference |

Sea anemone and *Candida* have no candidate test; no accessibility reference was found for *Klebsormidium* in this evaluation. *Oikopleura* peaks were called from 18 million read pairs per replicate with MACS3 at q < 0.01. *Klebsormidium* CAGE reads were mapped for this test.

EnhancerAtlas files came from `http://singlecelldb.com/EnhancerAtlas3/DataProcess/download/enhancer/`, project <https://github.com/EvansGao/EnhancerAtlas3>. ENCODE registry files came from `https://downloads.wenglab.org/Registry-V4/`. Both were accessed on 2026-12-08.
