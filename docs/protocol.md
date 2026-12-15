# Evaluation protocol

How was BRIDGE-LM accuracy tested? Methods ranked genomic tiles against experimental labels under fixed species exclusions and input rules. [Results.md](results.md) reports accuracy, [checks.md](checks.md) tests robustness, and the [glossary](glossary.md) defines terms.

- [Scope](#scope)
- [Permitted inputs and baselines](#permitted-inputs-and-baselines)
- [Species and prior exposure](#species-and-prior-exposure)
- [Blocks, tiles and lattices](#blocks-tiles-and-lattices)
- [Targets and label rules](#targets-and-label-rules)
- [Training and selection](#training-and-selection)
- [Measures and uncertainty](#measures-and-uncertainty)
- [When a combination counts](#when-a-combination-counts)
- [Scripts, versions and data sources](#scripts-versions-and-data-sources)

## Scope

What question does the evaluation answer? It asks how well methods locate transcription start sites, accessible chromatin and enhancer candidates in an assembled genome without functional assays from that species. It also asks whether combining different kinds of evidence improves on the best single input.

The test-window labels measure agreement with experimental references, not every regulatory element in a genome. Enhancer-candidate labels do not establish enhancer activity. Reporter-tested sequences provide a separate test of activity in the assayed cells and conditions.

## Permitted inputs and baselines

Which inputs may a method use? Each result names its permitted input tier. No tier permits functional data from the target species, and comparisons use baselines from the same tier.

The table defines the inputs and baselines for each tier of the genome test.

| Tier | Permitted inputs | Baselines |
| --- | --- | --- |
| T0 | Assembly | G+C content, CpG observed/expected, probes |
| T1 | T0 and predicted gene models | Distance to the nearest predicted gene start |
| T1 | T0 and an existing annotation, reported separately | Distance to the nearest annotated transcript start |
| T2 | T1 and genomes, annotations or functional data from other species | Not evaluated |

T0 probes are linear models fitted to fixed numerical representations: either 6-mer counts or vectors from an encoder whose weights are not updated during probe fitting.

## Species and prior exposure

Why distinguish species groups? The fourteen test species differ in exposure to training and design choices. A species held out of detector training is not necessarily absent from encoder pre-training or gene-predictor development.

<a id="leave-one-out-species"></a>
### Cross-validation species

What does cross-validation mean here? The eight [cross-validation species](glossary.md#leave-one-out-species) informed model, setting and combination choices. Fine-tuned detector scores exclude the scored species and its fold partner from weight fitting, rather than leaving one species out at a time. Frozen probes leave the scored species out singly. Combiner cross-fitting is not nested, as detailed under [training and selection](#training-and-selection).

The eight species are human, mouse, rat, zebrafish, fly, the nematode *C. elegans*, *Arabidopsis* and budding yeast. Each has reference start sites and accessible-chromatin labels on one assembly.

### Independent test species

What is independent about the independent test species? They supplied no detector or combiner fitting labels. They are not a blind design-selection set: the 500 bp flanks were adopted after they and the species absent from pre-training had been scored, and cattle also appears in later recipe comparisons.

The independent test species are cattle, the sea anemone *Nematostella vectensis* and the yeast *Candida albicans*. Their tile scores use the bundled detector and combiner weights, through the [benchmark procedure rather than merged package scans](#tile-scores-are-not-scan-calls).

No plant qualifies as an independent test species in this test. Barley's EPDnew start sites use assembly MorexV3, whereas its accessible regions in GEO series GSE128434 use IBSC_v2. Chicken and pig are in training and cannot serve as independent test species.

### Species absent from pre-training

What is absent from pre-training in this group? “Species absent from pre-training” denotes nuclear-genome absence inferred from a stored genus-level inventory of the published GENERator-v2 corpus, not independently established by a complete audit of pre-training sequences. The species appear in neither Helixer's published training nor model-selection lists. They supplied no BRIDGE-LM fitting labels, but their results informed the flank choice too.

The group comprises the annelid *Dimorphilus gyrociliatus*, the tunicate *Oikopleura dioica* and the alga *Klebsormidium nitens*. The inventory has no *Dimorphilus*, its former name *Dinophilus*, or *Oikopleura* entry. Its seven *Klebsormidium* accessions are chloroplast or plastid genomes in their GenBank records. This does not independently establish complete nuclear-sequence absence. These species use the bundled detector and combiner weights in the [tile-scoring procedure](#tile-scores-are-not-scan-calls).

### Exposure of the encoders and gene predictor

Which underlying models had prior exposure? The eleven cross-validation and independent test species belong to genera present in the stored inventory of GENERator-v2's published pre-training corpus; exact species-level exposure has not been established here from complete training records. Their exact species occur in Helixer's published development lists. Borzoi and Helixer therefore require separate qualifications from BRIDGE-LM's detector and combiner splits.

The table records prior exposure of the models used in the genome test.

| Model | Training data | Test-species exposure |
| --- | --- | --- |
| GENERator-v2 | Gene-centric regions of annotated eukaryotic genomes, without regulatory labels | Matching genera for the eleven cross-validation and independent test species in the stored inventory; exact species-level exposure not independently established |
| Borzoi | Human and mouse assay tracks | Human and mouse |
| Helixer | Published annotations | Fly, *C. elegans*, *Arabidopsis* and budding yeast in training |
| Helixer model selection | Published annotations used to select released models | Human, mouse, rat, zebrafish, cattle, *Nematostella* and *Candida* |

A result using Borzoi or Helixer does not establish performance on a species new to that model when the species appears in its training or selection data. Helixer's [released-model overview](https://github.com/usadellab/Helixer/blob/main/docs/model_overview.md) separates those lists. The [GENERator-v2 report](https://doi.org/10.64898/2026.01.27.702015) describes gene-centric pre-training; the exposure assignments above retain the limits of the stored inventory. [Results.md §1](results.md#1-what-was-tested) summarises that qualification.

Detector training also includes relatives of test species. Pig is a relative of cattle, and *Eutrema* is a relative of *Arabidopsis*. Budding yeast and four yeasts of its subphylum are relatives of *Candida*. No training species is closer to *Nematostella* than another animal phylum.

## Blocks, tiles and lattices

What is ranked, and where is it sampled? A **tile** is a non-overlapping 500 bp window cut from a test block, and a species' **lattice** is the set of its test tiles. The lattice retains the genome's share of positive tiles without reweighting.

![Random megabases of a test genome are cut into 500 bp tiles, the tiles are labelled from experiments, each method ranks them, and the ranking is summarised as average precision](figures/evaluation.svg)

Blocks of 1 Mb are placed at random on assembled chromosomes without overlap, using a fixed seed. Genomes above 500 Mb receive 45 blocks, and smaller genomes receive 20 blocks. Budding yeast and *Candida albicans* are tiled whole because 20 blocks do not fit in their genomes.

The assemblies of the species absent from pre-training consist of scaffolds. Every sequence of at least 100 kb is tiled whole. Blocks are the units of resampling for chromosome-based lattices, and sequences are the units for these scaffold-based lattices.

Tiles with more than 10% N in the central 500 bp are left out. Target-specific exclusions below remove additional tiles from scoring. Training-table construction applies this N filter before adding flanks; it does not filter the N fraction of the extended input.

### Tile scores are not scan calls

How do benchmark scores differ from `bridge scan`? [`ft2_job.py`](../scripts/lattice/ft2_job.py) extracts each central tile and up to 500 bp on each side from its padded evaluation block, embeds that substring under CUDA bfloat16 autocast, and applies the detector's output model directly. It ranks non-overlapping tiles. It does not run the package's overlapping-window scan, threshold calibration, window-support vote or element merging. The independent-species scores use the `all` fit; its stored adapter and output weights match the bundled fine-tuned files, but these tile-ranking measurements do not measure merged scan calls.

Frozen dense-model features have another geometry difference. [`lattice_job.py`](../scripts/lattice/lattice_job.py) lays Borzoi and AlphaGenome cores from the start of each padded block, then averages bins overlapping each tile. The package context encoder instead anchors cores to the chromosome and reads chromosome context. Identical encoder weights therefore do not make block-based benchmark embeddings identical to package scan embeddings. Genome-tile probes also differ from bundled probes in their GENERator read-out and fitting recipe, as specified under [training and selection](#training-and-selection).

## Targets and label rules

How is each tile labelled? Apply the exclusions first, then assign positives, then negatives. Tiles with more than 10% N are excluded for every target. Accessible chromatin and enhancer candidates use **distal** tiles, more than 1 kb from every reference start site and every annotated transcript start. Accessible chromatin is also evaluated on all tiles.

A **context** is one tissue, cell type or developmental stage. An atlas context can supply positives only if it passes the [context checks](#enhancer-candidate-rules). Intervals from dropped contexts still prevent a tile from being labelled negative.

The table gives mutually exclusive rules within each target's scoring set; its columns are applied from unscored to positive to negative, with the species-specific exceptions below.

| Target | Unscored first | Positive next | Negative last |
| --- | --- | --- | --- |
| Transcription start site | No reference start inside, but one within 250 bp; for annotation-matched references, also any tile containing an eligible measured start that was not selected, unless a reference start is inside | Contains a reference start | Every remaining tile |
| Accessible chromatin | Overlaps an open region but has fewer than 250 bp supported by the required number of experiments | At least 250 bp covered by open regions supported by two or more experiments at the same bases | No overlap with any open region |
| Enhancer candidate, atlas | Touches any atlas interval but lacks at least 250 bp of coverage in each of two kept contexts | At least 250 bp covered by eligible intervals in each of two or more kept contexts | No overlap with any interval from any context, kept or dropped |

Accessible-chromatin support is counted per base across experiments before covered bases are summed within the tile. Enhancer-candidate coverage is instead computed separately for each context from the union of its eligible intervals. The qualifying bases need not coincide between contexts. Candidate labels share assays with accessible-chromatin labels, so the targets are not independent.

### Accessibility experiment panels

How were accessibility experiments chosen? For the ChIP-Atlas species, [`sources.py`](../scripts/reference/sources.py) requires at least 60% mapped reads and assembly-specific minimum peak counts, removes descriptions containing spike-in evidence, and tries experiments until up to 24 usable ATAC-seq files have been obtained. Cell-type classes and the cell types within them are visited in sorted order and interleaved; experiment IDs within each cell type are shuffled with a fixed seed. This is not a random sample of tissues. Download failures or too few peaks can skip an experiment. The pinned IDs are in [`panels.json`](../scripts/reference/panels.json); zebrafish, plants and the independent species use the separate sources described here and in the detector catalogue.

The human panel's 24 IDs include 11 contexts explicitly described as tumours or with a tumour diagnosis, including A2780, AU565, 143B, 1205Lu, 697, AN3 CA, 22Rv1, A549, AGS, epithelioid sarcoma and 93T449. It also includes cell lines such as 293 and 16HBE14o-, organoids, differentiated stem cells and some tissue samples. These labels measure that panel's support, not accessibility in every human tissue or condition.

### Reference start sites

Which coordinate represents a reference start? Cross-validation species use [EPDnew](https://epd.expasy.org/epd/) promoters, chosen from mapped transcript 5′ ends. Other species use measured start clusters, groups of nearby transcript 5′ ends. Cap analysis of gene expression (CAGE) is one assay that measures those ends.

Each cluster is represented by its dominant start position (in cattle, where the source gives cluster spans only, by the 5′ end of the cluster on its strand), stored as the BED start coordinate of a one-base interval, not by the midpoint of its original span. For each annotated transcript start, eligible clusters must be on the same strand. The search extends from 1,000 bp upstream to 100 bp downstream. The highest-expression eligible cluster becomes the reference start if it has at least 1 tag per million. Where the source lists samples, at least two samples must support it.

Which starts count under the annotation-independent label? Independent test species also have a second label based on every measured start passing the expression and sample rules, without matching to annotation. The unmatched-cluster exclusion of the primary label does not apply.

The table defines the second start-site label for independent test species after the common N exclusion; its columns are applied in order.

| Unscored first | Positive next | Negative last |
| --- | --- | --- |
| No qualifying measured start inside, but one within 250 bp | Contains any qualifying measured start | Every remaining tile, with no qualifying measured start within 250 bp |

#### Reference-start agreement

What did checking the start references against annotation find? Agreement within 250 bp was lower in cattle and *Nematostella* than in seven cross-validation species. The table counts starts in the reference-start BED files before lattice sampling; agreement is the share of lattice tiles containing an annotated transcript start that have a reference start within 250 bp.

| Species | Reference starts before lattice sampling | Agreement on lattice tiles |
| --- | ---: | ---: |
| Cattle | 10,912 | 26% |
| *Nematostella* | 8,127 | 33% |
| *Candida* | 5,176 | Not reported |

The cattle start reference covers liver only. Agreement is 54–83% in seven cross-validation species and 19% in *C. elegans*.

### Enhancer-candidate rules

Which intervals can supply enhancer-candidate labels? An enhancer candidate is an interval called mainly from chromatin and transcription assays, not necessarily tested in a reporter assay. Lattice candidates and reporter-tested sequences are separate grades of evidence.

The atlas source is the per-context consensus of [EnhancerAtlas 3.0](http://singlecelldb.com/EnhancerAtlas3/downloadv3.php). Apply these rules before assigning labels:

- Use only intervals no longer than 5 kb when calculating positive coverage.
- Keep a context only if at least 30 tiles with scored accessibility labels have at least 250 bp of eligible coverage.
- Those tiles must be accessible at least twice as often as all tiles with scored accessibility labels.
- Intervals longer than 5 kb supply no positive support. A tile they touch is unscored unless eligible intervals in kept contexts independently make it positive.
- A negative tile must overlap no interval from any context, including dropped contexts and long intervals.

Context selection uses the scored accessibility labels of the same species' evaluation lattice, including cattle, before detector scores are examined. Thus atlas enhancer-candidate references are conditioned on accessibility enrichment in the evaluated regions. This is label construction, not evidence that enhancer candidates are independent of accessibility; gains against these labels do not establish gains on an independently selected enhancer reference.

Human and mouse instead use version 4 of the ENCODE registry of candidate cis-regulatory elements. After the common N and distal exclusions, a tile is unscored if it overlaps any registry element but has less than 250 bp of distal enhancer-like coverage. A positive tile has at least 250 bp in the union of distal enhancer-like elements. A negative tile overlaps no registry element.

### Species-specific label rules

Which species use different support rules? The table states exceptions to the general rules; start-site entries specify cluster support, and accessibility entries specify how many experiments must cover the same bases. Accessibility still requires at least 250 bp of supported coverage per positive tile.

| Species | Target | Rule |
| --- | --- | --- |
| *Dimorphilus* | Start site | CAGE cluster present in both replicates |
| *Oikopleura* | Start site | At least 1 tag per million in two developmental stages |
| *Klebsormidium* | Start site | At least 1 tag per million in two growth conditions |
| Zebrafish | Accessible chromatin | One experiment suffices for base-level support |
| *Dimorphilus* | Accessible chromatin | One reference file suffices for base-level support |
| Human and mouse | Enhancer candidate | Use the registry rule in [Enhancer-candidate rules](#enhancer-candidate-rules) |
| Rat | Enhancer candidate | Lift rn7 intervals to rn6 before applying atlas rules |
| *Nematostella* and *Candida* | Enhancer candidate | No test: no candidate reference |

Budding yeast is excluded from the enhancer-candidate mean. Average precision (AP) comparisons average within-species differences, while descriptive AP means summarise a fixed group of species; see [Measures and uncertainty](#measures-and-uncertainty).

#### Label-source limitations

What did checking the species-specific sources show? *Oikopleura* accessibility had weak start-site enrichment, and several start references have assay limitations. Its accessibility signal is enriched 1.7-fold at start sites. Budding yeast has four fifths of its tiles within 1 kb of a gene start, limiting its distal scoring set.

The *Dimorphilus* annotation was refined with the same CAGE data, which favours annotated starts. Its accessibility reference contains peaks reproducible between two replicates. The *Oikopleura* and *Klebsormidium* CAGE data have no replicates: their support comes from developmental stages and growth conditions, respectively. The *Oikopleura* CAGE data exclude trans-spliced transcripts. Its accessibility peaks require calling from reads because the source publishes signal tracks only.

### Why the enhancer rules are what they are

What checks motivated the enhancer rules? Checks of context accessibility, atlas coverage, interval lengths and assembly matching found label-source differences that require filtering or a different reference. Dropping a context as an unreliable label source does not show that its intervals lack enhancer activity.

#### Context filtering and candidate prevalence

What did checking atlas contexts find? Contexts differed in accessibility enrichment, and some failed both the enrichment and minimum-tile checks. The download contains 1,639 per-context files covering 26 species; the atlas states 1,627 biological contexts. The file count and the atlas's context count are different inventories, not interchangeable denominators.

The table shows context filtering and candidate prevalence on the cross-validation species' lattices. Rows are species; columns count files passing or failing each check and the share of non-N-excluded tiles in two or more kept atlas contexts. A context can fail both checks. “Not enriched” means failing the accessibility-enrichment check, and “Too few” means fewer than 30 tiles. “Candidate tiles” uses atlas labels, not the replacement ENCODE labels used for human and mouse.

| Species | Contexts | Kept | Not enriched | Too few | Candidate tiles |
| --- | ---: | ---: | ---: | ---: | ---: |
| Human | 822 | 747 | 32 | 68 | 51.8% |
| Mouse | 574 | 523 | 20 | 44 | 37.0% |
| Rat | 18 | 16 | 0 | 2 | 3.5% |
| Zebrafish | 20 | 14 | 3 | 4 | 3.4% |
| Fly | 50 | 34 | 16 | 0 | 17.9% |
| *C. elegans* | 12 | 11 | 1 | 0 | 12.3% |
| *Arabidopsis* | 23 | 6 | 17 | 0 | 1.3% |
| Budding yeast | 26 | 16 | 7 | 6 | 5.4% |

Accessible tiles account for 87% of zebrafish brain candidate tiles and 92% of zebrafish shield-stage embryo candidate tiles. In contrast, 17 of 23 *Arabidopsis* contexts fail the check. Only 3% of rosette-leaf context tiles are accessible, against 21% of all tiles.

Seven of cattle's eight atlas contexts pass the checks.

#### Atlas coverage and interval lengths

What did checking atlas coverage and interval lengths find? Repeated-context coverage occupied much of the human and mouse lattices, and some atlas intervals spanned large genomic regions.

Two or more kept atlas contexts cover 52% of the human lattice and 37% of the mouse lattice. The ENCODE replacement yields 13,449 human and 3,534 mouse candidate tiles.

In human, 247,827 atlas intervals exceed 5 kb and touch 57% of lattice tiles. The longest fly interval spans 445 kb.

#### Assembly matching

What did checking coordinate assemblies find? Rat atlas intervals require conversion from rn7 to the lattice's rn6 assembly; fly intervals match dm6 without conversion. Across the 16 retained rat contexts, 2.3% of the tiles that overlap a context's intervals are accessible when the coordinates are used without conversion, which is close to the 1.8% of all scored rat tiles. After conversion to rn6 the share is 23% (8% to 89% by context). Conversion loses 9.7% of rat intervals.

#### Candidate and accessibility overlap

What did comparing the final labels find? Enhancer-candidate and accessible-chromatin labels overlap but are not interchangeable. The table measures their overlap on each species' lattice; each column uses its named population as the denominator.

| Species | Candidates accessible | Accessible tiles candidate |
| --- | ---: | ---: |
| Zebrafish | 68% | 34% |
| Rat | 29% | 64% |
| Human | 12% | 98% |

The human registry draws on far more experiments than the accessible-chromatin reference.

### Reporter-tested sequences

What establishes activity rather than candidate status? Reporter assays directly test activity in their assayed cells and conditions, separately from genomic candidate labels. Both reporter sets include inactive sequences. Fine-tuned scores use the fold excluding the sequence species and its fold partner; frozen probes exclude the sequence species from probe fitting.

**[VISTA](https://enhancer.lbl.gov/)** contains human and mouse reference elements tested in mouse embryos at day 11.5. The test uses one entry per element and excludes four elements with contradictory experiments.

The table gives VISTA active and inactive counts by sequence species.

| Sequence species | Active | Inactive |
| --- | ---: | ---: |
| Human | 1,205 | 1,078 |
| Mouse | 674 | 660 |

An element's score is the highest score among windows up to 500 bp long, stepped by 250 bp with a final window anchored at the element's end. Fine-tuned detectors receive up to 500 bp of context on either side from within the assayed element, not from the surrounding genome. Evaluation uses area under the ROC curve and AP for active against inactive elements.

**[DeepSTARR](https://doi.org/10.1038/s41588-022-01048-5)** contains 20,593 fly sequences of 249 bp from a held-out chromosome arm. Activity was measured in S2 cells with two core promoters. These 249 bp inputs provide neither a full 500 bp tile nor genomic flanks. Evaluation uses rank correlation between the score and measured activity.

A gain on candidates without a gain on reporter-tested sequences means better agreement with candidate labels, not better prediction of enhancer activity, and is reported that way.

## Training and selection

How are training and selection separated from testing? Fine-tuned genome-tile detectors exclude the scored cross-validation species and its fold partner from weight fitting. Mouse is the validation species when rat is held out; otherwise rat is. Validation sets thresholds but does not choose a checkpoint in the bundled 2-epoch recipe. Probe fits instead use centred 500 bp reference windows, different feature-specific species panels and a rotating validation species. They have no flanks, and their fixed AdamW recipe differs from package logistic regression. Probe-versus-detector comparisons therefore do not isolate fine-tuning.

For each cross-validation species:

- Score fine-tuned detectors using the fold excluding that species and its partner, as defined in the [glossary](glossary.md#leave-one-out-species).
- Fit the combiner's trees on tiles from the other seven species.
- Supply each combiner training tile with detector scores from the fixed fold excluding that tile's species and its partner.

These combiner scores are non-nested: upstream detectors for the other seven species can have been fitted using labels from the final test species. Removing that species from tree fitting does not remove its labels from the whole pipeline.

Independent test species and species absent from pre-training use the bundled fine-tuned detectors, whose weights exclude rat's validation labels and one internal chromosome test group, and bundled combiners trained on tiles from all eight cross-validation species. No labels from those six species fit detector weights or trees. They are not blind tests of the flank choice.

Frozen probes use reference tables or lattice tiles from other species, with a single scored species excluded. Their GENERator read-out is layer 13 with last-token pooling. Bundled `*-generator` and `*-generator-borzoi` probes instead use final-layer mean pooling and package logistic regression, so those frozen-probe genome-tile results do not measure the bundled files or the same construction.

## Measures and uncertainty

How are methods compared across species? Average precision (AP) is first calculated separately for each method and species. Inferential comparisons subtract the two methods' AP within each species, then average those paired differences over the stated species group. Descriptive means in [results.md](results.md) instead average one method's AP over a fixed group. For the same species and equal weights, the difference of those descriptive means equals the mean of paired differences before rounding. Different prevalence prevents treating raw AP in different species as directly comparable accuracy.

The primary endpoints are:

- Transcription start sites, AP on the lattice.
- Accessible chromatin, AP on distal lattice tiles.
- Enhancer candidates, AP on distal lattice tiles, reported beside the reporter-tested measures.

AP averages precision over positive tiles as the score threshold moves down the ranking. Precision is the share of tiles above a threshold that are positive. For a random ranking, AP is close to the **random level**, the share of positive tiles. Perfect ranking gives AP of 1.

Equal scores share one threshold, so measures do not depend on the order of tied tiles. `tests/test_lattice_eval.py` checks this property.

Uncertainty uses 95% percentile intervals from 1,000 resamples of blocks, or sequences for the scaffold-based lattices. A paired difference resamples the same blocks for both methods. A difference is **resolved** when its 95% interval excludes zero.

Combiners are trained with several seeds, and their spread is reported. Each bundled detector is one run. Detectors reading the tile alone were also scored with four further seeds on species outside training ([checks.md §1](checks.md#1-training-seed)).

Secondary measures are AP on all tiles for accessible chromatin, recall at precision 0.5, and precision among the 1,000 highest-scoring tiles. For distal elements, secondary measures also include area under the ROC curve and the labelled share of highest-scoring tiles ([results.md §6](results.md#6-what-the-top-ranked-windows-contain)).

## When a combination counts

When does a combination count as working? It must beat the best single input of the same tier on the independent test species. The 95% interval of the difference averaged over those species must lie above zero.

The best single input and the combination tested are those that performed best on the leave-one-out species.

## Scripts, versions and data sources

Where are the procedures implemented? Evaluation scripts are in [`scripts/lattice/`](../scripts/lattice), and figure scripts are in [`scripts/figures/`](../scripts/figures). Scripts read and write under the directory named by `BRIDGE_BENCH`.

### Evaluation scripts

Which scripts perform each evaluation task? The list runs from lattice construction to exported tables. Inline settings name the alternatives used in the comparisons.

- **Lattices and start labels:** `lattice_layout.py`, `lattice_build.py`, `tss_reference.py` place blocks, cut tiles, apply the reference-start rule and label accessible chromatin.
- **Enhancer-candidate labels:** `enh_labels.py` applies the context check and candidate rules ([protocol.md](protocol.md#targets-and-label-rules)).
- **Training tables:** `tilelab.py`, `train_tiles.py`, `flank_tables.py` label training tiles, sample tables and add 500 bp of genomic sequence on each side.
- **Fine-tuned detectors:** `ft2_job.py` fine-tunes one detector per feature with a pair of species excluded, or the bundled fit with an internal chromosome test split and rat validation data. The launch settings for the bundled recipe use 2 epochs and no `SELECT_BEST`; the script's default is 3 epochs. The script scores lattice tiles with flanks. `FLANK=0` with `TABLES=train2/tables` uses the tile alone.
- **Frozen encoders:** `lattice_job.py`, `kmer_embed.py` compute representations per tile.
- **Gene models:** `genegeo.py` computes gene columns per tile through `bridge.genes`. `TOOL=augustus` reads another predictor's gene models. `lstack.py` with `GENES=augustus` supplies those models to the combiner.
- **Probes:** `lprobe.py`, `ltrain.py` fit probes on reference tables and lattice tiles from other species.
- **Combiners:** `lstack.py`, `export_combiners.py` fit gradient-boosted trees with one species left out and export the bundled combiners.
- **Measures:** `leval.py`, `base0.py`, `lres.py`, `lcompare.py`, `lpairs.py`, `lseeds.py`, `lreport.py`, `ldistal.py`, `ltop.py`, `lablate.py`, `lshipped.py` compute AP, block resamples, paired differences and seed spread. They produce the [results.md](results.md) tables and the distal-score analysis in [results.md §6](results.md#6-what-the-top-ranked-windows-contain).
- **Independent test species:** `lsealed.py` evaluates the independent test species listed in [results.md §1](results.md#1-what-was-tested). With `unseen`, it evaluates the species absent from pre-training.
- **Borzoi held-out regions:** `lborzoi.py` and `lattice_build.py` with `HELD_OUT` select human and mouse tiles outside Borzoi's training regions. Mouse blocks are placed inside the held-out regions ([checks.md §4](checks.md#4-borzoi-on-mouse-sequence-it-was-not-trained-on)).
- **Other encoders:** `lattice_job.py` with `PARTS=evo2` or `PARTS=alphagenome`, `lprobe.py`, `lenc.py` evaluate probes on frozen Evo 2 and AlphaGenome ([design-evidence.md](design-evidence.md#do-evo-2-and-alphagenome-help-on-genome-tiles)).
- **Reporter sets:** `func_windows.py`, `func_job.py`, `func2_job.py`, `lfunc.py`, `lvista.py` prepare windows, run models and score VISTA and DeepSTARR.
- **Activity probe:** `activity_job.py`, `lactivity.py` fit ridge regression on frozen vectors using measured fly enhancer activity ([results.md §7](results.md#7-enhancer-activity)).
- **Reusable tables:** `export_dataset.py` exports training tables, labelled tiles from training genomes and test tiles as Parquet.

### Sampled ranking and region benchmark

How were the sampled encoder comparisons fitted? The read-out, track-feature, training-relative and alternative-encoder experiments use precomputed vectors and a fixed AdamW recipe, rather than the package commands' logistic-regression fit. Sampled ranking uses up to 500 positive and 1,500 uniformly drawn background windows per species, with scores reweighted to 1% positives. Its panels contain 15 species for promoters, 8 for accessible chromatin and 6 for enhancer candidates; the grass extension contains 12 species for accessible chromatin.

Features are standardised on the training species. A linear output layer is fitted with AdamW at learning rate 0.001, in batches of 1,024, for at most 40 epochs. Training stops after four epochs without validation-loss improvement. Weight decay is 0.1 or 1, selected on a validation species; the seed is 0. `bridge train` and `bridge crossval` instead fit logistic regression to convergence. The effect of that fitting difference is reported in [design-evidence.md](design-evidence.md#how-to-read-this-file).

How does the region benchmark make encoder inputs comparable? [`scripts/reference/regions.py`](../scripts/reference/regions.py) samples the same regions and labelled windows for every encoder, using the [reference-table definitions](reference-detectors.md#the-probe-detectors). It samples 5,162 random regions of 114,688 bp from 17 assemblies; 5,101 regions hold a window.

Sampling selects up to 500 positive windows per species and feature, up to as many G+C-matched background windows, and 1,500 windows drawn uniformly from the sampled regions (1,000 for openness). There are 84,611 distinct 500 bp windows in total.

Window encoders embed each window with both strands averaged. Dense encoders embed each region once, then average the bins overlapping each window; AlphaGenome uses 262,144 bp of input. Combined encoders concatenate their two parts' vectors. Every encoder uses `bridge crossval --by species`, fitting a linear probe on the other species and scoring the held-out species.

### Model versions and settings

Which model versions and settings define these comparisons? The settings below identify the gene predictors and additional encoders. Gene prediction reads more sequence than the detector's 500 bp flanks.

Helixer 0.3.8 with HelixerPost 0.4.0 uses the released models `vertebrate_v0.3_m_0080`, `invertebrate_v0.3_m_0100`, `land_plant_v0.3_a_0080` and `fungi_v0.3_a_0100`. Prediction runs on each block with 200 kb of flanking sequence, or on whole scaffolds for species absent from pre-training.

AUGUSTUS 3.5.0 uses `--UTR=off` and the parameter sets named in [checks.md §3](checks.md#3-gene-models-from-another-predictor).

Evo 2 uses `evo2_7b`, read at `blocks.28.mlp.l3`. Other layers are selected with `EVO2_LAYERS`. AlphaGenome uses `all_folds` through `alphagenome_research` at commit `3eecf48`.

### Experimental references

Which experiments supply the labels? The tables below identify start-site, accessibility and enhancer-candidate sources for the two groups outside detector training. Species-specific processing is separate from the label rules above.

The table lists sources for the independent test species.

| Species | Start sites | Accessible chromatin | Enhancer candidates |
| --- | --- | --- | --- |
| Cattle | RAMPAGE of four livers, [Goszczynski et al. 2021](https://doi.org/10.1101/gr.267336.120) | Two livers, GSE158414 | EnhancerAtlas 3.0, eight contexts |
| *Nematostella* | Two replicates, GSE307384 | Two replicates, GSE307384 | None |
| *Candida* | [YeasTSS](http://www.yeastss.org/) clusters | Three parental controls, GSE284528 | None |

The absence of enhancer-candidate references for *Nematostella* and *Candida* limits their tested targets.

The table lists sources for the species absent from pre-training.

| Species | Start sites | Accessible chromatin |
| --- | --- | --- |
| *Dimorphilus* | Two CAGE replicates, [Martín-Durán et al. 2021](https://doi.org/10.1038/s41559-020-01327-6) | Authors' reproducible peaks from two replicates |
| *Oikopleura* | Six developmental stages, GSE78794, [Danks et al. 2018](https://doi.org/10.1186/s12864-018-4504-5) | Two tailbud replicates, GSE155772 |
| *Klebsormidium* | Four growth conditions, [Tounosu et al. 2023](https://doi.org/10.1038/s41598-023-36500-x) | None found |

*Oikopleura* accessibility peaks were called from 18 million read pairs per replicate with MACS3 at q < 0.01. The *Klebsormidium* CAGE reads were mapped for this test.

EnhancerAtlas files came from `http://singlecelldb.com/EnhancerAtlas3/DataProcess/download/enhancer/` (project <https://github.com/EvansGao/EnhancerAtlas3>). ENCODE registry files came from `https://downloads.wenglab.org/Registry-V4/`. Both sources were accessed on 2026-12-08.
