# Bundled detectors and combiners

What is bundled, and which model fits your genome? Choose a detector by target and clade below, then check its inputs, label definition and training panel. [Genome-tile accuracy](results.md) and [probe ranking tests and chromosome scans](probe-results.md) measure different tasks.

- [Which detector for which genome](#which-detector-for-which-genome)
- [Catalogue](#catalogue)
- [What is predicted](#what-is-predicted)
- [Combiners](#combiners)
- [Training data](#training-data)
- [Limits](#limits)
- [Reproducing](#reproducing)

## Which detector for which genome

Which bundled detector should you use? Use the fine-tuned detector for start sites, and choose accessible-chromatin and enhancer-candidate detectors using the target-specific evidence below.

The rows give choices by target and genome; each evidence link points to the corresponding genome-tile table in the stated results section.

| Target and genome | Bundled choice | Evidence and limits |
| --- | --- | --- |
| Start sites, any measured clade | `promoter-generator-ft` | [AP by species, results.md §2](results.md#2-transcription-start-sites); compare gene inputs using [combiner differences, results.md §3](results.md#3-gene-models-and-annotations) |
| Accessible chromatin, mammal | `open_chromatin-generator-borzoi` | [Distal-accessibility AP, results.md §4](results.md#4-accessible-chromatin-away-from-genes); Borzoi saw human and mouse assays |
| Accessible chromatin, other vertebrate, invertebrate, plant or fungus | `open_chromatin-generator-ft` | [Distal-accessibility AP, results.md §4](results.md#4-accessible-chromatin-away-from-genes); inspect species-specific failures before transferring to a new clade |
| Enhancer candidates, rat or cattle | `enhancer-generator-borzoi` | [Candidate AP, results.md §5](results.md#5-enhancer-candidates); support comes from the reference-table probe with Borzoi |
| Enhancer candidates, human, mouse or other measured clades | `enhancer-generator-ft` | [Candidate AP, results.md §5](results.md#5-enhancer-candidates); mouse's stronger lattice probe with Borzoi is not bundled |
| Any target, without a GPU | `promoter-kmer`, `open_chromatin-kmer`, `enhancer-kmer` | CPU baselines, not accuracy-leading choices; [start-site composition table, results.md §2](results.md#2-transcription-start-sites) and [probe measurements](probe-results.md#accuracy-on-held-out-species) |

Leave-one-out measurements evaluate detectors of the same construction with the scored species removed from fitting, not the shipped detector files on unseen members of their training panel. In the genome-tile comparisons, the GENERator–Borzoi probes use GENERator layer 13; bundled `*-generator-borzoi` uses the final layer, averaged over the window. The bundled probes themselves have [ranking and chromosome-scan measurements](probe-results.md#accuracy-on-held-out-species). Independent test species are scored with the bundled detectors.

For a phylum absent from the training panel, the sea-anemone results support start-site detection and comparison with a gene-model combiner, but not accessible-chromatin detection; enhancer candidates were not measured there ([results.md §2](results.md#2-transcription-start-sites), [results.md §4](results.md#4-accessible-chromatin-away-from-genes), [results.md §5](results.md#5-enhancer-candidates)).

For threshold calibration, masking and adaptation, use the [scan recipes](usage.md#scan-a-genome) and [adaptation recipe](usage.md#adapt-a-detector).

## Catalogue

What models are available? `bridge detectors` lists 25 bundled detectors and `bridge combiners` lists two bundled combiners. Use a bundled name wherever a detector or combiner directory is accepted.

The rows identify detector families, frozen or fine-tuned encoder configuration and recommended hardware. The models also run on a CPU, slowly.

| Name | Family | Encoder configuration | Recommended hardware |
| --- | --- | --- | --- |
| `promoter-generator-ft`, `open_chromatin-generator-ft`, `enhancer-generator-ft` | fine-tuned | GENERator-v2 1.2B, layer 13, last token | GPU |
| `*-generator-borzoi` | probe | frozen GENERator-v2 1.2B final layer, joined with Borzoi | GPU |
| `*-borzoi` | probe | frozen Borzoi trunk, dense | GPU |
| `*-generator` | probe | frozen GENERator-v2 1.2B final layer, mean pooling | GPU |
| `*-dnabert2` | probe | frozen DNABERT-2 | GPU |
| `*-kmer` | probe | 6-mer frequencies | CPU only |

For probes, `*` means `promoter`, `open_chromatin`, `enhancer` or `openness`; `regulatory` has only `kmer` and `dnabert2`. A probe is a linear model on a frozen encoder. The Borzoi trunk encodes sequence before the output heads.

Fine-tuned detectors score a 500 bp window with a 500 bp flank on each side, using a 5 MB adapter per detector. Probe windows span 500 bp; dense `-borzoi` averages 16 bins, covering 512 bp. Comparisons of probe families are in [the ranking tests](probe-results.md#accuracy-on-held-out-species).

Scanning requires a genome FASTA; combined probes read each window in its genomic surroundings. Probe training additionally needs a labelled sequence table; combined probes also need a genome and coordinate-bearing window names ([required training inputs](usage.md#prepare-training-inputs)).

Fine-tuned GENERator weights are MIT. Combined GENERator–Borzoi weights carry both MIT and CC BY 4.0 licences. All encoder weight licences, including DNABERT-2's checkpoint-card caveat, are in the [encoder catalogue](encoders.md#encoder-catalogue).

## What is predicted

What does a detector score mean? Fine-tuned detectors learn tile labels; probes learn labels on windows centred on elements. Those definitions differ, so probe ranking results do not establish accuracy on every tile of a genome.

The [tile and lattice definitions](glossary.md#scoring-geometry) distinguish the non-overlapping units used by the combiner from overlapping windows in [genome scanning](usage.md#scan-a-genome).

### Fine-tuned detector labels

Which labels train the fine-tuned detectors? They use the chromosome-wide tile rules of [the protocol](protocol.md#targets-and-label-rules), summarised by target below.

- **`promoter-generator-ft`:** a positive tile contains a reference transcription start site, one per gene promoter, supported by mapped transcript 5′ ends. A negative tile has no reference start within 250 bp.
- **`open_chromatin-generator-ft`:** a positive tile overlaps repeatedly accessible chromatin; zebrafish developmental stages and the four dicots' published leaf sets use one accessible-region set rather than repeated experiment support. A negative tile overlaps no region open in any experiment.
- **`enhancer-generator-ft`:** a positive tile lies more than 1 kb from every gene start. At least 250 bp must lie in enhancer candidates of two or more contexts, meaning tissues, cell types or developmental stages. A negative tile lies more than 1 kb from every gene start and overlaps no enhancer candidate from any context.

Ambiguous tiles and N-rich tiles are excluded under [the protocol's label rules](protocol.md#targets-and-label-rules).

An enhancer candidate is an assay-derived interval, not evidence of reporter-tested activity. Human and mouse use ENCODE distal enhancer-like elements instead of the general context-count rule; other species use filtered EnhancerAtlas contexts ([label definitions and exceptions](protocol.md#targets-and-label-rules)). Enhancer detectors were not trained next to gene starts, so scores there are undefined by training ([usage.md](usage.md#candidate-enhancers)).

### The probe detectors

Which labels train probes? They describe centred windows rather than tile coverage, with quantitative `openness` and overlapping `regulatory` targets as defined below.

- **`promoter`:** the window is centred on an EPDnew transcription start site, supported experimentally mostly by CAGE (cap analysis of gene expression).
- **`open_chromatin`:** an accessibility peak covers at least half of the central 200 bp in at least two panel samples. Assays are ATAC-seq (assay for transposase-accessible chromatin sequencing), or DNase-seq for some plants. Zebrafish requires one of five replicate-reproducible developmental stages.
- **`enhancer`:** the window is centred on an accessible region beyond 2 kb of every annotated transcription start site, or 1 kb in fly and worm. It must overlap H3K27ac (acetylated histone H3 lysine 27) peaks from at least two experiments. Zebrafish instead requires an active-enhancer chromatin state at one stage or more.
- **`openness`:** the quantitative target is the fraction of panel samples in which the window is open, from 0 to 1.
- **`regulatory`:** each window has one label per feature. The `promoter` label requires its centre within 100 bp of an EPDnew start site. Other labels follow the rules above, except a promoter window cannot also be an enhancer candidate. Partial evidence or missing species data leaves labels undecided.

Enhancer candidates are distal accessible regions with an active histone mark, not reporter-tested elements. Probes cannot distinguish enhancer candidates from other accessible chromatin ([evidence](design-evidence.md#do-enhancer-candidate-scores-distinguish-accessible-chromatin)).

Both backgrounds use the same genome. **Genomic background** excludes windows within 500 bp of EPDnew starts for promoters, within 100 bp of accessibility or H3K27ac peaks for accessible chromatin, or within 100 bp of H3K27ac marks for enhancer candidates. Bundled probes use this uniformly sampled background. **G+C-matched background** pairs each positive with an unmarked window of matching guanine and cytosine (G+C) content in 5%-wide bins ([base-composition controls](probe-results.md#how-much-is-base-composition)).

## Combiners

Which combiner matches your gene file? `tss-genes` takes predicted gene models; `tss-annotation` takes a curated annotation. Both require the genome and the three fine-tuned detectors.

The rows distinguish required gene inputs and their interpretation.

| Combiner | Input | Gene information |
| --- | --- | --- |
| `tss-genes` | predicted genes, GFF3 or GTF | one transcript per gene, with exons, coding sequence and 5′ UTR |
| `tss-annotation` | curated annotation, GFF3 or GTF | 5′ end of every transcript |

Files from Helixer, AUGUSTUS, BRAKER, NCBI and Ensembl are read. The bundled gene-model combiner was trained on Helixer; AUGUSTUS without untranslated regions was also measured ([checks.md §3](checks.md#3-gene-models-from-another-predictor)). Accuracy with the other listed sources is not measured. Supply the whole assembly because genome-wide feature ranks affect scores; transcript selection, UTR inference and the derived feature inventory are defined in [methodology.md](methodology.md#gene-models-and-the-combiner).

The combiners were trained on tiles of the eight leave-one-out species ([`scripts/lattice/export_combiners.py`](../scripts/lattice/export_combiners.py)). Each tile carries scores from detectors trained without that tile's species. For computation details, see [methodology.md](methodology.md#gene-models-and-the-combiner).

## Training data

Which species supply training data? Fine-tuned detectors and probes use different panels and splits. Rat sets thresholds rather than contributing to fitted detector weights.

![Matrix of 31 species by kind of element, showing training, leave-one-out testing and test-only species for fine-tuned detectors](figures/species.svg)

### Fine-tuned training panel

How are fine-tuned training examples selected? Training draws up to 3,000 positive tiles and up to 9,000 uniformly sampled negative tiles per species. Four negatives per positive are drawn before those caps, so the ratio is three per positive when both caps apply and four with fewer positives; small genomes with few negative tiles have fewer. Every tile is stored with up to 500 bp on either side ([`scripts/lattice/flank_tables.py`](../scripts/lattice/flank_tables.py)). Test megabases and a margin are excluded from training ([protocol.md](protocol.md#blocks-tiles-and-lattices)); budding yeast is tested whole and has no such exclusion.

**Promoters:** the following species and assemblies supply EPDnew promoter collections ([EPDnew](https://epd.expasy.org)).

- human (hg38)
- macaque (rheMac8)
- mouse (mm10)
- rat (rn6)
- dog (canFam3)
- chicken (galGal5)
- zebrafish (danRer11, lifted from danRer7)
- fruit fly (dm6)
- honeybee (Amel_4.5)
- *C. elegans* (ce11, lifted from ce6)
- *Arabidopsis* (TAIR10)
- maize (B73 RefGen_v3)
- budding yeast (sacCer3)
- fission yeast (ASM294v2)
- *Plasmodium falciparum* (ASM276v2)

YeasTSS supplies additional CAGE start clusters ([McMillan et al. 2019](https://doi.org/10.1093/database/baz048); [YeasTSS](http://www.yeastss.org)). For each annotated gene, training uses the strongest cluster from 1,000 bp upstream to 100 bp downstream if expression reaches 1 tag per million.

- *Kluyveromyces lactis* (ASM251v1)
- *Yarrowia lipolytica* (ASM252v1)
- *Saccharomyces paradoxus* (ASM207905v1)
- *Naumovozyma castellii* (ASM23734v1)
- *Schizosaccharomyces japonicus* (SJ5)

**Accessible chromatin:** the source groups below identify species, assemblies and assays.

- human, mouse, rat, fruit fly, *C. elegans* (ce11), budding yeast: [ChIP-Atlas](https://chip-atlas.org) ATAC-seq peaks (MACS2, q < 1e-5) of 24 experiments per species.
- zebrafish (danRer11): [DANIO-CODE](https://danio-code.irb.hr) reproducible ATAC-seq regions of five developmental stages.
- *Arabidopsis*, maize (B73 RefGen_v4), sorghum (NCBIv3), *Setaria italica* (v2.0), *Brachypodium distachyon* (v3.0; PlantDeepSEA labels it Bd21-3 v1.1, but its chromosome lengths are those of v3.0): [PlantDeepSEA](https://xielab.hzau.edu.cn/PlantDeepSEA/) peaks of 9 to 19 ATAC-seq and DNase-seq samples per species.
- pig (Sscrofa11.1): ATAC-seq peaks of eight tissues in two animals, GEO series GSE158414.
- chicken (GRCg6a): 34 ATAC-seq peak sets (17 tissue labels, two samples each) of the FAANG chicken atlas (Figshare article 20032103).
- *Eutrema salsugineum* (Eutsalg1_0), soybean (Glycine_max_v2.0), common bean (PhaVulg1_0), poplar (Pop_tri_v3): the published set of leaf accessible regions of each species, GEO series GSE128434 (Lu et al. 2019).

**Enhancer candidates:** human and mouse use distal enhancer-like elements from the [ENCODE registry](https://screen.wenglab.org), version 4. Rat, zebrafish, fruit fly, *C. elegans*, *Arabidopsis*, pig and chicken use [EnhancerAtlas 3.0](http://singlecelldb.com/EnhancerAtlas3/downloadv3.php) consensus enhancer candidates from contexts that passed the check.

Twenty species supply start sites, eighteen accessible chromatin and nine enhancer candidates. Rat only sets thresholds in each table. Pig is a relative of cattle. Cattle, *Nematostella* and *Candida* supply no training data and are the independent test species of [results.md §1](results.md#1-what-was-tested).

Bundled fine-tuned detectors train on every table species except rat, using the [fine-tuning settings](usage.md#fine-tune-a-detector) ([`scripts/lattice/ft2_job.py`](../scripts/lattice/ft2_job.py)). Stored call thresholds assume 1% positive windows; use `--call-fraction` in a new genome.

Accuracy is estimated using matched training runs with one or two species removed and bundled detectors on independent test species ([results.md](results.md)). Seed sensitivity for tile-only detectors is in [checks.md §1](checks.md#1-training-seed). Related-species effects are in [design-evidence.md](design-evidence.md#do-related-training-species-help); a relative does not guarantee transfer, as *Candida* accessible chromatin shows.

### Probe training panel and splits

Which splits train the bundled probes? They train on all species of their table except rat and mouse. Rat selects thresholds and regularisation; stored mouse metrics are available through `bridge info`. Stored thresholds assume 1% positive windows. Mouse is excluded from probe fitting, not from Borzoi pre-training.

The source groups below give the probe panel's species, assemblies and assays.

- promoter: human (hg38), macaque (rheMac8), mouse (mm10), rat (rn6), dog (canFam3), chicken (galGal5), zebrafish (danRer7), fruit fly (dm6), honeybee (Amel_4.5), *C. elegans* (ce6), *Arabidopsis* (TAIR10), maize (B73 RefGen_v3), budding yeast (sacCer3), fission yeast (ASM294v2), *Plasmodium falciparum* (ASM276v2). [EPDnew](https://epd.expasy.org) promoter collections.
- open chromatin, openness: human, mouse, rat, fruit fly, *C. elegans* (ce11), budding yeast. [ChIP-Atlas](https://chip-atlas.org) ATAC-seq peaks (MACS2, q < 1e-5) of 24 experiments per species.
- zebrafish (danRer11). [DANIO-CODE](https://danio-code.irb.hr) reproducible ATAC-seq regions of five developmental stages.
- *Arabidopsis*. [PlantDeepSEA](https://xielab.hzau.edu.cn/PlantDeepSEA/) peaks of 14 ATAC-seq and 5 DNase-seq samples.
- enhancer: human, mouse, rat, fruit fly, *C. elegans*. ChIP-Atlas H3K27ac peaks of 16 experiments per species, with the accessibility panels above and RefSeq transcript starts (UCSC `refGene`).
- zebrafish. DANIO-CODE chromatin states, RefSeq transcript starts.
- regulatory: the eight species with the accessible-chromatin panels listed above.

Human and mouse chromatin backgrounds exclude ENCODE candidate cis-regulatory elements (registry V3); promoter backgrounds do not. ChIP-Atlas experiments are used only with at least 60% mapped reads and a genome-specific minimum peak count. Selection cycles through cell-type classes to avoid tissue dominance ([rules](../scripts/reference/panels.json)).

Reference tables (`build.py`) contain up to 2,000 positives per species and feature, as many G+C-matched windows and three times as many genomic background windows. They train bundled `-kmer` and `-dnabert2` probes and support the [base-composition control](probe-results.md#how-much-is-base-composition).

The region benchmark (`regions.py`) contains random 114,688 bp regions with up to 500 positives and 1,500 genomic background windows. It trains bundled `-generator`, `-borzoi` and `-generator-borzoi` probes and supplies the [held-out-species ranking tests](probe-results.md#accuracy-on-held-out-species), except grass rows.

## Limits

What cannot these scores establish? Detectors score sequence, not cell type or reporter-tested activity. Training provenance limits claims about an unseen species.

- The probe detectors were trained on fewer species than the fine-tuned ones and on windows centred on elements. Their ranking accuracy comes from ranking tests on such windows, which is not the task of scoring every tile of a genome; on that task probes of the same construction are measured in [results.md](results.md#summary).
- Every detector scores sequence alone, so a locus gets one score for all cell types.
- Enhancer detectors predict assay-derived candidates, not tested activity ([results.md §7](results.md#7-enhancer-activity)).
- Detectors built on Borzoi have seen human and mouse assays. For distal accessible chromatin outside mammals, a probe with Borzoi was not better than one on the language model alone ([results.md §4](results.md#4-accessible-chromatin-away-from-genes)).

## Reproducing

How do you rebuild the training inputs? Use the scripts of [protocol.md](protocol.md#scripts-versions-and-data-sources) for fine-tuned detectors and combiners. Probe detectors use the tables written by [`scripts/reference/`](../scripts/reference).

```bash
python scripts/reference/build.py   --cache CACHE --out TABLES     # reference tables (downloads 22 GB of genomes)
python scripts/reference/regions.py --cache CACHE --out BENCH      # region benchmark
```

