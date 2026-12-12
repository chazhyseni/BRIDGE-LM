# Reference detectors and combiners

What is bundled with the package, which of it to use for which genome, what
exactly each detector predicts, and what it was trained on. Accuracy on
species left out of training is in [results.md](results.md); terms are
explained in the [glossary](glossary.md).

`bridge detectors` lists the 25 detectors and `bridge combiners` the two
combiners. A bundled detector or combiner is used by name wherever a
directory is accepted.

## What is bundled

| Name | What it is | Needs |
| --- | --- | --- |
| `promoter-generator-ft`, `open_chromatin-generator-ft`, `enhancer-generator-ft` | the **fine-tuned detectors**: GENERator-v2 1.2B, first 13 of 26 layers, last token, fine-tuned for one kind of element, reading each 500 bp window with the 500 bp on either side; a 5 MB adapter each | GPU; MIT weights |
| `tss-genes`, `tss-annotation` | the **combiners**: transcription start sites from the three fine-tuned detectors and gene models (`bridge combine`) | the three detectors; a GFF3 of predicted genes, or an annotation |
| `*-generator-borzoi`, `*-borzoi`, `*-generator`, `*-dnabert2`, `*-kmer` | the **probe detectors**: a linear model on a frozen encoder ([below](#the-probe-detectors)) | GPU, except `*-kmer` |

## Which detector for which genome

| Your genome | Start sites | Accessible chromatin | Enhancer candidates |
| --- | --- | --- | --- |
| mammal | `promoter-generator-ft` | `open_chromatin-generator-borzoi` | `enhancer-generator-borzoi` |
| other vertebrate, invertebrate, plant or fungus | `promoter-generator-ft`; with an annotation, `bridge combine` | `open_chromatin-generator-ft` | `enhancer-generator-ft` |
| any, without a GPU | `promoter-kmer` | `open_chromatin-kmer` | `enhancer-kmer` |
| phylum absent from the [training species](#training-data) | `bridge combine` with gene models, predicted or annotated | at the random level in the one such species tested | not tested |

The table condenses [results.md](results.md). Its evidence comes from
**tiles**, the non-overlapping 500 bp windows that cover 20 to 45 randomly
placed megabases of a genome (its **lattice**), in species that the detectors
were not trained on. **Average precision** (AP) measures how well a score
ranks the positive tiles above the others: 1 is perfect, and a random score
reaches the share of positive tiles. **Distal** tiles lie more than 1 kb from
every gene start. The evidence for each row:

- **Start sites.** The fine-tuned detector alone reaches 0.30–0.92 across
  eleven species. Joined with predicted gene models it gains in human
  (+0.03), fly (+0.07), nematode (+0.02) and sea anemone (+0.09), is level
  in mouse, rat, zebrafish and *Arabidopsis*, and is lower in budding yeast
  (−0.03), *Candida* (−0.02) and cattle (−0.05), so without an annotation
  the detector is used alone. Joined with an annotation it gains 0.06–0.07
  in the mean and loses in no species by more than 0.01.
- **Accessible chromatin.** On distal tiles the fine-tuned detector leads
  every probe in zebrafish (0.47), fly (0.39) and *Arabidopsis* (0.78); in
  nematode and budding yeast it reaches 0.37 and 0.28, where a probe on the
  frozen language model reaches 0.33 and 0.35. In rat a probe on the
  language model joined with the Borzoi track model ranks distal regions
  better (0.38 against 0.28); in cattle the two are level (0.30 and 0.29).
  Human and mouse are not a test
  of it, because Borzoi was trained on their assays. In *Candida* the
  detector reaches 0.46 and G+C content alone 0.59.
- **Enhancer candidates.** Against a probe with the track model trained on
  the reference tables, the fine-tuned detector is ahead in nematode (0.76
  against 0.37), *Arabidopsis* (0.53 against 0.12), zebrafish (0.32 against
  0.22) and mouse (0.53 against 0.46), and level in fly (0.71 against 0.69)
  and human (0.52 against 0.53). In rat and cattle, the two mammals whose
  data Borzoi never saw, the probe is better (0.41 against 0.30, and 0.32
  against 0.22).
- **Phylum absent from training.** In the sea anemone, start sites are found
  (0.50, and 0.59 with predicted gene models, where random is 0.013) and accessible
  chromatin is not (0.03, random 0.02). Enhancer candidates could not be
  tested there.

The probes with the track model in these comparisons are not the bundled
files. They join the same two encoders, read GENERator at layer 13 where the
bundled `*-generator-borzoi` read its final layer, and were trained on the
reference tables with the scored species left out. The bundled files were
measured in ranking tests and chromosome scans
([below](#accuracy-on-held-out-species)), not on the lattices.

Then, for any genome that is not one of the training species:

1. **Calibrate on the genome**: `--call-fraction Q`, with `Q` near the
   fraction of the genome the feature covers, about 0.01 for promoters in a
   mammal-sized genome and 0.05–0.1 in a compact genome such as *Drosophila*
   or *Arabidopsis*
   ([why](methodology.md#5-from-scores-to-calls-in-a-genome-never-seen)).
2. **With `-kmer`, `-borzoi` and `-generator-borzoi` detectors, leave out
   sequence that is mostly repeat** if the FASTA is soft-masked
   (`--max-masked-fraction 0.5`): in mouse their false promoter calls were
   concentrated there.
3. **If a few dozen elements are known** in the species, adapt the detector to
   them (`bridge train --start-from`); **if a relative has labelled elements**,
   train with them.

## What is predicted

The fine-tuned detectors were trained and measured on tiles, and
`bridge combine` scores tiles. `bridge scan` scores overlapping 500 bp
windows, by default every 125 bp (`--stride`). The definitions are
operational: they say which tiles of the training species counted as
examples.

| Detector | A tile is a positive example when ... | ... and a negative example when |
| --- | --- | --- |
| `promoter-generator-ft` | it contains a reference transcription start site: one start per gene promoter, supported by mapped 5′ ends of transcripts | it has no reference start within 250 bp |
| `open_chromatin-generator-ft` | at least 250 bp of it lie in regions open in two or more experiments (ATAC-seq; DNase-seq for some plant samples) | it overlaps no region open in any experiment |
| `enhancer-generator-ft` | it lies more than 1 kb from every gene start, and at least 250 bp of it lie in candidate enhancers of two or more contexts (a context is one tissue, cell type or developmental stage) | it lies more than 1 kb from every gene start and overlaps no candidate enhancer of any context |

Tiles that are neither are left out, as are tiles with more than 10% N. The
rules are those of the evaluation
([protocol.md §4](protocol.md#4-targets-and-labels)), applied to whole
chromosomes. Three points follow from them:

- A **candidate enhancer** is an interval called mainly from chromatin and
  transcription assays. For human and mouse it is a distal enhancer-like
  element of the ENCODE registry; for the other species, the consensus
  intervals of EnhancerAtlas 3.0 in contexts that passed a check against
  accessible chromatin ([results.md §2](results.md#2-labels)). Being
  in either source does not mean an interval was tested in a reporter assay.
- The enhancer detector never saw a tile next to a gene start, so its scores
  there are not defined by training
  ([usage.md](usage.md#candidate-enhancers)).
- Where the source gives one set of regions per condition, one set suffices
  for a positive tile: zebrafish (one set per developmental stage) and the
  four dicots (one published set of leaf regions each).
- For human and mouse the enhancer rule is membership of the registry, not a
  count of contexts.

## Training data

![Matrix of 31 species by kind of element, showing which species each fine-tuned detector was trained on, which were also tested by removing them from training, and which were used only for testing](figures/species.svg)

Up to 3,000 positive tiles per species and three negative tiles for each,
drawn uniformly from the tiles the rules allow. Every tile is stored with up
to 500 bp of the genome on either side
([`scripts/lattice/flank_tables.py`](../scripts/lattice/flank_tables.py)). The megabases on which a
species is tested ([protocol.md §3](protocol.md#3-unit-tiles-on-a-test-lattice)),
with a margin, are never training tiles; budding yeast is tested whole and
has no such exclusion.

| Detector | Species (assembly) | Source |
| --- | --- | --- |
| `promoter-generator-ft` | human (hg38), macaque (rheMac8), mouse (mm10), rat (rn6), dog (canFam3), chicken (galGal5), zebrafish (danRer11, lifted from danRer7), fruit fly (dm6), honeybee (Amel_4.5), *C. elegans* (ce11, lifted from ce6), *Arabidopsis* (TAIR10), maize (B73 RefGen_v3), budding yeast (sacCer3), fission yeast (ASM294v2), *Plasmodium falciparum* (ASM276v2) | [EPDnew](https://epd.expasy.org) promoter collections |
| | *Kluyveromyces lactis* (ASM251v1), *Yarrowia lipolytica* (ASM252v1), *Saccharomyces paradoxus* (ASM207905v1), *Naumovozyma castellii* (ASM23734v1), *Schizosaccharomyces japonicus* (SJ5) | CAGE start clusters of [YeasTSS](http://www.yeastss.org) ([McMillan et al. 2019](https://doi.org/10.1093/database/baz048)); for each annotated gene the strongest cluster from 1,000 bp upstream to 100 bp downstream, if expressed at 1 tag per million or more |
| `open_chromatin-generator-ft` | human, mouse, rat, fruit fly, *C. elegans* (ce11), budding yeast | [ChIP-Atlas](https://chip-atlas.org) ATAC-seq peaks (MACS2, q < 1e-5) of 24 experiments per species |
| | zebrafish (danRer11) | [DANIO-CODE](https://danio-code.irb.hr) reproducible ATAC-seq regions of five developmental stages |
| | *Arabidopsis*, maize (B73 RefGen_v4), sorghum (NCBIv3), *Setaria italica* (v2.0), *Brachypodium distachyon* (v3.0; PlantDeepSEA labels it Bd21-3 v1.1, but its chromosome lengths are those of v3.0) | [PlantDeepSEA](https://xielab.hzau.edu.cn/PlantDeepSEA/) peaks of 9 to 19 ATAC-seq and DNase-seq samples per species |
| | pig (Sscrofa11.1) | ATAC-seq peaks of eight tissues in two animals, GEO series GSE158414 |
| | chicken (GRCg6a) | 34 ATAC-seq peak sets (17 tissue labels, two samples each) of the FAANG chicken atlas (Figshare article 20032103) |
| | *Eutrema salsugineum* (Eutsalg1_0), soybean (Glycine_max_v2.0), common bean (PhaVulg1_0), poplar (Pop_tri_v3) | the published set of leaf accessible regions of each species, GEO series GSE128434 (Lu et al. 2019) |
| `enhancer-generator-ft` | human, mouse | distal enhancer-like elements of the [ENCODE registry](https://screen.wenglab.org) of candidate cis-regulatory elements, version 4 |
| | rat, zebrafish, fruit fly, *C. elegans*, *Arabidopsis*, pig, chicken | [EnhancerAtlas 3.0](http://singlecelldb.com/EnhancerAtlas3/downloadv3.php) consensus enhancers of the contexts that passed the check |

Twenty species for start sites, eighteen for accessible chromatin, nine for
enhancer candidates; in each table rat only sets thresholds. Pig is a
relative of cattle. Cattle, *Nematostella* and *Candida* contribute no
training data; they are the independent test species of
[results.md §7](results.md#7-independent-test-species).

**Why relatives matter.** Without a grass in training, open chromatin of a
held-out grass was found with an average precision of 0.03–0.08 in a ranking
test; with three other grasses, 0.21–0.46
([design-evidence.md §5](design-evidence.md#5-training-species-related-to-the-target)).
The same shows on whole stretches of genome: a detector reading the tile
alone reached 0.70 on distal tiles of *Arabidopsis*, held out, with a
crucifer and three other dicots in training, against 0.39 without them, and
the sea anemone,
with no relative, stays at the random level. A relative is not sufficient:
budding yeast is in training, and in *Candida* G+C content alone ranks
accessible regions better than the detector.

## How the fine-tuned detectors were made

`bridge finetune` with the settings of
[methodology.md §3.2](methodology.md#32-fine-tuning-the-encoder-bridge-finetune),
two epochs, on the tables above
([`scripts/lattice/ft2_job.py`](../scripts/lattice/ft2_job.py)). Rat only
sets the thresholds and is not trained on. Call thresholds are set for
sequence in which 1% of windows carry the feature; in a new genome take them
from the genome itself (`--call-fraction`).

The bundled files were trained on all other species of their table. Their
accuracy is estimated in two ways ([results.md](results.md)): by detectors
trained the same way with one or two species removed, tested on those
species; and by the bundled files themselves on three species absent from
all training. The training seed was varied for detectors that read the tile
alone: four more runs differed by about 0.01 in average precision
([checks.md §1](checks.md#1-training-seed)).

**The combiners** were trained on the tiles of the eight leave-one-out
species
([`scripts/lattice/export_combiners.py`](../scripts/lattice/export_combiners.py)).
Each training tile carries detector scores from detectors that had not seen
the tile's species.

## The probe detectors

### What they are

A probe learns from a frozen encoder, whose sequence-encoding weights stay fixed.

| Detectors | Encoder | How it was made | Needs |
| --- | --- | --- | --- |
| `*-generator-borzoi` | GENERator-v2 1.2B joined with the Borzoi trunk, frozen | probe on the region benchmark | GPU; MIT and CC BY 4.0 weights |
| `*-borzoi` | Borzoi trunk, frozen, dense | probe on the region benchmark, bins pooled over 500 bp | GPU; 4 s per megabase |
| `*-generator` | GENERator-v2 1.2B, final layer, mean pooling, frozen | probe on the region benchmark | GPU |
| `*-dnabert2` | DNABERT-2, frozen | probe on the reference tables | less accurate than the above; comparison detector |
| `*-kmer` | 6-mer frequencies | probe on the reference tables | CPU only |

`*` means `promoter`, `open_chromatin`, `enhancer` or `openness`; `regulatory`
has only `kmer` and `dnabert2`. A 6-mer contains six bases. GPU means graphics
processing unit; CPU means central processing unit. The trunk of Borzoi is the
part that encodes sequence, without its output heads.

**Fixed split:** training uses all table species except rat and mouse. Rat chooses
thresholds and regularisation; mouse metrics are stored (`bridge info`). Thresholds
assume 1% of windows carry the feature. Borzoi's trunk saw human and mouse tracks:
mouse is not unseen. [Held-out tests](#accuracy-on-held-out-species) use separate runs.

Windows span 500 base pairs (bp); dense `-borzoi` averages 16 bins, or 512 bp.
Positive examples follow these operational definitions:

| Feature | A window is a positive example when ... |
| --- | --- |
| `promoter` | it is centred on an EPDnew transcription start site, experimentally supported mostly by CAGE (cap analysis of gene expression) |
| `open_chromatin` | at least half of its central 200 bp is covered by an accessibility peak from ATAC-seq (assay for transposase-accessible chromatin sequencing), or DNase-seq for some plant samples, in at least two samples of the species' panel; zebrafish requires one of five replicate-reproducible developmental stages |
| `enhancer` | it is centred on an accessible region, lies beyond 2 kb (fly and worm: 1 kb) of every annotated transcription start site, and overlaps H3K27ac (acetylated histone H3 lysine 27) peaks of at least two experiments; zebrafish requires an active-enhancer chromatin state at one stage or more |
| `openness` (quantitative) | the target is the fraction of the panel's samples in which the window is open, from 0 to 1 |
| `regulatory` (overlapping labels) | each window has a label per feature: `promoter` when its centre is within 100 bp of an EPDnew start site; `open_chromatin` and `enhancer` as above, except a promoter window is never also an enhancer. Labels are undecided where evidence is partial or the species lacks data |

Enhancers are distal accessible candidates with an active histone mark, not
reporter-tested elements; probes cannot distinguish them from other open chromatin ([evidence](design-evidence.md#9-enhancer-scores-and-open-chromatin)).

Both backgrounds use the same genome. **Genomic background** excludes windows
within 500 bp of EPDnew starts for promoters, within 100 bp of accessibility or
H3K27ac peaks for open chromatin, or within 100 bp of H3K27ac marks for enhancers.
Bundled probes use this uniformly sampled background. **G+C-matched background**
pairs each positive with an unmarked window of matching guanine and cytosine
(G+C) content in 5%-wide bins ([encoder comparison](encoders.md#measured-comparison)).

| Feature | Species (assembly) | Source |
| --- | --- | --- |
| promoter | human (hg38), macaque (rheMac8), mouse (mm10), rat (rn6), dog (canFam3), chicken (galGal5), zebrafish (danRer7), fruit fly (dm6), honeybee (Amel_4.5), *C. elegans* (ce6), *Arabidopsis* (TAIR10), maize (B73 RefGen_v3), budding yeast (sacCer3), fission yeast (ASM294v2), *Plasmodium falciparum* (ASM276v2) | [EPDnew](https://epd.expasy.org) promoter collections |
| open chromatin, openness | human, mouse, rat, fruit fly, *C. elegans* (ce11), budding yeast | [ChIP-Atlas](https://chip-atlas.org) ATAC-seq peaks (MACS2, q < 1e-5) of 24 experiments per species |
| | zebrafish (danRer11) | [DANIO-CODE](https://danio-code.irb.hr) reproducible ATAC-seq regions of five developmental stages |
| | *Arabidopsis* | [PlantDeepSEA](https://xielab.hzau.edu.cn/PlantDeepSEA/) peaks of 14 ATAC-seq and 5 DNase-seq samples |
| enhancer | human, mouse, rat, fruit fly, *C. elegans* | ChIP-Atlas H3K27ac peaks of 16 experiments per species, with the accessibility panels above and RefSeq transcript starts (UCSC `refGene`) |
| | zebrafish | DANIO-CODE chromatin states, RefSeq transcript starts |
| regulatory | the eight species with chromatin data above | as above |

Human and mouse chromatin backgrounds exclude ENCODE candidate cis-regulatory
elements (registry V3); promoter backgrounds do not. ChIP-Atlas experiments are
used only with at least 60% mapped reads and a genome-specific minimum peak count. Selection cycles
through cell-type classes to avoid tissue dominance ([rules](../scripts/reference/panels.json)).

| Tables | Hold, per species and feature | Used for |
| --- | --- | --- |
| reference tables (`build.py`) | up to 2,000 positive windows, as many G+C-matched and three times as many genomic background windows | training bundled `-kmer` and `-dnabert2` probes; the [composition comparison](#how-much-is-base-composition) |
| region benchmark (`regions.py`) | random 114,688 bp regions with up to 500 positive and 1,500 genomic background windows | training bundled `-generator`, `-borzoi` and `-generator-borzoi` probes; test set of the [held-out-species tables](#accuracy-on-held-out-species), except grass rows |

```bash
python scripts/reference/build.py   --cache CACHE --out TABLES     # reference tables (downloads 22 GB of genomes)
python scripts/reference/regions.py --cache CACHE --out BENCH      # region benchmark
```

### Accuracy on held-out species

`bridge crossval --by species` holds each species out once and rotates the
threshold and regularisation species among the others. Tests use the region
benchmark, except grass rows: their probes include grasses in training and use
grass test tables, without Borzoi embeddings. Human and mouse are not unseen for Borzoi.

**Precision of the top 1%** calls the highest-scoring 1% at 1% prevalence
(windows carrying the feature). Chance is 0.01. This ranking needs no transferred
threshold, as `bridge scan --call-fraction 0.01` aims to do. **AUROC**, area under
the receiver operating characteristic curve, permits literature comparisons but
is insensitive to scan false positives ([evaluation](methodology.md#9-evaluation-what-each-number-means)).

Two cautions: with 1,500 background windows per species, the top 1% contains few
background windows; uncertainty is ±0.1 or more, so differences between
neighbouring cells are not resolved.
Prevalence of 1% suits mammals but understates precision in compact genomes.

**Promoter**:

| Held-out species | `-kmer` | `-generator` | `-generator-borzoi` |
| --- | --- | --- | --- |
| human | 0.47 | 0.60 | 0.71 |
| macaque | 0.59 | 0.72 | 0.71 |
| mouse | 0.49 | 0.60 | 0.66 |
| rat | 0.53 | 0.66 | 0.72 |
| dog | 0.48 | 0.67 | 0.66 |
| chicken | 0.47 | 0.66 | 0.71 |
| zebrafish | 0.04 | 0.46 | 0.59 |
| fruit fly | 0.05 | 0.16 | 0.24 |
| honeybee | 0.01 | 0.10 | 0.11 |
| *C. elegans* | 0.01 | 0.17 | 0.23 |
| *Arabidopsis* | 0.04 | 0.36 | 0.40 |
| maize | 0.05 | 0.19 | 0.33 |
| budding yeast | 0.02 | 0.23 | 0.24 |
| fission yeast | 0.02 | 0.17 | 0.17 |
| *P. falciparum* | 0.02 | 0.01 | 0.01 |

**Open chromatin**:

| Held-out species | `-kmer` | `-generator` | `-generator-borzoi` |
| --- | --- | --- | --- |
| human | 0.08 | 0.18 | 0.58 |
| mouse | 0.06 | 0.22 | 0.43 |
| rat | 0.09 | 0.20 | 0.42 |
| zebrafish | 0.01 | 0.10 | 0.15 |
| fruit fly | 0.04 | 0.08 | 0.08 |
| *C. elegans* | 0.06 | 0.20 | 0.21 |
| *Arabidopsis* | 0.01 | 0.11 | 0.09 |
| maize | 0.12 | 0.36 | |
| sorghum | 0.23 | 0.46 | |
| *Setaria* | 0.16 | 0.33 | |
| *Brachypodium* | 0.11 | 0.29 | |
| budding yeast | 0.07 | 0.17 | 0.23 |

**Enhancer**:

| Held-out species | `-kmer` | `-generator` | `-generator-borzoi` |
| --- | --- | --- | --- |
| human | 0.06 | 0.10 | 0.27 |
| mouse | 0.00 | 0.12 | 0.46 |
| rat | 0.12 | 0.22 | 0.39 |
| zebrafish | 0.02 | 0.09 | 0.10 |
| fruit fly | 0.02 | 0.06 | 0.06 |
| *C. elegans* | 0.12 | 0.18 | 0.17 |

Mean promoter precision over 15 species: 0.22 (`-kmer`), 0.38 (`-generator`),
0.43 (`-generator-borzoi`). Borzoi-trunk probes lead for mammalian chromatin
(0.42–0.58) and enhancers (0.27–0.46). *Plasmodium* promoters fail; no training
relative is near, and its genome is about 80% A+T (Gardner et al., *Nature* 2002).

### How much is base composition

G+C alone was compared with leave-one-species-out AUROC on reference backgrounds:

| Held-out species | promoter: G+C / `kmer` / `dnabert2` | open chromatin: G+C / `kmer` / `dnabert2` | enhancer: G+C / `kmer` / `dnabert2` |
| --- | --- | --- | --- |
| human | 0.92 / 0.91 / 0.95 | 0.78 / 0.76 / 0.82 | 0.77 / 0.77 / 0.81 |
| macaque | 0.95 / 0.97 / 0.98 | | |
| mouse | 0.92 / 0.90 / 0.94 | 0.85 / 0.80 / 0.88 | 0.84 / 0.82 / 0.88 |
| rat | 0.94 / 0.93 / 0.96 | 0.77 / 0.77 / 0.83 | 0.86 / 0.86 / 0.90 |
| dog | 0.93 / 0.93 / 0.96 | | |
| chicken | 0.96 / 0.96 / 0.97 | | |
| zebrafish | 0.72 / 0.80 / 0.90 | 0.81 / 0.74 / 0.81 | 0.84 / 0.81 / 0.86 |
| fruit fly | 0.50 / 0.64 / 0.70 | 0.62 / 0.68 / 0.76 | 0.57 / 0.61 / 0.64 |
| honeybee | 0.37 / 0.44 / 0.49 | | |
| *C. elegans* | 0.64 / 0.65 / 0.74 | 0.73 / 0.75 / 0.82 | 0.70 / 0.68 / 0.72 |
| *Arabidopsis* | 0.56 / 0.70 / 0.76 | 0.38 / 0.54 / 0.65 | |
| maize | 0.80 / 0.85 / 0.93 | | |
| budding yeast | 0.50 / 0.63 / 0.81 | 0.59 / 0.71 / 0.89 | |
| fission yeast | 0.30 / 0.61 / 0.78 | | |
| *P. falciparum* | 0.14 / 0.69 / 0.53 | | |

G+C alone matches k-mer promoter probes in mammals and chicken; G+C-rich
promoters explain much of their performance. K-mer and DNABERT-2 probes are weak
in yeasts, fly and plants. Honeybee promoters have 30% G+C against 34% genome-wide;
G+C, 6-mers and DNABERT-2 score below background (AUROC 0.37–0.49). Independent
peak and sequence checks found all chromatin windows met their label definitions.

Predicted and measured openness have Pearson correlations of 0.34 (`kmer`) and
0.42 (`dnabert2`) on reference tables; 0.46 (`generator`), 0.47 (`borzoi`) and
0.53 (`generator-borzoi`) on the region benchmark. Compare within table sets.
Correlations range from 0.1 to 0.8 between species. Scores rank windows, but
absolute values are uncalibrated: held-out-species R² ranges from −1.6 to 0.2.

### Scans of a held-out chromosome

`bridge evaluate-calls` matches intervals sharing half the shorter one's length.
Base rate is the fraction of bases in reference elements, or random base-pair
precision. Cells report calls / precision / recall, counted in elements.

**Compact genomes.** Held-out folds of frozen GENERator probes scanned 6 Mb of
*Arabidopsis* chromosome 4 (8–14 Mb) and fly chromosome arm 2L (5–11 Mb):

| Scan (reference elements; base rate) | `-generator`, `--call-fraction 0.05` |
| --- | --- |
| *Arabidopsis* promoters (1,379; 0.11) | 662 / 0.75 / 0.39 |
| *Arabidopsis* open chromatin (2,414; 0.19) | 636 / 0.78 / 0.20 |
| fly promoters (1,032; 0.08) | 580 / 0.47 / 0.31 |
| fly open chromatin (1,594; 0.07) | 591 / 0.36 / 0.15 |
| fly enhancers (188; 0.016) | 598 / 0.03 / 0.09 |

At call fraction 0.05, *Arabidopsis* 6-mer promoter precision / recall is
0.23 / 0.11; chromatin is 0.37 / 0.08. Base-pair precision is 1.8 and 1.5 times base rate.

**Mouse, bundled probes.** Chromosome 19's quarter (17.6–32.2 Mb) contains
100 promoters covering 0.33%, 668 open regions covering 1.5%, and 179 enhancer
windows covering 0.6%. Mouse is excluded from probe training, not Borzoi's trunk.

| Detector | Thresholds | promoter | open chromatin | enhancer |
| --- | --- | --- | --- | --- |
| `-generator` | stored | 58 / 0.78 / 0.51 | 369 / 0.29 / 0.17 | 226 / 0.08 / 0.09 |
| `-generator` | `--call-fraction 0.01` | 193 / 0.32 / 0.68 | 232 / 0.38 / 0.14 | 278 / 0.09 / 0.13 |
| `-generator-borzoi` | stored | 154 / 0.39 / 0.66 | 446 / 0.65 / 0.47 | 430 / 0.20 / 0.54 |
| `-generator-borzoi` | `--call-fraction 0.01` | 206 / 0.31 / 0.70 | 245 / 0.77 / 0.30 | 220 / 0.25 / 0.35 |
| `-borzoi` | stored | 162 / 0.31 / 0.55 | 620 / 0.49 / 0.48 | 417 / 0.21 / 0.52 |
| `-borzoi` | `--call-fraction 0.01` | 209 / 0.26 / 0.60 | 229 / 0.70 / 0.24 | 179 / 0.27 / 0.28 |

**Whole mouse chromosome 19.** The 61.4 Mb chromosome contains 802 reference
promoters, 3,272 open regions covering 2%, and 878 enhancer windows.

| Detector | Thresholds | promoter | open chromatin | enhancer |
| --- | --- | --- | --- | --- |
| `-kmer` | stored | 893 / 0.40 / 0.53 | 4,844 / 0.14 / 0.22 | 4,523 / 0.04 / 0.23 |
| `-kmer` | `--call-fraction 0.01` | 962 / 0.38 / 0.55 | 1,285 / 0.21 / 0.08 | 1,252 / 0.04 / 0.06 |
| `-generator` | stored | 451 / 0.80 / 0.53 | 2,077 / 0.32 / 0.22 | 1,205 / 0.09 / 0.12 |
| `-generator` | `--call-fraction 0.01` | 855 / 0.51 / 0.64 | 992 / 0.49 / 0.15 | 1,096 / 0.09 / 0.11 |
| `-borzoi` | stored | 831 / 0.56 / 0.69 | 2,889 / 0.53 / 0.49 | 1,915 / 0.21 / 0.52 |
| `-borzoi` | `--call-fraction 0.01` | 1,024 / 0.49 / 0.73 | 1,183 / 0.73 / 0.26 | 897 / 0.30 / 0.34 |

**Rat chromosome 20.** Borzoi never saw rat. This 56.2 Mb chromosome contains
425 reference promoters, 4,707 open regions covering 3.1%, and 746 enhancer
windows. Probes were trained with mouse and rat exchanging roles.

| Probe on | Thresholds | promoter | open chromatin | enhancer |
| --- | --- | --- | --- | --- |
| `kmer` | stored | 1,162 / 0.17 / 0.52 | 5,719 / 0.14 / 0.18 | 13,624 / 0.03 / 0.50 |
| `kmer` | `--call-fraction 0.01` | 971 / 0.19 / 0.47 | 1,139 / 0.16 / 0.04 | 1,173 / 0.02 / 0.03 |
| `borzoi` | stored | 563 / 0.51 / 0.75 | 3,497 / 0.46 / 0.36 | 4,077 / 0.09 / 0.56 |
| `borzoi` | `--call-fraction 0.01` | 1,259 / 0.26 / 0.85 | 1,550 / 0.61 / 0.20 | 1,388 / 0.15 / 0.31 |

On the mouse quarter-chromosome, call fraction 0.01 produces about twice as many
promoter calls as reference promoters. Borzoi probes lead for chromatin and enhancers;
young L1 repeat calls reduce promoter precision. Of 831 whole-chromosome
`promoter-borzoi` calls, 56% match EPDnew, 10% overlap other RefSeq starts or ENCODE
elements, and 24% lie in young L1s. Of 451 `promoter-generator` calls, 80% match,
14% overlap those other annotations, and none lie in L1s. A call that no
annotation confirms is not thereby false.
For soft-masked FASTA, `--max-masked-fraction 0.5` excludes repeat-rich sequence
concentrating false promoter calls from `-kmer`, `-borzoi` and
`-generator-borzoi`; GENERator did not need it ([repeat evidence](design-evidence.md#8-calls-in-a-scanned-genome)).
Calibrate [call fractions on the genome](methodology.md#5-from-scores-to-calls-in-a-genome-never-seen).
Cost per megabase: 1 second, four CPU threads (`kmer`); 4 s, A10G (`borzoi`).

## Limits

- The probe detectors were trained on fewer species than the fine-tuned ones
  and on windows centred on elements. Their accuracy above comes from
  ranking tests on such windows, which is not the task of scoring every tile
  of a genome; on that task probes of the same construction are measured in
  [results.md §4](results.md#4-detectors-on-held-out-species).
- Every detector scores sequence alone, so a locus gets one score for all
  cell types.
- Enhancer detectors predict assay-derived candidates, not tested activity
  ([results.md §6](results.md#6-reporter-tested-sequences)).
- Detectors built on Borzoi have seen human and mouse assays. For distal
  accessible chromatin outside mammals, a probe with Borzoi was not better
  than one on the language model alone
  ([results.md §4](results.md#4-detectors-on-held-out-species)).

## Reproducing

The fine-tuned detectors and combiners are reproduced by the scripts of
[protocol.md §10](protocol.md#10-scripts-and-versions). The probe
detectors are trained on the tables that `build.py` and `regions.py` of
[`scripts/reference/`](../scripts/reference) write.
