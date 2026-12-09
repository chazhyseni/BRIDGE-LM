# Reference detectors

The reference detectors are for genomes that have no functional annotation of
their own. They were trained on public annotations of up to 15 species and ship
with the package: `bridge detectors` lists them, `bridge scan --model NAME` runs
one.

This document answers, in order: which detector to use for which genome; what
exactly each detector predicts; what data it was trained on; how accurate it is
on species it never saw; and where it fails. Every number was measured with the
commands of this package; nothing is extrapolated.

## Which detector for which genome

| Your genome | Promoters | Open chromatin | Basis |
| --- | --- | --- | --- |
| mammal | `promoter-generator-ft` | `open_chromatin-generator-borzoi`; whole genomes cheaply: `open_chromatin-borzoi` | measured: the Borzoi trunk was trained on human and mouse chromatin tracks, and no detector without it comes close in human, mouse or rat |
| bird, reptile, amphibian | `promoter-generator-ft` | `open_chromatin-generator-ft` or `-generator-borzoi` | promoters measured in chicken; **no chromatin data for these clades**, so neither choice is tested |
| fish | `promoter-generator-ft` | `open_chromatin-generator-ft` | measured in zebrafish, where the track model no longer helps |
| grass, other flowering plant | `promoter-generator-ft` | `open_chromatin-generator-ft` | measured; four grasses and *Arabidopsis* are among its training species |
| insect, nematode, fungus | `promoter-generator-ft` | `open_chromatin-generator-ft`, as a ranking | measured in one or two species per clade; expect an enrichment, not an annotation |
| anything, without a GPU | `promoter-kmer` | `open_chromatin-kmer` | a ranking by composition; near chance outside vertebrates |
| a clade with no relative among the training species (e.g. apicomplexans) | none is reliable | none is reliable | *Plasmodium* promoters: 0.08 at best, where chance is 0.01 |

This condenses the leave-one-species-out results [below](#per-held-out-species).
For promoters the fine-tuned detector was the most accurate in 14 of the 15
held-out species (the exception is human: 0.65 against 0.71 for
`promoter-generator-borzoi`). For open chromatin it was the most accurate in
every species outside mammals, and in the three mammals
`open_chromatin-generator-borzoi` was (0.42–0.58 against 0.24–0.34).

Then, for any genome that is not one of the training species:

1. **Calibrate on the genome**: `--call-fraction Q`, with `Q` near the fraction
   of the genome the feature covers — about 0.01 for promoters in a mammal-sized
   genome, 0.05–0.1 in a compact genome such as *Drosophila* or *Arabidopsis*
   ([why](methodology.md#5-from-scores-to-calls-in-a-genome-never-seen)).
2. **With `-kmer`, `-borzoi` and `-generator-borzoi` detectors, leave out
   sequence that is mostly repeat** if the FASTA is soft-masked
   (`--max-masked-fraction 0.5`): in mouse their false promoter calls were
   concentrated there. The GENERator detectors did not need it.
3. **Candidate enhancers** are open-chromatin calls away from promoter calls
   ([usage.md](usage.md#candidate-enhancers)); the `enhancer-*` detectors do not
   separate enhancers from other open chromatin.
4. **If a few dozen elements are known** in the species, adapt the detector to
   them (`bridge train --start-from`); **if a relative has labelled elements**,
   train with them.

## What is predicted

All detectors score 500 bp windows (the dense `-borzoi` detectors: the mean of
16 bins, 512 bp). The definitions are operational: they say which windows of the
training species counted as examples.

| Feature | A window is a positive example when ... |
| --- | --- |
| `promoter` | it is centred on a transcription start site of EPDnew (experimentally supported, mostly by CAGE) |
| `open_chromatin` | at least half of its central 200 bp is covered by an accessibility peak (ATAC-seq; DNase-seq for some plant samples) in at least two samples of the species' panel (zebrafish: one of five replicate-reproducible developmental stages) |
| `enhancer` | it is centred on an accessible region, lies beyond 2 kb (fly and worm: 1 kb) of every annotated transcription start site, and overlaps H3K27ac peaks of at least two experiments (zebrafish: an "active enhancer" chromatin state at one stage or more) |
| `openness` (quantitative) | — the target is the fraction of the panel's samples in which the window is open, from 0 to 1 |
| `regulatory` (overlapping labels) | one label per feature for every window: `promoter` when the window centre is within 100 bp of an EPDnew start site, `open_chromatin` and `enhancer` as above, except that a promoter window is never also an enhancer. A label is left undecided where the evidence is partial or the species has no data for it |

"Enhancer" here means *distal accessible sequence carrying an active histone
mark in some profiled sample*. It is a candidate set; none of it was tested in a
reporter assay, and the detectors cannot tell it from other open chromatin
([design-evidence.md
§9](design-evidence.md#9-enhancer-scores-and-open-chromatin)).

Two kinds of windows without the feature were drawn, both real sequence of the
same genome:

- **Genomic background**: windows drawn uniformly from the genome, leaving out
  those within 500 bp of an EPDnew start site (`promoter`), within 100 bp of an
  accessibility or H3K27ac peak of any sample (`open_chromatin`), or within 100
  bp of H3K27ac-marked sequence (`enhancer`). This is what a scan mostly sees,
  and what the shipped detectors were trained and evaluated against.
- **G+C-matched background**: for every positive window, one window of the same
  G+C content (5%-wide bins) free of any mark. G+C content alone then barely
  separates the classes; this harder comparison was used to compare encoders
  ([encoders.md](encoders.md#measured-comparison)).

## Data

| Feature | Species (assembly) | Source |
| --- | --- | --- |
| promoter | human (hg38), macaque (rheMac8), mouse (mm10), rat (rn6), dog (canFam3), chicken (galGal5), zebrafish (danRer7), fruit fly (dm6), honeybee (Amel_4.5), *C. elegans* (ce6), *Arabidopsis* (TAIR10), maize (B73 RefGen_v3), budding yeast (sacCer3), fission yeast (ASM294v2), *Plasmodium falciparum* (ASM276v2) | [EPDnew](https://epd.expasy.org) promoter collections |
| open chromatin, openness | human, mouse, rat, fruit fly, *C. elegans* (ce11), budding yeast | [ChIP-Atlas](https://chip-atlas.org) ATAC-seq peaks (MACS2, q < 1e-5) of 24 experiments per species |
| | zebrafish (danRer11) | [DANIO-CODE](https://danio-code.irb.hr) reproducible ATAC-seq regions of five developmental stages |
| | *Arabidopsis* | [PlantDeepSEA](https://xielab.hzau.edu.cn/PlantDeepSEA/) peaks of 14 ATAC-seq and 5 DNase-seq samples |
| open chromatin (fine-tuned detector only) | maize (B73 RefGen_v4), sorghum (NCBIv3), *Setaria italica* (v2.0), *Brachypodium distachyon* (v3.0) | PlantDeepSEA peaks of 9 to 19 samples per species; genomes from Ensembl Plants |
| enhancer | human, mouse, rat, fruit fly, *C. elegans* | ChIP-Atlas H3K27ac peaks of 16 experiments per species, with the accessibility panels above and RefSeq transcript starts (UCSC `refGene`) |
| | zebrafish | DANIO-CODE chromatin states, RefSeq transcript starts |
| regulatory | the eight species with chromatin data above, without the four grasses | as above |

For human and mouse, windows overlapping an ENCODE candidate cis-regulatory
element (registry V3) are also kept out of the backgrounds of the chromatin
features (not of `promoter`).

The ChIP-Atlas experiments were chosen by rule, not by hand: at least 60% mapped
reads and a genome-specific minimum number of peaks, cycling through cell-type
classes so that no tissue dominates
([`scripts/reference/panels.json`](../scripts/reference/panels.json)).

**Why the grasses.** Without a relative in training, open chromatin of a
held-out grass was found with an average precision of 0.03–0.08; with three
other grasses, 0.21–0.46 ([design-evidence.md
§5](design-evidence.md#5-training-species-related-to-the-target)). The
PlantDeepSEA article names *Brachypodium* Bd21-3 v1.1 as its assembly; Bd21 v3.0
was used instead, on two grounds: its chromosome lengths equal those in the
archive's manifest, and a detector trained on the other grasses separates the
resulting windows from background with an AUROC of 0.95, which coordinates laid
on the wrong sequence would not allow.

Three sets of tables apply these definitions, and it matters which number comes
from which:

| Tables | Hold, per species and feature | Used for |
| --- | --- | --- |
| **reference tables** (`build.py`) | up to 2,000 positive windows, as many G+C-matched and three times as many genomic background windows | training the shipped `-kmer`, `-dnabert2` and `-generator-ft` detectors; the [G+C comparison](#how-much-of-this-is-base-composition) |
| **region benchmark** (`regions.py`) | random 114,688 bp regions with up to 500 positive and 1,500 genomic background windows | training the shipped `-generator`, `-borzoi` and `-generator-borzoi` detectors (a dense encoder needs the sequence around a window); **test set of the [per-species tables](#per-held-out-species)** |
| **grass tables** (`grasses.py`) | as the benchmark, open chromatin of the four grasses | training `open_chromatin-generator-ft`; test set of the grass rows |

```bash
python scripts/reference/build.py   --cache CACHE --out TABLES     # reference tables (downloads 22 GB of genomes)
python scripts/reference/regions.py --cache CACHE --out BENCH      # region benchmark
python scripts/reference/grasses.py --cache CACHE --out GRASSES    # the four grasses
```

Sampling is seeded; two builds from the same downloads gave identical tables.

**Licences.** EPDnew, ChIP-Atlas and DANIO-CODE publish their data under CC BY
4.0. PlantDeepSEA permits any use of its training data with citation. ENCODE
data are free of restrictions. The detectors are distributed under this
repository's MIT licence; cite the data sources when you publish results
obtained with them.

## The shipped detectors

| Detectors | Encoder | How it was made | Needs |
| --- | --- | --- | --- |
| `promoter-`, `open_chromatin-`, `enhancer-generator-ft` | GENERator-v2 1.2B, first 13 layers, last token, **fine-tuned** | `bridge finetune` on the reference tables (open chromatin: with the grasses); a 5 MB adapter each | GPU; MIT weights |
| `*-generator-borzoi` | GENERator-v2 1.2B joined with the Borzoi trunk, frozen | probe on the region benchmark | GPU; MIT and CC BY 4.0 weights |
| `*-borzoi` | Borzoi trunk, frozen, dense | probe on the region benchmark, bins pooled over 500 bp | GPU; 4 s per megabase |
| `*-generator` | GENERator-v2 1.2B, final layer, mean, frozen | probe on the region benchmark | GPU. Superseded by `-generator-ft`; kept so that earlier results can be reproduced |
| `*-dnabert2` | DNABERT-2, frozen | probe on the reference tables | less accurate than the above; kept for comparison |
| `*-kmer` | 6-mer frequencies | probe on the reference tables | CPU only |

`*` stands for `promoter`, `open_chromatin`, `enhancer` and `openness`
(`regulatory`: `kmer` and `dnabert2` only).

**The shipped detector files use one fixed split.** Each was trained on every
species of its table except two: **rat**, which chooses thresholds (and, for
probes, regularisation), and **mouse**, which is never used; the mouse metrics
are stored in the detector and shown by `bridge info`. Call thresholds are set
for sequence in which 1% of windows carry the feature. Mouse is not an unseen
species for the detectors that contain the Borzoi trunk, which was trained on
human and mouse tracks. The per-species tables [below](#per-held-out-species)
come from separate training runs, one per held-out species: they test the
procedure, not these files.

What the fine-tuned detectors store about themselves — mouse windows of the
reference tables (about 2,000 positive, 6,000 genomic background), at a
prevalence of 1%:

| Detector | AUROC | average precision | precision of the top 1% (range) | at the stored threshold: precision / recall |
| --- | --- | --- | --- | --- |
| `promoter-generator-ft` | 0.97 | 0.81 | 0.75 (0.66–0.84) | 0.90 / 0.69 |
| `open_chromatin-generator-ft` | 0.96 | 0.48 | 0.47 (0.39–0.57) | 0.55 / 0.42 |
| `enhancer-generator-ft` | 0.95 | 0.30 | 0.34 (0.28–0.42) | 0.39 / 0.31 |

## Accuracy on species the detector has not seen

### How it was measured

Every species is held out once, and the detector is scored on the held-out
species' windows of the region benchmark (for the grasses: of the grass tables).
It is trained on the other species, one of which only chooses thresholds (and,
for probes, regularisation):

- fine-tuned detectors: one `bridge finetune --test-species S` run per species;
  the threshold species is rat, or mouse when rat is held out;
- probes on frozen encoders: `bridge crossval --by species`, which takes the
  threshold species in rotation. The test windows are the same; the training
  sets differ by that one species.

- **Precision of the top 1%**: the held-out windows are weighted so that 1% of
  them carry the feature, and the top-scoring 1% are called. This is the
  operating point `bridge scan --call-fraction 0.01` aims at, and uses no
  threshold from another species. At this prevalence, chance is 0.01.
- **AUROC** is given for comparison with the literature; it is insensitive to
  the false positives that decide a scan ([methodology.md
  §8](methodology.md#8-evaluation-what-each-number-means)).

Two cautions. Each species has 1,500 background windows, so the top 1% contains
only a handful of them and a single figure is uncertain by ±0.1 or more; compare
clades, not neighbouring cells. And a prevalence of 1% is right for a mammal and
too low for a compact genome, where the same detector is more precise than these
columns say (see the scans below).

### Per held-out species

Precision of the top 1% for four detectors (the best in bold), and for the
fine-tuned detector also the average precision at 1% (AP) and the AUROC. An
empty cell means the combination was not evaluated (Borzoi embeddings were not
computed for the grass tables).

What differs between the columns. All four are scored on the same test windows.
`-kmer`, `-generator` and `-generator-borzoi` are probes on frozen encoders
(`bridge crossval`); `-generator-ft` is fine-tuned. For open chromatin the
training species differ as well: the probes were trained on the eight original
species, the fine-tuned detector on those and the grasses, so that pair of
columns does not isolate fine-tuning. In the grass rows the probes were trained
with the grasses, on the split of the fine-tuning run. Human and mouse are not
unseen species for `-generator-borzoi`.

**Promoter**:

| Held-out species | `-kmer` | `-generator` | `-generator-borzoi` | `-generator-ft` | ft: AP | ft: AUROC |
| --- | --- | --- | --- | --- | --- | --- |
| human | 0.47 | 0.60 | **0.71** | 0.65 | 0.75 | 0.97 |
| macaque | 0.59 | 0.72 | 0.71 | **0.78** | 0.85 | 1.00 |
| mouse | 0.49 | 0.60 | 0.66 | **0.71** | 0.79 | 0.96 |
| rat | 0.53 | 0.66 | 0.72 | **0.73** | 0.87 | 0.99 |
| dog | 0.48 | 0.67 | 0.66 | **0.71** | 0.83 | 0.99 |
| chicken | 0.47 | 0.66 | 0.71 | **0.79** | 0.82 | 0.99 |
| zebrafish | 0.04 | 0.46 | 0.59 | **0.72** | 0.83 | 0.99 |
| fruit fly | 0.05 | 0.16 | 0.24 | **0.46** | 0.47 | 0.93 |
| honeybee | 0.01 | 0.10 | 0.11 | **0.23** | 0.19 | 0.86 |
| *C. elegans* | 0.01 | 0.17 | 0.23 | **0.27** | 0.25 | 0.90 |
| *Arabidopsis* | 0.04 | 0.36 | 0.40 | **0.54** | 0.60 | 0.96 |
| maize | 0.05 | 0.19 | 0.33 | **0.55** | 0.65 | 0.99 |
| budding yeast | 0.02 | 0.23 | 0.24 | **0.36** | 0.45 | 0.97 |
| fission yeast | 0.02 | 0.17 | 0.17 | **0.39** | 0.36 | 0.96 |
| *P. falciparum* | 0.02 | 0.01 | 0.01 | **0.08** | 0.04 | 0.77 |

**Open chromatin**:

| Held-out species | `-kmer` | `-generator` | `-generator-borzoi` | `-generator-ft` | ft: AP | ft: AUROC |
| --- | --- | --- | --- | --- | --- | --- |
| human | 0.08 | 0.18 | **0.58** | 0.24 | 0.25 | 0.89 |
| mouse | 0.06 | 0.22 | **0.43** | 0.34 | 0.33 | 0.91 |
| rat | 0.09 | 0.20 | **0.42** | 0.27 | 0.24 | 0.88 |
| zebrafish | 0.01 | 0.10 | 0.15 | **0.28** | 0.22 | 0.91 |
| fruit fly | 0.04 | 0.08 | 0.08 | **0.18** | 0.16 | 0.83 |
| *C. elegans* | 0.06 | 0.20 | 0.21 | **0.29** | 0.33 | 0.92 |
| *Arabidopsis* | 0.01 | 0.11 | 0.09 | **0.12** | 0.11 | 0.85 |
| maize | 0.12 | 0.36 |  | **0.47** | 0.55 | 0.97 |
| sorghum | 0.23 | 0.46 |  | **0.48** | 0.53 | 0.95 |
| *Setaria* | 0.16 | 0.33 |  | **0.42** | 0.46 | 0.97 |
| *Brachypodium* | 0.11 | 0.29 |  | **0.39** | 0.39 | 0.95 |
| budding yeast | 0.07 | 0.17 | 0.23 | **0.33** | 0.28 | 0.91 |

**Enhancer**:

| Held-out species | `-kmer` | `-generator` | `-generator-borzoi` | `-generator-ft` | ft: AP | ft: AUROC |
| --- | --- | --- | --- | --- | --- | --- |
| human | 0.06 | 0.10 | **0.27** | 0.17 | 0.20 | 0.86 |
| mouse | 0.00 | 0.12 | **0.46** | 0.31 | 0.28 | 0.93 |
| rat | 0.12 | 0.22 | **0.39** | 0.23 | 0.19 | 0.89 |
| zebrafish | 0.02 | 0.09 | 0.10 | **0.17** | 0.17 | 0.91 |
| fruit fly | 0.02 | 0.06 | 0.06 | **0.09** | 0.05 | 0.75 |
| *C. elegans* | 0.12 | 0.18 | 0.17 | **0.22** | 0.24 | 0.86 |

What the tables show:

- **Promoters.** Fine-tuning is the best choice in 14 of 15 species and changes
  most where the frozen detectors were weakest: zebrafish 0.59 → 0.72, fly 0.24
  → 0.46, maize 0.33 → 0.55, fission yeast 0.17 → 0.39. Mean over the 15
  species: 0.22 (`-kmer`), 0.38 (`-generator`), 0.43 (`-generator-borzoi`), 0.53
  (`-generator-ft`).
- **Open chromatin.** In mammals the detector with the Borzoi trunk is far ahead
  (0.42–0.58 against 0.24–0.34): its trunk was trained on such data. Everywhere
  else the fine-tuned detector is ahead, and it is useful mainly where relatives
  are in training — the grasses, 0.39–0.48. *Arabidopsis*, with four grasses but
  no other dicot in training, stays at 0.12.
- **Enhancers** show the same pattern at a lower level: the Borzoi-trunk
  detector ahead in mammals (0.27–0.46 against 0.17–0.31), the fine-tuned one
  ahead elsewhere (0.09–0.22).
- ***Plasmodium* promoters fail** with every detector (AUROC 0.77 at best): no
  training species is near it, and its genome is about 80% A+T (Gardner et al.,
  *Nature* 2002).

### How much of this is base composition

Each window was scored by its G+C fraction alone, with no training, and compared
with the leave-one-species-out AUROC of the `kmer` and `dnabert2` detectors
against the same genomic background (reference tables):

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

In mammals and chicken, G+C content alone matches the k-mer promoter detector:
the high vertebrate promoter numbers of weak encoders are largely those genomes'
G+C-rich promoters. Where G+C says little (yeasts, fly, plants), the k-mer and
DNABERT-2 detectors are weak, and these are the species in which fine-tuning
gained most. Honeybee promoters are *poorer* in G+C than the genome (30% against
34%) and score below background by G+C, by 6-mers and with DNABERT-2 (AUROC
0.37–0.49).

A separate pass re-read the raw peak files with code independent of the table
builder and tested every window of the chromatin tables against the definitions:
no positive failed its definition, no background window had a peak where none is
allowed, and every sequence matched the genome at its coordinates. The labels
follow the definitions; whether the definitions capture the biology is a
separate question.

**Quantitative openness** (leave-one-species-out). Predicted and measured
openness correlate with a Pearson coefficient of 0.34 (`kmer`) and 0.42
(`dnabert2`) on the reference tables, and of 0.46 (`generator`), 0.47 (`borzoi`)
and 0.53 (`generator-borzoi`) on the region benchmark; compare within one set of
tables, not across the two. Between species the coefficient ranges from 0.1 to
0.8. Predicted openness orders windows; its absolute value is not calibrated
across species (R² on a held-out species from −1.6 to 0.2).

### Scanning a chromosome of a held-out species

Window metrics describe a classifier; these describe a scan. Calls were compared
with the reference elements of the scanned region (`bridge evaluate-calls`; a
call and a reference element match when they share half of the shorter one).
**Base rate** is the fraction of the region's bases inside reference elements,
which is the base-pair precision that random calling would achieve; a precision
should be read against it.

**Compact genomes, species held out of training.** 6 Mb of *Arabidopsis*
chromosome 4 (8–14 Mb) and 6 Mb of fly chromosome arm 2L (5–11 Mb), scanned with
the folds of the leave-one-species-out run that never saw the scanned species.
"Frozen" is the first-release design under the same condition: a probe on the
frozen GENERator, final layer. Calls / precision / recall:

| Scan (reference elements; base rate) | frozen, `--call-fraction 0.05` | fine-tuned, `0.05` | fine-tuned, `0.10` |
| --- | --- | --- | --- |
| *Arabidopsis* promoters (1,379; 0.11) | 662 / 0.75 / 0.39 | 698 / 0.84 / 0.46 | 1,432 / 0.71 / 0.79 |
| *Arabidopsis* open chromatin (2,414; 0.19) | 636 / 0.78 / 0.20 | 677 / 0.80 / 0.22 | 1,241 / 0.71 / 0.37 |
| fly promoters (1,032; 0.08) | 580 / 0.47 / 0.31 | 651 / 0.66 / 0.51 | 1,240 / 0.49 / 0.73 |
| fly open chromatin (1,594; 0.07) | 591 / 0.36 / 0.15 | 580 / 0.57 / 0.22 | 1,253 / 0.43 / 0.37 |
| fly enhancers (188; 0.016) | 598 / 0.03 / 0.09 | 612 / 0.05 / 0.18 | 1,285 / 0.05 / 0.36 |

- Promoters of a plant and an insect are found by a detector that never saw
  either: at a call fraction of 0.10, 71% and 49% of the calls are reference
  promoters and 79% and 73% of the reference promoters are called.
- Open-chromatin calls are mostly right at a call fraction of 0.05 (0.80, 0.57)
  but recover only a fifth of the reference; in base pairs they are 3.5 and 5.7
  times as precise as random calling.
- Enhancer calls in fly are 5% right, in base pairs 3.2 times the base rate: not
  usable.
- The 6-mer detectors, on the *Arabidopsis* region at a call fraction of 0.05:
  precision 0.23 for promoters and 0.37 for open chromatin at recalls of 0.11
  and 0.08 — in base pairs 1.8 and 1.5 times the base rate, where the fine-tuned
  detectors reach 7.2 and 3.5 times.
- With the thresholds stored in the detector instead, the fine-tuned fly
  promoter detector made 46 calls (precision 0.93, recall 0.06) and the
  open-chromatin detector called 21% of the region (precision 0.36): too strict
  in one case, too loose in the other. This is why the thresholds should come
  from the scanned genome.

**Mouse, with the shipped detectors.** A quarter of chromosome 19 (17.6–32.2 Mb:
100 reference promoters covering 0.33% of it, 668 open regions covering 1.5%,
179 enhancer windows covering 0.6%). No shipped detector was trained on mouse
windows; the Borzoi trunk was trained on mouse tracks. Each cell gives calls /
precision / recall, counted in elements:

| Detector | Thresholds | promoter | open chromatin | enhancer |
| --- | --- | --- | --- | --- |
| `-generator` | stored | 58 / 0.78 / 0.51 | 369 / 0.29 / 0.17 | 226 / 0.08 / 0.09 |
| `-generator` | `--call-fraction 0.01` | 193 / 0.32 / 0.68 | 232 / 0.38 / 0.14 | 278 / 0.09 / 0.13 |
| `-generator-ft` | stored | 64 / 0.77 / 0.55 | 339 / 0.49 / 0.26 | 278 / 0.14 / 0.22 |
| `-generator-ft` | `--call-fraction 0.01` | 187 / 0.34 / 0.72 | 269 / 0.54 / 0.22 | 253 / 0.15 / 0.22 |
| `-generator-borzoi` | stored | 154 / 0.39 / 0.66 | 446 / 0.65 / 0.47 | 430 / 0.20 / 0.54 |
| `-generator-borzoi` | `--call-fraction 0.01` | 206 / 0.31 / 0.70 | 245 / 0.77 / 0.30 | 220 / 0.25 / 0.35 |
| `-borzoi` | stored | 162 / 0.31 / 0.55 | 620 / 0.49 / 0.48 | 417 / 0.21 / 0.52 |
| `-borzoi` | `--call-fraction 0.01` | 209 / 0.26 / 0.60 | 229 / 0.70 / 0.24 | 179 / 0.27 / 0.28 |

In this region a call fraction of 0.01 yields about twice as many promoter calls
as there are reference promoters, and precision is correspondingly low; the
stored threshold of `promoter-generator-ft`, tuned on rat, suits mouse (0.77 at
a recall of 0.55). For promoters the Borzoi-based detectors are less precise
than the GENERator ones because of their calls in young L1 elements (below); for
open chromatin and enhancers they are well ahead, as in the window tables.

**Whole chromosomes, with the frozen detectors.** Mouse chromosome 19 (61.4 Mb;
802 reference promoters, 3,272 open regions covering 2% of it, 878 enhancer
windows), same layout:

| Detector | Thresholds | promoter | open chromatin | enhancer |
| --- | --- | --- | --- | --- |
| `-kmer` | stored | 893 / 0.40 / 0.53 | 4,844 / 0.14 / 0.22 | 4,523 / 0.04 / 0.23 |
| `-kmer` | `--call-fraction 0.01` | 962 / 0.38 / 0.55 | 1,285 / 0.21 / 0.08 | 1,252 / 0.04 / 0.06 |
| `-dnabert2` | stored | 541 / 0.70 / 0.56 | 2,976 / 0.25 / 0.24 | 3,110 / 0.06 / 0.20 |
| `-dnabert2` | `--call-fraction 0.01` | 824 / 0.52 / 0.64 | 1,076 / 0.40 / 0.13 | 1,089 / 0.05 / 0.07 |
| `-generator` | stored | 451 / 0.80 / 0.53 | 2,077 / 0.32 / 0.22 | 1,205 / 0.09 / 0.12 |
| `-generator` | `--call-fraction 0.01` | 855 / 0.51 / 0.64 | 992 / 0.49 / 0.15 | 1,096 / 0.09 / 0.11 |
| `-borzoi` | stored | 831 / 0.56 / 0.69 | 2,889 / 0.53 / 0.49 | 1,915 / 0.21 / 0.52 |
| `-borzoi` | `--call-fraction 0.01` | 1,024 / 0.49 / 0.73 | 1,183 / 0.73 / 0.26 | 897 / 0.30 / 0.34 |

Rat chromosome 20 (56.2 Mb; Borzoi never saw rat; 425 reference promoters, 4,707
open regions covering 3.1%, 746 enhancer windows), with probes trained with
mouse and rat exchanging roles:

| Probe on | Thresholds | promoter | open chromatin | enhancer |
| --- | --- | --- | --- | --- |
| `kmer` | stored | 1,162 / 0.17 / 0.52 | 5,719 / 0.14 / 0.18 | 13,624 / 0.03 / 0.50 |
| `kmer` | `--call-fraction 0.01` | 971 / 0.19 / 0.47 | 1,139 / 0.16 / 0.04 | 1,173 / 0.02 / 0.03 |
| `dnabert2` | stored | 588 / 0.39 / 0.62 | 8,091 / 0.18 / 0.35 | 4,015 / 0.04 / 0.21 |
| `dnabert2` | `--call-fraction 0.01` | 770 / 0.32 / 0.66 | 1,105 / 0.32 / 0.08 | 918 / 0.05 / 0.06 |
| `borzoi` | stored | 563 / 0.51 / 0.75 | 3,497 / 0.46 / 0.36 | 4,077 / 0.09 / 0.56 |
| `borzoi` | `--call-fraction 0.01` | 1,259 / 0.26 / 0.85 | 1,550 / 0.61 / 0.20 | 1,388 / 0.15 / 0.31 |

**What the unconfirmed calls are.** A call that matches no reference element is
not always wrong. Of the 831 calls of `promoter-borzoi` on mouse chromosome 19,
56% matched the reference, 10% lay at RefSeq start sites or ENCODE elements that
EPDnew does not list, and 24% lay in young L1 elements. Of the 451 calls of
`promoter-generator`, 80% matched, 14% lay at such other annotations and none
was in an L1. The breakdown, and what leaving out repeats does, is in
[design-evidence.md §8](design-evidence.md#8-calls-in-a-scanned-genome).

**Cost.** One megabase takes 1 second on four CPU threads (`kmer`), 4 s on an
A10G (`borzoi`), and with the 13 layers that `-generator-ft` reads about 2
minutes on an A10G (measured with frozen probes; a merged adapter adds no work)
or 65 s on an L40S; the 26-layer `-generator` detectors take twice as long. At
that rate a 100 Mb genome is two hours of L40S per detector, and a mammalian
genome is out of reach of a language-model window scan: restrict it with
`--regions` or `--screen`, or use `-borzoi`.

## Limits

- Sequence-only detectors give one answer per locus. They cannot say in which
  tissue or condition a region is open or active.
- The labels summarise a limited panel of samples under the rules of [What is
  predicted](#what-is-predicted); they do not cover every tissue or condition.
  For zebrafish and the plants they come from a different pipeline than for the
  others.
- Twelve species have chromatin data and six have enhancer data. A clade without
  a representative in the tables has not been tested, and the one such case
  measured (*Plasmodium* promoters) failed.
- Open chromatin outside mammals and grasses is enriched, not delimited: in fly
  and *Arabidopsis* the calls recovered a fifth of the reference at a call
  fraction of 0.05, and in fly four in ten were wrong. The track (`--bedgraph`)
  is better used as a ranking to combine with other evidence.
- GENERator and DNABERT-2 were pre-trained, without labels, on genomes that
  include most species held out here. Borzoi was trained on human and mouse
  functional tracks. The k-mer detectors have no such exposure.
- The fine-tuned detectors were trained once, with fixed settings; their
  variation between training runs was not measured.

## Reproducing the numbers

Below, `ref.FEATURE.tsv` is the rows of `TABLES/FEATURE.tsv` whose label is not
`background`, followed by `TABLES/FEATURE.genomic.tsv` (the genomic background);
`bench.FEATURE.tsv` is the same from `BENCH`. For the fine-tuned open-chromatin
detector and its folds, the same rows of `GRASSES/open_chromatin*.tsv` are
appended.

```bash
# a shipped fine-tuned detector (reference tables)
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data ref.promoter.tsv --val-species rat --test-species mouse --prevalence 0.01 --out promoter-generator-ft

# one fold of its leave-one-species-out evaluation (region benchmark)
bridge finetune --encoder generator-v2-1.2b --encoder-option layer=13 --encoder-option pooling=last \
    --data bench.promoter.tsv --val-species rat --test-species zebrafish --prevalence 0.01 \
    --no-baseline --bootstrap 0 --out folds/promoter.zebrafish

# the probe columns of the per-species tables (region benchmark)
bridge crossval --encoder kmer --data bench.promoter.tsv --by species --prevalence 0.01
bridge crossval --encoder generator-v2-1.2b --data bench.promoter.tsv --by species --prevalence 0.01

# shipped probes: reference tables (kmer, dnabert2) and region benchmark (generator, borzoi, generator-borzoi)
bridge train --encoder kmer --data ref.promoter.tsv --val-species rat --test-species mouse \
    --prevalence 0.01 --out promoter-kmer
python scripts/reference/dense.py --encoder borzoi --bench BENCH --out DETECTORS
python scripts/reference/dense.py --encoder generator-v2-1.2b+borzoi --bench BENCH --out DETECTORS
```

`openness` needs `--targets openness` and takes no `--prevalence`; for
`regulatory` both tables are used whole. The `-generator-borzoi` column of the
per-species tables went through the same cross-validation routine on the region
embeddings that `dense.py` caches (the benchmark spans 17 genomes; `bridge
crossval` takes one `--genome`). The experiments of [design-evidence.md](design-evidence.md)
other than these ran on embeddings cached outside the repository and are
described there, not scripted here.
