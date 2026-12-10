# Glossary

The terms the other documents use, in one place. Each entry says what the
term means here and, where it matters, links to the fuller account.

## Experiments that produce the labels

| Term | Meaning |
| --- | --- |
| CAGE (cap analysis of gene expression) | Sequences the capped 5′ ends of transcripts, which marks where transcription starts. RAMPAGE is a related assay with the same purpose. |
| ATAC-seq, DNase-seq | Two assays that mark accessible chromatin: DNA not wrapped tightly around nucleosomes, where proteins can bind. ATAC-seq inserts sequencing adapters into accessible DNA; DNase-seq cuts it with the enzyme DNase I. |
| ChIP-seq | Sequences the DNA bound by a chosen protein or carrying a chosen histone mark. Several enhancer catalogues are built from it. |
| peak | An interval where an assay's signal stands above the background, as reported by a peak caller such as MACS. |
| STARR-seq, reporter assay | Tests whether a DNA fragment drives expression of a reporter gene, in cultured cells (STARR-seq, thousands of fragments at once) or in embryos (the VISTA collection). This measures enhancer activity; the assays above do not. |
| transcription start site (TSS) | The first transcribed base of a gene. "Start site" and "start" mean this throughout; a start codon is something else. |
| enhancer candidate | A sequence that a catalogue lists as enhancer-like from chromatin data. Most have not been tested for activity. |
| gene models | The positions and exon structure of genes in a genome, either predicted from sequence (by Helixer, AUGUSTUS and others) or taken from an annotation. |

## Units, coordinates and file formats

| Term | Meaning |
| --- | --- |
| bp, kb, Mb | Base pairs; thousand; million. |
| N | An unknown base in a genome sequence. |
| G+C content | The share of G and C among the bases of a sequence. |
| CpG observed/expected | How often C is followed by G, divided by how often that would happen if C and G were placed independently. High near many vertebrate promoters. |
| soft-masked | Lower-case bases in a genome file, which mark repeats. |
| 0-based, half-open | The coordinate convention of BED files: the first base of a chromosome is 0, the start is included and the end is not, so `chr1 100 600` is 500 bp. |
| FASTA | Text format for sequences. |
| BED | Tab-separated table of genomic intervals: chromosome, start, end, then optional columns. |
| bedGraph, bigWig | An interval table with one number per interval, and its compressed binary form. Used for scores along a genome. |
| GFF3, GTF | Tab-separated formats for gene models. |
| MEME format | Text format for sequence motifs as position-probability matrices. |
| JSON | Structured text that programs read; the commands print their results in it. |
| checkpoint | The saved weights of a trained model. |
| SHA-256 | A fingerprint of a file, used to detect that it changed. |

## Models

| Term | Meaning |
| --- | --- |
| encoder | A model that turns a DNA sequence into a vector of numbers. Everything else is built on such vectors. [methodology.md §2](methodology.md#2-the-representation-encoders) |
| DNA language model | An encoder trained on genome sequence alone, to predict bases from their context, with no experimental labels. GENERator, Evo 2 and Nucleotide Transformer are examples. |
| pre-training | That first training on unlabelled genomes. A species "absent from pre-training" has no sequence among them. |
| track model | An encoder trained to predict experimental signal along the genome (assay tracks) from sequence. Borzoi and AlphaGenome are examples; both were trained on human and mouse experiments. |
| frozen | Used as it is, with its weights unchanged. |
| probe | A linear model (logistic regression, or ridge regression for numbers) trained on the vectors of a frozen encoder. [methodology.md §3.1](methodology.md#31-a-probe-on-a-frozen-encoder-bridge-train) |
| fine-tuning | Training the encoder further on labelled examples, so that its vectors change. [methodology.md §3.2](methodology.md#32-fine-tuning-the-encoder-bridge-finetune) |
| adapter (low-rank adapter, LoRA) | A small set of added weights that fine-tuning trains while the original weights stay fixed. Its rank sets its size. |
| layer | One stage of a language model. A vector can be read after any layer, and which one is read matters. |
| pooling | How the per-base vectors of a window become one vector: the mean, or the vector at the last position. |
| detector | A trained model that gives each DNA window a score between 0 and 1 for one kind of element. The bundled detectors are the ones distributed with BRIDGE-LM. [reference-detectors.md](reference-detectors.md) |
| combiner | A model that merges the scores of several detectors with gene models and sequence descriptors into one score per window. It uses gradient-boosted decision trees. [methodology.md §7](methodology.md#7-gene-models-and-the-combiner-bridge-combine) |
| epoch, batch size, learning rate | One pass over the training data; the number of examples per update; the size of each update. |
| seed | The number that fixes the random choices of a training run. Runs with different seeds differ slightly. |
| regularisation (L2, `C`) | A penalty on large weights that keeps a linear model from fitting noise. `C` is the inverse of its strength. |
| log loss | A score for predicted probabilities that punishes confident mistakes; lower is better. |
| cross-validation | Fitting on part of the data and testing on the rest, in rotation, so that every example is tested once by a model that did not see it. Each rotation is a fold. |

## Measuring accuracy

| Term | Meaning |
| --- | --- |
| window, tile | A stretch of DNA that is scored as a unit. Tiles are the non-overlapping 500 bp windows used for testing. |
| block, lattice | A block is a randomly placed 1 Mb stretch of a test genome; the lattice of a species is the set of all tiles of its blocks. Every tile is scored, so positives are as rare as in the genome. [protocol.md §3](protocol.md#3-unit-tiles-on-a-test-lattice) |
| positive, negative | A tile that holds the element by the labelling rule, and one that clearly does not. Tiles in between are left out. [protocol.md §4](protocol.md#4-targets-and-labels) |
| reference start site | A start site measured by experiment and kept by the rule of its source, used as the truth for testing. Not every annotated gene start is one. |
| distal | More than 1 kb from every reference and annotated start site. Enhancer candidates are scored on distal tiles only; accessible chromatin on distal tiles and on all tiles. |
| prevalence | The share of tiles that are positive. |
| precision, recall | Of the tiles called, the share that are positive; of the positive tiles, the share that are called. |
| average precision (AP, also AUPRC) | The mean, over the positive tiles, of the precision at the score of each. It runs from the prevalence (a random score) to 1 (all positives ranked first). Because the random level differs between species, each result is shown beside it. |
| area under the ROC curve (AUROC) | The probability that a randomly chosen positive scores higher than a randomly chosen negative. 0.5 is random and 1 is perfect, whatever the prevalence. |
| F1 | The harmonic mean of precision and recall. |
| rank correlation (Spearman), Pearson correlation | Agreement between predicted and measured numbers, by rank or by value; 0 is none and 1 is perfect. |
| Jaccard index | For called and true intervals: the bases in both divided by the bases in either. |
| interval (95%) | The range that holds the middle 95% of the results when the blocks of a genome are resampled 1,000 times. A difference whose interval excludes zero is called resolved. |
| leave-one-out species | The eight species that are tested by training without them. The design of the tool was chosen on these results. |
| independent test species | Cattle, *Nematostella* and *Candida*: never used in training or in any design choice. |
| absent from pre-training | *Dimorphilus*, *Oikopleura* and *Klebsormidium*: independent test species whose nuclear genome is also missing from the pre-training data of the language model and the training species of the gene predictor. |
| held out | Kept away from training. A model tested on a held-out species saw no label from it. |
| threshold, calibration | The score above which a window is called, and the step that chooses it for a target precision or share of the genome. [methodology.md §5](methodology.md#5-from-scores-to-calls-in-a-genome-never-seen) |
