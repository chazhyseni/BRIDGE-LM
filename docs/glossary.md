# Glossary

What do the terms mean? Each grouped table gives a short definition; the alphabetical index links terms to their group.

- **Symbols–C:** [0-based, half-open](#0-based-half-open), [5′ UTR](#5-utr), [Accessible chromatin](#accessible-chromatin), [Adaptation](#adaptation), [Adapter](#adapter), [Annotated start](#annotated-start), [Annotation](#annotation), [AP at 1% positives](#ap-at-1-positives), [Area under the ROC curve (AUROC)](#area-under-the-roc-curve-auroc), [ATAC-seq](#atac-seq), [Average precision (AP)](#average-precision-ap), [Batch size](#batch-size), [BED](#bed), [bedGraph](#bedgraph), [bigWig](#bigwig), [Bin](#bin), [Block](#block), [bp](#bp), [BPE](#bpe), [Bundled combiners](#bundled-combiners), [Bundled detectors](#bundled-detectors), [CAGE](#cage), [Calibration](#calibration), [Call](#call), [Call fraction](#call-fraction), [Called fraction](#called-fraction), [Canonical k-mer](#canonical-k-mer), [Checkpoint](#checkpoint), [ChIP-seq](#chip-seq), [Chunk](#chunk), [Combined encoder](#combined-encoder), [Combiner](#combiner), [Core](#core), [CpG observed/expected](#cpg-observedexpected), [Cross-validation](#cross-validation), [Cross-validation species](#cross-validation-species).
- **D–F:** [Dense encoder](#dense-encoder), [Detector](#detector), [Distal](#distal), [DNA language model](#dna-language-model), [DNase-seq](#dnase-seq), [Embedding](#embedding), [Encoder](#encoder), [Enhancer candidate](#enhancer-candidate), [Epoch](#epoch), [F1](#f1), [FASTA](#fasta), [Fine-tuned detector](#fine-tuned-detector), [Fine-tuning](#fine-tuning), [Flank](#flank), [Frozen](#frozen).
- **G–L:** [G+C content](#gc-content), [G+C-matched background](#gc-matched-background), [Gene models](#gene-models), [Genomic background](#genomic-background), [GFF3](#gff3), [GTF](#gtf), [Head](#head), [Held out](#held-out), [Independent test species](#independent-test-species), [Interval (95%)](#interval-95), [Jaccard index](#jaccard-index), [JSON](#json), [kb](#kb), [Lattice](#lattice), [Lattice probe](#lattice-probe), [Layer](#layer), [Learning rate](#learning-rate), [Log loss](#log-loss).
- **M–P:** [Mb](#mb), [MCC](#mcc), [MEME format](#meme-format), [Multilabel](#multilabel), [N](#n), [Negative](#negative), [Openness](#openness), [Peak](#peak), [Pearson correlation](#pearson-correlation), [Pooling](#pooling), [Positive](#positive), [Pre-training](#pre-training), [Precision](#precision), [Prevalence](#prevalence), [Probe](#probe), [Promoter](#promoter).
- **R–S:** [RAMPAGE](#rampage), [Random level](#random-level), [Rank correlation (Spearman)](#rank-correlation-spearman), [Read-out](#read-out), [Recall](#recall), [Reference start site](#reference-start-site), [Regression](#regression), [Regularisation](#regularisation), [Reporter assay](#reporter-assay), [Resolved](#resolved), [Reverse-complement averaging](#reverse-complement-averaging), [R²](#r²), [Seed](#seed), [SHA-256](#sha-256), [Soft-masked](#soft-masked), [Species absent from pre-training](#species-absent-from-pre-training), [STARR-seq](#starr-seq), [Start cluster](#start-cluster), [Stride](#stride).
- **T–W:** [Test split](#test-split), [Threshold](#threshold), [Tile](#tile), [Token](#token), [Top-1% precision](#top-1-precision), [Track model](#track-model), [Training split](#training-split), [Transcription start site (TSS)](#transcription-start-site-tss), [Trees (gradient-boosted trees)](#trees-gradient-boosted-trees), [Trunk](#trunk), [Validation split](#validation-split), [VISTA](#vista), [Window](#window), [Window encoder](#window-encoder).

## Workflow objects

Which objects turn DNA into predictions? These terms distinguish representations, fitted models and model components.

| Term | Meaning |
| --- | --- |
| <a id="encoder"></a>Encoder | An encoder turns DNA into numeric vectors that a probe can use. See [encoders](methodology.md#representations). |
| <a id="embedding"></a>Embedding | An embedding is the numeric vector an encoder returns for a sequence or bin. See [representations](methodology.md#representations). |
| <a id="window-encoder"></a>Window encoder | A window encoder returns one vector per window. See [window encoders](encoders.md#window-encoders). |
| <a id="dense-encoder"></a>Dense encoder | A dense encoder returns a series of vectors for bins along a longer DNA sequence. See [dense encoders](encoders.md#dense-encoders). |
| <a id="combined-encoder"></a>Combined encoder | A combined encoder joins a window encoder's vector with the mean dense-encoder vector over that window, using its genomic surroundings. See [combined encoders](encoders.md#combined-encoders). |
| <a id="dna-language-model"></a>DNA language model | A DNA language model is an encoder trained on genome sequence without experimental labels to predict bases from context. See [window encoders](encoders.md#window-encoders). |
| <a id="track-model"></a>Track model | A track model predicts experimental signal along a genome from DNA sequence; Borzoi and AlphaGenome were trained on human and mouse experiments. See [dense encoders](encoders.md#dense-encoders). |
| <a id="trunk"></a>Trunk | The trunk is the body of a track model before its track-specific outputs. See [dense encoders](methodology.md#representations). |
| <a id="head"></a>Head | A head is a track-specific output of a track model, excluded when BRIDGE-LM uses the model's trunk as an encoder. See [dense encoders](encoders.md#dense-encoders). |
| <a id="detector"></a>Detector | A detector couples an encoder with a fitted probe to score DNA windows or dense bins. Classification detectors score element classes; regression detectors predict numeric targets ([outputs](usage.md#output-files)). |
| <a id="bundled-detectors"></a>Bundled detectors | Bundled detectors are the trained detectors distributed with BRIDGE-LM. See [the catalogue](reference-detectors.md). |
| <a id="probe"></a>Probe | A probe is a linear model trained on a frozen encoder's vectors, using logistic regression for classes or ridge regression for numeric targets. See [probe training](methodology.md#a-probe-on-a-frozen-encoder). |
| <a id="frozen"></a>Frozen | A frozen encoder keeps its weights unchanged during probe training. See [probe training](methodology.md#a-probe-on-a-frozen-encoder). |
| <a id="fine-tuned-detector"></a>Fine-tuned detector | A fine-tuned detector includes an encoder adapted to labelled examples, unlike a probe using a frozen encoder ([fine-tuning](methodology.md#fine-tuning-the-encoder)). |
| <a id="fine-tuning"></a>Fine-tuning | Fine-tuning trains an encoder further on labelled examples so its vectors change. See [fine-tuning](methodology.md#fine-tuning-the-encoder). |
| <a id="adapter"></a>Adapter | An adapter, or low-rank adapter (LoRA), is a small set of added weights trained during fine-tuning while the original weights stay fixed; its rank sets its size. See [fine-tuning](methodology.md#fine-tuning-the-encoder). |
| <a id="adaptation"></a>Adaptation | Adaptation fits a detector to labelled examples from the target species by changing only its probe, leaving its encoder and adapter unchanged. See [adaptation](methodology.md#adapting-a-detector). |
| <a id="combiner"></a>Combiner | A combiner merges detector scores, gene features and sequence descriptors into one score per tile using gradient-boosted trees ([mechanism](methodology.md#gene-models-and-the-combiner)). |
| <a id="bundled-combiners"></a>Bundled combiners | Bundled combiners are the trained combiners distributed with BRIDGE-LM. See [the catalogue](reference-detectors.md). |
| <a id="checkpoint"></a>Checkpoint | A checkpoint is a model's saved weights. See [encoder requirements](encoders.md#requirements). |
| <a id="lattice-probe"></a>Lattice probe | A lattice probe is a linear model on frozen embeddings fitted to eligible genome tiles of other species. It is different from the reference-table probes scored on test tiles and from the bundled detector files ([results.md §5](results.md#5-enhancer-candidates)). |
| <a id="trees-gradient-boosted-trees"></a>Trees (gradient-boosted trees) | Each decision tree applies successive feature-based splits to make predictions; gradient boosting adds trees that correct the ensemble's remaining errors. The combiners use this ensemble to join scores and gene features ([mechanism](methodology.md#gene-models-and-the-combiner)). |

## Scoring geometry

Which DNA is scored, and which DNA supplies context? These terms distinguish the scoring units and their surroundings.

| Term | Meaning |
| --- | --- |
| <a id="window"></a>Window | A window is a stretch of DNA that a detector scores as a unit. See [scanning](usage.md#scan-a-genome). |
| <a id="tile"></a>Tile | A tile is a non-overlapping 500 bp window used in training, genome-tile evaluation or combiner scoring ([geometry](protocol.md#blocks-tiles-and-lattices)). |
| <a id="block"></a>Block | A block is a randomly placed 1 Mb stretch of a test genome. See [test blocks](protocol.md#blocks-tiles-and-lattices). |
| <a id="lattice"></a>Lattice | A lattice is the set of test tiles of one genome: the tiles of randomly placed 1 Mb blocks, of the whole genome for the two yeasts, or of every sequence of at least 100 kb for scaffold assemblies. Tiles are scored at the genome's own share of positives, apart from those a label rule leaves unscored. See [test lattices](protocol.md#blocks-tiles-and-lattices). |
| <a id="flank"></a>Flank | A flank is the sequence read on either side of a scored window to provide context. See [flank configuration](usage.md#fine-tune-a-detector). |
| <a id="bin"></a>Bin | A bin is an interval assigned one vector by a dense encoder; neighbouring bin vectors can be pooled before scoring. See [dense geometry](methodology.md#representations). |
| <a id="core"></a>Core | The core is the central part of a dense encoder's input for which it returns bin vectors; the surrounding sequence supplies context. See [dense geometry](methodology.md#representations). |
| <a id="chunk"></a>Chunk | A chunk is a stretch of genome embedded in one run of a dense encoder, including a scored core and surrounding context. See [dense and combined encoders](encoders.md#combined-encoders). |
| <a id="token"></a>Token | A token is the unit a language model cuts DNA into, such as a base, a fixed-length word or a variable-length piece. See [tokens and input limits](encoders.md#window-encoders). |
| <a id="layer"></a>Layer | A layer is one stage of a language model that recomputes token vectors. See [layer selection](methodology.md#read-out-layer-and-pooling). |
| <a id="pooling"></a>Pooling | Pooling reduces several vectors to one, such as a mean over tokens, the last token's vector, or a mean over neighbouring dense bins. See [encoder representations](methodology.md#representations). |
| <a id="read-out"></a>Read-out | The read-out specifies which language-model layer supplies token vectors and how those vectors become one window vector. See [read-out choices](methodology.md#read-out-layer-and-pooling). |
| <a id="reverse-complement-averaging"></a>Reverse-complement averaging | Reverse-complement averaging averages the embeddings of a sequence and its reverse complement to make the representation independent of strand. See [strand handling](methodology.md#strands-ambiguous-bases-and-pinned-weights). |
| <a id="stride"></a>Stride | Stride is the step in bp between successive scanned windows. See [call construction](usage.md#control-how-calls-are-built). |
| <a id="call"></a>Call | A call is a predicted element interval built from positions supported by scores above a threshold, followed by merging and length filtering. See [scanning options](usage.md#control-how-calls-are-built). |
| <a id="canonical-k-mer"></a>Canonical k-mer | A canonical k-mer represents a length-k DNA word and its reverse complement by the same representative, so both strands have the same count ([strand handling](methodology.md#strands-ambiguous-bases-and-pinned-weights)). |
| <a id="bpe"></a>BPE | Byte-pair encoding merges frequent adjacent tokens into variable-length pieces used to tokenise DNA ([window encoders](encoders.md#window-encoders)). |

## Training and evaluation vocabulary

How are models fitted and evaluated? These terms distinguish data splits, thresholds and measures of accuracy.

| Term | Meaning |
| --- | --- |
| <a id="pre-training"></a>Pre-training | Pre-training fits the underlying model before BRIDGE-LM detector training. DNA language models learn from genome sequence without regulatory labels; track models learn from experimental assay tracks ([encoder provenance](encoders.md)). |
| <a id="multilabel"></a>Multilabel | Multilabel classification allows a window to belong to several element classes, with each class scored independently. See [training inputs](usage.md#prepare-training-inputs). |
| <a id="regression"></a>Regression | Regression predicts numeric targets instead of element classes; regression detectors write tracks rather than element calls. See [regression training](usage.md#train-a-dense-detector-or-regression-track). |
| <a id="positive"></a>Positive | A positive is a window or tile that contains the target according to the labelling rule. See [target labels](protocol.md#targets-and-label-rules). |
| <a id="negative"></a>Negative | A negative is a window or tile that clearly lacks the target according to the labelling rule; ambiguous tiles are excluded. See [target labels](protocol.md#targets-and-label-rules). |
| <a id="genomic-background"></a>Genomic background | Genomic background consists of real windows from the same genome, away from labelled elements; `--negatives uniform` samples those windows without G+C matching. See [background options](usage.md#prepare-training-inputs). |
| <a id="gc-matched-background"></a>G+C-matched background | G+C-matched background is real genomic background sampled to match the positives' G+C distribution; `make-dataset` calls this mode `--negatives genomic`. See [background options](usage.md#prepare-training-inputs). |
| <a id="training-split"></a>Training split | The training split supplies the examples used to fit model weights. See [training procedure](methodology.md#a-probe-on-a-frozen-encoder). |
| <a id="validation-split"></a>Validation split | The validation split selects regularisation and thresholds without using the test split. See [training procedure](methodology.md#a-probe-on-a-frozen-encoder). |
| <a id="test-split"></a>Test split | The test split measures the fitted detector on examples kept out of training. See [evaluation modes](usage.md#measure-a-detector). |
| <a id="held-out"></a>Held out | Held-out data are kept out of training; a detector tested on a held-out species saw no labels from that species. See [experimental splits](protocol.md#training-and-selection). |
| <a id="leave-one-out-species"></a><a id="cross-validation-species"></a>Cross-validation species | The eight genome-tile cross-validation species are human, mouse, rat, zebrafish, fly, worm, *Arabidopsis* and budding yeast. Their fine-tuned detectors use four folds, each excluding a pair: human + fly, mouse + worm, rat + *Arabidopsis*, and zebrafish + budding yeast. A score for one species therefore comes from a detector trained without it and its fold partner. The tree combiners and frozen reference-table probes instead leave the scored species out singly. These results informed design choices; they are not independent test results ([splits](protocol.md#training-and-selection)). |
| <a id="independent-test-species"></a>Independent test species | Cattle, *Nematostella* and *Candida* supply no detector or combiner fitting labels. "Independent" does not establish that every design choice preceded examination of their results ([qualification and membership](protocol.md#independent-test-species)). |
| <a id="species-absent-from-pre-training"></a>Species absent from pre-training | This category names *Dimorphilus*, *Oikopleura* and *Klebsormidium*. A stored genus-level GENERator-v2 corpus inventory has no *Dimorphilus* (including its former name *Dinophilus*) or *Oikopleura* entry. Its seven *Klebsormidium* accessions are chloroplast or plastid genomes. Nuclear-genome absence is inferred from this inventory, not independently established by a complete audit of pre-training sequences. Helixer's released-model training and validation lists omit all three species. See the [protocol's provenance scope](protocol.md#species-absent-from-pre-training). |
| <a id="cross-validation"></a>Cross-validation | Cross-validation rotates fitting and testing across subsets so each example is tested by a model that did not train on it; each rotation is a fold. See [cross-validation commands](usage.md#measure-transfer-to-unseen-species). |
| <a id="epoch"></a>Epoch | An epoch is one pass over the training data. See [fine-tuning settings](usage.md#fine-tune-a-detector). |
| <a id="batch-size"></a>Batch size | Batch size is the number of examples used in each model update. See [fine-tuning settings](usage.md#fine-tune-a-detector). |
| <a id="learning-rate"></a>Learning rate | Learning rate sets the size of each model update. See [fine-tuning settings](usage.md#fine-tune-a-detector). |
| <a id="seed"></a>Seed | A seed fixes the random choices in a training run; runs with different seeds can differ. See [training-seed checks](checks.md#1-training-seed). |
| <a id="regularisation"></a>Regularisation | Regularisation penalises large weights to reduce fitting to noise; for the L2 penalty, `C` is the inverse strength. See [probe training](methodology.md#a-probe-on-a-frozen-encoder). |
| <a id="log-loss"></a>Log loss | Log loss measures predicted probabilities and penalises confident mistakes; lower is better. See [probe selection](methodology.md#a-probe-on-a-frozen-encoder). |
| <a id="prevalence"></a>Prevalence | Prevalence is the share of scored windows or tiles labelled positive. See [measurement settings](protocol.md#measures-and-uncertainty). |
| <a id="random-level"></a>Random level | Random level is the share of positive tiles, which is the average precision expected from random ranking. See [average precision](protocol.md#measures-and-uncertainty). |
| <a id="threshold"></a>Threshold | A threshold is the score a window or bin must reach to contribute to a call. See [threshold options](usage.md#choose-thresholds). |
| <a id="calibration"></a>Calibration | Calibration chooses thresholds for a target precision or an assumed positive share, or from the score distribution in the scanned genome. See [threshold calculation](methodology.md#from-scores-to-thresholds). |
| <a id="call-fraction"></a>Call fraction | For `bridge scan`, `--call-fraction Q` sets a score quantile from sampled windows or dense bins. For `bridge combine`, it uses all scored tiles. Ties can increase the passing share; neither setting specifies the base coverage of merged calls or their precision. See [threshold options](usage.md#choose-thresholds). |
| <a id="called-fraction"></a>Called fraction | `called_fraction` reports the share of scanned sequence covered by calls for each class, after call construction. See [scan outputs](usage.md#output-files). |
| <a id="precision"></a>Precision | Precision is the share of selected windows, tiles or calls that match the positive reference under the stated matching rule ([evaluation](methodology.md#evaluation-measures)). |
| <a id="recall"></a>Recall | Recall is the share of reference positives recovered among the selected windows, tiles or calls ([evaluation](methodology.md#evaluation-measures)). |
| <a id="average-precision-ap"></a>Average precision (AP) | Average precision averages precision over positives as their scores are reached down the ranking, summarising the whole precision–recall curve. Random ranking gives AP near the positive share, not precision at a chosen calling threshold ([definition](protocol.md#measures-and-uncertainty)). |
| <a id="top-1-precision"></a>Top-1% precision | Top-1% precision measures the positive share among the highest-scoring 1% of windows at the specified prevalence, not the whole precision–recall curve ([probe ranking tests](probe-results.md#accuracy-on-held-out-species)). |
| <a id="ap-at-1-positives"></a>AP at 1% positives | AP at 1% positives summarises the whole precision–recall curve after reweighting to 1% positive prevalence, with random AP 0.01. It differs from top-1% precision ([design measurements](design-evidence.md)). |
| <a id="area-under-the-roc-curve-auroc"></a>Area under the ROC curve (AUROC) | AUROC is the probability that a randomly chosen positive scores above a randomly chosen negative, with ties counting half; 0.5 is random and 1 is perfect. Changing prevalence alone does not change it. See [evaluation measures](methodology.md#evaluation-measures). |
| <a id="f1"></a>F1 | F1 is the harmonic mean of precision and recall. See [threshold selection](methodology.md#from-scores-to-thresholds). |
| <a id="rank-correlation-spearman"></a>Rank correlation (Spearman) | Spearman correlation measures agreement between predicted and measured numbers by rank; 0 is no correlation and 1 is perfect agreement. |
| <a id="pearson-correlation"></a>Pearson correlation | Pearson correlation measures linear agreement between predicted and measured numbers by value; 0 is no linear correlation and 1 is perfect positive linear agreement. |
| <a id="jaccard-index"></a>Jaccard index | For called and reference intervals, the Jaccard index is the number of bases in both divided by the number in either. See [interval evaluation](usage.md#measure-called-intervals). |
| <a id="interval-95"></a>Interval (95%) | Genome-tile ranking intervals use the middle 95% of values from 1,000 block or sequence resamples. Command ranking intervals resample examples. The commands' expected-precision range propagates a Jeffreys interval for the false-positive rate while holding recall fixed, not uncertainty in both recall and precision. See [uncertainty](protocol.md#measures-and-uncertainty). |
| <a id="resolved"></a>Resolved | A difference is resolved when its 95% interval excludes zero. See [uncertainty](protocol.md#measures-and-uncertainty). |
| <a id="r²"></a>R² | The coefficient of determination compares squared prediction errors with predicting the measured mean. A value of 1 is perfect and a negative value is worse than that mean predictor. |
| <a id="mcc"></a>MCC | The Matthews correlation coefficient summarises binary classification using true and false positives and negatives. It is 1 for perfect classification, 0 at chance and −1 for complete disagreement. |

## Biological labels and assays

What biological evidence do the labels represent? These terms distinguish sequence predictions, curated annotation and experimental assays.

| Term | Meaning |
| --- | --- |
| <a id="transcription-start-site-tss"></a>Transcription start site (TSS) | A transcription start site is the first transcribed base of a transcript; “start site” and “start” mean this, not a start codon. A gene can have several transcript starts. See [target labels](protocol.md#targets-and-label-rules). |
| <a id="reference-start-site"></a>Reference start site | A reference start is an experimentally supported transcription-start coordinate retained under the target label rules; it need not match every annotated start ([start-site rules](protocol.md#reference-start-sites)). |
| <a id="promoter"></a>Promoter | A promoter lies at a gene's 5′ end; the promoter detector's label identifies windows containing a reference transcription start site. See [what is predicted](reference-detectors.md#what-is-predicted). |
| <a id="enhancer-candidate"></a>Enhancer candidate | An enhancer candidate is a sequence marked as enhancer-like by chromatin data or predicted to carry that label, not necessarily tested for activity. See [what is predicted](reference-detectors.md#what-is-predicted). |
| <a id="distal"></a>Distal | In genome-tile evaluation, distal means more than 1 kb from every reference and annotated start ([rules](protocol.md#targets-and-label-rules)). Probe enhancer-candidate labels instead use more than 2 kb from annotated starts, or 1 kb in fly and worm ([probe labels](reference-detectors.md#the-probe-detectors)). |
| <a id="gene-models"></a>Gene models | Gene models describe predicted gene positions and exon structures, as produced by Helixer, AUGUSTUS and other tools. See [gene-model inputs](usage.md#combine-detector-scores-with-gene-models). |
| <a id="annotation"></a>Annotation | An annotation is a curated account of gene and transcript positions, used separately from predicted gene models. See [annotation inputs](usage.md#combine-detector-scores-with-gene-models). |
| <a id="accessible-chromatin"></a>Accessible chromatin | Accessible chromatin is DNA not tightly wrapped around nucleosomes, where proteins can bind; ATAC-seq and DNase-seq provide its labels here. See [target labels](protocol.md#targets-and-label-rules). |
| <a id="cage"></a>CAGE | CAGE, cap analysis of gene expression, sequences capped transcript ends to locate transcription start sites. See [start-site assays](protocol.md#targets-and-label-rules). |
| <a id="rampage"></a>RAMPAGE | RAMPAGE is a related assay that locates transcription start sites from transcript ends. See [start-site assays](protocol.md#targets-and-label-rules). |
| <a id="atac-seq"></a>ATAC-seq | ATAC-seq marks accessible chromatin by inserting sequencing adapters into accessible DNA. See [accessible-chromatin labels](protocol.md#targets-and-label-rules). |
| <a id="dnase-seq"></a>DNase-seq | DNase-seq marks accessible chromatin by cutting accessible DNA with DNase I. See [accessible-chromatin labels](protocol.md#targets-and-label-rules). |
| <a id="chip-seq"></a>ChIP-seq | ChIP-seq sequences DNA bound by a chosen protein or carrying a chosen histone mark; several enhancer-candidate catalogues use it. See [enhancer-candidate labels](protocol.md#targets-and-label-rules). |
| <a id="peak"></a>Peak | A peak is an interval where an assay's signal exceeds background, as reported by a peak caller such as MACS. See [assay labels](protocol.md#targets-and-label-rules). |
| <a id="reporter-assay"></a>Reporter assay | A reporter assay tests whether a DNA fragment drives reporter-gene expression, measuring activity rather than a chromatin label. See [reporter-tested sequences](protocol.md#targets-and-label-rules). |
| <a id="starr-seq"></a>STARR-seq | STARR-seq is a reporter assay that tests thousands of DNA fragments at once in cultured cells ([results.md §7](results.md#7-enhancer-activity)). |
| <a id="gc-content"></a>G+C content | G+C content is the share of G and C among a sequence's bases. See [composition baselines](protocol.md#permitted-inputs-and-baselines). |
| <a id="cpg-observedexpected"></a>CpG observed/expected | CpG observed/expected divides how often C precedes G by the frequency expected if C and G were placed independently; the ratio is high near many vertebrate promoters. See [composition baselines](protocol.md#permitted-inputs-and-baselines). |
| <a id="openness"></a>Openness | Openness is the quantitative fraction of panel samples in which a window is accessible, from 0 to 1 ([probe labels](reference-detectors.md#the-probe-detectors)). |
| <a id="5-utr"></a>5′ UTR | The 5′ untranslated region is transcribed sequence before the coding sequence begins. Gene-model parsing uses explicit UTR features or infers this region from exons ([gene features](methodology.md#gene-models-and-the-combiner)). |
| <a id="start-cluster"></a>Start cluster | A start cluster is an interval grouping nearby measured transcript 5′ ends; a representative coordinate supplies a start-site label ([reference-start rules](protocol.md#reference-start-sites)). |
| <a id="annotated-start"></a>Annotated start | An annotated start is the 5′ end of a transcript in a curated annotation, not necessarily an experimentally supported reference start ([reference-start rules](protocol.md#reference-start-sites)). |
| <a id="vista"></a>VISTA | VISTA is a collection of DNA fragments tested for enhancer activity in embryos ([results.md §7](results.md#7-enhancer-activity)). |

## Formats

How are sequences, coordinates and scores represented? These terms define the units and file formats used by the commands.

| Term | Meaning |
| --- | --- |
| <a id="bp"></a>bp | bp means base pairs. See [input and output units](usage.md). |
| <a id="kb"></a>kb | kb means a thousand base pairs. See [encoder input lengths](encoders.md). |
| <a id="mb"></a>Mb | Mb means a million base pairs. See [test blocks](protocol.md#blocks-tiles-and-lattices). |
| <a id="n"></a>N | N represents an unknown base in a genome sequence. See [ambiguous-base handling](methodology.md#strands-ambiguous-bases-and-pinned-weights). |
| <a id="soft-masked"></a>Soft-masked | Soft-masked sequence uses lower-case bases to mark repeats. See [masking options](usage.md#choose-what-to-scan). |
| <a id="0-based-half-open"></a>0-based, half-open | BED coordinates count the first chromosome base as 0, include the start and exclude the end, so `chr1 100 600` spans 500 bp. See [coordinate-bearing inputs](usage.md#prepare-training-inputs). |
| <a id="fasta"></a>FASTA | FASTA is a text format for sequences. See [genome scanning](usage.md#scan-a-genome). |
| <a id="bed"></a>BED | BED is a tab-separated interval table with chromosome, start and end followed by optional columns. See [scan files](usage.md#scan-files). |
| <a id="bedgraph"></a>bedGraph | bedGraph is an interval table with one numeric value per interval, used for scores along a genome. See [track outputs](usage.md#output-files). |
| <a id="bigwig"></a>bigWig | bigWig is the compressed binary form of a genomic signal track. See [signal inputs](usage.md#prepare-training-inputs). |
| <a id="gff3"></a>GFF3 | GFF3 is a tab-separated format used for gene models and annotation. See [gene inputs](usage.md#combine-detector-scores-with-gene-models). |
| <a id="gtf"></a>GTF | GTF is a tab-separated format used for gene models and annotation. See [gene inputs](usage.md#combine-detector-scores-with-gene-models). |
| <a id="meme-format"></a>MEME format | MEME format stores sequence motifs as position-probability matrices. See [motif annotation](usage.md#control-how-calls-are-built). |
| <a id="json"></a>JSON | JSON is structured text for programmatic data; BRIDGE-LM commands print results in it. See [command output](usage.md#find-your-task). |
| <a id="sha-256"></a>SHA-256 | SHA-256 is a file fingerprint used to detect changes. See [detector metadata](usage.md#detector-files). |
