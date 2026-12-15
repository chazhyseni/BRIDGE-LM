# Glossary

This page defines the objects, measures and file formats used to run BRIDGE-LM and read its results.

**What was scored:** definitions distinguish detector windows, genome-tile rankings and merged calls. Species groups refer to the stated fitting exclusions; biological labels come from the references specified for each experiment. Each entry starts with its meaning, followed by any experiment-specific rule.

## Alphabetical index

- **Symbols–C:** [0-based, half-open](#0-based-half-open), [5′ UTR](#5-utr), [Accessible chromatin](#accessible-chromatin), [Adaptation](#adaptation), [Adapter](#adapter), [Annotated start](#annotated-start), [Annotation](#annotation), [AP at 1% positives](#ap-at-1-positives), [AUROC](#area-under-the-roc-curve-auroc), [ATAC-seq](#atac-seq), [Average precision](#average-precision-ap), [Batch size](#batch-size), [BED](#bed), [bedGraph](#bedgraph), [bigWig](#bigwig), [Bin](#bin), [Block](#block), [bp](#bp), [BPE](#bpe), [Bundled combiners](#bundled-combiners), [Bundled detectors](#bundled-detectors), [CAGE](#cage), [Calibration](#calibration), [Call](#call), [Call fraction](#call-fraction), [Called fraction](#called-fraction), [Canonical k-mer](#canonical-k-mer), [Checkpoint](#checkpoint), [ChIP-seq](#chip-seq), [Chunk](#chunk), [Combined encoder](#combined-encoder), [Combiner](#combiner), [Composition baseline](#composition-baseline), [Core](#core), [CpG observed/expected](#cpg-observedexpected), [Cross-validation](#cross-validation), [Cross-validation species](#cross-validation-species).
- **D–F:** [Dense encoder](#dense-encoder), [Detector](#detector), [Distal](#distal), [DNA language model](#dna-language-model), [DNase-seq](#dnase-seq), [Embedding](#embedding), [Encoder](#encoder), [Enhancer candidate](#enhancer-candidate), [Epoch](#epoch), [F1](#f1), [FASTA](#fasta), [Fine-tuned detector](#fine-tuned-detector), [Fine-tuning](#fine-tuning), [Flank](#flank), [Fold partner](#fold-partner), [Frozen](#frozen).
- **G–L:** [G+C content](#gc-content), [G+C-matched background](#gc-matched-background), [Gene models](#gene-models), [Genomic background](#genomic-background), [GFF3](#gff3), [GTF](#gtf), [Head](#head), [Held out](#held-out), [Independent test species](#independent-test-species), [95% interval](#interval-95), [Jaccard index](#jaccard-index), [JSON](#json), [kb](#kb), [Lattice](#lattice), [Lattice probe](#lattice-probe), [Layer](#layer), [Learning rate](#learning-rate), [Log loss](#log-loss).
- **M–P:** [Mb](#mb), [MCC](#mcc), [MEME format](#meme-format), [Multilabel](#multilabel), [N](#n), [Negative](#negative), [Openness](#openness), [Peak](#peak), [Pearson correlation](#pearson-correlation), [Pooling](#pooling), [Positive](#positive), [Pre-training](#pre-training), [Precision](#precision), [Prevalence](#prevalence), [Probe](#probe), [Promoter](#promoter).
- **Q–S:** [Quantile](#quantile), [RAMPAGE](#rampage), [Random level](#random-level), [Spearman rank correlation](#rank-correlation-spearman), [Read-out](#read-out), [Recall](#recall), [Reference start site](#reference-start-site), [Regression](#regression), [Regularisation](#regularisation), [Reporter assay](#reporter-assay), [Resolved](#resolved), [Reverse-complement averaging](#reverse-complement-averaging), [R²](#r²), [Score](#score), [Screen](#screen), [Seed](#seed), [SHA-256](#sha-256), [Soft-masked](#soft-masked), [Species absent from pre-training](#species-absent-from-pre-training), [STARR-seq](#starr-seq), [Start cluster](#start-cluster), [Stride](#stride), [Support](#support).
- **T–W:** [Test split](#test-split), [Threshold](#threshold), [Tile](#tile), [Token](#token), [Top-1% precision](#top-1-precision), [Top-ranked share](#top-ranked-share), [Track model](#track-model), [Training split](#training-split), [Transcription start site](#transcription-start-site-tss), [Gradient-boosted trees](#trees-gradient-boosted-trees), [Trunk](#trunk), [Validation split](#validation-split), [VISTA](#vista), [Window](#window), [Window encoder](#window-encoder).

## Workflow objects

These objects turn DNA into features, scores and combined predictions.

<a id="encoder"></a>**Encoder.** An encoder turns DNA into numeric vectors that a scoring model can use. See [representations](methodology.md#representations).

<a id="embedding"></a>**Embedding.** An embedding is the numeric vector an encoder returns for a sequence or bin. See [representations](methodology.md#representations).

<a id="window-encoder"></a>**Window encoder.** A window encoder returns one vector per window. See [window encoders](encoders.md#window-encoders).

<a id="dense-encoder"></a>**Dense encoder.** A dense encoder returns a series of vectors for bins along a longer DNA sequence. See [dense encoders](encoders.md#dense-encoders).

<a id="combined-encoder"></a>**Combined encoder.** A combined encoder joins a window encoder's vector with the mean dense-encoder vector over that window, using its genomic surroundings. See [combined encoders](encoders.md#combined-encoders).

<a id="dna-language-model"></a>**DNA language model.** A DNA language model is an encoder trained on genome sequence without experimental labels to predict bases from context. See [window encoders](encoders.md#window-encoders).

<a id="track-model"></a>**Track model.** A track model predicts experimental signal along a genome from DNA sequence. Borzoi and AlphaGenome were trained on human and mouse experiments. See [dense encoders](encoders.md#dense-encoders).

<a id="trunk"></a>**Trunk.** The trunk is the body of a track model before its track-specific outputs. See [dense encoders](methodology.md#representations).

<a id="head"></a>**Head.** A head is the output model attached to a sequence representation. A track-model head predicts assay tracks and is excluded when BRIDGE-LM uses the trunk as an encoder; a detector's linear output head predicts its target classes or numeric values. See [detector components](methodology.md#representations).

<a id="detector"></a>**Detector.** A detector couples an encoder with a fitted linear output model and thresholds to score windows or dense bins. A frozen-probe detector keeps the encoder fixed during fitting; a fine-tuned detector includes an adapted encoder. Classification scores element classes, while regression predicts numeric targets ([outputs](usage.md#output-files)).

<a id="bundled-detectors"></a>**Bundled detectors.** Bundled detectors are trained detectors distributed with BRIDGE-LM. See [the catalogue](reference-detectors.md).

<a id="probe"></a>**Probe.** A probe is a linear scoring model fitted to encoder vectors, using logistic regression for classes or ridge regression for numeric targets. Frozen-probe experiments keep the encoder unchanged during fitting; adapting an existing detector refits or recalibrates its probe while retaining its encoder and adapter. See [probe training](methodology.md#a-probe-on-a-frozen-encoder).

<a id="frozen"></a>**Frozen.** A frozen encoder keeps its weights unchanged during probe fitting. It still computes embeddings when used. See [probe training](methodology.md#a-probe-on-a-frozen-encoder).

<a id="fine-tuned-detector"></a>**Fine-tuned detector.** A fine-tuned detector includes an encoder adapted to labelled examples. Its representation changes during fine-tuning, in contrast to frozen-probe fitting ([mechanism](methodology.md#fine-tuning-the-encoder)).

<a id="fine-tuning"></a>**Fine-tuning.** Fine-tuning trains an encoder further on labelled examples so its vectors change. See [fine-tuning](methodology.md#fine-tuning-the-encoder).

<a id="adapter"></a>**Adapter.** An adapter, or low-rank adapter called LoRA, is a small set of added weights trained during fine-tuning while original weights stay fixed. Its rank sets its size. See [fine-tuning](methodology.md#fine-tuning-the-encoder).

<a id="adaptation"></a>**Adaptation.** Adaptation fits a detector to target-species labels by changing only its probe. The encoder and adapter stay unchanged; an adapter is a model component, while adaptation is this fitting procedure. See [adaptation](methodology.md#adapting-a-detector).

<a id="combiner"></a>**Combiner.** A combiner uses gradient-boosted trees to join detector scores, gene features and sequence descriptors into one start-site score per tile. See [the mechanism](methodology.md#gene-models-and-the-combiner).

<a id="bundled-combiners"></a>**Bundled combiners.** Bundled combiners are trained combiners distributed with BRIDGE-LM. See [the catalogue](reference-detectors.md).

<a id="checkpoint"></a>**Checkpoint.** A checkpoint is a model's saved weights. See [encoder requirements](encoders.md#requirements).

<a id="lattice-probe"></a>**Lattice probe.** A lattice probe is a linear model on frozen embeddings fitted to eligible genome tiles of other species. Reference-table probes scored on test tiles and bundled detector files are separate constructions ([comparison](results.md#5-enhancer-candidates)).

<a id="trees-gradient-boosted-trees"></a>**Gradient-boosted trees.** Gradient-boosted trees form an ensemble by successively adding decision trees that correct remaining prediction errors. Each tree uses feature-based splits; the combiners join scores and gene features this way ([mechanism](methodology.md#gene-models-and-the-combiner)).

<a id="composition-baseline"></a>**Composition baseline.** A composition baseline ranks sequence using base composition or DNA-word frequencies. G+C content and k-mer detectors provide simpler comparisons with learned sequence representations ([baselines](protocol.md#permitted-inputs-and-baselines)).

## Scoring geometry

Scoring units and surrounding context have separate roles.

<a id="window"></a>**Window.** A window is a stretch of DNA that a detector scores as a unit. See [scanning](usage.md#scan-a-genome).

<a id="tile"></a>**Tile.** A tile is a non-overlapping 500 bp scored window used in training, genome-tile evaluation or combiner scoring. See [geometry](protocol.md#blocks-tiles-and-lattices).

<a id="block"></a>**Block.** A block is a randomly placed 1 Mb stretch of a test genome. See [test blocks](protocol.md#blocks-tiles-and-lattices).

<a id="lattice"></a>**Lattice.** A lattice is the collection of one genome's test tiles evaluated together. It covers randomly placed 1 Mb blocks, the whole genome for the two yeasts, or every sequence of at least 100 kb for scaffold assemblies. Scoring uses the genome's own positive share and leaves tiles excluded by a label rule unscored. See [test lattices](protocol.md#blocks-tiles-and-lattices).

<a id="flank"></a>**Flank.** A flank is sequence read on either side of a scored window to supply context. See [flank configuration](usage.md#fine-tune-a-detector).

<a id="bin"></a>**Bin.** A bin is a small genomic interval assigned an output score. A window-detector scan uses bins one stride wide and combines scores from covering windows; a dense encoder supplies one vector per output bin, with neighbouring vectors optionally pooled before scoring. See [scan bins](usage.md#control-how-calls-are-built) and [dense geometry](methodology.md#representations).

<a id="core"></a>**Core.** The core is the central part of a dense encoder's input for which it returns bin vectors. Surrounding sequence supplies context. See [dense geometry](methodology.md#representations).

<a id="chunk"></a>**Chunk.** A chunk is a stretch of genome embedded in one dense-encoder run, including a scored core and surrounding context. See [dense and combined encoders](encoders.md#combined-encoders).

<a id="token"></a>**Token.** A token is the unit a language model cuts DNA into, such as a base, fixed-length word or variable-length piece. See [tokens and input limits](encoders.md#window-encoders).

<a id="layer"></a>**Layer.** A layer is one stage of a language model that recomputes token vectors. See [layer selection](methodology.md#read-out-layer-and-pooling).

<a id="pooling"></a>**Pooling.** Pooling reduces several vectors to one. Examples include a token mean, the last token's vector and a mean over neighbouring dense bins. See [representations](methodology.md#representations).

<a id="read-out"></a>**Read-out.** The read-out specifies which language-model layer supplies token vectors and how they become one window vector. See [read-out choices](methodology.md#read-out-layer-and-pooling).

<a id="reverse-complement-averaging"></a>**Reverse-complement averaging.** Reverse-complement averaging uses the mean embeddings of the forward sequence and its reverse complement. This makes the representation independent of strand. See [strand handling](methodology.md#strands-ambiguous-bases-and-pinned-weights).

<a id="stride"></a>**Stride.** Stride is the step in bp between successive scanned windows. See [call construction](usage.md#control-how-calls-are-built).

<a id="support"></a>**Support.** For a window-detector scan, support is the fraction of windows covering an output bin that reach their class score threshold. `--min-support` sets the fraction needed to call the bin ([call construction](usage.md#control-how-calls-are-built)).

<a id="call"></a>**Call.** A call is a predicted element interval built from supported positions, then merged and length-filtered. Supporting scores must reach a threshold. See [scanning options](usage.md#control-how-calls-are-built).

<a id="canonical-k-mer"></a>**Canonical k-mer.** A canonical k-mer uses one representative for a length-k DNA word and its reverse complement. Both strands therefore have the same count ([strand handling](methodology.md#strands-ambiguous-bases-and-pinned-weights)).

<a id="bpe"></a>**BPE.** Byte-pair encoding merges frequent adjacent tokens into variable-length pieces used to tokenise DNA. See [window encoders](encoders.md#window-encoders).

<a id="screen"></a>**Screen.** A screen is a cheap first-pass window detector that filters the windows reaching the main detector. See [sequence selection](usage.md#choose-what-to-scan).

<a id="training-and-evaluation-vocabulary"></a>

## Data splits and species groups

These definitions name the step from which data were excluded.

<a id="pre-training"></a>**Pre-training.** Pre-training fits the underlying model before BRIDGE-LM detector training. DNA language models learn genome sequence without regulatory labels; track models learn experimental assay tracks ([encoder provenance](encoders.md)).

<a id="training-split"></a>**Training split.** The training split supplies examples used to fit model weights. See [training procedure](methodology.md#a-probe-on-a-frozen-encoder).

<a id="validation-split"></a>**Validation split.** The validation split selects regularisation and thresholds using examples separate from the test split. See [training procedure](methodology.md#a-probe-on-a-frozen-encoder).

<a id="test-split"></a>**Test split.** The test split measures a fitted detector on examples excluded from fitting its weights. See [evaluation modes](usage.md#measure-a-detector).

<a id="held-out"></a>**Held out.** Held-out data are excluded from the specified fitting or selection step. A species held out of detector fitting supplies no labels to that fit; this says nothing by itself about encoder pre-training or earlier design choices. See [experimental splits](protocol.md#training-and-selection).

<a id="leave-one-out-species"></a><a id="cross-validation-species"></a>**Cross-validation species.** The eight cross-validation species are tested by detectors trained without the scored species and its fold partner. They are human, mouse, rat, zebrafish, fruit fly, nematode worm, *Arabidopsis* and budding yeast. Fine-tuned detectors use four paired-exclusion folds: human + fruit fly; mouse + nematode worm; rat + *Arabidopsis*; zebrafish + budding yeast. Tree combiners and frozen reference-table probes instead exclude the scored species singly. These results informed design choices and are cross-validation, not independent-test results ([splits](protocol.md#training-and-selection)).

<a id="fold-partner"></a>**Fold partner.** A fold partner is the other species excluded alongside the scored species from a cross-validation detector's training. The pairs are listed under [cross-validation species](#cross-validation-species).

<a id="independent-test-species"></a>**Independent test species.** Cattle, sea anemone called *Nematostella*, and *Candida* yeast supply no detector or combiner fitting labels. Independence here describes those fitting steps; the evidence does not establish that every design choice preceded examination of their results ([scope](protocol.md#independent-test-species)).

<a id="species-absent-from-pre-training"></a>**Species absent from pre-training.** This group comprises marine annelid *Dimorphilus*, tunicate *Oikopleura* and green alga *Klebsormidium*, with inferred nuclear-genome absence from the checked GENERator-v2 inventory. The stored genus-level corpus inventory has no *Dimorphilus*, including its former name *Dinophilus*, or *Oikopleura* entry; its seven *Klebsormidium* accessions are chloroplast or plastid genomes. This inventory supports an inference, not an independently complete audit of pre-training sequences. Helixer's released-model training and validation lists also omit all three species. See [provenance scope](protocol.md#species-absent-from-pre-training).

<a id="cross-validation"></a>**Cross-validation.** Cross-validation rotates fitting and testing across subsets so each example is tested by a model fitted without it. Each rotation is a fold. See [commands](usage.md#measure-transfer-to-unseen-species).

## Training settings and labels

These terms describe examples, fitting controls and prediction tasks.

<a id="multilabel"></a>**Multilabel.** Multilabel classification lets a window belong to several element classes, scoring each independently. See [training inputs](usage.md#prepare-training-inputs).

<a id="regression"></a>**Regression.** Regression predicts numeric targets. Regression detectors write tracks rather than element calls. See [regression training](usage.md#train-a-dense-detector-or-regression-track).

<a id="positive"></a>**Positive.** A positive is a window or tile containing the target under the stated labelling rule. See [target labels](protocol.md#targets-and-label-rules).

<a id="negative"></a>**Negative.** A negative is a window or tile that clearly lacks the target under the stated labelling rule. Ambiguous tiles are excluded. See [target labels](protocol.md#targets-and-label-rules).

<a id="genomic-background"></a>**Genomic background.** Genomic background consists of real windows from the same genome, away from labelled elements. `--negatives uniform` samples these without G+C matching. See [background options](usage.md#prepare-training-inputs).

<a id="gc-matched-background"></a>**G+C-matched background.** G+C-matched background is real genomic background sampled to match the positives' G+C distribution. `make-dataset` calls this mode `--negatives genomic`. See [background options](usage.md#prepare-training-inputs).

<a id="epoch"></a>**Epoch.** An epoch is one pass over training data. See [fine-tuning settings](usage.md#fine-tune-a-detector).

<a id="batch-size"></a>**Batch size.** Batch size is the number of examples used in each model update. See [fine-tuning settings](usage.md#fine-tune-a-detector).

<a id="learning-rate"></a>**Learning rate.** Learning rate sets the size of each model update. See [fine-tuning settings](usage.md#fine-tune-a-detector).

<a id="seed"></a>**Seed.** A seed fixes the random choices in a training run. Different seeds can give different results. See [training-seed checks](checks.md#1-training-seed).

<a id="regularisation"></a>**Regularisation.** Regularisation penalises large weights to reduce fitting to noise. For the L2 penalty, `C` is inverse strength. See [probe training](methodology.md#a-probe-on-a-frozen-encoder).

<a id="log-loss"></a>**Log loss.** Log loss measures predicted probabilities and penalises confident mistakes. Lower is better. See [probe selection](methodology.md#a-probe-on-a-frozen-encoder).

## Scores and thresholds

Threshold controls select predictions; their values are separate from measured accuracy.

<a id="score"></a>**Score.** A score is a model output used to rank a window, bin or tile for a target. A classification probability score is not established new-species precision; regression predicts numeric target values ([outputs](usage.md#output-files)).

<a id="prevalence"></a>**Prevalence.** Prevalence is the share of scored windows or tiles labelled positive. See [measurement settings](protocol.md#measures-and-uncertainty).

<a id="threshold"></a>**Threshold.** A threshold is the score a window or bin must reach to contribute to a call. See [threshold options](usage.md#choose-thresholds).

<a id="quantile"></a>**Quantile.** A quantile is a cutoff locating a specified share of values in a ranked distribution. `--call-fraction` uses a score quantile from the scanned genome ([thresholds](usage.md#choose-thresholds)).

<a id="calibration"></a>**Calibration.** Calibration chooses thresholds for a target precision or assumed positive share, or from the scanned genome's score distribution. See [threshold calculation](methodology.md#from-scores-to-thresholds).

<a id="call-fraction"></a>**Call fraction.** Call fraction is the requested share of scored windows, bins or tiles used to set a cutoff before merging. `bridge scan` estimates its quantile from sampled windows or dense bins; `bridge combine` uses all scored tiles. Ties can increase the passing share. The setting specifies neither merged-call base coverage nor precision ([threshold options](usage.md#choose-thresholds)).

<a id="called-fraction"></a>**Called fraction.** `called_fraction` is the share of scanned bases covered by final calls for each class after call construction. See [scan outputs](usage.md#output-files).

## Ranking and interval metrics

Each measure summarises a different comparison; specify the scored object and reference when reporting it.

<a id="precision"></a>**Precision.** Precision is the share of selected windows, tiles or calls matching the positive reference under the stated matching rule. See [evaluation](methodology.md#evaluation-measures).

<a id="recall"></a>**Recall.** Recall is the share of reference positives recovered among selected windows, tiles or calls. See [evaluation](methodology.md#evaluation-measures).

<a id="top-ranked-share"></a>**Top-ranked share.** Top-ranked share is the percentage labelled positive among the N highest-scoring tiles, where N is the number of tiles labelled positive. A random ranking gives the percentage of all scored tiles labelled positive; higher is better. This is the README and accuracy-figure measure, distinct from AP and final-call precision ([results](../README.md#how-accurate-it-is)).

<a id="average-precision-ap"></a>**Average precision, AP.** AP summarises the full precision–recall ranking, averaging precision at the points where positives are reached. Higher is better. Random ranking gives AP near the positive share; AP is separate from precision at a chosen calling cutoff ([definition](protocol.md#measures-and-uncertainty)).

<a id="top-1-precision"></a>**Top-1% precision.** Top-1% precision is the positive share among the highest-scoring 1% of windows at the stated prevalence. It describes this selected set, not the full precision–recall curve ([probe tests](probe-results.md#accuracy-on-held-out-species)).

<a id="ap-at-1-positives"></a>**AP at 1% positives.** AP at 1% positives summarises the full precision–recall ranking after reweighting to 1% positive prevalence. Random AP is 0.01. It differs from top-1% precision ([design measurements](design-evidence.md)).

<a id="random-level"></a>**Random level.** Random level is the expected value of the stated measure under random ranking. For tile AP and top-ranked share it is the positive-tile share; the AUROC random level is given below. See [definitions](protocol.md#measures-and-uncertainty).

<a id="area-under-the-roc-curve-auroc"></a>**Area under the ROC curve, AUROC.** AUROC is the probability that a randomly chosen positive scores above a randomly chosen negative, with ties counting half. Random is 0.5 and perfect is 1; changing prevalence alone leaves it unchanged. See [evaluation measures](methodology.md#evaluation-measures).

<a id="f1"></a>**F1.** F1 is the harmonic mean of precision and recall. See [threshold selection](methodology.md#from-scores-to-thresholds).

<a id="rank-correlation-spearman"></a>**Spearman rank correlation.** Spearman correlation measures agreement between predicted and measured numbers by rank. No correlation is 0 and perfect agreement is 1.

<a id="pearson-correlation"></a>**Pearson correlation.** Pearson correlation measures linear agreement between predicted and measured numbers by value. No linear correlation is 0 and perfect positive linear agreement is 1.

<a id="jaccard-index"></a>**Jaccard index.** For called and reference intervals, the Jaccard index is the number of bases in both divided by the number in either. See [interval evaluation](usage.md#measure-called-intervals).

<a id="r²"></a>**R².** The coefficient of determination compares squared prediction errors with predicting the measured mean. A value of 1 is perfect; a negative value is worse than that mean predictor.

<a id="mcc"></a>**MCC.** The Matthews correlation coefficient summarises binary classification using true and false positives and negatives. Perfect classification is 1, chance is 0 and complete disagreement is −1.

## Uncertainty

Intervals describe the stated resampling or propagation procedure.

<a id="interval-95"></a>**95% interval.** A 95% interval gives lower and upper bounds from the stated uncertainty procedure. Genome-tile ranking intervals use the middle 95% of values from 1,000 block or sequence resamples; command ranking intervals resample examples. Commands' expected-precision ranges propagate a Jeffreys interval for the false-positive rate while holding recall fixed, rather than uncertainty in both recall and precision. See [uncertainty](protocol.md#measures-and-uncertainty). Parentheses around reported result bounds denote 95% intervals.

<a id="resolved"></a>**Resolved.** A difference is resolved when its 95% interval excludes zero. This refers to the reported comparison and uncertainty procedure. See [uncertainty](protocol.md#measures-and-uncertainty).

## Biological labels and assays

These terms distinguish transcript starts, chromatin-assay labels and activity tests.

<a id="transcription-start-site-tss"></a>**Transcription start site, TSS.** A transcription start site is the first transcribed base of a transcript. A gene can have several transcript starts; “start site” and “start” refer to transcription, not a coding start codon. See [target labels](protocol.md#targets-and-label-rules).

<a id="reference-start-site"></a>**Reference start site.** A reference start is an experimentally supported transcription-start coordinate retained under the target label rules. It can differ from an annotated start ([start-site rules](protocol.md#reference-start-sites)).

<a id="promoter"></a>**Promoter.** A promoter lies at a gene's 5′ end. Here the promoter detector's label identifies windows containing a reference transcription start site. See [prediction targets](reference-detectors.md#what-is-predicted).

<a id="enhancer-candidate"></a>**Enhancer candidate.** An enhancer candidate is a sequence labelled enhancer-like from chromatin evidence, or predicted to carry that label. Activity remains untested unless a separate activity assay is stated. See [prediction targets](reference-detectors.md#what-is-predicted).

<a id="distal"></a>**Distal.** Distal means away from transcription starts under an experiment's specified distance rule. Genome-tile evaluation uses more than 1 kb from every reference and annotated start ([tile rules](protocol.md#targets-and-label-rules)); probe enhancer-candidate labels use more than 2 kb from every start in the combined EPDnew and available RefSeq start set, or 1 kb in fruit fly and nematode worm ([probe labels](reference-detectors.md#the-probe-detectors)).

<a id="gene-models"></a>**Gene models.** Gene models describe predicted gene positions and exon structures, as produced by Helixer, AUGUSTUS and other tools. They use `--genes` in the combiner even if the file is named “annotation” ([gene inputs](usage.md#combine-detector-scores-with-gene-models)).

<a id="annotation"></a>**Annotation.** An annotation is a curated account of gene and transcript positions. BRIDGE-LM uses this curated meaning for `--annotation`, separately from sequence-predicted gene models. See [annotation inputs](usage.md#combine-detector-scores-with-gene-models).

<a id="accessible-chromatin"></a>**Accessible chromatin.** Accessible chromatin is DNA accessible to regulatory proteins because it is not tightly wrapped around nucleosomes. ATAC-seq and DNase-seq supply its labels here. See [target labels](protocol.md#targets-and-label-rules).

<a id="cage"></a>**CAGE.** CAGE, cap analysis of gene expression, sequences capped transcript ends to locate transcription start sites. See [start-site assays](protocol.md#targets-and-label-rules).

<a id="rampage"></a>**RAMPAGE.** RAMPAGE locates transcription start sites from transcript ends. It is related to CAGE. See [start-site assays](protocol.md#targets-and-label-rules).

<a id="atac-seq"></a>**ATAC-seq.** ATAC-seq marks accessible chromatin by inserting sequencing adapters into accessible DNA. See [accessibility labels](protocol.md#targets-and-label-rules).

<a id="dnase-seq"></a>**DNase-seq.** DNase-seq marks accessible chromatin by cutting accessible DNA with DNase I. See [accessibility labels](protocol.md#targets-and-label-rules).

<a id="chip-seq"></a>**ChIP-seq.** ChIP-seq sequences DNA bound by a chosen protein or carrying a chosen histone mark. Several enhancer-candidate catalogues use it. See [enhancer labels](protocol.md#targets-and-label-rules).

<a id="peak"></a>**Peak.** A peak is an interval where assay signal exceeds background, as reported by a peak caller such as MACS. See [assay labels](protocol.md#targets-and-label-rules).

<a id="reporter-assay"></a>**Reporter assay.** A reporter assay tests whether a DNA fragment drives reporter-gene expression. It measures activity, a different target from a chromatin label. See [reporter-tested sequences](protocol.md#targets-and-label-rules).

<a id="starr-seq"></a>**STARR-seq.** STARR-seq is a reporter assay testing thousands of DNA fragments at once in cultured cells. See [enhancer activity](results.md#7-enhancer-activity).

<a id="gc-content"></a>**G+C content.** G+C content is the share of G and C among a sequence's bases. See [composition baselines](protocol.md#permitted-inputs-and-baselines).

<a id="cpg-observedexpected"></a>**CpG observed/expected.** CpG observed/expected divides how often C precedes G by the frequency expected if C and G were placed independently. The ratio is high near many vertebrate promoters. See [composition baselines](protocol.md#permitted-inputs-and-baselines).

<a id="openness"></a>**Openness.** Openness is the quantitative fraction of panel samples in which a window is accessible, from 0 to 1. See [probe labels](reference-detectors.md#the-probe-detectors).

<a id="5-utr"></a>**5′ UTR.** The 5′ untranslated region is transcribed sequence before coding sequence begins. Gene-model parsing uses explicit UTR features or infers this region from exons ([gene features](methodology.md#gene-models-and-the-combiner)).

<a id="start-cluster"></a>**Start cluster.** A start cluster is an interval grouping nearby measured transcript 5′ ends. A representative coordinate supplies a start-site label ([rules](protocol.md#reference-start-sites)).

<a id="annotated-start"></a>**Annotated start.** An annotated start is a transcript's 5′ coordinate in a curated annotation. Reference starts use a separate experimental-support rule ([reference-start rules](protocol.md#reference-start-sites)).

<a id="vista"></a>**VISTA.** VISTA is a collection of DNA fragments tested for enhancer activity in embryos. See [activity results](results.md#7-enhancer-activity).

## Formats

These definitions explain sequence, coordinate and score files.

<a id="bp"></a>**bp.** bp means base pairs. See [input and output units](usage.md).

<a id="kb"></a>**kb.** kb means a thousand base pairs. See [encoder input lengths](encoders.md).

<a id="mb"></a>**Mb.** Mb means a million base pairs. See [test blocks](protocol.md#blocks-tiles-and-lattices).

<a id="n"></a>**N.** N represents an unknown base in genome sequence. See [ambiguous-base handling](methodology.md#strands-ambiguous-bases-and-pinned-weights).

<a id="soft-masked"></a>**Soft-masked.** Soft-masked sequence uses lower-case bases to mark repeats. See [masking options](usage.md#choose-what-to-scan).

<a id="0-based-half-open"></a>**0-based, half-open.** BED coordinates include the start and exclude the end, counting the first chromosome base as 0. Thus `chr1 100 600` spans 500 bp. See [coordinate-bearing inputs](usage.md#prepare-training-inputs).

<a id="fasta"></a>**FASTA.** FASTA is a text format for sequences. See [genome scanning](usage.md#scan-a-genome).

<a id="bed"></a>**BED.** BED is a tab-separated interval table with chromosome, start and end followed by optional columns. See [scan files](usage.md#scan-files).

<a id="bedgraph"></a>**bedGraph.** bedGraph is an interval table with one numeric value per interval, used for scores along a genome. See [track outputs](usage.md#output-files).

<a id="bigwig"></a>**bigWig.** bigWig is the compressed binary form of a genomic signal track. See [signal inputs](usage.md#prepare-training-inputs).

<a id="gff3"></a>**GFF3.** GFF3 is a tab-separated format for gene features and their relationships. BRIDGE-LM accepts it for predicted gene models and curated annotations through their respective input modes. See [gene inputs](usage.md#combine-detector-scores-with-gene-models).

<a id="gtf"></a>**GTF.** GTF is a tab-separated format for gene and transcript features. BRIDGE-LM accepts it for the same two gene-input modes as GFF3. See [gene inputs](usage.md#combine-detector-scores-with-gene-models).

<a id="meme-format"></a>**MEME format.** MEME format stores sequence motifs as position-probability matrices. See [motif annotation](usage.md#control-how-calls-are-built).

<a id="json"></a>**JSON.** JSON is structured text for objects, arrays and values. BRIDGE-LM uses it for machine-readable command results; genomic tracks use their own listed formats, and catalogue commands print tables. See [command output](usage.md#find-your-task).

<a id="sha-256"></a>**SHA-256.** SHA-256 is a file fingerprint used to detect changes. See [detector metadata](usage.md#detector-files).
