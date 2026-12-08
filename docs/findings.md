# What was wrong, what was measured, what changed

The first release of BRIDGE-LM put a linear probe on the final layer of a frozen
encoder and reported an AUROC of 0.87–0.93 on species held out of training.
Scans told a different story: outside mammals most calls were wrong. This
document is the audit that followed. It asks of every part of the method, of the
test data and of the training data **whether it is the reason the numbers are
poor**, and answers with a measurement.

Each section states the suspicion, the experiment, the result and the
consequence for the package. Negative results are kept (§8): they are why some
obvious ideas are not in the package.

## 1. Summary

| # | What was wrong | Evidence (held-out species) | What changed |
| --- | --- | --- | --- |
| 3 | GENERator was read at its final layer with mean pooling | promoter average precision 0.32 → 0.46 from the last token of layer 13 | encoder options `layer`, `pooling` |
| 4 | the encoder was frozen | promoters, precision of the top 1% over 15 species: 0.38 → 0.53 for fine-tuning together with the layer-13 read-out (zebrafish 0.46 → 0.72, fly 0.16 → 0.46); §4 separates the two effects | `bridge finetune`; fine-tuned reference detectors |
| 5 | the vertebrate results were inherited from Borzoi's training on human and mouse tracks, and do not extend beyond amniotes | Borzoi's own predicted CAGE, with no training here, matches the trained probes in amniotes and is at chance elsewhere | detectors are recommended by clade |
| 6 | no training species was related to most targets | held-out grass, open chromatin: 0.03–0.08 without another grass, 0.21–0.46 with three | four grasses added to the open-chromatin tables |
| 7 | a detector could not use the few labels a user may have | 32 labelled elements: better in 19 of 22 cases, worse in none | `bridge train --start-from` |
| 9 | the evaluation flattered: AUROC, one fixed prevalence, a handful of background windows, thresholds from another genome | see §9 | average precision at a stated prevalence, precision ranges, called fraction, `--also`, `--max-masked-fraction` |
| 10 | "enhancer" detectors did not detect enhancers | enhancer vs other open chromatin: AUROC 0.65 | enhancer calls are documented as open chromatin away from promoters |

What did **not** help: a non-linear head, Borzoi's predicted tracks as features,
a convolutional network trained from nothing, larger or additional encoders;
halving the training windows changed little (§8). What the corrected package can
and cannot be used for is in the
[README](../README.md#what-you-can-and-cannot-do-with-it).

## 2. How to read the numbers

- **Held out** means a whole species: the classifier saw none of its windows
  (the one exception is §7, which is about using a few). The benchmark has 15
  species for promoters, 8 for open chromatin (12 with the grasses of §6) and 6
  for enhancers, with up to 500 positive windows and 1,500 uniformly drawn
  background windows per species
  ([reference-detectors.md](reference-detectors.md#data)).
- **Held out of fitting, not of design.** The same species served to decide what
  to build: the read-out (§3) was chosen on all of them, the fine-tuning
  settings (§4) on three. A species is never in the training data of the
  detector that is tested on it, but the numbers are those of a development
  benchmark, not of a panel that was looked at once.
- **Average precision at 1%** (AP) is the area under the precision–recall curve
  after re-weighting the held-out windows so that 1% are positive. A detector
  that ranks at random scores 0.01. It is used here instead of AUROC for the
  reason given in §9.
- **Two ways of fitting the classifier.** The comparisons of §3, §5, §6 and §8
  used one fixed recipe on embeddings computed once, so that hundreds of
  encoder-and-species combinations are comparable with each other. The package's
  own probe (`bridge train`, `bridge crossval`) is a logistic regression fitted
  to convergence, and can differ from that recipe by up to 0.1 AP for a single
  species. Numbers are therefore compared **within** a table, and the accuracy
  of what ships is stated only from the package's commands
  ([reference-detectors.md](reference-detectors.md)).
- **The fixed recipe**, for the record: features standardised on the training
  species; one linear layer trained with AdamW (learning rate 0.001, batches of
  1,024, at most 40 epochs, stopped when the loss on a validation species has
  not improved for four); weight decay 0.1 or 1, whichever validates better;
  seed 0. Its scripts worked on embeddings stored outside the repository and are
  not part of it; what the repository reproduces is listed in
  [reference-detectors.md](reference-detectors.md#reproducing-the-numbers).

## 3. The representation was read at the wrong place

**Suspicion.** GENEB (§11) reads every model by mean pooling and does not say at
which layer; its authors note that pooling "can favor different tokenizations"
and leave it untested. BRIDGE-LM had copied the convention.

**Experiment.** GENERator-v2 1.2B (26 layers, causal) and Nucleotide Transformer
v2 500M (29 layers, bidirectional) were read at four depths with mean and
last-token pooling (and max pooling at the final layer), and probed on every
held-out species.

| GENERator-v2 1.2B, AP at 1% | promoter (15) | open chromatin (8) | enhancer (6) |
| --- | --- | --- | --- |
| final layer, mean (the first release) | 0.32 | 0.12 | 0.08 |
| final layer, last token | 0.39 | — | — |
| final layer, max | 0.31 | — | — |
| layer 20, last token | 0.41 | 0.14 | 0.10 |
| layer 13, mean | 0.37 | — | — |
| **layer 13, last token** | **0.46** | **0.16** | **0.10** |
| layer 6, last token | 0.34 | — | — |

By clade, promoters, final-layer mean → layer-13 last token: vertebrates 0.58 →
0.72, plants 0.24 → 0.45, invertebrates 0.05 → 0.16, fungi and *Plasmodium* 0.06
→ 0.14. For Nucleotide Transformer no setting changed the promoter figure by
more than 0.02 (0.22 at the final layer, 0.24 at best).

**Reading.** In a causal model only the last token has seen the whole window,
and the last layers serve next-token prediction; in a bidirectional model every
token has seen everything. That would explain why the choice matters for one and
not the other. It is an interpretation, not a tested mechanism.

**Consequence.** `layer` and `pooling` are encoder options
([encoders.md](encoders.md#options)). Layer 13 with the last token is also what
the fine-tuned detectors start from, and it halves the cost of a scan because
layers 14–26 are not computed.

## 4. The encoder was frozen

**Suspicion.** A linear probe uses only what the encoder already exposes. GENEB
evaluates frozen encoders and says that fine-tuning was not tested; the papers
of the models themselves mostly report fine-tuned results.

**Experiment.** Low-rank adapters (rank 16) on the attention projections of
GENERator-v2 1.2B plus a linear output layer, 3 epochs, one species held out,
everything else as for the probes. Controls: the same for Nucleotide Transformer
v2 500M, and a small convolutional network trained from nothing on the same
windows.

| Promoters, AP at 1% | mouse | *Arabidopsis* | fly |
| --- | --- | --- | --- |
| frozen probe, final layer, mean | 0.66 | 0.36 | 0.05 |
| frozen probe, layer 13, last token | 0.73 | 0.54 | 0.17 |
| **fine-tuned, layer 13, last token** | **0.81** | **0.68** | **0.43** |
| fine-tuned, all 26 layers, mean | 0.80 | 0.62 | 0.43 |
| Nucleotide Transformer v2 500M, fine-tuned | 0.76 | 0.32 | 0.21 |
| convolutional network from nothing | 0.58 | 0.03 | 0.02 |

That was a pilot on three species, and the settings were fixed on it. The full
leave-one-species-out run with the package's own command
([reference-detectors.md](reference-detectors.md#per-held-out-species)) agrees
with it on the twelve species the pilot did not use as well: over 15 held-out
species the precision of the top 1% rose from 0.38 (frozen, final layer) to
0.53, and the fine-tuned detector was the best of all detectors in 14 of them —
zebrafish 0.46 → 0.72, fly 0.16 → 0.46, fission yeast 0.17 → 0.39. *Plasmodium*
stayed unusable (0.01 → 0.08).

**Open chromatin gains less.** In the pilot (without the grasses of §6),
fine-tuning raised the AP of held-out mouse from 0.21 to 0.34, of *Arabidopsis*
from 0.02 to 0.08 and of fly from 0.04 to 0.09: above the frozen probes, but far
from useful outside mammals. In mouse it stayed below the detectors that include
a track model (0.68 for GENERator joined with Borzoi, 0.79 with AlphaGenome;
§8). The full run gives the same order in its own metric: in human, mouse and
rat the precision of the top 1% was 0.24–0.34 fine-tuned against 0.42–0.58 with
the Borzoi trunk. What limits open chromatin is §5 and §6, not the read-out.

**Consequence.** `bridge finetune` ([methodology.md
§3.2](methodology.md#32-fine-tuning-the-encoder-bridge-finetune)); the reference
detectors `*-generator-ft`. Truncating at layer 13 costs nothing in accuracy and
halves training and scanning.

## 5. Where the vertebrate numbers came from

**Suspicion.** The best first-release detectors joined GENERator with the Borzoi
trunk, and their good numbers were all in vertebrates. Borzoi was trained to
predict thousands of human and mouse CAGE, DNase, ATAC and ChIP tracks. Were the
probes learning anything, or relaying what Borzoi was taught?

**Experiment.** Borzoi's *own predicted tracks* were averaged over each window
and used as a score with **no training at all**: the mean of its 1,276 predicted
CAGE tracks for promoters, of its 906 DNase and ATAC tracks for open chromatin.

| AP at 1% | amniotes held out | zebrafish | fly | *Arabidopsis* |
| --- | --- | --- | --- | --- |
| promoter: Borzoi predicted CAGE, untrained | 0.64–0.78 | 0.16 | 0.02 | 0.02 |
| promoter: trained probe on the Borzoi trunk | 0.66–0.83 | 0.31 | 0.03 | 0.09 |
| open chromatin: predicted DNase+ATAC, untrained | 0.48–0.73 | 0.04 | 0.03 | 0.01 |
| open chromatin: trained probe on the Borzoi trunk | 0.40–0.55 | 0.04 | 0.06 | 0.02 |

(amniotes: human, mouse, rat, dog, macaque, chicken for promoters; human, mouse,
rat for open chromatin.)

**Result.** In amniotes the untrained read-out equals the trained probe; for
open chromatin it exceeds it. Outside amniotes open chromatin is near chance
with both; promoters keep a signal in zebrafish (0.16 and 0.31) and lose it in
fly and *Arabidopsis*. AlphaGenome behaves the same way (mouse open chromatin
0.75; zebrafish 0.05, fly 0.03). Outside human, mouse and rat, the best AP for
open chromatin of any of 40 encoders and combinations was 0.29 in budding yeast,
0.23 in *C. elegans*, 0.13 in zebrafish, 0.11 in *Arabidopsis* and 0.08 in fly;
for enhancers 0.16, 0.11 and 0.03 (*C. elegans*, zebrafish, fly).

**Consequence.** The track-model detectors are tools for mammalian genomes (for
promoters, also birds) and are recommended only there
([reference-detectors.md](reference-detectors.md#which-detector-for-which-genome)).
Human and mouse are not unseen species for them. Elsewhere a detector has to
stand on a language model and on related training species.

## 6. The training species had no relatives of the target

**Suspicion.** The open-chromatin panel was human, mouse, rat, zebrafish, fly,
*C. elegans*, yeast and *Arabidopsis*: for most held-out species the nearest
training species is hundreds of millions of years away. Perhaps nothing
transfers because nothing is near.

**Experiment.** Open-chromatin tables were built for four grasses (maize,
sorghum, *Setaria italica*, *Brachypodium distachyon*; PlantDeepSEA peaks) with
the definitions of the other species. Each grass was held out and frozen
GENERator probes were trained with and without the other three.

| Held-out grass, AP at 1% (GENERator-v2 1.2B) | maize | sorghum | *Setaria* | *Brachypodium* |
| --- | --- | --- | --- | --- |
| 8 original species (one plant, *Arabidopsis*) | 0.03 | 0.08 | 0.07 | 0.05 |
| + the three other grasses | 0.26 | 0.46 | 0.26 | 0.21 |
| the three other grasses only | 0.37 | 0.48 | 0.37 | 0.14 |

*Arabidopsis*, about 160 million years from the grasses, gained little from them
(0.02 → 0.07); zebrafish and *C. elegans*, which gained no relative, moved by
0.04–0.06.

**Result.** Relatives in the training panel are worth a four- to eight-fold
gain, more than any change of encoder or read-out measured here on a frozen
model, and three relatives alone do about as well as the whole panel (better for
two grasses, worse for one).

**Consequence.** The grass tables are part of the reference data, and the
shipped `open_chromatin-generator-ft` is trained with them (the other shipped
open-chromatin detectors keep their original eight species). For a new genome
the first question is which training species are related to it; if a relative
has labelled elements, training with them (`bridge train`, `bridge finetune`) is
the most effective thing a user can do.

## 7. A few labels from the target species

**Suspicion.** GENEB's few-shot results show that probes trained on ten examples
lose about half their accuracy — but it trains each probe from nothing. A user
of BRIDGE-LM starts with a transferred detector.

**Experiment.** 22 cases: a GENERator+Borzoi probe for promoters (held out in
turn: honeybee, fly, mouse, zebrafish, *Arabidopsis*, maize, budding yeast,
*Plasmodium*), open chromatin (zebrafish, fly, mouse, *C. elegans*,
*Arabidopsis*, budding yeast) and enhancers (zebrafish, mouse, fly, *C.
elegans*), and a GENERator-3B probe for promoters (honeybee, fly, *Arabidopsis*,
maize). In each, half of the held-out species' windows were set aside as the
test set; from the other half, *k* positive and 3*k* background windows were
drawn three times, and the transferred probe was adjusted to each draw
([methodology.md
§3.3](methodology.md#33-adapting-a-detector-to-your-species-bridge-train---start-from)).
A case's result is the mean AP of its three draws; a change within ±0.005 counts
as "same".

| Labelled elements | change in AP, median (range) | better / same / worse | adjusted at least as good as a fresh probe |
| --- | --- | --- | --- |
| 8 | +0.00 (−0.13 to +0.14) | 10 / 10 / 2 | 19 of 22 |
| 32 | +0.05 (−0.00 to +0.22) | 19 / 3 / 0 | 14 of 22 |
| 128 | +0.12 (−0.01 to +0.38) | 21 / 0 / 1 | 16 of 22 |

Examples at 0 → 32 → 128 elements: honeybee promoters 0.10 → 0.30 → 0.45, maize
promoters 0.22 → 0.27 → 0.42, zebrafish open chromatin 0.09 → 0.25 → 0.33.

**Consequence.** `bridge train --start-from DETECTOR`, with a warning below 30
positive examples.

## 8. What was tried and did not help

| Idea | Result | Verdict |
| --- | --- | --- |
| a one-hidden-layer network instead of the linear probe (GENERator+Borzoi) | mean precision of the top 1%: promoter 0.38 → 0.42, open chromatin 0.24 → 0.29, enhancer 0.23 → 0.22; AUROC fell in the most distant species (honeybee 0.79 → 0.64) | within the uncertainty of that figure (§9); not adopted |
| half the training windows (same detector and metric) | promoter 0.38 → 0.36, open chromatin 0.24 → 0.25 | halving changed little; more windows than the benchmark has were not tried |
| Borzoi's predicted tracks, or its penultimate layer, as probe features | promoter AP at 1%, mean of 15 species: 0.33 vs 0.34 for the trunk; joined with GENERator 0.38 vs 0.40 | no gain over the trunk embedding |
| a convolutional network trained from nothing | §4: promoter AP 0.58 / 0.03 / 0.02 in mouse / *Arabidopsis* / fly | pre-training is what transfers |
| a larger language model (GENERator-v2 3B) | promoter AP, mean of 15 species: 0.33 vs 0.32; better in plants (0.31 vs 0.24), no better elsewhere | kept as an encoder, not shipped |
| Evo 2 7B, alone or joined | promoter AP: 0.25 alone; joining it to GENERator-3B changed 0.33 to 0.32 | no gain |
| AlphaGenome instead of Borzoi | mammal chromatin higher (mouse open chromatin AP 0.79 vs 0.68, each joined with GENERator), same collapse outside amniotes | available as an encoder; weights are non-commercial |
| reading Nucleotide Transformer at other layers | §3: promoter AP within 0.02 | no gain |
| other language models: Omni-DNA 1B (causal, multi-species), GENA-LM large T2T (bidirectional, human) | AP for promoter / open chromatin / enhancer: 0.27 / 0.12 / 0.07 and 0.24 / 0.09 / 0.06, against 0.32 / 0.12 / 0.08 for GENERator at its final layer; joining Omni-DNA to GENERator at layer 13 gave 0.41 (0.46 without) | added as encoders ([encoders.md](encoders.md#encoders-added-after-the-first-comparison)); not shipped |
| LucaOne (nucleic acids and proteins, 1.8B) | 4.5 windows per second on an A10G; embedding the benchmark would have taken six hours | validated as an encoder, not benchmarked |
| a plant-only language model (PlantCaduceus) for plants | frozen, it matched the fine-tuned GENERator on grasses ([encoders.md](encoders.md#taxon-matched-pre-training)); it needs a CUDA-only package and scans at a third of the speed | a real gain for plants, available as an encoder; no detector shipped |

**Combining detectors after training.** The joined encoders of the package
combine two representations under one probe. Ways of combining finished probes
were tried as well, each scored on a held-out species without labels from it
(ranks among the species' own windows; fixed recipe, mean AP at 1%):

| Combination | promoter (15) | open chromatin (8) | enhancer (6) |
| --- | --- | --- | --- |
| best single probe: GENERator at layer 13 for promoters, AlphaGenome otherwise | 0.46 | 0.28 | 0.29 |
| one probe on GENERator (layer 13) joined with AlphaGenome | 0.47 | 0.32 | 0.28 |
| mean rank of three probes: GENERator, Borzoi, AlphaGenome | 0.44 | 0.27 | 0.26 |
| mean rank of 11 probes | 0.35 | 0.20 | 0.17 |
| 11 probes weighted by their agreement with each other (Parisi et al., *PNAS* 2014) | 0.33 | 0.19 | 0.16 |

Averaging helps only where every part carries signal. For promoters the
three-probe mean beat its best part in human (0.66 → 0.71), rat (0.83 → 0.85)
and zebrafish (0.62 → 0.68), and fell below it where the track models are at
chance (*Arabidopsis* 0.54 → 0.43, fly 0.17 → 0.09). Weights estimated from
agreement were nearly uniform and highest for weak probes, which agree with each
other: agreement did not identify the competent model. Which model to trust in a
new genome is therefore decided by clade
([reference-detectors.md](reference-detectors.md#which-detector-for-which-genome)),
and the one combination that ships is the joined encoder.

**The fine-tuned model combined with track models.** The scores of the
fine-tuned folds were averaged by rank with Borzoi and AlphaGenome probes (fixed
recipe) on each held-out species. Precision of the top 1%, mean of the species
in a row:

| Held-out species | fine-tuned GENERator | AlphaGenome probe | fine-tuned with AlphaGenome | fine-tuned with Borzoi and AlphaGenome |
| --- | --- | --- | --- | --- |
| promoter: human, mouse, rat | 0.70 | 0.70 | 0.78 | 0.76 |
| promoter: macaque, dog, chicken, zebrafish | 0.75 | 0.59 | 0.72 | 0.67 |
| promoter: eight non-vertebrates | 0.36 | 0.09 | 0.27 | 0.22 |
| open chromatin: human, mouse | 0.29 | 0.66 | 0.54 | 0.57 |
| open chromatin: rat | 0.27 | 0.39 | 0.43 | 0.47 |
| open chromatin: five non-mammals | 0.24 | 0.08 | 0.18 | 0.16 |
| enhancer: human, mouse | 0.24 | 0.55 | 0.47 | 0.50 |
| enhancer: rat | 0.23 | 0.42 | 0.41 | 0.46 |
| enhancer: three non-mammals | 0.16 | 0.05 | 0.14 | 0.11 |

Differences were tested by resampling the windows of a species, the same
windows for both detectors (95% intervals). Averaging the fine-tuned model
with the AlphaGenome probe raised promoter precision in human, mouse and rat
together by 0.08 (0.01 to 0.13; no single species resolved) and lowered it in
the other twelve by 0.07 (0.04 to 0.10). For rat chromatin, the one mammal the
track models never saw, the three-way average led the best single detector by
0.05 (−0.07 to 0.12), which is not resolved. Outside mammals the average was
below the fine-tuned model alone by 0.08 for open chromatin (0.06 to 0.11). On
held-out grasses, where both models carry signal, a probe on PlantCaduceus
alone reached 0.34–0.53, joined with GENERator 0.27–0.53, averaged with a
GENERator probe 0.27–0.49 (not resampled). No averaged detector ships.

**What this does and does not show.** The tests cover equal-weight averages of
ranks, weights from agreement, and one probe on joined representations. As an
upper bound on any weighted average of two detectors, the weight was also chosen
for each species with that species' own labels: mean AP rose from 0.53 to 0.56
for promoters, from 0.36 to 0.38 for open chromatin with AlphaGenome (0.31 to
0.36 with Borzoi), from 0.33 to 0.35 for enhancers (0.25 to 0.31 with Borzoi),
and by at most 0.01 on the grasses. Averaging scores therefore has a few
hundredths to give at best, even with ideal weights. Not tested: fine-tuning one
model with another model's representation as a second input, training models on
each other's confident calls in the target genome, and combining at the level of
called regions. The result is about these averaging methods, not about whether
the models hold complementary information.

## 9. What the evaluation hid

1. **AUROC flatters at genomic prevalence.** The first-release promoter
   detectors had a mean AUROC of 0.93 over 15 held-out species, and an AP at 1%
   of 0.40. An AUROC of 0.9 says that a random positive outranks a random
   background window nine times in ten. It says nothing about the few
   thousandths of background windows that score highest, and when background is
   99% of the genome those decide how many calls are right.
2. **One prevalence for every genome.** Precision was reported for 1% positive
   windows. Reference promoters cover 0.6% of mouse chromosome 19 but 6% of fly
   chromosome arm 2L and 9% of *Arabidopsis* chromosome 4 (open chromatin: 2%,
   7%, 16%). A figure computed at 1% understates what a scan of a compact genome
   achieves, and a call fraction of 1% there misses most elements by
   construction. Frozen GENERator promoter probes that had never seen the
   species, run with `--call-fraction 0.05`, were right in 75–80% of their calls
   on 6 Mb of *Arabidopsis* chromosome 4 and in 47–59% on 6 Mb of fly 2L. Their
   precision "at 1%" in those two species had been 0.36 and 0.16
   ([scans](reference-detectors.md#scanning-a-chromosome-of-a-held-out-species)).
3. **A handful of background windows.** With 1,500 background windows per
   species, the top-scoring 1% holds between 0 and 6 of them. A "precision of
   the top 1%" of 0.5 and of 0.9 then differ by two or three windows. The metric
   is now reported with its range and with the count it rests on.
4. **Narrow references.** On mouse chromosome 19, 56% of the calls of the Borzoi
   promoter detector matched the EPDnew reference; a further 10% lay at RefSeq
   start sites or ENCODE elements that EPDnew does not list. `bridge
   evaluate-calls --also NAME=BED` reports such tiers instead of counting them
   as plain errors.
5. **Calls in young repeats.** Of the remaining third, three quarters (202
   of 273) lay in L1 elements of the youngest mouse families (L1Md_T, _A,
   _F; median divergence from consensus 3%, against 19% for all repeats on
   the chromosome). With the joined GENERator+Borzoi detector such calls
   were 36–39% of all promoter calls; with GENERator alone, none. The 5′ end
   of a full-length L1 carries a promoter of its own; whether these calls
   are L1 promoters was not tested, and why only the track model makes them
   is not known. Three measurements of leaving such sequence out:
   - *Borzoi promoter detector, calls more than half soft-masked dropped after
     the scan:* 831 → 603 calls, precision 0.56 → 0.76, recall 0.69 → 0.68 (with
     `--call-fraction 0.01`: 0.49 → 0.68, recall 0.73 → 0.72); open chromatin
     0.53 → 0.56, recall 0.49 → 0.45.
   - *k-mer detectors, windows more than half soft-masked skipped in the scan
     (`--max-masked-fraction 0.5`):* promoters on mouse chromosome 19 0.40 →
     0.50 at a recall of 0.53 (with `--call-fraction 0.01`: 0.38 → 0.54, recall
     0.55 → 0.50); rat chromosome 20, 0.20 → 0.24; open chromatin 0.14 → 0.17.
   - *Fine-tuned GENERator detectors, same option, a quarter of mouse chromosome
     19:* no consistent effect (promoters 0.34 → 0.38 with `--call-fraction
     0.01` but 0.77 → 0.68 with the stored threshold; open chromatin 0.54 → 0.51
     and 0.49 → 0.42). These detectors do not make the L1 calls in the first
     place.
6. **Thresholds from another genome.** On fly chromosome arm 2L the stored
   threshold of a k-mer promoter detector trained without fly produced 2,386
   calls that merged over most of the arm (base-pair precision 0.06, median
   boundary error 6.8 kb); the stored thresholds of GENERator open-chromatin
   probes called 36–49% of a 6 Mb region of the same arm. Every scan now reports
   the fraction of sequence called and warns above 25%.
7. **No comparison with a gene annotation.** Calls of 250 bp either side of
   every annotated transcript start (RefSeq for mouse and fly, TAIR10.1 for
   *Arabidopsis*) were scored on the scanned regions like detector calls.
   Precision / recall by element:

   | Region, feature | Annotated starts | Detector | Detector calls away from annotated starts |
   | --- | --- | --- | --- |
   | mouse chr19, promoters | 0.74 / 0.80 | 0.77 / 0.53 (fine-tuned) | 12 calls, none right |
   | fly 2L, promoters | 0.82 / 1.00 | 0.49 / 0.73 (fine-tuned, 10% called) | 561 calls, none right |
   | *Arabidopsis* chr4, promoters | 0.65 / 0.92 | 0.71 / 0.79 (fine-tuned, 10% called) | 207 calls, 0.06 / 0.01 |
   | mouse chr19, open chromatin | 0.63 / 0.09 | 0.65 / 0.47 (GENERator+Borzoi) | 381 calls, 0.61 / 0.37 |
   | fly 2L, open chromatin | 0.48 / 0.35 | 0.57 / 0.22 (fine-tuned, 5% called) | 442 calls, 0.52 / 0.15 |
   | *Arabidopsis* chr4, open chromatin | 0.62 / 0.46 | 0.80 / 0.22 (fine-tuned, 5% called) | 165 calls, 0.77 / 0.05 |

   For promoters the detector rediscovers annotated gene starts with lower
   recall. EPDnew lists only promoters of annotated genes, so this reference
   cannot credit a promoter the annotation misses, and these annotations rest
   on transcript data that a new genome lacks; gene models predicted from
   sequence were not compared. For open chromatin the detector adds regions
   away from gene starts in mouse and few in the two compact genomes. In mouse,
   CpG islands alone gave 0.61 / 0.46 for promoters. Conserved elements
   (phastCons) taken whole as calls gave a precision of 0.01–0.09; they include
   coding exons, so that is a crude use and not a test of conservation.
8. **Sampling noise of the ranking test.** Resampling the windows of each
   held-out species (fine-tuned folds) gave 95% intervals for the precision of
   the top 1% with a median width of 0.16 for promoters, 0.13 for open
   chromatin and 0.10 for enhancers. For the difference between two detectors
   on the same resampled windows the median width was about 0.2 for promoters
   and 0.12–0.16 for the other two, so a difference on one species is resolved
   only above roughly 0.06–0.10. Windows were resampled singly, and each fold was
   trained once, so dependence between windows and variation between training
   runs are not included.

## 10. The enhancer detectors do not separate enhancers from other open chromatin

**Suspicion.** The enhancer detector's calls looked like the open-chromatin
detector's calls.

**Experiment.** (a) Probes were trained to separate enhancer windows from *other
open chromatin* instead of from background. (b) On a quarter of mouse chromosome
19, the enhancer detector was compared with "open-chromatin calls that are not
promoter calls".

**Result.** (a) AUROC 0.65 on held-out species (0.46–0.76; 0.64 with
promoter-proximal windows removed): these probes, on 500 bp, barely read the
H3K27ac-based definition. Longer windows and fine-tuning for this contrast were
not tried. (b) Against the enhancer reference, the enhancer detector had a
precision of 0.20 at a recall of 0.54; open-chromatin calls away from promoter
calls 0.24 at the same recall (with `--call-fraction`: 0.25 vs 0.32 at a recall
of 0.35).

**Consequence.** The enhancer detectors remain for comparison. The recommended
way to obtain candidate enhancers is to call open chromatin and promoters and
subtract ([usage.md](usage.md#candidate-enhancers)) — a heuristic that did no
worse than the detector on one mouse region, against an annotation that is
itself not a test of enhancer activity.

## 11. What GENEB shows, what it does not, and what was taken from it

GENEB (Ledneva et al., 2026) probes 40 frozen DNA models on 100 tasks. It was
the reason for the first release's design, and a closer reading was the source
of several experiments above.

**What it shows, and BRIDGE-LM confirms on its own data**

- *No model wins everywhere; the feature decides.* GENEB scores tasks by the
  Matthews correlation coefficient (MCC: 1 is perfect, 0 is no better than
  chance; it is not a precision). Generative multi-species language models lead
  on promoters (GENERator-3B 0.774, GENERator-1.2B 0.768), track-trained trunks
  on enhancers and on regulatory tasks (Enformer 0.539 and 0.604). Here:
  GENERator leads for promoters, the track models for mammalian chromatin (§5).
- *What a model was trained on matters more than its size.* GENEB's matched
  pairs favour multi-species over human-only pre-training, most for
  accessibility (+0.076 MCC); plant models beat human models on plant lncRNA
  tasks by 0.18. Here the same holds one level down, for the species of the
  *labels* (§6), and size did not help (§8).
- *Few labels reshuffle everything.* Mean MCC falls from 0.49 to 0.25 with ten
  examples. Here: do not train from nothing on few labels; adjust a transferred
  detector (§7).

**What it does not show**

- *Not transfer between species.* Every GENEB probe is trained and tested within
  one task; "transfer" there means from pre-training to a labelled task. A probe
  trained on 14 species and applied to a 15th is a different and harder problem,
  and the one measured here.
- *Not a scan.* MCC on curated, mostly balanced examples says nothing about
  precision when 1% of windows are positive (§9).
- *Not these checkpoints.* Its "Evo" is Evo-1 (prokaryotic), not Evo 2; NT v2
  500M, Borzoi and AlphaGenome are absent; its GENA-LM-Large-T2T is a human
  model, though the paper groups it with multi-species ones.
- *Not a fixed protocol.* Layer, truncation, strand handling, the probe's
  penalty and the decision threshold are unspecified, and its own appendix shows
  rankings shifting with the penalty (rank correlation down to 0.44 between
  penalties with full data). The first release called its protocol "GENEB's"; it
  agrees in mean pooling, frozen encoders and logistic regression, no further.
- *Not fine-tuning, and not pooling.* Both are named by the authors as untested.
  They are the two largest effects measured here (§3, §4).

**What was taken from it:** select by feature and clade, not by leaderboard
rank; test layer and pooling; test taxon-matched training; measure adaptation
from few labels; integrate the models it ranks high that the package lacked
(§8).

## 12. What remains unexplained

Stated so that they are not mistaken for results:

- why reading GENERator at the last token of a middle layer helps (§3);
- what the young-L1 promoter calls of the track models are (§9);
- why fine-tuning lifts promoters far more than open chromatin (§4) — one
  reading is that a promoter is defined by sequence at the window's centre
  whereas accessibility in a profiled tissue is not, but this was not tested.
