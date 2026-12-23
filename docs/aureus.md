# Fourth species: oxacillin in *Staphylococcus aureus*

This is the first run in the project whose purpose was to succeed.

The three before it ended the same way. The model predicted well, and the
curated determinant list did not explain how: 2 of the top 50 features on the
list for *K. pneumoniae*, a list so badly specified for *E. coli* that it put
`acrF` in 687 of 717 genomes and scored AUROC 0.5, and 1 of the top 50 for
*P. aeruginosa*, where the best single predictor of a carbapenem phenotype
turned out to be a fluoroquinolone mutation.

Three observations of "mechanism not found", and nothing measured that
separated two explanations of them:

* **(a)** the collections genuinely had no strong causal feature in the matrix,
  which is what each write-up concluded, or
* **(b)** the pipeline systematically fails to surface causal features, in
  which case every one of those conclusions is an artefact of my own tooling.

A run whose answer is known in advance separates them. Oxacillin resistance in
*S. aureus* is as close to a single-gene phenotype as clinical AMR gets: `mecA`,
carried on the SCC*mec* cassette, encodes PBP2a, an alternative
penicillin-binding protein with low β-lactam affinity. It is also the feature
type this pipeline handles best — a gene that is either present or absent,
reported directly by AMRFinderPlus, needing no variant calling and no
regulatory inference.

The predictions were written into `config.aureus.yaml` before the run and are
scored at the end of this document.

## The collection

Oxacillin is the best-covered β-lactam for this taxon: 50,536 AMR rows against
methicillin's 42,120 and cefoxitin's 26,243. Those rows touch 24,381 genomes and
resolve to **23,967 with an unambiguous label** — 12,658 R / 11,309 S, a 52.8%
resistance rate and the most balanced of the four collections.

**414 genomes were dropped for contradicting themselves**, four times the rate
seen in *E. coli* (102) or *P. aeruginosa* (100). Oxacillin is a drug where disc
diffusion, broth microdilution and the cefoxitin surrogate disagree at the
breakpoint, so some of that is method rather than transcription error. It is
reported, not overridden.

750 genomes were sampled 375/375 and **715 passed QC** — a 95.3% pass rate
against *P. aeruginosa*'s 87.2%.

| Reason | Genomes |
|---|---|
| contamination > 5.0 | 19 |
| n50 < 20000 | 16 |
| length < 2.5 Mb | 9 |
| contigs > 500 | 6 |
| completeness < 95.0 | 3 |
| length > 3.2 Mb | 3 |

Contamination is again the largest single filter, which the profile had
predicted would be nearly inert here: only 79 of a 300-genome sample carried a
`checkm_contamination` value at all, and `apply_filters` skips the test when the
field is missing. Both things are true — roughly three quarters of the
collection went unscreened, and the quarter that was screened supplied the most
rejections.

The surviving collection is 352 S / 363 R (50.8% resistant) over **242
features** (210 `amr_gene`, 32 `mut_burden`). That is a third of
*P. aeruginosa*'s 745: organism gating removes the intrinsic staphylococcal
genes, and *S. aureus* simply carries fewer acquired determinants in
AMRFinderPlus's accounting.

## Population structure, measured before anything was fitted

The profile predicted that *S. aureus*, being young and clonal, would have a
median pairwise Mash distance *below* the 0.005 clustering threshold, collapsing
the species into a few giant clusters and making every grouped number
meaningless. **That was wrong, and wrong in an informative way.**

| | *K. pneumoniae* | *E. coli* | *P. aeruginosa* | *S. aureus* |
|---|---|---|---|---|
| Median Mash distance | 0.0119 | 0.0245 | 0.0104 | **0.0150** |
| p1 | 0.0020 | 0.0021 | 0.0029 | **0.0007** |
| p25 / p75 | 0.0110 / 0.0128 | 0.0175 / 0.0320 | 0.0085 / 0.0136 | **0.0099 / 0.0189** |
| p99 | 0.0527 | 0.0363 | 0.0210 | 0.0230 |
| Pairs below 0.005 | 4.68% | 2.64% | 1.71% | **8.39%** |
| Clusters | 206 | 277 | 204 | **48** |
| Singletons | 135 | 213 | 128 | **14** |
| Largest cluster | 107 (15.1%) | 77 (10.7%) | 39 (6.0%) | **112 (15.7%)** |

The median came out at 0.0150, *higher* than two of the three Gram-negatives.
What is distinctive is not the centre of the distribution but its left tail: p1
is 0.0007, a quarter of *P. aeruginosa*'s, and **8.39% of all pairs sit below
the threshold** against 1.71%. That is what clonality looks like measured this
way — within a clonal complex genomes are near-identical, between complexes they
are as far apart as any other species' lineages. A single median hides it; the
tail does not.

The clustering did partly collapse, to **48 clusters** rather than ~200, with 15
of them holding 10 or more genomes. That is fewer groups than any previous run
but still enough for five-fold grouped folds to hold out genuine lineage
diversity, so the threshold was **left at 0.005**, unchanged for the fourth run.
It was not retuned to produce a number.

Lineage identity alone, as one-hot cluster indicators:

| | *K. pneumoniae* | *E. coli* | *P. aeruginosa* | *S. aureus* |
|---|---|---|---|---|
| Lineage-only, random folds | 0.9084 | 0.9070 | 0.8232 | **0.8800** |
| Lineage-only, grouped folds | 0.5000 | 0.5000 | 0.5000 | **0.5000** |
| Cramér's V, lineage vs phenotype | 0.850 | 0.948 | 0.791 | **0.718** |

0.88 is the ceiling on what a model could harvest from population structure
under random folds, and 0.5 is what remains once a test genome's clade is absent
from training — as always, exactly chance, because an unseen cluster indicator
is a column of zeros.

## The result

| Model | Random | Grouped | Optimism |
|---|---|---|---|
| Logistic regression, oxacillin | 0.9963 | **0.9525** | 0.0438 |
| Gradient boosting, oxacillin | 0.9972 | **0.9444** | 0.0528 |

Clinical error rates under grouped folds: logistic regression VME 10.42% ±
12.82, ME 7.71% ± 8.33; gradient boosting VME 6.00% ± 11.09, ME 8.00% ± 8.07.
Under random folds the same gradient boosting model reports VME 0.55% — this is
the first run where random CV produces a number that looks clinically
deployable, and the gap to 6.00% is the whole argument of this project in one
pair of figures.

Logistic regression took 0.9 s to the boosting model's 87.7 s and scored higher
under grouped folds.

## What the model actually used

`mecA` is the top feature by a distance nothing else in this project comes
close to:

| Feature | Coefficient | Direction |
|---|---|---|
| `amr_gene:mecA` | **15.80** | resistance |
| `amr_gene:sej` | 5.09 | susceptibility |
| `amr_gene:glpT_V213I` | 4.77 | susceptibility |
| `amr_gene:splE` | 3.84 | susceptibility |
| `amr_gene:seu` | 3.82 | susceptibility |
| `amr_gene:mprF_L826F` | 3.63 | susceptibility |

The coefficient on `mecA` is **3.1 times** the next feature's. In the previous
three runs no causal determinant reached the top of this table at all.

What sits below it is worth reading too: `sej`, `seu`, `sel26`, `selX` and `seb`
are staphylococcal enterotoxins, and `splE` a serine protease. None has anything
to do with β-lactams. They are virulence genes carried on pathogenicity islands
and prophages characteristic of particular clonal complexes — lineage markers,
pointing at susceptibility, which is what a marker of a non-MRSA clonal complex
should do. The model is using `mecA` for the mechanism and the enterotoxin
profile for the background.

### The carriage measurement, made before the baseline was quoted

| Marker | Carriers | Share | PPV | R-rate in non-carriers |
|---|---|---|---|---|
| `mecA` | 393 | 55.0% | **0.9211** | **0.0031** |
| `mecC` (matched `mecC2`) | 5 | 0.7% | 0.2000 | 0.5099 |
| `mecB`, `mecD` | absent from matrix | | | |
| Any of the four | 397 | 55.5% | 0.9118 | 0.0031 |

The decisive number is the last column of the first row. **Among the 322
genomes without `mecA`, the resistance rate is 0.31% — one genome.** The rule
"resistant if `mecA` present" has sensitivity 0.9972 and specificity 0.9006.

`mecC` is the one entry that hurt: it matched `mecC2`, found 5 genomes, and 4 of
them are susceptible, which is why the four-gene rule's PPV (0.9118) is below
`mecA`'s alone (0.9211). The list is left as it was written. Tightening it to
`mecA` after seeing the carriage table would be fitting the determinant list to
the answer, which is the habit this project is supposed to be breaking.

### The baseline, which worked

| | AUROC | Sensitivity | Specificity |
|---|---|---|---|
| `known_genes` rule, random folds | 0.9488 ± 0.0284 | 0.997 | 0.900 |
| `known_genes` rule, grouped folds | **0.9508 ± 0.0414** | 0.996 | 0.905 |
| Majority class, either scheme | 0.5000 | — | — |

Four gene names and one `if` statement reach **0.9508** under
leave-one-cluster-out, against the gradient boosting model's 0.9444 and the
logistic regression's 0.9525.

**The baseline beats the gradient boosting model.** 87.7 seconds of nested
cross-validation over 242 features, and a rule that fits in a sentence does
better on held-out lineages. Set against the previous three runs, where the same
baseline scored 0.717, 0.5 and worse than useless, that is the clearest possible
answer to explanation (b): the pipeline surfaces a causal mechanism when there
is one to surface. The earlier conclusions stand.

### Ablation: what happens when the cause is available

Run three found that 24 fluoroquinolone features alone reached 97% of the full
model's grouped AUROC on a carbapenem phenotype, and that removing them cost
almost nothing — a confounder doing the work because nothing better was on
offer. The same ablation here, now a pipeline stage rather than a script run by
hand, asks what happens when something better *is* on offer.

| Arm | Features | Random | Grouped |
|---|---|---|---|
| full | 242 | 0.9965 | **0.9642** |
| minus fluoroquinolone | 217 | 0.9973 | **0.9669** |
| only fluoroquinolone | 25 | 0.7997 | **0.7812** |

Removing all 25 fluoroquinolone features **improves** the grouped score by
0.0027. The off-target class alone reaches 0.7812, 81% of the full model.

| | *P. aeruginosa* (meropenem) | *S. aureus* (oxacillin) |
|---|---|---|
| Off-target class alone, grouped | 0.9159 | 0.7812 |
| Full model, grouped | 0.9437 | 0.9642 |
| Off-target as share of full | **97%** | **81%** |
| Cost of removing the class | +0.0040 | **−0.0027** |

The confounder is present in both collections — MRSA clonal complexes are
ciprofloxacin-resistant, and `mut_burden:qrdr>=1` does carry a positive
coefficient here. It is simply not needed. **Offered both a cause and a
confounder, the model takes the cause.** That is the thing run three could not
establish, because run three had no cause to offer.

## The predictions, scored

| Prediction | Measured | |
|---|---|---|
| Grouped AUROC (gradient boosting) > 0.95 | 0.9444 | ✗ (logistic regression: 0.9525 ✓) |
| `known_genes` baseline > 0.93 | 0.9508 | ✓ |
| Baseline-to-full-model gap < 0.03 | 0.0064 | ✓ |
| > 10% of top 50 on the curated list | 2% | ✗ — unachievable, see below |
| Optimism < 0.02 | 0.0528 | ✗ |

Two of five, and the two failures say different things.

**The fourth prediction was impossible to satisfy as written.** The
`known_genes` list has four entries and only two of them (`mecA`, `mecC2`) occur
in the collection at all, so the greatest achievable overlap with a top-50 table
is 4%, below the 10% threshold I set. The concordance figure of 2% is a
statement about list length, not about the model: the one list entry that *does*
appear is ranked first out of 242 features. Writing a threshold that the
experiment's own design forbids is a straightforward mistake, and the right
version of that prediction is about the rank of the determinant, not the count.

**The fifth failed for the reason recorded in advance as the shaky one.** The
profile said: `mecA` is both causal and lineage-bound, because MRSA spreads as a
few successful lineages rather than by cassette transfer between unrelated
backgrounds, so grouping may remove signal that is genuinely mechanistic, and a
large optimism gap should be read as "grouped CV penalised a real cause for
travelling with its lineage" rather than as leakage. Measured: 0.0528, the
largest gap of any run in the project, on the run with by far the strongest
causal feature.

That is worth stating plainly, because it cuts against the easy reading of this
project's own headline. **Optimism is not a purity score.** A large gap means a
model's random-fold number does not survive unseen lineages; it does not
distinguish a model leaning on lineage identity from a model leaning on a real
determinant that happens to be lineage-distributed. Run three had a small gap
(0.0314) and a confounded model. Run four has the largest gap in the project and
the most mechanistically sound model in it. The gap measures transportability,
and nothing else.

## What this run got wrong

Two errors, one of them caught only by the artefacts.

**The topoisomerase gene names.** The `qrdr` burden group was inherited as
`[gyrA, parC, parE]` and I rewrote it to `[gyrA, grlA, grlB]`, on the correct
observation that the staphylococcal literature calls the topoisomerase IV
subunits grlA and grlB. AMRFinderPlus database 2026-10-29.1 does not use those
symbols: it reports `parC_S80F`, `parE_D432N` and so on for *S. aureus*, the
same symbols as for the Gram-negatives. The rewritten group therefore named two
genes the database never emits, collapsed to `gyrA` alone, and
`mutation_burden_matrix` dropped `qrdr>=1` and `qrdr>=2` from the matrix for
exactly duplicating `gyrA>=1` and `gyrA>=2`.

This is the *E. coli* organism-name error again — reasoning from what the
species is called rather than from what the tool accepts — and it is the second
time in this project that the fix was to go and read the database. The
consequence was measurable: the first ablation removed 7 features instead of 25,
missing the `parC` and `parE` substitutions and all three genes' burden columns,
and understated the off-target class by a factor of three. The run was redone
from `build_matrices` with the group restored; the earlier report directory is
not in this repository.

No test over the configuration could have caught it. `parC` is a well-formed
gene name and only the species says it is the wrong one, so
`tests/test_ablation.py` documents this as the limit of what it checks and the
guard lives against the run's artefacts instead.

**A prediction that could not be met.** Described above.

One thing the profile got right for the wrong reason: it warned that `norA`
should stay out of the ablation because it is intrinsic and present in every
genome. AMRFinderPlus reports no `norA` at all under organism gating, so the
precaution was unnecessary — but it cost nothing, which is the correct trade for
a list whose failure mode is `acrF`.

## Cost

| | *K. pneumoniae* | *P. aeruginosa* | *S. aureus* |
|---|---|---|---|
| Genomes annotated | 708 | 654 | 715 |
| Median assembly | 5.5 Mb | 6.7 Mb | 2.8 Mb |
| Wall clock | ~2 h | 4 h 04 m | **1 h 04 m** |

Genome size drives annotation time almost linearly, and at 2.8 Mb this was the
cheapest real run in the project despite having the most genomes. Re-running
from `build_matrices` after the gene-name fix took under three minutes, because
annotation and the Mash sketches are cached: the expensive half of the pipeline
did not need to know that the feature configuration had changed.
