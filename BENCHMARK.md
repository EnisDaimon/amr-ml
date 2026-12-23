# Benchmark

## Real data: 708 *K. pneumoniae* genomes

The whole pipeline, run end to end on real BV-BRC assemblies: 708 genomes
(365 R / 343 S), 206 lineage clusters, 527 features — 505 curated AMR
determinants plus 22 mutation-burden thresholds — ciprofloxacin.

| Model | Random K-fold | Phylogeny-aware | Optimism |
|---|---|---|---|
| Gradient boosting | 0.9730 ± 0.014 | 0.8994 ± 0.126 | 0.074 |
| Logistic regression | 0.9689 ± 0.018 | **0.9143 ± 0.110** | 0.055 |
| `known_genes` baseline | 0.5175 | 0.5173 | — |
| `majority` baseline | 0.5000 | 0.5000 | — |
| Lineage identity alone | 0.9084 | 0.5000 | 0.408 |

Read the table from the bottom up. **Lineage identity alone scores 0.908 under
random folds** — no genes, no k-mers, nothing biological, just a one-hot
indicator of which clonal cluster a genome belongs to. Any random-CV number
below that is worth nothing, and the gradient boosting model's 0.973 is worth
only what it adds on top.

Grouping the folds by lineage settles it: the gene-based model holds at 0.90–0.91
while the lineage-only model falls to chance. Curated determinants transfer
across lineages; clone membership does not. The optimism gap for the real model
is 0.055–0.074, far smaller than the 0.408 the lineage baseline suggested was
available — but the standard deviation across grouped folds is 0.11–0.13 against
0.014–0.018 under random folds, so a single grouped estimate is much less
stable than the random one looks.

Two findings worth the run on their own:

- **The largest coefficient is `parC_S80I`** — the canonical
  quinolone-resistance-determining-region substitution. Alone it gives 88%
  sensitivity and 86% specificity. Below it sit the `gyrA>=1` and `parC>=1`
  mutation-burden thresholds, and then `dfrA14`, `aac(6')-Ib-cr5` (a real
  mechanism), `mph(A)` and `blaCTX-M-15` — mostly co-carriage markers with no
  quinolone role. 10 of the top 50 features match a curated mechanism.
- **The `known_genes` baseline fails on this organism**, at 0.517 with 3%
  specificity, because *oqxAB* is intrinsic to *K. pneumoniae* and present in
  567 of 708 genomes. A presence/absence rule over a curated list cannot tell an
  intrinsic pump from an acquired one. On simulated data the same baseline looks
  strong (0.855 grouped); here it is a coin flip.

Caveats this run does not clear: one species, one database, curated
determinants and their mutation burden only (no pan-genome, no k-mers — Panaroo
and unitig-counter have no osx-arm64 build), and no geographically held-out
validation set. Full account,
including six bugs the live API exposed and a cluster threshold that silently
disabled the grouped folds, in [`docs/pilot.md`](docs/pilot.md).

## Second drug: levofloxacin on the same genomes

704 of the 708 annotated genomes also carry a levofloxacin phenotype, so the
second drug reuses the assemblies, QC verdicts, AMR hits and Mash distances:
eleven minutes of modelling instead of six hours of annotation. Same genomes
means a difference between the
two columns is a difference between the drugs, not between two samples.

| | Ciprofloxacin | Levofloxacin |
|---|---|---|
| Genomes | 708 (365 R / 343 S) | 704 (293 R / 411 S) |
| Logistic regression, random | 0.9689 | 0.9587 |
| Logistic regression, **phylogeny-aware** | **0.9143** | **0.8927** |
| Gradient boosting, phylogeny-aware | 0.8994 | 0.8878 |
| Optimism, best model | 0.055 | 0.066 |
| Lineage identity alone, random | 0.9084 | 0.9182 |
| `known_genes` baseline | 0.517 | 0.515 |

Levofloxacin is the harder label, and the reason is mechanistically specific:
the two drugs have different breakpoints over the same mutations. Carrying any
QRDR substitution is nearly necessary for levofloxacin resistance (sensitivity
0.983) but much less sufficient (specificity 0.752); for ciprofloxacin the same
rule runs 0.920 / 0.831. Before the mutation-burden features existed, the
levofloxacin model answered by taking the whole QRDR panel — *parC* S80I and
E84K, *gyrA* S83I, S83F, D87A, D87N — plus *ramR* variants that are not on the
curated list, while the ciprofloxacin model took `parC_S80I` and spent its
remaining weight on plasmid co-carriage markers (`dfrA14`, `blaCTX-M-15`,
`mph(A)`). Details and the dose-response table in
[`docs/pilot.md`](docs/pilot.md).

### A feature that should have helped and did not

The table above said the models were missing a mutation *count*, so
`features.mutation_burden` was added: point substitutions per gene as ordinal
thresholds (`gyrA>=1`, `gyrA>=2`, `parC>=1`), plus configurable gene groups.
22 features on top of 505.

| Logistic regression, phylogeny-aware | Without burden | With burden |
|---|---|---|
| Ciprofloxacin | 0.9241 | 0.9143 |
| Levofloxacin | 0.8907 | 0.8927 |

Paired per fold the change is −0.010 and +0.002, against a fold-to-fold standard
deviation of 0.11 in the metric itself. The thresholds are not noise —
`gyrA>=1` is the largest coefficient in the levofloxacin model — they are
redundant: a penalised linear model over individual substitution indicators
already sums them, and a weighted sum of indicators is a count in all but name.
The numbers in the tables above are the with-burden run, which is what the
committed reports contain.

Reports and figures, committed verbatim:
[`docs/pilot-report/`](docs/pilot-report/report.md) (ciprofloxacin) and
[`docs/levo-report/`](docs/levo-report/report.md) (levofloxacin).

**Cost.** 750 genomes downloaded in ~30 min (3.9 GB), MinHash sketching of 708
assemblies on 5 workers, 708 AMRFinderPlus runs in 5h 46m on 8 cores
(2 threads × 4 concurrent, so ~46 CPU-hours, ~4 CPU-minutes a genome), nested CV
11 min. Apple silicon, 16 GB.


## Second species: 717 *E. coli* genomes

Everything above is one species. The claim that random CV is optimistic because
its folds leak lineages is a claim about population structure, not about
*K. pneumoniae*, so it was worth nothing until it was tried elsewhere.
Ciprofloxacin again, same pipeline, same two CV schemes, nothing in the method
changed:

| Model | Random | Phylogeny-aware | Optimism |
|---|---|---|---|
| Gradient boosting, E. coli | 0.9949 | 0.9930 | 0.0019 |
| Logistic regression, E. coli | 0.9938 | 0.9910 | 0.0028 |

Against 0.074 and 0.055 on *K. pneumoniae*. The expectation was that the gap
would **widen** — E. coli's phylogroups are deeper splits and the dominant
fluoroquinolone-resistant clone ST131 sits inside B2 — and instead it nearly
disappeared. The prediction was wrong, and how it was wrong is the finding.

It is not that this collection is less confounded. It is confounded to three
decimal places as hard:

| | *K. pneumoniae* | *E. coli* |
|---|---|---|
| Lineage identity alone, random folds | 0.9084 | 0.9070 |
| Lineage identity alone, grouped folds | 0.5000 | 0.5000 |
| Median pairwise Mash distance | 0.0119 | 0.0245 |
| Clusters / singletons | 206 / 135 | 277 / 213 |

0.907 against 0.908: the leak path is exactly as wide. The clusters say it
plainly — the 77-genome cluster is 94.8% resistant, the 60-genome cluster is 0%.

The model could have scored 0.907 by memorising lineage and did not, because it
had something better. Two features carry the signal and 613 carry
floating-point noise; `gyrA` S83L alone, as a one-feature rule, gets 94.3%
accuracy, and of the 322 genomes without it exactly **one** is resistant. A
directly measured, near-deterministic causal feature transfers across lineages,
so fold construction stops mattering.

Which sharpens the claim rather than softening it. The *opportunity* to cheat is
a property of the collection and is identical in both species; whether a model
*takes* it depends on whether a strong causal feature is in the matrix, and you
cannot know which case you are in beforehand. The lineage-only baseline says
whether the leak path is open; the optimism gap says whether this model walked
down it. Neither number substitutes for the other.

**What this run got wrong.** Its `known_genes` baseline is void, and the
configuration voided it: `interpret.known_genes` was extended with the
`acrAB-tolC` efflux system, and `acrF` turns out to be present in 687 of 717
genomes. "Predict resistant if any known determinant is present" then predicts
resistant for almost everyone — AUROC 0.5, specificity ~0. The number is in
[`docs/ecoli-report/baselines.tsv`](docs/ecoli-report/baselines.tsv) and should
not be quoted.

**Cost.** 2h 18m on 8 cores, 723 steps, no failures; annotation about an hour
against the pilot's 5h 46m. Nested CV 334 s for gradient boosting against
**2.19 s** for logistic regression, which again lands within 0.002 of it.

Two bugs surfaced here that one species had hidden: a phenotype query silently
truncated at 200,000 rows, which E. coli exceeds by 39,000, and StxTyper
dying on a space in the assembly path — a step AMRFinderPlus runs only for
`--organism Escherichia`. Both were invisible on one species and unmissable on
two, which is an argument for a second species independent of anything the
second species said. Full account in [`docs/ecoli.md`](docs/ecoli.md), report in
[`docs/ecoli-report/`](docs/ecoli-report/report.md).

## Third species: 654 *P. aeruginosa* genomes, and the limit of the method

Two species established that grouping folds by lineage is *necessary*. The
third was chosen to test whether it is *sufficient*, on a different family
(not Enterobacterales), a different drug class (a carbapenem, not a
fluoroquinolone) and a resistance architecture that is mostly chromosomal.

`config.pseudomonas.yaml` carries a prediction written before the run: that the
feature matrix would be weak, the model would fall back on lineage, and
optimism would exceed the pilot's 0.074 with grouped AUROC around 0.65-0.75.
It is kept verbatim. All of it was wrong.

| Model | Random folds | Grouped folds | Optimism |
|---|---|---|---|
| Gradient boosting, meropenem | 0.9675 | 0.9361 | 0.0314 |
| Logistic regression, meropenem | 0.9601 | 0.9342 | 0.0259 |

Grouped folds share 0 clusters with their training sets in all five folds;
random folds share 43-50. The population measurement, run before anything was
fitted and with `cluster_threshold` left at 0.005 as in both earlier species:

| | K. pneumoniae | E. coli | P. aeruginosa |
|---|---|---|---|
| Median pairwise Mash distance | 0.0119 | 0.0245 | 0.0104 |
| Pairs below the clustering threshold | 4.68% | 2.64% | 1.71% |
| Clusters | 206 | 277 | 204 |
| Largest cluster | 107 | 77 | 39 |
| Lineage alone, random folds | 0.9084 | 0.9070 | 0.8232 |
| Lineage alone, grouped folds | 0.5000 | 0.5000 | 0.5000 |
| Cramer's V, lineage vs phenotype | 0.850 | 0.948 | 0.791 |

### The finding: a confounder grouped folds cannot see

The strongest single feature in a model predicting **meropenem** resistance is
`gyrA` T83I — a **fluoroquinolone** resistance mutation that cannot affect a
carbapenem by any known mechanism. It outperforms the curated carbapenemase
list on both precision and coverage:

| Marker | Carriers | PPV | Resistance in non-carriers |
|---|---|---|---|
| `gyrA` T83I | 274 (41.9%) | 0.92 | 0.16 |
| Any acquired carbapenemase | 171 (26.1%) | 0.89 | 0.33 |
| `porin_efflux` burden >= 2 | 586 (89.6%) | 0.49 | 0.41 |

Leave-one-cluster-out does not remove it, because it is not lineage-bound: its
274 carriers are spread across 75 of the 204 clusters, and the largest carrier
cluster holds 13% of them. It travels horizontally, so every grouped fold has
carriers on both sides. Ablating all 24 fluoroquinolone features (logistic
regression, no feature screen):

| Arm | Features | Random | Grouped |
|---|---|---|---|
| Full matrix | 745 | 0.9607 | 0.9437 |
| Minus fluoroquinolone | 721 | 0.9515 | 0.9397 |
| Only fluoroquinolone | 24 | 0.9250 | 0.9159 |

Removing them costs 0.004 grouped AUROC; those 24 alone recover 97% of the full
model. The information is redundant because the same strains collect both drug
classes under treatment pressure. This is co-resistance confounding, and
phylogeny-aware CV does nothing about it.

So the three runs say three different things, and all three are needed:
lineage leakage is large in *K. pneumoniae* (0.074), absent in *E. coli*
(0.002) because one causal feature dominates, and moderate in
*P. aeruginosa* (0.031) where a second, undetectable confounder does most of
the work. **A grouped AUROC is a floor on lineage leakage, not a certificate of
mechanism.**

Two configuration choices were vindicated: the contig ceiling stayed at 500
(a fragmented assembly mimics `oprD` disruption) and bare `blaOXA` was excluded
from `known_genes` (`blaOXA-50` is intrinsic to this species, and matching the
prefix would have repeated the E. coli mistake). The `known_genes` baseline is
sound here — highest single-entry carriage 10.1% — and reaches 0.7172 grouped
against the full model's 0.9342; the gap is the chromosomal resistance a
curated gene list cannot see. 483 genomes carry no acquired carbapenemase and
161 of them are resistant.

QC rejected 96 of 750 genomes, nearly three times E. coli's rate, and
contamination (75) rather than fragmentation (52) was the larger filter -
unpredicted, and a check that earned its place. Full account in
[`docs/pseudomonas.md`](docs/pseudomonas.md), report in
[`docs/pseudomonas-report/`](docs/pseudomonas-report/report.md).

## Fourth species: 715 *S. aureus* genomes, and a positive control

Three runs had ended with the model predicting well and the curated determinant
list failing to explain it, and nothing measured separated "there was no causal
feature to find" from "this pipeline cannot find one". Oxacillin in
*S. aureus* separates them: resistance is `mecA`, an acquired gene that is
either present or absent, which is the feature type this pipeline handles best.

| Model | Random | Grouped | Optimism |
|---|---|---|---|
| Logistic regression, oxacillin | 0.9963 | 0.9525 | 0.0438 |
| Gradient boosting, oxacillin | 0.9972 | 0.9444 | 0.0528 |

`mecA` is the top feature at coefficient 15.80, **3.1x the next one** — no
causal determinant had reached the top of that table in the previous three
runs. Carriage, measured before the baseline was quoted: 393 of 715 genomes
(55.0%), PPV 0.9211, and a resistance rate of **0.31%** among the 322 genomes
without it.

So the four-name `known_genes` rule finally works, and does better than that:

| | Grouped AUROC |
|---|---|
| `known_genes` rule (4 gene names, one `if`) | **0.9508** |
| Gradient boosting, 242 features, 87.7 s | 0.9444 |
| Logistic regression, 242 features, 0.9 s | 0.9525 |

Against 0.717, 0.5 and worse-than-useless on the three previous species, that
is the answer to the second explanation: the pipeline surfaces a causal
mechanism when there is one. The earlier conclusions stand.

**The ablation, now a pipeline stage, closes run three's open question.** Run
three found 24 fluoroquinolone features reaching 97% of a carbapenem model's
grouped score. Repeating it where a genuine cause is also available:

| Off-target class ablated | *P. aeruginosa* (meropenem) | *S. aureus* (oxacillin) |
|---|---|---|
| Off-target class alone, grouped | 0.9159 | 0.7812 |
| Full model, grouped | 0.9437 | 0.9642 |
| Off-target as share of full | **97%** | **81%** |
| Cost of removing the class | +0.0040 | **-0.0027** |

Removing all 25 fluoroquinolone features *improves* the grouped score. Offered
both a cause and a confounder, the model takes the cause — which run three
could not establish, having had no cause to offer.

**And the headline needs a correction it did not get from the first three
runs.** This run has the project's largest optimism gap (0.0528) and its most
mechanistically sound model. Run three had the smallest gap (0.0314) and a
confounded one. `mecA` is causal *and* lineage-bound, because MRSA spreads as a
few successful clonal complexes rather than by cassette transfer between
backgrounds, so grouped folds penalise a real determinant for travelling with
its lineage. **Optimism measures transportability, not purity.** A large gap
says a random-fold number will not survive unseen lineages; it does not say
whether what the model learned was biology.

Population structure was measured before any of this was read, and the
prediction about it was wrong: *S. aureus*'s median pairwise Mash distance is
0.0150, *higher* than two of the three Gram-negatives. Clonality shows up in the
tail instead — p1 of 0.0007 and **8.39% of pairs below the 0.005 threshold**
against *P. aeruginosa*'s 1.71% — giving 48 clusters rather than ~200. The
threshold was left unchanged for the fourth run. 715 of 750 genomes passed QC
(95.3%, the cleanest collection yet) and the run took 1h 04m, the cheapest, on
2.8 Mb assemblies. Full account in [`docs/aureus.md`](docs/aureus.md), including
the gene-name error that made the first pass of the ablation wrong, report in
[`docs/aureus-report/`](docs/aureus-report/report.md).

## What has and has not been measured

| | |
|---|---|
| **Measured** | the full pipeline on 120 simulated genomes and on four real species — 708 *K. pneumoniae*, 717 *E. coli*, 654 *P. aeruginosa*, 715 *S. aureus* — both CV schemes, both models, both baselines, every stage under Snakemake; plus a co-resistance ablation, which is a pipeline stage from the fourth run on; plus one positive control, where the mechanism is known in advance and was recovered |
| **Not measured** | pan-genome or k-mer features on real data; Bakta/Prokka; `unitig-counter`; a fifth species; an independently sampled second drug; scaling past ~1,000 genomes; a geographically held-out validation set; any CV scheme that defeats co-resistance confounding; any way to tell a lineage-bound *cause* from lineage leakage by the optimism gap alone |

Every number in the rest of this page comes from the **simulated** test
profile. That is a deliberate choice rather than a shortcut: simulation is the
only setting in which the true causal features are known, so it is the only
setting in which the pipeline's central claim about cross-validation can be
checked rather than asserted. For evidence on real isolates, see the section above.

**Environment.** Python 3.13.9, scikit-learn 1.10.0, numpy 2.5.5, pandas 3.1.2,
scipy 1.18.1, `snakemake --profile workflow/profiles/test` (4 cores), Apple
silicon. Every report stamps its own environment in `metrics.json`, and the
numbers on this page come from the one in
[`docs/example-report/metrics.json`](docs/example-report/metrics.json). Numbers
shift slightly between scikit-learn versions, because 1.10 replaced
`LogisticRegression(penalty=…, C=…)` with `alpha`/`l1_ratio` and the search grid
follows the installed API — on scikit-learn 1.7 the same run gives logistic
regression 0.778 → 0.500 instead of 0.779 → 0.556.

## The dataset

Generated by `amrml.simulate` with `seed: 42` (`config.test.yaml`):

| | |
|---|---|
| Genomes | 120 |
| Resistant / susceptible | 77 / 43 (64.2% resistant) |
| Simulated lineages | 14 |
| Lineages recovered by clustering | 14 (exactly) |
| Largest lineage | 34 genomes (28% of the collection) |
| k-mers counted (k=21) | 73,780 |
| Distinct k-mer patterns after collapsing | 12,705 |
| Features in the combined matrix | 12,751 (6 curated AMR genes + 40 accessory genes + 12,705 k-mer patterns) |

Three signals are planted in the labels: a `qnrS1`-like acquired gene and a
`gyrA` S83L-like point mutation, both with genuine effects, and a **confounder**
— the largest lineage is resistant through ancestry alone, carrying a
determinant in only ~5% of its members. That is a clonal outbreak as it appears
in a public database.

## Headline: what the CV scheme costs

| Model | Random K-fold | Phylogeny-aware | Optimism |
|---|---|---|---|
| Gradient boosting | 0.894 | 0.702 | **0.193** |
| Logistic regression | 0.779 | 0.556 | **0.223** |

AUROC, mean over 4 outer folds. Both models lose about 0.2 AUROC once folds stop
leaking lineages, and logistic regression ends up barely above chance. The k-mer
signal that random K-fold rewarded was, in large part, the identity of the
outbreak lineage rather than any resistance mechanism.

A reviewer should ask whether the grouped number is low because grouping is
*unfair* rather than because the model was leaking. Two checks say it is not:
the simulated determinants really are present in both the training and test
lineages, and the curated-gene rule below — which cannot leak, because it does
not learn — scores *higher* under grouping, not lower.

## Full results

| Model | Scheme | AUROC | AUPRC | Bal. acc. | Sens. | Spec. | VME | ME |
|---|---|---|---|---|---|---|---|---|
| Gradient boosting | random | 0.894 ± 0.131 | 0.940 | 0.818 | 0.753 | 0.884 | 0.247 | 0.116 |
| Logistic regression | random | 0.779 ± 0.086 | 0.878 | 0.656 | 0.755 | 0.557 | 0.245 | 0.443 |
| Gradient boosting | phylogeny-aware | 0.702 ± 0.163 | 0.810 | 0.560 | 0.676 | 0.443 | 0.324 | 0.557 |
| Logistic regression | phylogeny-aware | 0.556 ± 0.142 | 0.631 | 0.491 | 0.501 | 0.480 | 0.498 | 0.520 |

VME = very major error (a resistant isolate called susceptible). ME = major
error (the reverse). Standard deviations are across outer folds; with four folds
they are wide, and the grouped folds are wider still because lineages differ in
size and in resistance rate.

Note what the error rates do under grouping: gradient boosting keeps a decent
AUROC (0.702) while its major-error rate rises to 0.557 — more than half of
susceptible isolates are called resistant. A model can rank reasonably and still
be useless at the threshold anyone would deploy it at.

## The baselines, which is where it gets uncomfortable

| Baseline | Scheme | AUROC | Bal. acc. | Sens. | Spec. | VME |
|---|---|---|---|---|---|---|
| `known_genes` | phylogeny-aware | **0.855** | 0.855 | 0.774 | 0.936 | 0.226 |
| `known_genes` | random | 0.751 | 0.751 | 0.572 | 0.930 | 0.428 |
| `majority` | either | 0.500 | 0.500 | 1.000 | 0.000 | 0.000 |

**The curated-gene rule beats both learned models under honest validation** —
0.855 against 0.702 and 0.556. "Call it resistant if a known determinant is
present" needs no training, no k-mer matrix and no tuning, and on this data it
transfers across lineages better than anything the models learned.

That is the result worth taking away. Where most resistance is conferred by a
handful of acquired genes, machine learning has little to add over looking those
genes up — and a model that appears to add something under random K-fold may be
adding nothing at all. Machine learning earns its place when resistance is
polygenic, when the mechanism is unknown, or when the model beats the lookup
rule on folds that do not leak. None of those hold here.

The `majority` row is a reminder about AUROC: a constant prediction scores 0.5
with sensitivity 1.0 and specificity 0.0. Any single metric can be gamed.

(The gene rule scores differently under the two schemes only because the folds
contain different genomes; it does not learn, so neither figure is "its"
performance. Both are reported so the comparison with each model's folds is
like-for-like.)

## Interpretation

| | |
|---|---|
| Model explained | gradient boosting (best under the phylogeny-aware scheme) |
| Determinants recovered in the top 30 features | `gyrA_S83L`, `qnrS1` — both planted causal markers |
| Fraction of top features matching a known mechanism | 0.067 (2 of 30) |

Both causal determinants are recovered, but they are a small minority of the
top-ranked features; the rest are lineage markers. That is exactly what the
grouped-CV collapse predicts, and it is why `concordance.json` lists the
unexplained high-importance features separately instead of reporting only the
comforting number.

## Runtime

`snakemake --profile workflow/profiles/test --cores 4`, timings from the
workflow log:

| Stage | Wall time |
|---|---|
| 01_fetch — simulate 120 genomes, QC | 5 s |
| 02_annotate — marker scan, 120 jobs across 4 cores | 11 s |
| 03_features — k-mer counting, collapsing, sketching, clustering | 3 s (overlapped with 02) |
| 04_model — 4 model × scheme pairs, nested CV | 8 s |
| 05_interpret — attribution and mapping | 11 s |
| 06_report — figures and report | 25 s |
| **Total** | **63 s** |

Stage 06 is dominated by importing matplotlib and rendering four figures, not by
computation. Without Snakemake, `scripts/run_pipeline.py` takes about two
minutes, because it launches the 120 annotation jobs sequentially and almost all
of that is Python interpreter startup. The per-genome rule is still the right
design for real data, where each invocation is a minute of AMRFinderPlus rather
than a second of interpreter startup.

Test suite: 128 unit tests in ~5 s, 12 slow tests in ~95 s.

## Three things that went wrong while building this

Worth recording, because each would have silently degraded a real analysis.

**1. The feature cap deleted the entire signal.** `max_features` ranks columns
by Bernoulli variance, which favours features present in about half the
collection. Capping a 72,000-feature k-mer matrix to 20,000 removed *every*
k-mer of both causal determinants while keeping all 280 k-mers of each of the
four decoys, because the decoys happened to be more evenly distributed. Rare
features go first, and acquired resistance genes are often rare. The cap now
logs a warning whenever it binds, and the documentation says to raise
`min_frequency` or switch to unitigs instead.

**2. A 300 bp gene produced 280 perfectly collinear columns.** Every k-mer of an
acquired gene is present in exactly the genomes carrying it. The redundancy
wasted memory and split the logistic regression coefficient 280 ways, pushing
each individual k-mer down the importance ranking. Collapsing identical presence
patterns — what a unitig caller achieves by walking the de Bruijn graph — reduced
73,780 k-mers to 12,705 patterns with no loss of information, and moved the
causal determinants to the top of the ranking.

**3. Canonical k-mers only matched the reference half the time.** K-mers are
canonicalised to the lexicographically smaller of the two strands, so roughly
half of them appear in a reference gene as their reverse complement. The
feature-to-gene mapping searched one strand and therefore found none of the
planted determinants. Both orientations are now checked, and `test_optimism.py`
fails if the causal markers stop being recovered.

A fourth, caught only by running the pipeline against a newer scikit-learn:
version 1.10 removed `LogisticRegression(penalty=…)`, and a hard-coded search
grid stayed plausible-looking until `GridSearchCV` rejected it several minutes
into a run. Grids are now derived from the estimator's own parameters, and
`test_models.py` checks every grid key against the installed estimator.

## What a real run would need

1. **Compute.** Measured here: AMRFinderPlus alone is ~4 CPU-minutes a genome,
   so 3,000 genomes is roughly 200 CPU-hours — not the "few hours on top of
   annotation" this section used to estimate. Bakta or Prokka is a further ~50
   CPU-hours at the same scale. The per-genome rules parallelise cleanly.
2. **A bigger clustering method.** The all-pairs Mash distance matrix is O(n²)
   in time and memory. Past a few thousand genomes, supply `mash dist` or
   PopPUNK output through `--distances`.
3. **Unitigs rather than raw k-mers**, via the `unitigs` rule already in the
   workflow.
4. **An honest look at label quality.** BV-BRC phenotypes come from many
   laboratories, methods and breakpoint versions. `laboratory_typing_method` is
   carried through for exactly this reason, and stratifying by it is the obvious
   first robustness check.
5. **A second species, and an independently sampled second drug.** Levofloxacin
   has been run, but over the genomes sampled for ciprofloxacin, so it tests the
   pipeline rather than its generality. *E. coli* against the same drugs would
   be the first real test of that.
