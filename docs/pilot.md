# Pilot run: 708 real *Klebsiella pneumoniae* genomes

The first run against real data rather than the simulation. It was meant to
check that the fetch stage works; it ended up producing the project's clearest
result.

Reproduce with:

```bash
python 01_fetch/fetch_metadata.py  --config config.pilot.yaml
python 01_fetch/download_genomes.py --config config.pilot.yaml --workers 6
python 01_fetch/run_qc.py          --config config.pilot.yaml
python 03_features/cluster_population.py --config config.pilot.yaml
python scripts/lineage_confounding.py    --config config.pilot.yaml

# the rest needs the bioconda environment (AMRFinderPlus)
conda env create -f environment.yml && conda activate amr-ml
snakemake --config config_path=config.pilot.yaml --cores 8
```

## The collection

| | |
|---|---|
| Source | BV-BRC, *K. pneumoniae* (taxon 573), ciprofloxacin |
| Phenotype records | 84,170 |
| Genomes with a usable label | 38,043 (21,333 R / 16,710 S) |
| Dropped for contradictory measurements | 621 |
| Sampled, class-balanced | 750 (375 / 375) |
| Downloaded | 750, no failures, 3.9 GB |
| Passed QC | 708 (365 R / 343 S) |
| Lineage clusters | 206 |

QC rejections, counted by reason rather than by genome, since one assembly can
fail several: contamination 21, contigs 18, completeness 11, length 7, N50 6.

![Cluster sizes](pilot-figures/real_clusters.png)

## The result

A model was given exactly one kind of feature: a one-hot indicator of which
lineage cluster each genome belongs to. No k-mers, no genes, no variants —
nothing biological whatsoever. It cannot know anything about resistance
mechanisms, because it has not been shown any.

| Cross-validation | AUROC |
|---|---|
| Random K-fold | **0.908** |
| Phylogeny-aware (leave-lineage-out) | **0.500** |

0.908 from lineage identity alone. That is higher than many published AMR
prediction models report for their actual models, and it is pure leakage: under
random folds, a test genome's clonal siblings sit in the training set, so
"which clone is this?" answers "is it resistant?" without any biology.

The 0.500 is not a weak result, it is an arithmetic certainty: when a whole
lineage is held out, its indicator column is all-zero in training, so the model
has nothing to go on. That is the point. Any honest number this collection can
produce must come from features that generalise across lineages.

Why it works so well: **185 of the 206 clusters are phenotypically pure** — every
genome in them carries the same label. Those clusters hold 429 genomes, 61% of
the collection. Several of the largest are entirely resistant (73, 35 and 33
genomes). Lineage and phenotype are associated at Cramér's V = 0.85
(χ² = 511, dof = 205, p ≈ 4e-28).

On the simulated data the same measurement gives 0.769 against 0.500. The real
collection is substantially worse, which is the expected direction: BV-BRC is
built from outbreak investigations and surveillance of successful clones, not
from a random sample of the species.

## What this does and does not show

It does **not** say that k-mer or gene models are worthless. It puts a number on
how much apparent accuracy is available for free from population structure on
this collection, and therefore how much of a random-CV score has to be
discounted before it means anything. A model scoring 0.90 under random folds has
not beaten this baseline.

## The model, on the same 708 genomes

The full report this section summarises is in [`pilot-report/`](pilot-report/report.md).

With AMRFinderPlus installed from bioconda the whole pipeline ran: 708
annotations in 5h 46m on eight cores, no failures, and 527 features: 505 curated
determinants plus the 22 mutation-burden thresholds described below.

| Model | Random K-fold | Phylogeny-aware | Optimism |
|---|---|---|---|
| Gradient boosting | 0.9730 | 0.8994 | **0.074** |
| Logistic regression | 0.9689 | 0.9143 | **0.055** |

Two things are worth noticing.

**The optimism is far smaller than the lineage-only baseline predicted** — 0.055
against 0.408. That is the result a curated-determinant feature set should give:
*parC* and *gyrA* substitutions are carried on the chromosome and recur across
lineages, so a model built on them transfers to a lineage it has never seen in a
way a lineage indicator cannot. The gap is not zero, and the fold-to-fold spread
tells the rest of the story: under random folds the AUROC standard deviation is
0.018, under grouped folds it is 0.110. Held-out lineages are not interchangeable,
and a single grouped estimate is much less stable than the random one looks.

**Logistic regression beats gradient boosting under grouping and loses under
random folds.** The flexible model is better at exploiting lineage-specific
accessory genes, which is exactly what grouping takes away. This inversion is
the practical argument for choosing a model under the evaluation you intend to
report.

### What the model learned

The largest coefficient is `parC_S80I`, the canonical
quinolone-resistance-determining-region substitution, followed by two
mutation-burden thresholds, `gyrA>=1` and `parC>=1`. On its own `parC_S80I`
separates the collection at 88% sensitivity and 86% specificity:

| | resistant | susceptible |
|---|---|---|
| *parC* S80I present | 321 | 47 |
| absent | 44 | 296 |

Below those: `dfrA14`, then `aac(6')-Ib-cr5` (the ciprofloxacin-acetylating
aminoglycoside enzyme — a genuine mechanism), then `mph(A)`, `pcoE`,
`blaCTX-M-15` and `dfrA12` — trimethoprim, macrolide, copper and cephalosporin
resistance genes that have nothing to do with quinolones. They are co-carriage
markers: passengers on the same plasmids and in the same multi-drug-resistant
clones. 10 of the top 50 features match a curated ciprofloxacin mechanism; the
rest are correlates.

A model that predicts well partly from co-carriage is still useful and still
honest about it — but it will degrade wherever that co-carriage pattern differs,
which is the failure mode a geographically distinct validation set would expose
and this one does not.

### The `known_genes` baseline fails, informatively

| Baseline | AUROC | Sensitivity | Specificity |
|---|---|---|---|
| `majority` | 0.500 | 1.00 | 0.00 |
| `known_genes` | 0.517 | 1.00 | 0.03 |

"Call it resistant if any curated ciprofloxacin determinant is present" calls
almost everything resistant. The reason is specific to this organism:
*oqxAB*, on the curated list as an efflux pump, is **intrinsic** to
*K. pneumoniae* — `oqxA` is present in 567 of 708 genomes, including most
susceptible ones. The rule's specificity collapses to 3%.

This is why the baseline is in the pipeline. On the simulated data the same
baseline reaches 0.855 under grouping and looks like a serious competitor to the
model; on real *K. pneumoniae* it is barely above a coin flip. A presence/absence
rule cannot distinguish an intrinsic gene from an acquired one, and the learned
model clears it by 0.40 AUROC.

## Second drug: levofloxacin, same genomes

AMRFinderPlus output does not depend on which drug you are predicting, and
neither do the assemblies, the QC verdicts or the Mash sketches. 704 of the 708
annotated genomes also carry a levofloxacin phenotype, so the second drug cost
eleven minutes of nested cross-validation instead of six hours of annotation —
`scripts/reuse_collection.py` re-labels
the collection and symlinks the inherited work, and clustering reuses the
distance matrix (1.2 s instead of 25 min).

Inheriting the genome set is also the point, not just the saving: the two runs
share every genome, so a difference between them is a difference between the
drugs rather than between two samples of BV-BRC. The price is that the
collection was sampled to be balanced for ciprofloxacin, so levofloxacin lands
at 293 R / 411 S, and every genome in it was selected for having a
ciprofloxacin phenotype. It is not an independent sample.

| | Ciprofloxacin | Levofloxacin |
|---|---|---|
| Genomes | 708 (365 R / 343 S) | 704 (293 R / 411 S) |
| Lineage clusters | 206 | 204 |
| Logistic regression, random | 0.9689 | 0.9587 |
| Logistic regression, grouped | **0.9143** | **0.8927** |
| Gradient boosting, grouped | 0.8994 | 0.8878 |
| Optimism (best model) | 0.055 | 0.066 |
| Lineage identity alone, random | 0.9084 | 0.9182 |
| `known_genes` baseline | 0.517 | 0.515 |

Levofloxacin is the harder label by about 0.02 AUROC, the `known_genes`
baseline fails identically — *oqxAB* is intrinsic whatever the drug — and the
two models converge rather than inverting as they did for ciprofloxacin.

### The interesting part: what each model leans on

Ranked without the mutation-burden features, which were added afterwards and are
the subject of the next section. This is the comparison that motivated them.

| Rank | Ciprofloxacin | Levofloxacin |
|---|---|---|
| 1 | `parC_S80I` | `parC_S80I` |
| 2 | `dfrA14` | `gyrA_S83I` |
| 3 | `aac(6')-Ib-cr5` | `gyrA_S83F` |
| 4 | `blaCTX-M-15` | `gyrA_D87A` |
| 5 | `mph(A)` | `blaSHV-28` |
| 6 | `pcoE` | `gyrA_D87N` |
| 7 | `dfrA12` | `parC_E84K` |

The ciprofloxacin model takes one QRDR substitution and then fills out with
trimethoprim, cephalosporin and macrolide genes — co-carriage markers with no
quinolone role. The levofloxacin model instead takes the whole
quinolone-resistance-determining-region panel: *parC* S80I and E84K, *gyrA*
S83I, S83F, D87A and D87N. It also finds `ramR` nonsense and missense variants,
which are not on the curated list at all and are a real mechanism — *ramR*
represses the AcrAB efflux pump.

That difference is not a quirk of regularisation. It is the breakpoints:

| QRDR substitutions | Genomes | Ciprofloxacin R | Levofloxacin R |
|---|---|---|---|
| 0 | 314 | 9.2% | 1.6% |
| 1 | 10 | 40.0% | 30.0% |
| 2 | 165 | 92.7% | 87.3% |
| 3+ | 215 | 81.4% | 65.6% |

At every mutation count, fewer isolates clear the levofloxacin breakpoint than
the ciprofloxacin one. Carrying *a* QRDR mutation is nearly necessary for
levofloxacin resistance (sensitivity 0.983 for the rule "any QRDR substitution
present") but much less sufficient (specificity 0.752). For ciprofloxacin the
same rule runs 0.920 / 0.831. So the levofloxacin model has to grade *how many
and which* substitutions an isolate carries, while the ciprofloxacin model can
often stop at the first one — and then has spare capacity to spend on
plasmid passengers.

The label disagreement makes the same point directly. The two phenotypes agree
on 596 of 704 genomes. Of the 88 called resistant to ciprofloxacin and
susceptible to levofloxacin, 67% carry a QRDR substitution; of the 273 called
resistant to both, **100%** do, and of the 323 called susceptible to both, 13%
do. The disagreements are not noise — they are isolates sitting between two
breakpoints, which is the clinically interesting population and the one both
models get wrong most often.

### Acting on that: a mutation-burden feature, and a null result

The obvious conclusion from the table above is that a mutation *count*, rather
than 505 independent presence/absence columns, is the feature this data is
asking for. So it was built: `features.mutation_burden` counts point
substitutions per gene and emits them as ordinal thresholds — `gyrA>=1`,
`gyrA>=2`, `parC>=1` — plus any gene groups the config names, such as
`qrdr: [gyrA, parC, parE]`. Thresholds rather than an integer column, because
the rest of the pipeline assumes a binary matrix and because a dose-response
that bends is exactly what the table shows. On this collection it adds 22
features to 505.

**It made no difference to held-out performance.**

| Logistic regression, phylogeny-aware | Without burden | With burden |
|---|---|---|
| Ciprofloxacin | 0.9241 | 0.9143 |
| Levofloxacin | 0.8907 | 0.8927 |

Per fold, paired, the change is −0.010 for ciprofloxacin (folds: −0.000, +0.002,
−0.004, −0.020, −0.027) and +0.002 for levofloxacin (−0.013, +0.004, +0.001,
+0.006, +0.012). The standard deviation of the metric itself across folds is
0.12. Neither drug moved.

The features are not noise — `gyrA>=1` is the single largest coefficient in the
levofloxacin model and third largest in the ciprofloxacin one. They are
*redundant*. A penalised linear model over individual substitution indicators
already sums them, and a weighted sum of indicators is a count in all but name;
gradient boosting can split on the same columns. The thresholds add only the
ability to bend that count non-linearly, and that bend is apparently worth
nothing here. They displace the individual columns in the importance ranking
rather than adding to the model.

It also costs something that the AUROC does not show. The thresholds absorb the
signal the individual substitutions share, so those get pushed down the
importance ranking and what is left of them is a residual. In the levofloxacin
model `gyrA>=1` is now rank 1, while `parC_S80I` falls to rank 22 and
`parC_E84K` to 46 — and `gyrA_D87G`, a real resistance substitution, comes out
at rank 3 with a **susceptibility** coefficient. That sign is a collinearity
artefact, not biology: it is what the model has left to say about *D87G* once
`gyrA>=1` has taken the credit for carrying any *gyrA* substitution at all.
Anyone reading the importance table as mechanism needs to know that, and it is
an argument for keeping the per-substitution columns rather than replacing them.

Building it also turned up a defect worth keeping: `qrdr>=1` and `gyrA>=1` are
the same column on this collection, because every isolate with a QRDR
substitution has one in *gyrA*. Two identical columns are not free — a penalised
model splits one coefficient between them, so a real effect ranks at half its
size, twice. A group column that exactly duplicates a per-gene column is now
dropped; per-gene columns that merely coincide are kept, since on another
collection they will not.

The honest summary: the feature is implemented, configurable and tested, it is
on by default, and on the data measured here it buys nothing. It is left in
because it is mechanistically the right encoding and because a negative result
that is only in a commit message stops being a result.

## What still did not run

| Stage | Status |
|---|---|
| `01_fetch`, `02_annotate`, `04`–`06` | ran on all 708 genomes |
| `03_features` AMR determinants | ran — 505 features |
| `03_features` gene presence/absence | **blocked** — Panaroo has no osx-arm64 build |
| `03_features` k-mers | **blocked** — see below |

So the real-data numbers above rest on curated determinants only. The pan-genome
and k-mer feature sets, which is where a model could find mechanisms not already
in a curated database, remain untested on real data.

The k-mer matrix is blocked by memory, not by a missing tool. Each assembly
yields about 5.5M canonical 31-mers; across 708 real genomes the union runs to
tens of millions of distinct k-mers, and the pure-Python counter holds them as
a dictionary of strings. The test profile's built-in counter exists so the
pipeline runs without bioconda, not so it scales — `unitig-counter` or DBGWAS is
the real answer, and `config.yaml` already defaults to it.

`ncbi-amrfinderplus` 4.2.22 and `mash` 2.3 install natively on osx-arm64;
`panaroo`, `prokka` and `unitig-counter` do not, and need an osx-64 environment
under Rosetta. The AMRFinderPlus database is a separate `amrfinder -u`.

## What the real API cost

Everything below was invisible against simulated data and cost one debugging
session each:

- `www.bv-brc.org/api` is behind a bot challenge and serves an interstitial page
  to non-browser clients. Queries go to `p3.theseed.org/services/data_api`.
- `ftp.bvbrc.org` does not answer from every network; assemblies fall back to the
  `genome_sequence` core. Probing it once per run rather than once per genome
  turned a five-hour download into 30 minutes.
- `genome_amr` carries neither `taxon_lineage_ids` nor `measurement_unit` nor
  `laboratory_typing_platform`; selecting one returns HTTP 400.
- `max_genomes` capped the *metadata* query, so the run intersected an arbitrary
  slice of the taxon with the labelled genomes and kept the overlap.
- Genome ids such as `573.10010` are strings that look like floats. Read without
  an explicit converter, the id became `573.1001` and matched nothing.
- **The cluster threshold was wrong for within-species work.** The default 0.02
  Mash distance put 700 of 708 genomes in a single cluster, which would have
  made the grouped folds meaningless while still producing plausible-looking
  output. The measured median pairwise distance within the species is 0.012. The
  default is now 0.005, and the distance distribution should be checked before
  trusting it on another species.

That last one is the reason this pilot was worth running. A wrong threshold does
not crash; it silently turns phylogeny-aware cross-validation back into random
cross-validation, and the headline claim with it.
