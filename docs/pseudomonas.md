# Third species: 654 real *Pseudomonas aeruginosa* genomes, and a confounder grouping cannot see

The first two species tested whether phylogeny-aware cross-validation was
*necessary*. This one tests whether it is *sufficient*. It is not.

Before the run, `config.pseudomonas.yaml` recorded a prediction: that meropenem
resistance in *P. aeruginosa* is mostly chromosomal, that the feature matrix
would therefore be weak, that the model would fall back on lineage, and that
optimism would come out **larger** than the pilot's 0.074 — with grouped AUROC
landing somewhere around 0.65–0.75.

**Every part of that was wrong.** Optimism was 0.031, grouped AUROC was 0.936,
and the matrix was not weak at all. But the reason the prediction failed turned
out to be more interesting than the prediction: the model is accurate, it
generalises across lineages, it passes leave-one-cluster-out cleanly — and its
single strongest feature is a **fluoroquinolone** resistance mutation that
cannot affect a carbapenem by any known mechanism.

Reproduce with:

```bash
snakemake --config config_path=config.pseudomonas.yaml --cores 8
python scripts/lineage_confounding.py --config config.pseudomonas.yaml
python scripts/coresistance_ablation.py --config config.pseudomonas.yaml \
  --drop-prefix gyrA --drop-prefix gyrB --drop-prefix parC --drop-prefix parE \
  --drop-prefix qnr --drop-group qrdr --label fluoroquinolone
```

## Why P. aeruginosa, and why meropenem

The two earlier species are both Enterobacterales, both predicted for a
fluoroquinolone, and in both the decisive feature was the same QRDR
substitution. A third Enterobacterales run would have re-measured the same
thing. *P. aeruginosa* is a different family with a different resistance
architecture, and meropenem is a different question from ciprofloxacin:

- **Acquired carbapenemases** (VIM, IMP, NDM, KPC, GES) are mobile, easy to
  detect, and unambiguous when present — but they account for only part of
  carbapenem resistance in this species.
- **Loss of the OprD porin** is the classical mechanism, and it is a *loss*:
  frameshifts, premature stops, deletions. AMRFinderPlus reports presence, so a
  disrupted gene is partly invisible to a presence/absence matrix.
- **Efflux upregulation** (MexAB-OprM via `mexR`/`nalC`/`nalD`, MexXY via
  `mexZ`) is regulatory, and a point mutation in a repressor is not a gene call.

So the honest expectation was a matrix that could see one mechanism out of
three. That is why the prediction was written down, and it is kept in the
config verbatim rather than edited after the fact.

The contig ceiling stayed at 500 deliberately. A fragmented assembly breaks
`oprD` at a contig boundary and looks exactly like a strain that disrupted it,
so relaxing that threshold would have manufactured the very signal the run was
meant to test.

## The collection

| | |
|---|---|
| BV-BRC rows for meropenem | 31,718 |
| Genomes with a usable label | 14,759 |
| Dropped for contradicting themselves | 100 |
| Sampled (balanced, 1.5× surplus) | 750 |
| **Passed QC** | **654** |
| Resistant / susceptible | 314 / 340 (48.0% R) |
| Features | 745 (708 gene calls + 37 burden) |
| Matrix density | 3.4% |

QC rejected 96 genomes — nearly three times E. coli's 33 — and not for the
reason expected:

| Reason | Genomes |
|---|---|
| contamination > 5.0% | 75 |
| contigs > 500 | 52 |
| N50 < 20,000 | 33 |
| completeness < 95% | 24 |
| length < 5.5 Mb | 10 |
| length > 7.6 Mb | 1 |

(Counts overlap; one genome can fail several checks.) The contig ceiling did
bite, as expected, but **contamination was the larger filter**, and that was
not predicted. Whatever its cause — mixed clinical cultures being the obvious
guess — the check earned its place: a contaminated assembly carries genes from
whatever else was in the tube, and every one of them would have entered the
matrix as a resistance determinant.

The genome-length window was widened from the inherited 7.0 Mb to 7.6 Mb after
measuring 300 random assemblies (median 6.72 Mb, p99 7.41 Mb). The inherited
ceiling would have discarded about a tenth of the species for being the normal
size.

## Population structure, measured before anything was fitted

| | K. pneumoniae | E. coli | **P. aeruginosa** |
|---|---|---|---|
| Genomes | 708 | 717 | **654** |
| Median pairwise Mash distance | 0.0119 | 0.0245 | **0.0104** |
| p25 / p75 | 0.0110 / 0.0128 | 0.0175 / 0.0320 | **0.0085 / 0.0136** |
| Pairs below the 0.005 threshold | 4.68% | 2.64% | **1.71%** |
| Clusters | 206 | 277 | **204** |
| Singletons | 135 (19%) | 213 (30%) | **128 (20%)** |
| Largest cluster | 107 | 77 | **39** |

`cluster_threshold` was left at 0.005 for all three species. Here that was a
live question, because *P. aeruginosa* is the least diverse of the three
(median 0.0104) and an unchanged threshold on a tighter species could have
collapsed distinct lineages into one block. It did the opposite: the fraction
of pairs falling below the threshold is the **lowest** of the three runs.

The explanation is in the spread, not the centre. The interquartile range here
is 0.0085–0.0136 — narrow. Almost every pair sits just above the cutoff rather
than straddling it, which is consistent with a species that is uniformly
moderately related: a few widespread clones against a broad recombining
background, rather than deep ancestral splits.

The practical consequence is that this is the **healthiest** grouping of the
three. 204 clusters, 80% of genomes in multi-genome clusters, and a largest
cluster of 39 — so no single clone can dominate a fold, as a 107-genome cluster
can in the pilot.

Lineage and phenotype are still strongly associated (Cramér's V 0.791,
chi-square 409.3 on 203 dof), and the resistance rate across the 16 clusters
with ten or more genomes ranges from 0% to 100% (SD 0.365, comparable to the
pilot's 0.347). The opportunity to cheat is present.

## The result

Nested CV, five outer folds, inner tuning under the same scheme as the outer
loop:

| Model | Random folds | Grouped folds | Optimism |
|---|---|---|---|
| Gradient boosting | 0.9675 | 0.9361 | **0.0314** |
| Logistic regression | 0.9601 | 0.9342 | **0.0259** |

`leakage.tsv` confirms the folds did what they claim: grouped folds share **0**
clusters between train and test in all five folds, random folds share 43–50.

Across the three species:

| | K. pneumoniae | E. coli | P. aeruginosa |
|---|---|---|---|
| GB optimism | 0.074 | 0.002 | 0.031 |
| LR optimism | 0.055 | 0.003 | 0.026 |
| Lineage identity alone, random folds | 0.9084 | 0.9070 | 0.8232 |
| Lineage identity alone, grouped folds | 0.5000 | 0.5000 | 0.5000 |
| Cramér's V, lineage vs phenotype | 0.850 | 0.948 | 0.791 |

The lineage-only baseline behaves as it must: 0.8232 under random folds, 0.5000
under grouped folds by construction, an upper bound of 0.323 on what any model
could harvest from population structure alone. The real models took 0.031 of
it. As in E. coli, the available cheat was mostly declined — because something
better was on offer.

## What the model actually used

This is where the run stops confirming and starts contradicting.

Permutation importance, top of the table:

| Feature | Importance |
|---|---|
| `amr_gene:gyrA_T83I` | 0.0158 |
| `amr_gene:qnrVC1` | 0.0073 |
| `mut_burden:gyrA>=1` | 0.0062 |
| `mut_burden:porin_efflux>=2` | 0.0049 |
| `amr_gene:merB` | 0.0019 |

`gyrA` T83I is a quinolone-resistance-determining-region substitution. It
changes DNA gyrase. Meropenem does not target DNA gyrase; it binds
penicillin-binding proteins. There is no mechanism by which this mutation
confers carbapenem resistance, and none is being proposed here.

It is nonetheless the best single predictor in the collection:

| Marker | Carriers | PPV | Resistance rate in non-carriers |
|---|---|---|---|
| `gyrA` T83I | 274 (41.9%) | **0.92** | 0.16 |
| Any acquired carbapenemase | 171 (26.1%) | 0.89 | 0.33 |
| `porin_efflux` burden ≥ 2 | 586 (89.6%) | 0.49 | 0.41 |

It beats the curated carbapenemase list on both precision and coverage. And the
two are only partly redundant:

| | Genomes | Resistant |
|---|---|---|
| Carbapenemase only | 34 | 74% |
| `gyrA` T83I only | 137 | 91% |
| Both | 137 | 93% |
| Neither | 346 | 11% |

### Why grouped folds do not catch this

A lineage-bound marker is defeated by leave-one-cluster-out: the column is
all-zero in training when its clade is held out. This marker is not
lineage-bound. The 274 carriers are spread across **75 of the 204 clusters**,
and the largest carrier cluster holds only 13% of them. It travels
horizontally, appears all over the tree, and so every grouped fold has carriers
in both train and test.

Grouped CV therefore certifies it — correctly. It *does* generalise across
lineages. It is simply not a mechanism. The model has learned "this is a
multidrug-resistant strain," which is true, useful, and not what the label says
it is predicting.

### Ablation

Removing all 24 fluoroquinolone features and refitting (logistic regression, no
feature screen, same nested CV):

| Arm | Features | Random | Grouped |
|---|---|---|---|
| Full matrix | 745 | 0.9607 | 0.9437 |
| Minus fluoroquinolone | 721 | 0.9515 | 0.9397 |
| **Only fluoroquinolone** | **24** | 0.9250 | **0.9159** |

Both halves of this matter, and they are not in conflict:

- Removing the fluoroquinolone features costs almost nothing — **0.004** grouped
  AUROC. The model does not need them.
- Those 24 features *alone* reach 0.9159 grouped, **97% of the full model**.

The information is redundant. Carbapenem determinants and fluoroquinolone
determinants carry nearly the same information in this collection, because the
same strains collect both under treatment pressure. Either set alone almost
suffices; dropping one barely hurts because the other covers for it.

This is co-resistance confounding, and it is a different failure from the one
this project was built to catch. Phylogeny-aware CV removes lineage leakage. It
does nothing about a non-causal marker that spreads horizontally. A model can
score 0.936 under the strictest scheme in the pipeline and still be reading a
correlate.

## What this means for the project's claim

The three runs now say three different things, and all three are needed:

1. **K. pneumoniae** — lineage leakage is large (optimism 0.074). Grouped folds
   are necessary.
2. **E. coli** — lineage leakage is ~0 (optimism 0.002), because one strong
   causal feature dominates. The opportunity was identical; the model declined
   it. You cannot know which case you are in without measuring both.
3. **P. aeruginosa** — lineage leakage is moderate (optimism 0.031), the
   grouped number looks excellent, and a second confounder that grouped folds
   cannot detect is doing most of the work.

So the headline requirement is vindicated as **necessary and shown to be
insufficient**. A grouped AUROC is a floor on lineage leakage, not a
certificate of mechanism. Reading the feature table is not optional.

## The known_genes baseline, which worked this time

| Baseline | Grouped AUROC | Sensitivity | Specificity |
|---|---|---|---|
| Majority class | 0.5000 | 0.000 | 1.000 |
| Curated carbapenemases | **0.7172** | 0.487 | 0.947 |
| Full model (LR) | 0.9342 | 0.857 | 0.918 |

Carriage rates were measured before this baseline was quoted — the E. coli run
was reported with a `known_genes` list that had been contaminated with core
efflux genes present in 96% of genomes, which voided it. Here the list is
clean; the highest carriage of any single entry is 10.1%:

| Gene | Carriers | % | PPV |
|---|---|---|---|
| `blaVIM` | 66 | 10.1 | 0.91 |
| `blaKPC` | 40 | 6.1 | 0.85 |
| `blaIMP` | 31 | 4.7 | 0.90 |
| `blaGES` | 21 | 3.2 | 0.95 |
| `blaNDM` | 16 | 2.4 | 1.00 |
| `blaOXA-24` | 3 | 0.5 | 0.67 |
| `blaSPM`, `blaDIM` | 2 each | 0.3 | 1.00 |
| `blaFIM` | 1 | 0.2 | 0.00 |
| `blaAIM`, `blaBIC`, `blaOXA-40`, `blaOXA-198` | 0 | — | — |

Bare `blaOXA` was deliberately excluded: `blaOXA-50` is intrinsic to
*P. aeruginosa* and matching the prefix would have repeated the E. coli
mistake. Four of the thirteen entries never appeared, which is the expected
cost of writing a list from the literature rather than from the data.

The gap between 0.7172 and 0.9342 is the part of resistance the curated list
cannot see. 483 genomes carry no acquired carbapenemase at all, and 161 of them
(33%) are resistant — the chromosomal mechanisms the gene list was never going
to capture.

## What this run got wrong

- **The pre-registered prediction failed on both numbers.** Predicted optimism
  > 0.074; measured 0.031. Predicted grouped AUROC 0.65–0.75; measured 0.936.
  The error was assuming that "no strong *causal* feature" implied "no strong
  *predictive* feature." It does not, and the gap between those two is the
  whole finding.
- **The `porin_efflux` burden group mostly failed as designed.** At the ≥2
  threshold it is present in 89.6% of genomes with a PPV of 0.49 against a base
  rate of 0.48 — it carries no information. Only the ≥4 threshold does anything
  (16.8% carriage, PPV 0.58), and barely. The regulatory mutations this group
  was meant to capture are largely not in a presence/absence gene matrix, which
  was the stated risk.
- **The QRDR group was kept as a negative control and failed as one.** It was
  included expecting it to score near zero on a carbapenem, confirming the
  features were drug-specific. It came first instead. A negative control that
  fires is not a broken control — it is a result — but it was not the intended
  one.
- **Only 1 of the top 50 features maps to the curated list** (`concordance.json`,
  2%). For a well-understood drug/species pair that is a low number, and most of
  it is explained by the above: the acquired carbapenemases are real but rare,
  so permutation importance ranks them low when correlated features can cover
  for them.

## Clinical error rates

| Model | Scheme | Very major (R called S) | Major (S called R) |
|---|---|---|---|
| Gradient boosting | Grouped | 14.65% ± 3.26 | 12.08% ± 5.73 |
| Logistic regression | Grouped | 14.31% ± 4.78 | 8.24% ± 1.52 |
| Gradient boosting | Random | 10.19% ± 3.57 | 8.82% ± 1.86 |

CLSI asks for very major errors under about 3%. Neither model is close, in
either scheme, and the grouped numbers are roughly 40% worse than the random
ones — the same ordering as the AUROCs, on the metric a laboratory would
actually care about.

## Cost

| | |
|---|---|
| Wall clock, 8 cores | **4h 04m** |
| Pipeline steps | 664, zero failures |
| Annotation throughput | ~5 genomes/min once Mash finished |
| Gradient boosting, nested CV | 427.9 s |
| Logistic regression, nested CV | **2.04 s** |

Annotation ran at about 1.4 genomes/min while Mash sketching held five cores,
then recovered to ~5/min. The two stages are independent in the DAG and
Snakemake runs them concurrently; on an eight-core machine that is a real
contention cost, and it is the reason the run took four hours rather than the
two the gene count alone would suggest.

The 210-fold runtime gap between the two models buys 0.002 grouped AUROC in
favour of gradient boosting, which is within one standard deviation. As in both
earlier species, logistic regression is the model to prefer here.
