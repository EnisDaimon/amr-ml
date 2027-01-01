# Fifth species: rifampin in *Mycobacterium tuberculosis*

This is the second run in the project whose purpose was to succeed, and it was
aimed at the failure the first one could not reach.

Run four settled one question. Oxacillin in *S. aureus* showed that the
pipeline can surface a causal feature when one is in the matrix — but its
answer was about an *acquired gene*, present or absent, reported directly by
AMRFinderPlus, needing no variant calling and no regulatory inference. That is
the feature type this pipeline handles best. The three runs that failed to find
a mechanism failed on something else: *E. coli*'s and *P. aeruginosa*'s
mechanisms are point mutations and regulatory changes, and the *P. aeruginosa*
write-up said outright that `oprD` loss and `ampC` derepression are not genes
arriving.

So the open question after four runs was narrower than "can it find a cause".
It was: **can it find a cause that is a point mutation?** Rifampin in TB is the
cleanest instance of that question in clinical AMR. Resistance is overwhelmingly
a handful of substitutions in the rifampicin resistance determining region of
`rpoB`, `S450L` above all, and nothing else confers it.

The predictions were written into `config.tuberculosis.yaml` before the run and
are scored at the end of this document.

## The collection

| | |
|---|---|
| Labelled genomes sampled | 750 (375 R / 375 S) |
| Passed QC | **673** (89.7%) |
| Resistance rate after QC | 0.5215 |
| Features | 320 (296 `amr_gene`, 24 `mut_burden`) |
| Feature density | 0.0199 |
| Lineage clusters | 17 |
| Largest cluster | 208 genomes (30.9%), `lineage2.2` |
| Prediction stratum | 500 sampled, **412** passed QC (82.4%) |

The 750 is `max_genomes: 500` times `sample_surplus: 1.5` — deliberate
over-sampling so that QC failures do not starve the target. It worked: 673
survived, against the 87.24% pass rate measured on the whole collection before
the run.

Rifampin was chosen over isoniazid for mechanism rather than label quality.
Isoniazid has cleaner labels (13.9% conflict against rifampin's 25.3%) and its
mechanism runs partly through the `inhA` promoter, a nucleotide change;
rifampin's RRDR changes are amino-acid substitutions of exactly the form this
pipeline already represents.

### QC, and a difference between the two strata

| reason | genomes |
|---|---|
| contigs > 500 | 61 |
| contamination > 5.0 | 52 |
| N50 < 20000 | 20 |
| length > 4800000 | 12 |
| length < 3800000 | 11 |
| completeness < 95.0 | 7 |

The length floor is the reason the `qc` block exists at all. TB assemblies run
about 4.36 Mb, so the 4.5 Mb floor inherited from the Gram-negative pilot would
have rejected the entire species.

The ceiling did real work, which is unusual. The largest labelled entry in the
collection is 26.8 Mb — six times a TB genome — and those records are
contaminated mixtures, the same ones that come back with no lineage call. The
4.8 Mb ceiling removes them before TB-Profiler is ever invoked, and
`population.lineage_max_unassigned` never had to fire.

**One number here was not predicted and is worth keeping.** The stratum passed
QC at 82.4% against the labelled set's 89.7%. The genomes whose phenotypes
contradict each other are also, mildly, the ones with worse assemblies. That is
consistent with the reading the rest of this document arrives at — these are
lower-quality submissions rather than biologically borderline isolates — but it
is one comparison on two samples, not a finding.

## Population structure, measured before anything was fitted

The groups come from TB-Profiler's lineage call, not from Mash, and the reason
was measured: at the inherited 0.005 threshold TB comes out as 3 clusters with
78 of 80 genomes in one of them. Grouped folds over a grouping that holds 97.5%
of the collection are not phylogeny-aware cross-validation. Retuning the
threshold does work (0.0005 gives 41 clusters) and was refused, because a
threshold tuned per species has no source outside the run it was tuned on.

Depth-2 lineage clustering gave 17 clusters on the real collection:

| cluster | genomes | resistance rate | lineage |
|---|---|---|---|
| 3 | 208 | 0.793 | lineage2.2 |
| 7 | 104 | 0.317 | lineage4.1 |
| 9 | 100 | 0.560 | lineage4.3 |
| 4 | 55 | 0.364 | lineage3 |
| 2 | 37 | 0.243 | lineage1.2 |
| … | | | |
| 17 | 1 | 0.000 | lineage6.3 |

`lineage2.2` is both the largest cluster and by far the most resistant: 30.9% of
the collection at a 0.793 resistance rate, against 0.111 in `lineage1.1`. That
is the confounder this project was built to handle, and this run measures it
rather than asserting it:

```
lineage vs phenotype:  chi2 = 139.9 (dof 16),  Cramer's V = 0.456,  p = 7.5e-22
lineage-only model:    AUROC 0.7276 (random folds)
                       AUROC 0.5000 (phylogeny_aware folds)
                       optimism 0.2276
```

**This is the cleanest statement of the validation argument the project has
produced.** Lineage alone predicts the phenotype at 0.73 AUROC under random
splits. Under grouped splits it collapses to exactly 0.5 — hold out a whole
lineage and a lineage-only model knows nothing about it, which is what the
scheme is for. A reader who doubts that `phylogeny_aware` does anything can read
those two numbers as the demonstration.

## The result

| model | scheme | AUROC | balanced accuracy | sensitivity | specificity |
|---|---|---|---|---|---|
| gradient_boosting | phylogeny_aware | **0.9917** ± 0.0123 | 0.9795 | 0.9776 | 0.9814 |
| logistic_regression | phylogeny_aware | 0.9898 ± 0.0127 | 0.9798 | 0.9783 | 0.9814 |
| gradient_boosting | random | 0.9963 ± 0.0031 | 0.9792 | 0.9800 | 0.9783 |
| logistic_regression | random | 0.9954 ± 0.0035 | 0.9836 | 0.9857 | 0.9814 |

Optimism — the drop from random to grouped folds — is **0.0046** for gradient
boosting and 0.0056 for logistic regression. The smallest in the project.

The fold spread, which the pre-registration said to read before the mean,
because the groups are coarse and lumpy:

| fold | n_test | AUROC | balanced accuracy |
|---|---|---|---|
| 0 | 219 | 0.9997 | 0.9874 |
| 1 | 104 | 0.9985 | 0.9930 |
| 2 | 127 | 0.9926 | 0.9683 |
| 3 | 120 | 1.0000 | 0.9909 |
| 4 | 103 | 0.9677 | 0.9578 |

0.9677 to 1.0000. The worst fold is the one holding out a 103-genome test side
and it still reaches 0.9677. The spread is wider than the mean's ± 0.0123
suggests, and the pre-registration's warning about uneven groups was right about
the mechanism and wrong about the size: a 208-genome cluster held out as fold 0
produced the *best* fold, not the worst.

Logistic regression matched gradient boosting to within 0.002 grouped AUROC and
took 0.5 seconds against 172. On a phenotype this close to single-gene, the
boosted model buys nothing.

## What the model actually used

| rank | feature | permutation importance |
|---|---|---|
| 1 | `mut_burden:rpoB>=1` | **0.1175** |
| 2 | `amr_gene:rpoB_S450L` | 0.0200 |
| 3 | `amr_gene:embB_M306I` | 0.0118 |
| 4 | `mut_burden:embB>=1` | 0.0008 |
| 5 | `mut_burden:katG>=1` | 0.0007 |
| … | | |
| 12 | `amr_gene:rpoB_D435V` | 0.0002 |

Only 18 of the 320 features have nonzero permutation importance. Of their total
importance mass, **`rpoB` carries 89.6%**, and the top two features alone carry
89.5%.

**The answer to the run's question is yes.** The pipeline surfaced a point
mutation as the cause, ranked first and second, an order of magnitude above
everything else, with the determinant's identity sourced from the WHO v3
catalogue rather than from a list written by hand.

### The baseline, which the model did not beat

Scored on all 673 genomes, the rule "resistant if a curated `rpoB` variant is
present":

```
TP 344   FP 6   FN 7   TN 316
sensitivity 0.9801   specificity 0.9814   balanced accuracy 0.9807
rpoB carriage 0.5201   R rate 0.5215
```

The pre-registration put this at 0.9800 from a 225-genome sample. Measured on an
independent collection three times the size: **0.9807**. Agreement to within
0.0007, which is the check that the pre-registered number was not a fluke of its
sample.

The full model's grouped balanced accuracy is 0.9795 — **0.0012 below** the one
gene name. Thirteen genomes out of 673 are all that separates a 320-feature
boosted model from a rule a clinical laboratory could apply with a lookup table.
That is a result in the model's favour as a sanity check and against it as a
deployment case, and the pre-registration anticipated both directions.

### Ablation: the co-resistance question, answered twice

MDR-TB is *defined* as resistance to rifampin and isoniazid together, so `katG`
travels with `rpoB` by clinical definition rather than merely by epidemiology.
Six off-target genes were ablated — `katG`, `inhA`, `embB`, `pncA`, `rpsL`,
`rrs`, 163 features in all, none of which confers rifampin resistance.

| arm | grouped AUROC |
|---|---|
| full | 0.9901 |
| minus co-resistance | 0.9856 |
| **only co-resistance** | **0.9486** |

Two facts that have to be read together:

* Removing every off-target feature costs **0.0045**. The model does not need
  them.
* The off-target features *alone* reach **0.9486**, which is 95.8% of the full
  model's grouped AUROC, using nothing that causes rifampin resistance.

This is run three's finding reproduced on the species where it should be
strongest, and it is sharper here because this run has a control the earlier
ones lacked. In run three the off-target arm reached 97% of the full model
because the full model had no better option. Here the full model *does* have a
better option, uses it, and the confounders still get to 0.9486 on their own.

**A high AUROC from off-target determinants is not evidence of anything
mechanistic, and no cross-validation scheme detects it.** The grouped scheme
does not catch this: `only_coresistance` loses just 0.0102 going from random to
grouped folds, because co-resistance is not primarily a lineage effect. It is a
treatment-history effect, and holding out lineages does not hold out treatment
history. The ablation is the only instrument in this pipeline that sees it.

## The prediction stratum

25.3% of the genomes BV-BRC has measured for rifampin contradict themselves —
11,263 of 44,442, the highest rate in the project by a wide margin. That is not
a TB-is-dirtier fact: 92.5% of these genomes carry two or more labelled rows
against 6.9% for oxacillin, and conditioned on having something to disagree
about the rates are 27.4% here and 24.6% there. TB is not labelled worse, it is
labelled more, and this database records every disagreement.

500 of them were sampled, 412 passed QC, and the model scored them. **Every
figure here is a prediction.** These genomes have no label, were excluded from
training and from the feature selection that chose the matrix's columns, and 410
of the 412 share a lineage cluster with the training set.

| | |
|---|---|
| Genomes scored | 412 |
| Median probability | **0.0066** |
| Confident susceptible (p < 0.1) | 304 |
| Uncertain (0.1 ≤ p ≤ 0.9) | 29 |
| Confident resistant (p > 0.9) | 79 |
| Agreement with the curated `rpoB` rule | **95.9%** |
| `rpoB` carriage in the stratum | 0.250 |
| `rpoB` carriage in the clean set | 0.520 |
| In a training lineage cluster | 410 of 412 |

The band [0.1, 0.9] was fixed as a module constant before a single stratum
probability was looked at, so that "the model finds them uncertain" could not be
a claim available for any distribution.

**The pre-registration asked a question with two possible answers and got the
first one.** It said: if the model splits the stratum confidently and agrees with
the curated rule, the contradictions were curation noise; if it puts them near
0.5, they are borderline isolates and the laboratories disagreed for a reason.
383 of 412 (93%) are confident, only 29 are undecided, and the model agrees with
the determinant rule for 95.9% of them.

Against the determinant rule, genome by genome:

| | model S | model R |
|---|---|---|
| **no curated variant** | 302 | 7 |
| **curated variant** | 10 | 93 |

The carriage comparison points the same way. `rpoB` carriage is 25.0% in the
stratum against 52.0% in the clean set. If the conflicted genomes were simply
borderline resistant isolates — the generous reading, and the one the stratum
design was built on — carriage should sit near the clean set's. It sits at less
than half, which points at a good share of them being genotypically susceptible
and their R rows being curation noise. The pre-run sample measured the same
direction on different absolute levels (20.0% against 34.7% on 75 genomes).

What this is not: a held-out test set. There is nothing to score against, and 410
of 412 have relatives in the training set. The 17 disagreements with the curated
rule are the interesting rows, and nothing in this run can say which side of
them is right.

## The predictions, scored

| Prediction | Measured | |
|---|---|---|
| Grouped AUROC (gradient boosting) > 0.95 | 0.9917 | ✓ |
| Baseline-to-full-model gap < 0.02, either direction | 0.0012 | ✓ |
| > 20% of top 50 features on the curated list | 6% | ✗ — the metric, not the model |
| Optimism (random − grouped) < 0.05 | 0.0046 | ✓ |
| Lineage grouping costs almost nothing | 0.0046 | ✓ |

Four of five, and the fifth is the most interesting line in the table because
the model did the opposite of what the failing number says.

**The concordance metric is badly specified, and this run is where that became
undeniable.** `known_mechanism_fraction` counts how many of the *top 50* feature
names contain a curated gene token. Three do, so it reports 3/50 = 6%, against a
threshold of 20%. But only 18 of the 320 features have nonzero importance, so 32
of those 50 rows are padding with importance exactly 0.0, and `rpoB` holds ranks
1 and 2 with 89.6% of the importance mass. Three readings of the same run:

* 3 of 50 = 6% — fails
* 3 of 18 = 16.7% — fails
* 89.6% of the importance mass — passes by a distance

The metric answers "how many names in a fixed window contain the token", and
every reader of it, me included, has read it as "how much of what the model used
is explained". Those are different questions and on this run they give opposite
answers.

This is the same mistake run four recorded from the other direction. There the
threshold was unachievable because the gene list was short; here it is
unachievable because the window is long. Both times the fix is the same: **the
right prediction is about the rank and the importance share of the determinant,
not about a count inside an arbitrary top-N.** Nothing in this document
redefines the metric to make the prediction pass, and the raw figure stays as
the pipeline reported it: the run was pre-registered against the count, and the
count is what scores it. The prediction failed.

### The measurement that replaced it

`rank_known_mechanisms` was written after this run and reports two numbers that
no window can move:

* `known_mechanism_best_rank` — the position of the highest-ranked curated
  feature, against `scored_features` as the denominator.
* `known_mechanism_importance_share` — the curated features' share of the
  model's positive importance mass.

Negative importance is clipped to zero before the mass is summed. A negative
permutation importance means the model did marginally better with the feature
shuffled, which is noise and not signal pointing the other way; left signed it
would shrink the denominator and hand the curated features a share they did not
earn.

Both numbers sit next to the old count in `concordance.json` and in the report,
which now says in a sentence which of them is load-bearing. The count was kept
rather than replaced because two runs — this one and run four — were
pre-registered against it, and a metric that is rewritten until its own
prediction passes has stopped being a prediction.

Running it over the three runs whose feature attribution survives on disk is
what justifies the redesign, because the count cannot tell them apart and the
new numbers separate them completely:

| Run | Curated list | Old count | Best rank | Of | Share of mass |
|---|---|---|---|---|---|
| Three — meropenem in *P. aeruginosa* | acquired carbapenemases | 1/50 = 2% | 43 | 745 | 0.2% |
| Four — oxacillin in *S. aureus* | `mecA`–`mecD` | 1/50 = 2% | 1 | 242 | 19.8% |
| Five — rifampin in *M. tuberculosis* | `rpoB` | 3/50 = 6% | 1 | 320 | 89.6% |

Three runs, old counts of 2%, 2% and 6% — indistinguishable, and all three
"fail". The new pair says three different things. In run five the determinant
*is* the model. In run four `mecA` leads the ranking but carries a fifth of the
mass, which is exactly the picture that document describes: a determinant that
travels with the clonal background it sits in, so the model spends most of its
signal on lineage markers. In run three the curated list is the acquired
carbapenemases, and the best of them is at rank 43 of 745 carrying 0.2% of the
mass — the model is barely using them, and that is the only one of the three
where the low count and the mechanism agree. `docs/pseudomonas.md` already
explains why: the acquired carbapenemases are real but rare in that collection,
meropenem resistance there runs mostly through porin loss and efflux, and
permutation importance ranks a rare determinant low when correlated features
can cover for it. The new pair puts a number on "barely".

Two notes on where those rows come from. Runs three and four predate the
measurement, so stage 05 was re-run for each to produce a `concordance.json`
carrying it; no model was refitted and the runs' own reports are untouched. For
run five, whose attribution is seeded permutation importance, the re-run
returned a byte-identical `importance.tsv`. Run four's is elastic-net
coefficients, which differ from the archived table in the thirteenth
significant digit — BLAS non-determinism, not a changed result; `mecA`'s
coefficient is 15.798593678665 either way, and neither the rank nor the share
moves. Run three's archived figures never included an `importance.tsv`, so
there was nothing to compare its re-run against; its attribution is seeded
permutation importance, which ought to reproduce, but that is an expectation
here and not a check.

And one honest limit: outside the window that was mapped against a reference,
only the feature *name* is tested against the curated list. A k-mer or unitig
that would have mapped to a curated gene is missed, so the best rank is a lower
bound on agreement and never an upper one. On these three runs no reference
FASTA was configured at all, so every match above is by name.

## What this run got wrong

**Genome ids were rounded into each other in the report.** `_table` gave every
non-float column a `.4f` float format, and tabulate parses any column that
*looks* numeric before applying it. A BV-BRC accession is a name that happens to
contain a dot, not a quantity, so `1773.41410` and `1773.4141` both printed as
`1773.4141` — two different genomes, one unresolvable id, appearing twice in the
same table with different probabilities. That is how it was caught: by reading
the generated page, not by an assertion.

The ids in `stratum_predictions.tsv` were always correct; only the rendered page
was wrong, which is the failure mode this project keeps finding — the number is
right and the page says something false. Fixed by leaving string columns to
tabulate verbatim, with two tests. Blank cells in such a column also printed as
`nan`, which in a column of laboratory methods reads as a method that failed
rather than one that was never recorded.

**The report says "Recovered determinants: `none`" on a run whose top two
features are `rpoB`.** `recovered_genes` is built only from the `maps_to`
column, which is populated by reference-sequence alignment, and this run
configures no reference FASTA. So the field is empty because a step was never
switched on, and it prints next to "features matching a known mechanism: 3" in a
way that reads as the two contradicting each other. Left as it is, with the
concordance metric, rather than patched into looking right.

**`parC`/`parE` would have been inherited again.** The `qrdr` group was
overridden to `[gyrA, gyrB]` before the run on the measurement that
*M. tuberculosis* has no topoisomerase IV — zero `parC` and `parE` rows across
all 15,790 variant rows in the pre-run sample. This is the one place run four's
error was caught a run early rather than a run late, and only because the
carriage was measured first.

## The fluoroquinolone labels, measured for a run that has not started

An open question from this run was what to do about `ofloxacin`: BV-BRC carries
82,312 ofloxacin phenotype rows for taxon 1773 and TB-Profiler names no such
drug, so those labels cannot be annotated by the tool this species needs.
Measuring it closed the question in the cheapest possible direction and opened
a worse one.

**The ofloxacin gap is narrow.** TB-Profiler's output on this run's 1,085
genomes names 19 drugs and ofloxacin is not among them, but the determinants
are there under other names: of the 159 genomes carrying any fluoroquinolone
determinant, the variant sets reported under `levofloxacin` and `moxifloxacin`
were *identical in every one*, without a single exception, and all of them sat
in `gyrA` (154) or `gyrB` (11). On the label side, ofloxacin and moxifloxacin
agree on 99.46% of the 37,840 genomes all three drugs label cleanly. An
ofloxacin run would be a moxifloxacin run to within half a percent, so there is
nothing to recover here.

**Levofloxacin is the one that does not fit.** The same three-way comparison:

| Pair | Agreement |
|---|---|
| ofloxacin vs moxifloxacin | 0.9946 |
| ofloxacin vs levofloxacin | 0.7710 |
| levofloxacin vs moxifloxacin | 0.7697 |

On those 37,840 shared genomes the resistance rates are ofloxacin 5.72%,
moxifloxacin 5.50%, levofloxacin **27.65%** — a five-fold difference between
drugs whose resistance runs through the same `gyrA` QRDR substitutions, which
the paragraph above measured as one determinant set reported twice. And the
disagreement is not symmetric, which is what rules out noise in all three
labels: **8,464 genomes are resistant to levofloxacin while susceptible to both
of the others, against 123 in the reverse direction.**

BV-BRC's own measurement column says which label is wrong. Among rows marked
resistant:

| | MIC median | Quartiles | At or below the 1.0 µg/mL critical concentration |
|---|---|---|---|
| Discordant (levo-R, oflox-S, moxi-S) | 0.5 | 0.5–0.5 | 99.23% |
| Concordant (levo-R, oflox-R) | 4.0 | 4.0–8.0 | 6.50% |

The discordant "resistant" rows sit at half the WHO critical concentration for
levofloxacin in *M. tuberculosis* — their own measurement calls them
susceptible. The concordant ones sit two to eight times above it.

**The limit of that evidence, stated plainly.** Only 261 of the 8,725
discordant resistant rows carry an MIC at all (3.0%), and 123 of the 2,210
concordant ones (5.6%); `testing_standard` is blank on effectively all of them.
The MIC comparison is drawn from a small minority of rows and it is consistent
in that minority, which makes a breakpoint or curation error the best
explanation — not a demonstrated one. Nothing here was used to relabel a
genome and nothing should be: `src/amrml/drugs.py` still treats all three as
distinct molecules, which is the only safe default.

What this is for: no completed run is affected, because the project's
levofloxacin run is on *K. pneumoniae*, not TB. It is a reason not to start a TB
fluoroquinolone run on these levofloxacin labels as they stand, and a reason to
prefer moxifloxacin if one is started. The measurement is
`docs/tuberculosis-figures/fluoroquinolone_labels.summary.json`, reproduced by
`scripts/tb-labels/fluoroquinolones.py`.

## Cost

21 hours 40 minutes wall clock on 8 cores, 1,250 assemblies, 5.4 GB of
intermediates, 1,098 pipeline steps. Almost all of it is TB-Profiler: 1,085
genomes profiled one at a time, against database `who_v3`.

TB-Profiler replaces AMRFinderPlus on this species rather than joining it.
`amrfinder -l` lists 32 organisms on database 2026-10-29.1 and no
*Mycobacterium* is among them, so on a run whose whole subject is a point
mutation it would have contributed no mechanism to the matrix at all.

## Reproducing it

```
snakemake --config config_path=config.tuberculosis.yaml --cores 8
python scripts/lineage_confounding.py --config config.tuberculosis.yaml
python scripts/assembly_lengths.py --config config.tuberculosis.yaml \
    --out docs/tuberculosis-figures/assembly_length.summary.json
```

TB-Profiler lives in its own conda environment, because installing it into
`amrml-bio` downgrades `ncbi-amrfinderplus` from 4.2.22 to 4.2.7 and changes the
`mash` build. Both are on `PATH` for the run and neither shadows the other —
`tb-profiler`'s shebang names its own interpreter absolutely:

```
PATH="$CONDA/envs/amrml-bio/bin:$CONDA/envs/amrml-tb/bin:$PATH" snakemake ...
```

The last of those is not a result of this run; it is what
`tests/test_tuberculosis_config.py` reads to check that the QC length window
admits the species the profile names. That check used to compare against
medians hard-coded in the test file, which said "measured" without saying from
what and had drifted a few kilobases from the runs. It now reads the run's own
QC table, archived beside the other figures, and checks the whole passing
distribution rather than its middle: on this collection 1,085 assemblies passed
QC spanning 4,140,311 to 4,539,435 bases inside a window of 3.8–4.8 Mb, so the
window has room at both ends. Three of the six profiles have such a summary;
`config.ecoli.yaml` and the two *K. pneumoniae* pilots predate it and their
working directories are gone, so their windows stay unchecked and the test
skips rather than filling them from a reference genome, which would answer a
different question.

Artefacts are in `docs/tuberculosis-report/` and `docs/tuberculosis-figures/`.
