# amr-ml

[![CI](https://github.com/EnisDaimon/amr-ml/actions/workflows/ci.yml/badge.svg)](https://github.com/EnisDaimon/amr-ml/actions/workflows/ci.yml)
[![Python 3.10+](https://img.shields.io/badge/python-3.10%2B-blue)](pyproject.toml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

Predicting antibiotic resistance from bacterial genomes — and measuring how much
of the apparent accuracy is an artefact of who is in the database.

> **On 708 real *K. pneumoniae* genomes, a model given nothing but lineage
> identity — no genes, no k-mers, no variants — scores AUROC 0.908 under random
> cross-validation and 0.500 under phylogeny-aware folds.** That is the bar any
> random-CV number has to clear before it means anything. The real gene-based
> model reaches 0.969 random / **0.914 phylogeny-aware** (logistic regression,
> the better of the two under grouping), and its top coefficient
> is *parC* S80I — the textbook quinolone mechanism. The same 704 genomes
> re-labelled for levofloxacin give 0.893 phylogeny-aware, and the gap between
> the two drugs turns out to be their breakpoints over the same mutations. See
> [`docs/pilot.md`](docs/pilot.md) and [`BENCHMARK.md`](BENCHMARK.md).

A k-mer model trained on a public collection of *Klebsiella pneumoniae* genomes
will happily report an AUROC near 0.95. Most of that number is usually not
biology. Public genome databases are full of outbreak isolates: dozens of
near-identical genomes from one clonal expansion, which a random train/test
split scatters across both sides. The model recognises the lineage, not the
mechanism, and is scored on genomes it has effectively already seen.

This pipeline reports both numbers, side by side, for every model:

- **random K-fold** — the usual, leaky protocol
- **phylogeny-aware** — folds grouped by lineage cluster, so a model must
  transfer to ancestry it has never encountered

The difference between them is the headline output.

> **Status.** The pipeline is complete and runs end to end on both simulated and
> real data, and all 382 tests pass. The worked example shown below comes from the
> **simulated** test profile, which is the only setting where the true causal
> features are known and the claims can therefore be checked. The real 708-genome
> runs — ciprofloxacin and levofloxacin — are in [`docs/pilot.md`](docs/pilot.md),
> a second species, 717 *E. coli* genomes, in [`docs/ecoli.md`](docs/ecoli.md),
> a third, 654 *P. aeruginosa* genomes against meropenem, in
> [`docs/pseudomonas.md`](docs/pseudomonas.md) — the run that found a confounder
> phylogeny-aware CV cannot detect — and a fourth, 715 *S. aureus* genomes
> against oxacillin, in [`docs/aureus.md`](docs/aureus.md), a positive control
> where the mechanism is known in advance and the four-gene baseline beats the
> gradient boosting model, and a fifth, 673 *M. tuberculosis* genomes against
> rifampin, in [`docs/tuberculosis.md`](docs/tuberculosis.md) — the run that
> showed the pipeline can surface a *point mutation* as the cause, and that a
> lineage-only model collapses from 0.73 AUROC to exactly 0.50 under grouped
> folds. They used curated AMR determinants and their
> per-gene mutation burden only, since Panaroo and `unitig-counter` have no
> osx-arm64 build. `BENCHMARK.md` records what has and has not been measured.

## Quickstart

```bash
git clone https://github.com/EnisDaimon/amr-ml.git && cd amr-ml
```

```bash
pip install -e ".[dev,workflow]"
```

```bash
snakemake --profile workflow/profiles/test
```

That installs whatever the index serves today, which is the right default for
trying the pipeline out. To install the stack the committed runs were actually
made with — read from their own `metrics.json`, and the combination CI's
`pinned` job exercises on every push — add the constraints file:

```bash
pip install -e ".[dev,workflow]" -c constraints.txt
```

That runs all six stages on 120 simulated genomes in about two minutes, with no
network access, no conda and no bioinformatics tools installed. It writes
`results/test/latest/report.md`. Without Snakemake:

```bash
python scripts/run_pipeline.py --config config.test.yaml
```

For a real run, create the full environment and point it at a drug:

```bash
conda env create -f environment.yml && conda activate amr-ml
```

```bash
snakemake --cores 16 --use-conda
```

## What the test profile shows

The simulation plants three signals in the labels: two genuine determinants
(a `qnrS1`-like acquired gene and a `gyrA` S83L-like point mutation) and one
**confounder** — the largest lineage is resistant through ancestry alone, with
almost no determinant carriage. That is a clonal outbreak as it appears in a
real database.

| Model | Random K-fold | Phylogeny-aware | Optimism |
|---|---|---|---|
| Gradient boosting | 0.894 | 0.702 | **0.193** |
| Logistic regression | 0.779 | 0.556 | **0.223** |
| `known_genes` baseline | 0.751 | **0.855** | — |

AUROC, mean over 4 outer folds, 120 genomes in 14 lineages. Both models lose
about 0.2 AUROC once folds stop leaking lineages, and logistic regression ends
up barely above chance.

And then the uncomfortable part: **the curated-gene rule beats both learned
models under honest validation.** "Call it resistant if a known determinant is
present" needs no training and no k-mer matrix, and here it transfers across
lineages better than anything the models learned. Where resistance comes down to
a handful of acquired genes, machine learning may have nothing to add over
looking those genes up — and under random K-fold you would never find out.

The rule cannot leak, because it does not learn, which is also the answer to the
obvious objection: the grouped numbers are low because the models were leaking,
not because grouping is unfair. [`BENCHMARK.md`](BENCHMARK.md) has the full
tables, the error rates, and the environment they were produced in.

The clustering recovers all 14 simulated lineages exactly, and the fold audit
confirms no lineage appears on both sides of any grouped split.

## Architecture

```mermaid
flowchart LR
    F["01_fetch<br/><small>BV-BRC metadata<br/>assemblies, QC</small>"]
    A["02_annotate<br/><small>Bakta/Prokka<br/>AMRFinderPlus, RGI</small>"]
    X["03_features<br/><small>pan-genome, unitigs<br/>lineage clusters</small>"]
    M["04_model<br/><small>nested CV<br/>random vs grouped</small>"]
    I["05_interpret<br/><small>SHAP, coefficients<br/>map k-mers to genes</small>"]
    R["06_report<br/><small>figures, metrics<br/>versioned report</small>"]

    F --> A --> X --> M --> I --> R
    X -. "clusters.tsv<br/>(the CV groups)" .-> M
```

[`docs/architecture.md`](docs/architecture.md) has the full DAG, including why
QC is a Snakemake checkpoint and where the labels are allowed to enter.

## Repository layout

```
01_fetch/        metadata, downloads, quality control
02_annotate/     annotation, AMRFinderPlus / RGI, pan-genome
03_features/     feature matrices, population structure
04_model/        nested cross-validation under each CV scheme
05_interpret/    attribution and mapping back to known mechanisms
06_report/       figures and the versioned report
src/amrml/       the library the stage scripts are thin wrappers around
workflow/        Snakemake rules, profiles, conda environments
tests/           382 tests, including an end-to-end run
config.yaml      every pipeline parameter
config.test.yaml the test profile, as an `extends:` overlay
```

Each numbered directory has its own README stating inputs, outputs, the external
tools it needs and the decisions worth knowing.

## Genomes that carry no label

A genome measured resistant once and susceptible once has no label. A majority
vote over it is a coin toss wearing a label's clothes, and on an even split it
returns whichever class the rounding rule favours — so stage 01 refuses to
label them. For *M. tuberculosis* and rifampin that is **11,263** genomes
against 33,179 kept, a quarter of the collection.

They are recorded in `conflicted.tsv` either way, with the counts behind each
disagreement and no `label` column. With `data.conflicted_stratum` on they are
also carried through the run and scored: a **prediction stratum**, reported
separately and never trained on.

The reason to bother is that the shape of the answer is informative whichever
way it comes out. Probabilities near 0.5 say these are genuinely borderline
isolates, which is what a low-level `rpoB` variant looks like at the bench —
two technicians, two breakpoint calls. A confident split says the contradiction
was curation noise and some of those genomes are recoverable. Both readings are
checked against the curated determinant rule, which *is* measurable.

What holds it up is that the stratum touches nothing label-aware. It shares the
assembly directory and the annotation rule with everything else — those are the
steps that must be identical between the two sets — and is kept out of
`genomes_pass.txt`, out of the training matrix, and out of the feature
selection that chooses the matrix's columns. It is projected onto those columns
afterwards instead. Stage 03's filters all read the whole matrix, so a genome
inside it helps choose the feature space whether or not it has a label, and
letting these in would quietly make this run incomparable with the four before
it.

It is not a held-out test set and the report says so before anything else: no
label to score against, and lineages shared with the training genomes.

## The cross-validation argument

Three things have to be right for the grouped number to mean anything.

**1. The groups must be real.** Lineages come from MinHash sketches → Mash
distances → hierarchical clustering cut at a configured Mash distance, not from
metadata labels. The default is 0.005; the real-data pilot is where that number
comes from, since the original 0.02 put 700 of 708 *K. pneumoniae* genomes in one
cluster and would have turned grouped folds back into random ones without
failing. On the simulated collection this recovers the planted lineages
exactly, which is checked by a test.

**2. The folds must actually be clean.** `leakage.tsv` reports, per fold, how
many clusters appear on both sides of the split. For a grouped scheme it must be
zero, `train.py` refuses to start if it is not, and the number is printed in the
report rather than asserted in prose.

**3. Tuning must not leak either.** The inner hyperparameter loop uses the same
scheme as the outer loop. Tuning on random inner folds while scoring on grouped
outer folds puts the structure back in through the chosen hyperparameters. When
grouping leaves too few usable inner folds, the code falls back to random ones
and records that in the `inner_scheme` column — visible, not silent.

Two further leaks are avoided by construction:

- The chi-squared feature screen that precedes gradient boosting lives **inside**
  the scikit-learn pipeline, so it is refitted on each training fold. Screening
  once over the full matrix is the most common way this analysis goes wrong.
- Only label-free filtering happens in stage 03. Frequency filters and
  redundancy collapsing never see a phenotype.

## Metrics

Reported per fold, then summarised as mean ± SD:

| Metric | Why it is here |
|---|---|
| AUROC | comparable across studies, and the number everyone quotes |
| AUPRC | ROC flatters a model when resistance is rare |
| Balanced accuracy, MCC | single figures that survive class imbalance |
| Sensitivity / specificity | per-class recall |
| **Very major error** | a resistant isolate called susceptible — the patient gets an antibiotic that will not work |
| **Major error** | a susceptible isolate called resistant — a drug needlessly withheld |

The two error rates are not interchangeable, which is why a single accuracy
figure is not enough.

Two baselines frame the results. `majority` is the floor. `known_genes` — call
an isolate resistant when any curated determinant for this drug is present — is
the rule a clinical microbiologist already applies without any machine learning,
and a model that cannot beat it has earned nothing.

## Configuration

Everything is in `config.yaml`: species and taxon, antibiotic, QC thresholds,
annotation tools, feature types and frequency filters, mutation-burden genes
and groups, clustering threshold,
model list, CV schemes and fold counts, and the known determinants used to judge
concordance. Nothing is hard-coded in the scripts.

A profile states only what it changes:

```yaml
# config.test.yaml
extends: config.yaml
data:
  source: simulated
```

To switch drug or species, change two lines:

```yaml
data:
  taxon_id: 562           # Escherichia coli
  antibiotic: meropenem
```

## Results

Each run writes `results/<utc-timestamp>_<antibiotic>/` and repoints
`results/latest` at it — nothing is overwritten in place. Every report stamps
the git revision, the Python and library versions, and the full configuration,
so a figure can always be traced back to what produced it.
[`docs/example-report/`](docs/example-report/) holds a committed example.

## Testing

```bash
pytest -m "not slow"
```

```bash
pytest
```

382 tests. The ones that matter most:

- **`test_cv.py`** — grouped folds share no cluster; random folds demonstrably
  do; every genome is tested exactly once; single-class folds are dropped.
- **`test_optimism.py`** — the project's headline claim, executable: on a
  collection with a confounded clonal expansion, random K-fold must score higher
  than grouped folds, and the interpretation stage must recover the planted
  determinants.
- **`test_end_to_end.py`** — all six stages on 40 genomes, checking that each
  stage's output is what the next one reads, that predictions cover every genome
  once per configuration, and that a rerun gets its own directory.
- **`test_metrics.py`** — the two error rates against a hand-built confusion
  matrix.
- **`test_prediction_stratum.py`** — the unlabellable genomes never reach the
  training matrix, the scored matrix carries the trained columns in the trained
  order, a feature set the stratum could not build stops the run instead of
  being filled with zeros, and turning the stratum on does not change a single
  simulated sequence.
- **`test_documented_numbers.py`** — every figure in this README,
  `BENCHMARK.md` and `docs/pilot.md` re-derived from the committed reports,
  including the headline paragraph above and the test count in this sentence,
  because a number copied into prose goes stale the next time the pipeline runs
  and still looks plausible. Each check was verified by perturbing the document
  and watching it fail.
- **`test_models.py`** — every hyperparameter in every search grid is checked
  against the installed scikit-learn, because version 1.10 removed
  `LogisticRegression(penalty=…)` and a hard-coded grid failed only once a run
  was already minutes in.

CI runs the unit tests on Python 3.10 and 3.12, resolves the Snakemake DAG,
executes the test profile, and uploads the resulting report as an artifact.

## Limitations

- **Real runs cover five species and four drug classes.** 708
  *K. pneumoniae* (ciprofloxacin, levofloxacin), 717 *E. coli*
  (ciprofloxacin), 654 *P. aeruginosa* (meropenem), 715 *S. aureus*
  (oxacillin) and 673 *M. tuberculosis* (rifampin, via TB-Profiler and the WHO
  v3 catalogue) — curated AMR determinants only, no pan-genome or k-mer features,
  since Panaroo and `unitig-counter` have no osx-arm64 build, and no
  geographically held-out validation set. The worked example in this README is
  still simulated data.
- **Phylogeny-aware CV is necessary but not sufficient.** The
  *P. aeruginosa* run scores 0.936 under leave-one-cluster-out while leaning on
  a fluoroquinolone mutation to predict a carbapenem: a non-causal marker that
  spreads horizontally across lineages and therefore survives grouping intact.
  Nothing in this pipeline detects that automatically — reading the feature
  table is not optional. See [`docs/pseudomonas.md`](docs/pseudomonas.md). The
  co-resistance ablation that measures it is a pipeline stage from the fourth
  run on, declared per profile under `interpret.ablation`. The
  *M. tuberculosis* run makes the point sharply: off-target determinants alone
  reach grouped AUROC 0.9486, 95.8% of the full model's, using nothing that
  causes rifampin resistance, and they lose only 0.0102 to grouping because
  co-resistance tracks treatment history rather than lineage. See
  [`docs/tuberculosis.md`](docs/tuberculosis.md).
- **The labels can be wrong in ways no model will tell you about.** On
  *M. tuberculosis*, BV-BRC's `levofloxacin` phenotypes disagree with
  `ofloxacin` and `moxifloxacin` on 8,464 of the 37,840 genomes all three label
  cleanly, almost all in one direction, while those two agree with each other on
  99.46%. All three run through the same `gyrA` QRDR substitutions — TB-Profiler
  reports one determinant set under two of the names — so the discrepancy is in
  the labels. Among resistant rows carrying an MIC, the discordant ones sit at
  half the WHO critical concentration. No run was affected; the project's
  levofloxacin run is on *K. pneumoniae*. Measured before a TB fluoroquinolone
  run was started, which is the only reason it cost nothing. See
  [`docs/tuberculosis.md`](docs/tuberculosis.md).
- **A curated-hit count inside a fixed top-N is not a measure of agreement.**
  Three runs scored 2%, 2% and 6% on `known_mechanism_fraction` and are not
  remotely alike: the curated mechanism sits at rank 43 of 745 features with
  0.2% of the importance mass in *P. aeruginosa*, at rank 1 of 242 with 19.8%
  in *S. aureus*, and at rank 1 of 320 with 89.6% in *M. tuberculosis*.
  `rank_known_mechanisms` reports the rank and the share, which no window can
  move, alongside the old count — which is kept unchanged because runs were
  pre-registered against it, and still fails where it failed. See
  [`docs/tuberculosis.md`](docs/tuberculosis.md).
- **The optimism gap measures transportability, not purity.** The *S. aureus*
  run has the project's largest gap (0.0528) and its soundest model: `mecA` is
  genuinely causal but lineage-bound, so grouped folds penalise it for
  travelling with its clonal complexes. A large gap means a random-fold score
  will not survive unseen lineages; it says nothing about whether the model
  learned biology. Nothing here tells the two apart automatically. See
  [`docs/aureus.md`](docs/aureus.md).
- **Lineage clustering is all-pairs**, which gets uncomfortable past a few
  thousand genomes. `mash dist` or PopPUNK output can be supplied with
  `--distances`; the clustering threshold is a blunt instrument either way.
- **The built-in k-mer counter is a fallback.** For real collections, use
  `unitig-counter` or DBGWAS, which collapse the de Bruijn graph instead of
  enumerating every k-mer.
- **Exact-containment feature mapping is strict.** It suits simulated markers;
  real unitigs need `blast_features`.
- **One antibiotic per run.** Two drugs have been run over the same genomes and
  compared, but nothing models cross-resistance jointly.
- **BV-BRC field names change between releases.** If a query starts returning
  empty frames, check the API docs before assuming the code is wrong.

## References

- BV-BRC — <https://www.bv-brc.org/> (the data API cores used here: `genome`,
  `genome_amr`, `genome_sequence`. `www.bv-brc.org/api` serves a bot challenge to
  non-browser clients; this code queries `p3.theseed.org/services/data_api`)
- Earle et al. 2016, *Identifying lineage effects when controlling for population
  structure improves power in bacterial association studies*, Nat Microbiol
- Lees et al. 2018, *pyseer: a comprehensive tool for microbial pangenome-wide
  association studies*, Bioinformatics
- Jaillard et al. 2018, *A fast and agnostic method for bacterial GWAS*
  (DBGWAS), PLoS Genet
- Feldgarden et al. 2021, AMRFinderPlus, Sci Rep
- Ondov et al. 2016, *Mash: fast genome and metagenome distance estimation*,
  Genome Biol

## License

MIT — see [LICENSE](LICENSE).
