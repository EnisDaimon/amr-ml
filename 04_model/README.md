# 04_model — nested cross-validation under each CV scheme

| | |
|---|---|
| **Inputs** | `03_features/features.npz`, `03_features/clusters.tsv`, `01_fetch/labels.tsv` |
| **Outputs** | `summary.csv`, `optimism.csv`, `predictions.tsv`, `fold_metrics.tsv`, `leakage.tsv`, `baselines.tsv`, `best_params.json`, `dataset.json` |

`train.py` evaluates every model under every configured scheme, so the output
holds both numbers: what random K-fold claims, and what survives when folds
respect lineage boundaries.

## Decisions worth knowing

**The inner loop uses the same scheme as the outer loop.** Tuning on random
inner folds while scoring on grouped outer folds leaks population structure back
in through the chosen hyperparameters. When grouping leaves too few usable inner
folds the code falls back to stratified random ones and records that in the
`inner_scheme` column — a visible degradation, not a silent one.

**Folds whose test set holds one class are dropped.** AUROC is undefined there,
and keeping them would surface as `nan` several files later.

**Leakage is audited, not assumed.** `leakage.tsv` reports, per fold, how many
lineage clusters appear on both sides of the split. For a grouped scheme it must
be zero, and `train.py` refuses to start if it is not.

**Both error rates are reported.** A *very major error* — a resistant isolate
called susceptible — means a patient receives an antibiotic that will not work.
A *major error* is the reverse. They are not interchangeable, and a single
accuracy figure hides the difference.

**The `known_genes` baseline is the bar that matters.** "Call resistant if any
curated determinant is present" is the rule a clinical laboratory already
applies. A learned model that cannot beat it has not earned deployment.


## Scoring the genomes with no label

`predict_stratum.py` is the only stage in the pipeline that produces a
prediction rather than a measurement, and it is built to keep saying so.

`nested_cv` deliberately produces no usable estimator: every model it fits is
discarded once its fold is scored, because what it measures is how the
*procedure* generalises. Scoring genomes outside the labelled set is the
opposite task and needs exactly one fitted model, so `fit_final_model` fits one
on every labelled genome, choosing hyperparameters on grouped inner folds.

What that model cannot give is an error estimate for what it then scores. These
genomes have no label, and they share lineages with the training set — the
`cluster_in_training` column marks which ones, where the run groups by lineage.
Under Mash clustering the column is left empty rather than guessed: placing a
new genome in a distance-cut cluster means sketching it against the labelled
collection, which this stage does not do.

Every row therefore carries the curated determinant rule's own call beside the
model's, because that rule *is* measurable: on the TB sample it reaches 0.9800
balanced accuracy on the clean stratum. Where the two disagree, one of them is
wrong about a genome whose truth is unavailable, and saying which is not
something this stage can do.

The uncertainty band — `[0.1, 0.9]` — is a module constant fixed before any
stratum probability was looked at, so that "they came out uncertain" cannot
become a thing said about any distribution at all.
