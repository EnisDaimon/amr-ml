# AMR prediction report — rifampin

Generated 2027-01-01T11:12:38+00:00 · revision `34d1623`

## Headline

Random K-fold reports **AUROC 0.995** for `logistic_regression`; grouping folds by lineage brings the same model to **0.990** — an optimism of **0.006 AUROC**. The smaller number is the one that describes performance on a lineage the model has not seen.

## Dataset

| field              |     value |
|:-------------------|----------:|
| genomes            | 673       |
| features           | 320       |
| resistant          | 351       |
| susceptible        | 322       |
| resistance_rate    |   0.5215  |
| clusters           |  17       |
| largest_cluster    | 208       |
| singleton_clusters |   1       |
| feature_density    |   0.01987 |


### Genomes removed by QC

| reason            |   genomes |
|:------------------|----------:|
| contigs>500       |        61 |
| contamination>5.0 |        52 |
| n50<20000         |        20 |
| length>4800000    |        12 |
| length<3800000    |        11 |
| completeness<95.0 |         7 |


### Population structure

|   cluster |   genomes |   resistant |   resistance_rate | lineage_label   |
|----------:|----------:|------------:|------------------:|:----------------|
|         3 |       208 |         165 |            0.7930 | lineage2.2      |
|         7 |       104 |          33 |            0.3170 | lineage4.1      |
|         9 |       100 |          56 |            0.5600 | lineage4.3      |
|         4 |        55 |          20 |            0.3640 | lineage3        |
|         2 |        37 |           9 |            0.2430 | lineage1.2      |
|        14 |        31 |          13 |            0.4190 | lineage4.8      |
|         8 |        30 |          21 |            0.7000 | lineage4.2      |
|         1 |        27 |           3 |            0.1110 | lineage1.1      |
|         5 |        23 |           7 |            0.3040 | lineage3.1      |
|        10 |        17 |           4 |            0.2350 | lineage4.4      |
|        12 |        10 |           7 |            0.7000 | lineage4.6      |
|        11 |         8 |           4 |            0.5000 | lineage4.5      |
|        15 |         8 |           2 |            0.2500 | lineage4.9      |
|         6 |         6 |           5 |            0.8330 | lineage4        |
|        13 |         6 |           2 |            0.3330 | lineage4.7      |

_2 further row(s) omitted._


![Cluster size distribution](figures/clusters.png)

## Model performance

Nested cross-validation: hyperparameters tuned in an inner loop that uses the same splitting scheme as the outer loop.

The tables below average AUROC over the outer folds. The ROC and precision-recall figures instead pool every out-of-fold prediction into one curve, so their AUC will not match the table exactly — a pooled curve weights large folds more heavily and is sensitive to scores being incomparable between folds.

| model               | scheme          |   auroc_mean |   auroc_std |   auprc_mean |   balanced_accuracy_mean |   sensitivity_mean |   specificity_mean |   very_major_error_mean |   major_error_mean |   folds | inner_scheme    |
|:--------------------|:----------------|-------------:|------------:|-------------:|-------------------------:|-------------------:|-------------------:|------------------------:|-------------------:|--------:|:----------------|
| gradient_boosting   | phylogeny_aware |       0.9917 |      0.0123 |       0.9895 |                   0.9795 |             0.9776 |             0.9814 |                  0.0224 |             0.0186 |       5 | phylogeny_aware |
| logistic_regression | phylogeny_aware |       0.9898 |      0.0127 |       0.9850 |                   0.9798 |             0.9783 |             0.9814 |                  0.0217 |             0.0186 |       5 | phylogeny_aware |
| gradient_boosting   | random          |       0.9963 |      0.0031 |       0.9963 |                   0.9792 |             0.9800 |             0.9783 |                  0.0200 |             0.0217 |       5 | random          |
| logistic_regression | random          |       0.9954 |      0.0035 |       0.9953 |                   0.9836 |             0.9857 |             0.9814 |                  0.0143 |             0.0186 |       5 | random          |


Every metric, including standard deviations, is in `summary.csv`.

### Optimism from population structure

| model               |   random |   phylogeny_aware |   optimism |
|:--------------------|---------:|------------------:|-----------:|
| logistic_regression |   0.9954 |            0.9898 |     0.0056 |
| gradient_boosting   |   0.9963 |            0.9917 |     0.0046 |


![Optimism](figures/optimism.png)

![ROC curves](figures/roc.png)

![Precision-recall curves](figures/pr.png)

### Baselines

`majority` is the floor. `known_genes` calls an isolate resistant when any curated determinant for this drug is present — the rule a clinical laboratory would apply without any model, and the bar a learned model has to clear to be worth deploying.

| model       | scheme          |   auroc |   balanced_accuracy |   sensitivity |   specificity |   very_major_error |
|:------------|:----------------|--------:|--------------------:|--------------:|--------------:|-------------------:|
| known_genes | phylogeny_aware |  0.9764 |              0.9764 |        0.9715 |        0.9814 |             0.0285 |
| known_genes | random          |  0.9807 |              0.9807 |        0.9800 |        0.9814 |             0.0200 |
| majority    | phylogeny_aware |  0.5000 |              0.5000 |        0.8000 |        0.2000 |             0.2000 |
| majority    | random          |  0.5000 |              0.5000 |        1.0000 |        0.0000 |             0.0000 |


### Fold audit

`shared_clusters` must be 0 for every fold of a grouped scheme.

|   fold |   n_train |   n_test |   train_clusters |   test_clusters |   shared_clusters | model               | scheme          |
|-------:|----------:|---------:|-----------------:|----------------:|------------------:|:--------------------|:----------------|
|      0 |       538 |      135 |               17 |              15 |                15 | logistic_regression | random          |
|      1 |       538 |      135 |               16 |              16 |                15 | logistic_regression | random          |
|      2 |       538 |      135 |               17 |              15 |                15 | logistic_regression | random          |
|      3 |       539 |      134 |               17 |              14 |                14 | logistic_regression | random          |
|      4 |       539 |      134 |               17 |              15 |                15 | logistic_regression | random          |
|      0 |       538 |      135 |               17 |              15 |                15 | gradient_boosting   | random          |
|      1 |       538 |      135 |               16 |              16 |                15 | gradient_boosting   | random          |
|      2 |       538 |      135 |               17 |              15 |                15 | gradient_boosting   | random          |
|      3 |       539 |      134 |               17 |              14 |                14 | gradient_boosting   | random          |
|      4 |       539 |      134 |               17 |              15 |                15 | gradient_boosting   | random          |
|      0 |       454 |      219 |               13 |               4 |                 0 | logistic_regression | phylogeny_aware |
|      1 |       569 |      104 |               16 |               1 |                 0 | logistic_regression | phylogeny_aware |
|      2 |       546 |      127 |               15 |               2 |                 0 | logistic_regression | phylogeny_aware |
|      3 |       553 |      120 |               10 |               7 |                 0 | logistic_regression | phylogeny_aware |
|      4 |       570 |      103 |               14 |               3 |                 0 | logistic_regression | phylogeny_aware |
|      0 |       454 |      219 |               13 |               4 |                 0 | gradient_boosting   | phylogeny_aware |
|      1 |       569 |      104 |               16 |               1 |                 0 | gradient_boosting   | phylogeny_aware |
|      2 |       546 |      127 |               15 |               2 |                 0 | gradient_boosting   | phylogeny_aware |
|      3 |       553 |      120 |               10 |               7 |                 0 | gradient_boosting   | phylogeny_aware |
|      4 |       570 |      103 |               14 |               3 |                 0 | gradient_boosting   | phylogeny_aware |


## Interpretation

| feature                    |   importance | direction   |
|:---------------------------|-------------:|:------------|
| mut_burden:rpoB>=1         |       0.1175 | unknown     |
| amr_gene:rpoB_S450L        |       0.0200 | unknown     |
| amr_gene:embB_M306I        |       0.0118 | unknown     |
| mut_burden:embB>=1         |       0.0008 | unknown     |
| mut_burden:katG>=1         |       0.0007 | unknown     |
| mut_burden:coresistance>=1 |       0.0005 | unknown     |
| amr_gene:inhA_c.-777C>T    |       0.0004 | unknown     |
| mut_burden:coresistance>=4 |       0.0004 | unknown     |
| mut_burden:qrdr>=1         |       0.0004 | unknown     |
| amr_gene:rpsL_K43R         |       0.0003 | unknown     |
| amr_gene:embB_Q497R        |       0.0002 | unknown     |
| amr_gene:rpoB_D435V        |       0.0002 | unknown     |
| amr_gene:embB_M306V        |       0.0001 | unknown     |
| mut_burden:gyrA>=1         |       0.0001 | unknown     |
| amr_gene:katG_S315T        |       0.0001 | unknown     |
| amr_gene:rrs_n.514A>C      |       0.0001 | unknown     |
| mut_burden:coresistance>=3 |       0.0001 | unknown     |
| mut_burden:rpsL>=1         |       0.0000 | unknown     |
| amr_gene:pncA_V125G        |       0.0000 | unknown     |
| amr_gene:pncA_T76P         |       0.0000 | unknown     |
| amr_gene:pncA_T160P        |       0.0000 | unknown     |
| amr_gene:pncA_V139A        |       0.0000 | unknown     |
| amr_gene:pncA_V128G        |       0.0000 | unknown     |
| amr_gene:alr_L89R          |       0.0000 | unknown     |
| amr_gene:pncA_T142P        |       0.0000 | unknown     |

_25 further row(s) omitted._


### Concordance with known mechanisms

Where the curated mechanism sits in the ranking, and how much of the model's signal it carries. These two numbers do not depend on a window; the count below them does, and is kept only because runs were pre-registered against it:

|   best rank of a curated feature |   scored features |   features carrying any signal |   curated share of importance mass |
|---------------------------------:|------------------:|-------------------------------:|-----------------------------------:|
|                                1 |               320 |                             18 |                             0.8959 |


|   top_n |   features matching a known mechanism |   fraction |
|--------:|--------------------------------------:|-----------:|
|      50 |                                     3 |     0.0600 |


The highest-ranked curated feature is rank 1 of 320 scored features, and curated features carry 89.6% of the model's positive importance mass. Only 18 features carry any importance at all, so the curated fraction above is taken over a window of 50 rows of which at least 32 are importance 0.0; it measures the size of that window, not the model.

Recovered determinants: not measured. No reference FASTA is configured, so features were never aligned against one and there is nothing for this list to be built from — it is empty because the question was not asked, not because nothing was found. The curated genes matched by feature name are `rpoB`, which is a weaker claim: the symbol is in the feature's name, not the sequence in the gene.

The high-importance features whose names carry no curated gene symbol are listed below. With no reference FASTA configured nothing was aligned, so this is a name test and not a mapping: a feature here is one the curated list does not name, which is weaker than one shown to match nothing known. These are the rows worth a second look — occasionally a novel association, far more often a lineage marker that survived grouping:

- `amr_gene:embB_M306I`
- `mut_burden:embB>=1`
- `mut_burden:katG>=1`
- `mut_burden:coresistance>=1`
- `amr_gene:inhA_c.-777C>T`
- `mut_burden:coresistance>=4`
- `mut_burden:qrdr>=1`
- `amr_gene:rpsL_K43R`
- `amr_gene:embB_Q497R`
- `amr_gene:embB_M306V`

## Prediction stratum — genomes with no label

**Everything in this section is a prediction, not a measurement.** These genomes were measured more than once for this drug and the measurements contradicted each other, so they carry no label: there is nothing here to score the model against, and no cross-validation scheme can change that. They were excluded from training, from the feature selection that chose the matrix's columns, and from every number reported above.

| field                      | value             |
|:---------------------------|:------------------|
| genomes                    | 412               |
| model                      | gradient_boosting |
| scheme                     | phylogeny_aware   |
| inner_scheme               | phylogeny_aware   |
| trained_on                 | 673               |
| probability_median         | 0.0066            |
| confident_susceptible      | 304               |
| uncertain                  | 29                |
| confident_resistant        | 79                |
| uncertain_band             | [0.1, 0.9]        |
| determinant_carriage       | 0.25              |
| agreement_with_determinant | 0.9587            |
| in_a_training_cluster      | 410               |


The model splits most of them confidently, which points at the laboratory disagreement being curation noise rather than biology. A probability inside [0.1, 0.9] is counted as undecided; the band was fixed before any stratum probability was looked at.

`known_gene_call` is the curated determinant rule applied to the same genome, and the model agrees with it for **95.9%** of them. Where the two disagree, one of them is wrong about a genome whose truth is unavailable — which is the honest summary of this whole table.

**410 of 412 sit in a lineage cluster the model trained on.** Their probabilities carry the optimism this project exists to measure: the model has seen their relatives. The `cluster_in_training` column marks them per genome, and a reader comparing the two halves of this table is comparing a familiar lineage against an unfamiliar one, not two random samples.

The most and least confident genomes:

| genome_id   |   probability |   known_gene_call |   model_call |   agrees_with_determinant |   n_measurements |   n_resistant |   n_susceptible | methods   | lineage_label   |   cluster_in_training |
|:------------|--------------:|------------------:|-------------:|--------------------------:|-----------------:|--------------:|----------------:|:----------|:----------------|----------------------:|
| 1773.39519  |        1.0000 |                 1 |            1 |                         1 |                2 |             1 |               1 |           | lineage2.2      |                     1 |
| 1773.43204  |        1.0000 |                 1 |            1 |                         1 |                2 |             1 |               1 |           | lineage4.3      |                     1 |
| 1773.42948  |        1.0000 |                 1 |            1 |                         1 |                2 |             1 |               1 |           | lineage2.2      |                     1 |
| 1773.42706  |        1.0000 |                 1 |            1 |                         1 |                2 |             1 |               1 |           | lineage2.2      |                     1 |
| 1773.42695  |        1.0000 |                 1 |            1 |                         1 |                2 |             1 |               1 |           | lineage4.3      |                     1 |
| 1773.42546  |        1.0000 |                 1 |            1 |                         1 |                3 |             2 |               1 | MIC       | lineage2.2      |                     1 |
| 1773.42537  |        1.0000 |                 1 |            1 |                         1 |                3 |             2 |               1 | MIC       | lineage2.2      |                     1 |
| 1773.31511  |        1.0000 |                 1 |            1 |                         1 |                2 |             1 |               1 |           | lineage3        |                     1 |
| 1773.42114  |        1.0000 |                 1 |            1 |                         1 |                3 |             2 |               1 | MIC       | lineage4.3      |                     1 |
| 1773.41408  |        1.0000 |                 1 |            1 |                         1 |                3 |             2 |               1 | MIC       | lineage3.1      |                     1 |
| 1773.40949  |        0.0001 |                 0 |            0 |                         1 |                3 |             2 |               1 | MIC       | lineage4.9      |                     1 |
| 1773.18431  |        0.0001 |                 0 |            0 |                         1 |                3 |             1 |               2 |           | lineage4.3      |                     1 |
| 1773.37020  |        0.0001 |                 0 |            0 |                         1 |                2 |             1 |               1 |           | lineage2.2      |                     1 |
| 1773.36728  |        0.0000 |                 1 |            0 |                         0 |                2 |             1 |               1 |           | lineage4.2      |                     1 |
| 1733.3038   |        0.0000 |                 0 |            0 |                         1 |                2 |             1 |               1 |           | lineage4.4      |                     1 |
| 1733.8764   |        0.0000 |                 0 |            0 |                         1 |                2 |             1 |               1 |           | lineage2.2      |                     1 |
| 1773.41451  |        0.0000 |                 0 |            0 |                         1 |                3 |             1 |               2 | MIC       | lineage4.4      |                     1 |
| 1773.41411  |        0.0000 |                 0 |            0 |                         1 |                3 |             1 |               2 | MIC       | lineage4.8      |                     1 |
| 1773.36902  |        0.0000 |                 0 |            0 |                         1 |                2 |             1 |               1 |           | lineage2.2      |                     1 |
| 1773.39408  |        0.0000 |                 0 |            0 |                         1 |                2 |             1 |               1 |           | lineage4.3      |                     1 |


Every row is in `stratum_predictions.tsv`.

## Reproducing this run

```bash
snakemake --profile workflow/profiles/test   # the run in this report, if test profile
```

### Environment

| key                | value                                        |
|:-------------------|:---------------------------------------------|
| generated_utc      | 2027-01-01T11:12:38+00:00                    |
| git_revision       | 34d1623                                      |
| python             | 3.12.16                                      |
| platform           | macOS-27.3-arm64-arm-64bit                   |
| runner             | 06_report/build_report.py (direct re-render) |
| version_numpy      | 2.5.5                                        |
| version_pandas     | 3.1.2                                        |
| version_sklearn    | 1.10.0                                       |
| version_scipy      | 1.18.1                                       |
| version_matplotlib | 3.11.2                                       |
| version_snakemake  | 8.30.0                                       |
