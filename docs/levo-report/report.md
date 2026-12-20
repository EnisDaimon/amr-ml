# AMR prediction report — levofloxacin

Generated 2026-12-20T10:47:53+00:00 · revision `cfadd82`

## Headline

Random K-fold reports **AUROC 0.958** for `gradient_boosting`; grouping folds by lineage brings the same model to **0.888** — an optimism of **0.071 AUROC**. The smaller number is the one that describes performance on a lineage the model has not seen.

## Dataset

| field              |     value |
|:-------------------|----------:|
| genomes            | 704       |
| features           | 527       |
| resistant          | 293       |
| susceptible        | 411       |
| resistance_rate    |   0.4162  |
| clusters           | 204       |
| largest_cluster    | 107       |
| singleton_clusters | 133       |
| feature_density    |   0.07266 |


### Genomes removed by QC

| reason            |   genomes |
|:------------------|----------:|
| contamination>5.0 |        21 |
| contigs>500       |        18 |
| completeness<95.0 |        11 |
| length<4500000    |         7 |
| n50<20000         |         6 |


### Population structure

|   cluster |   genomes |   resistant |   resistance_rate |
|----------:|----------:|------------:|------------------:|
|        69 |       107 |          51 |            0.4770 |
|        66 |        73 |          70 |            0.9590 |
|        62 |        35 |          34 |            0.9710 |
|        40 |        35 |          35 |            1.0000 |
|       139 |        32 |          32 |            1.0000 |
|        21 |        27 |           7 |            0.2590 |
|        38 |        23 |           7 |            0.3040 |
|       158 |        19 |           1 |            0.0530 |
|        85 |        18 |           0 |            0.0000 |
|       109 |        13 |          11 |            0.8460 |
|        65 |        10 |           9 |            0.9000 |
|       153 |         8 |           3 |            0.3750 |
|       126 |         7 |           0 |            0.0000 |
|       125 |         6 |           0 |            0.0000 |
|        28 |         6 |           1 |            0.1670 |

_189 further row(s) omitted._


![Cluster size distribution](figures/clusters.png)

## Model performance

Nested cross-validation: hyperparameters tuned in an inner loop that uses the same splitting scheme as the outer loop.

The tables below average AUROC over the outer folds. The ROC and precision-recall figures instead pool every out-of-fold prediction into one curve, so their AUC will not match the table exactly — a pooled curve weights large folds more heavily and is sensitive to scores being incomparable between folds.

| model               | scheme          |   auroc_mean |   auroc_std |   auprc_mean |   balanced_accuracy_mean |   sensitivity_mean |   specificity_mean |   very_major_error_mean |   major_error_mean |   folds | inner_scheme    |
|:--------------------|:----------------|-------------:|------------:|-------------:|-------------------------:|-------------------:|-------------------:|------------------------:|-------------------:|--------:|:----------------|
| logistic_regression | phylogeny_aware |       0.8927 |      0.1154 |       0.8566 |                   0.8326 |             0.8758 |             0.7894 |                  0.1242 |             0.2106 |       5 | phylogeny_aware |
| gradient_boosting   | phylogeny_aware |       0.8878 |      0.1162 |       0.8567 |                   0.8255 |             0.8025 |             0.8486 |                  0.1975 |             0.1514 |       5 | phylogeny_aware |
| logistic_regression | random          |       0.9587 |      0.0150 |       0.9426 |                   0.8872 |             0.9181 |             0.8564 |                  0.0819 |             0.1436 |       5 | random          |
| gradient_boosting   | random          |       0.9584 |      0.0209 |       0.9468 |                   0.8913 |             0.8872 |             0.8955 |                  0.1128 |             0.1045 |       5 | random          |


Every metric, including standard deviations, is in `summary.csv`.

### Optimism from population structure

| model               |   random |   phylogeny_aware |   optimism |
|:--------------------|---------:|------------------:|-----------:|
| gradient_boosting   |   0.9584 |            0.8878 |     0.0706 |
| logistic_regression |   0.9587 |            0.8927 |     0.0660 |


![Optimism](figures/optimism.png)

![ROC curves](figures/roc.png)

![Precision-recall curves](figures/pr.png)

### Baselines

`majority` is the floor. `known_genes` calls an isolate resistant when any curated determinant for this drug is present — the rule a clinical laboratory would apply without any model, and the bar a learned model has to clear to be worth deploying.

| model       | scheme          |   auroc |   balanced_accuracy |   sensitivity |   specificity |   very_major_error |
|:------------|:----------------|--------:|--------------------:|--------------:|--------------:|-------------------:|
| known_genes | phylogeny_aware |  0.5145 |              0.5145 |             1 |        0.0290 |                  0 |
| known_genes | random          |  0.5146 |              0.5146 |             1 |        0.0292 |                  0 |
| majority    | phylogeny_aware |  0.5000 |              0.5000 |             0 |        1.0000 |                  1 |
| majority    | random          |  0.5000 |              0.5000 |             0 |        1.0000 |                  1 |


### Fold audit

`shared_clusters` must be 0 for every fold of a grouped scheme.

|   fold |   n_train |   n_test |   train_clusters |   test_clusters |   shared_clusters | model               | scheme          |
|-------:|----------:|---------:|-----------------:|----------------:|------------------:|:--------------------|:----------------|
|      0 |       563 |      141 |              175 |              67 |                38 | logistic_regression | random          |
|      1 |       563 |      141 |              184 |              61 |                41 | logistic_regression | random          |
|      2 |       563 |      141 |              171 |              68 |                35 | logistic_regression | random          |
|      3 |       563 |      141 |              178 |              68 |                42 | logistic_regression | random          |
|      4 |       564 |      140 |              178 |              71 |                45 | logistic_regression | random          |
|      0 |       563 |      141 |              175 |              67 |                38 | gradient_boosting   | random          |
|      1 |       563 |      141 |              184 |              61 |                41 | gradient_boosting   | random          |
|      2 |       563 |      141 |              171 |              68 |                35 | gradient_boosting   | random          |
|      3 |       563 |      141 |              178 |              68 |                42 | gradient_boosting   | random          |
|      4 |       564 |      140 |              178 |              71 |                45 | gradient_boosting   | random          |
|      0 |       569 |      135 |              153 |              51 |                 0 | logistic_regression | phylogeny_aware |
|      1 |       571 |      133 |              156 |              48 |                 0 | logistic_regression | phylogeny_aware |
|      2 |       553 |      151 |              158 |              46 |                 0 | logistic_regression | phylogeny_aware |
|      3 |       571 |      133 |              153 |              51 |                 0 | logistic_regression | phylogeny_aware |
|      4 |       552 |      152 |              196 |               8 |                 0 | logistic_regression | phylogeny_aware |
|      0 |       569 |      135 |              153 |              51 |                 0 | gradient_boosting   | phylogeny_aware |
|      1 |       571 |      133 |              156 |              48 |                 0 | gradient_boosting   | phylogeny_aware |
|      2 |       553 |      151 |              158 |              46 |                 0 | gradient_boosting   | phylogeny_aware |
|      3 |       571 |      133 |              153 |              51 |                 0 | gradient_boosting   | phylogeny_aware |
|      4 |       552 |      152 |              196 |               8 |                 0 | gradient_boosting   | phylogeny_aware |


## Interpretation

| feature               |   importance | direction      |
|:----------------------|-------------:|:---------------|
| mut_burden:gyrA>=1    |       1.6360 | resistance     |
| amr_gene:gyrA_S83I    |       1.4335 | resistance     |
| amr_gene:gyrA_D87G    |       1.3836 | susceptibility |
| amr_gene:blaSHV-28    |       1.3205 | resistance     |
| mut_burden:parC>=1    |       1.2794 | resistance     |
| amr_gene:aac(3)-IId   |       1.2680 | susceptibility |
| amr_gene:pcoC         |       1.1569 | susceptibility |
| amr_gene:iroN         |       1.1119 | resistance     |
| amr_gene:ramR_E57Ter  |       1.0791 | resistance     |
| mut_burden:qrdr>=2    |       1.0280 | resistance     |
| amr_gene:gyrA_D87A    |       0.9805 | resistance     |
| amr_gene:rmtB1        |       0.9182 | resistance     |
| amr_gene:oqxB20       |       0.8993 | susceptibility |
| amr_gene:erm(B)       |       0.8885 | susceptibility |
| amr_gene:blaCTX-M-3   |       0.8475 | resistance     |
| amr_gene:estX-3       |       0.8099 | susceptibility |
| amr_gene:nfsB_E102Ter |       0.8093 | resistance     |
| amr_gene:pcoE         |       0.8072 | resistance     |
| amr_gene:silE         |       0.7998 | resistance     |
| amr_gene:dfrA12       |       0.7609 | resistance     |
| amr_gene:fosA3        |       0.7377 | susceptibility |
| amr_gene:parC_S80I    |       0.7342 | resistance     |
| amr_gene:dfrA30       |       0.7329 | susceptibility |
| amr_gene:iucD         |       0.7308 | susceptibility |
| amr_gene:blaCTX-M-27  |       0.7295 | susceptibility |

_25 further row(s) omitted._


### Concordance with known mechanisms

|   top_n |   features matching a known mechanism |   fraction |
|--------:|--------------------------------------:|-----------:|
|      50 |                                    12 |     0.2400 |


Recovered determinants: `none`

High-importance features that map to nothing known are listed below. These are the rows worth a second look — occasionally a novel association, far more often a lineage marker that survived grouping:

- `amr_gene:blaSHV-28`
- `amr_gene:aac(3)-IId`
- `amr_gene:pcoC`
- `amr_gene:iroN`
- `amr_gene:ramR_E57Ter`
- `mut_burden:qrdr>=2`
- `amr_gene:rmtB1`
- `amr_gene:erm(B)`
- `amr_gene:blaCTX-M-3`
- `amr_gene:estX-3`

## Reproducing this run

```bash
snakemake --profile workflow/profiles/test   # the run in this report, if test profile
```

### Environment

| key                | value                             |
|:-------------------|:----------------------------------|
| generated_utc      | 2026-12-20T10:47:53+00:00         |
| git_revision       | cfadd82                           |
| python             | 3.13.9                            |
| platform           | macOS-27.3-arm64-arm-64bit-Mach-O |
| version_numpy      | 2.5.5                             |
| version_pandas     | 3.1.2                             |
| version_sklearn    | 1.10.0                            |
| version_scipy      | 1.18.1                            |
| version_matplotlib | 3.11.2                            |
