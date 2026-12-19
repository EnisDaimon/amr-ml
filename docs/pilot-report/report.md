# AMR prediction report — ciprofloxacin

Generated 2026-12-19T16:44:46+00:00 · revision `f27b9a4`

## Headline

Random K-fold reports **AUROC 0.974** for `gradient_boosting`; grouping folds by lineage brings the same model to **0.906** — an optimism of **0.068 AUROC**. The smaller number is the one that describes performance on a lineage the model has not seen.

## Dataset

| field              |     value |
|:-------------------|----------:|
| genomes            | 708       |
| features           | 505       |
| resistant          | 365       |
| susceptible        | 343       |
| resistance_rate    |   0.5155  |
| clusters           | 206       |
| largest_cluster    | 107       |
| singleton_clusters | 135       |
| feature_density    |   0.06949 |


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
|        71 |       107 |          68 |            0.6360 |
|        68 |        73 |          73 |            1.0000 |
|        42 |        35 |          35 |            1.0000 |
|        64 |        35 |          34 |            0.9710 |
|       190 |        33 |          33 |            1.0000 |
|        23 |        27 |          24 |            0.8890 |
|        40 |        23 |          15 |            0.6520 |
|       151 |        19 |           3 |            0.1580 |
|        92 |        18 |           0 |            0.0000 |
|       123 |        13 |          10 |            0.7690 |
|        67 |        10 |           9 |            0.9000 |
|       146 |         8 |           2 |            0.2500 |
|       102 |         7 |           0 |            0.0000 |
|        30 |         7 |           7 |            1.0000 |
|       101 |         6 |           0 |            0.0000 |

_191 further row(s) omitted._


![Cluster size distribution](figures/clusters.png)

## Model performance

Nested cross-validation: hyperparameters tuned in an inner loop that uses the same splitting scheme as the outer loop.

The tables below average AUROC over the outer folds. The ROC and precision-recall figures instead pool every out-of-fold prediction into one curve, so their AUC will not match the table exactly — a pooled curve weights large folds more heavily and is sensitive to scores being incomparable between folds.

| model               | scheme          |   auroc_mean |   auroc_std |   auprc_mean |   balanced_accuracy_mean |   sensitivity_mean |   specificity_mean |   very_major_error_mean |   major_error_mean |   folds | inner_scheme    |
|:--------------------|:----------------|-------------:|------------:|-------------:|-------------------------:|-------------------:|-------------------:|------------------------:|-------------------:|--------:|:----------------|
| logistic_regression | phylogeny_aware |       0.9241 |      0.0996 |       0.9254 |                   0.8715 |             0.9014 |             0.8416 |                  0.0986 |             0.1584 |       5 | phylogeny_aware |
| gradient_boosting   | phylogeny_aware |       0.9057 |      0.1050 |       0.8972 |                   0.8515 |             0.8875 |             0.8155 |                  0.1125 |             0.1845 |       5 | phylogeny_aware |
| gradient_boosting   | random          |       0.9738 |      0.0119 |       0.9772 |                   0.9096 |             0.9096 |             0.9096 |                  0.0904 |             0.0904 |       5 | random          |
| logistic_regression | random          |       0.9687 |      0.0179 |       0.9720 |                   0.8965 |             0.9096 |             0.8835 |                  0.0904 |             0.1165 |       5 | random          |


Every metric, including standard deviations, is in `summary.csv`.

### Optimism from population structure

| model               |   random |   phylogeny_aware |   optimism |
|:--------------------|---------:|------------------:|-----------:|
| gradient_boosting   |   0.9738 |            0.9057 |     0.0681 |
| logistic_regression |   0.9687 |            0.9241 |     0.0446 |


![Optimism](figures/optimism.png)

![ROC curves](figures/roc.png)

![Precision-recall curves](figures/pr.png)

### Baselines

`majority` is the floor. `known_genes` calls an isolate resistant when any curated determinant for this drug is present — the rule a clinical laboratory would apply without any model, and the bar a learned model has to clear to be worth deploying.

| model       | scheme          |   auroc |   balanced_accuracy |   sensitivity |   specificity |   very_major_error |
|:------------|:----------------|--------:|--------------------:|--------------:|--------------:|-------------------:|
| known_genes | phylogeny_aware |  0.5173 |              0.5173 |             1 |        0.0347 |                  0 |
| known_genes | random          |  0.5175 |              0.5175 |             1 |        0.0350 |                  0 |
| majority    | phylogeny_aware |  0.5000 |              0.5000 |             1 |        0.0000 |                  0 |
| majority    | random          |  0.5000 |              0.5000 |             1 |        0.0000 |                  0 |


### Fold audit

`shared_clusters` must be 0 for every fold of a grouped scheme.

|   fold |   n_train |   n_test |   train_clusters |   test_clusters |   shared_clusters | model               | scheme          |
|-------:|----------:|---------:|-----------------:|----------------:|------------------:|:--------------------|:----------------|
|      0 |       566 |      142 |              175 |              72 |                41 | logistic_regression | random          |
|      1 |       566 |      142 |              172 |              67 |                33 | logistic_regression | random          |
|      2 |       566 |      142 |              181 |              64 |                39 | logistic_regression | random          |
|      3 |       567 |      141 |              183 |              66 |                43 | logistic_regression | random          |
|      4 |       567 |      141 |              176 |              60 |                30 | logistic_regression | random          |
|      0 |       566 |      142 |              175 |              72 |                41 | gradient_boosting   | random          |
|      1 |       566 |      142 |              172 |              67 |                33 | gradient_boosting   | random          |
|      2 |       566 |      142 |              181 |              64 |                39 | gradient_boosting   | random          |
|      3 |       567 |      141 |              183 |              66 |                43 | gradient_boosting   | random          |
|      4 |       567 |      141 |              176 |              60 |                30 | gradient_boosting   | random          |
|      0 |       566 |      142 |              166 |              40 |                 0 | logistic_regression | phylogeny_aware |
|      1 |       567 |      141 |              159 |              47 |                 0 | logistic_regression | phylogeny_aware |
|      2 |       564 |      144 |              161 |              45 |                 0 | logistic_regression | phylogeny_aware |
|      3 |       567 |      141 |              163 |              43 |                 0 | logistic_regression | phylogeny_aware |
|      4 |       568 |      140 |              175 |              31 |                 0 | logistic_regression | phylogeny_aware |
|      0 |       566 |      142 |              166 |              40 |                 0 | gradient_boosting   | phylogeny_aware |
|      1 |       567 |      141 |              159 |              47 |                 0 | gradient_boosting   | phylogeny_aware |
|      2 |       564 |      144 |              161 |              45 |                 0 | gradient_boosting   | phylogeny_aware |
|      3 |       567 |      141 |              163 |              43 |                 0 | gradient_boosting   | phylogeny_aware |
|      4 |       568 |      140 |              175 |              31 |                 0 | gradient_boosting   | phylogeny_aware |


## Interpretation

| feature                       |   importance | direction      |
|:------------------------------|-------------:|:---------------|
| amr_gene:parC_S80I            |       3.4191 | resistance     |
| amr_gene:dfrA14               |       0.7925 | resistance     |
| amr_gene:aac(6')-Ib-cr5       |       0.7621 | resistance     |
| amr_gene:blaCTX-M-15          |       0.6908 | resistance     |
| amr_gene:mph(A)               |       0.6659 | resistance     |
| amr_gene:pcoE                 |       0.6179 | resistance     |
| amr_gene:dfrA12               |       0.4998 | resistance     |
| amr_gene:ompK35_N29TfsTer34   |       0.4094 | susceptibility |
| amr_gene:ompK35_Y76Ter        |       0.0000 | susceptibility |
| amr_gene:ompK35_Y318TerfsTer0 |       0.0000 | susceptibility |
| amr_gene:ompK35_Y76TerfsTer0  |       0.0000 | susceptibility |
| amr_gene:ompK35_Y173Ter       |       0.0000 | susceptibility |
| amr_gene:ompK35_Y140IfsTer5   |       0.0000 | susceptibility |
| amr_gene:ompK36_A16QfsTer16   |       0.0000 | susceptibility |
| amr_gene:ompK35_Y108TerfsTer0 |       0.0000 | susceptibility |
| amr_gene:ompK35_W316Ter       |       0.0000 | susceptibility |
| amr_gene:ompK35_W230Ter       |       0.0000 | susceptibility |
| amr_gene:ompK35_W133XfsTer12  |       0.0000 | susceptibility |
| amr_gene:ompK35_Y26Ter        |       0.0000 | susceptibility |
| amr_gene:ompK35_T96PfsTer7    |       0.0000 | susceptibility |
| amr_gene:ompK35_W133Ter       |       0.0000 | susceptibility |
| amr_gene:ompK35_V10GfsTer6    |       0.0000 | susceptibility |
| amr_gene:ompK36_D135DGD       |       0.0000 | susceptibility |
| amr_gene:ompK35_S233LfsTer20  |       0.0000 | susceptibility |
| amr_gene:ompK35_R60LfsTer31   |       0.0000 | susceptibility |

_25 further row(s) omitted._


### Concordance with known mechanisms

|   top_n |   features matching a known mechanism |   fraction |
|--------:|--------------------------------------:|-----------:|
|      50 |                                    14 |     0.2800 |


Recovered determinants: `none`

High-importance features that map to nothing known are listed below. These are the rows worth a second look — occasionally a novel association, far more often a lineage marker that survived grouping:

- `amr_gene:dfrA14`
- `amr_gene:blaCTX-M-15`
- `amr_gene:mph(A)`
- `amr_gene:pcoE`
- `amr_gene:dfrA12`
- `amr_gene:ompK35_N29TfsTer34`
- `amr_gene:ompK35_Y76Ter`
- `amr_gene:ompK35_Y318TerfsTer0`
- `amr_gene:ompK35_Y76TerfsTer0`
- `amr_gene:ompK35_Y173Ter`

## Reproducing this run

```bash
snakemake --profile workflow/profiles/test   # the run in this report, if test profile
```

### Environment

| key                | value                             |
|:-------------------|:----------------------------------|
| generated_utc      | 2026-12-19T16:44:46+00:00         |
| git_revision       | f27b9a4                           |
| python             | 3.13.9                            |
| platform           | macOS-27.3-arm64-arm-64bit-Mach-O |
| version_numpy      | 2.5.5                             |
| version_pandas     | 3.1.2                             |
| version_sklearn    | 1.10.0                            |
| version_scipy      | 1.18.1                            |
| version_matplotlib | 3.11.2                            |
