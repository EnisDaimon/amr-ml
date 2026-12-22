# AMR prediction report — ciprofloxacin

Generated 2026-12-21T17:56:26+00:00 · revision `5f78dd8`

## Headline

Random K-fold reports **AUROC 0.994** for `logistic_regression`; grouping folds by lineage brings the same model to **0.991** — an optimism of **0.003 AUROC**. The smaller number is the one that describes performance on a lineage the model has not seen.

## Dataset

| field              |     value |
|:-------------------|----------:|
| genomes            | 717       |
| features           | 615       |
| resistant          | 356       |
| susceptible        | 361       |
| resistance_rate    |   0.4965  |
| clusters           | 277       |
| largest_cluster    |  77       |
| singleton_clusters | 213       |
| feature_density    |   0.06201 |


### Genomes removed by QC

| reason            |   genomes |
|:------------------|----------:|
| contigs>500       |        16 |
| contamination>5.0 |        14 |
| length<4200000    |         5 |
| completeness<95.0 |         4 |
| n50<20000         |         4 |


### Population structure

|   cluster |   genomes |   resistant |   resistance_rate |
|----------:|----------:|------------:|------------------:|
|         3 |        77 |          73 |            0.9480 |
|        27 |        60 |           0 |            0.0000 |
|       148 |        33 |           0 |            0.0000 |
|       149 |        31 |           0 |            0.0000 |
|       140 |        24 |          24 |            1.0000 |
|       263 |        14 |          14 |            1.0000 |
|        10 |        14 |          13 |            0.9290 |
|        84 |        13 |          13 |            1.0000 |
|        45 |        12 |           6 |            0.5000 |
|       133 |        12 |           8 |            0.6670 |
|         2 |        10 |           4 |            0.4000 |
|       150 |        10 |           0 |            0.0000 |
|       253 |         9 |           1 |            0.1110 |
|        95 |         9 |           9 |            1.0000 |
|        72 |         8 |           8 |            1.0000 |

_262 further row(s) omitted._


![Cluster size distribution](figures/clusters.png)

## Model performance

Nested cross-validation: hyperparameters tuned in an inner loop that uses the same splitting scheme as the outer loop.

The tables below average AUROC over the outer folds. The ROC and precision-recall figures instead pool every out-of-fold prediction into one curve, so their AUC will not match the table exactly — a pooled curve weights large folds more heavily and is sensitive to scores being incomparable between folds.

| model               | scheme          |   auroc_mean |   auroc_std |   auprc_mean |   balanced_accuracy_mean |   sensitivity_mean |   specificity_mean |   very_major_error_mean |   major_error_mean |   folds | inner_scheme    |
|:--------------------|:----------------|-------------:|------------:|-------------:|-------------------------:|-------------------:|-------------------:|------------------------:|-------------------:|--------:|:----------------|
| gradient_boosting   | phylogeny_aware |       0.9930 |      0.0119 |       0.9917 |                   0.9759 |             0.9771 |             0.9748 |                  0.0229 |             0.0252 |       5 | phylogeny_aware |
| logistic_regression | phylogeny_aware |       0.9910 |      0.0129 |       0.9888 |                   0.9716 |             0.9685 |             0.9748 |                  0.0315 |             0.0252 |       5 | phylogeny_aware |
| gradient_boosting   | random          |       0.9949 |      0.0043 |       0.9945 |                   0.9707 |             0.9663 |             0.9752 |                  0.0337 |             0.0248 |       5 | random          |
| logistic_regression | random          |       0.9938 |      0.0063 |       0.9893 |                   0.9750 |             0.9748 |             0.9752 |                  0.0252 |             0.0248 |       5 | random          |


Every metric, including standard deviations, is in `summary.csv`.

### Optimism from population structure

| model               |   random |   phylogeny_aware |   optimism |
|:--------------------|---------:|------------------:|-----------:|
| logistic_regression |   0.9938 |            0.9910 |     0.0028 |
| gradient_boosting   |   0.9949 |            0.9930 |     0.0019 |


![Optimism](figures/optimism.png)

![ROC curves](figures/roc.png)

![Precision-recall curves](figures/pr.png)

### Baselines

`majority` is the floor. `known_genes` calls an isolate resistant when any curated determinant for this drug is present — the rule a clinical laboratory would apply without any model, and the bar a learned model has to clear to be worth deploying.

| model       | scheme          |   auroc |   balanced_accuracy |   sensitivity |   specificity |   very_major_error |
|:------------|:----------------|--------:|--------------------:|--------------:|--------------:|-------------------:|
| known_genes | phylogeny_aware |  0.5080 |              0.5080 |             1 |        0.0160 |                  0 |
| known_genes | random          |  0.5083 |              0.5083 |             1 |        0.0167 |                  0 |
| majority    | phylogeny_aware |  0.5000 |              0.5000 |             0 |        1.0000 |                  1 |
| majority    | random          |  0.5000 |              0.5000 |             0 |        1.0000 |                  1 |


### Fold audit

`shared_clusters` must be 0 for every fold of a grouped scheme.

|   fold |   n_train |   n_test |   train_clusters |   test_clusters |   shared_clusters | model               | scheme          |
|-------:|----------:|---------:|-----------------:|----------------:|------------------:|:--------------------|:----------------|
|      0 |       573 |      144 |              242 |              71 |                36 | logistic_regression | random          |
|      1 |       573 |      144 |              233 |              86 |                42 | logistic_regression | random          |
|      2 |       574 |      143 |              224 |              86 |                33 | logistic_regression | random          |
|      3 |       574 |      143 |              230 |              84 |                37 | logistic_regression | random          |
|      4 |       574 |      143 |              235 |              78 |                36 | logistic_regression | random          |
|      0 |       573 |      144 |              242 |              71 |                36 | gradient_boosting   | random          |
|      1 |       573 |      144 |              233 |              86 |                42 | gradient_boosting   | random          |
|      2 |       574 |      143 |              224 |              86 |                33 | gradient_boosting   | random          |
|      3 |       574 |      143 |              230 |              84 |                37 | gradient_boosting   | random          |
|      4 |       574 |      143 |              235 |              78 |                36 | gradient_boosting   | random          |
|      0 |       576 |      141 |              233 |              44 |                 0 | logistic_regression | phylogeny_aware |
|      1 |       576 |      141 |              210 |              67 |                 0 | logistic_regression | phylogeny_aware |
|      2 |       566 |      151 |              210 |              67 |                 0 | logistic_regression | phylogeny_aware |
|      3 |       576 |      141 |              218 |              59 |                 0 | logistic_regression | phylogeny_aware |
|      4 |       574 |      143 |              237 |              40 |                 0 | logistic_regression | phylogeny_aware |
|      0 |       576 |      141 |              233 |              44 |                 0 | gradient_boosting   | phylogeny_aware |
|      1 |       576 |      141 |              210 |              67 |                 0 | gradient_boosting   | phylogeny_aware |
|      2 |       566 |      151 |              210 |              67 |                 0 | gradient_boosting   | phylogeny_aware |
|      3 |       576 |      141 |              218 |              59 |                 0 | gradient_boosting   | phylogeny_aware |
|      4 |       574 |      143 |              237 |              40 |                 0 | gradient_boosting   | phylogeny_aware |


## Interpretation

| feature               |   importance | direction   |
|:----------------------|-------------:|:------------|
| amr_gene:gyrA_S83L    |       0.0153 | unknown     |
| mut_burden:gyrA>=2    |       0.0107 | unknown     |
| amr_gene:ehxA         |       0.0000 | unknown     |
| amr_gene:nleB         |       0.0000 | unknown     |
| amr_gene:aac(3)-IIe   |       0.0000 | unknown     |
| amr_gene:capU         |       0.0000 | unknown     |
| amr_gene:blaNDM-5     |       0.0000 | unknown     |
| amr_gene:iutA         |       0.0000 | unknown     |
| amr_gene:qacEdelta1   |       0.0000 | unknown     |
| amr_gene:qacE         |       0.0000 | unknown     |
| mut_burden:blaTEMp>=1 |       0.0000 | unknown     |
| amr_gene:blaOXA-1     |       0.0000 | unknown     |
| amr_gene:efa1         |       0.0000 | unknown     |
| amr_gene:dfrA1        |       0.0000 | unknown     |
| amr_gene:iroD         |       0.0000 | unknown     |
| amr_gene:iroB         |       0.0000 | unknown     |
| amr_gene:uhpT_E350Q   |       0.0000 | unknown     |
| amr_gene:qnrS1        |       0.0000 | unknown     |
| amr_gene:mrx(A)       |       0.0000 | unknown     |
| amr_gene:iha          |       0.0000 | unknown     |
| amr_gene:fosA3        |       0.0000 | unknown     |
| amr_gene:merR         |       0.0000 | unknown     |
| amr_gene:papG-II      |       0.0000 | unknown     |
| amr_gene:lpfA1        |       0.0000 | unknown     |
| mut_burden:parE>=1    |       0.0000 | unknown     |

_25 further row(s) omitted._


### Concordance with known mechanisms

|   top_n |   features matching a known mechanism |   fraction |
|--------:|--------------------------------------:|-----------:|
|      50 |                                     8 |     0.1600 |


Recovered determinants: `none`

High-importance features that map to nothing known are listed below. These are the rows worth a second look — occasionally a novel association, far more often a lineage marker that survived grouping:

- `amr_gene:ehxA`
- `amr_gene:nleB`
- `amr_gene:aac(3)-IIe`
- `amr_gene:capU`
- `amr_gene:blaNDM-5`
- `amr_gene:iutA`
- `amr_gene:qacEdelta1`
- `amr_gene:qacE`
- `mut_burden:blaTEMp>=1`
- `amr_gene:blaOXA-1`

## Reproducing this run

```bash
snakemake --profile workflow/profiles/test   # the run in this report, if test profile
```

### Environment

| key                | value                             |
|:-------------------|:----------------------------------|
| generated_utc      | 2026-12-21T17:56:26+00:00         |
| git_revision       | 5f78dd8                           |
| python             | 3.13.9                            |
| platform           | macOS-27.3-arm64-arm-64bit-Mach-O |
| version_numpy      | 2.5.5                             |
| version_pandas     | 3.1.2                             |
| version_sklearn    | 1.10.0                            |
| version_scipy      | 1.18.1                            |
| version_matplotlib | 3.11.2                            |
