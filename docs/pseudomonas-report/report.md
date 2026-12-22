# AMR prediction report — meropenem

Generated 2026-12-22T23:04:22+00:00 · revision `94bb48e`

## Headline

Random K-fold reports **AUROC 0.968** for `gradient_boosting`; grouping folds by lineage brings the same model to **0.936** — an optimism of **0.031 AUROC**. The smaller number is the one that describes performance on a lineage the model has not seen.

## Dataset

| field              |     value |
|:-------------------|----------:|
| genomes            | 654       |
| features           | 745       |
| resistant          | 314       |
| susceptible        | 340       |
| resistance_rate    |   0.4801  |
| clusters           | 204       |
| largest_cluster    |  39       |
| singleton_clusters | 128       |
| feature_density    |   0.03411 |


### Genomes removed by QC

| reason            |   genomes |
|:------------------|----------:|
| contamination>5.0 |        75 |
| contigs>500       |        52 |
| n50<20000         |        33 |
| completeness<95.0 |        24 |
| length<5500000    |        10 |
| length>7600000    |         1 |


### Population structure

|   cluster |   genomes |   resistant |   resistance_rate |
|----------:|----------:|------------:|------------------:|
|       172 |        39 |          36 |            0.9230 |
|        15 |        33 |          28 |            0.8480 |
|        43 |        29 |          16 |            0.5520 |
|        86 |        26 |           3 |            0.1150 |
|        33 |        24 |          22 |            0.9170 |
|       179 |        20 |          17 |            0.8500 |
|        32 |        19 |           8 |            0.4210 |
|        29 |        18 |          15 |            0.8330 |
|       100 |        15 |          15 |            1.0000 |
|        35 |        15 |           4 |            0.2670 |
|        55 |        14 |           0 |            0.0000 |
|       191 |        13 |           2 |            0.1540 |
|       183 |        12 |           8 |            0.6670 |
|       182 |        11 |          11 |            1.0000 |
|        41 |        11 |           6 |            0.5450 |

_189 further row(s) omitted._


![Cluster size distribution](figures/clusters.png)

## Model performance

Nested cross-validation: hyperparameters tuned in an inner loop that uses the same splitting scheme as the outer loop.

The tables below average AUROC over the outer folds. The ROC and precision-recall figures instead pool every out-of-fold prediction into one curve, so their AUC will not match the table exactly — a pooled curve weights large folds more heavily and is sensitive to scores being incomparable between folds.

| model               | scheme          |   auroc_mean |   auroc_std |   auprc_mean |   balanced_accuracy_mean |   sensitivity_mean |   specificity_mean |   very_major_error_mean |   major_error_mean |   folds | inner_scheme    |
|:--------------------|:----------------|-------------:|------------:|-------------:|-------------------------:|-------------------:|-------------------:|------------------------:|-------------------:|--------:|:----------------|
| gradient_boosting   | phylogeny_aware |       0.9361 |      0.0214 |       0.9169 |                   0.8663 |             0.8535 |             0.8792 |                  0.1465 |             0.1208 |       5 | phylogeny_aware |
| logistic_regression | phylogeny_aware |       0.9342 |      0.0190 |       0.9233 |                   0.8872 |             0.8569 |             0.9176 |                  0.1431 |             0.0824 |       5 | phylogeny_aware |
| gradient_boosting   | random          |       0.9675 |      0.0150 |       0.9632 |                   0.9049 |             0.8981 |             0.9118 |                  0.1019 |             0.0882 |       5 | random          |
| logistic_regression | random          |       0.9601 |      0.0202 |       0.9525 |                   0.9066 |             0.9045 |             0.9088 |                  0.0955 |             0.0912 |       5 | random          |


Every metric, including standard deviations, is in `summary.csv`.

### Optimism from population structure

| model               |   random |   phylogeny_aware |   optimism |
|:--------------------|---------:|------------------:|-----------:|
| gradient_boosting   |   0.9675 |            0.9361 |     0.0314 |
| logistic_regression |   0.9601 |            0.9342 |     0.0259 |


![Optimism](figures/optimism.png)

![ROC curves](figures/roc.png)

![Precision-recall curves](figures/pr.png)

### Baselines

`majority` is the floor. `known_genes` calls an isolate resistant when any curated determinant for this drug is present — the rule a clinical laboratory would apply without any model, and the bar a learned model has to clear to be worth deploying.

| model       | scheme          |   auroc |   balanced_accuracy |   sensitivity |   specificity |   very_major_error |
|:------------|:----------------|--------:|--------------------:|--------------:|--------------:|-------------------:|
| known_genes | phylogeny_aware |  0.7172 |              0.7172 |        0.4873 |        0.9472 |             0.5127 |
| known_genes | random          |  0.7171 |              0.7171 |        0.4871 |        0.9471 |             0.5129 |
| majority    | phylogeny_aware |  0.5000 |              0.5000 |        0.0000 |        1.0000 |             1.0000 |
| majority    | random          |  0.5000 |              0.5000 |        0.0000 |        1.0000 |             1.0000 |


### Fold audit

`shared_clusters` must be 0 for every fold of a grouped scheme.

|   fold |   n_train |   n_test |   train_clusters |   test_clusters |   shared_clusters | model               | scheme          |
|-------:|----------:|---------:|-----------------:|----------------:|------------------:|:--------------------|:----------------|
|      0 |       523 |      131 |              183 |              71 |                50 | logistic_regression | random          |
|      1 |       523 |      131 |              174 |              73 |                43 | logistic_regression | random          |
|      2 |       523 |      131 |              184 |              69 |                49 | logistic_regression | random          |
|      3 |       523 |      131 |              172 |              82 |                50 | logistic_regression | random          |
|      4 |       524 |      130 |              176 |              76 |                48 | logistic_regression | random          |
|      0 |       523 |      131 |              183 |              71 |                50 | gradient_boosting   | random          |
|      1 |       523 |      131 |              174 |              73 |                43 | gradient_boosting   | random          |
|      2 |       523 |      131 |              184 |              69 |                49 | gradient_boosting   | random          |
|      3 |       523 |      131 |              172 |              82 |                50 | gradient_boosting   | random          |
|      4 |       524 |      130 |              176 |              76 |                48 | gradient_boosting   | random          |
|      0 |       522 |      132 |              160 |              44 |                 0 | logistic_regression | phylogeny_aware |
|      1 |       524 |      130 |              153 |              51 |                 0 | logistic_regression | phylogeny_aware |
|      2 |       524 |      130 |              179 |              25 |                 0 | logistic_regression | phylogeny_aware |
|      3 |       523 |      131 |              164 |              40 |                 0 | logistic_regression | phylogeny_aware |
|      4 |       523 |      131 |              160 |              44 |                 0 | logistic_regression | phylogeny_aware |
|      0 |       522 |      132 |              160 |              44 |                 0 | gradient_boosting   | phylogeny_aware |
|      1 |       524 |      130 |              153 |              51 |                 0 | gradient_boosting   | phylogeny_aware |
|      2 |       524 |      130 |              179 |              25 |                 0 | gradient_boosting   | phylogeny_aware |
|      3 |       523 |      131 |              164 |              40 |                 0 | gradient_boosting   | phylogeny_aware |
|      4 |       523 |      131 |              160 |              44 |                 0 | gradient_boosting   | phylogeny_aware |


## Interpretation

| feature                    |   importance | direction   |
|:---------------------------|-------------:|:------------|
| amr_gene:gyrA_T83I         |       0.0158 | unknown     |
| amr_gene:qnrVC1            |       0.0073 | unknown     |
| mut_burden:gyrA>=1         |       0.0062 | unknown     |
| mut_burden:porin_efflux>=2 |       0.0049 | unknown     |
| amr_gene:merB              |       0.0019 | unknown     |
| mut_burden:gyrB>=1         |       0.0018 | unknown     |
| amr_gene:fosZ              |       0.0014 | unknown     |
| amr_gene:aadA1             |       0.0014 | unknown     |
| amr_gene:blaOXA-396        |       0.0013 | unknown     |
| mut_burden:porin_efflux>=4 |       0.0012 | unknown     |
| amr_gene:catB7             |       0.0012 | unknown     |
| amr_gene:gyrA_D87N         |       0.0011 | unknown     |
| amr_gene:blaOXA-1035       |       0.0011 | unknown     |
| amr_gene:blaOXA-50         |       0.0010 | unknown     |
| mut_burden:mexZ>=1         |       0.0008 | unknown     |
| amr_gene:blaOXA-488        |       0.0007 | unknown     |
| amr_gene:qacEdelta1        |       0.0007 | unknown     |
| amr_gene:blaPDC-3          |       0.0007 | unknown     |
| amr_gene:sul1              |       0.0006 | unknown     |
| amr_gene:blaOXA-905        |       0.0006 | unknown     |
| amr_gene:blaPDC-24         |       0.0005 | unknown     |
| mut_burden:porin_efflux>=3 |       0.0005 | unknown     |
| amr_gene:blaOXA-486        |       0.0004 | unknown     |
| amr_gene:aph(3'')-Ib       |       0.0004 | unknown     |
| amr_gene:ant(2'')-Ia       |       0.0003 | unknown     |

_25 further row(s) omitted._


### Concordance with known mechanisms

|   top_n |   features matching a known mechanism |   fraction |
|--------:|--------------------------------------:|-----------:|
|      50 |                                     1 |     0.0200 |


Recovered determinants: `none`

High-importance features that map to nothing known are listed below. These are the rows worth a second look — occasionally a novel association, far more often a lineage marker that survived grouping:

- `amr_gene:gyrA_T83I`
- `amr_gene:qnrVC1`
- `mut_burden:gyrA>=1`
- `mut_burden:porin_efflux>=2`
- `amr_gene:merB`
- `mut_burden:gyrB>=1`
- `amr_gene:fosZ`
- `amr_gene:aadA1`
- `amr_gene:blaOXA-396`
- `mut_burden:porin_efflux>=4`

## Reproducing this run

```bash
snakemake --profile workflow/profiles/test   # the run in this report, if test profile
```

### Environment

| key                | value                             |
|:-------------------|:----------------------------------|
| generated_utc      | 2026-12-22T23:04:22+00:00         |
| git_revision       | 94bb48e                           |
| python             | 3.13.9                            |
| platform           | macOS-27.3-arm64-arm-64bit-Mach-O |
| version_numpy      | 2.5.5                             |
| version_pandas     | 3.1.2                             |
| version_sklearn    | 1.10.0                            |
| version_scipy      | 1.18.1                            |
| version_matplotlib | 3.11.2                            |
