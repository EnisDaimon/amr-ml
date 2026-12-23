# AMR prediction report — oxacillin

Generated 2026-12-23T10:53:53+00:00 · revision `410baf8`

## Headline

Random K-fold reports **AUROC 0.997** for `gradient_boosting`; grouping folds by lineage brings the same model to **0.944** — an optimism of **0.053 AUROC**. The smaller number is the one that describes performance on a lineage the model has not seen.

## Dataset

| field              |     value |
|:-------------------|----------:|
| genomes            | 715       |
| features           | 242       |
| resistant          | 363       |
| susceptible        | 352       |
| resistance_rate    |   0.5077  |
| clusters           |  48       |
| largest_cluster    | 112       |
| singleton_clusters |  14       |
| feature_density    |   0.13457 |


### Genomes removed by QC

| reason            |   genomes |
|:------------------|----------:|
| contamination>5.0 |        19 |
| n50<20000         |        16 |
| length<2500000    |         9 |
| contigs>500       |         6 |
| completeness<95.0 |         3 |
| length>3200000    |         3 |


### Population structure

|   cluster |   genomes |   resistant |   resistance_rate |
|----------:|----------:|------------:|------------------:|
|         9 |       112 |          75 |            0.6700 |
|         6 |       107 |          71 |            0.6640 |
|         2 |        99 |          94 |            0.9490 |
|        46 |        48 |           0 |            0.0000 |
|        18 |        39 |           9 |            0.2310 |
|         5 |        38 |          34 |            0.8950 |
|        47 |        36 |          19 |            0.5280 |
|        43 |        26 |           0 |            0.0000 |
|        30 |        23 |          22 |            0.9570 |
|        17 |        22 |           0 |            0.0000 |
|        11 |        18 |           0 |            0.0000 |
|        13 |        15 |           1 |            0.0670 |
|        10 |        13 |          11 |            0.8460 |
|        26 |        13 |           4 |            0.3080 |
|        22 |        11 |           4 |            0.3640 |

_33 further row(s) omitted._


![Cluster size distribution](figures/clusters.png)

## Model performance

Nested cross-validation: hyperparameters tuned in an inner loop that uses the same splitting scheme as the outer loop.

The tables below average AUROC over the outer folds. The ROC and precision-recall figures instead pool every out-of-fold prediction into one curve, so their AUC will not match the table exactly — a pooled curve weights large folds more heavily and is sensitive to scores being incomparable between folds.

| model               | scheme          |   auroc_mean |   auroc_std |   auprc_mean |   balanced_accuracy_mean |   sensitivity_mean |   specificity_mean |   very_major_error_mean |   major_error_mean |   folds | inner_scheme    |
|:--------------------|:----------------|-------------:|------------:|-------------:|-------------------------:|-------------------:|-------------------:|------------------------:|-------------------:|--------:|:----------------|
| logistic_regression | phylogeny_aware |       0.9525 |      0.0464 |       0.9295 |                   0.9093 |             0.8958 |             0.9229 |                  0.1042 |             0.0771 |       5 | phylogeny_aware |
| gradient_boosting   | phylogeny_aware |       0.9444 |      0.0522 |       0.8992 |                   0.9300 |             0.9400 |             0.9200 |                  0.0600 |             0.0800 |       5 | phylogeny_aware |
| gradient_boosting   | random          |       0.9972 |      0.0023 |       0.9968 |                   0.9930 |             0.9945 |             0.9915 |                  0.0055 |             0.0085 |       5 | random          |
| logistic_regression | random          |       0.9963 |      0.0044 |       0.9945 |                   0.9874 |             0.9862 |             0.9886 |                  0.0138 |             0.0114 |       5 | random          |


Every metric, including standard deviations, is in `summary.csv`.

### Optimism from population structure

| model               |   random |   phylogeny_aware |   optimism |
|:--------------------|---------:|------------------:|-----------:|
| gradient_boosting   |   0.9972 |            0.9444 |     0.0528 |
| logistic_regression |   0.9963 |            0.9525 |     0.0438 |


![Optimism](figures/optimism.png)

![ROC curves](figures/roc.png)

![Precision-recall curves](figures/pr.png)

### Baselines

`majority` is the floor. `known_genes` calls an isolate resistant when any curated determinant for this drug is present — the rule a clinical laboratory would apply without any model, and the bar a learned model has to clear to be worth deploying.

| model       | scheme          |   auroc |   balanced_accuracy |   sensitivity |   specificity |   very_major_error |
|:------------|:----------------|--------:|--------------------:|--------------:|--------------:|-------------------:|
| known_genes | phylogeny_aware |  0.9508 |              0.9508 |        0.9963 |        0.9053 |             0.0037 |
| known_genes | random          |  0.9488 |              0.9488 |        0.9973 |        0.9004 |             0.0027 |
| majority    | phylogeny_aware |  0.5000 |              0.5000 |        0.8000 |        0.2000 |             0.2000 |
| majority    | random          |  0.5000 |              0.5000 |        1.0000 |        0.0000 |             0.0000 |


### Fold audit

`shared_clusters` must be 0 for every fold of a grouped scheme.

|   fold |   n_train |   n_test |   train_clusters |   test_clusters |   shared_clusters | model               | scheme          |
|-------:|----------:|---------:|-----------------:|----------------:|------------------:|:--------------------|:----------------|
|      0 |       572 |      143 |               44 |              30 |                26 | logistic_regression | random          |
|      1 |       572 |      143 |               46 |              29 |                27 | logistic_regression | random          |
|      2 |       572 |      143 |               46 |              25 |                23 | logistic_regression | random          |
|      3 |       572 |      143 |               47 |              26 |                25 | logistic_regression | random          |
|      4 |       572 |      143 |               42 |              30 |                24 | logistic_regression | random          |
|      0 |       572 |      143 |               44 |              30 |                26 | gradient_boosting   | random          |
|      1 |       572 |      143 |               46 |              29 |                27 | gradient_boosting   | random          |
|      2 |       572 |      143 |               46 |              25 |                23 | gradient_boosting   | random          |
|      3 |       572 |      143 |               47 |              26 |                25 | gradient_boosting   | random          |
|      4 |       572 |      143 |               42 |              30 |                24 | gradient_boosting   | random          |
|      0 |       552 |      163 |               37 |              11 |                 0 | logistic_regression | phylogeny_aware |
|      1 |       571 |      144 |               40 |               8 |                 0 | logistic_regression | phylogeny_aware |
|      2 |       571 |      144 |               38 |              10 |                 0 | logistic_regression | phylogeny_aware |
|      3 |       574 |      141 |               39 |               9 |                 0 | logistic_regression | phylogeny_aware |
|      4 |       592 |      123 |               38 |              10 |                 0 | logistic_regression | phylogeny_aware |
|      0 |       552 |      163 |               37 |              11 |                 0 | gradient_boosting   | phylogeny_aware |
|      1 |       571 |      144 |               40 |               8 |                 0 | gradient_boosting   | phylogeny_aware |
|      2 |       571 |      144 |               38 |              10 |                 0 | gradient_boosting   | phylogeny_aware |
|      3 |       574 |      141 |               39 |               9 |                 0 | gradient_boosting   | phylogeny_aware |
|      4 |       592 |      123 |               38 |              10 |                 0 | gradient_boosting   | phylogeny_aware |


## Interpretation

| feature             |   importance | direction      |
|:--------------------|-------------:|:---------------|
| amr_gene:mecA       |      15.7986 | resistance     |
| amr_gene:sej        |       5.0939 | susceptibility |
| amr_gene:glpT_V213I |       4.7659 | susceptibility |
| amr_gene:splE       |       3.8415 | susceptibility |
| amr_gene:seu        |       3.8150 | susceptibility |
| amr_gene:mprF_L826F |       3.6316 | susceptibility |
| amr_gene:sel26      |       3.4790 | susceptibility |
| amr_gene:glpT_F3I   |       3.4697 | resistance     |
| amr_gene:selX       |       3.1939 | resistance     |
| amr_gene:tet(K)     |       3.0735 | resistance     |
| mut_burden:ileS>=1  |       2.8185 | susceptibility |
| mut_burden:glpT>=1  |       2.5579 | susceptibility |
| mut_burden:murA>=1  |       2.1927 | susceptibility |
| amr_gene:seb        |       2.1480 | susceptibility |
| amr_gene:eta        |       1.8433 | resistance     |
| amr_gene:ser        |       1.6538 | susceptibility |
| amr_gene:parE_P585S |       1.5258 | susceptibility |
| amr_gene:glpT_A100V |       1.5101 | susceptibility |
| amr_gene:parC_S80F  |       1.2058 | resistance     |
| amr_gene:mecR1      |       1.1609 | resistance     |
| amr_gene:hlgC       |       1.1007 | resistance     |
| amr_gene:cna        |       1.0771 | resistance     |
| mut_burden:dfrB>=1  |       1.0531 | resistance     |
| amr_gene:mph(C)     |       1.0359 | resistance     |
| amr_gene:seq        |       0.9377 | resistance     |

_25 further row(s) omitted._


### Concordance with known mechanisms

|   top_n |   features matching a known mechanism |   fraction |
|--------:|--------------------------------------:|-----------:|
|      50 |                                     1 |     0.0200 |


Recovered determinants: `none`

High-importance features that map to nothing known are listed below. These are the rows worth a second look — occasionally a novel association, far more often a lineage marker that survived grouping:

- `amr_gene:sej`
- `amr_gene:glpT_V213I`
- `amr_gene:splE`
- `amr_gene:seu`
- `amr_gene:mprF_L826F`
- `amr_gene:sel26`
- `amr_gene:glpT_F3I`
- `amr_gene:selX`
- `amr_gene:tet(K)`
- `mut_burden:ileS>=1`

## Reproducing this run

```bash
snakemake --profile workflow/profiles/test   # the run in this report, if test profile
```

### Environment

| key                | value                             |
|:-------------------|:----------------------------------|
| generated_utc      | 2026-12-23T10:53:53+00:00         |
| git_revision       | 410baf8                           |
| python             | 3.13.9                            |
| platform           | macOS-27.3-arm64-arm-64bit-Mach-O |
| version_numpy      | 2.5.5                             |
| version_pandas     | 3.1.2                             |
| version_sklearn    | 1.10.0                            |
| version_scipy      | 1.18.1                            |
| version_matplotlib | 3.11.2                            |
