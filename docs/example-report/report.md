# AMR prediction report — ciprofloxacin

Generated 2026-12-19T08:17:55+00:00 · revision `unknown`

## Headline

Random K-fold reports **AUROC 0.779** for `logistic_regression`; grouping folds by lineage brings the same model to **0.556** — an optimism of **0.223 AUROC**. The smaller number is the one that describes performance on a lineage the model has not seen.

## Dataset

|   genomes |   features |   resistant |   susceptible |   resistance_rate |   clusters |   largest_cluster |   singleton_clusters |   feature_density |
|----------:|-----------:|------------:|--------------:|------------------:|-----------:|------------------:|---------------------:|------------------:|
|  120.0000 | 12751.0000 |     77.0000 |       43.0000 |            0.6417 |    14.0000 |           34.0000 |               1.0000 |            0.6086 |


### Population structure

|   cluster |   genomes |   resistant |   resistance_rate |
|----------:|----------:|------------:|------------------:|
|   14.0000 |   34.0000 |     34.0000 |            1.0000 |
|    9.0000 |   12.0000 |      5.0000 |            0.4170 |
|   13.0000 |   12.0000 |      8.0000 |            0.6670 |
|    4.0000 |   11.0000 |      7.0000 |            0.6360 |
|    3.0000 |    9.0000 |      0.0000 |            0.0000 |
|    5.0000 |    9.0000 |      4.0000 |            0.4440 |
|    7.0000 |    7.0000 |      4.0000 |            0.5710 |
|   11.0000 |    6.0000 |      5.0000 |            0.8330 |
|    8.0000 |    5.0000 |      3.0000 |            0.6000 |
|   12.0000 |    5.0000 |      2.0000 |            0.4000 |
|   10.0000 |    4.0000 |      3.0000 |            0.7500 |
|    1.0000 |    3.0000 |      0.0000 |            0.0000 |
|    6.0000 |    2.0000 |      2.0000 |            1.0000 |
|    2.0000 |    1.0000 |      0.0000 |            0.0000 |


![Cluster size distribution](figures/clusters.png)

## Model performance

Nested cross-validation: hyperparameters tuned in an inner loop that uses the same splitting scheme as the outer loop.

The tables below average AUROC over the outer folds. The ROC and precision-recall figures instead pool every out-of-fold prediction into one curve, so their AUC will not match the table exactly — a pooled curve weights large folds more heavily and is sensitive to scores being incomparable between folds.

| model               | scheme          |   auroc_mean |   auroc_std |   auprc_mean |   auprc_std |   accuracy_mean |   accuracy_std |   balanced_accuracy_mean |   balanced_accuracy_std |   f1_mean |   f1_std |   mcc_mean |   mcc_std |   sensitivity_mean |   sensitivity_std |   specificity_mean |   specificity_std |   very_major_error_mean |   very_major_error_std |   major_error_mean |   major_error_std |   folds | inner_scheme    |   runtime_seconds |
|:--------------------|:----------------|-------------:|------------:|-------------:|------------:|----------------:|---------------:|-------------------------:|------------------------:|----------:|---------:|-----------:|----------:|-------------------:|------------------:|-------------------:|------------------:|------------------------:|-----------------------:|-------------------:|------------------:|--------:|:----------------|------------------:|
| gradient_boosting   | phylogeny_aware |       0.7015 |      0.1631 |       0.8102 |      0.1122 |          0.4799 |         0.1511 |                   0.5596 |                  0.0200 |    0.5201 |   0.2343 |     0.1872 |    0.0613 |             0.6760 |            0.3772 |             0.4432 |            0.3556 |                  0.3240 |                 0.3772 |             0.5568 |            0.3556 |       4 | phylogeny_aware |            1.7100 |
| logistic_regression | phylogeny_aware |       0.5561 |      0.1422 |       0.6310 |      0.1900 |          0.4210 |         0.0727 |                   0.4906 |                  0.0103 |    0.4034 |   0.2378 |    -0.0163 |    0.0171 |             0.5015 |            0.3617 |             0.4798 |            0.3606 |                  0.4985 |                 0.3617 |             0.5202 |            0.3606 |       4 | phylogeny_aware |            1.7600 |
| gradient_boosting   | random          |       0.8944 |      0.1313 |       0.9396 |      0.0762 |          0.8000 |         0.1453 |                   0.8184 |                  0.1318 |    0.8171 |   0.1448 |     0.6262 |    0.2667 |             0.7526 |            0.1881 |             0.8841 |            0.0986 |                  0.2474 |                 0.1881 |             0.1159 |            0.0986 |       4 | random          |            1.7600 |
| logistic_regression | random          |       0.7791 |      0.0859 |       0.8776 |      0.0530 |          0.6833 |         0.0687 |                   0.6557 |                  0.0709 |    0.7523 |   0.0557 |     0.3178 |    0.1492 |             0.7546 |            0.0883 |             0.5568 |            0.1035 |                  0.2454 |                 0.0883 |             0.4432 |            0.1035 |       4 | random          |            1.2700 |


### Optimism from population structure

| model               |   random |   phylogeny_aware |   optimism |
|:--------------------|---------:|------------------:|-----------:|
| logistic_regression |   0.7791 |            0.5561 |     0.2230 |
| gradient_boosting   |   0.8944 |            0.7015 |     0.1929 |


![Optimism](figures/optimism.png)

![ROC curves](figures/roc.png)

![Precision-recall curves](figures/pr.png)

### Baselines

`majority` is the floor. `known_genes` calls an isolate resistant when any curated determinant for this drug is present — the rule a clinical laboratory would apply without any model, and the bar a learned model has to clear to be worth deploying.

| model       | scheme          |   auroc |   balanced_accuracy |   sensitivity |   specificity |   very_major_error |
|:------------|:----------------|--------:|--------------------:|--------------:|--------------:|-------------------:|
| known_genes | phylogeny_aware |  0.8547 |              0.8547 |        0.7738 |        0.9356 |             0.2262 |
| known_genes | random          |  0.7506 |              0.7506 |        0.5717 |        0.9295 |             0.4283 |
| majority    | phylogeny_aware |  0.5000 |              0.5000 |        1.0000 |        0.0000 |             0.0000 |
| majority    | random          |  0.5000 |              0.5000 |        1.0000 |        0.0000 |             0.0000 |


### Fold audit

`shared_clusters` must be 0 for every fold of a grouped scheme.

|   fold |   n_train |   n_test |   train_clusters |   test_clusters |   shared_clusters | model               | scheme          |
|-------:|----------:|---------:|-----------------:|----------------:|------------------:|:--------------------|:----------------|
|      0 |        90 |       30 |               14 |              12 |                12 | logistic_regression | random          |
|      1 |        90 |       30 |               14 |              12 |                12 | logistic_regression | random          |
|      2 |        90 |       30 |               13 |               9 |                 8 | logistic_regression | random          |
|      3 |        90 |       30 |               14 |              11 |                11 | logistic_regression | random          |
|      0 |        90 |       30 |               14 |              12 |                12 | gradient_boosting   | random          |
|      1 |        90 |       30 |               14 |              12 |                12 | gradient_boosting   | random          |
|      2 |        90 |       30 |               13 |               9 |                 8 | gradient_boosting   | random          |
|      3 |        90 |       30 |               14 |              11 |                11 | gradient_boosting   | random          |
|      0 |        73 |       47 |               10 |               4 |                 0 | logistic_regression | phylogeny_aware |
|      1 |       104 |       16 |               11 |               3 |                 0 | logistic_regression | phylogeny_aware |
|      2 |        92 |       28 |               11 |               3 |                 0 | logistic_regression | phylogeny_aware |
|      3 |        91 |       29 |               10 |               4 |                 0 | logistic_regression | phylogeny_aware |
|      0 |        73 |       47 |               10 |               4 |                 0 | gradient_boosting   | phylogeny_aware |
|      1 |       104 |       16 |               11 |               3 |                 0 | gradient_boosting   | phylogeny_aware |
|      2 |        92 |       28 |               11 |               3 |                 0 | gradient_boosting   | phylogeny_aware |
|      3 |        91 |       29 |               10 |               4 |                 0 | gradient_boosting   | phylogeny_aware |


## Interpretation

| feature                    |   importance | direction   | maps_to   |
|:---------------------------|-------------:|:------------|:----------|
| kmer:AAAACCACGGACGAACTCCAA |       0.0664 | unknown     | gyrA_S83L |
| kmer:AAAACTTGTGGTGGCCTTGGT |       0.0587 | unknown     | qnrS1     |
| kmer:AAGAAATCGCACATACTGCGT |       0.0013 | unknown     | nan       |
| kmer:ACGGCCAGGCCTCACCTGCAG |       0.0001 | unknown     | nan       |
| kmer:ATGGGCATTAAGAGTCCTCAA |       0.0000 | unknown     | nan       |
| kmer:ATGGGTCCCCGAGCCCCCAAA |       0.0000 | unknown     | nan       |
| kmer:ATGGTCAAAATCTGGCTATCC |       0.0000 | unknown     | nan       |
| kmer:ATGGTCCATCTCTTCCTAACG |       0.0000 | unknown     | nan       |
| kmer:ATGGTGGTGGTTGCGTGAGGC |       0.0000 | unknown     | nan       |
| gene:group_011             |       0.0000 | unknown     | nan       |
| kmer:ATGTACAGGCTGCACTCTGGC |       0.0000 | unknown     | nan       |
| kmer:ATGTAGGCACTCGCCGTTAAT |       0.0000 | unknown     | nan       |
| kmer:ATGTATAACTGGCTGCTCTTC |       0.0000 | unknown     | nan       |
| kmer:ATGTATATCTAACGAAGGAGC |       0.0000 | unknown     | nan       |
| kmer:ATGTATCAGCTCCACATACAT |       0.0000 | unknown     | nan       |
| kmer:ATGTCATAGTTGCCGTAGTGC |       0.0000 | unknown     | nan       |
| kmer:ATGTCGCTACGAGGGTTCTTG |       0.0000 | unknown     | nan       |
| kmer:ATGGGGCGGCTGGACCCCTCA |       0.0000 | unknown     | nan       |
| kmer:ATGGCATTGCGTACACTTCGG |       0.0000 | unknown     | nan       |
| kmer:ATGGCTTCGAAGATCTGGAAT |       0.0000 | unknown     | nan       |
| kmer:ATGGCATATACCGATACGTTG |       0.0000 | unknown     | nan       |
| kmer:ATGGATATTAGACCCGAATTA |       0.0000 | unknown     | nan       |
| kmer:ATGGATATTAGACCCGAAATA |       0.0000 | unknown     | nan       |
| kmer:ATGGAGAGAAGAACTGTGGCG |       0.0000 | unknown     | nan       |
| kmer:ATGGAATCGCCATTACGCGCA |       0.0000 | unknown     | nan       |

_5 further row(s) omitted._


### Concordance with known mechanisms

|   top_n |   features matching a known mechanism |   fraction |
|--------:|--------------------------------------:|-----------:|
| 30.0000 |                                2.0000 |     0.0670 |


Recovered determinants: `gyrA_S83L, qnrS1`

High-importance features that map to nothing known are listed below. These are the rows worth a second look — occasionally a novel association, far more often a lineage marker that survived grouping:

- `kmer:AAGAAATCGCACATACTGCGT`
- `kmer:ACGGCCAGGCCTCACCTGCAG`
- `kmer:ATGGGCATTAAGAGTCCTCAA`
- `kmer:ATGGGTCCCCGAGCCCCCAAA`
- `kmer:ATGGTCAAAATCTGGCTATCC`
- `kmer:ATGGTCCATCTCTTCCTAACG`
- `kmer:ATGGTGGTGGTTGCGTGAGGC`
- `gene:group_011`
- `kmer:ATGTACAGGCTGCACTCTGGC`
- `kmer:ATGTAGGCACTCGCCGTTAAT`

## Reproducing this run

```bash
snakemake --profile workflow/profiles/test   # the run in this report, if test profile
```

### Environment

| key                | value                             |
|:-------------------|:----------------------------------|
| generated_utc      | 2026-12-19T08:17:55+00:00         |
| git_revision       | unknown                           |
| python             | 3.13.9                            |
| platform           | macOS-27.3-arm64-arm-64bit-Mach-O |
| version_numpy      | 2.5.5                             |
| version_pandas     | 3.1.2                             |
| version_sklearn    | 1.10.0                            |
| version_scipy      | 1.18.1                            |
| version_matplotlib | 3.11.2                            |
