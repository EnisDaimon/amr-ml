# Second species: 717 real *Escherichia coli* genomes

Every number in [`../BENCHMARK.md`](../BENCHMARK.md) was measured on one
species. The project's central claim — that random cross-validation is
optimistic because its folds leak lineages — is a claim about population
structure, not about *K. pneumoniae*, so it is worth nothing until it is tried
somewhere else. This is that attempt.

The short version: **the claim survived, and the prediction behind it was
wrong.** Lineage confounding in this collection is as strong as in the pilot,
to three decimal places. The real model's optimism nonetheless collapsed from
0.074 to 0.002. Both facts are in the same run, and understanding why they sit
together is the useful part.

Reproduce with:

```bash
snakemake --config config_path=config.ecoli.yaml --cores 8
python scripts/lineage_confounding.py --config config.ecoli.yaml
```

## Why E. coli

It is the other Enterobacterales workhorse, it is far more deeply sampled in
BV-BRC, and its population is *more* structured, not less: the phylogroups
(A, B1, B2, D, E, F) are old, deep splits, and the globally dominant
fluoroquinolone-resistant clone ST131 sits inside B2. The reasoning was that if
grouping folds by lineage matters anywhere, it should matter more here.

That reasoning was sound and the conclusion was still wrong. It is recorded
here rather than quietly deleted, because the way it failed is the finding.

## The collection

| | |
|---|---|
| Source | BV-BRC, *E. coli* (taxon 562), ciprofloxacin |
| Phenotype records | 238,861 |
| Genomes with a usable label | 110,711 (23,190 R / 87,521 S) |
| Dropped for contradictory measurements | 211 |
| Sampled, class-balanced | 750 (375 / 375) |
| Downloaded | 750, no failures |
| Passed QC | 717 |
| Modelled | 717 (356 R / 361 S) |
| Feature matrix | 615 features (583 AMR gene, 32 mutation burden) |

Two things in that table are worth more than their one line.

**The phenotype count found a bug.** `fetch_amr_phenotypes` capped its query at
200,000 rows and said nothing when a species had more. *K. pneumoniae* carries
about 1,600 ciprofloxacin rows, so the cap had never been reached and looked
like a generous ceiling rather than a sampling decision. E. coli carries
238,861. The collection would have been drawn from the API's first 200,000
rows — submission order, not a random sample — and nothing in the logs would
have said so. Measured against the live API, the truncated query sees 91,944
labelled genomes against 110,711 for the full one. The limit is now
config-driven and `_query` warns when the real match count exceeds it, which
the data API reports in a `Content-Range` header even when the body is capped.

**The contradiction count is not zero.** The pilot dropped 621 of 38,664
genomes for disagreeing with themselves; this run dropped 211 of 110,922 —
a lower rate, but the same phenomenon: one strain tested in several
laboratories, against different breakpoints, in different years.

## Population structure: the measurement that had to come first

`population.cluster_threshold` was inherited at 0.005 — a Mash distance of
about 99.5% ANI — because that is what worked for the pilot. It is the one
parameter that had no reason to transfer, and reading any grouped-CV number
before checking it would have been unjustified. From
[`ecoli-figures/mash_distances.summary.json`](ecoli-figures/mash_distances.summary.json):

| | *K. pneumoniae* (708) | *E. coli* (717) |
|---|---|---|
| Median pairwise Mash distance | 0.0119 | 0.0245 |
| Approximate ANI at the median | 98.8% | 97.6% |
| Pairs below the 0.005 threshold | 4.68% | 2.64% |
| Clusters | 206 | 277 |
| Singleton clusters | 135 (19% of genomes) | 213 (30% of genomes) |
| Largest cluster | 107 | 77 |

E. coli is twice as diverse at the median, which is the expected consequence of
the phylogroup structure. The threshold is therefore *stricter* in relative
terms here — it admits 2.64% of pairs rather than 4.68% — and produces
correspondingly more singletons.

What it did not do is shatter the species. 30% of genomes sitting alone is
higher than the pilot's 19%, but 277 groups across five folds is comfortable,
70% of genomes are in multi-genome clusters, and two clusters hold 77 and 60
genomes. `leakage.tsv` confirms the folds did what they claim: grouped folds
share **0** clusters between train and test, random folds share 33–42.

The threshold was left at 0.005. Nothing here argues for changing it.

## The result

AUROC, mean over five outer folds, from
[`ecoli-report/summary.csv`](ecoli-report/summary.csv):

| Model | Random | Phylogeny-aware | Optimism |
|---|---|---|---|
| Gradient boosting | 0.9949 | 0.9930 | 0.0019 |
| Logistic regression | 0.9938 | 0.9910 | 0.0028 |

Against the pilot's 0.074 and 0.055. The gap did not shrink a little; it
practically vanished.

## Why the gap vanished — and why that is not reassuring

The obvious explanation would be that this collection is less confounded. It is
not. From
[`ecoli-figures/lineage_only.ciprofloxacin.json`](ecoli-figures/lineage_only.ciprofloxacin.json),
a model given nothing but a one-hot indicator of which lineage cluster a genome
belongs to — no genes, no k-mers, nothing biological:

| | *K. pneumoniae* | *E. coli* |
|---|---|---|
| Lineage identity alone, random folds | 0.9084 | 0.9070 |
| Lineage identity alone, grouped folds | 0.5000 | 0.5000 |
| Cramér's V, lineage vs phenotype | — | 0.948 |

0.907 against 0.908. The leak path is exactly as wide as it was. The clusters
say the same thing directly: the 77-genome cluster is 94.8% resistant, the
60-genome cluster is 0% resistant.

So the model *could* have scored 0.907 by memorising lineage. It did not,
because it did not need to. The importance table has two rows with signal in
them and 613 with floating-point noise (1e-17):

```
amr_gene:gyrA_S83L      0.0153
mut_burden:gyrA>=2      0.0107
```

`gyrA` S83L on its own, as a one-feature rule over the 717 modelled genomes:

| | |
|---|---|
| Genomes carrying it | 395, of which 355 resistant (PPV 89.9%) |
| Genomes without it | 322, of which **1** resistant (0.3%) |
| Accuracy as a standalone rule | 94.3% |

In this collection the substitution is close to a *necessary condition* for
ciprofloxacin resistance. A directly measured, near-deterministic causal
feature transfers perfectly across lineages, so how the folds are drawn stops
mattering.

This refines the project's claim rather than weakening it:

- The **opportunity** to cheat is a property of the collection, and it is
  identical in both species.
- Whether a model **takes** that opportunity depends on whether a strong causal
  feature is in the matrix. In *K. pneumoniae* ciprofloxacin resistance is more
  often plasmid- and efflux-mediated, no single feature is this good, and the
  model leans on lineage. In E. coli it has `gyrA` S83L and does not.
- **You cannot know in advance which case you are in.** Both numbers are
  needed: the lineage-only baseline says whether the leak path is open, and the
  optimism gap says whether this particular model walked down it.

Phylogeny-aware CV was not less necessary here. It is what established that
this model is honest, which is a result and not a formality.

## What this run got wrong

**The `known_genes` baseline is void and it is this run's configuration that
voided it.** `interpret.known_genes` was extended for E. coli with the
`acrAB-tolC` efflux system and its `marA`/`soxS`/`rob` regulators, on the
reasoning that these are the efflux route in this species. They are also
present in essentially every *E. coli*. AMRFinderPlus does not report the core
housekeeping copies at all — `acrA`, `acrB`, `tolC`, `marA`, `rob` and `mdfA`
are absent from all 717 genomes — but two of the additions it does report are
near-universal:

| Gene | Genomes carrying it |
|---|---|
| `acrF` | 687 / 717 (95.8%) |
| `emrD` | 313 / 717 (43.7%) |

The baseline rule is "predict resistant if any known determinant is present",
so with `acrF` at 95.8% it predicted resistant for almost everyone: sensitivity
1.0, specificity ~0, AUROC 0.5. That number appears in
[`ecoli-report/baselines.tsv`](ecoli-report/baselines.tsv) and should not be
quoted. The gene list is kept as it was so the committed report reproduces;
the fix for the next run is to restrict it to determinants that *confer*
resistance.

A second, smaller blemish: `--plus` brings virulence genes into the matrix, so
`ehxA`, `nleB`, `iutA` and `capU` appear in the concordance report's
"unexplained top features". Their importance is zero. They cost nothing but
they make that report harder to read than it should be.

## Side findings

**`oqxAB` is present in 14–18 of the 717 genomes (about 2%).** It is native to
the *K. pneumoniae* chromosome and only mobile in E. coli, so finding it here
at low frequency is the expected signature of plasmid transfer rather than an
artefact.

**Clinical error rates improved.** Gradient boosting under grouped folds:
very major error 2.29% ± 2.69, major error 2.52% ± 2.39 — materially better
than the pilot's, which is what a near-deterministic marker buys.

## Cost

2h 18m wall on eight cores, 723 Snakemake steps, no failures.
Annotation — 717 AMRFinderPlus runs, 2 threads × 4 concurrent — took about an
hour, well under the pilot's 5h 46m for 708 genomes. Nested CV: 334 s for
gradient boosting, **2.19 s** for logistic regression, which again lands within
0.002 AUROC of the boosted model.

Getting there cost one bug of someone else's. AMRFinderPlus delegates
Shiga-toxin typing to StxTyper, StxTyper 1.0.45 interpolates the assembly path
into an unquoted shell command, and the workdir here sits under
`.../Application Support/...`. A space in the path splits the argument, the
BLAST database is never built, and the step dies reading a log it never wrote.
StxTyper runs only for `--organism Escherichia`, so the same assemblies in the
same directory annotated cleanly for the entire *K. pneumoniae* pilot and
failed on the first four genomes here. `run_amrfinder` now passes a
whitespace-free symlink.

Both bugs this run surfaced — that one and the truncated phenotype query — were
invisible on one species and unmissable on two. That is the argument for
running a second species, independent of anything the second species said.
