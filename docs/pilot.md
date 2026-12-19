# Pilot run: 708 real *Klebsiella pneumoniae* genomes

The first run against real data rather than the simulation. It was meant to
check that the fetch stage works; it ended up producing the project's clearest
result.

Reproduce with:

```bash
python 01_fetch/fetch_metadata.py  --config config.pilot.yaml
python 01_fetch/download_genomes.py --config config.pilot.yaml --workers 6
python 01_fetch/run_qc.py          --config config.pilot.yaml
python 03_features/cluster_population.py --config config.pilot.yaml
python scripts/lineage_confounding.py    --config config.pilot.yaml
```

## The collection

| | |
|---|---|
| Source | BV-BRC, *K. pneumoniae* (taxon 573), ciprofloxacin |
| Phenotype records | 84,170 |
| Genomes with a usable label | 38,043 (21,333 R / 16,710 S) |
| Dropped for contradictory measurements | 621 |
| Sampled, class-balanced | 750 (375 / 375) |
| Downloaded | 750, no failures, 3.9 GB |
| Passed QC | 708 (365 R / 343 S) |
| Lineage clusters | 206 |

QC rejections, counted by reason rather than by genome, since one assembly can
fail several: contamination 21, contigs 18, completeness 11, length 7, N50 6.

![Cluster sizes](pilot-figures/real_clusters.png)

## The result

A model was given exactly one kind of feature: a one-hot indicator of which
lineage cluster each genome belongs to. No k-mers, no genes, no variants —
nothing biological whatsoever. It cannot know anything about resistance
mechanisms, because it has not been shown any.

| Cross-validation | AUROC |
|---|---|
| Random K-fold | **0.908** |
| Phylogeny-aware (leave-lineage-out) | **0.500** |

0.908 from lineage identity alone. That is higher than many published AMR
prediction models report for their actual models, and it is pure leakage: under
random folds, a test genome's clonal siblings sit in the training set, so
"which clone is this?" answers "is it resistant?" without any biology.

The 0.500 is not a weak result, it is an arithmetic certainty: when a whole
lineage is held out, its indicator column is all-zero in training, so the model
has nothing to go on. That is the point. Any honest number this collection can
produce must come from features that generalise across lineages.

Why it works so well: **185 of the 206 clusters are phenotypically pure** — every
genome in them carries the same label. Those clusters hold 429 genomes, 61% of
the collection. Several of the largest are entirely resistant (73, 35 and 33
genomes). Lineage and phenotype are associated at Cramér's V = 0.85
(χ² = 511, dof = 205, p ≈ 4e-28).

On the simulated data the same measurement gives 0.769 against 0.500. The real
collection is substantially worse, which is the expected direction: BV-BRC is
built from outbreak investigations and surveillance of successful clones, not
from a random sample of the species.

## What this does and does not show

It does **not** say that k-mer or gene models are worthless. It puts a number on
how much apparent accuracy is available for free from population structure on
this collection, and therefore how much of a random-CV score has to be
discounted before it means anything. A model scoring 0.90 under random folds has
not beaten this baseline.

It also does not validate the modelling stages on real data: those did not run.

## What did not run, and why

| Stage | Status |
|---|---|
| `01_fetch` | ran |
| `03_features` population clustering | ran |
| `02_annotate` | **blocked** — no AMRFinderPlus, RGI, Bakta or Prokka installed |
| `03_features` gene presence/absence | **blocked** — no Panaroo or Roary |
| `03_features` k-mers | **blocked** — see below |
| `04`–`06` | blocked, no features |

The k-mer matrix is blocked by memory, not by a missing tool. Each assembly
yields about 5.5M canonical 31-mers; across 708 real genomes the union runs to
tens of millions of distinct k-mers, and the pure-Python counter holds them as
a dictionary of strings. The test profile's built-in counter exists so the
pipeline runs without bioconda, not so it scales — `unitig-counter` or DBGWAS is
the real answer, and `config.yaml` already defaults to it.

Running the modelling stages needs a bioconda environment (`environment.yml`),
which on this machine means an osx-64 environment under Rosetta, plus the
AMRFinderPlus database.

## What the real API cost

Everything below was invisible against simulated data and cost one debugging
session each:

- `www.bv-brc.org/api` is behind a bot challenge and serves an interstitial page
  to non-browser clients. Queries go to `p3.theseed.org/services/data_api`.
- `ftp.bvbrc.org` does not answer from every network; assemblies fall back to the
  `genome_sequence` core. Probing it once per run rather than once per genome
  turned a five-hour download into 30 minutes.
- `genome_amr` carries neither `taxon_lineage_ids` nor `measurement_unit` nor
  `laboratory_typing_platform`; selecting one returns HTTP 400.
- `max_genomes` capped the *metadata* query, so the run intersected an arbitrary
  slice of the taxon with the labelled genomes and kept the overlap.
- Genome ids such as `573.10010` are strings that look like floats. Read without
  an explicit converter, the id became `573.1001` and matched nothing.
- **The cluster threshold was wrong for within-species work.** The default 0.02
  Mash distance put 700 of 708 genomes in a single cluster, which would have
  made the grouped folds meaningless while still producing plausible-looking
  output. The measured median pairwise distance within the species is 0.012. The
  default is now 0.005, and the distance distribution should be checked before
  trusting it on another species.

That last one is the reason this pilot was worth running. A wrong threshold does
not crash; it silently turns phylogeny-aware cross-validation back into random
cross-validation, and the headline claim with it.
