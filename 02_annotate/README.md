# 02_annotate — annotation and curated resistance determinants

| | |
|---|---|
| **Inputs** | `01_fetch/genomes_pass.txt`, `01_fetch/genomes/*.fna` |
| **Outputs** | `hits/<genome>.tsv`, `amr_hits.tsv`, `gene_prevalence.tsv`, `gff/`, `pangenome/gene_presence_absence.csv` |
| **External tools** | Bakta or Prokka; AMRFinderPlus; optionally CARD RGI; Panaroo |

## Scripts

- `find_amr_genes.py` — one genome per invocation, so Snakemake can fan the
  stage across cores and resume after a failure. Normalises AMRFinderPlus and
  RGI output onto one schema.
- `collect_amr_hits.py` — merges the per-genome tables and reports per-gene
  prevalence.
- `annotate_genomes.py` — structural annotation, whose GFF3 files feed Panaroo.

## Decisions worth knowing

**The two AMR tools are kept side by side, not merged into a consensus.** They
disagree in informative ways — AMRFinderPlus is conservative about point
mutations, RGI reports efflux mechanisms more readily — and the `tool` column
preserves that so a disagreement can be looked at rather than averaged away.

**Prevalence is reported before any modelling.** A determinant present in 99% of
the collection cannot separate resistant from susceptible however important it
is biologically, and it is better to see that in a table than to discover it in a
confusing coefficient.

**In simulated mode the curated databases are replaced by a marker scan.** The
stage's output contract is unchanged, so the workflow path stays exercised by CI
without a 2 GB database download.
