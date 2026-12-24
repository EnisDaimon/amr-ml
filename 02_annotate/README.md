# 02_annotate — annotation and curated resistance determinants

| | |
|---|---|
| **Inputs** | `01_fetch/genomes_pass.txt`, `01_fetch/genomes/*.fna` |
| **Outputs** | `hits/<genome>.tsv`, `amr_hits.tsv`, `gene_prevalence.tsv`, `gff/`, `pangenome/gene_presence_absence.csv` |
| **External tools** | Bakta or Prokka; AMRFinderPlus; optionally CARD RGI; TB-Profiler for *M. tuberculosis*; Panaroo |

## Scripts

- `find_amr_genes.py` — one genome per invocation, so Snakemake can fan the
  stage across cores and resume after a failure. Normalises AMRFinderPlus,
  RGI and TB-Profiler output onto one schema.
- `collect_amr_hits.py` — merges the per-genome tables and reports per-gene
  prevalence.
- `annotate_genomes.py` — structural annotation, whose GFF3 files feed Panaroo.

## Decisions worth knowing

**On *M. tuberculosis*, TB-Profiler replaces AMRFinderPlus rather than joining
it.** `annotate.amr.tool: tbprofiler` switches the caller. This is not a
preference: `amrfinder -l` lists 32 organisms and no *Mycobacterium* is among
them, so on TB it has no organism-specific point-mutation set to work from.
TB-Profiler carries the WHO v3 catalogue instead. Two things the swap changes,
both documented at `parse_tbprofiler`: `coverage` goes missing, because what
TB-Profiler reports in its place is a read depth that from an assembly is a
constant placeholder; and the drug names are the tool's own, so `rifampicin`
here against `rifampin` in the BV-BRC phenotypes.

**The two general-purpose AMR tools are kept side by side, not merged into a
consensus.** They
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
