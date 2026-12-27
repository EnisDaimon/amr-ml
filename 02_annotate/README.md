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

**The lineage call is written to its own file, deliberately kept out of the hit
table.** TB-Profiler reports where each isolate sits in the MTBC phylogeny, and
that is the grouping variable stage 03 can fold on — but anything landing in
`HIT_COLUMNS` becomes a column of the model's feature matrix, which is the exact
leak grouped cross-validation exists to prevent. So `parse_tbprofiler` drops it
and `parse_tbprofiler_lineage` keeps it, one row per genome, written to
`lineage/<genome>.tsv` and collected into `lineage.tsv`. Both files are written
for every genome and every tool, empty when there is no call, so the workflow
declares one output rather than branching on the configuration.

Two measured things about that call, from a seeded 300-genome sample (see
`etiket-kalitesi-tb.md` Ek 4): `sub_lineage` was never deeper or shallower than
the deepest entry of the `lineage` array and always a descendant of
`main_lineage`, so the two agree and either can be read; and **2 of 300 genomes
had no call at all**, both contaminated mixtures that the `qc` thresholds reject
three ways over. Nothing is imputed here — what to do with an empty call is
stage 03's decision, which can see how many there are.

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
