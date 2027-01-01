# Fifth species, committed as evidence

This directory is a verbatim copy of the report produced by the 673-genome
*Mycobacterium tuberculosis* run described in
[`../tuberculosis.md`](../tuberculosis.md). `results/` is gitignored, so it is
copied here rather than linked.

Reproducing it needs the BV-BRC download, TB-Profiler 7.0.1 from bioconda with
its `who_v3` database, and 21h 40m on eight cores:

    snakemake --config config_path=config.tuberculosis.yaml --cores 8

Nothing in these tables was edited by hand.

Three things about this copy are worth knowing.

**The timestamp is the third one, and only the report was ever re-rendered.**
No model has been refitted since the run finished; `04_model/` is untouched and
every number that describes the model is the one the 21h 40m run produced.

The second render fixed a float format. The first pass printed genome ids
through it: `_table` gave every non-float column a `.4f` format and tabulate
parses anything that looks numeric before applying it, so `1773.41410` and
`1773.4141` both rendered as `1773.4141`. The stratum table printed the same id
twice with different
probabilities, which is how it was noticed. `src/amrml/report.py` was fixed,
two tests were added, and the `report` rule alone was re-run — no number
changed.

The third render, the one committed here, added the curated-mechanism rank and
importance share to the Concordance section. Stage 05 was re-run to produce
them, which refits nothing the model section reports: `importance.tsv` came back
byte-identical, because this run's attribution is seeded permutation importance.
Stage 06 was then run directly rather than under Snakemake — `snakemake -R
report` cascaded into rules keyed on the default config — so this copy's
`runner` field records `06_report/build_report.py (direct re-render)` rather
than `snakemake 8.30.0`. That is narrower than the original and it is
accurate; the run itself was made under the pinned Snakemake. Neither
superseded report directory is in this repository.

**TB-Profiler replaces AMRFinderPlus on this species.** `amrfinder -l` lists 32
organisms on database 2026-10-29.1 and no *Mycobacterium* is among them, so it
has no organism-specific point-mutation set for TB. `annotate.amr.tool` is
`tbprofiler` and `amrfinder` is off. `tbprofiler_other_variants` is pinned
false, which is load-bearing: with `dr_variants` alone `rpoB` is carried by 31%
of the pre-run sample, and with uncurated variants included the same token
matches 71%.

**The `known_genes` baseline is the strongest in the project and the model does
not beat it.** The rule "resistant if a curated `rpoB` variant is present"
reaches balanced accuracy 0.9807 on these 673 genomes (TP 344, FP 6, FN 7,
TN 316), against the gradient boosting model's grouped 0.9795. Carriage was
measured before the rule was quoted, as in run four, and the determinants come
from the WHO v3 catalogue rather than from a hand-written list — which is what
this run was for.

One figure in `metrics.json` reads as a failure and is not one.
`known_mechanism_fraction` is 0.06, because it counts curated gene tokens among
a fixed top 50 and 32 of those 50 rows have importance exactly 0.0. `rpoB`
holds ranks 1 and 2 of `top_features.tsv` and 89.6% of the nonzero importance
mass.

That count is still 0.06 here and the pre-registered prediction still fails on
it, which is deliberate: the run was registered against the count, so the count
is what scores it. What changed is that `concordance.json` and the report now
also carry `known_mechanism_best_rank` (1 of 320) and
`known_mechanism_importance_share` (0.8959), which no window can move, and the
report says in a sentence which of the numbers is load-bearing. The reasoning,
and the three-run comparison that justifies the new pair, are in
`../tuberculosis.md`.

`recovered_genes` is empty in `concordance.json` for an unrelated reason: it is
built from the `maps_to` column, which reference-sequence alignment fills, and
this run configures no reference FASTA. The report used to print that as
``Recovered determinants: `none` `` directly beneath a nonzero match count,
which read as the model having found nothing. It now says the question was not
asked, names the curated gene the feature-name test did match (`rpoB`) and
labels that as the weaker claim; the list of unexplained features says the same
about itself. `concordance.json` carries `reference_mapped: false` so the two
states can be told apart by a reader and not only by a human who knows the
config.

The post-hoc analyses — the lineage-only baseline and the co-resistance
ablation — are in [`../tuberculosis-figures/`](../tuberculosis-figures/) with
the other measurements, so that this directory stays a verbatim copy of what
`06_report` wrote.
