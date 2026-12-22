# Third species, committed as evidence

This directory is a verbatim copy of
`results/20261222T230422Z_meropenem/`, the report produced by the 654-genome
*Pseudomonas aeruginosa* run described in
[`../pseudomonas.md`](../pseudomonas.md). `results/` is gitignored, so it is
copied here rather than linked.

Reproducing it needs the BV-BRC download, AMRFinderPlus from bioconda with its
database, and 4h 04m on eight cores:

    snakemake --config config_path=config.pseudomonas.yaml --cores 8

Nothing in these tables was edited by hand. The two post-hoc analyses quoted in
the write-up — the lineage-only baseline and the fluoroquinolone ablation — are
not pipeline output and live in [`../pseudomonas-figures/`](../pseudomonas-figures/)
instead.

Unlike the E. coli run, the `known_genes` baseline in `baselines.tsv` is sound
here: carriage rates were measured before it was quoted, and the highest for
any single entry is 10.1%. Those measurements are in
`../pseudomonas-figures/marker_carriage.meropenem.json`.
