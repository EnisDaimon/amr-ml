# Second species, committed as evidence

This directory is a verbatim copy of
`results/20261221T175625Z_ciprofloxacin/`, the report produced by the
717-genome *E. coli* run described in [`../ecoli.md`](../ecoli.md).
`results/` is gitignored, so it is copied here rather than linked.

Reproducing it needs the BV-BRC download, AMRFinderPlus from bioconda with its
database, and 2h 18m on eight cores:

    snakemake --config config_path=config.ecoli.yaml --cores 8

Nothing in these tables was edited by hand. One number in them is not worth
reading: the `known_genes` baseline, which this run's configuration broke. See
[`../ecoli.md`](../ecoli.md) for why, and do not quote it.
