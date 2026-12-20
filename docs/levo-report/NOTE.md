# Levofloxacin report, committed as evidence

A verbatim copy of `results/20261219T213136Z_levofloxacin/`, produced by the
second-drug run described in [`../pilot.md`](../pilot.md). `results/` is
gitignored, so it is copied here rather than linked.

It uses the same 708-genome collection as the ciprofloxacin report in
[`../pilot-report/`](../pilot-report/report.md) — 704 of those genomes carry a
levofloxacin phenotype — so the two are directly comparable. Both are the run with
`features.mutation_burden` enabled. Reproduce with:

```bash
python scripts/reuse_collection.py --from config.pilot.yaml --to config.pilot.levo.yaml
python 03_features/cluster_population.py --config config.pilot.levo.yaml \
    --distances work/pilot-levo/03_features/mash_distances.tsv
snakemake --config config_path=config.pilot.levo.yaml --cores 8
```
