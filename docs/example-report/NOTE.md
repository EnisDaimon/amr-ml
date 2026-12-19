# About this example

A committed copy of one run of the **simulated** test profile, produced by:

```bash
snakemake --profile workflow/profiles/test
```

It is here so the repository shows what the pipeline actually emits without
anyone having to run it. The numbers describe simulated genomes and say nothing
about real isolates — see [`BENCHMARK.md`](../../BENCHMARK.md) for what has and
has not been measured.

A real run writes the same structure to `results/<utc-timestamp>_<antibiotic>/`.
