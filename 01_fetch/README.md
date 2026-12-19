# 01_fetch — genomes, phenotypes, quality control

| | |
|---|---|
| **Inputs** | `config.yaml` (`data.*`, `qc.*`) |
| **Outputs** | `genomes.tsv`, `phenotypes.tsv`, `labels.tsv`, `genomes/*.fna`, `qc.tsv`, `qc_failures.tsv`, `genomes_pass.txt` |
| **External tools** | none required (CheckM/QUAST columns are used when the metadata carries them) |

## Scripts

- `fetch_metadata.py` — queries the BV-BRC data API for every public genome under
  `data.taxon_id` and its laboratory AMR phenotypes, then reduces them to one
  binary label per genome. With `data.source: simulated` it generates the whole
  collection locally instead.
- `download_genomes.py` — fetches assemblies, skipping any already on disk, so an
  interrupted download of several thousand genomes resumes rather than restarts.
- `run_qc.py` — computes assembly statistics and applies the `qc` thresholds.

## Decisions worth knowing

**`Intermediate` phenotypes are dropped, not merged.** Whether an intermediate
isolate belongs with the resistant or the susceptible class depends on the drug
and the breakpoint in force; guessing costs more credibility than the rows are
worth.

**Genomes with contradictory phenotypes are dropped.** If the same genome is
recorded as both resistant and susceptible for one antibiotic, there is no label
to learn from.

**QC produces a verdict table, not a filtered directory.** `qc.tsv` records a
pass/fail and a reason for every genome, and `qc_failures.tsv` tallies the
reasons, so the report can state how many genomes were removed and why.
