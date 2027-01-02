# TB label-quality measurement

The scripts that produced [`etiket-kalitesi-tb.md`](../../etiket-kalitesi-tb.md),
kept so the measurement can be repeated rather than taken on trust.

They are **measurement scripts, not pipeline code**. Nothing in `src/amrml/`
imports them, no test covers them, and they are not wired into the workflow.
They were written to answer one question — how much of BV-BRC's *M. tuberculosis*
rifampin phenotype data survives harmonisation, and whether what is dropped is
dropped evenly — and they are committed because the answer governs a run that has
not been built yet.

## What they are for

`src/amrml/bvbrc.py::harmonise_phenotypes` drops any genome carrying more than
one distinct binary label for the same antibiotic. For the four completed
species that cost little. For TB rifampin it drops a quarter of the labelled
collection, so the question is whether the survivors are a fair sample. These
scripts measure that; they do not fix it.

One of them is a later addition and one step less throwaway.
`fluoroquinolones.py` writes a summary that is committed to
`docs/tuberculosis-figures/` and quoted in `docs/tuberculosis.md`, so its
numbers — unlike every other number these scripts produce — are guarded by
`tests/test_documented_numbers.py`. The script itself is still uncovered; it is
the archived output that is pinned.

## Running them

The data is **not committed** — `.gitignore` keeps `*.tsv` out, and these
downloads are ~40 MB. Fetch into an empty directory outside the repository and
run the scripts from inside it, since the ones that aggregate glob `*.tsv` in
the working directory:

```bash
mkdir -p /tmp/tblabels && cd /tmp/tblabels
```

```bash
python /path/to/amr-ml/scripts/tb-labels/fetch.py 1773 rifampin rifampin.tsv
```

```bash
python /path/to/amr-ml/scripts/tb-labels/analyse.py rifampin.tsv rifampin
```

| script | what it does |
|---|---|
| `fetch.py` | Pages one taxon/antibiotic out of the `genome_amr` core as TSV. Takes the total from the `Content-Range` header, so it knows when it has everything. `taxon drug outfile`. |
| `fetchmeta.py` | The same for the `genome` core: country, year, host, assembly QC. Writes `genome_meta.tsv`. |
| `analyse.py` | One drug: phenotype vocabulary, conflict rate, conflict rate by measurement depth, and whether the stated typing method predicts the label. `file drug`. |
| `summary.py` | Every `*.tsv` in the directory, one row per drug. |
| `fluoroquinolones.py` | The three fluoroquinolones against each other: pairwise label agreement, which direction the disagreement runs, and the MIC distribution of the resistant rows on each side of it, with the share of rows that carry an MIC at all. Unlike its siblings it writes a committed summary and its numbers are guarded by `tests/test_documented_numbers.py`, because `docs/tuberculosis.md` quotes them. `directory --out file`. |
| `decision.py` | The table the decision was made on: conflict rate among genomes with ≥2 labelled rows, how many conflicts carry identical provenance, exact ties, and the R rate of what gets dropped. |
| `bias.py` | One drug, conflict structure in detail: the (rows, how many said R) shape, and whether conflicting rows are distinct measurements or the same stated measurement with opposite phenotypes. `drug`. |
| `meta.py` | Joins the labels to `genome_meta.tsv`: conflict share by country, year, host and assembly quality. `drug`. |
| `mtbc.py` | What is in the collection: resolves every `taxon_id` in `genome_meta.tsv` against BV-BRC's `taxonomy` core and reports which MTBC members are present and how many genomes sit under a strain-level taxon. No arguments. |
| `lineage_sample.py` | Draws a seeded random sample of labelled genomes, runs TB-Profiler `--fasta` on each and records the lineage call, so the empty-call rate rests on a sample rather than on 24 genomes. `labels.tsv -n 300`; `--retry-failures` re-runs only the rows that errored. Needs the `amrml-tb` env, not `amrml-bio`. |

Reproduced on 2026-12-24 after the scripts were moved here and tidied for the
linter; every figure in `etiket-kalitesi-tb.md` came back identical, including
rifampin's 27.39% conflict rate among multi-row genomes, 7,471 provenance-free
conflicts, 33,179 survivors and the 0.3626-vs-0.1554 R-rate split.

`mtbc.py` and `lineage_sample.py` came later, on 2026-12-26/27, and answered the
first two items of `etiket-kalitesi-tb.md`'s "Ölçülmeyenler" list; see its Ek 4.
`mtbc.py` needs only `genome_meta.tsv`. `lineage_sample.py` needs TB-Profiler, which
lives in `amrml-tb` — pass `--tb-bin /opt/anaconda3/envs/amrml-tb/bin` and do not
activate that env: activation changes `CONDA_PREFIX`, which AMRFinderPlus uses to
find its database. Its 300-genome table was
re-derived from the cached results by the committed copy of the script and came back
identical on every column.

## Two things they measure that are easy to misread

**The headline 25% is not a TB-versus-the-rest fact.** 25.34% of labelled TB
genomes conflict against 1.70% for *S. aureus* oxacillin, but 92.5% of TB
genomes carry two or more labelled rows against 6.9% for oxacillin. Conditioned
on having something to disagree about the rates are 27.39% and 24.61% — close
to each other. TB is not labelled worse; it is labelled *more*, and this
database records every disagreement.

**The drop is not even, and the direction differs by drug.** For rifampin the
clean set is 36.26% resistant while the resolvable conflicts are 15.54%, so
dropping them enriches for resistance. For oxacillin it runs the other way
(52.81% vs 84.47%, on 161 genomes). This is why the conflicted genomes are kept
as a separate stratum rather than discarded.

## Caveats

- Throwaway quality: positional arguments, no `--help`, no error handling worth
  the name. Tidied only enough to pass `ruff`.
- `fetch.py` sleeps 0.34 s between pages and retries with a backoff. Do not
  remove that: it is a public API with no key and no published rate limit.
- `genome_meta.tsv` had 332 duplicated `genome_id` rows when fetched
  (46,764 rows, 46,598 distinct). `meta.py` does not deduplicate, so its
  per-country counts are row counts, not genome counts.
- `collection_year` is missing for 82% of genomes, which is why no time trend
  is reported.
