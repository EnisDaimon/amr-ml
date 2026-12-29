# 01_fetch — genomes, phenotypes, quality control

| | |
|---|---|
| **Inputs** | `config.yaml` (`data.*`, `qc.*`) |
| **Outputs** | `genomes.tsv`, `phenotypes.tsv`, `labels.tsv`, `conflicted.tsv`, `conflicted_sample.txt`, `genomes/*.fna`, `qc.tsv`, `qc_failures.tsv`, `genomes_pass.txt`, `conflicted_pass.txt` |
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

**The drug name is reconciled once, here, and said out loud.** The annotation
tools and the phenotype database do not spell every drug alike: TB-Profiler
reports `rifampicin` where BV-BRC stores `rifampin`, and
`eq(antibiotic,rifampicin)` matches **0** of this taxon's rows against
`rifampin`'s **151,630**. `src/amrml/drugs.py` holds the table, this stage
applies it before anything queries, and the log says when a name was changed.
`labels.tsv` is written under the canonical name, so the file states which drug
it is for in one vocabulary.

Two things that table will not do. It never matches fuzzily — `rifampin`,
`rifabutin` (100,782 rows of its own) and `rifapentine` are three molecules, as
are `ofloxacin` (82,312), `levofloxacin`, `moxifloxacin` and `ciprofloxacin`,
and a wrong merge relabels genomes without raising anything. And it does not
paper over a drug that simply is not there: TB-Profiler interprets
`rifapentine` and `terizidone`, which this database does not phenotype at all,
and that stays visible as an absence.

**A genome that contradicts itself gets no label, and `conflicted.tsv` says so.**
A genome measured resistant once and susceptible once has no label, and a
majority vote over it is a coin toss wearing a label's clothes — measured on 75
such genomes, that vote returned a resistance rate decided entirely by how ties
round. So they are dropped. What was wrong until now is that they were dropped
without a trace: the labelled table simply lacked them, and nothing downstream
could tell a genome that contradicted itself from one nobody ever measured. For
*M. tuberculosis* and rifampin that is **11,263** genomes against **33,179**
kept — a quarter of the collection, gone silently.

The file carries one row per dropped genome with `n_measurements`,
`n_resistant`, `n_susceptible` and the distinct `laboratory_typing_method`
values behind those rows, because nine-to-one and one-to-one are different
objects, and two methods disagreeing is a different finding from one method
disagreeing with itself. It carries **no** `label` column, deliberately: a
column of that name beside these genomes would be read as a label by the first
code that merged the two frames, and any value in it would be invented. The two
tables are derived from the same rows through the same drug matching, and the
stage fails loudly if they ever intersect.

It is written on every run, empty header and all. An absent file would be
ambiguous between "no genome conflicted" and "this version never looked", and a
later stage asking for the stratum would read the second as the first.

**Two pass lists, one set of thresholds.** With `data.conflicted_stratum` on, a
seeded sample of the unlabellable genomes is downloaded into the same
`genomes/` directory as everything else and held to the same QC. It has to
share the directory: stage 02 resolves an assembly as `genomes/<id>.fna`, and a
second path to the thing that must be *identical* between the two sets is a
second chance for them to differ. It has to share the thresholds for the same
reason — a stratum admitted on a weaker bar would differ from the labelled set
in its assembly quality, and any difference the run reported between the two
would be unreadable.

What separates them is `genomes_pass.txt` against `conflicted_pass.txt`. The
first is what every label-aware step reads. Letting the stratum into it would
let genomes with no label help choose which feature columns exist, because
stage 03's frequency filter, its collapsing and its feature cap all read the
whole matrix — and the training matrix would stop being the one a
labelled-only run produces. The stage also fetches BV-BRC metadata for the
stratum in the same query, since `run_qc.py` reads its CheckM columns from
there and a genome with no row passes the contamination filter by default.

**A multi-word drug name is queried as a wildcard**, because
`eq(antibiotic,<name with a space>)` matches nothing however it is encoded —
measured at 0 rows against the wildcard's 91,318 for `para-aminosalicylic
acid`, whose stored value is plain ASCII. Left alone, a run on such a drug
fetches zero rows and raises nothing, which looks exactly like a drug nobody
has phenotyped. The wildcard widens the fetch only; the exact name is applied
afterwards, so the labelled set is unchanged.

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
