# 03_features — feature matrices and lineage clusters

| | |
|---|---|
| **Inputs** | `01_fetch/genomes_pass.txt`, `02_annotate/amr_hits.tsv`, pan-genome and unitig output when available |
| **Outputs** | `features.npz`, `gene_matrix.npz`, `kmer_matrix.npz`, `amr_matrix.npz`, `*_groups.tsv`, `clusters.tsv`, `cluster_summary.tsv`, `mash_distances.tsv` |
| **External tools** | Panaroo or Roary; `unitig-counter` or DBGWAS; optionally `mash` |

## Scripts

- `build_matrices.py` — assembles up to three feature sets (curated AMR genes,
  accessory pan-genome, k-mers/unitigs) and combines them into one matrix.
- `cluster_population.py` — MinHash sketches → Mash distances → hierarchical
  clustering, or, with `population.cluster_source: lineage`, stage 02's
  TB-Profiler calls truncated to `population.lineage_depth`.
  **`clusters.tsv` is the file the cross-validation folds respect.**

## Decisions worth knowing

**Only label-free filtering happens here.** Frequency filters and redundancy
collapsing use no phenotypes, so running them over the whole collection is safe.
Anything label-aware — the chi-squared screen before gradient boosting — lives
inside the model pipeline, where cross-validation refits it per fold.

**Identical k-mer patterns are collapsed.** Every k-mer of a 300 bp acquired
gene is present in exactly the genomes carrying that gene, so a raw k-mer matrix
holds hundreds of perfectly collinear copies of each real signal. They waste
memory and split a linear model's coefficient hundreds of ways. Collapsing them
is what a unitig caller achieves by walking the de Bruijn graph;
`kmer_groups.tsv` records how many k-mers each surviving column stands for.

**`features.kmer.max_features` is a memory backstop and is biased.** It ranks by
variance, which discards uncommon features first — and acquired resistance genes
are often uncommon. On simulated data, capping a 72,000-feature matrix to 20,000
removed every k-mer of both causal determinants while keeping all four decoys.
It logs a warning whenever it binds; prefer unitigs or a higher `min_frequency`.

**Core genes are dropped from the pan-genome matrix.** A gene present in every
genome carries no information about which ones are resistant.

**On *M. tuberculosis* the Mash route has almost nothing to cut, so the groups
come from the lineage call instead.** Measured on 80 real TB assemblies, the
median pairwise Mash distance is **0.0011** — against 0.012 for the 708
*K. pneumoniae* genomes the shipped `cluster_threshold: 0.005` was chosen on. At
that threshold TB comes out as **3 clusters with 78 of the 80 genomes in one of
them**, and a grouping that holds 97.5% of the collection makes grouped folds
all but identical to random ones. The optimism number this project exists to
measure would then read near zero for the wrong reason.

Retuning the threshold does work — 0.0005 gives 41 clusters, largest 16 — and it
is not what `population.cluster_source: lineage` does, because a threshold tuned
per species is a number with no source outside the run it was tuned on.
TB-Profiler's lineage call is read off ~60 curated diagnostic SNPs and carries
its own provenance.

**`lineage_depth` is the whole design decision, and deeper is not safer.** On a
seeded 300-genome sample: depth 1 gives 8 clusters with the largest holding 52%
of the collection, depth 2 gives 19 (largest 27%), depth 3 gives 37 (largest
25%), depth 4 gives 48 (largest 24%) — each count including the 2 no-call
genomes as singletons, which climb to 14 by depth 4. Depth 1 is too coarse to
fold on; past 2 the largest cluster barely moves, because lineage2.2 is simply
that common. And a genome called only `lineage3` sits with `lineage3.1` at depth
1 but apart from it at depth 2, though it may well be inside it — the call
stopped because the evidence stopped. Splitting them lets close relatives
straddle a fold. Shallow is the conservative end, hence the default of 2.

**The resulting folds are lumpy, and that is a property of the collection.** Over
the sample's 19 clusters, `phylogeny_aware` with 5 requested folds gives test
sides of 6, 21, 129, 98 and 46 genomes, because lineage2.2's 81 genomes cannot
be divided; `leave_one_cluster_out` builds 15 usable folds and drops the rest as
single-class. A per-fold spread quoted over these groups is much lumpier than
the four completed runs produced, and should be read that way.

**A genome the lineage table does not cover stops the run.** A groups vector
shorter than the feature matrix is a leak, not a warning, so the stage checks
that every genome in `genomes_pass.txt` has a row and names the ones that do not.


## The prediction stratum's matrix

`project_stratum.py` builds a second matrix, for the genomes that carry no
label, and does it apart from `build_matrices.py` on purpose.

**Every filter in `build_matrices.py` reads the whole matrix.** Minimum
frequency, maximum frequency, `collapse_identical`, the feature cap: each
decides which columns survive by looking at every row. A genome in that matrix
therefore helps choose the feature space, whether or not it has a label. Let
the stratum in and the training matrix is no longer the one a labelled-only run
would produce, the four completed runs are no longer comparable, and nothing
raises — the run finishes and reports a number.

So the stratum is built separately and **projected onto the columns the
labelled collection chose**, by name and in the trained order. Handing an
estimator the right columns in the wrong order produces a probability for every
genome and no error at all, which is why the projection is by name and the
prediction stage refuses a matrix whose column list is not identical.

Three things the projection cannot do better, all recorded in
`stratum_feature_summary.tsv`:

- **A training feature the stratum does not carry becomes zero.** That is the
  correct reading — the column exists because a *training* genome had that gene
  or k-mer — but a stratum that carries almost none of them is being compared
  against a zero vector rather than scored, and the `carried` and `empty`
  counts are the only way to notice.
- **A feature only the stratum has is dropped.** The model has no coefficient
  for it.
- **A whole feature set the stratum could not build stops the run.** Panaroo's
  pan-genome and unitig-counter's unitigs are joint analyses over the labelled
  assemblies; a genome they never saw cannot be given zeros, because absence
  from an analysis is not absence of a gene.

One honest caveat with no fix: `collapse_identical` names a surviving column
after the lexicographically smallest member of its group, and the group's
members are identical *across the training rows only*. For a stratum genome
they may differ, and the projection reads the representative alone. That is
what a unitig caller does when it walks the de Bruijn graph, and there is no
more consistent choice available.
