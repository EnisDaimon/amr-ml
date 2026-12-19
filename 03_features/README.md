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
  clustering. **`clusters.tsv` is the file the cross-validation folds respect.**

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
