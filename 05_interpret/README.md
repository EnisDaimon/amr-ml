# 05_interpret — attribution and mapping back to biology

| | |
|---|---|
| **Inputs** | `04_model/summary.csv`, `04_model/best_params.json`, `03_features/features.npz` |
| **Outputs** | `importance.tsv`, `top_features.tsv`, `concordance.json` |
| **External tools** | optionally BLAST+ (`blastn`) for real unitig mapping |

`explain.py` refits the best model on the whole collection, using the
hyperparameters chosen most often across the outer folds, and ranks features by
SHAP values (tree models), coefficients (linear models), or permutation
importance as a fallback. The method used is written into the output.

## Decisions worth knowing

**The explained model is never scored.** It has seen every genome. It exists so
that attribution comes from one consistent fit rather than an average over folds
that each selected different features.

**Features are mapped in both orientations.** K-mers are canonicalised, so
roughly half of them appear in a reference as their reverse complement;
searching one strand finds only half the real matches.

**Exact containment is strict.** It suits simulated markers and identical
alleles. For real data, where the unitig may differ from the reference by the
very SNP that matters, use `blast_features`.

**The interesting rows are the unexplained ones.** High-importance features that
map to no known mechanism are occasionally a novel association and far more
often a lineage marker that survived grouping. `concordance.json` lists them
separately so they get looked at.

**Concordance is reassurance, not a result.** Recovering *gyrA* and *qnr* shows
the model found known biology; it says nothing about whether it generalises.
