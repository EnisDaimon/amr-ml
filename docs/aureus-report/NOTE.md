# Fourth species, committed as evidence

This directory is a verbatim copy of `results/20261223T105352Z_oxacillin/`, the
report produced by the 715-genome *Staphylococcus aureus* run described in
[`../aureus.md`](../aureus.md). `results/` is gitignored, so it is copied here
rather than linked.

Reproducing it needs the BV-BRC download, AMRFinderPlus from bioconda with its
database, and 1h 04m on eight cores:

    snakemake --config config_path=config.aureus.yaml --cores 8

Nothing in these tables was edited by hand.

Two things about this copy differ from the previous three runs.

**The timestamp is the second one.** The run was executed twice. The first pass
used a `qrdr` burden group naming `grlA` and `grlB`, symbols AMRFinderPlus does
not emit for this species, so the group collapsed and was dropped from the
matrix. The group was restored to `[gyrA, parC, parE]` and the pipeline re-run
from `build_matrices`; annotation and the Mash sketches were cached, so this
cost under three minutes. The superseded report directory is not in this
repository. `../aureus.md` describes the error and its measured consequence.

**The ablation is pipeline output now.** From this run on,
`interpret.ablation` is declared in the profile and the workflow runs it as a
stage, so `ablation_fluoroquinolone.{json,tsv}` is produced by
`snakemake` rather than by someone remembering to invoke a script. It is kept
in [`../aureus-figures/`](../aureus-figures/) with the other analyses rather
than here, so that this directory stays a verbatim copy of what `06_report`
wrote. The lineage-only baseline and the carriage measurement are post-hoc and
live there too.

The `known_genes` baseline in `baselines.tsv` is sound here, and for the first
time in the project it is also *good*: carriage was measured before it was
quoted, `mecA` is carried by 393 of 715 genomes with a PPV of 0.9211, and the
resistance rate among the 322 genomes without it is 0.31%. The rule reaches
AUROC 0.9508 under leave-one-cluster-out — higher than the gradient boosting
model's 0.9444.
