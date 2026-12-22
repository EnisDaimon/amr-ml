#!/usr/bin/env python3
"""How much of a model's accuracy rests on co-resistance rather than mechanism?

Phylogeny-aware cross-validation removes one confounder: lineage identity. A
test genome's clade is absent from training, so the model cannot recognise it
by its relatives. That is the confounder `scripts/lineage_confounding.py`
measures, and grouped folds do defeat it.

This script measures a *different* confounder that grouped folds do not touch.
A determinant for one drug class can mark resistance to another simply because
the same strains collect both under treatment pressure. Such a marker is not
causal, but neither is it lineage-bound: it travels horizontally, appears in
clades all over the tree, and therefore survives leave-one-cluster-out intact.
A model leaning on it scores well under the strictest scheme available here.

So we ablate. Three matrices, each scored under both schemes with the same
nested CV the pipeline uses:

    full      every feature the pipeline built
    minus     the off-target drug class removed
    only      nothing but the off-target drug class

If `only` scores near `full`, the headline number is largely borrowed from a
mechanism that has nothing to do with the drug being predicted.

Usage:
    python scripts/coresistance_ablation.py --config config.pseudomonas.yaml \
        --drop-prefix gyrA --drop-prefix gyrB --drop-prefix parC --drop-prefix parE \
        --drop-prefix qnr --drop-group qrdr --label fluoroquinolone
"""

from __future__ import annotations

import argparse
import json
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.config import load_config
from amrml.evaluate import nested_cv, summarise_results
from amrml.features import load_labels
from amrml.matrices import FeatureMatrix

LOGGER = logging.getLogger("ablation")


def is_off_target(name: str, gene_prefixes: tuple[str, ...], groups: tuple[str, ...]) -> bool:
    """Does this feature name belong to the drug class being ablated?

    Feature names look like ``amr_gene:gyrA_T83I`` or ``mut_burden:qrdr>=2``.
    Gene prefixes match the token after the colon; burden groups match the
    group name before the ``>=``. Matching is case-insensitive because
    AMRFinderPlus is not consistent about capitalisation.
    """
    if ":" not in name:
        return False
    kind, token = name.split(":", 1)
    token = token.lower()
    if kind == "mut_burden":
        group = token.split(">=", 1)[0]
        return group in {g.lower() for g in groups}
    return any(token.startswith(prefix.lower()) for prefix in gene_prefixes)


def subset(features: FeatureMatrix, keep: list[int], kind: str) -> FeatureMatrix:
    return FeatureMatrix(
        matrix=features.matrix[:, keep],
        genome_ids=list(features.genome_ids),
        feature_names=[features.feature_names[i] for i in keep],
        kind=kind,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--outdir", default=None)
    parser.add_argument("--drop-prefix", action="append", default=[])
    parser.add_argument("--drop-group", action="append", default=[])
    parser.add_argument("--label", default="off_target")
    parser.add_argument("--model", default="logistic_regression")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    feature_dir = config.stage_dir("03_features")
    outdir = pathlib.Path(args.outdir) if args.outdir else feature_dir
    outdir.mkdir(parents=True, exist_ok=True)

    features = FeatureMatrix.load(feature_dir / "features.npz")
    labels = load_labels(config.stage_dir("01_fetch") / "labels.tsv", config.antibiotic)
    clusters = pd.read_csv(feature_dir / "clusters.tsv", sep="\t", dtype={"genome_id": str})

    shared = [gid for gid in features.genome_ids if gid in labels.index]
    if len(shared) != len(features.genome_ids):
        raise SystemExit(f"{len(features.genome_ids) - len(shared)} genomes have no label")
    y = labels.loc[shared].to_numpy()
    groups = clusters.set_index("genome_id").loc[shared, "cluster"].to_numpy()

    prefixes = tuple(args.drop_prefix)
    burden_groups = tuple(args.drop_group)
    flagged = [
        i
        for i, name in enumerate(features.feature_names)
        if is_off_target(name, prefixes, burden_groups)
    ]
    kept = [i for i in range(len(features.feature_names)) if i not in set(flagged)]
    LOGGER.info(
        "%d features; %d belong to %s, %d do not",
        len(features.feature_names),
        len(flagged),
        args.label,
        len(kept),
    )
    if not flagged:
        raise SystemExit("nothing matched the ablation filters - check the prefixes")
    LOGGER.info("ablated: %s", ", ".join(features.feature_names[i] for i in flagged))

    arms = {
        "full": features,
        f"minus_{args.label}": subset(features, kept, "ablated"),
        f"only_{args.label}": subset(features, flagged, "off_target"),
    }

    rows = []
    for arm, matrix in arms.items():
        for scheme in ("random", "phylogeny_aware"):
            result = nested_cv(
                matrix,
                y,
                groups=groups,
                model_name=args.model,
                scheme=scheme,
                seed=config.seed,
                grid_scale="small",
                select_k=None,
            )
            summary = summarise_results([result])
            row = summary.iloc[0].to_dict()
            row["arm"] = arm
            row["n_features"] = len(matrix.feature_names)
            rows.append(row)
            LOGGER.info(
                "%s / %s: AUROC %.4f", arm, scheme, float(summary.iloc[0]["auroc_mean"])
            )

    table = pd.DataFrame(rows)
    table.to_csv(outdir / f"ablation_{args.label}.tsv", sep="\t", index=False)

    scores = {(r["arm"], r["scheme"]): float(r["auroc_mean"]) for r in rows}
    payload = {
        "ablated_class": args.label,
        "model": args.model,
        "ablated_features": [features.feature_names[i] for i in flagged],
        "auroc": {f"{arm}|{scheme}": value for (arm, scheme), value in scores.items()},
        "grouped_cost_of_removal": scores[("full", "phylogeny_aware")]
        - scores[(f"minus_{args.label}", "phylogeny_aware")],
        "grouped_from_off_target_alone": scores[(f"only_{args.label}", "phylogeny_aware")],
        "genomes": len(shared),
    }
    path = outdir / f"ablation_{args.label}.json"
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
