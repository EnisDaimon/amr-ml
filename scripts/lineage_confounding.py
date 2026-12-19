#!/usr/bin/env python3
"""How much of a collection's resistance signal is just lineage identity?

Builds a feature matrix whose only features are one-hot lineage indicators -
no k-mers, no genes, nothing biological - and scores it under both
cross-validation schemes.

The result is a bound, not an estimate. Under random K-fold the model can
recognise a test genome's lineage from its training siblings and look
informative; under leave-one-cluster-out that column is all-zero in training,
so the model is at chance by construction. The gap between the two is the
amount of apparent accuracy that *any* model can harvest from population
structure alone on this collection, before it has looked at a single variant.

Usage:
    python scripts/lineage_confounding.py --config config.pilot.yaml
"""

from __future__ import annotations

import argparse
import json
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import numpy as np
import pandas as pd
from scipy import sparse, stats

from amrml.config import load_config
from amrml.evaluate import nested_cv, summarise_results
from amrml.features import load_labels
from amrml.matrices import FeatureMatrix

LOGGER = logging.getLogger("lineage")


def one_hot_lineages(clusters: pd.DataFrame, genome_ids: list[str]) -> FeatureMatrix:
    """A matrix whose only information is which lineage each genome belongs to."""
    lookup = dict(zip(clusters["genome_id"], clusters["cluster"], strict=False))
    cluster_ids = sorted({lookup[genome_id] for genome_id in genome_ids})
    column_of = {cluster: index for index, cluster in enumerate(cluster_ids)}

    rows = np.arange(len(genome_ids))
    cols = np.array([column_of[lookup[genome_id]] for genome_id in genome_ids])
    data = np.ones(len(genome_ids), dtype=np.int8)
    matrix = sparse.csr_matrix(
        (data, (rows, cols)), shape=(len(genome_ids), len(cluster_ids)), dtype=np.int8
    )
    return FeatureMatrix(
        matrix=matrix,
        genome_ids=list(genome_ids),
        feature_names=[f"lineage_{cluster}" for cluster in cluster_ids],
        kind="lineage",
    )


def association(clusters: pd.DataFrame, labels: pd.Series) -> dict[str, float]:
    """Chi-square and Cramer's V between lineage and phenotype."""
    frame = pd.DataFrame(
        {
            "cluster": clusters.set_index("genome_id").loc[labels.index, "cluster"].to_numpy(),
            "label": labels.to_numpy(),
        }
    )
    table = pd.crosstab(frame["cluster"], frame["label"])
    chi2, p_value, dof, _ = stats.chi2_contingency(table)
    n = int(table.to_numpy().sum())
    min_dim = min(table.shape) - 1
    cramers_v = float(np.sqrt(chi2 / (n * min_dim))) if n and min_dim else float("nan")
    return {
        "chi2": float(chi2),
        "p_value": float(p_value),
        "dof": int(dof),
        "cramers_v": cramers_v,
        "n": n,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = config.stage_dir("01_fetch")
    feature_dir = config.stage_dir("03_features")
    outdir = pathlib.Path(args.outdir) if args.outdir else feature_dir
    outdir.mkdir(parents=True, exist_ok=True)

    clusters = pd.read_csv(feature_dir / "clusters.tsv", sep="\t", dtype={"genome_id": str})
    labels = load_labels(fetch_dir / "labels.tsv", config.antibiotic)
    shared = [gid for gid in clusters["genome_id"] if gid in labels.index]
    labels = labels.loc[shared]
    LOGGER.info("%d genomes, %d lineages", len(shared), clusters["cluster"].nunique())

    stats_row = association(clusters, labels)
    LOGGER.info(
        "lineage vs phenotype: chi2=%.1f (dof=%d), Cramer's V=%.3f",
        stats_row["chi2"],
        stats_row["dof"],
        stats_row["cramers_v"],
    )

    features = one_hot_lineages(clusters, shared)
    groups = clusters.set_index("genome_id").loc[shared, "cluster"].to_numpy()

    results = [
        nested_cv(
            features,
            labels.to_numpy(),
            groups=groups,
            model_name="logistic_regression",
            scheme=scheme,
            seed=config.seed,
            grid_scale="small",
            # No feature screen: there are only a few hundred columns, and
            # screening them would confuse what this measurement is about.
            select_k=None,
        )
        for scheme in ("random", "phylogeny_aware")
    ]
    summary = summarise_results(results)
    summary.to_csv(outdir / "lineage_only_summary.tsv", sep="\t", index=False)

    scores = {
        row["scheme"]: float(row["auroc_mean"])
        for _, row in summary.iterrows()
        if row["model"] == "logistic_regression"
    }
    payload = {
        "association": stats_row,
        "auroc": scores,
        "lineage_only_optimism": scores.get("random", float("nan"))
        - scores.get("phylogeny_aware", float("nan")),
        "genomes": len(shared),
        "lineages": int(clusters["cluster"].nunique()),
    }
    (outdir / "lineage_only.json").write_text(json.dumps(payload, indent=2) + "\n")

    print(json.dumps(payload, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
