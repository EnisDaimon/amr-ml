#!/usr/bin/env python3
"""Stage 04 — nested cross-validation under every requested CV scheme.

Each model is evaluated once per scheme, so the output contains the pair of
numbers the project is really about: what random K-fold claims, and what
survives once folds respect lineage boundaries.  Both are written; neither is
hidden.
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
from amrml.cv import assert_no_leakage, split_indices
from amrml.evaluate import (
    evaluate_baselines,
    nested_cv,
    optimism_gap,
    summarise_results,
)
from amrml.features import align_dataset, describe_dataset, load_labels
from amrml.matrices import FeatureMatrix

LOGGER = logging.getLogger("04_model")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--features-dir", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    features_dir = (
        pathlib.Path(args.features_dir) if args.features_dir else config.stage_dir("03_features")
    )
    outdir = pathlib.Path(args.outdir) if args.outdir else config.stage_dir("04_model")
    outdir.mkdir(parents=True, exist_ok=True)

    features = FeatureMatrix.load(features_dir / "features.npz")
    amr_matrix = FeatureMatrix.load(features_dir / "amr_matrix.npz")
    labels = load_labels(fetch_dir / "labels.tsv", config.antibiotic)
    clusters = pd.read_csv(features_dir / "clusters.tsv", sep="\t", dtype={"genome_id": str})

    features, y, groups = align_dataset(features, labels, clusters)
    dataset = describe_dataset(features, y, groups)
    LOGGER.info("dataset: %s", dataset)
    (outdir / "dataset.json").write_text(json.dumps(dataset, indent=1), encoding="utf-8")

    schemes = list(config.get("model.cv.schemes", ["random", "phylogeny_aware"]))
    models = list(config.get("model.targets", ["logistic_regression", "gradient_boosting"]))
    outer = int(config.get("model.cv.outer_folds", 5))
    inner = int(config.get("model.cv.inner_folds", 3))
    grid_scale = config.get("model.grid_scale", "default")

    # Fail loudly before spending compute if the grouped folds are not clean.
    for scheme in schemes:
        if scheme != "random":
            folds = split_indices(scheme, y, groups, n_splits=min(outer, len(set(groups))), seed=config.seed)
            assert_no_leakage(folds, groups)
            LOGGER.info("%s: %d folds, no cluster shared across any split", scheme, len(folds))

    results = []
    predictions = []
    fold_metrics = []
    leakage = []
    best_params: dict[str, list[dict]] = {}

    for scheme in schemes:
        for model_name in models:
            LOGGER.info("evaluating %s under %s", model_name, scheme)
            result = nested_cv(
                features,
                y,
                groups,
                model_name=model_name,
                scheme=scheme,
                outer_folds=outer,
                inner_folds=inner,
                seed=config.seed,
                grid_scale=grid_scale,
                select_k=int(config.get("model.select_k", 5_000)),
                class_weight=config.get("model.class_weight", "balanced"),
            )
            results.append(result)
            predictions.append(result.predictions)
            fold_metrics.append(
                result.fold_metrics.assign(model=model_name, scheme=scheme)
            )
            leakage.append(result.leakage.assign(model=model_name, scheme=scheme))
            best_params[f"{model_name}|{scheme}"] = result.best_params

    summary = summarise_results(results)
    summary.to_csv(outdir / "summary.csv", index=False)
    pd.concat(predictions, ignore_index=True).to_csv(
        outdir / "predictions.tsv", sep="\t", index=False
    )
    pd.concat(fold_metrics, ignore_index=True).to_csv(
        outdir / "fold_metrics.tsv", sep="\t", index=False
    )
    pd.concat(leakage, ignore_index=True).to_csv(outdir / "leakage.tsv", sep="\t", index=False)
    (outdir / "best_params.json").write_text(json.dumps(best_params, indent=1), encoding="utf-8")

    gap = optimism_gap(summary)
    gap.to_csv(outdir / "optimism.csv", index=False)
    if not gap.empty:
        for row in gap.itertuples(index=False):
            LOGGER.info(
                "%s: random AUROC %.3f -> phylogeny-aware %.3f (optimism %.3f)",
                row.model,
                row.random,
                row.phylogeny_aware,
                row.optimism,
            )

    baselines = pd.concat(
        [
            evaluate_baselines(
                features,
                y,
                groups,
                scheme=scheme,
                amr_matrix=amr_matrix,
                known_genes=list(config.get("interpret.known_genes", [])),
                folds=outer,
                seed=config.seed,
            )
            for scheme in schemes
        ],
        ignore_index=True,
    )
    baselines.to_csv(outdir / "baselines.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
