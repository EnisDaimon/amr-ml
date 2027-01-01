#!/usr/bin/env python3
"""Stage 05 — which features drive the predictions, and what they correspond to.

The model explained here is refitted on the whole collection, using the
hyperparameters chosen most often across the outer folds.  That fit is for
attribution only and is never scored: every genome is in its training set.

Features are then mapped back to reference sequences and compared with the
drug's established mechanisms, because a ranked list of 31-mers that nobody has
traced to a gene is not yet a result.
"""

from __future__ import annotations

import argparse
import json
import logging
import pathlib
import sys
from collections import Counter

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.config import load_config
from amrml.features import align_dataset, load_labels
from amrml.interpret import (
    concordance_with_known,
    feature_importance,
    fit_final_model,
    map_features_to_reference,
)
from amrml.matrices import FeatureMatrix
from amrml.models import build_model, clamp_select_k

LOGGER = logging.getLogger("05_interpret")


def pick_best_model(summary: pd.DataFrame, preferred_scheme: str = "phylogeny_aware") -> str:
    """Best model by the honest scheme, falling back if it was not run."""
    scheme = (
        preferred_scheme
        if preferred_scheme in set(summary["scheme"])
        else summary["scheme"].iloc[0]
    )
    subset = summary[summary["scheme"] == scheme].sort_values("auroc_mean", ascending=False)
    return str(subset["model"].iloc[0])


def modal_params(entries: list[dict]) -> dict:
    """The hyperparameter set chosen most often across the outer folds."""
    if not entries:
        return {}
    counted = Counter(json.dumps(entry, sort_keys=True) for entry in entries)
    return json.loads(counted.most_common(1)[0][0])


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--features-dir", default=None)
    parser.add_argument("--model-dir", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    features_dir = (
        pathlib.Path(args.features_dir) if args.features_dir else config.stage_dir("03_features")
    )
    model_dir = pathlib.Path(args.model_dir) if args.model_dir else config.stage_dir("04_model")
    outdir = pathlib.Path(args.outdir) if args.outdir else config.stage_dir("05_interpret")
    outdir.mkdir(parents=True, exist_ok=True)

    features = FeatureMatrix.load(features_dir / "features.npz")
    labels = load_labels(fetch_dir / "labels.tsv", config.antibiotic)
    clusters = pd.read_csv(features_dir / "clusters.tsv", sep="\t", dtype={"genome_id": str})
    features, y, _ = align_dataset(features, labels, clusters)

    summary = pd.read_csv(model_dir / "summary.csv")
    best_params = json.loads((model_dir / "best_params.json").read_text(encoding="utf-8"))
    model_name = pick_best_model(summary)
    scheme = "phylogeny_aware" if f"{model_name}|phylogeny_aware" in best_params else "random"
    params = modal_params(best_params.get(f"{model_name}|{scheme}", []))
    LOGGER.info("explaining %s (params chosen under %s: %s)", model_name, scheme, params)

    estimator, _ = build_model(
        model_name,
        seed=config.seed,
        class_weight=config.get("model.class_weight", "balanced"),
        select_k=int(config.get("model.select_k", 5_000)),
        grid_scale=config.get("model.grid_scale", "default"),
    )
    estimator = clamp_select_k(estimator, features.shape[1])
    model = fit_final_model(estimator, features, y, params)

    importance = feature_importance(
        model,
        features,
        y,
        max_samples=int(config.get("interpret.shap_max_samples", 500)),
        seed=config.seed,
    )
    top_n = int(config.get("interpret.top_n", 50))
    importance.head(top_n * 4).to_csv(outdir / "importance.tsv", sep="\t", index=False)

    reference = config.get("interpret.reference_fasta")
    reference_path = (
        pathlib.Path(reference)
        if reference
        else next(
            (
                path
                for path in (
                    fetch_dir / "reference" / "amr_markers.fasta",
                    fetch_dir / "reference" / "accessory_markers.fasta",
                )
                if path.exists()
            ),
            None,
        )
    )

    reference_mapped = reference_path is not None and reference_path.exists()
    if reference_mapped:
        mapped = map_features_to_reference(importance, reference_path, top_n=top_n)
    else:
        LOGGER.warning("no reference sequences available; skipping feature mapping")
        mapped = importance.head(top_n).assign(maps_to="", mapped=False)
    mapped.to_csv(outdir / "top_features.tsv", sep="\t", index=False)

    concordance = concordance_with_known(
        mapped,
        list(config.get("interpret.known_genes", [])),
        top_n=top_n,
        # The full frame, not the mapped window: the rank and the importance
        # share are only meaningful against every feature the model scored.
        importance=importance,
        # So that an empty `recovered_genes` can be told apart from a question
        # that was never asked.
        reference_mapped=reference_mapped,
    )
    concordance["model"] = model_name
    concordance["params"] = params
    (outdir / "concordance.json").write_text(json.dumps(concordance, indent=1), encoding="utf-8")

    LOGGER.info(
        "%d/%d top features match a known mechanism (%s)",
        concordance["known_mechanism_features"],
        concordance["top_n"],
        ", ".join(concordance["recovered_genes"])
        or ("none recovered" if reference_mapped else "no reference to map against"),
    )
    LOGGER.info(
        "curated mechanism best rank %s of %d scored features, %s of the importance mass",
        concordance["known_mechanism_best_rank"],
        concordance["scored_features"],
        concordance["known_mechanism_importance_share"],
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
