#!/usr/bin/env python3
"""Stage 04 — score the genomes that carry no label.

This is the one place in the pipeline that produces a prediction rather than a
measurement, and the distinction is the whole point of the stage. Every number
in ``summary.csv`` is an out-of-fold score against a known answer. Every number
here is a model's opinion about a genome whose answer does not exist, and no
cross-validation scheme can change that.

What makes it worth doing is that the *shape* of the answer is informative
whichever way it comes out:

* probabilities clustered around 0.5 say these genomes are genuinely
  borderline, which is what a low-level ``rpoB`` variant such as I491F looks
  like at the laboratory bench — two technicians, two breakpoint calls;
* a confident split says the contradiction was curation noise rather than
  biology, and that some of those genomes are recoverable.

Both readings are testable against the curated determinant, which is why every
row carries the determinant rule's own call beside the model's.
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

from amrml.config import load_config
from amrml.evaluate import fit_final_model
from amrml.features import align_dataset, hits_to_matrix, load_labels
from amrml.matrices import FeatureMatrix
from amrml.models import known_gene_baseline
from amrml.population import truncate_lineage

LOGGER = logging.getLogger("04_model")

#: Anything inside this band is the model declining to decide. Chosen before
#: looking at a single stratum probability, so that "they came out uncertain"
#: cannot become a thing said about any distribution at all.
UNCERTAIN_LOW = 0.1
UNCERTAIN_HIGH = 0.9


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--annotate-dir", default=None)
    parser.add_argument("--features-dir", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    annotate_dir = (
        pathlib.Path(args.annotate_dir) if args.annotate_dir else config.stage_dir("02_annotate")
    )
    features_dir = (
        pathlib.Path(args.features_dir) if args.features_dir else config.stage_dir("03_features")
    )
    outdir = pathlib.Path(args.outdir) if args.outdir else config.stage_dir("04_model")
    outdir.mkdir(parents=True, exist_ok=True)

    features = FeatureMatrix.load(features_dir / "features.npz")
    stratum = FeatureMatrix.load(features_dir / "stratum_features.npz")
    if list(stratum.feature_names) != list(features.feature_names):
        raise SystemExit(
            "the stratum matrix does not carry the trained matrix's columns in "
            "the trained order; stage 03's projection is what guarantees that, "
            "so rebuild stratum_features.npz rather than reordering here"
        )

    labels = load_labels(fetch_dir / "labels.tsv", config.antibiotic)
    clusters = pd.read_csv(features_dir / "clusters.tsv", sep="\t", dtype={"genome_id": str})
    features, y, groups = align_dataset(features, labels, clusters)

    model_name = str(config.get("model.stratum.model", "gradient_boosting"))
    scheme = str(config.get("model.stratum.scheme", "phylogeny_aware"))
    estimator, best_params, inner_scheme = fit_final_model(
        features,
        y,
        groups,
        model_name=model_name,
        scheme=scheme,
        inner_folds=int(config.get("model.cv.inner_folds", 3)),
        seed=config.seed,
        grid_scale=config.get("model.grid_scale", "default"),
        select_k=int(config.get("model.select_k", 5_000)),
        class_weight=config.get("model.class_weight", "balanced"),
    )

    probability = estimator.predict_proba(stratum.matrix)[:, 1]
    table = pd.DataFrame(
        {
            "genome_id": list(stratum.genome_ids),
            "probability": np.round(probability, 4),
        }
    )

    # The determinant rule's own verdict, built from the stratum's own hits
    # rather than from the projected matrix: a curated determinant carried by a
    # stratum genome and by no training genome has no column in the trained
    # matrix, and the rule should still see it.
    hits = pd.read_csv(annotate_dir / "amr_hits.tsv", sep="\t", dtype={"genome_id": str})
    stratum_hits = (
        hits[hits["genome_id"].isin(stratum.genome_ids)] if not hits.empty else hits
    )
    amr = hits_to_matrix(stratum_hits, list(stratum.genome_ids), kind="amr_gene")
    known = list(config.get("interpret.known_genes", []))
    table["known_gene_call"] = known_gene_baseline(
        amr, list(stratum.genome_ids), known
    ).astype(int)
    table["model_call"] = (table["probability"] >= 0.5).astype(int)
    table["agrees_with_determinant"] = (
        table["model_call"] == table["known_gene_call"]
    ).astype(int)

    # How the measurements disagreed, carried over so the table stands alone.
    conflicted_path = fetch_dir / "conflicted.tsv"
    if conflicted_path.exists():
        conflicted = pd.read_csv(conflicted_path, sep="\t", dtype={"genome_id": str})
        keep = [
            c
            for c in ("n_measurements", "n_resistant", "n_susceptible", "methods")
            if c in conflicted.columns
        ]
        if keep:
            table = table.merge(
                conflicted[["genome_id", *keep]], on="genome_id", how="left"
            )

    # Whether each genome sits in a lineage the model has already seen. This is
    # the column that stops the probabilities being read as held-out
    # performance: a genome in a training cluster is being scored by a model
    # that has seen its relatives, which is the optimistic case the whole
    # project exists to measure.
    source = config.get("population.cluster_source", "mash")
    if source == "lineage" and "lineage_label" in clusters.columns:
        depth = int(config.get("population.lineage_depth", 2))
        trained_labels = set(clusters["lineage_label"].dropna().astype(str))
        lineage = pd.read_csv(
            annotate_dir / "lineage.tsv", sep="\t", dtype={"genome_id": str}
        ).set_index("genome_id")
        calls = []
        for genome_id in stratum.genome_ids:
            if genome_id in lineage.index:
                row = lineage.loc[genome_id]
                call = str(row.get("sub_lineage") or row.get("main_lineage") or "")
            else:
                call = ""
            calls.append(truncate_lineage(call, depth))
        table["lineage_label"] = calls
        table["cluster_in_training"] = [
            int(bool(call) and call in trained_labels) for call in calls
        ]
    else:
        # Mash clusters are defined by a distance cut over the labelled
        # assemblies; placing a new genome in one means sketching it against
        # that set, which this stage deliberately does not do. Left empty
        # rather than guessed.
        LOGGER.info(
            "population.cluster_source is %r, so no cluster membership is "
            "claimed for the stratum",
            source,
        )
        table["lineage_label"] = ""
        # Empty, not 0: "we did not place these genomes" and "none of them is
        # in a training cluster" are different claims and only one of them is
        # true here.
        table["cluster_in_training"] = ""

    table = table.sort_values("probability", ascending=False).reset_index(drop=True)
    table.to_csv(outdir / "stratum_predictions.tsv", sep="\t", index=False)

    uncertain = table["probability"].between(UNCERTAIN_LOW, UNCERTAIN_HIGH)
    summary = {
        "genomes": int(len(table)),
        "model": model_name,
        "scheme": scheme,
        "inner_scheme": inner_scheme,
        "best_params": best_params,
        "trained_on": int(features.shape[0]),
        "probability_median": round(float(table["probability"].median()), 4),
        "confident_susceptible": int((table["probability"] < UNCERTAIN_LOW).sum()),
        "uncertain": int(uncertain.sum()),
        "confident_resistant": int((table["probability"] > UNCERTAIN_HIGH).sum()),
        "uncertain_band": [UNCERTAIN_LOW, UNCERTAIN_HIGH],
        "determinant_carriage": round(float(table["known_gene_call"].mean()), 4),
        "agreement_with_determinant": round(
            float(table["agrees_with_determinant"].mean()), 4
        ),
        "in_a_training_cluster": (
            int((table["cluster_in_training"] == 1).sum())
            if pd.api.types.is_numeric_dtype(table["cluster_in_training"])
            else None
        ),
    }
    (outdir / "stratum_summary.json").write_text(
        json.dumps(summary, indent=1), encoding="utf-8"
    )
    LOGGER.info("stratum: %s", summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
