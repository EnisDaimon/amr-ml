#!/usr/bin/env python3
"""Stage 06 — figures and the versioned report.

Every run writes a fresh ``results/<utc-timestamp>_<antibiotic>/`` directory and
repoints ``results/latest`` at it, so a result can always be traced to the
commit and configuration that produced it instead of being quietly overwritten.
"""

from __future__ import annotations

import argparse
import json
import logging
import pathlib
import shutil
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.config import load_config
from amrml.report import (
    make_results_dir,
    plot_cluster_sizes,
    plot_optimism,
    plot_pr,
    plot_roc,
    write_report,
)

LOGGER = logging.getLogger("06_report")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--features-dir", default=None)
    parser.add_argument("--model-dir", default=None)
    parser.add_argument("--interpret-dir", default=None)
    parser.add_argument("--outdir", default=None, help="results root (default: results/)")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    features_dir = (
        pathlib.Path(args.features_dir) if args.features_dir else config.stage_dir("03_features")
    )
    model_dir = pathlib.Path(args.model_dir) if args.model_dir else config.stage_dir("04_model")
    interpret_dir = (
        pathlib.Path(args.interpret_dir)
        if args.interpret_dir
        else config.stage_dir("05_interpret")
    )
    results_root = pathlib.Path(args.outdir) if args.outdir else config.results_dir
    outdir = make_results_dir(results_root, config.antibiotic)
    LOGGER.info("writing results to %s", outdir)

    summary = pd.read_csv(model_dir / "summary.csv")
    gap = pd.read_csv(model_dir / "optimism.csv")
    predictions = pd.read_csv(model_dir / "predictions.tsv", sep="\t", dtype={"genome_id": str})
    leakage = pd.read_csv(model_dir / "leakage.tsv", sep="\t")
    baselines = pd.read_csv(model_dir / "baselines.tsv", sep="\t")
    dataset = json.loads((model_dir / "dataset.json").read_text(encoding="utf-8"))
    clusters = pd.read_csv(features_dir / "clusters.tsv", sep="\t", dtype={"genome_id": str})
    cluster_sum = pd.read_csv(features_dir / "cluster_summary.tsv", sep="\t")
    importance = pd.read_csv(interpret_dir / "top_features.tsv", sep="\t")
    concordance = json.loads((interpret_dir / "concordance.json").read_text(encoding="utf-8"))

    qc_path = fetch_dir / "qc_failures.tsv"
    qc_summary = pd.read_csv(qc_path, sep="\t") if qc_path.exists() else None

    # The prediction stratum, when the run produced one. Both files or neither:
    # the table without its summary would be a column of probabilities with
    # nothing saying what they are.
    stratum_path = model_dir / "stratum_predictions.tsv"
    stratum_summary_path = model_dir / "stratum_summary.json"
    stratum = stratum_summary = None
    if stratum_path.exists() and stratum_summary_path.exists():
        stratum = pd.read_csv(stratum_path, sep="\t", dtype={"genome_id": str})
        stratum_summary = json.loads(stratum_summary_path.read_text(encoding="utf-8"))
        LOGGER.info("including the prediction stratum: %d genomes", len(stratum))

    figures = {
        "roc": plot_roc(predictions, outdir / "figures" / "roc.png").relative_to(outdir).as_posix(),
        "pr": plot_pr(predictions, outdir / "figures" / "pr.png").relative_to(outdir).as_posix(),
        "optimism": plot_optimism(gap, outdir / "figures" / "optimism.png")
        .relative_to(outdir)
        .as_posix(),
        "cluster_sizes": plot_cluster_sizes(clusters, outdir / "figures" / "clusters.png")
        .relative_to(outdir)
        .as_posix(),
    }

    write_report(
        outdir=outdir,
        config=config.data,
        dataset=dataset,
        summary=summary,
        gap=gap,
        baselines=baselines,
        leakage=leakage,
        cluster_summary=cluster_sum,
        importance=importance,
        concordance=concordance,
        qc_summary=qc_summary,
        figures=figures,
        stratum=stratum,
        stratum_summary=stratum_summary,
    )

    # Keep the inputs beside the report so it stands on its own.
    for source in (
        model_dir / "summary.csv",
        model_dir / "optimism.csv",
        model_dir / "fold_metrics.tsv",
        model_dir / "baselines.tsv",
        interpret_dir / "top_features.tsv",
        features_dir / "cluster_summary.tsv",
        features_dir / "feature_summary.tsv",
        model_dir / "stratum_predictions.tsv",
        model_dir / "stratum_summary.json",
    ):
        if source.exists():
            shutil.copy2(source, outdir / source.name)

    print(f"report written to {outdir / 'report.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
