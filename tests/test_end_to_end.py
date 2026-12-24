"""The whole pipeline, stage by stage, on a 40-genome simulated collection.

This is the test that catches the things unit tests cannot: a stage writing a
column the next one does not read, a path that only exists on one machine, a
report template that crashes on an empty table.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys

import pandas as pd
import pytest

pytestmark = pytest.mark.slow

CONFIG = "tests/config.pytest.yaml"


@pytest.fixture(scope="module")
def pipeline_run(repo_root):
    work = repo_root / "work" / "pytest"
    results = repo_root / "results" / "pytest"
    for path in (work, results):
        shutil.rmtree(path, ignore_errors=True)

    completed = subprocess.run(
        [sys.executable, "scripts/run_pipeline.py", "--config", CONFIG],
        cwd=repo_root,
        capture_output=True,
        text=True,
    )
    if completed.returncode != 0:
        pytest.fail(
            "pipeline failed\n"
            f"--- stdout ---\n{completed.stdout[-3000:]}\n"
            f"--- stderr ---\n{completed.stderr[-5000:]}"
        )

    yield {"work": work, "results": results, "stdout": completed.stdout}

    for path in (work, results):
        shutil.rmtree(path, ignore_errors=True)


def test_every_stage_produced_its_outputs(pipeline_run):
    work = pipeline_run["work"]
    expected = [
        "01_fetch/labels.tsv",
        "01_fetch/genomes_pass.txt",
        "01_fetch/qc.tsv",
        "02_annotate/amr_hits.tsv",
        "02_annotate/gene_prevalence.tsv",
        "03_features/features.npz",
        "03_features/amr_matrix.npz",
        "03_features/clusters.tsv",
        "03_features/cluster_summary.tsv",
        "04_model/summary.csv",
        "04_model/optimism.csv",
        "04_model/predictions.tsv",
        "04_model/leakage.tsv",
        "04_model/baselines.tsv",
        "05_interpret/top_features.tsv",
        "05_interpret/concordance.json",
    ]
    missing = [name for name in expected if not (work / name).exists()]
    assert not missing, f"missing stage outputs: {missing}"


def test_report_directory_is_versioned_and_complete(pipeline_run):
    results = pipeline_run["results"]
    runs = [p for p in results.iterdir() if p.is_dir() and p.name != "latest"]
    assert len(runs) == 1, "exactly one timestamped run directory"
    run = runs[0]
    assert run.name.endswith("_ciprofloxacin")

    assert (run / "report.md").exists()
    assert (run / "metrics.json").exists()
    for figure in ("roc.png", "pr.png", "optimism.png", "clusters.png"):
        assert (run / "figures" / figure).stat().st_size > 1000, f"{figure} looks empty"

    latest = results / "latest"
    assert latest.is_symlink() or latest.exists()
    assert (latest / "report.md").exists(), "results/latest must resolve to the run"

    report = (run / "report.md").read_text(encoding="utf-8")
    for heading in ("# AMR prediction report", "## Dataset", "## Model performance", "## Interpretation"):
        assert heading in report
    assert "figures/roc.png" in report

    metrics = json.loads((run / "metrics.json").read_text(encoding="utf-8"))
    assert metrics["antibiotic"] == "ciprofloxacin"
    assert metrics["dataset"]["genomes"] > 0
    environment = metrics["environment"]
    assert environment["version_sklearn"]

    # The engine is part of the result: `Snakefile` sets `PY = sys.executable`,
    # so whatever ran the workflow ran every stage script. This fixture drives
    # the pipeline through `scripts/run_pipeline.py`, two subprocess hops from
    # the report, which is exactly the propagation worth testing.
    assert environment["runner"] == "scripts/run_pipeline.py", (
        f"the report credits {environment['runner']!r}; the entry point must "
        "identify itself so a result can be traced to how it was produced"
    )
    assert environment["version_snakemake"]


def test_predictions_cover_every_genome_once_per_configuration(pipeline_run):
    predictions = pd.read_csv(
        pipeline_run["work"] / "04_model" / "predictions.tsv",
        sep="\t",
        dtype={"genome_id": str},
    )
    dataset = json.loads(
        (pipeline_run["work"] / "04_model" / "dataset.json").read_text(encoding="utf-8")
    )
    counts = predictions.groupby(["model", "scheme"])["genome_id"].nunique()
    assert (counts == dataset["genomes"]).all(), (
        "each model/scheme pair must produce one out-of-fold prediction per genome"
    )
    assert predictions["y_score"].between(0, 1).all()


def test_grouped_folds_leaked_nothing(pipeline_run):
    leakage = pd.read_csv(pipeline_run["work"] / "04_model" / "leakage.tsv", sep="\t")
    grouped = leakage[leakage["scheme"] == "phylogeny_aware"]
    assert not grouped.empty
    assert (grouped["shared_clusters"] == 0).all()


def test_rerun_is_idempotent(pipeline_run, repo_root):
    """Running the pipeline again must not corrupt the first run's outputs."""
    completed = subprocess.run(
        [sys.executable, "scripts/run_pipeline.py", "--config", CONFIG],
        cwd=repo_root,
        capture_output=True,
        text=True,
    )
    assert completed.returncode == 0, completed.stderr[-3000:]
    runs = [p for p in pipeline_run["results"].iterdir() if p.is_dir() and p.name != "latest"]
    assert len(runs) == 2, "a second run gets its own directory, overwriting nothing"
