"""The numbers in the docs must match the committed reports.

Every figure in `BENCHMARK.md` and `docs/pilot.md` is a copy of something in
`docs/example-report/`, `docs/pilot-report/` or `docs/levo-report/`. Copies go
stale: a re-run changes an AUROC by a hundredth and the prose keeps the old one,
which is the kind of error that survives review because every number still looks
plausible. This test re-derives each claim from the artefact and fails when the
two disagree.

It deliberately checks the *tables*, not the prose — a table row is
machine-readable, and the prose rounds and summarises on purpose.
"""

from __future__ import annotations

import pathlib
import re

import pandas as pd
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
TOLERANCE = 0.0006


def _summary(report: str) -> pd.DataFrame:
    frame = pd.read_csv(ROOT / "docs" / report / "summary.csv")
    frame["key"] = frame["model"] + "|" + frame["scheme"]
    return frame.set_index("key")


def _baselines(report: str) -> pd.DataFrame:
    frame = pd.read_csv(ROOT / "docs" / report / "baselines.tsv", sep="\t")
    return frame.groupby(["model", "scheme"]).mean(numeric_only=True)


def _cells(document: str, row_label: str) -> list[str]:
    """Return the cells of the markdown table row whose leading cells are *row_label*.

    *row_label* may name several leading cells, separated by " | ", for a table
    keyed on more than its first column.
    """
    wanted = [part.strip().strip("*`") for part in row_label.split(" | ")]
    text = (ROOT / document).read_text(encoding="utf-8")
    matches = []
    for line in text.splitlines():
        if not line.lstrip().startswith("|"):
            continue
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if [cell.strip("*`") for cell in cells[: len(wanted)]] == wanted:
            matches.append(cells)
    if not matches:
        raise AssertionError(f"no table row labelled {row_label!r} in {document}")
    return matches[0]


def _number(cell: str) -> float:
    match = re.search(r"-?\d+\.\d+", cell.replace("−", "-"))
    assert match, f"no number in cell {cell!r}"
    return float(match.group())


# (document, row label, cell index, expected value)
def _expected() -> list[tuple[str, str, int, float]]:
    cipro, levo, sim = _summary("pilot-report"), _summary("levo-report"), _summary("example-report")
    sim_base = _baselines("example-report")
    cases: list[tuple[str, str, int, float]] = []

    # BENCHMARK.md — the real-data headline table
    for label, model in (("Gradient boosting", "gradient_boosting"),
                         ("Logistic regression", "logistic_regression")):
        random = cipro.loc[f"{model}|random"]
        grouped = cipro.loc[f"{model}|phylogeny_aware"]
        cases += [
            ("BENCHMARK.md", label, 1, random["auroc_mean"]),
            ("BENCHMARK.md", label, 2, grouped["auroc_mean"]),
            ("BENCHMARK.md", label, 3, random["auroc_mean"] - grouped["auroc_mean"]),
        ]

    # BENCHMARK.md — the cross-drug table, ciprofloxacin then levofloxacin
    for label, column in (("Logistic regression, random", "random"),
                          ("Logistic regression, **phylogeny-aware**", "phylogeny_aware"),
                          ("Gradient boosting, phylogeny-aware", "phylogeny_aware")):
        model = "gradient_boosting" if label.startswith("Gradient") else "logistic_regression"
        cases += [
            ("BENCHMARK.md", label.strip("*"), 1, cipro.loc[f"{model}|{column}", "auroc_mean"]),
            ("BENCHMARK.md", label.strip("*"), 2, levo.loc[f"{model}|{column}", "auroc_mean"]),
        ]

    # BENCHMARK.md — the simulated results, which the whole second half rests on
    for label, model in (("Gradient boosting", "gradient_boosting"),
                         ("Logistic regression", "logistic_regression")):
        for scheme in ("random", "phylogeny_aware"):
            row = sim.loc[f"{model}|{scheme}"]
            cases += [
                ("BENCHMARK.md", f"{label} | {scheme.replace('_', '-')}", 2, row["auroc_mean"]),
            ]

    # BENCHMARK.md — the baselines the models are judged against
    for label, scheme in (("`known_genes` | phylogeny-aware", "phylogeny_aware"),
                          ("`known_genes` | random", "random")):
        cases.append(
            ("BENCHMARK.md", label, 2, sim_base.loc[("known_genes", scheme), "auroc"])
        )

    # docs/pilot.md — the model table and the cross-drug table
    for label, model in (("Gradient boosting", "gradient_boosting"),
                         ("Logistic regression", "logistic_regression")):
        cases += [
            ("docs/pilot.md", label, 1, cipro.loc[f"{model}|random", "auroc_mean"]),
            ("docs/pilot.md", label, 2, cipro.loc[f"{model}|phylogeny_aware", "auroc_mean"]),
        ]
    for label, model, scheme in (
        ("Logistic regression, random", "logistic_regression", "random"),
        ("Logistic regression, grouped", "logistic_regression", "phylogeny_aware"),
        ("Gradient boosting, grouped", "gradient_boosting", "phylogeny_aware"),
    ):
        cases += [
            ("docs/pilot.md", label, 1, cipro.loc[f"{model}|{scheme}", "auroc_mean"]),
            ("docs/pilot.md", label, 2, levo.loc[f"{model}|{scheme}", "auroc_mean"]),
        ]
    return cases


@pytest.mark.parametrize("document,label,index,expected", _expected())
def test_documented_number_matches_the_report(
    document: str, label: str, index: int, expected: float
) -> None:
    cells = _cells(document, label)
    assert index < len(cells), f"{document}: row {label!r} has no cell {index}"
    assert abs(_number(cells[index]) - expected) <= TOLERANCE, (
        f"{document} row {label!r} cell {index}: "
        f"document says {cells[index]}, the report says {expected:.4f}"
    )


def test_the_dataset_line_counts_the_features_the_models_saw() -> None:
    summary = pd.read_csv(ROOT / "docs" / "pilot-report" / "feature_summary.tsv", sep="\t")
    combined = int(summary.loc[summary["kind"] == "combined", "features"].iloc[0])

    for document in ("BENCHMARK.md", "docs/pilot.md"):
        text = (ROOT / document).read_text(encoding="utf-8")
        assert f"{combined} features" in text, (
            f"{document} does not state the {combined}-feature matrix the models were given"
        )
