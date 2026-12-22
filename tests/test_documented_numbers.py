"""The numbers in the docs must match the committed reports.

Every figure in `README.md`, `BENCHMARK.md`, `docs/pilot.md` and
`docs/ecoli.md` is a copy of something in `docs/example-report/`,
`docs/pilot-report/`, `docs/levo-report/` or `docs/ecoli-report/`. Copies go
stale: a re-run changes an AUROC by a hundredth and the prose keeps the old one,
which is the kind of error that survives review because every number still looks
plausible. This test re-derives each claim from the artefact and fails when the
two disagree.

Tables are checked cell by cell. Prose is checked only where it quotes a
specific figure that a reader would act on — the README's headline paragraph is
the most-read thing in the repository and the most expensive place for a stale
number — and there the check is written out one claim at a time rather than
parsed, so that it is obvious what is being asserted.
"""

from __future__ import annotations

import json
import pathlib
import re
import subprocess
import sys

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
    # README.md — the simulated table on the front page
    for label, model in (("Gradient boosting", "gradient_boosting"),
                         ("Logistic regression", "logistic_regression")):
        random = sim.loc[f"{model}|random"]
        grouped = sim.loc[f"{model}|phylogeny_aware"]
        cases += [
            ("README.md", label, 1, random["auroc_mean"]),
            ("README.md", label, 2, grouped["auroc_mean"]),
            # Optimism is random minus grouped, and positive when random is
            # higher — the same sign the pipeline writes into optimism.csv.
            ("README.md", label, 3, random["auroc_mean"] - grouped["auroc_mean"]),
        ]
    cases += [
        ("README.md", "`known_genes` baseline", 1, sim_base.loc[("known_genes", "random"), "auroc"]),
        ("README.md", "`known_genes` baseline", 2,
         sim_base.loc[("known_genes", "phylogeny_aware"), "auroc"]),
    ]

    # BENCHMARK.md and docs/ecoli.md — the second species. The row labels carry
    # the species because BENCHMARK.md already has "Gradient boosting" rows for
    # K. pneumoniae and for the simulation, and _cells returns the first match.
    coli = _summary("ecoli-report")
    for label, model in (("Gradient boosting, E. coli", "gradient_boosting"),
                         ("Logistic regression, E. coli", "logistic_regression")):
        random = coli.loc[f"{model}|random"]
        grouped = coli.loc[f"{model}|phylogeny_aware"]
        cases += [
            ("BENCHMARK.md", label, 1, random["auroc_mean"]),
            ("BENCHMARK.md", label, 2, grouped["auroc_mean"]),
            ("BENCHMARK.md", label, 3, random["auroc_mean"] - grouped["auroc_mean"]),
        ]
    for label, model in (("Gradient boosting", "gradient_boosting"),
                         ("Logistic regression", "logistic_regression")):
        random = coli.loc[f"{model}|random"]
        grouped = coli.loc[f"{model}|phylogeny_aware"]
        cases += [
            ("docs/ecoli.md", label, 1, random["auroc_mean"]),
            ("docs/ecoli.md", label, 2, grouped["auroc_mean"]),
            ("docs/ecoli.md", label, 3, random["auroc_mean"] - grouped["auroc_mean"]),
        ]
    return cases


def _population(species: str) -> dict:
    payload = json.loads(
        (ROOT / "docs" / "ecoli-figures" / "mash_distances.summary.json").read_text(
            encoding="utf-8"
        )
    )
    return payload[species]


def test_the_lineage_only_baselines_are_quoted_from_the_runs() -> None:
    """The two species' lineage-only scores, which carry the sharpened claim.

    These two numbers being equal to three decimals is the whole reason the
    E. coli section reads the way it does: the leak path is as wide in both
    collections, so the vanishing optimism gap cannot be explained by one
    collection being cleaner. If a re-run moves either of them, the prose has to
    change too.
    """
    coli = json.loads(
        (ROOT / "docs" / "ecoli-figures" / "lineage_only.ciprofloxacin.json").read_text(
            encoding="utf-8"
        )
    )
    pilot = json.loads(
        (ROOT / "docs" / "pilot-figures" / "lineage_only.ciprofloxacin.json").read_text(
            encoding="utf-8"
        )
    )
    for document in ("BENCHMARK.md", "docs/ecoli.md"):
        # "…, random folds" rather than "…, random": BENCHMARK.md's
        # levofloxacin table already has the shorter label, and _cells takes the
        # first match, so the two species' row would read the two drugs' row.
        cells = _cells(document, "Lineage identity alone, random folds")
        assert abs(_number(cells[1]) - pilot["auroc"]["random"]) <= TOLERANCE, (
            f"{document}: K. pneumoniae lineage-only score is stale"
        )
        assert abs(_number(cells[2]) - coli["auroc"]["random"]) <= TOLERANCE, (
            f"{document}: E. coli lineage-only score is stale"
        )


def test_the_population_structure_claims_match_the_measurement() -> None:
    """E. coli being twice as diverse at the median is load-bearing prose.

    It is the stated reason for leaving `population.cluster_threshold` at 0.005
    rather than retuning it for the species, so it is checked against the
    measured distribution rather than trusted.
    """
    coli, pilot = _population("escherichia_coli"), _population("klebsiella_pneumoniae")
    cells = _cells("docs/ecoli.md", "Median pairwise Mash distance")
    assert abs(_number(cells[1]) - pilot["mash_distance"]["median"]) <= TOLERANCE
    assert abs(_number(cells[2]) - coli["mash_distance"]["median"]) <= TOLERANCE

    text = (ROOT / "docs" / "ecoli.md").read_text(encoding="utf-8")
    assert f"{coli['clusters']}" in text and f"{coli['singleton_clusters']}" in text, (
        "docs/ecoli.md does not state the cluster and singleton counts it argues from"
    )


def test_the_ecoli_dataset_line_counts_the_features_the_models_saw() -> None:
    summary = pd.read_csv(ROOT / "docs" / "ecoli-report" / "feature_summary.tsv", sep="\t")
    combined = int(summary.loc[summary["kind"] == "combined", "features"].iloc[0])
    text = (ROOT / "docs" / "ecoli.md").read_text(encoding="utf-8")
    assert f"{combined} features" in text, (
        f"docs/ecoli.md does not state the {combined}-feature matrix the models were given"
    )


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


def _rounded(value: float, places: int = 3) -> str:
    return f"{value:.{places}f}"


def test_the_readme_headline_quotes_the_real_runs_correctly() -> None:
    """The first thing anyone reads, bound to the artefacts behind it.

    Checked as prose rather than as a table because that is how it is written;
    each claim is spelled out so a failure says which one drifted.
    """
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    lineage = json.loads(
        (ROOT / "docs" / "pilot-figures" / "lineage_only.ciprofloxacin.json").read_text()
    )
    cipro, levo = _summary("pilot-report"), _summary("levo-report")

    claims = {
        "lineage-only, random folds": _rounded(lineage["auroc"]["random"]),
        "lineage-only, grouped folds": _rounded(lineage["auroc"]["phylogeny_aware"]),
        "ciprofloxacin model, random folds": _rounded(
            cipro.loc["logistic_regression|random", "auroc_mean"]
        ),
        "ciprofloxacin model, grouped folds": _rounded(
            cipro.loc["logistic_regression|phylogeny_aware", "auroc_mean"]
        ),
        "levofloxacin model, grouped folds": _rounded(
            levo.loc["logistic_regression|phylogeny_aware", "auroc_mean"]
        ),
    }

    headline = readme.split("## Quickstart")[0]
    missing = {name: value for name, value in claims.items() if value not in headline}
    assert not missing, f"the README headline no longer quotes: {missing}"


def test_the_readme_describes_the_collection_the_example_report_came_from() -> None:
    dataset = json.loads((ROOT / "docs" / "example-report" / "metrics.json").read_text())["dataset"]
    folds = sorted(pd.read_csv(ROOT / "docs" / "example-report" / "summary.csv")["folds"].unique())
    readme = (ROOT / "README.md").read_text(encoding="utf-8")

    assert f"{dataset['genomes']} simulated genomes" in readme
    assert f"{dataset['genomes']} genomes in {dataset['clusters']} lineages" in readme
    assert len(folds) == 1, f"the example report mixes fold counts: {folds}"
    assert f"mean over {folds[0]} outer folds" in readme


@pytest.mark.slow
def test_the_stated_test_count_is_the_real_one() -> None:
    """`129 tests` in three places goes stale the moment anyone adds one.

    Collected in a subprocess so this does not depend on how the current run was
    filtered; --collect-only runs nothing, so there is no recursion.
    """
    collected = subprocess.run(
        [sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    match = re.search(r"(\d+) tests? collected", collected.stdout)
    assert match, f"could not read a test count from:\n{collected.stdout[-2000:]}"
    total = int(match.group(1))

    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    stated = set(re.findall(r"(\d+) tests", readme))
    assert stated == {str(total)}, (
        f"README states {sorted(stated)} tests; the suite collects {total}"
    )
