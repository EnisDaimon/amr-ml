"""The numbers in the docs must match the committed reports.

Every figure in `README.md`, `BENCHMARK.md`, `docs/pilot.md`,
`docs/ecoli.md` and `docs/pseudomonas.md` is a copy of something in
`docs/example-report/`, `docs/pilot-report/`, `docs/levo-report/`,
`docs/ecoli-report/` or `docs/pseudomonas-report/`. Copies go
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
    """The measured Mash distribution for one species.

    Each run's summary carries every species measured up to that point, so the
    newest file is the complete one; older copies are kept because the earlier
    write-ups cite them. Searching newest-first means a species added later is
    found without the earlier files needing to be rewritten.
    """
    for figures in ("aureus-figures", "pseudomonas-figures", "ecoli-figures"):
        path = ROOT / "docs" / figures / "mash_distances.summary.json"
        if not path.exists():
            continue
        payload = json.loads(path.read_text(encoding="utf-8"))
        if species in payload:
            return payload[species]
    raise AssertionError(f"no measured population summary for {species!r}")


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


def _carriage() -> dict:
    return json.loads(
        (ROOT / "docs" / "pseudomonas-figures" / "marker_carriage.meropenem.json").read_text(
            encoding="utf-8"
        )
    )


def test_the_pseudomonas_headline_matches_the_report() -> None:
    """The third species' optimism figures, in both places they are quoted.

    These are the numbers that falsified the prediction recorded in
    `config.pseudomonas.yaml`, so the write-up is built around their exact
    values rather than their direction.
    """
    meropenem = _summary("pseudomonas-report")
    for label, model in (
        ("Gradient boosting", "gradient_boosting"),
        ("Logistic regression", "logistic_regression"),
    ):
        random = float(meropenem.loc[f"{model}|random", "auroc_mean"])
        grouped = float(meropenem.loc[f"{model}|phylogeny_aware", "auroc_mean"])
        # BENCHMARK.md carries a headline table per run and _cells takes the
        # first match, so the third species' rows name their drug; in
        # docs/pseudomonas.md there is only one such table.
        for document, row in (
            ("BENCHMARK.md", f"{label}, meropenem"),
            ("docs/pseudomonas.md", label),
        ):
            cells = _cells(document, row)
            assert abs(_number(cells[1]) - random) <= TOLERANCE, f"{document}: {row} random"
            assert abs(_number(cells[2]) - grouped) <= TOLERANCE, f"{document}: {row} grouped"
            assert abs(_number(cells[3]) - (random - grouped)) <= TOLERANCE, (
                f"{document}: {row} optimism does not equal the difference of its own two cells"
            )


def test_the_three_species_comparison_quotes_all_three_lineage_baselines() -> None:
    """The cross-species table is the project's summary claim in one row.

    P. aeruginosa's lineage-only score being the *lowest* of the three is what
    the 'healthiest grouping' paragraph rests on, so the third column is checked
    alongside the two the earlier test already covers.
    """
    scores = {}
    for key, figures, name in (
        ("pilot", "pilot-figures", "lineage_only.ciprofloxacin.json"),
        ("coli", "ecoli-figures", "lineage_only.ciprofloxacin.json"),
        ("pseudomonas", "pseudomonas-figures", "lineage_only.meropenem.json"),
    ):
        scores[key] = json.loads(
            (ROOT / "docs" / figures / name).read_text(encoding="utf-8")
        )

    cells = _cells("docs/pseudomonas.md", "Lineage identity alone, random folds")
    for index, key in ((1, "pilot"), (2, "coli"), (3, "pseudomonas")):
        assert abs(_number(cells[index]) - scores[key]["auroc"]["random"]) <= TOLERANCE, (
            f"docs/pseudomonas.md: column {index} of the lineage-only row is stale"
        )

    grouped = _cells("docs/pseudomonas.md", "Lineage identity alone, grouped folds")
    for index, key in ((1, "pilot"), (2, "coli"), (3, "pseudomonas")):
        assert abs(_number(grouped[index]) - scores[key]["auroc"]["phylogeny_aware"]) <= TOLERANCE

    cramers = _cells("docs/pseudomonas.md", "Cramér's V, lineage vs phenotype")
    for index, key in ((1, "pilot"), (2, "coli"), (3, "pseudomonas")):
        assert abs(_number(cramers[index]) - scores[key]["association"]["cramers_v"]) <= 0.0006


def test_the_pseudomonas_population_claims_match_the_measurement() -> None:
    """`cluster_threshold` stayed at 0.005 for a species tighter than both others.

    The argument for not retuning it is the measured spread, so the quoted
    quartiles and the threshold fraction are checked rather than trusted.
    """
    pseudo = _population("pseudomonas_aeruginosa")
    cells = _cells("docs/pseudomonas.md", "Median pairwise Mash distance")
    assert abs(_number(cells[3]) - pseudo["mash_distance"]["median"]) <= TOLERANCE

    below = _cells("docs/pseudomonas.md", "Pairs below the 0.005 threshold")
    assert abs(_number(below[3]) / 100 - pseudo["mash_distance"]["fraction_below_threshold"]) <= 1e-4

    text = (ROOT / "docs" / "pseudomonas.md").read_text(encoding="utf-8")
    for field in ("clusters", "singleton_clusters", "largest_cluster"):
        assert str(pseudo[field]) in text, (
            f"docs/pseudomonas.md does not state the measured {field}"
        )


def test_the_coresistance_ablation_is_quoted_from_the_run() -> None:
    """The ablation is the only evidence for the project's sharpest claim.

    'Phylogeny-aware CV is necessary but not sufficient' rests entirely on the
    `only_fluoroquinolone` arm scoring 0.9159 under grouped folds. If a re-run
    moves it, every conclusion drawn from it has to move too.
    """
    payload = json.loads(
        (ROOT / "docs" / "pseudomonas-figures" / "ablation_fluoroquinolone.json").read_text(
            encoding="utf-8"
        )
    )
    auroc = payload["auroc"]
    rows = (
        ("Full matrix", "full"),
        ("Minus fluoroquinolone", "minus_fluoroquinolone"),
        ("Only fluoroquinolone", "only_fluoroquinolone"),
    )
    for document in ("BENCHMARK.md", "docs/pseudomonas.md"):
        for label, arm in rows:
            cells = _cells(document, label)
            assert abs(_number(cells[2]) - auroc[f"{arm}|random"]) <= TOLERANCE, (
                f"{document}: {label} random arm is stale"
            )
            assert abs(_number(cells[3]) - auroc[f"{arm}|phylogeny_aware"]) <= TOLERANCE, (
                f"{document}: {label} grouped arm is stale"
            )

    # The count of ablated features is quoted as prose in both documents.
    ablated = len(payload["ablated_features"])
    for document in ("BENCHMARK.md", "docs/pseudomonas.md"):
        text = (ROOT / document).read_text(encoding="utf-8")
        assert f"{ablated} fluoroquinolone features" in text, (
            f"{document} does not state how many features the ablation removed"
        )


def test_the_marker_table_matches_the_measured_carriage() -> None:
    """A gene list quoted without its carriage rate is how the E. coli run broke.

    That baseline was reported with `acrF` present in 96% of genomes. Measuring
    carriage before quoting is now part of reporting a run, so the measurement
    is committed and the table is bound to it.
    """
    carriage = _carriage()
    rows = (
        ("`gyrA` T83I", "gyrA_T83I"),
        ("Any acquired carbapenemase", "any_known_carbapenemase"),
    )
    for document in ("BENCHMARK.md", "docs/pseudomonas.md"):
        for label, key in rows:
            cells = _cells(document, label)
            measured = carriage[key]
            assert str(measured["carriers"]) in cells[1], (
                f"{document}: {label} carrier count is stale"
            )
            assert abs(_number(cells[2]) - measured["ppv"]) <= 0.005, (
                f"{document}: {label} PPV is stale"
            )
            assert (
                abs(_number(cells[3]) - measured["resistance_rate_in_non_carriers"]) <= 0.005
            ), f"{document}: {label} non-carrier resistance rate is stale"

    # The horizontal-spread argument is the reason grouped folds miss this
    # marker, so the cluster counts behind it are checked as prose.
    gyra = carriage["gyrA_T83I"]
    text = (ROOT / "docs" / "pseudomonas.md").read_text(encoding="utf-8")
    assert f"{gyra['clusters_with_carriers']} of the {gyra['clusters_total']} clusters" in text, (
        "docs/pseudomonas.md does not state how far the marker spreads across lineages"
    )


def test_the_pseudomonas_dataset_line_counts_the_features_the_models_saw() -> None:
    summary = pd.read_csv(ROOT / "docs" / "pseudomonas-report" / "feature_summary.tsv", sep="\t")
    combined = int(summary.loc[summary["kind"] == "combined", "features"].iloc[0])
    text = (ROOT / "docs" / "pseudomonas.md").read_text(encoding="utf-8")
    assert f"{combined} (708 gene calls" in text, (
        f"docs/pseudomonas.md does not state the {combined}-feature matrix the models were given"
    )


def test_the_prediction_the_third_run_falsified_is_still_in_the_config() -> None:
    """The failed prediction is evidence and must not be quietly edited out.

    `config.pseudomonas.yaml` recorded, before the run, that optimism would
    exceed the pilot's 0.074 and grouped AUROC would land near 0.65-0.75. Both
    were wrong. Keeping the text is what makes the write-up's account of the
    error checkable rather than a claim about what was once believed.
    """
    config = (ROOT / "config.pseudomonas.yaml").read_text(encoding="utf-8")
    assert "0.074" in config, "the pre-registered optimism prediction is gone from the config"
    assert "0.65" in config and "0.75" in config, (
        "the pre-registered AUROC range is gone from the config"
    )


def _aureus_carriage() -> dict:
    return json.loads(
        (ROOT / "docs" / "aureus-figures" / "marker_carriage.oxacillin.json").read_text(
            encoding="utf-8"
        )
    )


def _aureus_ablation() -> dict:
    return json.loads(
        (ROOT / "docs" / "aureus-figures" / "ablation_fluoroquinolone.json").read_text(
            encoding="utf-8"
        )
    )


def test_the_aureus_headline_matches_the_report() -> None:
    """The fourth species' figures, in both places they are quoted.

    The optimism gap is the one this run is cited for — it is the project's
    largest, on the project's soundest model — so the exact values matter and
    not their direction.
    """
    oxacillin = _summary("aureus-report")
    for label, model in (
        ("Logistic regression, oxacillin", "logistic_regression"),
        ("Gradient boosting, oxacillin", "gradient_boosting"),
    ):
        measured_random = oxacillin.loc[f"{model}|random", "auroc_mean"]
        measured_grouped = oxacillin.loc[f"{model}|phylogeny_aware", "auroc_mean"]
        for document in ("docs/aureus.md", "BENCHMARK.md"):
            cells = _cells(document, label)
            assert _number(cells[1]) == round(measured_random, 4), document
            assert _number(cells[2]) == round(measured_grouped, 4), document
            assert _number(cells[3]) == round(measured_random - measured_grouped, 4), document


def test_the_four_species_comparison_quotes_all_four_lineage_baselines() -> None:
    """The lineage-only table in docs/aureus.md, against each run's own file."""
    sources = {
        "K. pneumoniae": ("pilot-figures", "lineage_only.ciprofloxacin.json"),
        "E. coli": ("ecoli-figures", "lineage_only.ciprofloxacin.json"),
        "P. aeruginosa": ("pseudomonas-figures", "lineage_only.meropenem.json"),
        "S. aureus": ("aureus-figures", "lineage_only.oxacillin.json"),
    }
    measured = {}
    for species, (figures, name) in sources.items():
        payload = json.loads((ROOT / "docs" / figures / name).read_text(encoding="utf-8"))
        measured[species] = payload

    random_cells = _cells("docs/aureus.md", "Lineage-only, random folds")
    cramer_cells = _cells("docs/aureus.md", "Cramér's V, lineage vs phenotype")
    for index, species in enumerate(sources, start=1):
        assert _number(random_cells[index]) == round(
            measured[species]["auroc"]["random"], 4
        ), f"{species} random-fold lineage-only baseline"
        assert _number(cramer_cells[index]) == round(
            measured[species]["association"]["cramers_v"], 3
        ), f"{species} Cramér's V"


def test_the_aureus_population_claims_match_the_measurement() -> None:
    """The clonality argument rests on the tail, not the median, so check both.

    The write-up's point is that S. aureus's *median* distance is unremarkable
    while the share of near-identical pairs is five times P. aeruginosa's. Both
    halves are quoted and both are checked, because the argument collapses if
    either is wrong.
    """
    aureus = _population("staphylococcus_aureus")
    pseudomonas = _population("pseudomonas_aeruginosa")
    assert aureus["clusters"] == 48
    assert aureus["largest_cluster"] == 112
    assert aureus["singleton_clusters"] == 14
    assert aureus["cluster_threshold"] == 0.005, "the threshold was not to be retuned"

    text = (ROOT / "docs" / "aureus.md").read_text(encoding="utf-8")
    assert f"{aureus['mash_distance']['median']:.4f}" in text
    assert f"{aureus['mash_distance']['p1']:.4f}" in text
    share = aureus["mash_distance"]["fraction_below_threshold"]
    assert f"{share * 100:.2f}%" in text
    # The comparison that carries the argument.
    assert share > 4 * pseudomonas["mash_distance"]["fraction_below_threshold"]
    assert aureus["mash_distance"]["median"] > pseudomonas["mash_distance"]["median"]


def test_the_aureus_ablation_is_quoted_from_the_run() -> None:
    """Run four's ablation, and the comparison with run three that it exists for."""
    ablation = _aureus_ablation()
    assert ablation["ablated_class"] == "fluoroquinolone"
    arms = {
        "full": 242,
        "minus fluoroquinolone": 217,
        "only fluoroquinolone": len(ablation["ablated_features"]),
    }
    for label, n_features in arms.items():
        cells = _cells("docs/aureus.md", label)
        assert int(cells[1]) == n_features, f"{label} feature count"
        key = label.replace(" ", "_") if label != "full" else "full"
        assert _number(cells[2]) == round(ablation["auroc"][f"{key}|random"], 4), label
        assert _number(cells[3]) == round(
            ablation["auroc"][f"{key}|phylogeny_aware"], 4
        ), label

    for document in ("docs/aureus.md", "BENCHMARK.md"):
        cells = _cells(document, "Off-target class alone, grouped")
        assert _number(cells[2]) == round(ablation["grouped_from_off_target_alone"], 4), document


def test_the_ablation_removed_both_kinds_of_fluoroquinolone_feature() -> None:
    """The artefact-level guard the configuration cannot provide.

    The first pass of this run ablated 7 features instead of 25: the `qrdr`
    burden group had been rewritten to name grlA and grlB, symbols
    AMRFinderPlus does not emit for S. aureus, so it collapsed to gyrA and was
    dropped from the matrix as a duplicate — leaving every burden column and
    both other genes' substitutions in the "ablated" model.

    No test over `config.aureus.yaml` can catch that, because `parC` is a
    well-formed gene name and only the species says it is the wrong one. This
    test reads what the ablation actually removed, which is the only place the
    mistake was visible, and it fails on that first pass.
    """
    removed = _aureus_ablation()["ablated_features"]
    kinds = {name.split(":", 1)[0] for name in removed}
    assert kinds == {"amr_gene", "mut_burden"}, (
        f"the ablation removed only {sorted(kinds)} features; a drug class is "
        "represented both as acquired genes and as substitution counts, and "
        "removing one kind leaves the other in the model"
    )
    genes = {name.split(":", 1)[1].split(">=")[0].split("_")[0].lower() for name in removed}
    assert {"gyra", "parc", "pare"} <= genes, (
        f"the ablation removed substitutions in {sorted(genes)}; the "
        "fluoroquinolone targets in this database are gyrA, parC and parE"
    )


def test_the_aureus_marker_table_matches_the_measured_carriage() -> None:
    """mecA's carriage, and the number the positive control turns on."""
    carriage = _aureus_carriage()
    mec_a = carriage["markers"]["mecA"]
    cells = _cells("docs/aureus.md", "mecA")
    assert int(cells[1]) == mec_a["carriers"]
    assert _number(cells[2]) == round(mec_a["share"] * 100, 1)
    assert _number(cells[3]) == round(mec_a["ppv"], 4)
    # The claim the whole run rests on: almost nobody without mecA is resistant.
    assert _number(cells[4]) == round(mec_a["r_rate_non_carriers"], 4)
    assert mec_a["r_rate_non_carriers"] < 0.01

    text = (ROOT / "docs" / "aureus.md").read_text(encoding="utf-8")
    non_carriers = carriage["genomes"] - mec_a["carriers"]
    assert str(non_carriers) in text, "the write-up states how many genomes lack mecA"


def test_the_four_gene_baseline_really_does_beat_the_boosting_model() -> None:
    """The fourth run's headline claim, checked rather than asserted.

    Both documents say a four-name rule outscores gradient boosting under
    leave-one-cluster-out. If a rerun ever reverses that, the sentence has to
    change, and this is what makes it change.
    """
    baseline = _baselines("aureus-report").loc[("known_genes", "phylogeny_aware"), "auroc"]
    boosting = _summary("aureus-report").loc["gradient_boosting|phylogeny_aware", "auroc_mean"]
    assert baseline > boosting, (
        f"known_genes {baseline:.4f} no longer beats gradient boosting {boosting:.4f}"
    )
    for document in ("docs/aureus.md", "BENCHMARK.md"):
        text = (ROOT / document).read_text(encoding="utf-8")
        assert f"{baseline:.4f}" in text, f"{document} does not quote the baseline AUROC"


def test_the_prediction_the_fourth_run_scored_is_still_in_the_config() -> None:
    """The five predictions were written before the run; keep them readable.

    Two of them failed, and one of those failed because I set a threshold the
    experiment's own design could not reach. Deleting either from the profile
    would turn a scored prediction into a claim about a run that went well.
    """
    text = (ROOT / "config.aureus.yaml").read_text(encoding="utf-8")
    for fragment in ("> 0.95", "> 0.93", "< 0.03", "10%", "< 0.02"):
        assert fragment in text, f"config.aureus.yaml no longer records {fragment!r}"
    assert "grlA" in text, (
        "the gene-name error is documented in the config; removing the note "
        "removes the only record of why the run was executed twice"
    )


def test_the_concordance_redesign_table_quotes_all_three_runs() -> None:
    """The table that justifies replacing the curated count.

    Its whole point is that the old count cannot separate the three runs while
    the rank and the share can, so every cell of it is quoted from a committed
    `concordance.json` rather than retyped. If one of these goes stale the table
    stops making its own argument.
    """
    runs = (
        ("Three — meropenem in *P. aeruginosa*", "pseudomonas-figures"),
        ("Four — oxacillin in *S. aureus*", "aureus-figures"),
        ("Five — rifampin in *M. tuberculosis*", "tuberculosis-figures"),
    )
    for label, figures in runs:
        measured = json.loads(
            (ROOT / "docs" / figures / "concordance.json").read_text(encoding="utf-8")
        )
        cells = _cells("docs/tuberculosis.md", label)
        count, rank, scored, share = cells[2], cells[3], cells[4], cells[5]

        assert f"{measured['known_mechanism_features']}/{measured['top_n']}" in count, (
            f"{label}: the old count cell is stale"
        )
        assert int(rank) == measured["known_mechanism_best_rank"], (
            f"{label}: the best-rank cell is stale"
        )
        assert int(scored) == measured["scored_features"], (
            f"{label}: the scored-features cell is stale"
        )
        stated = float(share.rstrip("%"))
        assert abs(stated - measured["known_mechanism_importance_share"] * 100) <= 0.05, (
            f"{label}: the importance-share cell is stale"
        )


def test_the_curated_count_still_fails_its_registered_prediction() -> None:
    """The redesign must not have quietly rescued run five's failed prediction.

    The config pre-registered "more than 20% of the top 50 features map to the
    curated list". That is scored on the count, it failed, and the run's own
    document must keep saying so even though the rank and the share now sit
    beside it.
    """
    measured = json.loads(
        (ROOT / "docs" / "tuberculosis-figures" / "concordance.json").read_text(
            encoding="utf-8"
        )
    )
    assert measured["known_mechanism_fraction"] < 0.20, (
        "the pre-registered threshold is no longer failed by the metric it names"
    )

    config = (ROOT / "config.tuberculosis.yaml").read_text(encoding="utf-8")
    assert "more than 20% of the top 50 features map to the curated list" in config, (
        "the pre-registered prediction has been edited out of the config"
    )

    document = (ROOT / "docs" / "tuberculosis.md").read_text(encoding="utf-8")
    assert "The prediction failed." in document


def test_the_documented_assembly_length_window_is_quoted_from_the_measurement() -> None:
    """The figures the TB document gives for its own QC window.

    The paragraph explaining why the check reads an archived measurement quotes
    the passing range and the count. If the measurement is regenerated and those
    move, the explanation stops being about the run it describes.
    """
    measured = json.loads(
        (
            ROOT / "docs" / "tuberculosis-figures" / "assembly_length.summary.json"
        ).read_text(encoding="utf-8")
    )["mycobacterium_tuberculosis"]
    document = (ROOT / "docs" / "tuberculosis.md").read_text(encoding="utf-8")

    assert f"{measured['passed_qc_genomes']:,} assemblies passed" in document
    assert f"{measured['passed_min']:,} to {measured['passed_max']:,} bases" in document
    assert measured["qc_window"] == {"min": 3_800_000, "max": 4_800_000}


def _fluoroquinolones() -> dict:
    return json.loads(
        (
            ROOT / "docs" / "tuberculosis-figures" / "fluoroquinolone_labels.summary.json"
        ).read_text(encoding="utf-8")
    )


def test_the_fluoroquinolone_agreement_table_is_quoted_from_the_measurement() -> None:
    """The table whose whole point is that one of the three drugs does not fit."""
    measured = _fluoroquinolones()["agreement"]
    for label, key in (
        ("ofloxacin vs moxifloxacin", "ofloxacin_vs_moxifloxacin"),
        ("ofloxacin vs levofloxacin", "ofloxacin_vs_levofloxacin"),
        ("levofloxacin vs moxifloxacin", "levofloxacin_vs_moxifloxacin"),
    ):
        cells = _cells("docs/tuberculosis.md", label)
        assert abs(_number(cells[1]) - measured[key]) <= TOLERANCE, (
            f"docs/tuberculosis.md: the {label} agreement cell is stale"
        )


def test_the_levofloxacin_discordance_is_quoted_in_the_direction_measured() -> None:
    """The asymmetry is the argument; a symmetric disagreement would be noise.

    Both counts are asserted because quoting only the larger one would let the
    claim survive a measurement that no longer supports it.
    """
    measured = _fluoroquinolones()
    discordance = measured["levofloxacin_discordance"]
    document = (ROOT / "docs" / "tuberculosis.md").read_text(encoding="utf-8")

    assert (
        f"{discordance['resistant_only_to_levofloxacin']:,} genomes are resistant"
        in document
    )
    assert (
        f"against {discordance['susceptible_only_to_levofloxacin']} in the reverse"
        in document
    )
    assert discordance["resistant_only_to_levofloxacin"] > 10 * discordance[
        "susceptible_only_to_levofloxacin"
    ], "the disagreement is no longer one-directional; the document's argument does not hold"


def test_the_mic_evidence_and_its_coverage_are_both_documented() -> None:
    """A figure drawn from 3% of the rows has to carry that 3% beside it."""
    measured = _fluoroquinolones()["mic_evidence"]
    document = (ROOT / "docs" / "tuberculosis.md").read_text(encoding="utf-8")

    for side in ("discordant", "concordant"):
        entry = measured[side]
        share = entry["rows_with_mic"] / entry["resistant_rows"]
        assert f"{entry['rows_with_mic']:,} of the {entry['resistant_rows']:,}" in document or (
            f"{entry['rows_with_mic']} of the {entry['resistant_rows']:,}" in document
        ), f"the {side} MIC coverage is not stated in the document"
        assert f"{share:.1%}" in document, (
            f"the {side} MIC coverage share {share:.1%} is not stated"
        )

    assert measured["discordant"]["mic_median"] < measured["concordant"]["mic_median"], (
        "the discordant rows no longer sit below the concordant ones"
    )
    assert (
        measured["discordant"]["fraction_at_or_below_critical_concentration"] > 0.9
    ), "the document's claim about the critical concentration no longer holds"


def test_the_three_fluoroquinolones_are_still_distinct_molecules_in_the_code() -> None:
    """The finding must never be acted on by merging two of the labels."""
    from amrml.drugs import canonical_drug, same_drug

    for a, b in (
        ("ofloxacin", "levofloxacin"),
        ("ofloxacin", "moxifloxacin"),
        ("levofloxacin", "moxifloxacin"),
    ):
        assert not same_drug(a, b), f"{a} and {b} have been merged"
        assert canonical_drug(a) != canonical_drug(b)
