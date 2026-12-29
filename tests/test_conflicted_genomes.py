"""The genomes that carry no label, and the record that says which they were.

`harmonise_phenotypes` drops any genome whose measurements contradict each
other, which is the right call — a genome measured both resistant and
susceptible has no label, and inventing one by majority vote produces a number
that looks like evidence and is not. What was wrong is that it dropped them
without a trace: the labelled table simply lacked them, and from downstream
there was no way to tell a genome that contradicted itself from one that was
never measured at all. For *M. tuberculosis* and rifampin that is 11,263
genomes against 33,179 kept.

These tests pin the record, and above all pin that it stays a record of an
absence: no label, by any route.
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from amrml.bvbrc import (  # noqa: E402
    CONFLICT_COLUMNS,
    conflicted_genomes,
    harmonise_phenotypes,
)


def frame(rows: list[tuple[str, str, str, str]]) -> pd.DataFrame:
    """A phenotype frame shaped like BV-BRC's, from (id, drug, phenotype, method)."""
    return pd.DataFrame(
        rows,
        columns=["genome_id", "antibiotic", "resistant_phenotype", "laboratory_typing_method"],
    )


MIXED = frame(
    [
        ("g_clean_r", "rifampin", "Resistant", "MIC"),
        ("g_clean_r", "rifampin", "Resistant", "Disk diffusion"),
        ("g_clean_s", "rifampin", "Susceptible", "MIC"),
        ("g_split", "rifampin", "Resistant", "MIC"),
        ("g_split", "rifampin", "Susceptible", "Disk diffusion"),
        ("g_lopsided", "rifampin", "Resistant", "MIC"),
        ("g_lopsided", "rifampin", "Susceptible", "MIC"),
        ("g_lopsided", "rifampin", "Susceptible", "MIC"),
        ("g_lopsided", "rifampin", "Susceptible", "MIC"),
    ]
)


def test_the_dropped_genomes_are_named() -> None:
    """The whole point: the ids exist somewhere after the drop."""
    conflicted = conflicted_genomes(MIXED, "rifampin")
    assert list(conflicted["genome_id"]) == ["g_lopsided", "g_split"]


def test_the_two_tables_never_intersect() -> None:
    """A genome is labelled or recorded as unlabellable, never both."""
    labels = harmonise_phenotypes(MIXED, "rifampin")
    conflicted = conflicted_genomes(MIXED, "rifampin")
    assert set(labels["genome_id"]) & set(conflicted["genome_id"]) == set()
    # And between them they account for every genome that had a usable row.
    assert set(labels["genome_id"]) | set(conflicted["genome_id"]) == set(MIXED["genome_id"])


def test_the_table_carries_no_label_column() -> None:
    """Not an oversight, the design.

    A column named `label` sitting beside these genomes would be read as one by
    the first piece of code that merged the two frames, and any value in it
    would be a guess. Measured once on 75 of these genomes: a majority vote
    produced a 1.3% resistance rate that was purely an artefact of how ties
    round.
    """
    conflicted = conflicted_genomes(MIXED, "rifampin")
    assert list(conflicted.columns) == CONFLICT_COLUMNS
    assert "label" not in conflicted.columns


def test_the_counts_tell_an_even_split_from_a_lopsided_one() -> None:
    """One-each and three-to-one are different objects; only counts say which."""
    conflicted = conflicted_genomes(MIXED, "rifampin").set_index("genome_id")
    assert conflicted.loc["g_split", "n_measurements"] == 2
    assert conflicted.loc["g_split", "n_resistant"] == 1
    assert conflicted.loc["g_split", "n_susceptible"] == 1
    assert conflicted.loc["g_lopsided", "n_measurements"] == 4
    assert conflicted.loc["g_lopsided", "n_resistant"] == 1
    assert conflicted.loc["g_lopsided", "n_susceptible"] == 3


def test_the_methods_behind_the_disagreement_are_recorded() -> None:
    """Two methods disagreeing and one method disagreeing with itself differ."""
    conflicted = conflicted_genomes(MIXED, "rifampin").set_index("genome_id")
    assert conflicted.loc["g_split", "methods"] == "Disk diffusion;MIC"
    assert conflicted.loc["g_lopsided", "methods"] == "MIC"


def test_a_blank_method_is_not_recorded_as_a_method() -> None:
    rows = frame(
        [
            ("g1", "rifampin", "Resistant", ""),
            ("g1", "rifampin", "Susceptible", "MIC"),
        ]
    )
    assert conflicted_genomes(rows, "rifampin")["methods"].tolist() == ["MIC"]


def test_a_frame_without_the_method_column_still_works() -> None:
    """Callers in the tests pass the three columns that matter and no more."""
    rows = pd.DataFrame(
        {
            "genome_id": ["g1", "g1"],
            "antibiotic": ["rifampin", "rifampin"],
            "resistant_phenotype": ["Resistant", "Susceptible"],
        }
    )
    conflicted = conflicted_genomes(rows, "rifampin")
    assert list(conflicted["genome_id"]) == ["g1"]
    assert conflicted["methods"].tolist() == [""]


@pytest.mark.parametrize(
    "rows",
    [
        pytest.param([], id="empty frame"),
        pytest.param(
            [("g1", "rifampin", "Resistant", "MIC"), ("g2", "rifampin", "Susceptible", "MIC")],
            id="no genome contradicts itself",
        ),
        pytest.param(
            [("g1", "rifabutin", "Resistant", "MIC"), ("g1", "rifabutin", "Susceptible", "MIC")],
            id="the conflict is about another drug",
        ),
    ],
)
def test_nothing_to_report_is_an_empty_table_with_the_same_columns(rows) -> None:
    """Downstream reads this file whatever happened; the header is the contract."""
    conflicted = conflicted_genomes(frame(rows) if rows else pd.DataFrame(), "rifampin")
    assert conflicted.empty
    assert list(conflicted.columns) == CONFLICT_COLUMNS


def test_the_drug_is_matched_by_synonym_exactly_as_the_labels_are() -> None:
    """A config saying `rifampicin` must find BV-BRC's `rifampin` here too.

    If the two functions matched drugs differently, a genome could be dropped
    from the labels and absent from the record of dropped genomes — the failure
    this file exists to prevent, reintroduced one function over.
    """
    rows = frame(
        [
            ("g1", "rifampin", "Resistant", "MIC"),
            ("g1", "rifampin", "Susceptible", "MIC"),
            ("g2", "rifabutin", "Resistant", "MIC"),
            ("g2", "rifabutin", "Susceptible", "MIC"),
        ]
    )
    conflicted = conflicted_genomes(rows, "rifampicin")
    assert list(conflicted["genome_id"]) == ["g1"]
    # Written under one vocabulary, like labels.tsv.
    assert set(conflicted["antibiotic"]) == {"rifampin"}


def test_an_intermediate_reading_does_not_make_a_conflict() -> None:
    """`Intermediate` is dropped before agreement is judged, not merged.

    A genome read resistant once and intermediate once is labelled resistant,
    so it must not also appear as unlabellable.
    """
    rows = frame(
        [
            ("g1", "rifampin", "Resistant", "MIC"),
            ("g1", "rifampin", "Intermediate", "MIC"),
        ]
    )
    assert conflicted_genomes(rows, "rifampin").empty
    assert harmonise_phenotypes(rows, "rifampin")["label"].tolist() == [1]


def test_a_genome_read_only_intermediate_is_in_neither_table() -> None:
    """It is unmeasured for this purpose, not contradictory."""
    rows = frame([("g1", "rifampin", "Intermediate", "MIC")])
    assert conflicted_genomes(rows, "rifampin").empty
    assert harmonise_phenotypes(rows, "rifampin").empty


def test_stage_01_writes_the_table_even_when_there_is_nothing_in_it(tmp_path) -> None:
    """An absent file would mean "this version did not look"; an empty one does not.

    Runs the real stage-01 script on a simulated collection with no
    contradictory records at all — the case where the distinction matters. The
    shipped test profile deliberately produces some, to exercise the prediction
    stratum, so this overrides that one key and nothing else.
    """
    out = tmp_path / "01_fetch"
    config = tmp_path / "config.clean.yaml"
    config.write_text(
        f"extends: {REPO_ROOT / 'config.test.yaml'}\n"
        f"project:\n  workdir: {tmp_path / 'work'}\n"
        "data:\n  simulate:\n    conflicted_fraction: 0.0\n",
        encoding="utf-8",
    )
    result = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "01_fetch" / "fetch_metadata.py"),
            "--config",
            str(config),
            "--outdir",
            str(out),
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    table = out / "conflicted.tsv"
    assert table.exists(), result.stderr
    written = pd.read_csv(table, sep="\t", dtype={"genome_id": str})
    assert written.empty
    assert list(written.columns) == CONFLICT_COLUMNS


def _declared_outputs(rule_header: str) -> list[str]:
    """File names a stage-01 rule declares, read from the rule itself."""
    text = (REPO_ROOT / "workflow" / "rules" / "fetch.smk").read_text()
    body = text.split(rule_header, 1)[1]
    for terminator in ("\nrule ", "\ncheckpoint "):
        body = body.split(terminator, 1)[0]
    block = body.split("output:", 1)[1].split("params:", 1)[0]
    return [part.split('"')[1] for part in block.split("FETCH / ")[1:]]


def _fetch_metadata_outputs() -> list[str]:
    return _declared_outputs("rule fetch_metadata:")


def test_the_rule_declares_the_table_it_now_produces() -> None:
    """Undeclared, the file exists but no job can depend on it."""
    assert "conflicted.tsv" in _fetch_metadata_outputs()


def test_the_reuse_script_prepopulates_every_declared_stage_01_output() -> None:
    """Skipping stage 01 only works if every file it would produce is there.

    `reuse_collection.py` exists to avoid re-annotating a collection; a
    declared output it does not write is a file Snakemake finds missing, which
    re-runs the fetch and with it the six hours the script is for. The mtime
    ordering is the same trap: a file written out of order is newer than the
    hits that depend on it.
    """
    source = (REPO_ROOT / "scripts" / "reuse_collection.py").read_text()
    order = source.split("DEPENDENCY_ORDER = [", 1)[1].split("]", 1)[0]
    listed = {name.split("/")[-1] for name in re.findall(r'"([^"]+)"', order)}
    declared = _fetch_metadata_outputs() + _declared_outputs("checkpoint qc:")
    for name in declared:
        assert name in listed, f"{name} is a declared stage 01 output that the reuse script skips"
