"""Grouping cross-validation folds by TB-Profiler's lineage call.

The numbers pinned here were measured on a seeded 300-genome *M. tuberculosis*
sample, not chosen: see ``etiket-kalitesi-tb.md`` Ek 4 and
``scripts/tb-labels/lineage_sample.py``. Two of them govern defaults and so are
tested against the shipped configuration rather than restated in the test:
``population.lineage_depth`` and ``population.lineage_max_unassigned``.

The lineage JSON fragments are trimmed copies of real 7.0.1 output. The one
thing in this file that could not be copied is a genome with no call at all,
because the two real ones are 12 MB contaminated mixtures; the shape of their
JSON (``lineage: []``, ``main_lineage: ""``) is copied, the rest is minimal.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from amrml.annotate import (  # noqa: E402
    LINEAGE_COLUMNS,
    combine_lineages,
    parse_tbprofiler_lineage,
)
from amrml.population import lineage_clusters, truncate_lineage  # noqa: E402

# Real output: a lineage4 isolate, the chain reported one level at a time.
EUROAMERICAN = {
    "main_lineage": "lineage4",
    "sub_lineage": "lineage4.1.2.1",
    "lineage": [
        {"fraction": 100.0, "lineage": "lineage4", "family": "Euro-American", "rd": "none"},
        {"fraction": 100.0, "lineage": "lineage4.1", "family": "Euro-American", "rd": "none"},
        {"fraction": 100.0, "lineage": "lineage4.1.2", "family": "Euro-American", "rd": "none"},
        {
            "fraction": 100.0,
            "lineage": "lineage4.1.2.1",
            "family": "Euro-American (Haarlem)",
            "rd": "none",
        },
    ],
    "dr_variants": [],
}

# Real output: the M. africanum genome the BV-BRC metadata called plain
# "Mycobacterium tuberculosis" (1773.2457).
AFRICANUM = {
    "main_lineage": "lineage6",
    "sub_lineage": "lineage6.3.1",
    "lineage": [
        {"fraction": 100.0, "lineage": "lineage6", "family": "West-Africa 2", "rd": "RD702"},
        {"fraction": 100.0, "lineage": "lineage6.3", "family": "West-Africa 2", "rd": "RD702"},
        {"fraction": 100.0, "lineage": "lineage6.3.1", "family": "West-Africa 2", "rd": "RD702"},
    ],
    "dr_variants": [],
}

# Real output: a call that stops at the main lineage. 33 of the 300 sampled
# genomes looked like this, and they are why depth is a trade-off and not a dial.
UNRESOLVED = {
    "main_lineage": "lineage3",
    "sub_lineage": "lineage3",
    "lineage": [
        {"fraction": 100.0, "lineage": "lineage3", "family": "East-African-Indian", "rd": "RD750"}
    ],
    "dr_variants": [],
}

# Shape copied from the two contaminated assemblies; contents minimal.
NO_CALL = {"main_lineage": "", "sub_lineage": "", "lineage": [], "dr_variants": []}


def write(tmp_path: Path, name: str, payload: dict) -> Path:
    path = tmp_path / f"{name}.results.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    return path


# --------------------------------------------------------------------------- #
# parse_tbprofiler_lineage
# --------------------------------------------------------------------------- #

def test_the_lineage_call_is_read_off_the_results_json(tmp_path):
    frame = parse_tbprofiler_lineage(write(tmp_path, "g1", EUROAMERICAN), "g1")
    assert list(frame.columns) == LINEAGE_COLUMNS
    assert len(frame) == 1
    row = frame.iloc[0]
    assert row.genome_id == "g1"
    assert row.main_lineage == "lineage4"
    assert row.sub_lineage == "lineage4.1.2.1"
    assert row.lineage_path == "lineage4|lineage4.1|lineage4.1.2|lineage4.1.2.1"
    assert row.family == "Euro-American (Haarlem)"
    assert row.tool == "tbprofiler"


def test_the_lineage_never_reaches_the_hit_columns():
    """A lineage column in HIT_COLUMNS would become a model feature."""
    from amrml.annotate import HIT_COLUMNS

    assert not set(LINEAGE_COLUMNS) & set(HIT_COLUMNS) - {"genome_id", "tool"}
    assert "main_lineage" not in HIT_COLUMNS
    assert "sub_lineage" not in HIT_COLUMNS


def test_sub_lineage_falls_back_to_the_deepest_array_entry(tmp_path):
    """``sub_lineage`` is the newer field; the array is the older one."""
    payload = dict(EUROAMERICAN)
    payload.pop("sub_lineage")
    frame = parse_tbprofiler_lineage(write(tmp_path, "g2", payload), "g2")
    assert frame.iloc[0].sub_lineage == "lineage4.1.2.1"


def test_an_absent_call_is_left_absent_and_not_imputed(tmp_path):
    frame = parse_tbprofiler_lineage(write(tmp_path, "g3", NO_CALL), "g3")
    row = frame.iloc[0]
    assert row.main_lineage == ""
    assert row.sub_lineage == ""
    assert row.lineage_path == ""
    assert row.family == ""


def test_a_call_that_stops_at_the_main_lineage_is_not_deepened(tmp_path):
    frame = parse_tbprofiler_lineage(write(tmp_path, "g4", UNRESOLVED), "g4")
    assert frame.iloc[0].sub_lineage == "lineage3"
    assert frame.iloc[0].lineage_path == "lineage3"


def test_combine_lineages_keeps_one_row_per_genome(tmp_path):
    first = parse_tbprofiler_lineage(write(tmp_path, "g5", UNRESOLVED), "g5")
    second = parse_tbprofiler_lineage(write(tmp_path, "g6", AFRICANUM), "g5")
    combined = combine_lineages([first, second])
    assert len(combined) == 1
    assert combined.iloc[0].sub_lineage == "lineage6.3.1"


def test_combining_nothing_still_gives_the_schema():
    combined = combine_lineages([])
    assert combined.empty
    assert list(combined.columns) == LINEAGE_COLUMNS


# --------------------------------------------------------------------------- #
# truncate_lineage
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize(
    ("call", "depth", "expected"),
    [
        ("lineage4.1.2.1", 1, "lineage4"),
        ("lineage4.1.2.1", 2, "lineage4.1"),
        ("lineage4.1.2.1", 3, "lineage4.1.2"),
        ("lineage4.1.2.1", 4, "lineage4.1.2.1"),
        ("lineage4.1.2.1", 9, "lineage4.1.2.1"),
        ("lineage3", 2, "lineage3"),
        ("La1.7", 2, "La1.7"),
        ("La1.7", 1, "La1"),
        ("", 2, ""),
        ("lineage4.1.2.1", 0, "lineage4.1.2.1"),
    ],
)
def test_truncation_keeps_whole_components(call, depth, expected):
    assert truncate_lineage(call, depth) == expected


# --------------------------------------------------------------------------- #
# lineage_clusters
# --------------------------------------------------------------------------- #

def table(rows):
    return pd.DataFrame(rows, columns=["genome_id", "sub_lineage"])


def test_genomes_sharing_a_truncated_call_share_a_cluster():
    clusters = lineage_clusters(
        table(
            [
                ("a", "lineage4.1.2.1"),
                ("b", "lineage4.1.1"),
                ("c", "lineage2.2.1"),
            ]
        ),
        depth=2,
    )
    by_genome = dict(zip(clusters.genome_id, clusters.cluster, strict=True))
    assert by_genome["a"] == by_genome["b"]
    assert by_genome["c"] != by_genome["a"]
    assert set(clusters.lineage_label) == {"lineage4.1", "lineage2.2"}


def test_depth_changes_how_many_clusters_there_are():
    rows = table([("a", "lineage4.1.2.1"), ("b", "lineage4.1.1"), ("c", "lineage4.3.3")])
    assert lineage_clusters(rows, depth=1).cluster.nunique() == 1
    assert lineage_clusters(rows, depth=2).cluster.nunique() == 2
    assert lineage_clusters(rows, depth=3).cluster.nunique() == 3


def test_a_shallow_call_splits_from_its_own_descendants_past_depth_one():
    """The documented cost of depth, pinned so it cannot change unnoticed.

    ``lineage3`` may well *be* a lineage3.1 whose evidence ran out, so at depth
    2 two close relatives land in different folds. Shallow is the conservative
    end of the trade-off, which is why the default is 2 and not 4.
    """
    rows = table([("a", "lineage3"), ("b", "lineage3.1")])
    assert lineage_clusters(rows, depth=1).cluster.nunique() == 1
    assert lineage_clusters(rows, depth=2).cluster.nunique() == 2


def test_cluster_ids_do_not_depend_on_row_order():
    rows = [("a", "lineage4.1"), ("b", "lineage2.2"), ("c", "lineage4.1")]
    forward = lineage_clusters(table(rows), depth=2).set_index("genome_id").cluster
    backward = lineage_clusters(table(rows[::-1]), depth=2).set_index("genome_id").cluster
    assert forward.to_dict() == backward.to_dict()


def test_genomes_without_a_call_each_get_their_own_cluster():
    clusters = lineage_clusters(
        table([("a", "lineage4.1"), ("b", ""), ("c", ""), ("d", "lineage4.1")]),
        depth=2,
    )
    by_genome = dict(zip(clusters.genome_id, clusters.cluster, strict=True))
    assert by_genome["a"] == by_genome["d"]
    assert by_genome["b"] != by_genome["c"]
    assert by_genome["b"] not in (by_genome["a"],)
    assert clusters.cluster.nunique() == 3


def test_too_many_missing_calls_stops_the_run():
    rows = table([("a", "lineage4.1"), ("b", ""), ("c", "")])
    with pytest.raises(ValueError, match="no lineage call"):
        lineage_clusters(rows, depth=2, max_unassigned=0.02)
    # Same data, check disabled: it groups rather than raising.
    assert lineage_clusters(rows, depth=2, max_unassigned=None).cluster.nunique() == 3


def test_the_missing_call_check_passes_at_the_measured_rate():
    """2 of 300 was the measured rate; the shipped allowance must clear it."""
    config = yaml.safe_load((REPO_ROOT / "config.yaml").read_text(encoding="utf-8"))
    allowed = config["population"]["lineage_max_unassigned"]
    assert allowed >= 2 / 300, "the measured rate must pass the shipped check"
    rows = table([(f"g{i}", "" if i < 2 else "lineage4.1") for i in range(300)])
    assert lineage_clusters(rows, depth=2, max_unassigned=allowed).cluster.nunique() == 3


def test_the_shipped_depth_is_the_measured_one():
    config = yaml.safe_load((REPO_ROOT / "config.yaml").read_text(encoding="utf-8"))
    assert config["population"]["lineage_depth"] == 2
    assert config["population"]["cluster_source"] == "mash", (
        "the four published runs used mash; TB switches it in its own config"
    )


def test_a_missing_lineage_column_is_an_error_not_a_guess():
    with pytest.raises(ValueError, match="genome_id"):
        lineage_clusters(pd.DataFrame({"sub_lineage": ["lineage4"]}), depth=2)
    with pytest.raises(ValueError, match="sub_lineage or main_lineage"):
        lineage_clusters(pd.DataFrame({"genome_id": ["a"]}), depth=2)


def test_main_lineage_is_used_when_sub_lineage_is_absent():
    clusters = lineage_clusters(
        pd.DataFrame({"genome_id": ["a", "b"], "main_lineage": ["lineage4", "lineage2"]}),
        depth=2,
    )
    assert clusters.cluster.nunique() == 2


# --------------------------------------------------------------------------- #
# Stage 03, the lineage route end to end
# --------------------------------------------------------------------------- #

def run_stage_03(tmp_path, lineage_rows, passing, extra_config=None):
    """Drive 03_features/cluster_population.py over a minimal stage layout."""
    import subprocess

    work = tmp_path / "work"
    fetch = work / "01_fetch"
    annotate = work / "02_annotate"
    features = work / "03_features"
    for directory in (fetch, annotate, features):
        directory.mkdir(parents=True, exist_ok=True)

    (fetch / "genomes_pass.txt").write_text("\n".join(passing) + "\n", encoding="utf-8")
    if lineage_rows is None:
        (annotate / "lineage.tsv").unlink(missing_ok=True)
    else:
        pd.DataFrame(lineage_rows, columns=LINEAGE_COLUMNS).to_csv(
            annotate / "lineage.tsv", sep="\t", index=False
        )

    config = {
        "project": {"workdir": str(work)},
        "data": {"antibiotic": "rifampin"},
        "population": {"cluster_source": "lineage", "lineage_depth": 2},
    }
    for key, value in (extra_config or {}).items():
        config["population"][key] = value
    config_path = tmp_path / "config.yaml"
    config_path.write_text(yaml.safe_dump(config), encoding="utf-8")

    completed = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "03_features" / "cluster_population.py"),
            "--config",
            str(config_path),
        ],
        capture_output=True,
        text=True,
        cwd=REPO_ROOT,
        check=False,
    )
    return completed, features


def row(genome_id, sub_lineage):
    main = sub_lineage.split(".")[0] if sub_lineage else ""
    return (genome_id, main, sub_lineage, sub_lineage, "", "tbprofiler")


def test_stage_03_writes_clusters_from_the_lineage_table(tmp_path):
    completed, features = run_stage_03(
        tmp_path,
        [row("a", "lineage4.1.2.1"), row("b", "lineage4.1.1"), row("c", "lineage2.2.1")],
        ["a", "b", "c"],
    )
    assert completed.returncode == 0, completed.stderr
    clusters = pd.read_csv(features / "clusters.tsv", sep="\t", dtype={"genome_id": str})
    assert set(clusters.columns) >= {"genome_id", "cluster"}
    assert clusters.cluster.nunique() == 2
    summary = pd.read_csv(features / "cluster_summary.tsv", sep="\t")
    assert "lineage_label" in summary.columns
    assert set(summary.lineage_label) == {"lineage4.1", "lineage2.2"}
    # Nothing was sketched: the lineage route must not touch the assemblies.
    assert not (features / "mash_distances.tsv").exists()


def test_stage_03_refuses_to_group_genomes_the_lineage_table_does_not_cover(tmp_path):
    """A silently shorter groups vector is a leak, not a warning."""
    completed, _ = run_stage_03(
        tmp_path,
        [row("a", "lineage4.1"), row("b", "lineage2.2")],
        ["a", "b", "c"],
    )
    assert completed.returncode != 0
    assert "no row in" in completed.stderr


def test_stage_03_says_who_should_have_filled_an_empty_lineage_table(tmp_path):
    """Written-but-empty is the shape of a run configured for the wrong tool."""
    completed, _ = run_stage_03(tmp_path, [], ["a"])
    assert completed.returncode != 0
    assert "is empty" in completed.stderr
    assert "TB-Profiler" in completed.stderr


def test_stage_03_says_which_stage_owns_an_absent_lineage_table(tmp_path):
    completed, _ = run_stage_03(tmp_path, [], ["a"])
    (tmp_path / "work" / "02_annotate" / "lineage.tsv").unlink()
    completed, _ = run_stage_03(tmp_path, None, ["a"])
    assert completed.returncode != 0
    assert "stage 02" in completed.stderr
    assert "tbprofiler" in completed.stderr


def test_stage_03_stops_when_too_many_calls_are_missing(tmp_path):
    completed, _ = run_stage_03(
        tmp_path,
        [row("a", "lineage4.1"), row("b", ""), row("c", "")],
        ["a", "b", "c"],
        extra_config={"lineage_max_unassigned": 0.02},
    )
    assert completed.returncode != 0
    assert "lineage_max_unassigned" in completed.stderr
