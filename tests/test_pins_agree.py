"""The pinned stack must match what the completed runs actually recorded.

`report.environment_record()` stamps `version_numpy`, `version_pandas`,
`version_sklearn`, `version_scipy` and `version_matplotlib` into every report.
That makes the committed artefacts the record of which stack produced each
result — and it means a pin file is checkable rather than aspirational.

Two files claim to reproduce that stack: `constraints.txt` (the pip path, used
by CI) and `environment.yml` (the conda path). Before this test existed they
were maintained by hand in two places and agreed with the artefacts only by
luck; the environment that produced the four runs had already been deleted from
the machine once, which is exactly when a hand-maintained pin quietly rots.

So: all three are re-read here and compared. A new run on a different stack is
not a failure of this test — it is a signal to update both pin files to the new
record, deliberately, in the same commit.
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]

# The runs whose reports are committed. `example-report` and `levo-report` are
# excluded on purpose: they are a simulated demo and a second drug off one of
# the real runs, not independent species runs.
RUN_REPORTS = (
    "docs/pilot-report/metrics.json",
    "docs/ecoli-report/metrics.json",
    "docs/pseudomonas-report/metrics.json",
    "docs/aureus-report/metrics.json",
)

# `environment_record()`'s key -> the name each packaging file uses.
PACKAGES = {
    "numpy": "numpy",
    "pandas": "pandas",
    "sklearn": "scikit-learn",
    "scipy": "scipy",
    "matplotlib": "matplotlib",
}


def _recorded_versions(path: pathlib.Path) -> dict[str, str]:
    """Pull every `version_*` value out of a report, wherever it is nested."""
    found: dict[str, str] = {}

    def walk(node: object) -> None:
        if isinstance(node, dict):
            for key, value in node.items():
                if key.startswith("version_") and isinstance(value, str):
                    found[key[len("version_") :]] = value
                else:
                    walk(value)
        elif isinstance(node, list):
            for item in node:
                walk(item)

    walk(json.loads(path.read_text()))
    return found


def _constraints() -> dict[str, str]:
    pins = {}
    for line in (ROOT / "constraints.txt").read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if "==" in line:
            name, version = line.split("==", 1)
            pins[name.strip()] = version.strip()
    return pins


def _environment_yml() -> dict[str, str]:
    """Read `name=version` and `name==version` pins without a YAML parser.

    The file is deliberately comment-heavy — the comments carry the reasoning
    for each pin — and a parser would drop exactly that. A line-wise read keeps
    this test honest about what it is checking.
    """
    pins = {}
    for line in (ROOT / "environment.yml").read_text().splitlines():
        stripped = line.split("#", 1)[0].strip()
        if not stripped.startswith("- "):
            continue
        spec = stripped[2:].strip()
        match = re.fullmatch(r"([A-Za-z0-9_.\-]+)={1,2}([0-9][0-9A-Za-z_.\-]*)", spec)
        if match:
            pins[match.group(1)] = match.group(2)
    return pins


@pytest.mark.parametrize("report", RUN_REPORTS)
def test_every_run_records_its_stack(report: str) -> None:
    """A report with no provenance cannot be reproduced or audited."""
    recorded = _recorded_versions(ROOT / report)
    missing = sorted(set(PACKAGES) - set(recorded))
    assert not missing, f"{report} records no version for {missing}"


def test_the_four_runs_used_one_stack() -> None:
    """If the runs disagree, the headline comparison across species is unsound."""
    stacks = {report: _recorded_versions(ROOT / report) for report in RUN_REPORTS}
    reference_name, reference = next(iter(stacks.items()))
    for module in PACKAGES:
        versions = {name: stack[module] for name, stack in stacks.items()}
        assert len(set(versions.values())) == 1, (
            f"the four runs disagree on {module}: {versions}. "
            "Cross-species numbers are only comparable on one stack."
        )
    assert reference  # the loop above is vacuous if this is empty
    assert reference_name in stacks


@pytest.mark.parametrize("module,distribution", sorted(PACKAGES.items()))
def test_constraints_match_the_record(module: str, distribution: str) -> None:
    recorded = _recorded_versions(ROOT / RUN_REPORTS[0])[module]
    pinned = _constraints().get(distribution)
    assert pinned is not None, (
        f"constraints.txt does not pin {distribution}, which the runs recorded "
        f"as {recorded}. CI would then test some other version."
    )
    assert pinned == recorded, (
        f"constraints.txt pins {distribution}=={pinned} but the committed runs "
        f"were made with {recorded}."
    )


@pytest.mark.parametrize("module,distribution", sorted(PACKAGES.items()))
def test_environment_yml_matches_the_record(module: str, distribution: str) -> None:
    recorded = _recorded_versions(ROOT / RUN_REPORTS[0])[module]
    pinned = _environment_yml().get(distribution)
    assert pinned is not None, (
        f"environment.yml does not pin {distribution}, which the runs recorded "
        f"as {recorded}."
    )
    assert pinned == recorded, (
        f"environment.yml pins {distribution}={pinned} but the committed runs "
        f"were made with {recorded}."
    )


def test_python_pin_is_honest_about_the_recorded_interpreter() -> None:
    """`Snakefile` runs every stage under `sys.executable`, so this one matters.

    The reports record Python 3.13.9. `environment.yml` pins 3.12, because
    `snakemake=8.30.0` caps Python below 3.13 — which also means Snakemake
    8.30.0 cannot be what produced these reports. That gap is real and is
    documented in both pin files; this test exists so that nobody closes it by
    editing a comment, and so that a future `python=3.13` env stops being a
    silent contradiction the moment someone makes one.
    """
    recorded = json.loads((ROOT / RUN_REPORTS[0]).read_text())
    interpreter = recorded.get("environment", recorded).get("python")
    if interpreter is None:  # pragma: no cover - key moved
        found = _recorded_versions(ROOT / RUN_REPORTS[0])
        pytest.fail(f"no python version recorded; found only {sorted(found)}")
    assert interpreter.startswith("3.13"), (
        f"the runs recorded python {interpreter}. Update this test and both pin "
        "files together — deliberately — rather than one of them."
    )
    text = (ROOT / "environment.yml").read_text()
    assert "3.13" in text, (
        "environment.yml pins a Python that is not the recorded one and no "
        "longer explains the gap. Say which interpreter the runs used and why "
        "the env cannot have it."
    )


def test_the_record_names_the_engine_and_the_entry_point(monkeypatch) -> None:
    """The gap this closes cost a session's work to reconstruct by elimination.

    The first four runs recorded their analysis versions and their interpreter
    but not the engine, so answering "which Snakemake made these?" meant
    arguing from `python: 3.13.9` plus the fact that snakemake 8.30.0 caps
    Python below 3.13 — enough to rule 8.30.0 out, not enough to say what it
    was. Both fields are needed and neither substitutes for the other:
    `version_snakemake` describes the interpreter the stage ran under and is
    present even when Snakemake did not drive the run, while `runner` is the
    only field that says which entry point did.
    """
    sys.path.insert(0, str(ROOT / "src"))
    from amrml.report import environment_record

    monkeypatch.setenv("AMRML_RUNNER", "snakemake 8.30.0")
    record = environment_record()
    assert record["runner"] == "snakemake 8.30.0"
    assert record["version_snakemake"]

    monkeypatch.delenv("AMRML_RUNNER", raising=False)
    assert environment_record()["runner"] == "unknown", (
        "a stage invoked by hand must say so rather than inherit a claim"
    )
