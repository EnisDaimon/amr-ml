"""Carrying the unlabellable genomes through the run without letting them in.

The stratum exists because dropping a quarter of a collection is a waste when
the model's opinion about those genomes is itself informative. It is dangerous
for exactly one reason: the moment a genome with no label influences the
training matrix, the run stops being comparable with the four that came before
it, and nothing raises.

Two invariants hold the separation up, and both are tested here rather than
trusted:

1. the training matrix is byte-for-byte what a labelled-only run produces;
2. the stratum is scored in the trained columns, by name and in order.

The rest of the file is about the second one being harder than it looks.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from amrml.matrices import FeatureMatrix  # noqa: E402
from amrml.simulate import SimulationSpec, simulate_collection  # noqa: E402
from amrml.stratum import feature_kinds, project_stratum  # noqa: E402


def matrix(rows: dict[str, list[int]], features: list[str], kind: str) -> FeatureMatrix:
    return FeatureMatrix(
        matrix=sparse.csr_matrix(np.array(list(rows.values()), dtype=np.int8)),
        genome_ids=list(rows),
        feature_names=list(features),
        kind=kind,
    )


# --- the projection itself --------------------------------------------------


def test_a_training_feature_the_stratum_lacks_becomes_zero() -> None:
    """The column exists because a *training* genome had it; these do not."""
    stratum = matrix({"g1": [1]}, ["a"], "gene")
    projected = stratum.project_onto(["a", "b"])
    assert projected.feature_names == ["a", "b"]
    assert projected.matrix.toarray().tolist() == [[1, 0]]


def test_a_feature_only_the_stratum_has_is_dropped() -> None:
    """The model has no coefficient for it; there is nowhere to put it."""
    stratum = matrix({"g1": [1, 1]}, ["a", "novel"], "gene")
    projected = stratum.project_onto(["a"])
    assert projected.feature_names == ["a"]
    assert projected.matrix.toarray().tolist() == [[1]]


def test_the_projection_reorders_rather_than_reindexes() -> None:
    """The failure this guards against is silent and total.

    Two matrices built from different genome sets have different column orders.
    Handing an estimator the right columns in the wrong order produces
    probabilities for every genome and no error at all.
    """
    stratum = matrix({"g1": [1, 0, 1]}, ["c", "a", "b"], "gene")
    projected = stratum.project_onto(["a", "b", "c"])
    assert projected.matrix.toarray().tolist() == [[0, 1, 1]]


def test_the_projection_keeps_the_matrix_binary() -> None:
    stratum = matrix({"g1": [1, 1], "g2": [0, 1]}, ["a", "b"], "gene")
    projected = stratum.project_onto(["b", "a", "b"])
    assert set(np.unique(projected.matrix.toarray())) <= {0, 1}


def test_an_empty_target_vocabulary_is_not_an_error() -> None:
    """Degenerate, but it must not raise where a run would recover."""
    projected = matrix({"g1": [1]}, ["a"], "gene").project_onto([])
    assert projected.shape == (1, 0)


# --- what the projection must refuse to do ----------------------------------


def test_a_feature_set_the_stratum_could_not_build_stops_the_run() -> None:
    """Zeros would read as absence, and absence is a claim.

    A kmer the stratum does not carry is genuinely absent from it. A whole
    feature set the stratum could not build is not absent — it is unmeasured,
    and filling it with zeros would hand the model a genome that looks like it
    lost every gene in the pan-genome.
    """
    reference = matrix({"t1": [1, 1]}, ["gene:a", "kmer:x"], "combined")
    built = [matrix({"g1": [1]}, ["a"], "gene")]
    with pytest.raises(SystemExit, match="kmer"):
        project_stratum(built, reference, ["g1"])


def test_nothing_to_build_from_stops_the_run() -> None:
    reference = matrix({"t1": [1]}, ["gene:a"], "combined")
    with pytest.raises(SystemExit, match="no feature sets"):
        project_stratum([], reference, ["g1"])


def test_the_projection_reports_what_it_could_not_carry() -> None:
    """A stratum scored against a zero vector must be visible as one."""
    reference = matrix({"t1": [1, 1, 1]}, ["gene:a", "gene:b", "gene:c"], "combined")
    built = [matrix({"g1": [1, 0]}, ["a", "b"], "gene")]
    projected, summary = project_stratum(built, reference, ["g1"])
    row = summary.set_index("kind").loc["gene"]
    assert row["trained_features"] == 3
    assert row["carried"] == 2  # c was never built
    assert row["empty"] == 2  # b built but zero, and c absent
    assert projected.feature_names == reference.feature_names


def test_feature_kinds_are_read_from_the_names_not_the_config() -> None:
    """A requested feature set can be skipped; the names say what was built."""
    assert feature_kinds(["gene:a", "kmer:x", "mut_burden:gyrA>=1"]) == {
        "gene",
        "kmer",
        "mut_burden",
    }
    assert feature_kinds(["unprefixed"]) == set()


# --- the simulator's contradictory records ----------------------------------


def test_the_simulator_leaves_every_genome_labelled_by_default() -> None:
    """The stratum is opt-in; the four completed runs' profiles must not shift."""
    assert SimulationSpec().conflicted_fraction == 0.0


def test_a_conflicted_genome_gets_two_rows_that_disagree(tmp_path) -> None:
    spec = SimulationSpec(
        n_genomes=40, n_lineages=5, genome_length=4_000, conflicted_fraction=1.0, seed=7
    )
    simulate_collection(spec, tmp_path)
    phenotypes = pd.read_csv(tmp_path / "phenotypes.tsv", sep="\t", dtype={"genome_id": str})
    per_genome = phenotypes.groupby("genome_id")["resistant_phenotype"].nunique()
    assert (per_genome == 2).all()
    assert len(phenotypes) == 80


def test_the_contradiction_does_not_change_the_sequences(tmp_path) -> None:
    """The genomes are the same genomes; only their *record* is contradictory.

    If the second measurement perturbed the simulation's draws, the stratum
    would differ from the labelled set in its biology too, and nothing the run
    reported about the difference would mean anything.
    """
    clean = SimulationSpec(n_genomes=20, n_lineages=4, genome_length=3_000, seed=11)
    noisy = SimulationSpec(
        n_genomes=20, n_lineages=4, genome_length=3_000, conflicted_fraction=0.5, seed=11
    )
    simulate_collection(clean, tmp_path / "clean")
    simulate_collection(noisy, tmp_path / "noisy")
    for fasta in sorted((tmp_path / "clean" / "genomes").glob("*.fna")):
        other = tmp_path / "noisy" / "genomes" / fasta.name
        assert other.exists()
        assert fasta.read_text() == other.read_text()


# --- the stage-01 split -----------------------------------------------------


def run_stage(script: str, outdir: Path, extra: list[str] | None = None):
    return subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / script),
            "--config",
            str(REPO_ROOT / "config.test.yaml"),
            *(extra or ["--outdir", str(outdir)]),
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )


def test_stage_01_writes_an_empty_stratum_when_the_switch_is_off(tmp_path) -> None:
    """Empty, not absent: the workflow declares this file either way."""
    config = tmp_path / "config.off.yaml"
    config.write_text(
        f"extends: {REPO_ROOT / 'config.test.yaml'}\n"
        f"project:\n  workdir: {tmp_path / 'work'}\n"
        "data:\n  conflicted_stratum: false\n",
        encoding="utf-8",
    )
    out = tmp_path / "01_fetch"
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
    sample = out / "conflicted_sample.txt"
    assert sample.exists()
    assert sample.read_text().split() == []
    # And every conflicted genome is still recorded, stratum or no stratum.
    assert not pd.read_csv(out / "conflicted.tsv", sep="\t").empty


def test_the_sample_is_bounded_and_seeded(tmp_path) -> None:
    """The same config must carry the same genomes; 11,263 is not a download."""
    config = tmp_path / "config.capped.yaml"
    config.write_text(
        f"extends: {REPO_ROOT / 'config.test.yaml'}\n"
        f"project:\n  workdir: {tmp_path / 'work'}\n"
        "data:\n  conflicted_stratum: true\n  conflicted_max: 4\n",
        encoding="utf-8",
    )
    first, second = tmp_path / "a", tmp_path / "b"
    for out in (first, second):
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
    sampled = (first / "conflicted_sample.txt").read_text().split()
    assert len(sampled) == 4
    assert sampled == (second / "conflicted_sample.txt").read_text().split()
    labelled = pd.read_csv(first / "labels.tsv", sep="\t", dtype={"genome_id": str})
    assert set(sampled) & set(labelled["genome_id"]) == set()


# --- the run the test profile actually performs -----------------------------


WORK = REPO_ROOT / "work" / "test"
requires_run = pytest.mark.skipif(
    not (WORK / "04_model" / "stratum_predictions.tsv").exists(),
    reason="no test-profile run in work/test; run the pipeline first",
)


@requires_run
def test_the_stratum_never_enters_the_training_matrix() -> None:
    """The invariant the whole design exists to protect."""
    features = FeatureMatrix.load(WORK / "03_features" / "features.npz")
    stratum_ids = set((WORK / "01_fetch" / "conflicted_pass.txt").read_text().split())
    assert stratum_ids
    assert stratum_ids & set(features.genome_ids) == set()
    labelled = set((WORK / "01_fetch" / "genomes_pass.txt").read_text().split())
    assert stratum_ids & labelled == set()


@requires_run
def test_the_stratum_is_annotated_by_the_same_rule_as_the_rest() -> None:
    """Separation downstream, not upstream: the hits must be built identically."""
    hits = pd.read_csv(
        WORK / "02_annotate" / "amr_hits.tsv", sep="\t", dtype={"genome_id": str}
    )
    stratum_ids = set((WORK / "01_fetch" / "conflicted_pass.txt").read_text().split())
    for genome_id in stratum_ids:
        assert (WORK / "02_annotate" / "hits" / f"{genome_id}.tsv").exists()
    assert stratum_ids & set(hits["genome_id"]) or hits.empty


@requires_run
def test_prevalence_still_divides_by_the_labelled_collection() -> None:
    """With the stratum annotated too, a careless numerator exceeds 1."""
    prevalence = pd.read_csv(WORK / "02_annotate" / "gene_prevalence.tsv", sep="\t")
    if not prevalence.empty:
        assert prevalence["prevalence"].max() <= 1.0


@requires_run
def test_the_scored_matrix_carries_the_trained_columns_in_order() -> None:
    trained = FeatureMatrix.load(WORK / "03_features" / "features.npz")
    stratum = FeatureMatrix.load(WORK / "03_features" / "stratum_features.npz")
    assert list(stratum.feature_names) == list(trained.feature_names)


@requires_run
def test_every_scored_genome_passed_the_same_qc() -> None:
    qc = pd.read_csv(WORK / "01_fetch" / "qc.tsv", sep="\t", dtype={"genome_id": str})
    assert "stratum" in qc.columns
    scored = set(
        pd.read_csv(
            WORK / "04_model" / "stratum_predictions.tsv", sep="\t", dtype={"genome_id": str}
        )["genome_id"]
    )
    passing = set(qc.loc[qc["qc_pass"], "genome_id"])
    assert scored <= passing


@requires_run
def test_the_predictions_say_what_they_cannot_say() -> None:
    """No label, so no metric — the table must carry none."""
    table = pd.read_csv(
        WORK / "04_model" / "stratum_predictions.tsv", sep="\t", dtype={"genome_id": str}
    )
    assert "y_true" not in table.columns
    assert "label" not in table.columns
    assert table["probability"].between(0.0, 1.0).all()
    summary = json.loads((WORK / "04_model" / "stratum_summary.json").read_text())
    assert summary["genomes"] == len(table)
    assert "auroc" not in summary


@requires_run
def test_the_report_names_the_section_a_prediction() -> None:
    """A reader who skims only this section must still see which it is."""
    reports = sorted((REPO_ROOT / "results" / "test").glob("*/report.md"))
    assert reports, "no report written"
    text = reports[-1].read_text(encoding="utf-8")
    assert "Prediction stratum" in text
    assert "a prediction, not a measurement" in text


# --- the headline claim, run rather than asserted ---------------------------


def _amr_only_layout(root: Path, extra_rows: list[dict]) -> Path:
    """A minimal stage layout whose matrix is built from hit tables alone."""
    fetch = root / "01_fetch"
    annotate = root / "02_annotate"
    for directory in (fetch, annotate, root / "03_features"):
        directory.mkdir(parents=True, exist_ok=True)
    labelled = ["g1", "g2", "g3"]
    (fetch / "genomes_pass.txt").write_text("\n".join(labelled) + "\n", encoding="utf-8")
    rows = [
        {"genome_id": "g1", "gene_symbol": "gyrA_S83L", "tool": "t", "coverage": 1.0},
        {"genome_id": "g2", "gene_symbol": "qnrS1", "tool": "t", "coverage": 1.0},
        {"genome_id": "g3", "gene_symbol": "qnrS1", "tool": "t", "coverage": 1.0},
    ]
    pd.DataFrame(rows + extra_rows).to_csv(
        annotate / "amr_hits.tsv", sep="\t", index=False
    )
    config = root / "config.yaml"
    config.write_text(
        f"extends: {REPO_ROOT / 'config.test.yaml'}\n"
        f"project:\n  workdir: {root}\n"
        "features:\n  types: [amr_gene]\n",
        encoding="utf-8",
    )
    return config


def test_a_stratum_genome_cannot_add_a_column_to_the_training_matrix(tmp_path) -> None:
    """The claim the whole separation rests on, executed.

    `hits_to_matrix` takes its columns from every row it is handed while taking
    its rows from the genome list, so an unlabelled genome carrying a gene no
    labelled genome has would have added an all-zero column — a feature invented
    by a genome that is not allowed to invent features. The two runs below
    differ only in whether `amr_hits.tsv` carries such a genome, and their
    matrices must be identical.
    """
    clean = _amr_only_layout(tmp_path / "clean", [])
    withstratum = _amr_only_layout(
        tmp_path / "with_stratum",
        [
            {
                "genome_id": "s1",
                "gene_symbol": "blaNDM-1",
                "tool": "t",
                "coverage": 1.0,
            }
        ],
    )
    for config in (clean, withstratum):
        result = subprocess.run(
            [
                sys.executable,
                str(REPO_ROOT / "03_features" / "build_matrices.py"),
                "--config",
                str(config),
            ],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0, result.stderr

    a = FeatureMatrix.load(tmp_path / "clean" / "03_features" / "features.npz")
    b = FeatureMatrix.load(tmp_path / "with_stratum" / "03_features" / "features.npz")
    assert a.feature_names == b.feature_names
    assert "amr_gene:blaNDM-1" not in b.feature_names
    assert a.genome_ids == b.genome_ids
    assert (a.matrix != b.matrix).nnz == 0
