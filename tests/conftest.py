"""Shared fixtures.

The simulated collection is built once per session: it is the input to most
tests and regenerating it per test would dominate the suite's runtime.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from amrml.bvbrc import harmonise_phenotypes  # noqa: E402
from amrml.simulate import SimulationSpec, simulate_collection  # noqa: E402


def pytest_configure(config: pytest.Config) -> None:
    config.addinivalue_line("markers", "slow: takes more than a few seconds")


@pytest.fixture(scope="session")
def repo_root() -> Path:
    return REPO_ROOT


@pytest.fixture(scope="session")
def small_spec() -> SimulationSpec:
    """A collection big enough to cluster, small enough to build in a second."""
    return SimulationSpec(
        n_genomes=40,
        n_lineages=6,
        genome_length=6_000,
        n_contigs=2,
        marker_length=200,
        n_accessory_genes=12,
        seed=7,
    )


@pytest.fixture(scope="session")
def collection(tmp_path_factory: pytest.TempPathFactory, small_spec: SimulationSpec) -> dict:
    """Simulate once and hand every test the paths and ground truth."""
    outdir = tmp_path_factory.mktemp("collection")
    truth = simulate_collection(small_spec, outdir)
    genomes = pd.read_csv(outdir / "genomes.tsv", sep="\t", dtype={"genome_id": str})
    phenotypes = pd.read_csv(outdir / "phenotypes.tsv", sep="\t", dtype={"genome_id": str})
    labels = harmonise_phenotypes(phenotypes, small_spec.antibiotic)
    return {
        "dir": outdir,
        "spec": small_spec,
        "truth": truth,
        "genomes": genomes,
        "labels": labels.set_index("genome_id")["label"],
        "fasta_paths": {
            genome_id: outdir / "genomes" / f"{genome_id}.fna"
            for genome_id in genomes["genome_id"]
        },
        "amr_reference": outdir / "reference" / "amr_markers.fasta",
        "accessory_reference": outdir / "reference" / "accessory_markers.fasta",
    }
