"""The TB run profile, and the cross-key invariants that make it mean what it says.

A species config is prose plus about twenty keys, and the keys interact in ways
no single-key check catches. Every assertion here is one that, if it broke,
would leave the file reading exactly as it does now while the run it describes
quietly became a different run.

Four of them are general enough to hold for every species profile and are
checked across all of them; the rest are measurements specific to
*M. tuberculosis*, sourced in `etiket-kalitesi-tb.md` Ek 4 and
`scripts/tb-labels/`.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from amrml.config import load_config  # noqa: E402

TB_CONFIG = REPO_ROOT / "config.tuberculosis.yaml"


def species_configs():
    """Every real species profile; the test profile is simulated and exempt."""
    return [
        path
        for path in sorted(REPO_ROOT.glob("config.*.yaml"))
        if path.name != "config.test.yaml"
    ]


@pytest.fixture(scope="module")
def tb():
    return load_config(TB_CONFIG)


# --------------------------------------------------------------------------- #
# Invariants that hold for every species profile
# --------------------------------------------------------------------------- #

# Assembly-length measurements, archived per run by `scripts/assembly_lengths.py`.
# Hard-coded medians used to live in this file; they said "measured" without
# saying from what, and drifted from the runs by a few kilobases. The numbers now
# come from the run's own QC table, committed beside its other figures, so the
# claim and its source move together.
LENGTH_SUMMARIES = {
    "config.aureus.yaml": "aureus-figures",
    "config.pseudomonas.yaml": "pseudomonas-figures",
    "config.tuberculosis.yaml": "tuberculosis-figures",
}


def _archived_lengths(path: Path) -> dict | None:
    """The archived length summary for a profile, or None where none was kept.

    Four profiles have none: `config.ecoli.yaml` and the two *K. pneumoniae*
    pilots predate the measurement and their working directories no longer
    exist, so their QC windows are unchecked. That is a real gap and it is left
    visible as a skip rather than filled from a reference genome, which would
    answer a different question than the one this check asks.
    """
    figures = LENGTH_SUMMARIES.get(path.name)
    if figures is None:
        return None
    summary = REPO_ROOT / "docs" / figures / "assembly_length.summary.json"
    if not summary.exists():
        return None
    entries = json.loads(summary.read_text(encoding="utf-8"))
    assert len(entries) == 1, f"{summary} holds {len(entries)} species, expected one"
    return next(iter(entries.values()))


@pytest.mark.parametrize("path", species_configs(), ids=lambda p: p.name)
def test_the_ablation_never_removes_the_determinant_it_is_measured_against(path):
    """Ablating the cause measures nothing; it was the point of the arm."""
    config = load_config(path)
    known = {gene.lower() for gene in (config.get("interpret.known_genes") or [])}
    ablated = {gene.lower() for gene in (config.get("interpret.ablation.gene_prefixes") or [])}
    overlap = known & ablated
    assert not overlap, f"{path.name} ablates its own known_genes: {sorted(overlap)}"


@pytest.mark.parametrize("path", species_configs(), ids=lambda p: p.name)
def test_grouping_by_lineage_requires_the_tool_that_calls_lineages(path):
    """Only TB-Profiler writes stage 02's lineage.tsv."""
    config = load_config(path)
    if config.get("population.cluster_source", "mash") != "lineage":
        pytest.skip("groups come from mash")
    assert config.get("annotate.amr.tool") == "tbprofiler", (
        f"{path.name} groups folds by lineage but configures "
        f"{config.get('annotate.amr.tool')!r}, which writes no lineage call"
    )


@pytest.mark.parametrize("path", species_configs(), ids=lambda p: p.name)
def test_no_burden_group_names_a_single_gene(path):
    """A one-gene group duplicates that gene's own burden column by construction.

    Run four watched `qrdr>=1` dropped from the matrix for exactly duplicating
    `gyrA>=1` after its group collapsed. A group written with one gene is that
    outcome chosen on purpose.
    """
    config = load_config(path)
    groups = config.get("features.mutation_burden.groups") or {}
    singles = {name: genes for name, genes in groups.items() if len(genes) < 2}
    assert not singles, f"{path.name} has single-gene burden group(s): {singles}"


@pytest.mark.parametrize("path", species_configs(), ids=lambda p: p.name)
def test_the_qc_window_admits_the_species_it_names(path):
    """The 4.5 Mb floor inherited from the pilot rejects both TB and S. aureus."""
    config = load_config(path)
    low = config.get("qc.min_genome_length")
    high = config.get("qc.max_genome_length")
    if low is None or high is None:
        pytest.skip("no explicit window")
    assert low < high, f"{path.name} has an empty QC length window"

    measured = _archived_lengths(path)
    if measured is None:
        pytest.skip(
            "no archived assembly-length measurement for this species; the run's "
            "working directory is gone, so one cannot be produced now"
        )

    median = measured["passed_median"]
    assert low <= median <= high, (
        f"{path.name} would reject its own species: median {median} is outside "
        f"[{low}, {high}]"
    )
    # The whole passing distribution, not only its middle. A window can sit over
    # the median and still clip the species at one end, which is the failure this
    # check is really for: it would drop the largest or smallest assemblies
    # silently, and QC reports a count of rejections, never a reason to doubt the
    # threshold itself.
    assert low <= measured["passed_min"], (
        f"{path.name} clips the short tail: {measured['passed_min']} < {low}"
    )
    assert measured["passed_max"] <= high, (
        f"{path.name} clips the long tail: {measured['passed_max']} > {high}"
    )
    assert measured["qc_window"] == {"min": low, "max": high}, (
        f"{path.name}'s window has changed since the measurement was archived"
    )


# --------------------------------------------------------------------------- #
# M. tuberculosis specifics
# --------------------------------------------------------------------------- #

def test_the_baseline_token_only_works_while_other_variants_are_off(tb):
    """The single most load-bearing pair of keys in the file.

    ``known_gene_baseline`` matches by substring, so the token ``rpoB`` matches
    every ``rpoB_<change>`` column. With ``dr_variants`` alone that is the
    catalogue's rifampicin set and rpoB is carried by 31.0% of genomes. With
    ``other_variants`` on it becomes any rpoB variation at all, carried by 71.0%,
    and the baseline turns into the acrF-in-96%-of-E.-coli error on a new
    species. Measured on the 300-genome sample.
    """
    assert tb.get("annotate.amr.tbprofiler_other_variants") is False
    known = tb.get("interpret.known_genes")
    assert known == ["rpoB"], "the baseline is one token; see the file's header"


def test_the_burden_groups_name_only_genes_this_species_has(tb):
    """*M. tuberculosis* has no topoisomerase IV.

    parC and parE appear zero times in the sample's 551 dr_variant rows and zero
    times in all 15,790 rows with ``other_variants`` included. Inheriting the
    Gram-negative ``qrdr`` group unchanged would name two genes the database
    never emits for this species -- run four's error, a run early.
    """
    groups = tb.get("features.mutation_burden.groups") or {}
    named = {gene.lower() for genes in groups.values() for gene in genes}
    assert "parc" not in named
    assert "pare" not in named
    assert groups.get("qrdr") == ["gyrA", "gyrB"]


def test_the_compensatory_genes_are_absent_from_the_matrix_and_the_baseline(tb):
    """rpoA/rpoC confer nothing and are uncurated; both facts are load-bearing."""
    groups = tb.get("features.mutation_burden.groups") or {}
    named = {gene.lower() for genes in groups.values() for gene in genes}
    assert not {"rpoa", "rpoc"} & named
    known = {gene.lower() for gene in tb.get("interpret.known_genes")}
    assert not {"rpoa", "rpoc"} & known


def test_the_ablation_targets_co_resistance_and_nothing_curated_for_rifampin(tb):
    """Every ablated gene confers resistance to a different drug."""
    prefixes = tb.get("interpret.ablation.gene_prefixes")
    assert prefixes == ["katG", "inhA", "embB", "pncA", "rpsL", "rrs"]
    assert "rpoB" not in prefixes
    # The group must be listed alongside the genes, or the group column survives
    # the ablation. Run four lost 7 of 21 features to exactly this.
    groups = tb.get("interpret.ablation.burden_groups")
    assert "coresistance" in groups
    for gene in prefixes:
        assert gene in groups, f"{gene} ablated as a prefix but not as a burden"


def test_the_qc_ceiling_rejects_the_contaminated_mixtures(tb):
    """The two no-call genomes in the sample were 12.2 Mb and 7.7 Mb."""
    high = tb.get("qc.max_genome_length")
    assert high < 7_660_670, "the 7.7 Mb mixture would survive the ceiling"
    assert high < 12_231_554
    low = tb.get("qc.min_genome_length")
    assert low < 3_888_329, "p1 of the labelled collection must survive the floor"


def test_the_drug_is_named_as_the_phenotype_source_names_it(tb):
    """BV-BRC says rifampin; `rifampicin` returns 0 rows there."""
    from amrml.drugs import canonical_drug, same_drug

    antibiotic = tb.get("data.antibiotic")
    assert antibiotic == "rifampin"
    assert canonical_drug(antibiotic) == "rifampin"
    # Either spelling must reach the same place, since TB-Profiler says the other.
    assert same_drug("rifampicin", antibiotic)


def test_the_lineage_settings_match_what_was_measured(tb):
    assert tb.get("population.cluster_source") == "lineage"
    assert tb.get("population.lineage_depth") == 2
    allowed = tb.get("population.lineage_max_unassigned")
    assert allowed is not None
    assert allowed >= 2 / 300, "the measured no-call rate must clear the check"


def test_the_taxon_is_the_one_the_measurements_were_made_on(tb):
    assert tb.get("data.taxon_id") == 1773
    assert tb.get("data.species") == "Mycobacterium tuberculosis"


def test_the_collection_size_matches_the_other_runs(tb):
    """500 genomes, as in all four completed runs, so the numbers compare."""
    assert tb.get("data.max_genomes") == 500
    assert tb.get("data.min_per_class") == 50
