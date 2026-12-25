"""Drug-name reconciliation: what it must join, and what it must never join.

Half of these tests exist to stop a future convenience. Reconciling
``rifampicin`` with ``rifampin`` is obviously right and takes one table entry;
the temptation afterwards is to generalise — strip punctuation, match prefixes,
reach for fuzzy string distance — and every one of those merges drugs that are
not the same drug.

The counts quoted below were measured against the live BV-BRC API on
2026-12-26 for ``taxon_id 1773``. They are what makes the danger concrete: a
wrong merge does not raise, it relabels genomes, and the only symptom is a
slightly wrong AUROC.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from amrml.bvbrc import _antibiotic_rql_value, harmonise_phenotypes  # noqa: E402
from amrml.drugs import (  # noqa: E402
    DISTINCT_DRUGS,
    canonical_drug,
    compare_vocabularies,
    normalise_drug_name,
    resolve_synonyms,
    same_drug,
)

# TB-Profiler's own 21, read from `drug_resistance_interpretation` in real
# 7.0.1 output.
TBPROFILER_DRUGS = [
    "amikacin", "bedaquiline", "capreomycin", "clofazimine", "cycloserine",
    "delamanid", "ethambutol", "ethionamide", "isoniazid", "kanamycin",
    "levofloxacin", "linezolid", "moxifloxacin", "para-aminosalicylic_acid",
    "pretomanid", "prothionamide", "pyrazinamide", "rifampicin", "rifapentine",
    "streptomycin", "terizidone",
]

# The BV-BRC phenotype vocabulary for the same taxon, as measured.
BVBRC_DRUGS = [
    "amikacin", "amoxicillin", "bedaquiline", "capreomycin", "ciprofloxacin",
    "clofazimine", "cycloserine", "delamanid", "ethambutol", "ethionamide",
    "isoniazid", "kanamycin", "levofloxacin", "linezolid", "moxifloxacin",
    "ofloxacin", "para-aminosalicylic acid", "pretomanid", "prothionamide",
    "pyrazinamide", "rifabutin", "rifampin", "streptomycin",
]


# --------------------------------------------------------------------------- #
# What must join
# --------------------------------------------------------------------------- #


def test_the_pair_this_module_exists_for() -> None:
    """`rifampicin` matches 0 BV-BRC rows; `rifampin` matches 151,630."""
    assert same_drug("rifampicin", "rifampin")
    assert canonical_drug("rifampicin") == "rifampin"
    # The canonical form is BV-BRC's, because the labels arrive in it.
    assert canonical_drug("rifampin") == "rifampin"


def test_formatting_differences_need_no_table_entry() -> None:
    """TB-Profiler writes an underscore where BV-BRC stores a space."""
    assert same_drug("para-aminosalicylic_acid", "para-aminosalicylic acid")
    assert normalise_drug_name("para-aminosalicylic_acid") == "para-aminosalicylic acid"
    assert normalise_drug_name("  RIFAMPIN  ") == "rifampin"
    assert normalise_drug_name("rifampin\tacid") == "rifampin acid"


def test_hyphens_are_left_alone() -> None:
    """Dropping a hyphen would be a spelling claim, not a formatting one.

    `para-amino...` versus `paraamino...` needs evidence and a table entry, not
    a regex that happens to make two strings equal.
    """
    assert normalise_drug_name("para-aminosalicylic acid") == "para-aminosalicylic acid"
    assert not same_drug("para-aminosalicylic acid", "paraaminosalicylic acid")


# --------------------------------------------------------------------------- #
# What must never join
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("left,right", DISTINCT_DRUGS)
def test_different_molecules_stay_different(left: str, right: str) -> None:
    assert not same_drug(left, right), f"{left} and {right} are not one drug"


def test_the_rifamycins_are_not_one_drug() -> None:
    """The most likely wrong merge, and the most expensive.

    `rifabutin` carries 100,782 phenotype rows of its own for this taxon. Any
    prefix or substring rule over `rifamp`/`rifa` sweeps it in, and a TB run on
    rifampin would then train on another drug's labels.
    """
    for other in ("rifabutin", "rifapentine"):
        assert not same_drug("rifampin", other)
        assert canonical_drug(other) == other


def test_the_fluoroquinolones_are_not_one_drug() -> None:
    """`ofloxacin` has 82,312 rows here and TB-Profiler does not report it.

    The gap is real and must stay visible: it is not closed by pretending
    levofloxacin is the same drug.
    """
    assert not same_drug("ofloxacin", "levofloxacin")
    assert "ofloxacin" in canonical_drug("levofloxacin")  # the trap, spelled out
    assert canonical_drug("ofloxacin") != canonical_drug("levofloxacin")


def test_an_unmapped_name_is_returned_not_guessed() -> None:
    for unknown in ("bedaquiline", "pretomanid", "a drug nobody has named"):
        assert canonical_drug(unknown) == normalise_drug_name(unknown)


def test_a_name_cannot_be_two_drugs() -> None:
    with pytest.raises(ValueError, match="cannot be two drugs"):
        resolve_synonyms({"rifampin": ["rifamycin"], "rifabutin": ["rifamycin"]})


# --------------------------------------------------------------------------- #
# Comparing the two vocabularies
# --------------------------------------------------------------------------- #


def test_the_measured_vocabularies_reconcile_as_measured() -> None:
    """Pins the four real mismatches, so a table edit cannot quietly move them.

    Two are spelling and are now joined; two are genuine absence and must stay
    absent. Conflating those two kinds is the mistake this whole module guards.
    """
    result = compare_vocabularies(TBPROFILER_DRUGS, BVBRC_DRUGS)

    # Spelling, now reconciled: both would otherwise show up as "only".
    assert "rifampin" in result["matched"]
    assert "para-aminosalicylic acid" in result["matched"]

    # Genuine absence: TB-Profiler interprets them, BV-BRC has no phenotypes.
    assert result["left_only"] == ["rifapentine", "terizidone"]

    # Genuine absence the other way: phenotyped, but not interpreted.
    assert result["right_only"] == [
        "amoxicillin",
        "ciprofloxacin",
        "ofloxacin",
        "rifabutin",
    ]


def test_configured_synonyms_extend_the_built_in_table() -> None:
    merged = resolve_synonyms({"capreomycin": ["capreomycin sulfate"]})
    assert same_drug("capreomycin sulfate", "capreomycin", merged)
    # and the built-in entries survive the merge
    assert same_drug("rifampicin", "rifampin", merged)


def test_a_configured_entry_can_narrow_the_table() -> None:
    """A run may decide a built-in mapping does not hold for its data."""
    merged = resolve_synonyms({"rifampin": []})
    assert not same_drug("rifampicin", "rifampin", merged)


# --------------------------------------------------------------------------- #
# Where it is applied
# --------------------------------------------------------------------------- #


def test_labels_are_found_under_either_spelling() -> None:
    """A config naming `rifampicin` must still find `rifampin` rows.

    Before this, the filter was string equality and the run would have come
    back with an empty label set and no error.
    """
    frame = pd.DataFrame(
        {
            "genome_id": ["g1", "g2", "g3"],
            "antibiotic": ["rifampin", "rifampin", "rifabutin"],
            "resistant_phenotype": ["Resistant", "Susceptible", "Resistant"],
        }
    )
    labels = harmonise_phenotypes(frame, "rifampicin")
    assert list(labels["genome_id"]) == ["g1", "g2"]
    # Written under one vocabulary, whatever the config said.
    assert set(labels["antibiotic"]) == {"rifampin"}
    # And the other rifamycin is not swept in.
    assert "g3" not in set(labels["genome_id"])


def test_a_multi_word_name_is_queried_as_a_wildcard() -> None:
    """`eq(antibiotic,<name with a space>)` matches nothing, silently.

    Measured: the exact query returns 0 rows where the wildcard returns 91,318,
    and the stored value is plain ASCII. Single-word names keep the exact
    query, since a wildcard there would over-match into other drugs.
    """
    assert _antibiotic_rql_value("rifampin") == "rifampin"
    assert _antibiotic_rql_value("ofloxacin") == "ofloxacin"
    assert _antibiotic_rql_value("para-aminosalicylic acid") == "*para-aminosalicylic*"
