"""The curated-mechanism metric, and the failure that forced its redesign.

Run five ranked ``rpoB`` first and second out of 320 features, with 89.6% of
the model's importance mass behind it, and reported a curated fraction of 0.06.
Run four failed the same metric from the other side, with a curated list too
short for the threshold to be reachable.  The count was never wrong
arithmetically; it was measuring the size of an arbitrary window.  These tests
pin the measurements that replaced it, and the shape of the run that exposed
the problem.
"""

from __future__ import annotations

import pandas as pd

from amrml.interpret import concordance_with_known, rank_known_mechanisms
from amrml.report import (
    _concordance_caveat,
    _recovered_determinants_line,
    _unexplained_preamble,
)


def _frame(rows: list[tuple[str, float]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["feature", "importance"])


def _run_five_shape() -> pd.DataFrame:
    """One determinant carrying the signal, then a long tail of exact zeros."""
    rows = [
        ("mut_burden:rpoB>=1", 0.1175),
        ("amr_gene:rpoB_S450L", 0.0200),
        ("amr_gene:embB_M306I", 0.0118),
    ]
    rows += [(f"amr_gene:filler_{i}", 0.0) for i in range(47)]
    return _frame(rows)


def test_a_determinant_at_rank_one_is_not_reported_as_six_percent():
    """The defect, stated as an assertion.

    The same frame that makes the old fraction low must make the rank and the
    share high.  If these ever move together, the redesign has been undone.
    """
    frame = _run_five_shape()
    result = concordance_with_known(frame, ["rpoB"], top_n=50, importance=frame)

    assert result["known_mechanism_fraction"] < 0.10
    assert result["known_mechanism_best_rank"] == 1
    assert result["known_mechanism_ranks"] == [1, 2]
    assert result["known_mechanism_importance_share"] > 0.89
    assert result["top_feature_is_known_mechanism"] is True


def test_zero_importance_rows_do_not_enter_the_denominator_of_the_share():
    """Padding the tail with zeros must not move the share at all."""
    lean = _frame([("amr_gene:rpoB_S450L", 0.5), ("amr_gene:other", 0.5)])
    padded = _frame(
        [("amr_gene:rpoB_S450L", 0.5), ("amr_gene:other", 0.5)]
        + [(f"amr_gene:filler_{i}", 0.0) for i in range(500)]
    )

    assert rank_known_mechanisms(lean, ["rpoB"])[
        "known_mechanism_importance_share"
    ] == rank_known_mechanisms(padded, ["rpoB"])["known_mechanism_importance_share"]
    assert rank_known_mechanisms(padded, ["rpoB"])["signal_features"] == 2
    assert rank_known_mechanisms(padded, ["rpoB"])["scored_features"] == 502


def test_negative_importance_is_clipped_rather_than_subtracted():
    """A feature the model did better without is noise, not inverted signal.

    Left signed, a noise feature would shrink the denominator and inflate the
    curated share past what the model earned.
    """
    frame = _frame(
        [("amr_gene:rpoB_S450L", 0.6), ("amr_gene:noise", -0.4), ("amr_gene:x", 0.4)]
    )
    result = rank_known_mechanisms(frame, ["rpoB"])

    # 0.6 / (0.6 + 0.4) with the negative clipped; 0.6 / 0.6 if subtracted.
    assert result["known_mechanism_importance_share"] == 0.6
    assert result["signal_features"] == 2


def test_an_unranked_feature_is_ranked_by_importance_not_row_order():
    """The frame must not be trusted to arrive sorted."""
    frame = _frame(
        [("amr_gene:other", 0.9), ("amr_gene:rpoB_S450L", 0.95), ("amr_gene:z", 0.1)]
    )
    result = rank_known_mechanisms(frame, ["rpoB"])

    assert result["known_mechanism_best_rank"] == 1
    assert result["top_feature"] == "amr_gene:rpoB_S450L"


def test_a_curated_gene_the_model_never_used_has_no_rank_and_a_zero_share():
    """Absence must read as absence, not as rank 1 of nothing.

    The share is a real 0.0 — none of the mass is curated — but there is no
    rank to report, and reporting the last rank would read as agreement.
    """
    frame = _frame([("amr_gene:other", 0.5), ("amr_gene:x", 0.5)])
    result = rank_known_mechanisms(frame, ["rpoB"])

    assert result["known_mechanism_best_rank"] is None
    assert result["known_mechanism_ranks"] == []
    assert result["known_mechanism_importance_share"] == 0.0
    assert result["known_mechanism_signal_features"] == 0


def test_a_curated_gene_with_only_zero_importance_is_not_given_a_rank():
    """Present in the matrix and unused by the model is not agreement."""
    frame = _frame([("amr_gene:other", 0.5), ("amr_gene:rpoB_S450L", 0.0)])
    result = rank_known_mechanisms(frame, ["rpoB"])

    assert result["known_mechanism_candidates"] == 1
    assert result["known_mechanism_signal_features"] == 0
    assert result["known_mechanism_best_rank"] is None


def test_the_reported_basis_says_whether_the_whole_model_was_ranked():
    """A share over a truncated window is labelled as such, never as global."""
    frame = _run_five_shape()
    whole = concordance_with_known(frame, ["rpoB"], top_n=3, importance=frame)
    window = concordance_with_known(frame.head(3), ["rpoB"], top_n=3)

    assert whole["ranking_basis"] == "all_scored_features"
    assert window["ranking_basis"] == "top_3"
    assert whole["scored_features"] == 50
    assert window["scored_features"] == 3


def test_the_mapping_widens_the_match_where_the_name_alone_would_miss():
    """A sequence feature matches through ``maps_to``, not through its name."""
    frame = _frame([("kmer:ACGTACGT", 0.8), ("kmer:TTTT", 0.2)])
    mapped = frame.assign(maps_to=["rpoB", ""])

    by_name = rank_known_mechanisms(frame, ["rpoB"])
    with_mapping = rank_known_mechanisms(frame, ["rpoB"], mapped=mapped)

    assert by_name["known_mechanism_best_rank"] is None
    assert with_mapping["known_mechanism_best_rank"] == 1
    assert with_mapping["known_mechanism_importance_share"] == 0.8


def test_the_caveat_names_the_zero_padding_when_the_window_is_mostly_empty():
    frame = _run_five_shape()
    result = concordance_with_known(frame, ["rpoB"], top_n=50, importance=frame)
    sentence = _concordance_caveat(result)

    assert "rank 1 of 50" in sentence
    assert "importance 0.0" in sentence
    assert "not the model" in sentence
    assert "fraction above" in sentence


def test_the_caveat_says_plainly_when_no_curated_feature_was_used():
    frame = _frame([("amr_gene:other", 1.0)])
    result = concordance_with_known(frame, ["rpoB"], top_n=50, importance=frame)

    assert "undefined" in _concordance_caveat(result)


def test_an_unmapped_run_does_not_claim_that_nothing_was_recovered():
    """The second presentation defect, stated as an assertion.

    Every run in this project configures no reference FASTA, so `maps_to` is
    empty on every row and `recovered_genes` is empty with it. The old line
    printed that as ``Recovered determinants: `none` `` immediately under a
    nonzero count of features matching a known mechanism, which reads as the
    model having found nothing.
    """
    frame = _run_five_shape()
    result = concordance_with_known(
        frame, ["rpoB"], top_n=50, importance=frame, reference_mapped=False
    )
    line = _recovered_determinants_line(result)

    assert result["recovered_genes"] == []
    assert result["known_mechanism_features"] > 0
    assert "not measured" in line
    assert "the question was not asked" in line
    assert "`none`" not in line


def test_an_unmapped_run_still_reports_what_the_name_test_found():
    """The weaker claim is worth printing, and worth labelling as weaker."""
    frame = _run_five_shape()
    result = concordance_with_known(
        frame, ["rpoB", "katG"], top_n=50, importance=frame, reference_mapped=False
    )

    assert result["matched_genes_by_name"] == ["rpoB"]
    line = _recovered_determinants_line(result)
    assert "`rpoB`" in line
    assert "weaker claim" in line


def test_a_mapped_run_that_recovered_nothing_says_so_plainly():
    """Aligned and found nothing is a real result and must not be softened."""
    frame = _frame([("kmer:ACGT", 0.9), ("kmer:TTTT", 0.1)])
    mapped = frame.assign(maps_to=["gyrA", ""])
    result = concordance_with_known(
        mapped, ["rpoB"], top_n=50, importance=frame, reference_mapped=True
    )
    line = _recovered_determinants_line(result)

    assert result["recovered_genes"] == []
    assert "none." in line
    assert "aligned against the configured reference" in line
    assert "not measured" not in line


def test_a_run_that_recovered_genes_lists_them():
    """`recovered_genes` comes from `maps_to`, so the frame must carry it."""
    frame = _frame([("kmer:ACGT", 0.9), ("kmer:TTTT", 0.1)])
    mapped = frame.assign(maps_to=["rpoB", ""])
    result = concordance_with_known(
        mapped, ["rpoB"], top_n=50, importance=frame, reference_mapped=True
    )

    assert result["recovered_genes"] == ["rpoB"]
    assert _recovered_determinants_line(result) == "Recovered determinants: `rpoB`"


def test_a_run_predating_the_flag_is_not_read_either_way():
    """The archived runs have no `reference_mapped` key; say so, do not guess."""
    result = {"recovered_genes": [], "known_mechanism_features": 3}

    line = _recovered_determinants_line(result)
    assert "cannot be read either way" in line
    assert "none." not in line


def test_the_unexplained_list_is_not_called_a_mapping_when_nothing_was_mapped():
    """The same conflation, one paragraph further down.

    Without a reference the "unexplained" list is everything whose name carries
    no curated symbol. Calling that "maps to nothing known" invites a hunt for
    novelty that was never ruled out.
    """
    unmapped = _unexplained_preamble({"reference_mapped": False})
    mapped = _unexplained_preamble({"reference_mapped": True})

    assert "name test and not a mapping" in unmapped
    assert "map to nothing known" not in unmapped
    assert "map to nothing known" in mapped


def test_the_unexplained_preamble_defaults_to_the_weaker_claim():
    """A run with no flag must not be described as having been mapped."""
    assert "name test and not a mapping" in _unexplained_preamble({})
