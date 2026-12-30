"""Markdown table rendering in the report.

Both cases here were found by reading a generated report, not by a failing
assertion: the numbers were right and the page still looked wrong.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from amrml.report import _importance_columns, _table


def test_integer_columns_render_without_decimals() -> None:
    frame = pd.DataFrame(
        {"cluster": [71, 68], "genomes": [107, 73], "resistance_rate": [0.636, 1.0]}
    )

    rendered = _table(frame)

    cells = [cell.strip() for cell in rendered.splitlines()[2].split("|")]

    assert cells[1:4] == ["71", "107", "0.6360"]


def test_maps_to_is_dropped_when_nothing_was_mapped() -> None:
    importance = pd.DataFrame(
        {
            "feature": ["amr_gene:parC_S80I"],
            "importance": [3.42],
            "direction": ["resistance"],
            "maps_to": [np.nan],
        }
    )

    columns = list(_importance_columns(importance).columns)

    assert columns == ["feature", "importance", "direction"]
    assert "nan" not in _table(_importance_columns(importance))


def test_maps_to_is_kept_when_a_reference_was_configured() -> None:
    importance = pd.DataFrame(
        {
            "feature": ["unitig:ACGT"],
            "importance": [1.0],
            "direction": ["resistance"],
            "maps_to": ["gyrA"],
        }
    )

    assert "maps_to" in _importance_columns(importance).columns


def test_a_genome_id_is_not_rounded_into_another_genome_id() -> None:
    """Found in the TB run's report, where two genomes printed as one id.

    `genome_id` is a string, and these are not numbers — `1773.4141` is a BV-BRC
    accession, not a quantity. tabulate parses any column that *looks* numeric
    and then applies the column's float format, so `1773.41410` and
    `1773.4141` both rendered as `1773.4141` and a reader could not look either
    of them up. The stratum table printed the same id twice with different
    probabilities, which is how it was noticed.
    """
    frame = pd.DataFrame(
        {
            "genome_id": ["1773.4141", "1773.41410", "1773.39519"],
            "probability": [1.0, 0.5, 0.0],
        }
    )

    rendered = _table(frame)

    for genome_id in frame["genome_id"]:
        assert genome_id in rendered
    ids = [line.split("|")[1].strip() for line in rendered.splitlines()[2:5]]
    assert len(set(ids)) == 3


def test_a_missing_string_cell_renders_blank_rather_than_nan() -> None:
    """`dropna(axis=1)` only removes a column that is empty the whole way down.

    One recorded method among four hundred blanks keeps the column, and the
    blanks then printed as `nan` — which in a table of laboratory methods reads
    as a method that failed rather than one that was never recorded.
    """
    frame = pd.DataFrame(
        {"genome_id": ["1773.1", "1773.2"], "methods": ["MIC", None]}
    )

    rendered = _table(frame)

    assert "nan" not in rendered
