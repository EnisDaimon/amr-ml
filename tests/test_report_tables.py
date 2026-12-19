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
