"""Metrics, with attention to the two error rates clinical labs report."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from amrml.evaluate import binary_metrics, optimism_gap
from amrml.models import known_gene_baseline, majority_baseline


def test_perfect_and_inverted_scores():
    y = np.array([0, 0, 1, 1])
    assert binary_metrics(y, np.array([0.1, 0.2, 0.8, 0.9]))["auroc"] == 1.0
    assert binary_metrics(y, np.array([0.9, 0.8, 0.2, 0.1]))["auroc"] == 0.0


def test_error_rates_match_the_confusion_matrix():
    """A resistant isolate called susceptible is a *very major* error."""
    # 4 truly resistant, 4 truly susceptible.
    y_true = np.array([1, 1, 1, 1, 0, 0, 0, 0])
    # One resistant missed (VME), two susceptible over-called (ME).
    y_score = np.array([0.9, 0.9, 0.9, 0.1, 0.9, 0.9, 0.1, 0.1])
    metrics = binary_metrics(y_true, y_score)

    assert metrics["sensitivity"] == pytest.approx(3 / 4)
    assert metrics["specificity"] == pytest.approx(2 / 4)
    assert metrics["very_major_error"] == pytest.approx(1 / 4)
    assert metrics["major_error"] == pytest.approx(2 / 4)
    # The two error rates are the complements of the two recalls.
    assert metrics["very_major_error"] == pytest.approx(1 - metrics["sensitivity"])
    assert metrics["major_error"] == pytest.approx(1 - metrics["specificity"])
    assert metrics["n_test"] == 8


def test_single_class_truth_gives_undefined_auroc():
    metrics = binary_metrics(np.ones(5, dtype=int), np.linspace(0, 1, 5))
    assert np.isnan(metrics["auroc"])
    assert np.isnan(metrics["auprc"])
    assert np.isnan(metrics["specificity"]), "no true negatives to measure"


def test_majority_baseline_follows_the_training_majority():
    assert majority_baseline(np.array([1, 1, 1, 0]), 3).tolist() == [1.0, 1.0, 1.0]
    assert majority_baseline(np.array([0, 0, 0, 1]), 2).tolist() == [0.0, 0.0]
    assert majority_baseline(np.array([]), 2).tolist() == [0.0, 0.0]


def test_known_gene_baseline_matches_on_substrings(collection):
    from amrml.annotate import scan_markers
    from amrml.features import hits_to_matrix

    genome_ids = list(collection["fasta_paths"])
    hits = pd.concat(
        [
            scan_markers(path, collection["amr_reference"], genome_id)
            for genome_id, path in collection["fasta_paths"].items()
        ],
        ignore_index=True,
    )
    matrix = hits_to_matrix(hits, genome_ids)

    # 'gyrA' must match the simulated 'gyrA_S83L' determinant.
    predictions = known_gene_baseline(matrix, genome_ids, genes=["gyrA", "qnr"])
    assert set(np.unique(predictions)) <= {0.0, 1.0}

    carriage = {entry["genome_id"]: entry["markers"] for entry in collection["truth"]["carriage"]}
    for genome_id, prediction in zip(genome_ids, predictions):
        carries = any(
            marker.startswith("gyrA") or marker.startswith("qnr")
            for marker in carriage[genome_id]
        )
        assert bool(prediction) == carries

    # A determinant nobody carries must predict susceptible for everyone.
    assert known_gene_baseline(matrix, genome_ids, genes=["vanA"]).sum() == 0


def test_optimism_gap_subtracts_the_two_schemes():
    summary = pd.DataFrame(
        [
            {"model": "lr", "scheme": "random", "auroc_mean": 0.90},
            {"model": "lr", "scheme": "phylogeny_aware", "auroc_mean": 0.70},
            {"model": "gb", "scheme": "random", "auroc_mean": 0.95},
            {"model": "gb", "scheme": "phylogeny_aware", "auroc_mean": 0.60},
        ]
    )
    gap = optimism_gap(summary)
    assert list(gap["model"]) == ["gb", "lr"], "largest optimism first"
    assert gap.set_index("model").loc["lr", "optimism"] == pytest.approx(0.20)
    assert gap.set_index("model").loc["gb", "optimism"] == pytest.approx(0.35)


def test_optimism_gap_is_empty_without_both_schemes():
    summary = pd.DataFrame([{"model": "lr", "scheme": "random", "auroc_mean": 0.9}])
    assert optimism_gap(summary).empty
    assert optimism_gap(pd.DataFrame()).empty
