"""Cross-validation schemes — the project's central claim.

The tests that matter here are the ones that check *leakage*: that grouped
folds really do keep every lineage on one side of the split, and that random
folds really do not.
"""

from __future__ import annotations

import numpy as np
import pytest

from amrml.cv import (
    assert_no_leakage,
    effective_n_splits,
    fold_label_balance,
    leakage_report,
    make_splitter,
    split_indices,
)


@pytest.fixture
def structured_dataset():
    """12 clusters of 10 genomes; resistance varies by cluster, not at random."""
    rng = np.random.default_rng(0)
    groups = np.repeat(np.arange(12), 10)
    cluster_rate = rng.uniform(0.1, 0.9, size=12)
    y = (rng.random(len(groups)) < cluster_rate[groups]).astype(int)
    return y, groups


def test_phylogeny_aware_folds_share_no_cluster(structured_dataset):
    y, groups = structured_dataset
    folds = split_indices("phylogeny_aware", y, groups, n_splits=4, seed=1)
    report = leakage_report(folds, groups)
    assert (report["shared_clusters"] == 0).all()
    assert_no_leakage(folds, groups)  # must not raise


def test_random_folds_do_leak_clusters(structured_dataset):
    """The baseline this project argues against: lineages straddle the split."""
    y, groups = structured_dataset
    folds = split_indices("random", y, groups, n_splits=4, seed=1)
    report = leakage_report(folds, groups)
    assert (report["shared_clusters"] > 0).all()
    with pytest.raises(AssertionError, match="cluster leakage"):
        assert_no_leakage(folds, groups)


def test_every_genome_is_tested_exactly_once(structured_dataset):
    y, groups = structured_dataset
    for scheme in ("random", "phylogeny_aware"):
        folds = split_indices(scheme, y, groups, n_splits=4, seed=1)
        tested = np.concatenate([test for _, test in folds])
        assert len(tested) == len(np.unique(tested)), f"{scheme}: a genome tested twice"
        assert len(tested) == len(y), f"{scheme}: not every genome was tested"


def test_train_and_test_never_overlap(structured_dataset):
    y, groups = structured_dataset
    folds = split_indices("phylogeny_aware", y, groups, n_splits=4, seed=1)
    for train, test in folds:
        assert not set(train.tolist()) & set(test.tolist())


def test_leave_one_cluster_out_yields_one_fold_per_cluster(structured_dataset):
    y, groups = structured_dataset
    folds = split_indices("leave_one_cluster_out", y, groups, seed=1)
    # Folds whose test side is single-class are dropped, so this is an upper bound.
    assert 0 < len(folds) <= len(np.unique(groups))
    for _, test in folds:
        assert len(np.unique(groups[test])) == 1


def test_single_class_folds_are_dropped():
    """A fold with one class in its test set cannot produce an AUROC."""
    y = np.array([0] * 10 + [1] * 10)
    groups = np.array([0] * 10 + [1] * 10)  # class perfectly confounded with cluster
    with pytest.raises(ValueError, match="no usable folds"):
        split_indices("phylogeny_aware", y, groups, n_splits=2, seed=1)


def test_effective_n_splits_clamps_to_cluster_count():
    groups = np.array([0, 0, 1, 1, 2, 2])
    assert effective_n_splits("phylogeny_aware", groups, 5) == 3
    assert effective_n_splits("phylogeny_aware", groups, 2) == 2
    assert effective_n_splits("random", groups, 5) == 5, "random ignores clusters"


def test_unknown_scheme_is_rejected():
    with pytest.raises(ValueError, match="unknown CV scheme"):
        make_splitter("bootstrap")


def test_fold_label_balance_reports_rates(structured_dataset):
    y, groups = structured_dataset
    folds = split_indices("phylogeny_aware", y, groups, n_splits=4, seed=1)
    balance = fold_label_balance(folds, y)
    assert list(balance.columns) == [
        "fold",
        "n_test",
        "test_resistant",
        "test_resistance_rate",
        "train_resistance_rate",
    ]
    assert balance["n_test"].sum() == len(y)
