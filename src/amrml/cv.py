"""Cross-validation schemes, including the phylogeny-aware one.

This is the module the project exists to argue about.

A random K-fold split over a bacterial genome collection leaks: clonal
expansions put near-identical genomes on both sides of the split, so the model
is tested on genomes it has essentially memorised, and the reported AUC
describes the sampling of the database rather than the biology.  The usual
symptom is a k-mer model that scores 0.98 and generalises to nothing.

``phylogeny_aware`` assigns every lineage cluster (see :mod:`amrml.population`)
to exactly one fold, so a model must transfer *across* lineages to score.  The
gap between the two numbers is the quantity worth reporting, and
:func:`leakage_report` checks that the grouped folds really are clean rather
than taking it on trust.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd
from sklearn.model_selection import (
    LeaveOneGroupOut,
    StratifiedGroupKFold,
    StratifiedKFold,
)

LOGGER = logging.getLogger(__name__)

SCHEMES = ("random", "phylogeny_aware", "leave_one_cluster_out")


def make_splitter(scheme: str, n_splits: int = 5, seed: int = 42):
    """Return a scikit-learn splitter for *scheme*.

    ``random``                — stratified K-fold, ignores population structure
    ``phylogeny_aware``       — stratified group K-fold on lineage clusters
    ``leave_one_cluster_out`` — one fold per lineage, the strictest setting
    """
    if scheme == "random":
        return StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    if scheme == "phylogeny_aware":
        return StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
    if scheme == "leave_one_cluster_out":
        return LeaveOneGroupOut()
    raise ValueError(f"unknown CV scheme {scheme!r}; expected one of {SCHEMES}")


def split_indices(
    scheme: str,
    y: np.ndarray,
    groups: np.ndarray,
    n_splits: int = 5,
    seed: int = 42,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """Materialise the train/test index pairs for *scheme*.

    Folds whose test side contains a single class are dropped: a threshold-free
    metric such as AUROC is undefined there, and keeping them would silently
    turn into ``nan`` further down.
    """
    X_dummy = np.zeros((len(y), 1))
    splitter = make_splitter(scheme, n_splits=n_splits, seed=seed)
    # StratifiedKFold warns if handed groups it will ignore; the whole point of
    # the "random" scheme is that it ignores them, so do not pass them.
    split_groups = None if scheme == "random" else groups
    folds: list[tuple[np.ndarray, np.ndarray]] = []
    for train, test in splitter.split(X_dummy, y, split_groups):
        if len(np.unique(y[test])) < 2 or len(np.unique(y[train])) < 2:
            LOGGER.warning("%s: dropping a single-class fold (test n=%d)", scheme, len(test))
            continue
        folds.append((train, test))
    if not folds:
        raise ValueError(
            f"{scheme}: no usable folds — too few genomes, or resistance is "
            "confined to a single lineage"
        )
    return folds


def effective_n_splits(scheme: str, groups: np.ndarray, requested: int) -> int:
    """Clamp the fold count to what the number of clusters can support."""
    if scheme == "random":
        return requested
    n_groups = len(np.unique(groups))
    if n_groups < requested:
        LOGGER.warning(
            "%s: only %d clusters available, reducing folds from %d",
            scheme,
            n_groups,
            requested,
        )
    return max(2, min(requested, n_groups))


def leakage_report(
    folds: list[tuple[np.ndarray, np.ndarray]], groups: np.ndarray
) -> pd.DataFrame:
    """Per-fold audit of whether any lineage straddles the train/test boundary.

    ``shared_clusters`` must be zero for every fold of a grouped scheme; it is
    reported rather than asserted so that the number appears in the output and
    can be checked by a reader.
    """
    rows = []
    for i, (train, test) in enumerate(folds):
        train_groups = set(groups[train].tolist())
        test_groups = set(groups[test].tolist())
        rows.append(
            {
                "fold": i,
                "n_train": len(train),
                "n_test": len(test),
                "train_clusters": len(train_groups),
                "test_clusters": len(test_groups),
                "shared_clusters": len(train_groups & test_groups),
            }
        )
    return pd.DataFrame(rows)


def assert_no_leakage(
    folds: list[tuple[np.ndarray, np.ndarray]], groups: np.ndarray
) -> None:
    """Raise if any fold shares a lineage cluster between train and test."""
    report = leakage_report(folds, groups)
    offending = report[report["shared_clusters"] > 0]
    if not offending.empty:
        raise AssertionError(
            "cluster leakage in grouped folds:\n" + offending.to_string(index=False)
        )


def fold_label_balance(
    folds: list[tuple[np.ndarray, np.ndarray]], y: np.ndarray
) -> pd.DataFrame:
    """Resistance rate per fold, to show how balanced the splits came out."""
    return pd.DataFrame(
        [
            {
                "fold": i,
                "n_test": len(test),
                "test_resistant": int(y[test].sum()),
                "test_resistance_rate": round(float(y[test].mean()), 3),
                "train_resistance_rate": round(float(y[train].mean()), 3),
            }
            for i, (train, test) in enumerate(folds)
        ]
    )
