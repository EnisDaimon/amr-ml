"""Model definitions and the baselines they have to beat.

Two estimators, chosen because they fail in different ways:

``logistic_regression``
    L1/L2 penalised, works directly on the sparse matrix, and its coefficients
    are the features — the obvious first model for presence/absence data.

``gradient_boosting``
    Histogram gradient boosting, which needs dense input.  Rather than
    densifying a quarter of a million k-mer columns, a chi-squared screen sits
    *inside* the pipeline and keeps the top ``k``.  Being inside the pipeline is
    the whole point: the screen is refitted on each training fold, so test-fold
    genomes never influence which features exist.  Screening once over the full
    matrix before cross-validation is the most common way this analysis is got
    wrong.

Both baselines matter for reading the results.  ``majority`` sets the floor,
and ``known_genes`` — "call resistant if any curated determinant is present" —
is the rule a clinical microbiologist would already use without any machine
learning, so a model that cannot beat it has earned nothing.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy import sparse
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.feature_selection import SelectKBest, chi2
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import FunctionTransformer

MODELS = ("logistic_regression", "gradient_boosting")


def to_dense(matrix: Any) -> np.ndarray:
    """Densify a sparse matrix; defined at module level so it stays picklable."""
    if sparse.issparse(matrix):
        return np.asarray(matrix.todense(), dtype=np.float32)
    return np.asarray(matrix, dtype=np.float32)


def _logistic_regression(
    seed: int, class_weight: str | None, small: bool
) -> tuple[LogisticRegression, dict[str, list]]:
    """Penalised logistic regression, across two scikit-learn APIs.

    scikit-learn 1.10 removed ``penalty`` and deprecated the ``liblinear``
    solver: regularisation strength is now ``alpha`` (the inverse of ``C``) and
    the L1/L2 mix is ``l1_ratio``.  The search grid is built from the
    estimator's actual parameters rather than from a version number, so the same
    code covers both and keeps the same intent — compare pure L2 against pure L1
    at a few strengths.
    """
    supported = set(LogisticRegression().get_params())

    if "penalty" in supported:  # scikit-learn < 1.10
        estimator = LogisticRegression(
            solver="liblinear",
            class_weight=class_weight,
            max_iter=2_000,
            random_state=seed,
        )
        grid = (
            {"clf__C": [0.1, 1.0], "clf__penalty": ["l2"]}
            if small
            else {"clf__C": [0.01, 0.1, 1.0, 10.0], "clf__penalty": ["l1", "l2"]}
        )
        return estimator, grid

    estimator = LogisticRegression(
        class_weight=class_weight,
        max_iter=2_000,
        random_state=seed,
    )
    # alpha ~ 1/C, so these mirror the C grid above; l1_ratio 0 is L2, 1 is L1.
    grid = (
        {"clf__alpha": [1.0, 10.0], "clf__l1_ratio": [0.0]}
        if small
        else {"clf__alpha": [0.1, 1.0, 10.0, 100.0], "clf__l1_ratio": [0.0, 1.0]}
    )
    return estimator, grid


def build_model(
    name: str,
    seed: int = 42,
    class_weight: str | None = "balanced",
    select_k: int = 5_000,
    grid_scale: str = "default",
) -> tuple[Pipeline, dict[str, list]]:
    """Return ``(pipeline, parameter_grid)`` for *name*.

    *grid_scale* trades search breadth for runtime; the test profile uses
    ``"small"`` so that a full nested cross-validation finishes in seconds.
    """
    small = grid_scale == "small"

    if name == "logistic_regression":
        estimator, grid = _logistic_regression(seed, class_weight, small)
        return Pipeline([("clf", estimator)]), grid

    if name == "gradient_boosting":
        boosting_kwargs: dict[str, object] = {
            "random_state": seed,
            "early_stopping": False,
        }
        # class_weight arrived in scikit-learn 1.5; tolerate older versions
        # rather than refusing to run.
        if "class_weight" in HistGradientBoostingClassifier().get_params():
            boosting_kwargs["class_weight"] = class_weight

        pipeline = Pipeline(
            [
                ("screen", SelectKBest(score_func=chi2, k=min(select_k, 100_000))),
                ("dense", FunctionTransformer(to_dense, accept_sparse=True)),
                ("clf", HistGradientBoostingClassifier(**boosting_kwargs)),
            ]
        )
        grid = (
            {"clf__max_iter": [60], "clf__learning_rate": [0.1], "clf__max_leaf_nodes": [15]}
            if small
            else {
                "clf__max_iter": [200, 400],
                "clf__learning_rate": [0.05, 0.1],
                "clf__max_leaf_nodes": [15, 31],
                "clf__min_samples_leaf": [10, 20],
            }
        )
        return pipeline, grid

    raise ValueError(f"unknown model {name!r}; expected one of {MODELS}")


def clamp_select_k(pipeline: Pipeline, n_features: int) -> Pipeline:
    """Lower a ``SelectKBest`` ``k`` that exceeds the available feature count."""
    if "screen" in pipeline.named_steps:
        step = pipeline.named_steps["screen"]
        if isinstance(step.k, int) and step.k > n_features:
            step.set_params(k=n_features)
    return pipeline


# --------------------------------------------------------------------------- #
# Baselines
# --------------------------------------------------------------------------- #

def majority_baseline(y_train: np.ndarray, n_test: int) -> np.ndarray:
    """Predict the training set's majority class for every test genome."""
    majority = int(np.round(y_train.mean())) if len(y_train) else 0
    return np.full(n_test, float(majority))


def known_gene_baseline(
    amr_matrix, genome_ids: list[str], genes: list[str] | None = None
) -> np.ndarray:
    """Predict resistance when any curated determinant is present.

    *genes* restricts the rule to specific determinants — for ciprofloxacin,
    the *gyrA*/*parC* and *qnr* families rather than every resistance gene in
    the genome.
    """
    aligned = amr_matrix.subset_genomes(genome_ids)
    if genes:
        wanted = {gene.lower() for gene in genes}
        columns = [
            j
            for j, name in enumerate(aligned.feature_names)
            if any(token in name.lower() for token in wanted)
        ]
        if not columns:
            return np.zeros(len(genome_ids), dtype=float)
        submatrix = aligned.matrix[:, columns]
    else:
        submatrix = aligned.matrix
    return (np.asarray(submatrix.sum(axis=1)).ravel() > 0).astype(float)
