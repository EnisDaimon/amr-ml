"""Model pipelines, and whether they still match the installed scikit-learn.

The checks here exist because of a real failure: scikit-learn 1.10 removed
``LogisticRegression(penalty=...)`` in favour of ``alpha`` and ``l1_ratio``, and
a hard-coded search grid went on looking valid until ``GridSearchCV`` rejected
it several minutes into a run. Grids are now derived from the estimator's own
parameters, and these tests fail loudly on the next such change.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse
from sklearn.model_selection import GridSearchCV

from amrml.models import MODELS, build_model, clamp_select_k


@pytest.fixture
def tiny_dataset():
    rng = np.random.default_rng(0)
    X = sparse.csr_matrix(rng.integers(0, 2, size=(40, 30)))
    # A learnable signal: the first two columns.
    y = (np.asarray(X[:, 0].todense()).ravel() + np.asarray(X[:, 1].todense()).ravel() > 0).astype(int)
    return X, y


@pytest.mark.parametrize("name", MODELS)
@pytest.mark.parametrize("grid_scale", ["small", "default"])
def test_grid_keys_are_valid_parameters(name, grid_scale):
    """Every searched hyperparameter must exist on the installed estimator."""
    pipeline, grid = build_model(name, seed=0, grid_scale=grid_scale, select_k=10)
    valid = set(pipeline.get_params())
    unknown = sorted(set(grid) - valid)
    assert not unknown, f"{name}: grid names no longer accepted by scikit-learn: {unknown}"


@pytest.mark.parametrize("name", MODELS)
def test_pipeline_fits_sparse_input_and_predicts_probabilities(name, tiny_dataset):
    X, y = tiny_dataset
    pipeline, _ = build_model(name, seed=0, grid_scale="small", select_k=10)
    pipeline = clamp_select_k(pipeline, X.shape[1])
    pipeline.fit(X, y)

    probabilities = pipeline.predict_proba(X)[:, 1]
    assert probabilities.shape == (X.shape[0],)
    assert ((probabilities >= 0) & (probabilities <= 1)).all()


@pytest.mark.parametrize("name", MODELS)
def test_grid_search_accepts_the_grid(name, tiny_dataset):
    """The combination that actually failed in production: grid plus search."""
    X, y = tiny_dataset
    pipeline, grid = build_model(name, seed=0, grid_scale="small", select_k=10)
    pipeline = clamp_select_k(pipeline, X.shape[1])
    search = GridSearchCV(pipeline, grid, cv=2, scoring="roc_auc", error_score="raise")
    search.fit(X, y)
    assert set(search.best_params_) <= set(grid)


def test_logistic_regression_searches_both_penalties_by_default():
    """L1 and L2 must both be reachable, whichever API spells them."""
    _, grid = build_model("logistic_regression", seed=0, grid_scale="default")
    if "clf__penalty" in grid:
        assert set(grid["clf__penalty"]) == {"l1", "l2"}
    else:
        assert set(grid["clf__l1_ratio"]) == {0.0, 1.0}, "0 is L2, 1 is L1"
        assert len(grid["clf__alpha"]) > 1, "more than one regularisation strength"


def test_clamp_select_k_lowers_an_oversized_k():
    pipeline, _ = build_model("gradient_boosting", seed=0, select_k=5_000)
    assert pipeline.named_steps["screen"].k == 5_000
    clamp_select_k(pipeline, n_features=42)
    assert pipeline.named_steps["screen"].k == 42
    # A k that already fits is left alone.
    clamp_select_k(pipeline, n_features=1_000)
    assert pipeline.named_steps["screen"].k == 42


def test_unknown_model_is_rejected():
    with pytest.raises(ValueError, match="unknown model"):
        build_model("random_forest")
