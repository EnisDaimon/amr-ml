"""Nested cross-validation and AMR-appropriate metrics."""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    matthews_corrcoef,
    roc_auc_score,
)
from sklearn.model_selection import GridSearchCV

from .cv import (
    effective_n_splits,
    fold_label_balance,
    leakage_report,
    split_indices,
)
from .matrices import FeatureMatrix
from .models import build_model, clamp_select_k, known_gene_baseline, majority_baseline

LOGGER = logging.getLogger(__name__)


def binary_metrics(
    y_true: np.ndarray, y_score: np.ndarray, threshold: float = 0.5
) -> dict[str, float]:
    """Threshold-free and thresholded metrics for one fold.

    ``very_major_error`` (a resistant isolate called susceptible) and
    ``major_error`` (the reverse) are the error rates regulators and clinical
    labs actually report, and they are asymmetric in consequence: a very major
    error means a patient is given an antibiotic that will not work.
    """
    y_true = np.asarray(y_true, dtype=int)
    y_score = np.asarray(y_score, dtype=float)
    y_pred = (y_score >= threshold).astype(int)

    metrics: dict[str, float] = {}
    if len(np.unique(y_true)) == 2:
        metrics["auroc"] = float(roc_auc_score(y_true, y_score))
        metrics["auprc"] = float(average_precision_score(y_true, y_score))
    else:  # pragma: no cover - folds like this are dropped upstream
        metrics["auroc"] = float("nan")
        metrics["auprc"] = float("nan")

    metrics["accuracy"] = float(accuracy_score(y_true, y_pred))
    metrics["balanced_accuracy"] = float(balanced_accuracy_score(y_true, y_pred))
    metrics["f1"] = float(f1_score(y_true, y_pred, zero_division=0))
    metrics["mcc"] = float(matthews_corrcoef(y_true, y_pred)) if y_true.std() else 0.0

    tn, fp, fn, tp = confusion_matrix(y_true, y_pred, labels=[0, 1]).ravel()
    metrics["sensitivity"] = float(tp / (tp + fn)) if (tp + fn) else float("nan")
    metrics["specificity"] = float(tn / (tn + fp)) if (tn + fp) else float("nan")
    metrics["very_major_error"] = float(fn / (tp + fn)) if (tp + fn) else float("nan")
    metrics["major_error"] = float(fp / (tn + fp)) if (tn + fp) else float("nan")
    metrics["n_test"] = int(len(y_true))
    return metrics


def inner_splits(
    scheme: str,
    y_train: np.ndarray,
    groups_train: np.ndarray,
    n_splits: int,
    seed: int,
) -> tuple[list[tuple[np.ndarray, np.ndarray]], str]:
    """Usable inner-loop folds, as explicit index pairs.

    The folds are materialised rather than handed to ``GridSearchCV`` as a
    splitter so that single-class folds can be dropped first — with a handful
    of lineages and resistance concentrated in one of them, a grouped inner
    split can easily put every resistant genome on one side, which no linear
    solver will accept.

    Falls back to stratified random inner folds when grouping leaves fewer than
    two usable ones.  That weakens only hyperparameter selection; the outer
    folds, which produce every reported number, stay grouped.  The scheme
    actually used is returned so the caller can record it.
    """
    try:
        return (
            split_indices(scheme, y_train, groups_train, n_splits=n_splits, seed=seed),
            scheme,
        )
    except ValueError:
        if scheme == "random":
            raise
        LOGGER.warning(
            "%s: inner loop has too few usable grouped folds; "
            "tuning hyperparameters on stratified random inner folds instead",
            scheme,
        )
        return (
            split_indices("random", y_train, groups_train, n_splits=n_splits, seed=seed),
            "random",
        )


@dataclass
class EvaluationResult:
    """Everything one (model, scheme) pair produced."""

    model: str
    scheme: str
    fold_metrics: pd.DataFrame
    predictions: pd.DataFrame
    best_params: list[dict] = field(default_factory=list)
    inner_schemes: list[str] = field(default_factory=list)
    leakage: pd.DataFrame = field(default_factory=pd.DataFrame)
    balance: pd.DataFrame = field(default_factory=pd.DataFrame)
    runtime_seconds: float = 0.0

    def summary(self) -> dict[str, float | str]:
        """Mean and standard deviation of each metric across the outer folds."""
        numeric = self.fold_metrics.drop(columns=["fold"], errors="ignore")
        out: dict[str, float | str] = {"model": self.model, "scheme": self.scheme}
        for column in numeric.columns:
            if column == "n_test":
                continue
            out[f"{column}_mean"] = round(float(numeric[column].mean()), 4)
            out[f"{column}_std"] = round(float(numeric[column].std(ddof=0)), 4)
        out["folds"] = int(len(self.fold_metrics))
        # Records when hyperparameter tuning had to fall back to random inner
        # folds, so a degraded inner loop is visible in the results table.
        out["inner_scheme"] = ";".join(sorted(set(self.inner_schemes))) or self.scheme
        out["runtime_seconds"] = round(self.runtime_seconds, 2)
        return out


def nested_cv(
    features: FeatureMatrix,
    y: np.ndarray,
    groups: np.ndarray,
    model_name: str,
    scheme: str,
    outer_folds: int = 5,
    inner_folds: int = 3,
    seed: int = 42,
    grid_scale: str = "default",
    select_k: int = 5_000,
    class_weight: str | None = "balanced",
    scoring: str = "roc_auc",
) -> EvaluationResult:
    """Run nested cross-validation for one model under one CV scheme.

    Hyperparameters are tuned in an inner loop that uses the *same* scheme as
    the outer loop — tuning on random inner folds while scoring on grouped
    outer folds would leak the structure back in through the chosen
    hyperparameters.
    """
    started = time.perf_counter()
    X = features.matrix

    n_outer = effective_n_splits(scheme, groups, outer_folds)
    folds = split_indices(scheme, y, groups, n_splits=n_outer, seed=seed)
    LOGGER.info("%s / %s: %d outer folds", model_name, scheme, len(folds))

    rows: list[dict] = []
    predictions: list[pd.DataFrame] = []
    best_params: list[dict] = []
    inner_schemes: list[str] = []

    for fold_index, (train, test) in enumerate(folds):
        estimator, grid = build_model(
            model_name,
            seed=seed,
            class_weight=class_weight,
            select_k=select_k,
            grid_scale=grid_scale,
        )
        estimator = clamp_select_k(estimator, X.shape[1])

        inner_groups = groups[train]
        n_inner = effective_n_splits(scheme, inner_groups, inner_folds)
        inner_cv, inner_scheme = inner_splits(
            scheme, y[train], inner_groups, n_splits=n_inner, seed=seed + fold_index
        )
        inner_schemes.append(inner_scheme)

        search = GridSearchCV(
            clone(estimator),
            grid,
            scoring=scoring,
            cv=inner_cv,
            n_jobs=1,
            refit=True,
            error_score="raise",
        )
        search.fit(X[train], y[train])

        y_score = search.predict_proba(X[test])[:, 1]
        metrics = binary_metrics(y[test], y_score)
        metrics["fold"] = fold_index
        rows.append(metrics)
        best_params.append(dict(search.best_params_))
        predictions.append(
            pd.DataFrame(
                {
                    "genome_id": [features.genome_ids[i] for i in test],
                    "fold": fold_index,
                    "y_true": y[test],
                    "y_score": y_score,
                    "model": model_name,
                    "scheme": scheme,
                }
            )
        )

    fold_metrics = pd.DataFrame(rows)
    ordered = ["fold"] + [c for c in fold_metrics.columns if c != "fold"]
    return EvaluationResult(
        model=model_name,
        scheme=scheme,
        fold_metrics=fold_metrics[ordered],
        predictions=pd.concat(predictions, ignore_index=True),
        best_params=best_params,
        inner_schemes=inner_schemes,
        leakage=leakage_report(folds, groups),
        balance=fold_label_balance(folds, y),
        runtime_seconds=time.perf_counter() - started,
    )


def fit_final_model(
    features: FeatureMatrix,
    y: np.ndarray,
    groups: np.ndarray,
    model_name: str,
    scheme: str,
    inner_folds: int = 3,
    seed: int = 42,
    grid_scale: str = "default",
    select_k: int = 5_000,
    class_weight: str | None = "balanced",
    scoring: str = "roc_auc",
) -> tuple[object, dict, str]:
    """Fit one model on the whole labelled set, for scoring genomes outside it.

    :func:`nested_cv` deliberately never produces a usable estimator: every
    model it fits is thrown away after its fold is scored, because the number
    being measured is how the *procedure* generalises, not how one fitted
    object performs. Scoring genomes that were never in the labelled set is the
    opposite task, and it needs exactly one estimator.

    Hyperparameters are chosen on grouped inner folds over the whole labelled
    set, by the same :func:`inner_splits` the nested loop uses, so the choice
    respects population structure. Note what this does *not* give: an honest
    error estimate for the genomes it goes on to score. The folds that produced
    the reported AUROC are gone, and these genomes have no label to score
    against. Whatever it predicts is a prediction, never a measurement.

    Returns the fitted estimator, the chosen parameters, and the inner scheme
    actually used — which can fall back to random folds, and the caller should
    record it when it does.
    """
    X = features.matrix
    estimator, grid = build_model(
        model_name,
        seed=seed,
        class_weight=class_weight,
        select_k=select_k,
        grid_scale=grid_scale,
    )
    estimator = clamp_select_k(estimator, X.shape[1])

    n_inner = effective_n_splits(scheme, groups, inner_folds)
    folds, inner_scheme = inner_splits(scheme, y, groups, n_splits=n_inner, seed=seed)
    search = GridSearchCV(
        clone(estimator),
        grid,
        scoring=scoring,
        cv=folds,
        n_jobs=1,
        refit=True,
        error_score="raise",
    )
    search.fit(X, y)
    LOGGER.info(
        "final %s fitted on %d genomes (%s inner folds, %s): %s",
        model_name,
        X.shape[0],
        len(folds),
        inner_scheme,
        search.best_params_,
    )
    return search.best_estimator_, dict(search.best_params_), inner_scheme


def evaluate_baselines(
    features: FeatureMatrix,
    y: np.ndarray,
    groups: np.ndarray,
    scheme: str,
    amr_matrix: FeatureMatrix | None = None,
    known_genes: list[str] | None = None,
    folds: int = 5,
    seed: int = 42,
) -> pd.DataFrame:
    """Score the majority-class and curated-gene rules on the same folds."""
    n_splits = effective_n_splits(scheme, groups, folds)
    splits = split_indices(scheme, y, groups, n_splits=n_splits, seed=seed)

    rows: list[dict] = []
    for fold_index, (train, test) in enumerate(splits):
        test_ids = [features.genome_ids[i] for i in test]

        majority = binary_metrics(y[test], majority_baseline(y[train], len(test)))
        rows.append({**majority, "fold": fold_index, "model": "majority", "scheme": scheme})

        if amr_matrix is not None:
            rule = known_gene_baseline(amr_matrix, test_ids, genes=known_genes)
            scored = binary_metrics(y[test], rule)
            rows.append(
                {**scored, "fold": fold_index, "model": "known_genes", "scheme": scheme}
            )

    return pd.DataFrame(rows)


def summarise_results(results: list[EvaluationResult]) -> pd.DataFrame:
    """One row per (model, scheme), sorted so the honest numbers read first."""
    frame = pd.DataFrame([result.summary() for result in results])
    if frame.empty:
        return frame
    return frame.sort_values(["scheme", "auroc_mean"], ascending=[True, False]).reset_index(
        drop=True
    )


def optimism_gap(summary: pd.DataFrame, metric: str = "auroc_mean") -> pd.DataFrame:
    """Per-model difference between random and phylogeny-aware scores.

    This table is the project's headline result: how much of the apparent skill
    was population structure.
    """
    if summary.empty or "scheme" not in summary.columns:
        return pd.DataFrame(columns=["model", "random", "phylogeny_aware", "optimism"])
    wide = summary.pivot_table(index="model", columns="scheme", values=metric)
    if "random" not in wide.columns or "phylogeny_aware" not in wide.columns:
        return pd.DataFrame(columns=["model", "random", "phylogeny_aware", "optimism"])
    out = wide[["random", "phylogeny_aware"]].copy()
    out["optimism"] = (out["random"] - out["phylogeny_aware"]).round(4)
    return out.reset_index().sort_values("optimism", ascending=False)
