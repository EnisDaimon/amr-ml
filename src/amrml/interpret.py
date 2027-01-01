"""Feature attribution and mapping discriminative features back to biology.

A ranked list of 31-mers is not a finding.  The claim only becomes checkable
once each k-mer is traced to the gene or mutation it sits in and compared with
what is already known about the drug's resistance mechanisms — which is what
:func:`map_features_to_reference` and :func:`concordance_with_known` are for.

SHAP is used when installed; otherwise attribution falls back to permutation
importance, and the method actually used is recorded in the output so a reader
is never left guessing which one produced the table.
"""

from __future__ import annotations

import logging
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.inspection import permutation_importance
from sklearn.pipeline import Pipeline

from .kmers import reverse_complement
from .matrices import FeatureMatrix
from .models import to_dense
from .seqio import VALID_BASES, read_fasta

LOGGER = logging.getLogger(__name__)


def fit_final_model(
    estimator: Pipeline, features: FeatureMatrix, y: np.ndarray, params: dict | None = None
) -> Pipeline:
    """Refit a pipeline on the whole dataset, for interpretation only.

    Never score this model — it has seen every genome.  It exists so that the
    attribution is computed from one consistent fit rather than averaged over
    folds that each selected different features.
    """
    model = clone(estimator)
    if params:
        model.set_params(**params)
    model.fit(features.matrix, y)
    return model


def _surviving_feature_names(model: Pipeline, feature_names: list[str]) -> list[str]:
    """Feature names as they reach the classifier, after any in-pipeline screen."""
    if "screen" in model.named_steps:
        support = model.named_steps["screen"].get_support()
        return [name for name, keep in zip(feature_names, support) if keep]
    return list(feature_names)


def coefficient_importance(model: Pipeline, feature_names: list[str]) -> pd.DataFrame:
    """Signed coefficients of a linear classifier, ranked by magnitude."""
    classifier = model.named_steps["clf"]
    if not hasattr(classifier, "coef_"):
        raise TypeError(f"{type(classifier).__name__} has no coefficients")
    names = _surviving_feature_names(model, feature_names)
    coefficients = np.asarray(classifier.coef_).ravel()
    frame = pd.DataFrame(
        {
            "feature": names,
            "importance": np.abs(coefficients),
            "effect": coefficients,
            "method": "coefficient",
        }
    )
    frame["direction"] = np.where(frame["effect"] > 0, "resistance", "susceptibility")
    return frame.sort_values("importance", ascending=False).reset_index(drop=True)


def shap_importance(
    model: Pipeline,
    features: FeatureMatrix,
    y: np.ndarray,
    max_samples: int = 500,
    seed: int = 42,
) -> pd.DataFrame:
    """Mean absolute SHAP value per feature, with a permutation fallback."""
    names = _surviving_feature_names(model, features.feature_names)
    rng = np.random.default_rng(seed)
    n_rows = features.shape[0]
    sample = (
        rng.choice(n_rows, size=max_samples, replace=False)
        if n_rows > max_samples
        else np.arange(n_rows)
    )
    X_sample = features.matrix[sample]

    try:
        import shap  # noqa: PLC0415 - optional dependency, imported on use
    except ImportError:
        LOGGER.warning("shap not installed; falling back to permutation importance")
        return permutation_based_importance(model, features, y, sample, seed=seed)

    screened = X_sample
    if "screen" in model.named_steps:
        screened = model.named_steps["screen"].transform(X_sample)
    dense = to_dense(screened)

    try:
        explainer = shap.TreeExplainer(model.named_steps["clf"])
        values = explainer.shap_values(dense)
        if isinstance(values, list):  # older shap returns one array per class
            values = values[-1]
        values = np.asarray(values)
        if values.ndim == 3:  # (samples, features, classes)
            values = values[:, :, -1]
        mean_abs = np.abs(values).mean(axis=0)
        signed = values.mean(axis=0)
    except Exception as error:  # pragma: no cover - depends on shap internals
        LOGGER.warning("SHAP failed (%s); falling back to permutation importance", error)
        return permutation_based_importance(model, features, y, sample, seed=seed)

    frame = pd.DataFrame(
        {
            "feature": names[: len(mean_abs)],
            "importance": mean_abs,
            "effect": signed,
            "method": "shap",
        }
    )
    frame["direction"] = np.where(frame["effect"] > 0, "resistance", "susceptibility")
    return frame.sort_values("importance", ascending=False).reset_index(drop=True)


def permutation_based_importance(
    model: Pipeline,
    features: FeatureMatrix,
    y: np.ndarray,
    sample: np.ndarray | None = None,
    n_repeats: int = 5,
    seed: int = 42,
) -> pd.DataFrame:
    """Permutation importance over the screened feature space."""
    rows = np.arange(features.shape[0]) if sample is None else sample
    X = features.matrix[rows]
    names = list(features.feature_names)
    if "screen" in model.named_steps:
        X = model.named_steps["screen"].transform(X)
        names = _surviving_feature_names(model, features.feature_names)
        estimator = Pipeline(
            [step for step in model.steps if step[0] != "screen"]
        )
    else:
        estimator = model

    result = permutation_importance(
        estimator,
        to_dense(X),
        y[rows],
        n_repeats=n_repeats,
        random_state=seed,
        scoring="roc_auc",
        n_jobs=1,
    )
    frame = pd.DataFrame(
        {
            "feature": names,
            "importance": result.importances_mean,
            "effect": result.importances_mean,
            "method": "permutation",
        }
    )
    frame["direction"] = "unknown"
    return frame.sort_values("importance", ascending=False).reset_index(drop=True)


def feature_importance(
    model: Pipeline,
    features: FeatureMatrix,
    y: np.ndarray,
    max_samples: int = 500,
    seed: int = 42,
) -> pd.DataFrame:
    """Attribution appropriate to the model type."""
    if hasattr(model.named_steps.get("clf"), "coef_"):
        return coefficient_importance(model, features.feature_names)
    return shap_importance(model, features, y, max_samples=max_samples, seed=seed)


# --------------------------------------------------------------------------- #
# Mapping features back to sequences
# --------------------------------------------------------------------------- #

def map_features_to_reference(
    importance: pd.DataFrame, reference_fasta: str | Path, top_n: int = 50
) -> pd.DataFrame:
    """Annotate top features by matching them against reference sequences.

    Two kinds of feature are handled.  A feature whose name is a gene symbol —
    anything from the curated or pan-genome blocks — maps to that reference
    entry directly.  A feature that is a sequence (a k-mer or unitig) is looked
    for in both orientations: k-mers are canonicalised, so roughly half of them
    appear in the reference as their reverse complement, and searching one
    strand finds only half the real matches.

    Exact containment is strict.  For real data, where a unitig may differ from
    the reference allele by the very SNP that matters, use
    :func:`blast_features`.
    """
    references = {name.split()[0]: seq for name, seq in read_fasta(reference_fasta)}
    top = importance.head(top_n).copy()

    mapped: list[str] = []
    for feature in top["feature"]:
        token = str(feature).split(":")[-1]
        if not token:
            hits: list[str] = []
        elif token in references:
            hits = [token]
        elif set(token) <= VALID_BASES:
            complement = reverse_complement(token)
            hits = [
                name
                for name, reference in references.items()
                if token in reference or complement in reference
            ]
        else:
            hits = []
        mapped.append(";".join(hits))

    top["maps_to"] = mapped
    top["mapped"] = top["maps_to"] != ""
    return top


def blast_features(
    importance: pd.DataFrame,
    reference_fasta: str | Path,
    workdir: str | Path,
    top_n: int = 50,
    min_identity: float = 90.0,
) -> pd.DataFrame:
    """Map top features onto a reference with ``blastn``.

    The real-data counterpart of :func:`map_features_to_reference`; requires
    BLAST+ on ``PATH``.
    """
    if shutil.which("blastn") is None:
        raise RuntimeError("blastn not found on PATH (conda install -c bioconda blast)")

    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    top = importance.head(top_n).copy()
    query = workdir / "top_features.fasta"
    with open(query, "w", encoding="utf-8") as handle:
        for i, feature in enumerate(top["feature"]):
            handle.write(f">feat{i}\n{str(feature).split(':')[-1]}\n")

    result = subprocess.run(
        [
            "blastn",
            "-query", str(query),
            "-subject", str(reference_fasta),
            "-task", "blastn-short",
            "-outfmt", "6 qseqid sseqid pident length",
            "-max_target_seqs", "5",
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    best: dict[int, list[str]] = {}
    for line in result.stdout.splitlines():
        qseqid, sseqid, pident, _ = line.split("\t")
        if float(pident) >= min_identity:
            best.setdefault(int(qseqid.removeprefix("feat")), []).append(sseqid)

    top["maps_to"] = [";".join(dict.fromkeys(best.get(i, []))) for i in range(len(top))]
    top["mapped"] = top["maps_to"] != ""
    return top


def _known_gene_test(known_genes: list[str]):
    """Return a predicate matching a feature name against curated gene symbols.

    Matching is substring and case-insensitive because a feature name carries
    its block prefix and, often, the variant: ``amr_gene:rpoB_S450L`` and
    ``mut_burden:rpoB>=1`` are both the one gene ``rpoB``.
    """
    tokens = [gene.lower() for gene in known_genes]

    def is_known(value: object) -> bool:
        text = str(value).lower()
        return any(token in text for token in tokens)

    return is_known


def rank_known_mechanisms(
    importance: pd.DataFrame,
    known_genes: list[str],
    mapped: pd.DataFrame | None = None,
) -> dict[str, object]:
    """Where the curated mechanism sits in the ranking, and how much it carries.

    This exists because counting curated hits inside a fixed top-N answers the
    wrong question.  A model can put the one true determinant at rank 1 with
    almost all of the signal behind it and still score badly on that count, if
    the rest of the window is padding: run five ranked ``rpoB`` first and second
    out of 320 features and reported a curated fraction of 0.06, because 32 of
    the 50 rows counted had importance exactly 0.0.  Run four failed the same
    metric from the other side, where the curated list was too short for the
    threshold to be reachable at all.  Neither number said anything about the
    model.

    Two measurements replace that count, both independent of any window:

    ``known_mechanism_best_rank``
        the 1-based position of the highest-ranked curated feature, against
        ``scored_features`` as the denominator a reader needs to judge it.
    ``known_mechanism_importance_share``
        the curated features' share of the model's whole positive importance
        mass.

    Negative importance is clipped to zero before the mass is summed.  A
    negative permutation importance means the model did slightly better with
    the feature shuffled, which is noise, not signal pointing the other way;
    leaving it signed would let noise features inflate or deflate the
    denominator.  ``signal_features`` reports how many features are left once
    that clipping is done, which is the only honest denominator for a share.

    ``mapped`` is optional and only widens the match: within the window that
    was mapped against a reference, a feature counts as curated if either its
    name or its ``maps_to`` entry matches.  Outside that window only the name
    test applies, so a sequence feature that would have mapped to a curated
    gene is missed — which is why the best rank is a lower bound on agreement,
    never an upper one.
    """
    is_known = _known_gene_test(known_genes)

    ranked = importance.sort_values(
        "importance", ascending=False, kind="stable"
    ).reset_index(drop=True)
    mass = ranked["importance"].clip(lower=0.0)
    total = float(mass.sum())

    known_by_name = ranked["feature"].map(is_known)
    if mapped is not None and "maps_to" in mapped.columns:
        by_mapping = {
            str(row["feature"])
            for _, row in mapped.iterrows()
            if is_known(row.get("maps_to", ""))
        }
        known = known_by_name | ranked["feature"].astype(str).isin(by_mapping)
    else:
        known = known_by_name

    known_mass = float(mass[known].sum())
    carrying = ranked.index[known & (mass > 0.0)]
    ranks = [int(position) + 1 for position in carrying]

    return {
        "scored_features": int(len(ranked)),
        "signal_features": int((mass > 0.0).sum()),
        "known_mechanism_candidates": int(known.sum()),
        "known_mechanism_signal_features": len(ranks),
        "known_mechanism_best_rank": ranks[0] if ranks else None,
        "known_mechanism_ranks": ranks[:10],
        "known_mechanism_importance_share": (
            round(known_mass / total, 4) if total > 0 else None
        ),
        "top_feature": str(ranked["feature"].iloc[0]) if len(ranked) else None,
        "top_feature_is_known_mechanism": bool(known.iloc[0]) if len(ranked) else None,
    }


def concordance_with_known(
    mapped: pd.DataFrame,
    known_genes: list[str],
    top_n: int = 50,
    importance: pd.DataFrame | None = None,
    reference_mapped: bool | None = None,
) -> dict[str, object]:
    """How much of the model's signal corresponds to established mechanisms.

    High concordance is reassurance, not a result; the interesting rows are the
    high-importance features that map to nothing, which are either novel
    associations or — far more often — lineage markers that survived grouping.

    ``known_mechanism_fraction`` is kept, unchanged and still counted inside
    ``top_n``, because runs were pre-registered against it and a metric must
    not be redefined to make its own prediction pass.  Read it next to the
    fields :func:`rank_known_mechanisms` adds when ``importance`` is given: the
    fraction says how much of an arbitrary window is curated, the rank and the
    share say where the curated mechanism actually sits.

    ``reference_mapped`` records whether features were aligned against a
    reference at all.  ``recovered_genes`` is built from the ``maps_to`` column,
    which only alignment fills, so without a reference it is empty for a reason
    that has nothing to do with the model — and printed beside a nonzero match
    count it reads as "found nothing" rather than "never asked".  The caller
    knows which it was; this function cannot tell, so it is passed in and
    recorded rather than guessed.
    """
    top = mapped.head(top_n)
    is_known = _known_gene_test(known_genes)

    recognised = top[
        top.apply(
            lambda row: is_known(row.get("maps_to", "")) or is_known(row["feature"]),
            axis=1,
        )
    ]
    unexplained = top[~top.index.isin(recognised.index)]
    result: dict[str, object] = {
        "top_n": int(len(top)),
        "known_mechanism_features": int(len(recognised)),
        "known_mechanism_fraction": round(len(recognised) / max(len(top), 1), 3),
        "recovered_genes": sorted(
            {
                gene
                for value in recognised.get("maps_to", pd.Series(dtype=str))
                for gene in str(value).split(";")
                if gene
            }
        ),
        "unexplained_top_features": unexplained["feature"].head(10).astype(str).tolist(),
        # What the name test found, which is all there is to report when no
        # reference was aligned against. Not a substitute for `recovered_genes`:
        # a name match says the curated symbol is in the feature's name, an
        # alignment says the sequence is in the curated gene.
        "matched_genes_by_name": sorted(
            {
                gene
                for gene in known_genes
                if any(
                    gene.lower() in str(feature).lower()
                    for feature in recognised["feature"]
                )
            }
        ),
        "reference_mapped": reference_mapped,
    }
    result.update(rank_known_mechanisms(importance if importance is not None else mapped, known_genes, mapped=mapped))
    result["ranking_basis"] = (
        "all_scored_features" if importance is not None else f"top_{int(len(mapped))}"
    )
    return result
