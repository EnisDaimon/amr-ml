"""The project's headline claim, as an executable check.

On a collection with a confounded clonal expansion — one lineage resistant
through ancestry rather than any determinant — random K-fold must score
*better* than lineage-grouped folds, because it is partly scoring genomes whose
near-relatives were in training.  If this test ever fails, either the
simulation or the cross-validation code has stopped doing what the README says.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from amrml.bvbrc import harmonise_phenotypes
from amrml.evaluate import nested_cv, optimism_gap, summarise_results
from amrml.features import align_dataset
from amrml.interpret import (
    concordance_with_known,
    feature_importance,
    fit_final_model,
    map_features_to_reference,
)
from amrml.kmers import kmer_presence_matrix
from amrml.models import build_model, clamp_select_k
from amrml.population import cluster_genomes, distance_matrix, sketch_genomes
from amrml.simulate import CAUSAL_MARKERS, SimulationSpec, simulate_collection

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def confounded(tmp_path_factory):
    """A collection with one large, mechanism-free resistant lineage."""
    outdir = tmp_path_factory.mktemp("confounded")
    spec = SimulationSpec(
        n_genomes=150,
        n_lineages=14,
        genome_length=20_000,
        n_contigs=3,
        n_accessory_genes=40,
        seed=42,
    )
    truth = simulate_collection(spec, outdir)

    genomes = pd.read_csv(outdir / "genomes.tsv", sep="\t", dtype={"genome_id": str})
    phenotypes = pd.read_csv(outdir / "phenotypes.tsv", sep="\t", dtype={"genome_id": str})
    labels = harmonise_phenotypes(phenotypes, spec.antibiotic).set_index("genome_id")["label"]
    paths = {gid: outdir / "genomes" / f"{gid}.fna" for gid in genomes["genome_id"]}

    features = kmer_presence_matrix(paths, k=21, min_frequency=0.05, max_frequency=0.95)
    features, _ = features.collapse_identical()

    sketches = sketch_genomes(paths, k=21, sketch_size=400)
    clusters = cluster_genomes(distance_matrix(sketches, k=21), threshold=0.012)

    aligned, y, groups = align_dataset(features, labels, clusters)
    return {
        "dir": outdir,
        "spec": spec,
        "truth": truth,
        "genomes": genomes,
        "features": aligned,
        "y": y,
        "groups": groups,
        "clusters": clusters,
    }


def test_the_confounded_lineage_is_resistant_without_a_mechanism(confounded):
    """The simulation must actually contain the confounder being tested for."""
    truth = confounded["truth"]
    lineage = truth["confounded_lineage"]
    carriage = {entry["genome_id"]: set(entry["markers"]) for entry in truth["carriage"]}
    genomes = confounded["genomes"]

    members = genomes.loc[genomes["true_lineage"] == lineage, "genome_id"]
    assert len(members) >= 0.15 * len(genomes), "the clonal expansion should be sizeable"

    labels = pd.Series(confounded["y"], index=confounded["features"].genome_ids)
    member_labels = labels.reindex(members).dropna()
    assert member_labels.mean() > 0.85, "the confounded lineage should be mostly resistant"

    carrying = sum(
        1 for gid in member_labels.index if carriage[gid] & set(CAUSAL_MARKERS)
    )
    assert carrying / len(member_labels) < 0.25, "and mostly without a determinant"


def test_random_cv_is_more_optimistic_than_grouped_cv(confounded):
    results = [
        nested_cv(
            confounded["features"],
            confounded["y"],
            confounded["groups"],
            model_name="logistic_regression",
            scheme=scheme,
            outer_folds=4,
            inner_folds=2,
            seed=42,
            grid_scale="small",
        )
        for scheme in ("random", "phylogeny_aware")
    ]
    summary = summarise_results(results)
    gap = optimism_gap(summary).set_index("model")

    random_auroc = gap.loc["logistic_regression", "random"]
    grouped_auroc = gap.loc["logistic_regression", "phylogeny_aware"]

    assert random_auroc > 0.7, "the model should look good under random K-fold"
    assert gap.loc["logistic_regression", "optimism"] > 0.05, (
        f"expected random K-fold to be optimistic, got random={random_auroc:.3f} "
        f"grouped={grouped_auroc:.3f}"
    )


def test_grouped_folds_are_audited_clean(confounded):
    result = nested_cv(
        confounded["features"],
        confounded["y"],
        confounded["groups"],
        model_name="logistic_regression",
        scheme="phylogeny_aware",
        outer_folds=4,
        inner_folds=2,
        seed=42,
        grid_scale="small",
    )
    assert (result.leakage["shared_clusters"] == 0).all()
    assert result.leakage["n_test"].sum() == len(confounded["y"])


def test_interpretation_recovers_the_causal_markers(confounded):
    """A model that cannot find the planted determinants is not explaining much."""
    estimator, _ = build_model("logistic_regression", seed=42, grid_scale="small")
    estimator = clamp_select_k(estimator, confounded["features"].shape[1])
    model = fit_final_model(estimator, confounded["features"], confounded["y"])

    importance = feature_importance(model, confounded["features"], confounded["y"])
    mapped = map_features_to_reference(
        importance, confounded["dir"] / "reference" / "amr_markers.fasta", top_n=60
    )
    recovered = {
        gene
        for value in mapped.loc[mapped["mapped"], "maps_to"]
        for gene in str(value).split(";")
        if gene
    }
    assert recovered & set(CAUSAL_MARKERS), (
        f"no causal marker among the top features; recovered {recovered or 'nothing'}"
    )

    concordance = concordance_with_known(mapped, ["gyrA", "qnr"], top_n=60)
    assert concordance["known_mechanism_features"] >= 1
    assert 0.0 <= concordance["known_mechanism_fraction"] <= 1.0


def test_decoy_markers_do_not_dominate(confounded):
    """Markers with no effect on this drug should not top the ranking."""
    estimator, _ = build_model("logistic_regression", seed=42, grid_scale="small")
    model = fit_final_model(
        clamp_select_k(estimator, confounded["features"].shape[1]),
        confounded["features"],
        confounded["y"],
    )
    importance = feature_importance(model, confounded["features"], confounded["y"])
    mapped = map_features_to_reference(
        importance, confounded["dir"] / "reference" / "amr_markers.fasta", top_n=20
    )
    top_genes = [
        gene
        for value in mapped.loc[mapped["mapped"], "maps_to"]
        for gene in str(value).split(";")
        if gene
    ]
    causal = sum(1 for gene in top_genes if gene in CAUSAL_MARKERS)
    decoys = sum(1 for gene in top_genes if gene in set(confounded["truth"]["decoy_markers"]))
    assert causal >= decoys, f"decoys outranked causal markers: {top_genes}"


def test_np_random_is_not_used_implicitly(confounded):
    """Results must depend only on the configured seed."""
    kwargs = {
        "features": confounded["features"],
        "y": confounded["y"],
        "groups": confounded["groups"],
        "model_name": "logistic_regression",
        "scheme": "phylogeny_aware",
        "outer_folds": 4,
        "inner_folds": 2,
        "seed": 42,
        "grid_scale": "small",
    }
    np.random.seed(1)
    first = nested_cv(**kwargs).fold_metrics["auroc"].tolist()
    np.random.seed(999)
    second = nested_cv(**kwargs).fold_metrics["auroc"].tolist()
    assert first == second
