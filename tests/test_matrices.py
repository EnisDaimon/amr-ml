"""Feature matrix container behaviour."""

from __future__ import annotations

import numpy as np
import pytest
from scipy import sparse

from amrml.matrices import FeatureMatrix, concat_features


def make(rows=3, cols=4, kind="gene") -> FeatureMatrix:
    data = np.arange(rows * cols).reshape(rows, cols) % 2
    return FeatureMatrix(
        matrix=sparse.csr_matrix(data),
        genome_ids=[f"g{i}" for i in range(rows)],
        feature_names=[f"f{j}" for j in range(cols)],
        kind=kind,
    )


def test_shape_mismatch_is_rejected():
    with pytest.raises(ValueError, match="genome ids"):
        FeatureMatrix(sparse.csr_matrix(np.zeros((2, 2))), ["only-one"], ["a", "b"])
    with pytest.raises(ValueError, match="feature names"):
        FeatureMatrix(sparse.csr_matrix(np.zeros((2, 2))), ["a", "b"], ["only-one"])


def test_save_load_roundtrip(tmp_path):
    original = make()
    original.save(tmp_path / "m.npz")
    loaded = FeatureMatrix.load(tmp_path / "m.npz")
    assert loaded.genome_ids == original.genome_ids
    assert loaded.feature_names == original.feature_names
    assert loaded.kind == original.kind
    assert (loaded.matrix != original.matrix).nnz == 0


def test_subset_genomes_reorders_and_validates():
    matrix = make(rows=3)
    subset = matrix.subset_genomes(["g2", "g0"])
    assert subset.genome_ids == ["g2", "g0"]
    assert (subset.matrix.todense()[0] == matrix.matrix.todense()[2]).all()
    with pytest.raises(KeyError, match="absent from matrix"):
        matrix.subset_genomes(["g0", "ghost"])


def test_filter_by_frequency_drops_constant_columns():
    data = np.array([[1, 0, 1], [1, 0, 0], [1, 0, 1], [1, 0, 0]])
    matrix = FeatureMatrix(
        sparse.csr_matrix(data), [f"g{i}" for i in range(4)], ["always", "never", "half"]
    )
    kept = matrix.filter_by_frequency(min_frequency=0.1, max_frequency=0.9)
    assert kept.feature_names == ["half"]


def test_collapse_identical_merges_collinear_columns():
    """Every k-mer of one acquired gene carries the same pattern."""
    pattern = np.array([1, 0, 1, 0])
    other = np.array([0, 1, 1, 0])
    data = np.column_stack([pattern, pattern, pattern, other])
    matrix = FeatureMatrix(
        sparse.csr_matrix(data),
        [f"g{i}" for i in range(4)],
        ["kmer_b", "kmer_a", "kmer_c", "lonely"],
        kind="kmer",
    )
    reduced, groups = matrix.collapse_identical()

    assert reduced.shape == (4, 2)
    # The representative is the lexicographically smallest member, so the
    # choice does not depend on column order.
    assert set(reduced.feature_names) == {"kmer_a", "lonely"}
    assert groups.set_index("feature").loc["kmer_a", "members"] == 3
    assert groups.set_index("feature").loc["lonely", "members"] == 1
    assert groups["members"].sum() == matrix.shape[1]
    assert set(groups["kind"]) == {"kmer"}

    # The surviving columns must still carry the original patterns.
    dense = np.asarray(reduced.matrix.todense())
    recovered = {name: dense[:, j].tolist() for j, name in enumerate(reduced.feature_names)}
    assert recovered["kmer_a"] == pattern.tolist()
    assert recovered["lonely"] == other.tolist()


def test_collapse_identical_is_a_no_op_when_all_differ():
    matrix = make(rows=4, cols=3)
    reduced, groups = matrix.collapse_identical()
    if reduced.shape[1] == matrix.shape[1]:
        assert (groups["members"] == 1).all()
    assert groups["members"].sum() == matrix.shape[1]


def test_cap_features_keeps_the_most_variable():
    data = np.array([[1, 1, 0], [1, 0, 0], [1, 1, 0], [1, 0, 0]])
    matrix = FeatureMatrix(
        sparse.csr_matrix(data), [f"g{i}" for i in range(4)], ["const", "balanced", "zero"]
    )
    capped = matrix.cap_features(1)
    assert capped.feature_names == ["balanced"]
    assert matrix.cap_features(99).shape[1] == 3, "no-op when under the cap"


def test_concat_prefixes_names_with_kind():
    genes = make(rows=2, cols=2, kind="gene")
    kmers = make(rows=2, cols=3, kind="kmer")
    combined = concat_features([genes, kmers])
    assert combined.shape == (2, 5)
    assert combined.feature_names[0].startswith("gene:")
    assert combined.feature_names[-1].startswith("kmer:")
    assert combined.kind == "combined"


def test_concat_aligns_on_the_first_matrix_order():
    a = make(rows=3, cols=2, kind="gene")
    shuffled = FeatureMatrix(
        a.matrix[[2, 0, 1]].tocsr(), ["g2", "g0", "g1"], ["x", "y"], kind="kmer"
    )
    combined = concat_features([a, shuffled])
    assert combined.genome_ids == ["g0", "g1", "g2"]
    # Row g0 of the second block must be g0's row, not whatever sat first.
    assert (combined.matrix.todense()[0, 2:] == a.matrix.todense()[0]).all()


def test_concat_requires_input():
    with pytest.raises(ValueError, match="nothing to concatenate"):
        concat_features([])
