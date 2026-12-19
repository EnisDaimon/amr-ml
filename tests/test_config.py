"""Configuration loading, the ``extends`` chain, and dotted access."""

from __future__ import annotations

import pytest
import yaml

from amrml.config import deep_merge, load_config


def write(path, data):
    path.write_text(yaml.safe_dump(data), encoding="utf-8")
    return path


def test_deep_merge_recurses_without_mutating():
    base = {"a": {"b": 1, "c": 2}, "d": 3}
    override = {"a": {"c": 99}}
    merged = deep_merge(base, override)
    assert merged == {"a": {"b": 1, "c": 99}, "d": 3}
    assert base["a"]["c"] == 2, "deep_merge must not mutate its inputs"


def test_dotted_get_and_require(tmp_path):
    path = write(tmp_path / "c.yaml", {"model": {"cv": {"outer_folds": 7}}})
    config = load_config(path)
    assert config.get("model.cv.outer_folds") == 7
    assert config.get("model.cv.missing", "fallback") == "fallback"
    assert config.get("nope.nope") is None
    with pytest.raises(KeyError):
        config.require("model.cv.missing")


def test_extends_inherits_and_overrides(tmp_path):
    write(tmp_path / "base.yaml", {"data": {"antibiotic": "cipro", "max_genomes": 5000}})
    child = write(
        tmp_path / "child.yaml",
        {"extends": "base.yaml", "data": {"max_genomes": 10}, "project": {"seed": 1}},
    )
    config = load_config(child)
    assert config.get("data.antibiotic") == "cipro", "inherited key must survive"
    assert config.get("data.max_genomes") == 10, "child key must win"
    assert config.seed == 1
    assert config.get("extends") is None, "'extends' must not leak into the config"


def test_circular_extends_is_rejected(tmp_path):
    write(tmp_path / "a.yaml", {"extends": "b.yaml"})
    write(tmp_path / "b.yaml", {"extends": "a.yaml"})
    with pytest.raises(ValueError, match="circular"):
        load_config(tmp_path / "a.yaml")


def test_explicit_null_is_preserved(tmp_path):
    """`qc.min_completeness: null` must disable the filter, not fall back."""
    path = write(tmp_path / "c.yaml", {"qc": {"min_completeness": None}})
    config = load_config(path)
    assert config.get("qc.min_completeness", 95.0) is None


def test_repository_configs_load(repo_root):
    """The shipped configurations must both parse and agree on structure."""
    base = load_config(repo_root / "config.yaml")
    test = load_config(repo_root / "config.test.yaml")
    assert base.get("data.source") == "bvbrc"
    assert test.get("data.source") == "simulated"
    # Inherited through `extends` rather than restated:
    assert test.get("data.antibiotic") == base.get("data.antibiotic")
    assert test.get("interpret.known_genes") == base.get("interpret.known_genes")
