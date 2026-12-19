"""Re-labelling an annotated collection for a second antibiotic.

The network part is not exercised here. What is: the timestamp arithmetic that
decides whether Snakemake re-annotates 708 genomes, which is the whole point of
the script and the one thing that fails silently and expensively.
"""

from __future__ import annotations

import importlib.util
import pathlib

import pytest

MODULE_PATH = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "reuse_collection.py"
_spec = importlib.util.spec_from_file_location("reuse_collection", MODULE_PATH)
reuse = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(reuse)


def _collection(root: pathlib.Path) -> pathlib.Path:
    hits = root / "02_annotate" / "hits"
    hits.mkdir(parents=True)
    for genome in ("573.1", "573.2"):
        (hits / f"{genome}.tsv").write_text("gene_symbol\n")
    fetch = root / "01_fetch"
    fetch.mkdir(parents=True)
    for name in reuse.DEPENDENCY_ORDER:
        (root / name).write_text("x\n")
    return hits


def test_stage_one_ends_up_older_than_the_annotations(tmp_path: pathlib.Path) -> None:
    hits = _collection(tmp_path)

    reuse._age_before_annotations(tmp_path, hits)

    oldest_hit = min(path.stat().st_mtime for path in hits.glob("*.tsv"))
    for name in reuse.DEPENDENCY_ORDER:
        assert (tmp_path / name).stat().st_mtime < oldest_hit


def test_stage_one_keeps_its_own_dependency_order(tmp_path: pathlib.Path) -> None:
    hits = _collection(tmp_path)

    reuse._age_before_annotations(tmp_path, hits)

    stamps = [(tmp_path / name).stat().st_mtime for name in reuse.DEPENDENCY_ORDER]
    assert stamps == sorted(stamps), "labels must not be newer than the files built from them"


def test_missing_annotations_are_an_error_not_a_silent_rebuild(tmp_path: pathlib.Path) -> None:
    _collection(tmp_path)
    empty = tmp_path / "02_annotate" / "nothing"
    empty.mkdir()

    with pytest.raises(SystemExit):
        reuse._age_before_annotations(tmp_path, empty)


def test_link_replaces_whatever_is_already_there(tmp_path: pathlib.Path) -> None:
    source = tmp_path / "source"
    source.mkdir()
    (source / "573.1.fna").write_text(">x\nACGT\n")
    target = tmp_path / "target" / "genomes"
    target.mkdir(parents=True)
    (target / "stale.fna").write_text("stale\n")

    reuse._link(source, target)

    assert target.is_symlink()
    assert not (target / "stale.fna").exists()
    assert (target / "573.1.fna").read_text().startswith(">x")
