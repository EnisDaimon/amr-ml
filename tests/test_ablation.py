"""The co-resistance ablation: which features it removes, and from where.

This measurement carries the project's sharpest claim — that phylogeny-aware
cross-validation is necessary but not sufficient — so the part that decides
*which features count as the off-target class* is worth testing directly. It is
a string match over feature names, and a string match that silently matches
nothing produces a clean-looking ablation of an empty set.

What these tests do *not* cover is worth stating, because it was the mistake
actually waiting to be made. The S. aureus profile inherited a burden group
called ``qrdr`` whose genes were ``[gyrA, parC, parE]``; in staphylococci the
topoisomerase IV subunits are grlA and grlB, so the inherited group would have
matched almost nothing and the emptiness would have looked like a finding about
the species. No test over the configuration can catch that: ``parC`` is a
perfectly well-formed gene name and only the species says it is the wrong one.
The guard has to compare the declared groups against the features a run
actually built, which needs a run's artefacts and lives in
``test_documented_numbers.py``. That guard is what caught it: the S. aureus
matrix contains ``mut_burden:parC>=1`` and no ``grlA`` anything, because
AMRFinderPlus uses the parC/parE symbols for this species too.
"""

from __future__ import annotations

import argparse
import importlib.util
import pathlib
import sys

import pytest
import yaml

MODULE_PATH = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "coresistance_ablation.py"
_spec = importlib.util.spec_from_file_location("coresistance_ablation", MODULE_PATH)
ablation = importlib.util.module_from_spec(_spec)
# Registered before execution, not after: @dataclasses.dataclass resolves the
# defining class's module through sys.modules while the class body is being
# processed, and a module loaded from a path is not there by default.
sys.modules["coresistance_ablation"] = ablation
_spec.loader.exec_module(ablation)

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from amrml.config import load_config  # noqa: E402


def _profiles_declaring_an_ablation() -> list[str]:
    """Profiles whose merged configuration carries an ``interpret.ablation``.

    Resolved rather than read: the profiles inherit from one another, so a
    block set in a parent belongs to every child. Computed at import time so
    the parametrised tests below produce cases instead of skips — a skip in
    this file would be indistinguishable from a profile nobody checked.
    """
    found = []
    for path in sorted(ROOT.glob("config*.yaml")):
        if load_config(path).get("interpret.ablation"):
            found.append(path.name)
    return found


ABLATION_PROFILES = _profiles_declaring_an_ablation()


def _args(**overrides: object) -> argparse.Namespace:
    base = {"drop_prefix": None, "drop_group": None, "label": None, "model": None}
    base.update(overrides)
    return argparse.Namespace(**base)


class _FakeConfig:
    def __init__(self, block: object) -> None:
        self._block = block

    def get(self, path: str, default: object = None) -> object:
        return self._block if path == "interpret.ablation" else default


def test_gene_prefixes_match_the_token_after_the_colon() -> None:
    assert ablation.is_off_target("amr_gene:gyrA_T83I", ("gyrA",), ())
    assert ablation.is_off_target("amr_gene:grlA_S80F", ("grlA",), ())
    # mecA must survive an ablation of the fluoroquinolone class: the whole
    # point of the S. aureus run is to compare the two.
    assert not ablation.is_off_target("amr_gene:mecA", ("gyrA", "grlA", "grlB"), ())


def test_matching_is_a_prefix_not_a_substring() -> None:
    """``startswith``, so a prefix never matches in the middle of a symbol.

    This is the opposite convention from ``known_genes``, which matches
    case-insensitive *substrings* — the difference that put acrF into 687 of
    717 E. coli genomes. Anyone reading one rule should not assume the other.
    """
    assert not ablation.is_off_target("amr_gene:blaOXA-gyrA", ("gyrA",), ())
    assert ablation.is_off_target("amr_gene:GYRA_D87N", ("gyra",), ())


def test_burden_groups_match_the_group_name_before_the_threshold() -> None:
    assert ablation.is_off_target("mut_burden:qrdr>=2", (), ("qrdr",))
    assert ablation.is_off_target("mut_burden:QRDR>=1", (), ("qrdr",))
    assert not ablation.is_off_target("mut_burden:pbp>=2", (), ("qrdr",))
    # A gene prefix must not reach into a burden feature, nor a group into a gene.
    assert not ablation.is_off_target("mut_burden:qrdr>=2", ("gyrA",), ())
    assert not ablation.is_off_target("amr_gene:qrdr_x", (), ("qrdr",))


def test_a_feature_name_without_a_kind_is_never_ablated() -> None:
    assert not ablation.is_off_target("gyrA_T83I", ("gyrA",), ())


def test_the_spec_comes_from_the_config_when_no_flags_are_given() -> None:
    spec = ablation.resolve_spec(
        _FakeConfig(
            {
                "label": "fluoroquinolone",
                "gene_prefixes": ["gyrA", "grlA"],
                "burden_groups": ["qrdr"],
                "model": "logistic_regression",
            }
        ),
        _args(),
    )
    assert spec.label == "fluoroquinolone"
    assert spec.gene_prefixes == ("gyrA", "grlA")
    assert spec.burden_groups == ("qrdr",)
    assert spec.model == "logistic_regression"


def test_flags_override_the_config() -> None:
    """An exploratory second ablation on a finished run must not need a config edit."""
    spec = ablation.resolve_spec(
        _FakeConfig({"label": "fluoroquinolone", "gene_prefixes": ["gyrA"]}),
        _args(drop_prefix=["erm", "msr"], label="macrolide", model="gradient_boosting"),
    )
    assert spec.label == "macrolide"
    assert spec.gene_prefixes == ("erm", "msr")
    assert spec.model == "gradient_boosting"


def test_an_ablation_of_nothing_is_an_error_not_an_empty_result() -> None:
    with pytest.raises(SystemExit, match="no ablation defined"):
        ablation.resolve_spec(_FakeConfig(None), _args())


def test_some_profile_declares_an_ablation() -> None:
    """Guards the two parametrised tests below against quietly emptying out."""
    assert ABLATION_PROFILES, "no profile declares interpret.ablation"


@pytest.mark.parametrize("profile", ABLATION_PROFILES)
def test_every_ablated_burden_name_can_match_a_real_feature(profile: str) -> None:
    """``burden_groups`` matches the token before ``>=``, which is usually a gene.

    This is the part that was misread once already. ``mutation_burden_matrix``
    builds a threshold feature per *gene* with a reported substitution, and
    additionally per configured *group* — but it drops a group column that
    exactly duplicates one of its own genes. So on a collection where a group
    reduces to a single gene, ``mut_burden:qrdr>=1`` never exists and only
    ``mut_burden:gyrA>=1`` does.

    A profile must therefore be free to name genes here, not just groups, and
    naming both is the robust choice. What is *not* acceptable is a name that
    is neither a configured group nor a gene inside one: that matches nothing
    and reports a clean ablation of the gene prefixes alone.
    """
    config = load_config(ROOT / profile)
    block = config.get("interpret.ablation")
    groups = config.get("features.mutation_burden.groups", {})
    members = {gene.lower() for genes in groups.values() for gene in genes}
    for name in block.get("burden_groups", []):
        assert name in groups or name.lower() in members, (
            f"{profile} ablates burden name {name!r}, which is neither a group "
            f"in features.mutation_burden.groups ({sorted(groups)}) nor a gene "
            f"inside one ({sorted(members)}) — it can match no feature"
        )


@pytest.mark.parametrize("profile", ABLATION_PROFILES)
def test_the_two_ablation_halves_describe_one_drug_class(profile: str) -> None:
    """The gene prefixes and the burden names must be the same class twice.

    A profile ablates acquired genes by prefix and substitution counts by
    name; they are meant to be one drug class seen two ways. A burden name that
    is a gene should therefore itself match one of the prefixes, and a burden
    name that is a group should contain such a gene. Disjoint halves mean two
    different things are being removed under one label.

    This is a weaker check than it looks, and named for what it does. It is
    satisfied class-wide rather than per-gene, so it cannot tell that a gene
    symbol is wrong *for the species* — only that the two blocks talk about the
    same thing. See the module docstring for the guard that can.
    """
    config = load_config(ROOT / profile)
    block = config.get("interpret.ablation")
    if not block.get("burden_groups") or not block.get("gene_prefixes"):
        return
    prefixes = tuple(p.lower() for p in block["gene_prefixes"])
    groups = config.get("features.mutation_burden.groups", {})
    for name in block["burden_groups"]:
        genes = [g.lower() for g in groups.get(name, [name])]
        assert any(gene.startswith(prefixes) for gene in genes), (
            f"{profile}: ablated burden name {name!r} resolves to {genes}, none "
            f"of which matches the ablated gene prefixes {list(prefixes)} — the "
            f"two halves of the ablation describe different drug classes"
        )


def test_the_yaml_profiles_all_parse() -> None:
    """Cheap, and the ablation blocks were hand-written into four of them."""
    for path in sorted(ROOT.glob("config*.yaml")):
        assert isinstance(yaml.safe_load(path.read_text()), dict), path.name
