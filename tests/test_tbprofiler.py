"""TB-Profiler integration, tested without TB-Profiler or a network.

The JSON fixtures here are trimmed copies of real 7.0.1 output — the field
names, the nesting and the HGVS spellings are as the tool emits them, not as
would be convenient. Anything invented rather than copied is marked as such,
because a parser tested only against fixtures its own author imagined is a
parser tested against its author's assumptions.

What the real output established, and what these tests therefore pin:

* a protein substitution arrives as three-letter HGVS (``p.Ser450Leu``) and
  must come out in the convention the four completed runs already use
  (``rpoB_S450L``, like AMRFinderPlus's ``parC_S80F``);
* promoter variants carry an empty ``protein_change`` and must fall back to the
  nucleotide change rather than losing their identity;
* ``freq`` is 1.0 and ``depth`` is 100 for every variant called from an
  assembly, so neither is a measurement and ``coverage`` stays missing;
* the drug is spelled ``rifampicin``, where the BV-BRC phenotypes this project
  trains on say ``rifampin``.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from amrml.annotate import (  # noqa: E402
    HIT_COLUMNS,
    ToolNotFound,
    normalise_hgvs_change,
    parse_tbprofiler,
    run_tbprofiler,
)

# A missense call, copied from 1733.662.results.json and trimmed to the keys the
# parser reads plus enough context to keep the shape honest.
RPOB = {
    "chrom": "Chromosome",
    "pos": 761155,
    "ref": "C",
    "alt": "T",
    "depth": 100,
    "freq": 1.0,
    "gene_id": "Rv0667",
    "gene_name": "rpoB",
    "type": "missense_variant",
    "change": "p.Ser450Leu",
    "nucleotide_change": "c.1349C>T",
    "protein_change": "p.Ser450Leu",
    "drugs": [
        {"drug": "rifampicin", "confidence": "Assoc w R", "source": "WHOv3"},
        {"drug": "rifapentine", "confidence": "Assoc w R", "source": "WHOv3"},
    ],
    "locus_tag": "Rv0667",
}

# A promoter variant: `protein_change` is empty, which is the case that decides
# whether the symbol keeps its identity or collapses to a bare gene name.
EIS = {
    "depth": 100,
    "freq": 1.0,
    "gene_name": "eis",
    "type": "upstream_gene_variant",
    "change": "c.-10G>A",
    "nucleotide_change": "c.-10G>A",
    "protein_change": "",
    "drugs": [{"drug": "kanamycin", "confidence": "Assoc w R", "source": "WHOv3"}],
}

KATG = {
    "depth": 100,
    "freq": 1.0,
    "gene_name": "katG",
    "type": "missense_variant",
    "change": "p.Ser315Thr",
    "protein_change": "p.Ser315Thr",
    "drugs": [{"drug": "isoniazid", "confidence": "Assoc w R", "source": "WHOv3"}],
}

SYNONYMOUS = {
    "depth": 100,
    "freq": 1.0,
    "gene_name": "rpoB",
    "type": "synonymous_variant",
    "change": "c.1302C>A",
    "protein_change": "",
}


def write_results(tmp_path: Path, **payload: object) -> Path:
    base = {
        "schema_version": "1.0.0",
        "id": "1733.662",
        "main_lineage": "lineage2",
        "drtype": "MDR-TB",
        "dr_variants": [],
        "other_variants": [],
    }
    base.update(payload)
    path = tmp_path / "results.json"
    path.write_text(json.dumps(base), encoding="utf-8")
    return path


# --------------------------------------------------------------------------- #
# The HGVS convention
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "change,expected",
    [
        # Copied from real output.
        ("p.Ser450Leu", "S450L"),
        ("p.Ser315Thr", "S315T"),
        ("p.Lys43Arg", "K43R"),
        ("p.Met306Val", "M306V"),
        ("p.Gln8*", "Q8*"),
        # Stop-lost: `Ter` is the reference residue here, not the replacement.
        # The 24 genomes included frameshift_variant&stop_lost calls.
        ("p.Ter450Ser", "*450S"),
        # Nucleotide-level changes keep their prefix: this project has no
        # convention for them, and inventing one would be unverifiable.
        ("c.-10G>A", "c.-10G>A"),
        ("c.1349C>T", "c.1349C>T"),
        ("n.1401A>G", "n.1401A>G"),
        # Constructed: forms the regex must refuse rather than mangle.
        ("p.Xaa450Leu", "p.Xaa450Leu"),
        ("p.Ser450Xaa", "p.Ser450Xaa"),
        ("p.Phe425_Gly426del", "p.Phe425_Gly426del"),
        ("", ""),
    ],
)
def test_change_is_translated_or_left_alone(change: str, expected: str) -> None:
    assert normalise_hgvs_change(change) == expected


def test_an_unrecognised_change_is_never_mangled() -> None:
    """Returning something wrong is worse than returning something long.

    A half-translated symbol would enter the feature matrix looking exactly
    like a real substitution, and nothing downstream could tell.
    """
    for odd in ("weird", "p.", "p.Ser450", "450L", "p.Ser450Leu450"):
        assert normalise_hgvs_change(odd) == odd


# --------------------------------------------------------------------------- #
# Parsing onto HIT_COLUMNS
# --------------------------------------------------------------------------- #


def test_schema_matches_the_other_tools(tmp_path: Path) -> None:
    path = write_results(tmp_path, dr_variants=[RPOB, EIS])
    frame = parse_tbprofiler(path, "1733.662")
    assert list(frame.columns) == HIT_COLUMNS
    assert len(frame) == 2
    assert (frame["genome_id"] == "1733.662").all()
    assert (frame["tool"] == "tbprofiler").all()


def test_symbols_follow_the_projects_own_convention(tmp_path: Path) -> None:
    path = write_results(tmp_path, dr_variants=[RPOB, KATG, EIS])
    symbols = list(parse_tbprofiler(path, "g1")["gene_symbol"])
    assert symbols == ["rpoB_S450L", "katG_S315T", "eis_c.-10G>A"]


def test_drugs_and_confidence_land_in_class_and_subclass(tmp_path: Path) -> None:
    path = write_results(tmp_path, dr_variants=[RPOB])
    row = parse_tbprofiler(path, "g1").iloc[0]
    assert row["gene_class"] == "rifampicin;rifapentine"
    assert row["gene_subclass"] == "Assoc w R"


def test_the_drug_spelling_is_the_tools_not_the_databases(tmp_path: Path) -> None:
    """`rifampicin` here, `rifampin` in the BV-BRC phenotypes.

    The parser must not quietly reconcile the two: whatever matches features to
    labels has to make that decision somewhere visible, and a parser silently
    renaming a tool's vocabulary is not it. This test exists to make the
    mismatch fail loudly if anyone "fixes" it here.
    """
    path = write_results(tmp_path, dr_variants=[RPOB])
    assert "rifampicin" in parse_tbprofiler(path, "g1").iloc[0]["gene_class"]


def test_identity_is_the_allele_frequency_and_coverage_is_withheld(
    tmp_path: Path,
) -> None:
    """Both columns are degenerate on assembly input, and that is recorded.

    Across the 24 genomes profiled, every one of 1,328 variants came back with
    freq 1.0 and depth 100 — TB-Profiler filling in certainty because an
    assembly has no reads. So identity is a constant and depth is a
    placeholder; writing the placeholder into a column that holds a percentage
    of reference length for the other two tools would corrupt any threshold
    over it.
    """
    path = write_results(tmp_path, dr_variants=[RPOB, EIS])
    frame = parse_tbprofiler(path, "g1")
    assert (frame["identity"] == 100.0).all()
    assert frame["coverage"].isna().all()
    assert pd.api.types.is_numeric_dtype(frame["identity"])
    assert pd.api.types.is_numeric_dtype(frame["coverage"])


def test_other_variants_are_excluded_unless_asked_for(tmp_path: Path) -> None:
    """HIT_COLUMNS is the yardstick the k-mer model is scored against.

    Widening it to uncurated variants — mostly synonymous — would make that
    comparison meaningless, so it has to be opt-in.
    """
    path = write_results(tmp_path, dr_variants=[RPOB], other_variants=[SYNONYMOUS])

    default = parse_tbprofiler(path, "g1")
    assert list(default["gene_symbol"]) == ["rpoB_S450L"]

    widened = parse_tbprofiler(path, "g1", include_other_variants=True)
    assert list(widened["gene_symbol"]) == ["rpoB_S450L", "rpoB_c.1302C>A"]
    # An uncurated variant has no catalogue entry, so no drug and no confidence.
    assert widened.iloc[1]["gene_class"] == ""
    assert widened.iloc[1]["gene_subclass"] == ""


def test_a_susceptible_genome_yields_the_empty_schema(tmp_path: Path) -> None:
    """10 of the 24 genomes profiled were susceptible with no dr_variants.

    An empty frame with the wrong columns breaks `combine_hits` far from here.
    """
    for payload in ({"dr_variants": []}, {"dr_variants": None}):
        frame = parse_tbprofiler(write_results(tmp_path, **payload), "g1")
        assert list(frame.columns) == HIT_COLUMNS
        assert frame.empty


def test_a_variant_missing_its_gene_name_falls_back_to_the_locus_tag(
    tmp_path: Path,
) -> None:
    """Constructed, not observed: defensive, since the symbol is the join key."""
    variant = {k: v for k, v in RPOB.items() if k != "gene_name"}
    frame = parse_tbprofiler(write_results(tmp_path, dr_variants=[variant]), "g1")
    assert frame.iloc[0]["gene_symbol"] == "Rv0667_S450L"


def test_annotation_is_read_when_drugs_is_absent(tmp_path: Path) -> None:
    """Real output carries both; older files in the wild carry only one."""
    variant = {k: v for k, v in RPOB.items() if k != "drugs"}
    variant["annotation"] = [{"drug": "rifampicin", "confidence": "Uncertain significance"}]
    frame = parse_tbprofiler(write_results(tmp_path, dr_variants=[variant]), "g1")
    assert frame.iloc[0]["gene_class"] == "rifampicin"
    assert frame.iloc[0]["gene_subclass"] == "Uncertain significance"


# --------------------------------------------------------------------------- #
# The caller
# --------------------------------------------------------------------------- #


def test_run_tbprofiler_says_how_to_install_it(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr("amrml.annotate.shutil.which", lambda name: None)
    with pytest.raises(ToolNotFound, match="tb-profiler"):
        run_tbprofiler(tmp_path / "g.fna", tmp_path / "out", "g1")


def test_run_tbprofiler_builds_the_verified_command(monkeypatch, tmp_path: Path) -> None:
    """`--fasta` is the point. The published docs do not list it; 7.0.1 does.

    This asserts the invocation that was verified against 24 assemblies, so
    that a later edit cannot quietly go back to a form the tool rejects.
    """
    fasta = tmp_path / "g1.fna"
    fasta.write_text(">c1\nACGT\n", encoding="utf-8")
    outdir = tmp_path / "out"
    seen: list[list[str]] = []

    monkeypatch.setattr("amrml.annotate.shutil.which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr("amrml.annotate._run", lambda cmd, log_path=None: seen.append(cmd))

    result = run_tbprofiler(fasta, outdir, "1733.662", threads=7)

    assert len(seen) == 1
    command = seen[0]
    assert command[:2] == ["tb-profiler", "profile"]
    assert "--fasta" in command
    assert command[command.index("--prefix") + 1] == "1733.662"
    assert command[command.index("--threads") + 1] == "7"
    assert command[command.index("--dir") + 1] == str(outdir)
    # Where TB-Profiler actually writes, which is what the stage script reads.
    assert result == outdir / "results" / "1733.662.results.json"
