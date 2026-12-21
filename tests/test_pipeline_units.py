"""QC, annotation parsing, feature assembly and population clustering."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from amrml.annotate import (
    _space_free_path,
    combine_hits,
    parse_amrfinder,
    parse_rgi,
    scan_markers,
)
from amrml.config import Config
from amrml.features import (
    align_dataset,
    describe_dataset,
    hits_to_matrix,
    marker_presence_matrix,
    mutation_burden_matrix,
    parse_pangenome_matrix,
    split_point_mutation,
)
from amrml.population import (
    cluster_genomes,
    cluster_summary,
    distance_matrix,
    mash_distance,
    sketch_genomes,
    sketch_jaccard,
)
from amrml.qc import apply_filters, summarise_failures
from amrml.seqio import write_fasta

# --------------------------------------------------------------------------- #
# QC
# --------------------------------------------------------------------------- #

def test_qc_records_every_failure_reason():
    stats = pd.DataFrame(
        [
            {"genome_id": "good", "contigs": 100, "genome_length": 5_000_000, "n50": 100_000},
            {"genome_id": "fragmented", "contigs": 900, "genome_length": 5_000_000, "n50": 5_000},
            {"genome_id": "tiny", "contigs": 10, "genome_length": 100_000, "n50": 100_000},
        ]
    )
    config = Config(
        {"qc": {"max_contigs": 500, "min_n50": 20_000, "min_genome_length": 4_500_000}}
    )
    verdicts = apply_filters(stats, config).set_index("genome_id")

    assert verdicts.loc["good", "qc_pass"]
    assert verdicts.loc["good", "qc_reason"] == ""
    assert not verdicts.loc["fragmented", "qc_pass"]
    # Both reasons are recorded, not just the first one hit.
    assert "contigs>500" in verdicts.loc["fragmented", "qc_reason"]
    assert "n50<20000" in verdicts.loc["fragmented", "qc_reason"]
    assert verdicts.loc["tiny", "qc_reason"] == "length<4500000"

    summary = summarise_failures(apply_filters(stats, config))
    assert summary.set_index("reason").loc["contigs>500", "genomes"] == 1


def test_qc_skips_checkm_filters_when_null():
    stats = pd.DataFrame(
        [{"genome_id": "g", "contigs": 1, "genome_length": 1, "n50": 1, "checkm_completeness": 10.0}]
    )
    config = Config({"qc": {"max_contigs": 10, "min_n50": 0, "min_completeness": None}})
    assert apply_filters(stats, config).loc[0, "qc_pass"]


# --------------------------------------------------------------------------- #
# Annotation parsing
# --------------------------------------------------------------------------- #

def test_parse_amrfinder_normalises_columns(tmp_path):
    path = tmp_path / "hits.tsv"
    path.write_text(
        "Name\tElement symbol\tClass\tSubclass\t% Identity to reference sequence\t"
        "% Coverage of reference sequence\n"
        "c1\tqnrS1\tQUINOLONE\tQUINOLONE\t99.5\t100.0\n",
        encoding="utf-8",
    )
    frame = parse_amrfinder(path, "G1")
    assert frame.loc[0, "gene_symbol"] == "qnrS1"
    assert frame.loc[0, "gene_class"] == "QUINOLONE"
    assert frame.loc[0, "identity"] == pytest.approx(99.5)
    assert frame.loc[0, "tool"] == "amrfinderplus"
    assert frame.loc[0, "genome_id"] == "G1"


def test_parse_rgi_normalises_columns(tmp_path):
    path = tmp_path / "rgi.txt"
    path.write_text(
        "ORF_ID\tBest_Hit_ARO\tDrug Class\tResistance Mechanism\tBest_Identities\t"
        "Percentage Length of Reference Sequence\n"
        "orf1\toqxB\tfluoroquinolone antibiotic\tantibiotic efflux\t98.0\t99.1\n",
        encoding="utf-8",
    )
    frame = parse_rgi(path, "G1")
    assert frame.loc[0, "gene_symbol"] == "oqxB"
    assert frame.loc[0, "tool"] == "rgi"
    assert frame.loc[0, "coverage"] == pytest.approx(99.1)


def test_combine_hits_drops_duplicates_per_tool():
    frame = pd.DataFrame(
        [
            {"genome_id": "g", "gene_symbol": "qnrS1", "tool": "rgi"},
            {"genome_id": "g", "gene_symbol": "qnrS1", "tool": "rgi"},
            {"genome_id": "g", "gene_symbol": "qnrS1", "tool": "amrfinderplus"},
        ]
    )
    combined = combine_hits([frame])
    assert len(combined) == 2, "one call per tool survives; the duplicate does not"
    assert combine_hits([]).empty


def test_scan_markers_finds_inserted_sequences(collection):
    genome_id = next(iter(collection["fasta_paths"]))
    hits = scan_markers(
        collection["fasta_paths"][genome_id], collection["amr_reference"], genome_id
    )
    carriage = {e["genome_id"]: set(e["markers"]) for e in collection["truth"]["carriage"]}
    found = set(hits["gene_symbol"])
    expected = {m for m in carriage[genome_id] if not m.startswith("group_")}
    assert found == expected


# --------------------------------------------------------------------------- #
# Feature assembly
# --------------------------------------------------------------------------- #

def test_hits_to_matrix_keeps_genomes_without_hits():
    hits = pd.DataFrame(
        [{"genome_id": "g1", "gene_symbol": "qnrS1"}, {"genome_id": "g1", "gene_symbol": "oqxB"}]
    )
    matrix = hits_to_matrix(hits, ["g1", "g2"])
    assert matrix.shape == (2, 2)
    assert matrix.genome_ids == ["g1", "g2"]
    assert matrix.matrix.todense()[1].sum() == 0, "g2 must survive as an all-zero row"


def test_parse_pangenome_matrix_ignores_metadata_columns(tmp_path):
    path = tmp_path / "gene_presence_absence.csv"
    path.write_text(
        "Gene,Non-unique Gene name,Annotation,No. isolates,G1,G2,G3\n"
        'groupA,,"hypothetical",2,G1_001,,G3_001\n'
        'groupB,,"transporter",1,,G2_002,\n',
        encoding="utf-8",
    )
    matrix = parse_pangenome_matrix(path)
    assert matrix.genome_ids == ["G1", "G2", "G3"]
    assert matrix.feature_names == ["groupA", "groupB"]
    assert matrix.matrix.todense().tolist() == [[1, 0], [0, 1], [1, 0]]


def test_marker_presence_matrix_matches_truth(collection):
    matrix = marker_presence_matrix(
        collection["fasta_paths"], collection["accessory_reference"], kind="gene"
    )
    carriage = {e["genome_id"]: set(e["markers"]) for e in collection["truth"]["carriage"]}
    dense = np.asarray(matrix.matrix.todense())
    for i, genome_id in enumerate(matrix.genome_ids):
        present = {matrix.feature_names[j] for j in np.where(dense[i])[0]}
        assert present == {m for m in carriage[genome_id] if m.startswith("group_")}


def test_align_dataset_intersects_and_orders(collection):
    matrix = marker_presence_matrix(
        collection["fasta_paths"], collection["accessory_reference"]
    )
    labels = collection["labels"]
    partial = labels.iloc[: len(labels) - 5]
    clusters = pd.DataFrame(
        {"genome_id": matrix.genome_ids, "cluster": np.arange(len(matrix.genome_ids)) % 4}
    )

    aligned, y, groups = align_dataset(matrix, partial, clusters)
    assert aligned.shape[0] == len(partial)
    assert len(y) == len(groups) == len(partial)
    assert list(aligned.genome_ids) == list(partial.index[: aligned.shape[0]])

    described = describe_dataset(aligned, y, groups)
    assert described["genomes"] == aligned.shape[0]
    assert described["resistant"] + described["susceptible"] == len(y)
    assert described["clusters"] == 4


def test_align_dataset_without_clusters_makes_singletons(collection):
    matrix = marker_presence_matrix(
        collection["fasta_paths"], collection["accessory_reference"]
    )
    _, _, groups = align_dataset(matrix, collection["labels"], clusters=None)
    assert len(np.unique(groups)) == len(groups), "every genome its own group"


def test_align_dataset_raises_without_overlap(collection):
    matrix = marker_presence_matrix(
        collection["fasta_paths"], collection["accessory_reference"]
    )
    foreign = pd.Series({"not-a-genome": 1})
    with pytest.raises(ValueError, match="share no genomes"):
        align_dataset(matrix, foreign, clusters=None)


# --------------------------------------------------------------------------- #
# Population structure
# --------------------------------------------------------------------------- #

def test_mash_distance_bounds():
    assert mash_distance(1.0) == 0.0, "identical sketches are at distance zero"
    assert mash_distance(0.0) == 1.0
    assert 0 < mash_distance(0.5) < mash_distance(0.1)


def test_identical_genomes_have_zero_distance(tmp_path):
    sequence = "ACGT" * 500
    paths = {
        "a": write_fasta(tmp_path / "a.fna", [("c", sequence)]),
        "b": write_fasta(tmp_path / "b.fna", [("c", sequence)]),
    }
    sketches = sketch_genomes(paths, k=21, sketch_size=200)
    assert sketch_jaccard(sketches["a"], sketches["b"]) == 1.0
    assert distance_matrix(sketches, k=21).loc["a", "b"] == 0.0


def test_clustering_recovers_the_simulated_lineages(collection):
    """The clusters that CV groups by must correspond to real ancestry."""
    sketches = sketch_genomes(collection["fasta_paths"], k=21, sketch_size=400)
    distances = distance_matrix(sketches, k=21)
    clusters = cluster_genomes(distances, threshold=0.012)

    truth = collection["genomes"].set_index("genome_id")["true_lineage"]
    merged = clusters.assign(lineage=clusters["genome_id"].map(truth))

    # Every inferred cluster must be pure: one lineage only.
    purity = merged.groupby("cluster")["lineage"].nunique()
    assert (purity == 1).all(), "a cluster mixed two lineages"
    # And no lineage should be split across clusters.
    assert merged.groupby("lineage")["cluster"].nunique().max() == 1


def test_cluster_summary_reports_resistance_rate(collection):
    clusters = pd.DataFrame(
        {"genome_id": list(collection["labels"].index), "cluster": [0, 1] * (len(collection["labels"]) // 2)}
    )
    summary = cluster_summary(clusters, collection["labels"])
    assert set(summary.columns) == {"cluster", "genomes", "resistant", "resistance_rate"}
    assert summary["genomes"].sum() == len(clusters)
    assert ((summary["resistance_rate"] >= 0) & (summary["resistance_rate"] <= 1)).all()


def _hits(rows: list[tuple[str, str]]) -> pd.DataFrame:
    return pd.DataFrame(rows, columns=["genome_id", "gene_symbol"])


def test_point_mutation_names_are_split_from_plain_gene_names() -> None:
    assert split_point_mutation("gyrA_S83I") == ("gyrA", "S83I")
    assert split_point_mutation("ompK36_A16QfsTer16") == ("ompK36", "A16QfsTer16")
    # A deletion spanning two residues keeps its second underscore.
    assert split_point_mutation("ramR_Y59_M133del") == ("ramR", "Y59_M133del")
    assert split_point_mutation("oqxA") is None
    assert split_point_mutation("aac(6')-Ib-cr5") is None
    # A nucleotide-level promoter call is not a protein substitution.
    assert split_point_mutation("blaSHV_C-112A") is None


def test_mutation_burden_counts_substitutions_as_thresholds() -> None:
    hits = _hits(
        [
            ("g1", "gyrA_S83I"),
            ("g1", "gyrA_D87N"),
            ("g1", "parC_S80I"),
            ("g2", "gyrA_S83I"),
            ("g3", "oqxA"),
        ]
    )

    burden = mutation_burden_matrix(hits, ["g1", "g2", "g3"], max_count=4)
    dense = pd.DataFrame(
        burden.matrix.todense(), index=burden.genome_ids, columns=burden.feature_names
    )

    assert list(dense.columns) == ["gyrA>=1", "gyrA>=2", "parC>=1"]
    assert dense.loc["g1"].tolist() == [1, 1, 1]
    assert dense.loc["g2"].tolist() == [1, 0, 0]
    assert dense.loc["g3"].tolist() == [0, 0, 0]


def test_mutation_burden_groups_sum_across_genes() -> None:
    hits = _hits(
        [
            ("g1", "gyrA_S83I"),
            ("g1", "parC_S80I"),
            ("g2", "parE_S458A"),
            ("g3", "gyrA_D87N"),
            ("g4", "gyrA_S83I"),
            ("g4", "parE_S458A"),
        ]
    )

    burden = mutation_burden_matrix(
        hits, ["g1", "g2", "g3", "g4"], groups={"qrdr": ["gyrA", "parC", "parE"]}
    )
    dense = pd.DataFrame(
        burden.matrix.todense(), index=burden.genome_ids, columns=burden.feature_names
    )

    assert dense["qrdr>=1"].tolist() == [1, 1, 1, 1]
    assert dense["qrdr>=2"].tolist() == [1, 0, 0, 1]


def test_mutation_burden_ignores_a_substitution_reported_twice() -> None:
    hits = _hits([("g1", "gyrA_S83I"), ("g1", "gyrA_S83I")])

    burden = mutation_burden_matrix(hits, ["g1"], max_count=4)

    assert burden.feature_names == ["gyrA>=1"]


def test_mutation_burden_is_capped_at_max_count() -> None:
    hits = _hits([("g1", f"gyrA_S8{i}I") for i in range(5)])

    burden = mutation_burden_matrix(hits, ["g1"], max_count=2)

    assert burden.feature_names == ["gyrA>=1", "gyrA>=2"]


def test_mutation_burden_is_empty_when_nothing_was_called() -> None:
    burden = mutation_burden_matrix(_hits([("g1", "oqxA")]), ["g1"])

    assert burden.shape == (1, 0)


def test_a_group_that_duplicates_a_gene_exactly_is_dropped() -> None:
    # Every genome with a QRDR substitution has it in gyrA, so `qrdr>=1` would
    # be the same column as `gyrA>=1` — and a penalised model would split one
    # coefficient across the pair.
    hits = _hits([("g1", "gyrA_S83I"), ("g2", "gyrA_D87N"), ("g3", "oqxA")])

    burden = mutation_burden_matrix(
        hits, ["g1", "g2", "g3"], groups={"qrdr": ["gyrA", "parC", "parE"]}
    )

    assert burden.feature_names == ["gyrA>=1"]


def test_two_genes_that_merely_coincide_are_both_kept() -> None:
    # parC and gyrA agree on this toy collection; on the next one they will not,
    # and they are separate facts either way.
    hits = _hits([("g1", "gyrA_S83I"), ("g1", "parC_S80I"), ("g2", "oqxA")])

    burden = mutation_burden_matrix(hits, ["g1", "g2"])

    assert burden.feature_names == ["gyrA>=1", "parC>=1"]


# --------------------------------------------------------------------------- #
# StxTyper's unquoted input path
# --------------------------------------------------------------------------- #


def test_space_free_path_passes_clean_paths_through(tmp_path):
    """A path with no whitespace is handed back untouched — no symlink, no copy."""
    fasta = tmp_path / "562.15162.fna"
    fasta.write_text(">c1\nACGT\n", encoding="utf-8")
    with _space_free_path(fasta) as staged:
        assert staged == fasta


def test_space_free_path_hides_spaces_from_stxtyper(tmp_path):
    """A path containing a space is replaced by a whitespace-free symlink.

    StxTyper 1.0.45 interpolates this path into an unquoted shell command, so a
    space silently breaks AMRFinderPlus — but only for ``--organism Escherichia``,
    which is the one organism that triggers the Shiga-toxin step. The regression
    this guards is therefore invisible on K. pneumoniae.
    """
    spaced = tmp_path / "Application Support" / "genomes"
    spaced.mkdir(parents=True)
    fasta = spaced / "562.15162.fna"
    fasta.write_text(">c1\nACGT\n", encoding="utf-8")

    with _space_free_path(fasta) as staged:
        assert staged != fasta
        assert not any(char.isspace() for char in str(staged))
        assert staged.name == fasta.name
        # It must still be the same bytes, or the annotation is of nothing.
        assert staged.read_text(encoding="utf-8") == ">c1\nACGT\n"
        staged_dir = staged.parent

    # And the staging directory is cleaned up when the block exits.
    assert not staged_dir.exists()
    assert fasta.exists()
