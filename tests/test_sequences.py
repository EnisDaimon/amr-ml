"""FASTA I/O, assembly statistics and k-mer handling."""

from __future__ import annotations

from amrml.kmers import (
    canonical,
    iter_kmers,
    kmer_presence_matrix,
    reverse_complement,
    stable_hash,
)
from amrml.seqio import assembly_stats, concat_sequence, read_fasta, write_fasta


def test_fasta_roundtrip(tmp_path):
    records = [("contig1 description here", "ACGTACGTAC"), ("contig2", "TTTTGGGG")]
    path = write_fasta(tmp_path / "x.fna", records, line_width=4)
    assert list(read_fasta(path)) == records


def test_lowercase_input_is_upper_cased(tmp_path):
    path = tmp_path / "soft.fna"
    path.write_text(">c1\nacgtNNacgt\n", encoding="utf-8")
    assert list(read_fasta(path)) == [("c1", "ACGTNNACGT")]


def test_assembly_stats_n50(tmp_path):
    # Lengths 50, 30, 20: half of 100 is reached inside the 50 bp contig.
    path = write_fasta(
        tmp_path / "a.fna",
        [("c1", "A" * 50), ("c2", "C" * 30), ("c3", "G" * 20)],
    )
    stats = assembly_stats(path)
    assert stats["contigs"] == 3
    assert stats["genome_length"] == 100
    assert stats["n50"] == 50
    assert stats["gc_content"] == 50.0


def test_concat_sequence_joins_with_separator(tmp_path):
    path = write_fasta(tmp_path / "a.fna", [("c1", "AAA"), ("c2", "CCC")])
    assert concat_sequence(path, separator="N") == "AAANCCC"


def test_reverse_complement_and_canonical():
    assert reverse_complement("ACGTN") == "NACGT"
    # A k-mer and its reverse complement must collapse to one feature.
    assert canonical("AAAC") == canonical(reverse_complement("AAAC"))
    assert canonical("AAAC") == "AAAC"
    assert canonical("GTTT") == "AAAC"


def test_iter_kmers_skips_ambiguous_windows():
    kmers = iter_kmers("AAANAAA", 3)
    assert kmers == {"AAA"}, "windows containing N must be discarded"
    assert iter_kmers("ACGT", 5) == set(), "k longer than the sequence yields nothing"


def test_stable_hash_is_deterministic():
    """Sketches must reproduce across processes, so the hash cannot be salted."""
    assert stable_hash("ACGT") == stable_hash("ACGT")
    assert stable_hash("ACGT") != stable_hash("ACGA")
    assert stable_hash("ACGT") == 7709943883382682183


def test_kmer_matrix_presence_and_frequency_filter(tmp_path):
    paths = {
        "g1": write_fasta(tmp_path / "g1.fna", [("c", "ACGTACGTAA")]),
        "g2": write_fasta(tmp_path / "g2.fna", [("c", "ACGTACGTAA")]),
        "g3": write_fasta(tmp_path / "g3.fna", [("c", "TTTTTTTTTT")]),
    }
    matrix = kmer_presence_matrix(paths, k=4)
    assert matrix.shape[0] == 3
    assert set(matrix.genome_ids) == {"g1", "g2", "g3"}
    assert matrix.matrix.max() == 1, "the matrix is presence/absence, not counts"

    # g1 and g2 are identical, so they must share every k-mer.
    dense = matrix.matrix.todense()
    assert (dense[0] == dense[1]).all()

    # Keeping only k-mers in 50-90% of genomes drops g3's private k-mer and
    # anything universal.
    filtered = matrix.filter_by_frequency(min_frequency=0.5, max_frequency=0.9)
    counts = filtered.matrix.sum(axis=0)
    assert all(2 <= int(c) <= 2 for c in counts.flat) or filtered.shape[1] == 0
