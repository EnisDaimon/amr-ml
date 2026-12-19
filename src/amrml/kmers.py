"""Canonical k-mer counting.

For real collections the workflow prefers ``unitig-counter`` or DBGWAS, which
collapse the de Bruijn graph into unitigs and keep the feature count tractable.
This module is the dependency-free fallback used by the test profile, and the
place where canonicalisation is defined for the rest of the pipeline.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
from scipy import sparse

from .matrices import FeatureMatrix
from .seqio import concat_sequence

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def canonical(kmer: str) -> str:
    """Return the lexicographically smaller of a k-mer and its complement.

    A genome's two strands are the same evidence, so both must map to one
    feature or every real signal is split across two columns.
    """
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc


def iter_kmers(sequence: str, k: int) -> set[str]:
    """Canonical k-mers of *sequence*, skipping any window containing ``N``."""
    kmers: set[str] = set()
    limit = len(sequence) - k + 1
    for start in range(max(limit, 0)):
        window = sequence[start : start + k]
        if "N" in window:
            continue
        kmers.add(canonical(window))
    return kmers


def stable_hash(text: str) -> int:
    """64-bit hash that is stable across processes and Python versions.

    ``hash()`` is salted per interpreter, which would make sketches — and so
    the population structure — irreproducible between runs.
    """
    return int.from_bytes(hashlib.blake2b(text.encode(), digest_size=8).digest(), "big")


def genome_kmers(fasta_path: str | Path, k: int) -> set[str]:
    """Canonical k-mer set of an assembly, contigs joined by ``N``."""
    return iter_kmers(concat_sequence(fasta_path, separator="N" * k), k)


def kmer_presence_matrix(
    fasta_paths: dict[str, Path | str],
    k: int = 31,
    min_frequency: float = 0.0,
    max_frequency: float = 1.0,
) -> FeatureMatrix:
    """Build a genome x k-mer presence matrix.

    Memory scales with the union of all k-mers, so this is only appropriate for
    small collections or short sequences; see the module docstring.
    """
    per_genome: dict[str, set[str]] = {
        genome_id: genome_kmers(path, k) for genome_id, path in fasta_paths.items()
    }
    genome_ids = list(per_genome)

    counts: dict[str, int] = {}
    for kmers in per_genome.values():
        for kmer in kmers:
            counts[kmer] = counts.get(kmer, 0) + 1

    n_genomes = len(genome_ids)
    keep = [
        kmer
        for kmer, count in counts.items()
        if min_frequency <= count / max(n_genomes, 1) <= max_frequency
    ]
    keep.sort()
    column_of = {kmer: j for j, kmer in enumerate(keep)}

    rows: list[int] = []
    cols: list[int] = []
    for i, genome_id in enumerate(genome_ids):
        for kmer in per_genome[genome_id]:
            j = column_of.get(kmer)
            if j is not None:
                rows.append(i)
                cols.append(j)

    matrix = sparse.coo_matrix(
        (np.ones(len(rows), dtype=np.int8), (rows, cols)),
        shape=(n_genomes, len(keep)),
        dtype=np.int8,
    ).tocsr()
    return FeatureMatrix(matrix=matrix, genome_ids=genome_ids, feature_names=keep, kind="kmer")


def parse_unitig_matrix(path: str | Path) -> FeatureMatrix:
    """Read a ``unitig-counter`` / DBGWAS presence matrix.

    Expected format is one unitig per line: the unitig sequence, a space, then
    ``genome:1`` entries separated by spaces — the ``unitigs.txt`` layout
    produced by ``unitig-counter -strains ... -output``.
    """
    unitigs: list[str] = []
    observed: list[list[str]] = []
    genome_order: list[str] = []
    seen: set[str] = set()

    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line or "|" not in line:
                continue
            unitig, _, carriers = line.partition("|")
            genomes = [entry.split(":")[0] for entry in carriers.split() if ":" in entry]
            unitigs.append(unitig.strip())
            observed.append(genomes)
            for genome in genomes:
                if genome not in seen:
                    seen.add(genome)
                    genome_order.append(genome)

    row_of = {genome: i for i, genome in enumerate(genome_order)}
    rows: list[int] = []
    cols: list[int] = []
    for j, genomes in enumerate(observed):
        for genome in genomes:
            rows.append(row_of[genome])
            cols.append(j)

    matrix = sparse.coo_matrix(
        (np.ones(len(rows), dtype=np.int8), (rows, cols)),
        shape=(len(genome_order), len(unitigs)),
        dtype=np.int8,
    ).tocsr()
    return FeatureMatrix(
        matrix=matrix, genome_ids=genome_order, feature_names=unitigs, kind="unitig"
    )
