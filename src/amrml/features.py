"""Feature construction: pan-genome, curated AMR genes, and dataset assembly."""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from .annotate import scan_markers
from .matrices import FeatureMatrix

LOGGER = logging.getLogger(__name__)

#: Metadata columns emitted by Roary and Panaroo before the genome columns.
_PANGENOME_METADATA = {
    "gene",
    "non-unique gene name",
    "annotation",
    "no. isolates",
    "no. sequences",
    "avg sequences per isolate",
    "genome fragment",
    "order within fragment",
    "accessory fragment",
    "accessory order with fragment",
    "qc",
    "min group size nuc",
    "max group size nuc",
    "avg group size nuc",
}


def parse_pangenome_matrix(path: str | Path) -> FeatureMatrix:
    """Read a Roary/Panaroo ``gene_presence_absence.csv`` into a binary matrix.

    Both tools put gene clusters in rows and genomes in columns, with a
    tool-dependent number of leading metadata columns; a cell is non-empty when
    the gene is present.
    """
    frame = pd.read_csv(path, dtype=str, low_memory=False)
    gene_column = frame.columns[0]
    genome_columns = [
        column for column in frame.columns if column.strip().lower() not in _PANGENOME_METADATA
    ]
    if not genome_columns:
        raise ValueError(f"no genome columns found in {path}")

    present = frame[genome_columns].notna() & (frame[genome_columns] != "")
    matrix = sparse.csr_matrix(present.to_numpy(dtype=np.int8).T)
    return FeatureMatrix(
        matrix=matrix,
        genome_ids=[column.strip() for column in genome_columns],
        feature_names=frame[gene_column].astype(str).tolist(),
        kind="gene",
    )


def marker_presence_matrix(
    fasta_paths: dict[str, Path | str], reference_fasta: str | Path, kind: str = "gene"
) -> FeatureMatrix:
    """Build a presence matrix by scanning assemblies for reference markers.

    The test-profile stand-in for a pan-genome run.
    """
    hits = pd.concat(
        [
            scan_markers(path, reference_fasta, genome_id, tool="marker-scan")
            for genome_id, path in fasta_paths.items()
        ],
        ignore_index=True,
    )
    return hits_to_matrix(hits, genome_ids=list(fasta_paths), kind=kind)


def hits_to_matrix(
    hits: pd.DataFrame, genome_ids: list[str], kind: str = "amr_gene"
) -> FeatureMatrix:
    """Pivot a long gene-hit table into a genome x gene presence matrix.

    *genome_ids* is passed explicitly so that genomes with no hits at all still
    get an all-zero row instead of vanishing from the dataset.
    """
    genes = sorted(set(hits["gene_symbol"].astype(str))) if not hits.empty else []
    row_of = {genome_id: i for i, genome_id in enumerate(genome_ids)}
    col_of = {gene: j for j, gene in enumerate(genes)}

    rows, cols = [], []
    for genome_id, gene in zip(hits.get("genome_id", []), hits.get("gene_symbol", [])):
        i, j = row_of.get(str(genome_id)), col_of.get(str(gene))
        if i is not None and j is not None:
            rows.append(i)
            cols.append(j)

    matrix = sparse.coo_matrix(
        (np.ones(len(rows), dtype=np.int8), (rows, cols)),
        shape=(len(genome_ids), len(genes)),
        dtype=np.int8,
    ).tocsr()
    matrix.data[:] = 1  # duplicate hits collapse to presence
    return FeatureMatrix(
        matrix=matrix, genome_ids=list(genome_ids), feature_names=genes, kind=kind
    )


def load_labels(path: str | Path, antibiotic: str | None = None) -> pd.Series:
    """Read a label table into a ``genome_id -> {0,1}`` series."""
    frame = pd.read_csv(path, sep="\t", dtype={"genome_id": str})
    if antibiotic is not None and "antibiotic" in frame.columns:
        frame = frame[frame["antibiotic"].str.lower() == antibiotic.lower()]
    if "label" not in frame.columns:
        raise ValueError(f"{path} has no 'label' column")
    return frame.set_index("genome_id")["label"].astype(int)


def align_dataset(
    features: FeatureMatrix,
    labels: pd.Series,
    clusters: pd.DataFrame | None = None,
) -> tuple[FeatureMatrix, np.ndarray, np.ndarray]:
    """Restrict features, labels and clusters to their common genomes.

    Returns ``(features, y, groups)`` in a single consistent genome order.  When
    no clusters are supplied each genome becomes its own group, which makes a
    grouped split degenerate to an ordinary one.
    """
    available = [gid for gid in features.genome_ids if gid in labels.index]
    if clusters is not None:
        cluster_of = clusters.set_index("genome_id")["cluster"].to_dict()
        available = [gid for gid in available if gid in cluster_of]
    else:
        cluster_of = {}

    if not available:
        raise ValueError("features and labels share no genomes")
    dropped = len(features.genome_ids) - len(available)
    if dropped:
        LOGGER.info("dropping %d genome(s) without a label or cluster", dropped)

    aligned = features.subset_genomes(available)
    y = labels.loc[available].to_numpy(dtype=int)
    groups = (
        np.array([cluster_of[gid] for gid in available])
        if cluster_of
        else np.arange(len(available))
    )
    return aligned, y, groups


def describe_dataset(
    features: FeatureMatrix, y: np.ndarray, groups: np.ndarray
) -> dict[str, float | int]:
    """Summary numbers that belong at the top of any report."""
    _, counts = np.unique(groups, return_counts=True)
    return {
        "genomes": int(features.shape[0]),
        "features": int(features.shape[1]),
        "resistant": int(y.sum()),
        "susceptible": int(len(y) - y.sum()),
        "resistance_rate": round(float(y.mean()), 4) if len(y) else 0.0,
        "clusters": int(len(counts)),
        "largest_cluster": int(counts.max()) if counts.size else 0,
        "singleton_clusters": int((counts == 1).sum()),
        "feature_density": round(
            float(features.matrix.nnz) / max(features.shape[0] * features.shape[1], 1), 5
        ),
    }
