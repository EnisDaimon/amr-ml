"""Population structure: MinHash sketches, Mash distances, lineage clusters.

Bacterial genome collections are not independent samples.  Clonal expansions
mean that near-identical genomes appear dozens of times, and if those copies
straddle a cross-validation split the model is scored on genomes it has
effectively already seen.  The clusters produced here are what
:mod:`amrml.cv` groups folds by.
"""

from __future__ import annotations

import concurrent.futures
import logging
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

from .kmers import genome_kmers, stable_hash
from .matrices import FeatureMatrix

LOGGER = logging.getLogger(__name__)


def minhash_sketch(kmers: set[str], sketch_size: int = 1000) -> np.ndarray:
    """Bottom-*s* MinHash sketch of a k-mer set, as a sorted hash array."""
    if not kmers:
        return np.empty(0, dtype=np.uint64)
    hashes = np.fromiter((stable_hash(kmer) for kmer in kmers), dtype=np.uint64, count=len(kmers))
    hashes.sort()
    return hashes[:sketch_size]


def sketch_jaccard(a: np.ndarray, b: np.ndarray) -> float:
    """Jaccard index estimated from two bottom-*s* sketches.

    Only the smallest ``s`` hashes of the *union* are informative, so the
    comparison is restricted to that window — comparing the sketches directly
    would bias the estimate whenever the two sets differ in size.
    """
    if a.size == 0 or b.size == 0:
        return 0.0
    s = min(a.size, b.size)
    union = np.union1d(a, b)[:s]
    shared = np.intersect1d(union, np.intersect1d(a, b, assume_unique=True)).size
    return shared / float(s)


def mash_distance(jaccard: float, k: int = 21) -> float:
    """Convert a Jaccard index to a Mash distance (substitutions per site)."""
    if jaccard <= 0.0:
        return 1.0
    if jaccard >= 1.0:
        return 0.0
    return float(-1.0 / k * np.log(2.0 * jaccard / (1.0 + jaccard)))


def _sketch_one(job: tuple[str, str, int, int]) -> tuple[str, np.ndarray]:
    """Worker for :func:`sketch_genomes`; module-level so it can be pickled."""
    genome_id, path, k, sketch_size = job
    return genome_id, minhash_sketch(genome_kmers(path, k), sketch_size)


def sketch_genomes(
    fasta_paths: dict[str, Path | str],
    k: int = 21,
    sketch_size: int = 1000,
    workers: int | None = None,
) -> dict[str, np.ndarray]:
    """MinHash sketch of every genome, in parallel where it is worth it.

    Sketching is CPU-bound - about 5 s for a 5.5 Mb assembly - so it runs in
    processes rather than threads. Below a few dozen genomes the pool costs
    more than it saves, and the test profile stays single-process.
    """
    jobs = [(genome_id, str(path), k, sketch_size) for genome_id, path in fasta_paths.items()]
    if workers is None:
        workers = min(os.cpu_count() or 1, 8)
    if workers <= 1 or len(jobs) < 32:
        return dict(_sketch_one(job) for job in jobs)

    sketches: dict[str, np.ndarray] = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for index, (genome_id, sketch) in enumerate(pool.map(_sketch_one, jobs), start=1):
            sketches[genome_id] = sketch
            if index % 100 == 0:
                LOGGER.info("sketched %d/%d", index, len(jobs))
    return sketches


def distance_matrix(sketches: dict[str, np.ndarray], k: int = 21) -> pd.DataFrame:
    """Symmetric pairwise Mash distance matrix over sketched genomes."""
    genome_ids = list(sketches)
    n = len(genome_ids)
    distances = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            d = mash_distance(sketch_jaccard(sketches[genome_ids[i]], sketches[genome_ids[j]]), k)
            distances[i, j] = distances[j, i] = d
    return pd.DataFrame(distances, index=genome_ids, columns=genome_ids)


def jaccard_distance_matrix(features: FeatureMatrix) -> pd.DataFrame:
    """Pairwise Jaccard distance from a binary feature matrix.

    Used when sketching the assemblies is not worthwhile — for instance when
    only the gene presence/absence matrix is available.
    """
    dense = np.asarray(features.matrix.todense(), dtype=bool)
    n = dense.shape[0]
    distances = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            intersection = np.logical_and(dense[i], dense[j]).sum()
            union = np.logical_or(dense[i], dense[j]).sum()
            d = 1.0 - (intersection / union if union else 1.0)
            distances[i, j] = distances[j, i] = d
    return pd.DataFrame(distances, index=features.genome_ids, columns=features.genome_ids)


def cluster_genomes(
    distances: pd.DataFrame, threshold: float = 0.02, method: str = "average"
) -> pd.DataFrame:
    """Cut a hierarchical clustering of *distances* at *threshold*.

    The threshold is a Mash distance: ``0.02`` groups genomes within roughly 2%
    nucleotide divergence, which for *K. pneumoniae* sits near the boundary
    between sequence types.
    """
    genome_ids = list(distances.index)
    if len(genome_ids) < 2:
        return pd.DataFrame({"genome_id": genome_ids, "cluster": [0] * len(genome_ids)})

    condensed = squareform(distances.to_numpy(), checks=False)
    labels = fcluster(linkage(condensed, method=method), t=threshold, criterion="distance")
    frame = pd.DataFrame({"genome_id": genome_ids, "cluster": labels.astype(int)})
    LOGGER.info(
        "population: %d genomes in %d clusters (threshold=%.3f)",
        len(frame),
        frame["cluster"].nunique(),
        threshold,
    )
    return frame


def cluster_summary(clusters: pd.DataFrame, labels: pd.Series | None = None) -> pd.DataFrame:
    """Per-cluster sizes and, when labels are given, resistance rates.

    A cluster that is 100% resistant is precisely the structure that lets a
    model score well by recognising a lineage instead of a mechanism.
    """
    frame = clusters.copy()
    if labels is not None:
        frame = frame.merge(
            labels.rename("label").reset_index().rename(columns={"index": "genome_id"}),
            on="genome_id",
            how="left",
        )
    grouped = frame.groupby("cluster")
    summary = grouped.agg(genomes=("genome_id", "size"))
    if "label" in frame.columns:
        summary["resistant"] = grouped["label"].sum().astype("Int64")
        summary["resistance_rate"] = (grouped["label"].mean()).round(3)
    return summary.reset_index().sort_values("genomes", ascending=False)
