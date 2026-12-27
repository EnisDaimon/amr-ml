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


def truncate_lineage(call: str, depth: int) -> str:
    """``lineage4.1.2.1`` at depth 2 is ``lineage4.1``; at depth 0, unchanged."""
    call = str(call or "").strip()
    if not call or depth <= 0:
        return call
    return ".".join(call.split(".")[:depth])


def lineage_clusters(
    lineage: pd.DataFrame,
    depth: int = 2,
    max_unassigned: float | None = None,
) -> pd.DataFrame:
    """Group genomes by their TB-Profiler lineage call instead of by distance.

    For *M. tuberculosis* the Mash route has almost nothing to cut. Measured on
    80 real assemblies from the sample, the median pairwise Mash distance is
    **0.0011** -- against 0.012 for the 708 *K. pneumoniae* genomes the shipped
    ``cluster_threshold`` of 0.005 was chosen on. At that threshold TB comes out
    as **3 clusters with 78 of the 80 genomes in one of them**, and a grouping
    that holds 97.5% of the collection makes grouped folds all but identical to
    random ones -- which would drive the optimism number this project exists to
    measure to zero for the wrong reason.

    Retuning the threshold is the other way out and it does work: 0.0005 gives
    41 clusters with a largest of 16. It is not what this function does, because
    a threshold tuned per species is a number with no source outside the run it
    was tuned on. The lineage call is the phylogeny TB actually has, read off
    ~60 curated diagnostic SNPs, and it carries its own provenance.

    *depth* is how many dot-separated components to keep, and it is the whole
    design decision. Measured by this function on a seeded 300-genome sample,
    counting the 2 genomes with no call as the singletons they become:

    ====== ======== ============= ======== ==========
    depth  clusters largest       median   singletons
    ====== ======== ============= ======== ==========
    1      8        156 (52%)     12       4
    2      19       81 (27%)      8        4
    3      37       75 (25%)      3        11
    4      48       73 (24%)      3        14
    ====== ======== ============= ======== ==========

    Depth 1 is too coarse: one fold would hold half the collection. Past depth
    2 the largest cluster barely shrinks -- lineage2.2 is simply that common --
    while the singleton count climbs, so the extra depth buys resolution
    nowhere near the part of the distribution that matters. Hence the default
    of 2, which is a config line (``population.lineage_depth``) and not a law.

    For scale, the four completed runs produced 206, 277, 204 and 48 clusters.
    19 is coarser than any of them, which is what a collection this monomorphic
    affords, and it shows in the folds. Run over the sample's 19 clusters,
    ``phylogeny_aware`` with 5 requested folds gives test sides of 6, 21, 129,
    98 and 46 genomes: lineage2.2 holds 81 genomes and cannot be divided, so one
    fold takes 43% of the collection. ``leave_one_cluster_out`` builds 15 usable
    folds and drops the rest as single-class, the singletons among them. Neither
    is a defect of this function -- a group is indivisible by definition -- but
    a report that quotes a per-fold spread over these groups is quoting
    something much lumpier than the four completed runs produced.

    One thing deeper is *not* safer. A genome whose call stops at ``lineage3``
    and one called ``lineage3.1`` share a group at depth 1 and sit in different
    groups at depth 2, even though the first may well be inside the second --
    the call stopped because the evidence stopped, not because the genome is
    elsewhere. Splitting them lets two close relatives straddle a fold, which
    is the leak grouped CV is for. Depth therefore trades fold granularity
    against exactly that risk, and shallow is the conservative end.

    Genomes with **no call** are each given a cluster of their own, so they can
    never pull unrelated genomes together, and the count is logged. Passing
    *max_unassigned* (a fraction) turns the measurement into a check: on the
    300-genome sample no genome that passed QC lacked a call, so a run where
    many do has something wrong upstream of this function -- contaminated
    assemblies that the ``qc`` thresholds should have rejected -- and should
    stop rather than quietly cluster them one by one.
    """
    frame = pd.DataFrame(lineage).copy()
    if "genome_id" not in frame.columns:
        raise ValueError("lineage table needs a genome_id column")
    column = "sub_lineage" if "sub_lineage" in frame.columns else "main_lineage"
    if column not in frame.columns:
        raise ValueError("lineage table needs a sub_lineage or main_lineage column")

    frame["genome_id"] = frame["genome_id"].astype(str)
    frame["lineage_label"] = [
        truncate_lineage(call, depth) for call in frame[column].fillna("")
    ]

    unassigned = frame["lineage_label"] == ""
    if unassigned.any():
        share = float(unassigned.mean())
        LOGGER.warning(
            "population: %d/%d genomes (%.2f%%) have no lineage call and get a "
            "cluster each; on the 300-genome sample every such genome was a "
            "contaminated assembly that QC should have rejected",
            int(unassigned.sum()),
            len(frame),
            100.0 * share,
        )
        if max_unassigned is not None and share > float(max_unassigned):
            raise ValueError(
                f"{100.0 * share:.2f}% of genomes have no lineage call, over the "
                f"{100.0 * float(max_unassigned):.2f}% allowed by "
                "population.lineage_max_unassigned — check assembly QC before "
                "grouping folds by lineage"
            )

    # Named clusters first, in label order so the ids are reproducible; then one
    # per unassigned genome, in genome order, for the same reason.
    labels = sorted(frame.loc[~unassigned, "lineage_label"].unique())
    mapping = {label: index + 1 for index, label in enumerate(labels)}
    next_id = len(mapping) + 1
    for genome_id in sorted(frame.loc[unassigned, "genome_id"]):
        mapping[f"\x00{genome_id}"] = next_id
        next_id += 1

    frame["cluster"] = [
        mapping[label] if label else mapping[f"\x00{genome_id}"]
        for label, genome_id in zip(frame["lineage_label"], frame["genome_id"], strict=True)
    ]

    LOGGER.info(
        "population: %d genomes in %d lineage clusters (depth=%d, %d unassigned)",
        len(frame),
        frame["cluster"].nunique(),
        depth,
        int(unassigned.sum()),
    )
    return frame[["genome_id", "cluster", "lineage_label"]].reset_index(drop=True)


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
