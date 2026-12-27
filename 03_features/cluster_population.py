#!/usr/bin/env python3
"""Stage 03 — lineage clusters, the groups the cross-validation folds respect.

Two routes to the same ``clusters.tsv``, chosen by ``population.cluster_source``.

``mash`` (the default) sketches every assembly with MinHash, converts Jaccard
similarity to a Mash distance, and cuts a hierarchical clustering at
``population.cluster_threshold``. This is what the four completed runs used.

``lineage`` reads stage 02's ``lineage.tsv`` and groups by the TB-Profiler call
truncated to ``population.lineage_depth``. It exists because the Mash route has
almost nothing to cut for *M. tuberculosis*: measured on 80 real assemblies the
median pairwise distance is 0.0011, and at the shipped 0.005 threshold TB comes
out as 3 clusters with 78 of the 80 genomes in one of them.

Either way ``clusters.tsv`` is what stage 04 passes as ``groups``.

For collections past a few thousand genomes the all-pairs distance matrix gets
uncomfortable; ``mash sketch`` / ``mash dist`` or PopPUNK are the production
answer, and ``--distances`` accepts their output. The lineage route has no such
ceiling — it is a string operation on one row per genome.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.config import load_config
from amrml.features import load_labels
from amrml.population import (
    cluster_genomes,
    cluster_summary,
    distance_matrix,
    lineage_clusters,
    sketch_genomes,
)

LOGGER = logging.getLogger("03_features")


def read_distance_matrix(path: str | pathlib.Path) -> pd.DataFrame:
    """Read a square distance matrix, keeping genome ids as text.

    A genome id such as ``573.10010`` is a string that happens to look like a
    number: parsed as one it becomes 573.1001 and no longer matches anything.
    The ids are read through a converter rather than cast afterwards, because
    by then the trailing zero is already gone.
    """
    id_column = pd.read_csv(path, sep="\t", nrows=0).columns[0]
    frame = pd.read_csv(path, sep="\t", converters={id_column: str}).set_index(id_column)
    frame.index.name = "genome_id"
    frame.columns = frame.columns.astype(str)
    return frame


def _write_summary(clusters, fetch_dir, config, outdir) -> None:
    """``cluster_summary.tsv``, identical whichever route produced the clusters."""
    labels_path = fetch_dir / "labels.tsv"
    labels = load_labels(labels_path, config.antibiotic) if labels_path.exists() else None
    summary = cluster_summary(clusters, labels)
    if "lineage_label" in clusters.columns:
        names = (
            clusters.groupby("cluster")["lineage_label"]
            .agg(lambda values: next((v for v in values if v), ""))
            .rename("lineage_label")
            .reset_index()
        )
        summary = summary.merge(names, on="cluster", how="left")
    summary.to_csv(outdir / "cluster_summary.tsv", sep="\t", index=False)

    LOGGER.info(
        "%d genomes in %d clusters; largest holds %d",
        len(clusters),
        clusters["cluster"].nunique(),
        int(summary["genomes"].max()),
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--outdir", default=None)
    parser.add_argument(
        "--distances", default=None, help="precomputed square distance matrix (TSV)"
    )
    parser.add_argument(
        "--lineage", default=None, help="lineage table from stage 02 (TSV)"
    )
    parser.add_argument(
        "--source",
        default=None,
        choices=("mash", "lineage"),
        help="overrides population.cluster_source",
    )
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    outdir = pathlib.Path(args.outdir) if args.outdir else config.stage_dir("03_features")
    outdir.mkdir(parents=True, exist_ok=True)

    genome_ids = (fetch_dir / "genomes_pass.txt").read_text(encoding="utf-8").split()

    source = args.source or config.get("population.cluster_source", "mash")
    if source == "lineage":
        annotate_dir = config.stage_dir("02_annotate")
        lineage_path = pathlib.Path(args.lineage) if args.lineage else annotate_dir / "lineage.tsv"
        if not lineage_path.exists():
            raise SystemExit(
                f"population.cluster_source is 'lineage' but {lineage_path} does not exist; "
                "it is written by stage 02 and only when annotate.amr.tool is tbprofiler"
            )
        lineage = pd.read_csv(lineage_path, sep="\t", dtype={"genome_id": str})
        if lineage.empty:
            raise SystemExit(
                f"{lineage_path} is empty; stage 02 writes it unconditionally but only "
                "TB-Profiler fills it in"
            )
        # The lineage table covers whatever stage 02 ran on; the folds must cover
        # exactly the genomes that passed QC, no more and no less.
        indexed = lineage.set_index("genome_id")
        missing = [gid for gid in genome_ids if gid not in indexed.index]
        if missing:
            raise SystemExit(
                f"{len(missing)} passing genomes have no row in {lineage_path} "
                f"(first: {', '.join(missing[:5])})"
            )
        clusters = lineage_clusters(
            indexed.loc[genome_ids].reset_index(),
            depth=int(config.get("population.lineage_depth", 2)),
            max_unassigned=config.get("population.lineage_max_unassigned", None),
        )
        clusters.to_csv(outdir / "clusters.tsv", sep="\t", index=False)
        _write_summary(clusters, fetch_dir, config, outdir)
        return 0

    if args.distances:
        distances = read_distance_matrix(args.distances)
        distances = distances.loc[genome_ids, genome_ids]
    else:
        k = int(config.get("population.sketch_k", 21))
        sketch_size = int(config.get("population.sketch_size", 1000))
        LOGGER.info("sketching %d genomes (k=%d, s=%d)", len(genome_ids), k, sketch_size)
        # Each worker holds one genome's k-mer set, which for a 5.5 Mb assembly
        # peaks around 1 GB; too many workers runs the machine out of memory
        # rather than going faster.
        sketches = sketch_genomes(
            {gid: fetch_dir / "genomes" / f"{gid}.fna" for gid in genome_ids},
            k=k,
            sketch_size=sketch_size,
            workers=int(config.get("population.sketch_workers", 0)) or None,
        )
        distances = distance_matrix(sketches, k=k)
        distances.to_csv(outdir / "mash_distances.tsv", sep="\t", index_label="genome_id")

    clusters = cluster_genomes(
        distances,
        threshold=float(config.get("population.cluster_threshold", 0.02)),
        method=config.get("population.linkage", "average"),
    )
    clusters.to_csv(outdir / "clusters.tsv", sep="\t", index=False)

    _write_summary(clusters, fetch_dir, config, outdir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
