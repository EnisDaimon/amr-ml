#!/usr/bin/env python3
"""Stage 03 — build the genome x feature matrices.

Three feature sets, written separately and then combined:

``amr_gene``  curated determinants from stage 02 — small, interpretable, and
              the basis of the ``known_genes`` baseline
``gene``      pan-genome presence/absence (Panaroo/Roary), or a marker scan in
              simulated mode
``kmer``      unitigs from ``unitig-counter``/DBGWAS where available, otherwise
              the built-in canonical k-mer counter

Frequency filtering happens here rather than inside the model: a k-mer carried
by one genome or by all of them cannot discriminate, and dropping those columns
first is what keeps the matrix loadable.  Note that this filter is applied to
the whole collection, which is acceptable because it uses no labels — anything
label-aware must stay inside the cross-validation pipeline.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.config import load_config
from amrml.features import (
    hits_to_matrix,
    marker_presence_matrix,
    mutation_burden_matrix,
    parse_pangenome_matrix,
)
from amrml.kmers import kmer_presence_matrix, parse_unitig_matrix
from amrml.matrices import concat_features

LOGGER = logging.getLogger("03_features")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--annotate-dir", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    annotate_dir = (
        pathlib.Path(args.annotate_dir) if args.annotate_dir else config.stage_dir("02_annotate")
    )
    outdir = pathlib.Path(args.outdir) if args.outdir else config.stage_dir("03_features")
    outdir.mkdir(parents=True, exist_ok=True)

    genome_ids = (fetch_dir / "genomes_pass.txt").read_text(encoding="utf-8").split()
    fasta_paths = {gid: fetch_dir / "genomes" / f"{gid}.fna" for gid in genome_ids}
    simulated = config.get("data.source", "bvbrc") == "simulated"
    requested = set(config.get("features.types", ["gene_pa", "kmer"]))

    # --- curated AMR determinants -------------------------------------------
    hits = pd.read_csv(
        annotate_dir / "amr_hits.tsv", sep="\t", dtype={"genome_id": str}
    )
    # Restricted to the passing labelled genomes before anything is pivoted.
    # `hits_to_matrix` takes its *columns* from every row it is handed while
    # taking its rows from `genome_ids`, so hits belonging to the prediction
    # stratum would add columns that are zero for every genome in this matrix —
    # features invented by genomes that are not allowed to choose features.
    if not hits.empty:
        before = hits["genome_id"].nunique()
        hits = hits[hits["genome_id"].isin(genome_ids)]
        if hits["genome_id"].nunique() != before:
            LOGGER.info(
                "amr_hits.tsv covers %d genomes; %d of them are in this matrix",
                before,
                hits["genome_id"].nunique(),
            )
    amr = hits_to_matrix(hits, genome_ids, kind="amr_gene")
    amr.save(outdir / "amr_matrix.npz")
    LOGGER.info("amr_gene matrix: %s", amr.shape)

    components = []

    # --- pan-genome ----------------------------------------------------------
    if "gene_pa" in requested:
        pangenome_csv = annotate_dir / "pangenome" / "gene_presence_absence.csv"
        if pangenome_csv.exists():
            genes = parse_pangenome_matrix(pangenome_csv).subset_genomes(genome_ids)
        elif simulated:
            genes = marker_presence_matrix(
                fasta_paths, fetch_dir / "reference" / "accessory_markers.fasta", kind="gene"
            )
        else:
            raise SystemExit(
                f"{pangenome_csv} not found — run Panaroo/Roary, or remove "
                "'gene_pa' from features.types"
            )
        core = float(config.get("features.pangenome.core_threshold", 0.99))
        genes = genes.filter_by_frequency(
            min_frequency=float(config.get("features.pangenome.min_frequency", 0.01)),
            max_frequency=core,
        )
        genes, gene_groups = genes.collapse_identical()
        gene_groups.to_csv(outdir / "gene_groups.tsv", sep="\t", index=False)
        genes.save(outdir / "gene_matrix.npz")
        components.append(genes)
        LOGGER.info("gene matrix: %s (accessory only, core>%.2f dropped)", genes.shape, core)

    # --- k-mers / unitigs ----------------------------------------------------
    if "kmer" in requested:
        unitig_file = annotate_dir / "unitigs" / "unitigs.txt"
        if unitig_file.exists():
            kmers = parse_unitig_matrix(unitig_file).subset_genomes(genome_ids)
        else:
            k = int(config.get("features.kmer.k", 31))
            LOGGER.info("no unitig output found; counting canonical %d-mers in-process", k)
            kmers = kmer_presence_matrix(
                fasta_paths,
                k=k,
                min_frequency=float(config.get("features.kmer.min_frequency", 0.05)),
                max_frequency=float(config.get("features.kmer.max_frequency", 0.95)),
            )
        before = kmers.shape[1]
        kmers = kmers.filter_by_frequency(
            min_frequency=float(config.get("features.kmer.min_frequency", 0.05)),
            max_frequency=float(config.get("features.kmer.max_frequency", 0.95)),
        )
        filtered = kmers.shape[1]
        # Collapse perfectly collinear k-mers before capping: every k-mer of an
        # acquired gene carries the same pattern, and the cap is biased against
        # rare features, so reducing redundancy first usually removes the need
        # for it entirely.
        kmers, kmer_groups = kmers.collapse_identical()
        kmer_groups.to_csv(outdir / "kmer_groups.tsv", sep="\t", index=False)
        LOGGER.info(
            "kmer matrix: %d counted -> %d after frequency filter -> %d distinct patterns",
            before,
            filtered,
            kmers.shape[1],
        )
        kmers = kmers.cap_features(
            int(config.get("features.kmer.max_features", 200_000)), seed=config.seed
        )
        kmers.save(outdir / "kmer_matrix.npz")
        components.append(kmers)
        LOGGER.info("kmer matrix: %s", kmers.shape)

    if "amr_gene" in requested:
        components.append(amr)

    # --- mutation burden ------------------------------------------------------
    if "mutation_burden" in requested:
        burden = mutation_burden_matrix(
            hits,
            genome_ids,
            max_count=int(config.get("features.mutation_burden.max_count", 4)),
            groups={
                str(name): list(genes)
                for name, genes in dict(
                    config.get("features.mutation_burden.groups", {}) or {}
                ).items()
            },
        )
        if burden.shape[1]:
            burden.save(outdir / "mutation_burden_matrix.npz")
            components.append(burden)
            LOGGER.info("mutation_burden matrix: %s", burden.shape)
        else:
            LOGGER.warning(
                "mutation_burden requested but no point substitutions were called; "
                "skipping the feature set"
            )

    if not components:
        raise SystemExit("features.types produced no feature sets")

    combined = concat_features(components)
    combined.save(outdir / "features.npz")
    LOGGER.info("combined matrix: %s", combined.shape)

    pd.DataFrame(
        [{"kind": c.kind, "genomes": c.shape[0], "features": c.shape[1]} for c in components]
        + [{"kind": "combined", "genomes": combined.shape[0], "features": combined.shape[1]}]
    ).to_csv(outdir / "feature_summary.tsv", sep="\t", index=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
