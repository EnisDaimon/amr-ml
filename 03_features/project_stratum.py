#!/usr/bin/env python3
"""Stage 03 — the prediction stratum's feature matrix, in the trained columns.

Separate from ``build_matrices.py`` on purpose. That script builds the matrix
the model is *trained* on, and every filter in it — minimum frequency, maximum
frequency, collapsing identical patterns, the feature cap — reads the whole
matrix to decide which columns survive. Any genome in it therefore helps choose
the feature space, which is a thing only the labelled collection may do: let
the stratum in and the training matrix stops being the one a labelled-only run
would produce, and the four completed runs stop being comparable.

So the stratum is built apart and then projected onto the columns the labelled
collection chose. See ``src/amrml/stratum.py`` for what that costs.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.config import load_config
from amrml.matrices import FeatureMatrix
from amrml.stratum import build_stratum_components, project_stratum

LOGGER = logging.getLogger("03_features")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--annotate-dir", default=None)
    parser.add_argument("--features-dir", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    annotate_dir = (
        pathlib.Path(args.annotate_dir) if args.annotate_dir else config.stage_dir("02_annotate")
    )
    features_dir = (
        pathlib.Path(args.features_dir) if args.features_dir else config.stage_dir("03_features")
    )
    outdir = pathlib.Path(args.outdir) if args.outdir else features_dir
    outdir.mkdir(parents=True, exist_ok=True)

    pass_path = fetch_dir / "conflicted_pass.txt"
    if not pass_path.exists():
        raise SystemExit(
            f"{pass_path} does not exist; it is written by stage 01's QC step, "
            "which writes it empty when data.conflicted_stratum is off"
        )
    genome_ids = pass_path.read_text(encoding="utf-8").split()
    if not genome_ids:
        raise SystemExit(
            f"{pass_path} is empty — no genome reached the prediction stratum. "
            "Either data.conflicted_stratum is off, no genome contradicted "
            "itself, or every sampled one failed QC; stage 01's log says which."
        )

    reference = FeatureMatrix.load(features_dir / "features.npz")
    hits = pd.read_csv(annotate_dir / "amr_hits.tsv", sep="\t", dtype={"genome_id": str})
    # The stratum's own hits. Taking the whole table would let labelled genomes
    # contribute columns here, which the projection would then discard anyway —
    # but it would also make the per-kind counts meaningless.
    if not hits.empty:
        hits = hits[hits["genome_id"].isin(genome_ids)]

    missing = [
        gid for gid in genome_ids if not (fetch_dir / "genomes" / f"{gid}.fna").exists()
    ]
    if missing:
        raise SystemExit(
            f"{len(missing)} stratum genome(s) passed QC but have no assembly on disk "
            f"(first: {', '.join(missing[:5])})"
        )

    components = build_stratum_components(
        genome_ids,
        hits,
        {gid: fetch_dir / "genomes" / f"{gid}.fna" for gid in genome_ids},
        requested=set(config.get("features.types", ["gene_pa", "kmer"])),
        simulated=config.get("data.source", "bvbrc") == "simulated",
        annotate_dir=annotate_dir,
        reference_fasta=fetch_dir / "reference" / "accessory_markers.fasta",
        kmer_k=int(config.get("features.kmer.k", 31)),
        burden_max_count=int(config.get("features.mutation_burden.max_count", 4)),
        burden_groups={
            str(name): list(genes)
            for name, genes in dict(
                config.get("features.mutation_burden.groups", {}) or {}
            ).items()
        },
    )
    projected, summary = project_stratum(components, reference, genome_ids)
    projected.save(outdir / "stratum_features.npz")
    summary.to_csv(outdir / "stratum_feature_summary.tsv", sep="\t", index=False)
    LOGGER.info("stratum matrix: %s -> %s", projected.shape, outdir / "stratum_features.npz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
