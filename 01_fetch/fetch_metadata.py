#!/usr/bin/env python3
"""Stage 01 — collect genome metadata and AMR phenotypes.

Writes ``genomes.tsv``, ``phenotypes.tsv`` and ``labels.tsv`` into the stage
directory.  With ``data.source: simulated`` the whole collection — assemblies
included — is generated locally, which is what makes ``--profile test`` run
offline in seconds.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.bvbrc import fetch_amr_phenotypes, fetch_genome_metadata, harmonise_phenotypes
from amrml.config import load_config
from amrml.simulate import SimulationSpec, simulate_collection

LOGGER = logging.getLogger("01_fetch")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None, help="path to config.yaml")
    parser.add_argument("--outdir", default=None, help="override the stage directory")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    outdir = pathlib.Path(args.outdir) if args.outdir else config.stage_dir("01_fetch")
    outdir.mkdir(parents=True, exist_ok=True)
    antibiotic = config.antibiotic

    if config.get("data.source", "bvbrc") == "simulated":
        spec = SimulationSpec(
            n_genomes=int(config.get("data.simulate.n_genomes", 60)),
            n_lineages=int(config.get("data.simulate.n_lineages", 6)),
            genome_length=int(config.get("data.simulate.genome_length", 24_000)),
            n_contigs=int(config.get("data.simulate.n_contigs", 3)),
            n_accessory_genes=int(config.get("data.simulate.n_accessory_genes", 40)),
            confounded_lineage_effect=float(
                config.get("data.simulate.confounded_lineage_effect", 3.2)
            ),
            seed=config.seed,
            antibiotic=antibiotic,
        )
        LOGGER.info("simulating %d genomes in %d lineages", spec.n_genomes, spec.n_lineages)
        simulate_collection(spec, outdir)
        phenotypes = pd.read_csv(outdir / "phenotypes.tsv", sep="\t", dtype={"genome_id": str})
    else:
        taxon_id = int(config.require("data.taxon_id"))
        LOGGER.info("querying BV-BRC for taxon %d", taxon_id)
        genomes = fetch_genome_metadata(taxon_id, limit=int(config.get("data.max_genomes", 20_000)))
        genomes.to_csv(outdir / "genomes.tsv", sep="\t", index=False)
        phenotypes = fetch_amr_phenotypes(taxon_id, antibiotic=antibiotic)
        phenotypes.to_csv(outdir / "phenotypes.tsv", sep="\t", index=False)

    labels = harmonise_phenotypes(phenotypes, antibiotic)
    minimum = int(config.get("data.min_per_class", 0))
    counts = labels["label"].value_counts().to_dict()
    LOGGER.info("labels for %s: %s", antibiotic, counts)
    if minimum and min(counts.get(0, 0), counts.get(1, 0)) < minimum:
        raise SystemExit(
            f"too few genomes per class for {antibiotic}: {counts} "
            f"(data.min_per_class={minimum}). Pick another antibiotic or lower the threshold."
        )

    labels.to_csv(outdir / "labels.tsv", sep="\t", index=False)
    LOGGER.info("wrote %s", outdir / "labels.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
