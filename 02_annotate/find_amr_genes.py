#!/usr/bin/env python3
"""Stage 02 — curated resistance determinants for one genome.

Runs AMRFinderPlus and/or CARD RGI over a single assembly and writes one
normalised hit table.  One genome per invocation is what lets Snakemake fan the
stage out across cores and resume a run that died halfway through a few
thousand genomes.

In simulated mode the curated databases are replaced by a marker scan against
the simulated reference, so the stage's contract is unchanged and the workflow
path stays exercised by CI.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.annotate import (
    LINEAGE_COLUMNS,
    combine_hits,
    parse_amrfinder,
    parse_rgi,
    parse_tbprofiler,
    parse_tbprofiler_lineage,
    run_amrfinder,
    run_rgi,
    run_tbprofiler,
    scan_markers,
)
from amrml.config import load_config

LOGGER = logging.getLogger("02_annotate")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--genome", required=True, help="genome id to annotate")
    parser.add_argument("--out", required=True, help="output TSV for this genome's hits")
    parser.add_argument("--workdir", default=None, help="scratch for raw tool output")
    parser.add_argument(
        "--lineage-out",
        default=None,
        help="where to write this genome's lineage call; written empty when the "
        "configured tool does not produce one, so the workflow output always exists",
    )
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    workdir = pathlib.Path(args.workdir) if args.workdir else config.stage_dir("02_annotate")
    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    genome_id = args.genome
    fasta = fetch_dir / "genomes" / f"{genome_id}.fna"
    if not fasta.exists():
        raise SystemExit(f"assembly not found: {fasta}")
    threads = int(config.get("annotate.threads", 4))

    frames = []
    lineage = pd.DataFrame(columns=LINEAGE_COLUMNS)
    if config.get("data.source", "bvbrc") == "simulated":
        frames.append(
            scan_markers(
                fasta,
                fetch_dir / "reference" / "amr_markers.fasta",
                genome_id,
                tool="marker-scan",
            )
        )
    elif config.get("annotate.amr.tool", "amrfinder") == "tbprofiler":
        results = run_tbprofiler(
            fasta,
            workdir / "tbprofiler",
            genome_id,
            threads=threads,
        )
        frames.append(
            parse_tbprofiler(
                results,
                genome_id,
                include_other_variants=config.get(
                    "annotate.amr.tbprofiler_other_variants", False
                ),
            )
        )
        # Kept out of the hit table on purpose: a lineage column in HIT_COLUMNS
        # would become a model feature, which is the leak grouped CV exists for.
        lineage = parse_tbprofiler_lineage(results, genome_id)
    else:
        if config.get("annotate.amr.amrfinder", True):
            tsv = run_amrfinder(
                fasta,
                workdir / "amrfinder" / f"{genome_id}.tsv",
                organism=config.get("annotate.amr.organism", "Klebsiella_pneumoniae"),
                threads=threads,
            )
            frames.append(parse_amrfinder(tsv, genome_id))
        if config.get("annotate.amr.rgi", False):
            report = run_rgi(fasta, workdir / "rgi" / genome_id, threads=threads)
            frames.append(parse_rgi(report, genome_id))

    hits = combine_hits(frames)
    hits.to_csv(out, sep="\t", index=False)
    if args.lineage_out:
        lineage_out = pathlib.Path(args.lineage_out)
        lineage_out.parent.mkdir(parents=True, exist_ok=True)
        lineage.to_csv(lineage_out, sep="\t", index=False)
    LOGGER.info(
        "%s: %d determinant(s)%s",
        genome_id,
        len(hits),
        f", lineage {lineage['sub_lineage'].iloc[0] or '<none>'}" if not lineage.empty else "",
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
