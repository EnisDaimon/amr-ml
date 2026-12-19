#!/usr/bin/env python3
"""Stage 02 — structural annotation with Bakta or Prokka.

Produces the GFF3 files that Panaroo/Roary consume in stage 03.  This is the
most expensive stage of a real run by a wide margin — roughly a CPU-minute per
genome — so it is skipped entirely in simulated mode, where the accessory
genome is generated rather than inferred.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

from amrml.annotate import run_bakta, run_prokka
from amrml.config import load_config

LOGGER = logging.getLogger("02_annotate")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--outdir", default=None)
    parser.add_argument("--genome", default=None, help="annotate a single genome id")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    outdir = pathlib.Path(args.outdir) if args.outdir else config.stage_dir("02_annotate")

    if config.get("data.source", "bvbrc") == "simulated":
        LOGGER.info("simulated mode: skipping structural annotation")
        (outdir / "gff").mkdir(parents=True, exist_ok=True)
        return 0

    genome_ids = (
        [args.genome]
        if args.genome
        else (fetch_dir / "genomes_pass.txt").read_text(encoding="utf-8").split()
    )
    tool = config.get("annotate.tool", "bakta")
    threads = int(config.get("annotate.threads", 4))

    for index, genome_id in enumerate(genome_ids, start=1):
        fasta = fetch_dir / "genomes" / f"{genome_id}.fna"
        target = outdir / "gff" / genome_id
        if (target / f"{genome_id}.gff3").exists() or (target / f"{genome_id}.gff").exists():
            continue
        if tool == "bakta":
            run_bakta(fasta, target, db=config.require("annotate.bakta_db"), threads=threads)
        elif tool == "prokka":
            run_prokka(
                fasta, target, genus=config.get("annotate.genus", "Klebsiella"), threads=threads
            )
        else:
            raise SystemExit(f"unknown annotate.tool: {tool!r}")
        if index % 25 == 0:
            LOGGER.info("annotated %d/%d", index, len(genome_ids))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
