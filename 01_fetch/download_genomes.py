#!/usr/bin/env python3
"""Stage 01 — download assemblies for every labelled genome.

Downloads are resumable: a genome whose FASTA already exists is skipped, so an
interrupted run of several thousand genomes picks up where it stopped.  In
simulated mode the assemblies are already on disk and this stage only verifies
that every label has one.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.bvbrc import download_genome
from amrml.config import load_config

LOGGER = logging.getLogger("01_fetch")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--stagedir", default=None)
    parser.add_argument("--max-genomes", type=int, default=None)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    stagedir = pathlib.Path(args.stagedir) if args.stagedir else config.stage_dir("01_fetch")
    genome_dir = stagedir / "genomes"
    genome_dir.mkdir(parents=True, exist_ok=True)

    labels = pd.read_csv(stagedir / "labels.tsv", sep="\t", dtype={"genome_id": str})
    genome_ids = labels["genome_id"].tolist()
    limit = args.max_genomes or int(config.get("data.max_genomes", 0))
    if limit:
        genome_ids = genome_ids[:limit]

    if config.get("data.source", "bvbrc") == "simulated":
        missing = [gid for gid in genome_ids if not (genome_dir / f"{gid}.fna").exists()]
        if missing:
            raise SystemExit(f"{len(missing)} simulated assemblies missing: {missing[:5]}")
        LOGGER.info("simulated mode: %d assemblies already present", len(genome_ids))
        (stagedir / "downloaded.txt").write_text("\n".join(genome_ids) + "\n", encoding="utf-8")
        return 0

    succeeded: list[str] = []
    failed: list[tuple[str, str]] = []
    for index, genome_id in enumerate(genome_ids, start=1):
        try:
            download_genome(genome_id, genome_dir)
            succeeded.append(genome_id)
        except Exception as error:  # a few genome ids are always withdrawn or broken
            LOGGER.warning("%s: %s", genome_id, error)
            failed.append((genome_id, str(error)))
        if index % 100 == 0:
            LOGGER.info("downloaded %d/%d", index, len(genome_ids))

    (stagedir / "downloaded.txt").write_text("\n".join(succeeded) + "\n", encoding="utf-8")
    if failed:
        pd.DataFrame(failed, columns=["genome_id", "error"]).to_csv(
            stagedir / "download_failures.tsv", sep="\t", index=False
        )
    LOGGER.info("%d downloaded, %d failed", len(succeeded), len(failed))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
