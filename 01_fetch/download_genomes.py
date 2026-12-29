#!/usr/bin/env python3
"""Stage 01 — download assemblies for every labelled genome.

Downloads are resumable: a genome whose FASTA already exists is skipped, so an
interrupted run of several thousand genomes picks up where it stopped.  In
simulated mode the assemblies are already on disk and this stage only verifies
that every label has one.
"""

from __future__ import annotations

import argparse
import concurrent.futures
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
    parser.add_argument(
        "--workers",
        type=int,
        default=None,
        help="parallel downloads; defaults to data.download_workers, else 6",
    )
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    stagedir = pathlib.Path(args.stagedir) if args.stagedir else config.stage_dir("01_fetch")
    genome_dir = stagedir / "genomes"
    genome_dir.mkdir(parents=True, exist_ok=True)

    labels = pd.read_csv(stagedir / "labels.tsv", sep="\t", dtype={"genome_id": str})
    genome_ids = labels["genome_id"].tolist()
    # The prediction stratum shares this directory and this download pass. It
    # has to: stage 02 resolves an assembly as `genomes/<id>.fna` and annotating
    # the stratum through a second path would mean a second code path for the
    # thing that has to be identical between the two sets. What keeps them
    # apart is the pass lists `run_qc.py` writes, not where the FASTA sits.
    stratum_path = stagedir / "conflicted_sample.txt"
    stratum = stratum_path.read_text(encoding="utf-8").split() if stratum_path.exists() else []
    if stratum:
        LOGGER.info("%d labelled genomes plus %d in the prediction stratum", len(genome_ids), len(stratum))
        genome_ids = genome_ids + [gid for gid in stratum if gid not in set(genome_ids)]
    # No implicit cap here: labels.tsv already holds the sampled working set,
    # and trimming it before QC would throw away the surplus that exists so
    # that QC failures do not starve the target size.
    limit = args.max_genomes or int(config.get("data.download_limit", 0))
    if limit:
        genome_ids = genome_ids[:limit]

    if config.get("data.source", "bvbrc") == "simulated":
        missing = [gid for gid in genome_ids if not (genome_dir / f"{gid}.fna").exists()]
        if missing:
            raise SystemExit(f"{len(missing)} simulated assemblies missing: {missing[:5]}")
        LOGGER.info("simulated mode: %d assemblies already present", len(genome_ids))
        (stagedir / "downloaded.txt").write_text("\n".join(genome_ids) + "\n", encoding="utf-8")
        return 0

    # Downloads are network-bound, so threads are the right tool: a few in
    # flight turns hours of waiting into minutes without loading the server.
    workers = args.workers or int(config.get("data.download_workers", 6))
    succeeded: list[str] = []
    failed: list[tuple[str, str]] = []
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {
            pool.submit(download_genome, genome_id, genome_dir): genome_id
            for genome_id in genome_ids
        }
        for future in concurrent.futures.as_completed(futures):
            genome_id = futures[future]
            try:
                future.result()
                succeeded.append(genome_id)
            except Exception as error:  # a few genome ids are always withdrawn or broken
                LOGGER.warning("%s: %s", genome_id, error)
                failed.append((genome_id, str(error)))
            done += 1
            if done % 50 == 0:
                LOGGER.info("downloaded %d/%d", done, len(genome_ids))

    (stagedir / "downloaded.txt").write_text("\n".join(succeeded) + "\n", encoding="utf-8")
    if failed:
        pd.DataFrame(failed, columns=["genome_id", "error"]).to_csv(
            stagedir / "download_failures.tsv", sep="\t", index=False
        )
    LOGGER.info("%d downloaded, %d failed", len(succeeded), len(failed))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
