#!/usr/bin/env python3
"""Stage 01 — assembly QC and the pass list every later stage reads.

Emits a per-genome verdict table rather than a filtered FASTA directory, so the
report can say exactly how many genomes were dropped and for which reason.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.config import load_config
from amrml.qc import apply_filters, compute_assembly_stats, summarise_failures

LOGGER = logging.getLogger("01_fetch")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--stagedir", default=None)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    stagedir = pathlib.Path(args.stagedir) if args.stagedir else config.stage_dir("01_fetch")

    stats = compute_assembly_stats(stagedir / "genomes")
    if stats.empty:
        raise SystemExit(f"no assemblies found in {stagedir / 'genomes'}")

    metadata_path = stagedir / "genomes.tsv"
    if metadata_path.exists():
        metadata = pd.read_csv(metadata_path, sep="\t", dtype={"genome_id": str})
        checkm = [c for c in ("checkm_completeness", "checkm_contamination") if c in metadata]
        if checkm:
            stats = stats.merge(
                metadata[["genome_id", *checkm]], on="genome_id", how="left"
            )

    verdicts = apply_filters(stats, config)
    verdicts.to_csv(stagedir / "qc.tsv", sep="\t", index=False)

    failures = summarise_failures(verdicts)
    failures.to_csv(stagedir / "qc_failures.tsv", sep="\t", index=False)

    passed = verdicts.loc[verdicts["qc_pass"], "genome_id"].tolist()
    if not passed:
        raise SystemExit("every genome failed QC — check the thresholds in config.yaml")
    (stagedir / "genomes_pass.txt").write_text("\n".join(passed) + "\n", encoding="utf-8")
    LOGGER.info("%d/%d genomes passed QC", len(passed), len(verdicts))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
