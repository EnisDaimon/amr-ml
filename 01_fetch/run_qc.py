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

    # Two pass lists, from one set of verdicts and one set of thresholds. The
    # prediction stratum is held to exactly the same bar as the labelled
    # genomes — otherwise any difference the run reports between the two could
    # be a difference in assembly quality — but it must not enter
    # `genomes_pass.txt`, which is what every label-aware step reads. Stage 03
    # would otherwise let these genomes help choose which feature columns
    # exist, and the training matrix would stop matching a labelled-only run's.
    stratum_path = stagedir / "conflicted_sample.txt"
    stratum = set(stratum_path.read_text(encoding="utf-8").split()) if stratum_path.exists() else set()
    verdicts["stratum"] = verdicts["genome_id"].isin(stratum)
    verdicts.to_csv(stagedir / "qc.tsv", sep="\t", index=False)

    labelled = verdicts[~verdicts["stratum"]]
    failures = summarise_failures(labelled)
    failures.to_csv(stagedir / "qc_failures.tsv", sep="\t", index=False)

    passed = labelled.loc[labelled["qc_pass"], "genome_id"].tolist()
    if not passed:
        raise SystemExit("every genome failed QC — check the thresholds in config.yaml")
    (stagedir / "genomes_pass.txt").write_text("\n".join(passed) + "\n", encoding="utf-8")
    LOGGER.info("%d/%d labelled genomes passed QC", len(passed), len(labelled))

    stratum_rows = verdicts[verdicts["stratum"]]
    stratum_passed = stratum_rows.loc[stratum_rows["qc_pass"], "genome_id"].tolist()
    (stagedir / "conflicted_pass.txt").write_text(
        "\n".join(stratum_passed) + ("\n" if stratum_passed else ""), encoding="utf-8"
    )
    if len(stratum_rows):
        LOGGER.info(
            "%d/%d stratum genomes passed QC (%.1f%% against the labelled set's %.1f%%)",
            len(stratum_passed),
            len(stratum_rows),
            100.0 * len(stratum_passed) / len(stratum_rows),
            100.0 * len(passed) / max(len(labelled), 1),
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
