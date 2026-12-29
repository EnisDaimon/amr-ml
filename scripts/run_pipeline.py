#!/usr/bin/env python3
"""Run the six stages in order without Snakemake.

Snakemake is how the pipeline is meant to be run — it gives resumption,
parallel annotation and conda environments.  This script exists so that the
pipeline can still be executed, and tested, in an environment where Snakemake
is not installed, which keeps the end-to-end test free of a heavy dependency.

    python scripts/run_pipeline.py --config config.test.yaml
"""

from __future__ import annotations

import argparse
import logging
import os
import pathlib
import subprocess
import sys

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from amrml.config import load_config  # noqa: E402

LOGGER = logging.getLogger("run_pipeline")

STAGES: list[tuple[str, list[str]]] = [
    ("01_fetch: metadata and phenotypes", ["01_fetch/fetch_metadata.py"]),
    ("01_fetch: assemblies", ["01_fetch/download_genomes.py"]),
    ("01_fetch: quality control", ["01_fetch/run_qc.py"]),
    ("02_annotate: structural annotation", ["02_annotate/annotate_genomes.py"]),
    # AMR detection is per-genome; expanded below once the pass list exists.
    ("03_features: matrices", ["03_features/build_matrices.py"]),
    ("03_features: population structure", ["03_features/cluster_population.py"]),
    ("04_model: nested cross-validation", ["04_model/train.py"]),
    # The prediction stratum, when the profile asks for one. Inserted here
    # rather than after the report so that the measured numbers exist before
    # anything predicts; the two steps are skipped below when the stratum is
    # off, which is the one place this runner needs to know about the switch.
    ("03_features: stratum matrix", ["03_features/project_stratum.py"]),
    ("04_model: stratum predictions", ["04_model/predict_stratum.py"]),
    ("05_interpret: attribution", ["05_interpret/explain.py"]),
    ("06_report: figures and report", ["06_report/build_report.py"]),
]


def run(script_args: list[str], config_path: str) -> None:
    # Inherited by the stage subprocess and recorded by
    # `report.environment_record()`, so a report says which entry point made it.
    os.environ.setdefault("AMRML_RUNNER", "scripts/run_pipeline.py")
    command = [sys.executable, *script_args, "--config", config_path]
    LOGGER.info("$ %s", " ".join(command))
    subprocess.run(command, check=True, cwd=REPO_ROOT)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config.yaml")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(REPO_ROOT / args.config if not pathlib.Path(args.config).is_absolute() else args.config)
    fetch_dir = config.stage_dir("01_fetch")
    annotate_dir = config.stage_dir("02_annotate")

    stratum = bool(config.get("data.conflicted_stratum", False))

    for label, script_args in STAGES:
        if not stratum and script_args[0] in (
            "03_features/project_stratum.py",
            "04_model/predict_stratum.py",
        ):
            continue
        LOGGER.info("=== %s ===", label)
        run(script_args, args.config)

        if script_args == ["02_annotate/annotate_genomes.py"]:
            genome_ids = (fetch_dir / "genomes_pass.txt").read_text(encoding="utf-8").split()
            # The stratum is annotated by the same script, in the same pass:
            # the hit tables are what its features are built from, and a second
            # route to them would be a second chance for the two sets to differ.
            stratum_list = fetch_dir / "conflicted_pass.txt"
            if stratum and stratum_list.exists():
                seen = set(genome_ids)
                genome_ids += [
                    gid
                    for gid in stratum_list.read_text(encoding="utf-8").split()
                    if gid not in seen
                ]
            LOGGER.info("=== 02_annotate: AMR determinants (%d genomes) ===", len(genome_ids))
            for genome_id in genome_ids:
                run(
                    [
                        "02_annotate/find_amr_genes.py",
                        "--genome",
                        genome_id,
                        "--out",
                        str(annotate_dir / "hits" / f"{genome_id}.tsv"),
                        "--lineage-out",
                        str(annotate_dir / "lineage" / f"{genome_id}.tsv"),
                    ],
                    args.config,
                )
            run(
                [
                    "02_annotate/collect_amr_hits.py",
                    "--hits-dir",
                    str(annotate_dir / "hits"),
                ],
                args.config,
            )

    LOGGER.info("pipeline finished")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
