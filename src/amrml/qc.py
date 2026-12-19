"""Assembly quality control.

CheckM and QUAST are the tools of record, but both are heavy, so this module
computes the same assembly statistics directly from the FASTA and uses CheckM
columns when the metadata provides them.  Filtering is expressed as an explicit
per-genome verdict table rather than a silent subset, because "how many genomes
were dropped and why" is the first question anyone asks of a genomics paper.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

from .config import Config
from .seqio import assembly_stats

LOGGER = logging.getLogger(__name__)


def compute_assembly_stats(genome_dir: str | Path) -> pd.DataFrame:
    """Assembly statistics for every ``.fna`` in *genome_dir*."""
    rows = []
    for path in sorted(Path(genome_dir).glob("*.fna")):
        stats = assembly_stats(path)
        stats["genome_id"] = path.stem
        rows.append(stats)
    if not rows:
        return pd.DataFrame(
            columns=["genome_id", "contigs", "genome_length", "n50", "gc_content"]
        )
    frame = pd.DataFrame(rows)
    return frame[["genome_id", "contigs", "genome_length", "n50", "gc_content"]]


def apply_filters(stats: pd.DataFrame, config: Config) -> pd.DataFrame:
    """Add ``qc_pass`` and ``qc_reason`` columns to an assembly statistics table.

    Thresholds come from the ``qc`` block of the configuration; every failure
    reason is recorded so the report can tabulate them.
    """
    thresholds = {
        "max_contigs": config.get("qc.max_contigs", 500),
        "min_n50": config.get("qc.min_n50", 20_000),
        "min_genome_length": config.get("qc.min_genome_length", 0),
        "max_genome_length": config.get("qc.max_genome_length", float("inf")),
        "min_completeness": config.get("qc.min_completeness"),
        "max_contamination": config.get("qc.max_contamination"),
    }

    frame = stats.copy()
    reasons: list[str] = []
    for row in frame.itertuples(index=False):
        failures: list[str] = []
        if row.contigs > thresholds["max_contigs"]:
            failures.append(f"contigs>{thresholds['max_contigs']}")
        if row.n50 < thresholds["min_n50"]:
            failures.append(f"n50<{thresholds['min_n50']}")
        if row.genome_length < thresholds["min_genome_length"]:
            failures.append(f"length<{thresholds['min_genome_length']}")
        if row.genome_length > thresholds["max_genome_length"]:
            failures.append(f"length>{thresholds['max_genome_length']}")

        completeness = getattr(row, "checkm_completeness", None)
        if (
            thresholds["min_completeness"] is not None
            and completeness is not None
            and pd.notna(completeness)
            and float(completeness) < float(thresholds["min_completeness"])
        ):
            failures.append(f"completeness<{thresholds['min_completeness']}")

        contamination = getattr(row, "checkm_contamination", None)
        if (
            thresholds["max_contamination"] is not None
            and contamination is not None
            and pd.notna(contamination)
            and float(contamination) > float(thresholds["max_contamination"])
        ):
            failures.append(f"contamination>{thresholds['max_contamination']}")

        reasons.append(";".join(failures))

    frame["qc_reason"] = reasons
    frame["qc_pass"] = frame["qc_reason"] == ""
    LOGGER.info(
        "QC: %d/%d genomes passed", int(frame["qc_pass"].sum()), len(frame)
    )
    return frame


def summarise_failures(qc_table: pd.DataFrame) -> pd.DataFrame:
    """Count how many genomes failed for each individual reason."""
    failed = qc_table.loc[~qc_table["qc_pass"], "qc_reason"]
    counts: dict[str, int] = {}
    for reason_string in failed:
        for reason in reason_string.split(";"):
            if reason:
                counts[reason] = counts.get(reason, 0) + 1
    return (
        pd.DataFrame(sorted(counts.items(), key=lambda kv: -kv[1]), columns=["reason", "genomes"])
        if counts
        else pd.DataFrame(columns=["reason", "genomes"])
    )
