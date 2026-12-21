"""Annotation and known-resistance-gene detection.

Wraps Bakta/Prokka for structural annotation and AMRFinderPlus/RGI for the
curated resistance determinants, normalising both AMR tools onto one schema:

    genome_id, gene_symbol, gene_class, gene_subclass, identity, coverage, tool

The curated hits serve two purposes — they are a feature set in their own
right, and they are the yardstick the k-mer model is judged against in
``06_report``: a model that rediscovers *gyrA* and *qnr* is believable in a way
that an unexplained AUC is not.
"""

from __future__ import annotations

import contextlib
import logging
import os
import shutil
import subprocess
import tempfile
from collections.abc import Iterator
from pathlib import Path

import pandas as pd

from .seqio import concat_sequence, read_fasta

LOGGER = logging.getLogger(__name__)

HIT_COLUMNS = [
    "genome_id",
    "gene_symbol",
    "gene_class",
    "gene_subclass",
    "identity",
    "coverage",
    "tool",
]


class ToolNotFound(RuntimeError):
    """Raised when an external bioinformatics tool is not on ``PATH``."""


def require_tool(name: str, install_hint: str = "") -> str:
    path = shutil.which(name)
    if path is None:
        hint = f"  Install with: {install_hint}" if install_hint else ""
        raise ToolNotFound(f"{name!r} not found on PATH.{hint}")
    return path


def _run(command: list[str], log_path: Path | None = None) -> None:
    LOGGER.info("running: %s", " ".join(command))
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if log_path is not None:
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(result.stdout + result.stderr, encoding="utf-8")
    if result.returncode != 0:
        tail = (result.stderr or result.stdout).strip().splitlines()[-20:]
        raise RuntimeError(
            f"{command[0]} exited with {result.returncode}:\n" + "\n".join(tail)
        )


# --------------------------------------------------------------------------- #
# Structural annotation
# --------------------------------------------------------------------------- #

def run_bakta(
    fasta: str | Path, outdir: str | Path, db: str | Path, threads: int = 4
) -> Path:
    """Annotate one assembly with Bakta; returns the output directory."""
    require_tool("bakta", "conda install -c bioconda bakta")
    fasta, outdir = Path(fasta), Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _run(
        [
            "bakta",
            "--db", str(db),
            "--output", str(outdir),
            "--prefix", fasta.stem,
            "--threads", str(threads),
            "--force",
            str(fasta),
        ],
        log_path=outdir / "bakta.log",
    )
    return outdir


def run_prokka(
    fasta: str | Path, outdir: str | Path, genus: str = "Klebsiella", threads: int = 4
) -> Path:
    """Annotate one assembly with Prokka; returns the output directory."""
    require_tool("prokka", "conda install -c bioconda prokka")
    fasta, outdir = Path(fasta), Path(outdir)
    _run(
        [
            "prokka",
            "--outdir", str(outdir),
            "--prefix", fasta.stem,
            "--genus", genus,
            "--cpus", str(threads),
            "--force",
            "--quiet",
            str(fasta),
        ],
        log_path=outdir / "prokka.log",
    )
    return outdir


# --------------------------------------------------------------------------- #
# Curated AMR determinants
# --------------------------------------------------------------------------- #

@contextlib.contextmanager
def _space_free_path(path: Path) -> Iterator[Path]:
    """Yield *path*, or a symlink to it whose own path has no whitespace.

    Worked around here because it is not ours to fix: AMRFinderPlus delegates
    Shiga-toxin typing to StxTyper, and StxTyper 1.0.45 interpolates the input
    path into a shell command for ``makeblastdb`` without quoting it. A path
    containing a space therefore splits into two arguments, the BLAST database
    is never built, and the step dies reading a log it never wrote::

        *** ERROR ***
        Cannot open '$TMPDIR/stxtyper.XXXXXXdb.log'

    This is invisible on most species. StxTyper runs only for
    ``--organism Escherichia``, so the same assemblies in the same directory
    annotate cleanly as Klebsiella and fail as E. coli — which is how it
    survived a whole pilot unnoticed. A symlink costs nothing and keeps the
    real assemblies where the rest of the pipeline expects them.
    """
    if not any(char.isspace() for char in str(path)):
        yield path
        return
    with tempfile.TemporaryDirectory(prefix="amrml-nospace-") as tmp:
        link = Path(tmp) / path.name
        if any(char.isspace() for char in str(link)):  # pragma: no cover - exotic TMPDIR
            raise RuntimeError(
                f"temporary directory {tmp!r} also contains whitespace; "
                "set TMPDIR to a path without spaces"
            )
        os.symlink(path.resolve(), link)
        yield link


def run_amrfinder(
    fasta: str | Path, output: str | Path, organism: str = "Klebsiella_pneumoniae", threads: int = 4
) -> Path:
    """Run AMRFinderPlus on nucleotide input and return the TSV path."""
    require_tool("amrfinder", "conda install -c bioconda ncbi-amrfinderplus")
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with _space_free_path(Path(fasta)) as nucleotide:
        _run(
            [
                "amrfinder",
                "--nucleotide", str(nucleotide),
                "--organism", organism,
                "--threads", str(threads),
                "--plus",
                "--output", str(output),
            ],
            log_path=output.with_suffix(".log"),
        )
    return output


def parse_amrfinder(path: str | Path, genome_id: str) -> pd.DataFrame:
    """Normalise an AMRFinderPlus TSV onto :data:`HIT_COLUMNS`."""
    frame = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    if frame.empty:
        return pd.DataFrame(columns=HIT_COLUMNS)
    column = {name.lower().strip(): name for name in frame.columns}

    def pick(*candidates: str) -> pd.Series:
        for candidate in candidates:
            if candidate in column:
                return frame[column[candidate]]
        return pd.Series([""] * len(frame), index=frame.index)

    return pd.DataFrame(
        {
            "genome_id": genome_id,
            "gene_symbol": pick("element symbol", "gene symbol"),
            "gene_class": pick("class"),
            "gene_subclass": pick("subclass"),
            "identity": pd.to_numeric(
                pick("% identity to reference sequence", "% identity to reference"),
                errors="coerce",
            ),
            "coverage": pd.to_numeric(
                pick("% coverage of reference sequence", "% coverage of reference"),
                errors="coerce",
            ),
            "tool": "amrfinderplus",
        }
    )[HIT_COLUMNS]


def run_rgi(fasta: str | Path, output_prefix: str | Path, threads: int = 4) -> Path:
    """Run CARD RGI and return the path to its ``.txt`` report."""
    require_tool("rgi", "conda install -c bioconda rgi")
    output_prefix = Path(output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    _run(
        [
            "rgi", "main",
            "--input_sequence", str(fasta),
            "--output_file", str(output_prefix),
            "--input_type", "contig",
            "--num_threads", str(threads),
            "--clean",
        ],
        log_path=output_prefix.with_suffix(".log"),
    )
    return output_prefix.with_suffix(".txt")


def parse_rgi(path: str | Path, genome_id: str) -> pd.DataFrame:
    """Normalise an RGI report onto :data:`HIT_COLUMNS`."""
    frame = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    if frame.empty:
        return pd.DataFrame(columns=HIT_COLUMNS)
    return pd.DataFrame(
        {
            "genome_id": genome_id,
            "gene_symbol": frame.get("Best_Hit_ARO", pd.Series(dtype=str)),
            "gene_class": frame.get("Drug Class", pd.Series(dtype=str)),
            "gene_subclass": frame.get("Resistance Mechanism", pd.Series(dtype=str)),
            "identity": pd.to_numeric(
                frame.get("Best_Identities", pd.Series(dtype=str)), errors="coerce"
            ),
            "coverage": pd.to_numeric(
                frame.get("Percentage Length of Reference Sequence", pd.Series(dtype=str)),
                errors="coerce",
            ),
            "tool": "rgi",
        }
    )[HIT_COLUMNS]


# --------------------------------------------------------------------------- #
# Simulated detection
# --------------------------------------------------------------------------- #

def scan_markers(
    fasta: str | Path, reference_fasta: str | Path, genome_id: str, tool: str = "marker-scan"
) -> pd.DataFrame:
    """Detect reference markers in an assembly by exact substring match.

    Used by the test profile in place of AMRFinderPlus.  It is deliberately
    naive — the simulated markers are inserted verbatim — but it keeps the
    feature table derived from the actual sequences rather than hard-coded.
    """
    sequence = concat_sequence(fasta, separator="N")
    rows = []
    for name, marker in read_fasta(reference_fasta):
        name = name.split()[0]
        if marker in sequence:
            rows.append(
                {
                    "genome_id": genome_id,
                    "gene_symbol": name,
                    "gene_class": "SIMULATED",
                    "gene_subclass": "",
                    "identity": 100.0,
                    "coverage": 100.0,
                    "tool": tool,
                }
            )
    return pd.DataFrame(rows, columns=HIT_COLUMNS)


def combine_hits(frames: list[pd.DataFrame]) -> pd.DataFrame:
    """Concatenate per-genome hit tables, dropping duplicate calls."""
    non_empty = [f for f in frames if f is not None and not f.empty]
    if not non_empty:
        return pd.DataFrame(columns=HIT_COLUMNS)
    combined = pd.concat(non_empty, ignore_index=True)
    combined["gene_symbol"] = combined["gene_symbol"].astype(str).str.strip()
    return combined.drop_duplicates(subset=["genome_id", "gene_symbol", "tool"]).reset_index(
        drop=True
    )
