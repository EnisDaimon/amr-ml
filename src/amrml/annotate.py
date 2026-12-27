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
import json
import logging
import os
import re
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
# TB-Profiler
# --------------------------------------------------------------------------- #

# AMRFinderPlus reports a substitution as `gene_S83L`, and the four completed
# runs' feature names follow it (`amr_gene:parC_S80F`, `amr_gene:glpT_V213I`).
# TB-Profiler reports the same thing as three-letter HGVS (`p.Ser450Leu`), so a
# symbol is translated into the project's existing convention rather than
# starting a second one next to it.
_THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*", "Sec": "U", "Pyl": "O",
}

_PROTEIN_SUBSTITUTION = re.compile(
    r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*)$"
)


def normalise_hgvs_change(change: str) -> str:
    """Render one HGVS change the way this project names substitutions.

    Only the protein substitution form is translated, because it is the only
    one with an established convention here — ``p.Ser450Leu`` becomes
    ``S450L``, matching AMRFinderPlus. Everything else is returned unchanged,
    prefix and all: ``c.1349C>T`` stays ``c.1349C>T`` and ``n.1401A>G`` stays
    ``n.1401A>G``.

    That is deliberate rather than lazy. Across the 24 genomes profiled so far,
    1,328 variants split into 511 protein substitutions, 570 ``c.`` and 246
    ``n.`` changes, and inventing a short form for the nucleotide-level ones
    would mean coining a convention no artefact in this repository uses and no
    reader could check. Keeping the prefix also keeps protein and nucleotide
    numbering from colliding in a feature name: ``rpoB_S450L`` and
    ``rpoB_c.1349C>T`` are the same variant, and they stay distinguishable.

    A form this does not recognise is returned verbatim. Mangling an
    unrecognised variant into something that looks like a known one would be
    worse than leaving it long.
    """
    match = _PROTEIN_SUBSTITUTION.match(change.strip())
    if match is None:
        return change.strip()
    ref, position, alt = match.groups()
    if ref not in _THREE_TO_ONE:
        return change.strip()
    if alt != "*" and alt not in _THREE_TO_ONE:
        return change.strip()
    return f"{_THREE_TO_ONE[ref]}{position}{_THREE_TO_ONE.get(alt, alt)}"


def run_tbprofiler(
    fasta: str | Path,
    outdir: str | Path,
    genome_id: str,
    threads: int = 4,
) -> Path:
    """Run TB-Profiler on an assembly and return the path to its results JSON.

    ``--fasta`` is real, despite what the published docs say: the hosted
    documentation and the Docker image lag the conda package, and 7.0.1's own
    ``--help`` lists it. Verified on 24 assemblies, about 8 s each.
    """
    require_tool("tb-profiler", "conda install -c conda-forge -c bioconda tb-profiler")
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    with _space_free_path(Path(fasta)) as nucleotide:
        _run(
            [
                "tb-profiler", "profile",
                "--fasta", str(nucleotide),
                "--prefix", genome_id,
                "--dir", str(outdir),
                "--threads", str(threads),
            ],
            log_path=outdir / "logs" / f"{genome_id}.log",
        )
    return outdir / "results" / f"{genome_id}.results.json"


def parse_tbprofiler(
    path: str | Path,
    genome_id: str,
    include_other_variants: bool = False,
) -> pd.DataFrame:
    """Normalise a TB-Profiler results JSON onto :data:`HIT_COLUMNS`.

    Two of the seven columns do not survive the crossing intact, and pretending
    otherwise would push the problem downstream into something harder to see:

    ``identity`` carries the allele frequency as a percentage, and from an
    assembly it carries nothing else: across the 1,328 variants called from the
    24 genomes profiled so far, ``freq`` was 1.0 every single time. That is not
    a coincidence to be relied on — an assembly has no reads, so there is no
    frequency to report and TB-Profiler fills in certainty. The column is
    therefore a constant 100.0 on ``--fasta`` input and must not be read as
    evidence of anything. It becomes informative on reads, where a genuine
    low-frequency variant can appear — heteroresistance, which in TB is
    clinically real — and where ``interpret.py``'s ``min_identity=90`` filter
    would then silently drop it.

    ``coverage`` is left missing, and the same measurement is why. TB-Profiler
    reports a read ``depth``, but from an assembly that was 100 for all 1,328
    variants: a placeholder, not a measurement. Even were it real it is a count
    where the other two tools put a percentage of the reference length, so
    writing it here would corrupt any threshold laid over the column. If depth
    ever matters it needs a column of its own, which means changing
    :data:`HIT_COLUMNS` for all three tools.

    ``gene_class`` holds the drugs the catalogue associates with the variant
    and ``gene_subclass`` the WHO confidence, which is the closest analogue of
    AMRFinderPlus's class/subclass pair. Be careful with the drug names: TB-
    Profiler says ``rifampicin`` where BV-BRC's phenotypes say ``rifampin``, so
    anything matching features to labels has to reconcile the two spellings.
    They are not reconciled here, because a parser that quietly renamed a
    tool's own vocabulary would be the wrong place to hide that decision.

    ``dr_variants`` alone by default. ``other_variants`` holds everything else
    found in the candidate genes — 817 of the 1,328 variants seen so far,
    mostly synonymous — and :data:`HIT_COLUMNS` is the curated-determinant
    schema, the yardstick the k-mer model is scored against in ``06_report``.
    Widening the yardstick to include uncurated variants would make that
    comparison meaningless, so it is opt-in.
    """
    payload = json.loads(Path(path).read_text(encoding="utf-8"))

    variants = list(payload.get("dr_variants") or [])
    if include_other_variants:
        variants += list(payload.get("other_variants") or [])
    if not variants:
        return pd.DataFrame(columns=HIT_COLUMNS)

    rows = []
    for variant in variants:
        gene = str(variant.get("gene_name") or variant.get("locus_tag") or "").strip()
        change = str(
            variant.get("change")
            or variant.get("protein_change")
            or variant.get("nucleotide_change")
            or ""
        ).strip()
        symbol = f"{gene}_{normalise_hgvs_change(change)}" if gene and change else gene

        annotations = variant.get("drugs") or variant.get("annotation") or []
        drugs, confidences = [], []
        for annotation in annotations:
            if not isinstance(annotation, dict):
                continue
            drug = str(annotation.get("drug") or "").strip()
            confidence = str(annotation.get("confidence") or "").strip()
            if drug and drug not in drugs:
                drugs.append(drug)
            if confidence and confidence not in confidences:
                confidences.append(confidence)

        frequency = variant.get("freq")
        rows.append(
            {
                "genome_id": genome_id,
                "gene_symbol": symbol,
                "gene_class": ";".join(sorted(drugs)),
                "gene_subclass": ";".join(sorted(confidences)),
                "identity": float(frequency) * 100.0 if frequency is not None else None,
                "coverage": None,
                "tool": "tbprofiler",
            }
        )

    frame = pd.DataFrame(rows, columns=HIT_COLUMNS)
    frame["identity"] = pd.to_numeric(frame["identity"], errors="coerce")
    frame["coverage"] = pd.to_numeric(frame["coverage"], errors="coerce")
    return frame


#: One row per genome, written next to the hit table. Deliberately narrow: the
#: lineage call is a grouping variable, not a feature, and anything that lands
#: in :data:`HIT_COLUMNS` ends up in the model's feature matrix.
LINEAGE_COLUMNS = [
    "genome_id",
    "main_lineage",
    "sub_lineage",
    "lineage_path",
    "family",
    "tool",
]


def parse_tbprofiler_lineage(path: str | Path, genome_id: str) -> pd.DataFrame:
    """Pull the lineage call out of a TB-Profiler results JSON.

    ``parse_tbprofiler`` deliberately drops this: the call describes the
    genome's place in the phylogeny, and a column that rode into
    :data:`HIT_COLUMNS` would become a model feature, which is precisely the
    leak that grouped cross-validation exists to prevent. It is kept here
    instead, for :func:`amrml.population.lineage_clusters` to group folds by.

    Three fields, measured across 300 genomes rather than read off the docs:

    ``sub_lineage`` is the deepest call and was never once deeper or shallower
    than the deepest entry of the ``lineage`` array, never carried a separator,
    and was always a descendant of ``main_lineage``. It is still taken from the
    array when the field is absent, because the field is the newer of the two.

    ``lineage_path`` keeps the whole chain the array reports
    (``lineage4|lineage4.1|lineage4.1.2``) so a run can be re-grouped at a
    different depth without re-running TB-Profiler, which costs ~10 s a genome.

    Both lineage fields come back **empty** for some genomes -- 2 of 300. Those
    two were contaminated mixtures (20,365 and 11,256 contigs; 79.2% and 52.9%
    CheckM contamination) that the ``qc`` thresholds already reject three ways
    over, and no genome that passed QC lacked a call. So nothing is imputed
    here: an empty string is returned and the decision about what to do with it
    belongs to the clustering step, which can see how many there are.
    """
    payload = json.loads(Path(path).read_text(encoding="utf-8"))

    array = [
        str(entry.get("lineage") or "").strip()
        for entry in (payload.get("lineage") or [])
        if isinstance(entry, dict)
    ]
    array = [call for call in array if call]
    deepest = max(array, key=lambda call: call.count("."), default="")

    main = str(payload.get("main_lineage") or "").strip()
    sub = str(payload.get("sub_lineage") or "").strip() or deepest

    families = [
        str(entry.get("family") or "").strip()
        for entry in (payload.get("lineage") or [])
        if isinstance(entry, dict) and str(entry.get("family") or "").strip()
    ]

    return pd.DataFrame(
        [
            {
                "genome_id": genome_id,
                "main_lineage": main,
                "sub_lineage": sub,
                "lineage_path": "|".join(array),
                "family": families[-1] if families else "",
                "tool": "tbprofiler",
            }
        ],
        columns=LINEAGE_COLUMNS,
    )


def combine_lineages(frames: list[pd.DataFrame]) -> pd.DataFrame:
    """Concatenate per-genome lineage rows, keeping one row per genome."""
    non_empty = [f for f in frames if f is not None and not f.empty]
    if not non_empty:
        return pd.DataFrame(columns=LINEAGE_COLUMNS)
    combined = pd.concat(non_empty, ignore_index=True)
    return combined.drop_duplicates(subset=["genome_id"], keep="last").reset_index(drop=True)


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
