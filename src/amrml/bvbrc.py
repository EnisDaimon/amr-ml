"""BV-BRC (formerly PATRIC) metadata queries and genome downloads.

The public data API speaks RQL over HTTP and will happily return TSV, so no
client library is required.  Endpoints and field names do change between BV-BRC
releases; if a query starts returning empty frames, check the field list at
https://www.bv-brc.org/api/doc/ before assuming the code is wrong.

Nothing here is exercised by the test profile, which runs on simulated data and
never touches the network.
"""

from __future__ import annotations

import io
import logging
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

LOGGER = logging.getLogger(__name__)

API_ROOT = "https://www.bv-brc.org/api"
FTP_ROOT = "https://ftp.bvbrc.org/genomes"
USER_AGENT = "amr-ml/0.1 (genomics pipeline; +https://github.com/)"

GENOME_FIELDS = (
    "genome_id",
    "genome_name",
    "taxon_id",
    "species",
    "strain",
    "genome_status",
    "isolation_country",
    "collection_year",
    "host_name",
    "contigs",
    "genome_length",
    "contig_n50",
    "gc_content",
    "checkm_completeness",
    "checkm_contamination",
)
AMR_FIELDS = (
    "genome_id",
    "antibiotic",
    "resistant_phenotype",
    "measurement",
    "measurement_unit",
    "laboratory_typing_method",
    "laboratory_typing_platform",
)

#: BV-BRC phenotype vocabulary mapped to the binary label used downstream.
#: ``Intermediate`` is dropped rather than merged: which class it belongs to is
#: antibiotic- and breakpoint-dependent, and guessing costs more than the rows.
PHENOTYPE_MAP = {
    "resistant": 1,
    "susceptible": 0,
    "intermediate": None,
    "non-susceptible": None,
    "not defined": None,
    "": None,
}


def _request(url: str, retries: int = 4, backoff: float = 2.0) -> bytes:
    """GET *url* with retries on transient failures."""
    last_error: Exception | None = None
    for attempt in range(retries):
        request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return response.read()
        except (urllib.error.URLError, TimeoutError) as error:  # pragma: no cover - network
            last_error = error
            sleep_for = backoff**attempt
            LOGGER.warning("request failed (%s), retrying in %.0fs: %s", error, sleep_for, url)
            time.sleep(sleep_for)
    raise RuntimeError(f"giving up on {url}") from last_error


def _query(core: str, rql: str, fields: tuple[str, ...], limit: int) -> pd.DataFrame:
    """Run one paged RQL query against a BV-BRC data core and return a frame."""
    frames: list[pd.DataFrame] = []
    page_size = min(limit, 25_000)
    offset = 0
    while offset < limit:
        take = min(page_size, limit - offset)
        parts = [
            rql,
            f"select({','.join(fields)})",
            f"limit({take},{offset})",
        ]
        url = f"{API_ROOT}/{core}/?" + "&".join(parts) + "&http_accept=text/tsv"
        payload = _request(url)
        if not payload.strip():
            break
        frame = pd.read_csv(io.BytesIO(payload), sep="\t", dtype={"genome_id": str})
        if frame.empty:
            break
        frames.append(frame)
        LOGGER.info("%s: fetched %d rows (offset %d)", core, len(frame), offset)
        if len(frame) < take:
            break
        offset += take
        time.sleep(0.34)  # be polite to a free public API
    if not frames:
        return pd.DataFrame(columns=list(fields))
    return pd.concat(frames, ignore_index=True)


def fetch_genome_metadata(taxon_id: int, limit: int = 20_000) -> pd.DataFrame:
    """Public, assembly-level metadata for every genome under *taxon_id*."""
    rql = f"and(eq(taxon_lineage_ids,{taxon_id}),eq(public,true))"
    return _query("genome", rql, GENOME_FIELDS, limit)


def fetch_amr_phenotypes(
    taxon_id: int, antibiotic: str | None = None, limit: int = 200_000
) -> pd.DataFrame:
    """Laboratory AMR phenotypes for every genome under *taxon_id*."""
    clauses = [f"eq(taxon_lineage_ids,{taxon_id})"]
    if antibiotic:
        clauses.append(f"eq(antibiotic,{urllib.parse.quote(antibiotic)})")
    rql = f"and({','.join(clauses)})" if len(clauses) > 1 else clauses[0]
    return _query("genome_amr", rql, AMR_FIELDS, limit)


def harmonise_phenotypes(frame: pd.DataFrame, antibiotic: str) -> pd.DataFrame:
    """Reduce raw AMR rows to one binary label per genome.

    Genomes with contradictory measurements for the same antibiotic are dropped
    outright; a coin flip between ``R`` and ``S`` is not a label.
    """
    if frame.empty:
        return pd.DataFrame(columns=["genome_id", "antibiotic", "label"])

    subset = frame[frame["antibiotic"].str.lower() == antibiotic.lower()].copy()
    subset["label"] = (
        subset["resistant_phenotype"].fillna("").str.strip().str.lower().map(PHENOTYPE_MAP)
    )
    subset = subset.dropna(subset=["label"])
    subset["label"] = subset["label"].astype(int)

    agreement = subset.groupby("genome_id")["label"].nunique()
    conflicted = set(agreement[agreement > 1].index)
    if conflicted:
        LOGGER.warning(
            "dropping %d genome(s) with conflicting %s phenotypes", len(conflicted), antibiotic
        )
    subset = subset[~subset["genome_id"].isin(conflicted)]

    return (
        subset.groupby("genome_id", as_index=False)
        .agg(label=("label", "first"))
        .assign(antibiotic=antibiotic)[["genome_id", "antibiotic", "label"]]
    )


def download_genome(genome_id: str, dest_dir: str | Path, overwrite: bool = False) -> Path:
    """Download one genome's contigs as FASTA, skipping files already present."""
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    target = dest_dir / f"{genome_id}.fna"
    if target.exists() and target.stat().st_size > 0 and not overwrite:
        return target

    payload = _request(f"{FTP_ROOT}/{genome_id}/{genome_id}.fna")
    if not payload.lstrip().startswith(b">"):
        raise RuntimeError(f"{genome_id}: response is not FASTA")

    # Write via a temporary file so an interrupted run never leaves a partial
    # FASTA that a later run would treat as complete.
    tmp = target.with_suffix(".fna.part")
    tmp.write_bytes(payload)
    tmp.replace(target)
    return target
