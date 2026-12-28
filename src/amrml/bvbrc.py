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
import json
import logging
import re
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Iterable, Mapping, Sequence
from pathlib import Path

import pandas as pd

from .drugs import canonical_drug

LOGGER = logging.getLogger(__name__)

#: The data API behind BV-BRC. The friendlier ``www.bv-brc.org/api`` host sits
#: behind a bot challenge that returns an interstitial page instead of data to
#: any non-browser client, so programmatic access goes here - this is the
#: endpoint the official p3 command-line tools use.
API_ROOT = "https://p3.theseed.org/services/data_api"

#: Assembled contigs as a single FASTA. Faster than the API when it is
#: reachable, but it refuses connections from some networks, so
#: :func:`download_genome` falls back to the API.
FTP_ROOT = "https://ftp.bvbrc.org/genomes"

#: Seconds to wait on the FTP host. Short on purpose: the data API is the
#: fallback, and waiting two minutes to learn the host is down is worse than
#: starting the fallback ten seconds in.
FTP_TIMEOUT = 20.0
FTP_PROBE_TIMEOUT = 10.0
FTP_PROBE_GENOME = "573.97454"

#: ``None`` until the first probe; see :func:`_ftp_is_reachable`. The lock
#: keeps a thread pool from running the probe once per worker.
_FTP_REACHABLE: bool | None = None
_FTP_LOCK = threading.Lock()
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
#: Verified against the live ``genome_amr`` core. It carries fewer fields than
#: ``genome``: there is no ``measurement_unit`` and no
#: ``laboratory_typing_platform``, and selecting one returns HTTP 400 rather
#: than an empty column.
AMR_FIELDS = (
    "genome_id",
    "antibiotic",
    "resistant_phenotype",
    "measurement",
    "measurement_sign",
    "measurement_value",
    "laboratory_typing_method",
    "testing_standard",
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


def _request(
    url: str,
    retries: int = 4,
    backoff: float = 2.0,
    accept: str = "text/tsv",
    timeout: float = 120.0,
) -> bytes:
    """GET *url* with retries on transient failures."""
    last_error: Exception | None = None
    headers = {"User-Agent": USER_AGENT, "Accept": accept}
    for attempt in range(retries):
        request = urllib.request.Request(url, headers=headers)
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                return response.read()
        except urllib.error.HTTPError as error:  # pragma: no cover - network
            # 4xx other than rate limiting means the query itself is wrong;
            # retrying it just delays the traceback by half a minute.
            if 400 <= error.code < 500 and error.code != 429:
                detail = error.read()[:400].decode("utf-8", "replace").strip()
                raise RuntimeError(
                    f"{error.code} {error.reason} for {url}"
                    + (f"\n{detail}" if detail else "")
                ) from error
            last_error = error
            sleep_for = backoff**attempt
            LOGGER.warning("request failed (%s), retrying in %.0fs: %s", error, sleep_for, url)
            time.sleep(sleep_for)
        except (urllib.error.URLError, TimeoutError) as error:  # pragma: no cover - network
            last_error = error
            sleep_for = backoff**attempt
            LOGGER.warning("request failed (%s), retrying in %.0fs: %s", error, sleep_for, url)
            time.sleep(sleep_for)
    raise RuntimeError(f"giving up on {url}") from last_error


def count_matching(core: str, rql: str) -> int | None:
    """How many rows *rql* matches in *core*, or ``None`` if the API won't say.

    The data API reports the full match count in a ``Content-Range`` header even
    when the body is capped, which is the only way to tell a query that returned
    everything from one that was truncated at its limit.
    """
    url = f"{API_ROOT}/{core}/?" + "&".join([rql, "select(genome_id)", "limit(1)"])
    request = urllib.request.Request(
        url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"}
    )
    try:
        with urllib.request.urlopen(request, timeout=60.0) as response:
            header = response.headers.get("Content-Range", "")
    except (urllib.error.URLError, TimeoutError, OSError):  # pragma: no cover - network
        return None
    match = re.search(r"/(\d+)\s*$", header)
    return int(match.group(1)) if match else None


def _query(core: str, rql: str, fields: tuple[str, ...], limit: int) -> pd.DataFrame:
    """Run one paged RQL query against a BV-BRC data core and return a frame."""
    total = count_matching(core, rql)
    if total is not None and total > limit:
        # Not fatal, but it silently turns "a sample of the species" into "a
        # sample of whichever rows the API happens to return first", which is
        # submission order, not random. Raise the caller's limit instead.
        LOGGER.warning(
            "%s: %d rows match but the limit is %d — the collection will be drawn "
            "from a truncated, non-random slice",
            core,
            total,
            limit,
        )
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


def fetch_metadata_for_genomes(genome_ids: Sequence[str], batch_size: int = 150) -> pd.DataFrame:
    """Metadata for a specific set of genomes, fetched in URL-sized batches.

    Needed because the useful collection is defined by *which genomes carry a
    phenotype*, not by the first N genomes of a taxon: capping the metadata
    query instead would intersect an arbitrary slice of the taxon with the
    labelled set and keep whatever happened to overlap.
    """
    unique = list(dict.fromkeys(str(genome_id) for genome_id in genome_ids))
    frames: list[pd.DataFrame] = []
    for start in range(0, len(unique), batch_size):
        batch = unique[start : start + batch_size]
        rql = f"in(genome_id,({','.join(batch)}))"
        frame = _query("genome", rql, GENOME_FIELDS, limit=len(batch))
        if not frame.empty:
            frames.append(frame)
        LOGGER.info(
            "genome metadata: %d/%d requested", min(start + batch_size, len(unique)), len(unique)
        )
    if not frames:
        return pd.DataFrame(columns=list(GENOME_FIELDS))
    return pd.concat(frames, ignore_index=True)


def _antibiotic_rql_value(antibiotic: str) -> str:
    """Build the RQL value for an antibiotic name, working around a quirk.

    ``eq(antibiotic,<name>)`` does not match a stored value containing a space,
    however the space is encoded. Measured against the live API on 2026-12-26
    for ``taxon_id 1773``:

        eq(antibiotic,para-aminosalicylic%20acid)  ->      0 rows
        eq(antibiotic,*aminosalicylic*)            -> 91,318 rows
        keyword(aminosalicylic)                    -> 91,318 rows

    and the stored value is plain ASCII — hyphen 0x2d, space 0x20 — so this is
    the API's parsing, not a data problem and not an encoding we got wrong.
    Every single-word name matches ``eq`` exactly, which is why this went
    unnoticed: the four completed runs were all on single-word drugs.

    Left alone, a run on any multi-word drug fetches **zero rows and raises
    nothing** — the quietest possible failure, and one that looks exactly like
    a drug nobody has phenotyped.

    So a multi-word name is sent as a wildcard instead. That can match more
    than it should (``*acid*`` would), which is safe here only because
    :func:`harmonise_phenotypes` filters on the exact name afterwards; the
    wildcard widens the fetch, never the labelled set. Single-word names keep
    the exact ``eq``, since a wildcard would over-match far worse: ``*rifampin*``
    is fine but ``*ofloxacin*`` would sweep in levofloxacin, moxifloxacin and
    ciprofloxacin, which are different drugs.
    """
    quoted = urllib.parse.quote(antibiotic)
    if " " not in antibiotic and "%20" not in quoted:
        return quoted
    longest = max(antibiotic.split(), key=len)
    LOGGER.info(
        "%r contains a space, which RQL eq() cannot match; querying for *%s* "
        "and filtering exactly afterwards",
        antibiotic,
        longest,
    )
    return f"*{urllib.parse.quote(longest)}*"


def fetch_amr_phenotypes(
    taxon_id: int, antibiotic: str | None = None, limit: int = 1_000_000
) -> pd.DataFrame:
    """Laboratory AMR phenotypes for genomes of *taxon_id*.

    Filtered on ``taxon_id`` rather than ``taxon_lineage_ids``, which this core
    does not carry. Rows sitting under a subspecies taxon are therefore missed
    here; they come back when the frame is intersected with genome metadata,
    which is queried by lineage.
    """
    clauses = [f"eq(taxon_id,{taxon_id})"]
    if antibiotic:
        clauses.append(f"eq(antibiotic,{_antibiotic_rql_value(antibiotic)})")
    rql = f"and({','.join(clauses)})" if len(clauses) > 1 else clauses[0]
    return _query("genome_amr", rql, AMR_FIELDS, limit)


#: Columns of the table :func:`conflicted_genomes` returns. Deliberately
#: without a ``label`` column: the whole point of the table is the genomes for
#: which no label exists, and a column named ``label`` next to them would be
#: taken for one by the first piece of code that merged the two frames.
CONFLICT_COLUMNS = [
    "genome_id",
    "antibiotic",
    "n_measurements",
    "n_resistant",
    "n_susceptible",
    "methods",
]


def _binary_labels(
    frame: pd.DataFrame,
    antibiotic: str,
    synonyms: Mapping[str, Iterable[str]] | None = None,
) -> tuple[pd.DataFrame, str]:
    """Rows of *frame* for *antibiotic*, carrying an integer ``label`` column.

    Shared by :func:`harmonise_phenotypes` and :func:`conflicted_genomes` so
    that the two can never disagree about which rows count. Written as one
    function rather than two because the alternative — the same drug matching,
    the same vocabulary map and the same dropping of ``Intermediate``, spelled
    twice — is the kind of duplication that stays correct until one of the two
    copies is edited, and then quietly labels a genome the other excludes.
    """
    wanted = canonical_drug(antibiotic, synonyms)
    matches = frame["antibiotic"].fillna("").map(
        lambda name: canonical_drug(name, synonyms) == wanted
    )
    subset = frame[matches].copy()
    subset["label"] = (
        subset["resistant_phenotype"].fillna("").str.strip().str.lower().map(PHENOTYPE_MAP)
    )
    subset = subset.dropna(subset=["label"])
    subset["label"] = subset["label"].astype(int)
    return subset, wanted


def _conflicted_ids(subset: pd.DataFrame) -> set[str]:
    """Genome ids carrying more than one distinct label in *subset*."""
    agreement = subset.groupby("genome_id")["label"].nunique()
    return set(agreement[agreement > 1].index)


def conflicted_genomes(
    frame: pd.DataFrame,
    antibiotic: str,
    synonyms: Mapping[str, Iterable[str]] | None = None,
) -> pd.DataFrame:
    """The genomes :func:`harmonise_phenotypes` drops, and how they disagree.

    Without this the dropped genomes leave no trace at all: the labelled table
    simply lacks them, and nothing downstream can tell a genome that was never
    measured from one that was measured twice and answered differently. For
    *M. tuberculosis* that is 11,263 genomes against 33,179 kept — a quarter of
    the collection, discarded silently.

    One row per dropped genome, with the counts that make the disagreement
    legible: a genome measured nine times susceptible and once resistant is a
    different object from one measured once each way, and only the counts say
    which it is. ``methods`` carries the distinct ``laboratory_typing_method``
    values behind those rows, ``;``-joined, because disagreement between two
    methods and disagreement within one are different findings.

    No label is derived here, by majority or otherwise. A majority vote over a
    genome that contradicts itself is a coin flip wearing a label's clothes,
    and on an even split it returns whichever class the rounding rule happens
    to favour — measured on 75 of these genomes, that artefact produced a
    plausible-looking resistance rate that meant nothing.
    """
    if frame.empty:
        return pd.DataFrame(columns=CONFLICT_COLUMNS)

    subset, wanted = _binary_labels(frame, antibiotic, synonyms)
    conflicted = _conflicted_ids(subset)
    if not conflicted:
        return pd.DataFrame(columns=CONFLICT_COLUMNS)

    rows = subset[subset["genome_id"].isin(conflicted)]
    out = rows.groupby("genome_id", as_index=False).agg(
        n_measurements=("label", "size"),
        n_resistant=("label", "sum"),
    )
    out["n_susceptible"] = out["n_measurements"] - out["n_resistant"]
    if "laboratory_typing_method" in rows.columns:
        methods = (
            rows.assign(
                _method=rows["laboratory_typing_method"].fillna("").astype(str).str.strip()
            )
            .groupby("genome_id")["_method"]
            .agg(lambda names: ";".join(sorted({name for name in names if name})))
        )
        out["methods"] = out["genome_id"].map(methods).fillna("")
    else:
        out["methods"] = ""
    out["antibiotic"] = wanted
    return out[CONFLICT_COLUMNS].sort_values("genome_id").reset_index(drop=True)


def harmonise_phenotypes(
    frame: pd.DataFrame,
    antibiotic: str,
    synonyms: Mapping[str, Iterable[str]] | None = None,
) -> pd.DataFrame:
    """Reduce raw AMR rows to one binary label per genome.

    Genomes with contradictory measurements for the same antibiotic are dropped
    outright; a coin flip between ``R`` and ``S`` is not a label. Which genomes
    those were is recoverable through :func:`conflicted_genomes`, which reads
    the same frame through the same matching; stage 01 writes its table beside
    ``labels.tsv``.

    Rows are selected by :func:`amrml.drugs.same_drug`, not by string equality,
    so a config naming TB-Profiler's ``rifampicin`` still finds BV-BRC's
    ``rifampin`` rows. The reconciliation is a table lookup and never a fuzzy
    match — ``rifabutin`` and ``rifapentine`` are different molecules with
    100,782 and 0 rows here respectively, and merging any of them would relabel
    genomes silently. The ``antibiotic`` column of the result carries the
    canonical name, so what is written to disk says which drug these labels
    are for in one vocabulary.
    """
    if frame.empty:
        return pd.DataFrame(columns=["genome_id", "antibiotic", "label"])

    subset, wanted = _binary_labels(frame, antibiotic, synonyms)

    conflicted = _conflicted_ids(subset)
    if conflicted:
        LOGGER.warning(
            "dropping %d genome(s) with conflicting %s phenotypes; "
            "conflicted_genomes() lists them",
            len(conflicted),
            antibiotic,
        )
    subset = subset[~subset["genome_id"].isin(conflicted)]

    return (
        subset.groupby("genome_id", as_index=False)
        .agg(label=("label", "first"))
        .assign(antibiotic=wanted)[["genome_id", "antibiotic", "label"]]
    )


def download_genome(genome_id: str, dest_dir: str | Path, overwrite: bool = False) -> Path:
    """Download one genome's contigs as FASTA, skipping files already present."""
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    target = dest_dir / f"{genome_id}.fna"
    if target.exists() and target.stat().st_size > 0 and not overwrite:
        return target

    if _ftp_is_reachable():
        try:
            payload = _request(
                f"{FTP_ROOT}/{genome_id}/{genome_id}.fna", retries=1, timeout=FTP_TIMEOUT
            )
            if not payload.lstrip().startswith(b">"):
                raise RuntimeError(f"{genome_id}: response is not FASTA")
        except RuntimeError:
            LOGGER.info("%s: FTP failed for this genome, using the data API", genome_id)
            payload = _fetch_contigs_via_api(genome_id)
    else:
        payload = _fetch_contigs_via_api(genome_id)

    # Write via a temporary file so an interrupted run never leaves a partial
    # FASTA that a later run would treat as complete.
    tmp = target.with_suffix(".fna.part")
    tmp.write_bytes(payload)
    tmp.replace(target)
    return target


def _ftp_is_reachable() -> bool:
    """Probe the FTP host once per process and remember the answer.

    Without this, a run on a network that cannot reach the host pays the
    connect timeout for every single genome before falling back — hours of
    waiting for a result the first attempt already established.
    """
    global _FTP_REACHABLE
    if _FTP_REACHABLE is not None:
        return _FTP_REACHABLE
    with _FTP_LOCK:
        if _FTP_REACHABLE is not None:
            return _FTP_REACHABLE
        probe = f"{FTP_ROOT}/{FTP_PROBE_GENOME}/{FTP_PROBE_GENOME}.fna"
        try:
            _request(probe, retries=1, timeout=FTP_PROBE_TIMEOUT)
            _FTP_REACHABLE = True
            LOGGER.info("FTP host reachable; downloading assemblies from it")
        except RuntimeError:
            _FTP_REACHABLE = False
            LOGGER.warning(
                "FTP host unreachable; every assembly will come from the data API instead"
            )
        return _FTP_REACHABLE


def _fetch_contigs_via_api(genome_id: str, max_contigs: int = 5_000) -> bytes:
    """Assemble a genome's contigs into FASTA from the ``genome_sequence`` core.

    The FTP host is unreachable from some networks, and a pipeline that cannot
    download genomes is useless no matter how good the rest of it is. The API
    carries the same sequences, one row per contig, at the cost of JSON
    overhead.
    """
    url = (
        f"{API_ROOT}/genome_sequence/?eq(genome_id,{urllib.parse.quote(genome_id)})"
        f"&select(sequence_id,sequence)&limit({max_contigs})"
    )
    rows = json.loads(_request(url, accept="application/json"))
    if not rows:
        raise RuntimeError(f"{genome_id}: no contigs returned by the data API")

    lines: list[str] = []
    for row in rows:
        sequence = row.get("sequence") or ""
        if not sequence:
            continue
        lines.append(f">{row['sequence_id']}")
        lines.append(sequence.upper())
    if not lines:
        raise RuntimeError(f"{genome_id}: contig rows carried no sequence")
    return ("\n".join(lines) + "\n").encode()
