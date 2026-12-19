"""Tests for the BV-BRC client.

Nothing here touches the network: the point is the logic wrapped around the
HTTP calls, which is where the bugs were. The live API is checked by hand (see
`docs/pilot.md`); its field names are not this suite's business.
"""

from __future__ import annotations

import io
import urllib.error

import pandas as pd
import pytest

from amrml import bvbrc


def test_metadata_is_fetched_in_batches_without_duplicates(monkeypatch):
    """A long id list is split into URL-sized batches, each asked for once."""
    seen: list[str] = []

    def fake_query(core, rql, fields, limit):
        assert core == "genome"
        ids = rql[len("in(genome_id,(") : -2].split(",")
        seen.extend(ids)
        return pd.DataFrame({"genome_id": ids, "genome_name": [f"g{i}" for i in ids]})

    monkeypatch.setattr(bvbrc, "_query", fake_query)
    requested = [f"573.{i}" for i in range(350)] + ["573.0"]  # trailing duplicate
    frame = bvbrc.fetch_metadata_for_genomes(requested, batch_size=150)

    assert len(seen) == 350, "the duplicate should not be requested twice"
    assert len(frame) == 350
    assert frame["genome_id"].is_unique


def test_empty_request_returns_an_empty_frame_with_the_right_columns(monkeypatch):
    monkeypatch.setattr(bvbrc, "_query", lambda *a, **k: pd.DataFrame())
    frame = bvbrc.fetch_metadata_for_genomes([])
    assert frame.empty
    assert "genome_id" in frame.columns


def test_a_bad_query_fails_immediately_instead_of_retrying(monkeypatch):
    """HTTP 400 means the query is wrong; retrying it only delays the error."""
    calls = {"n": 0}

    def fake_urlopen(request, timeout=0):
        calls["n"] += 1
        raise urllib.error.HTTPError(
            request.full_url, 400, "Bad Request", {}, io.BytesIO(b"undefined field")
        )

    monkeypatch.setattr(bvbrc.urllib.request, "urlopen", fake_urlopen)
    with pytest.raises(RuntimeError, match="400"):
        bvbrc._request("https://example.invalid/api/genome/?bad", retries=4, backoff=0)
    assert calls["n"] == 1


def test_rate_limiting_is_still_retried(monkeypatch):
    """429 is transient, so it must not take the fail-fast path."""
    calls = {"n": 0}

    def fake_urlopen(request, timeout=0):
        calls["n"] += 1
        raise urllib.error.HTTPError(request.full_url, 429, "Too Many", {}, io.BytesIO(b""))

    monkeypatch.setattr(bvbrc.urllib.request, "urlopen", fake_urlopen)
    with pytest.raises(RuntimeError, match="giving up"):
        bvbrc._request("https://example.invalid/api/genome/", retries=3, backoff=0)
    assert calls["n"] == 3


def test_contigs_from_the_api_become_uppercase_fasta(monkeypatch):
    """The API returns lowercase sequence; downstream code assumes upper."""
    payload = b'[{"sequence_id":"c1","sequence":"acgt"},{"sequence_id":"c2","sequence":"ttgn"}]'
    monkeypatch.setattr(bvbrc, "_request", lambda *a, **k: payload)
    fasta = bvbrc._fetch_contigs_via_api("573.1").decode()
    assert fasta == ">c1\nACGT\n>c2\nTTGN\n"


def test_a_genome_with_no_contigs_is_an_error(monkeypatch):
    monkeypatch.setattr(bvbrc, "_request", lambda *a, **k: b"[]")
    with pytest.raises(RuntimeError, match="no contigs"):
        bvbrc._fetch_contigs_via_api("573.1")


def test_the_ftp_host_is_probed_once_not_once_per_genome(monkeypatch, tmp_path):
    """The cost of an unreachable host is one timeout for the run, not 750."""
    monkeypatch.setattr(bvbrc, "_FTP_REACHABLE", None)
    probes = {"n": 0}

    def fake_request(url, **kwargs):
        if url.startswith(bvbrc.FTP_ROOT):
            probes["n"] += 1
            raise RuntimeError("unreachable")
        return b'[{"sequence_id":"c1","sequence":"acgt"}]'

    monkeypatch.setattr(bvbrc, "_request", fake_request)
    for index in range(5):
        bvbrc.download_genome(f"573.{index}", tmp_path)

    assert probes["n"] == 1
    assert len(list(tmp_path.glob("*.fna"))) == 5
