import json

import pytest
from Bio import Entrez

from benchmark.common import ManifestRow
from benchmark.fetch_data import (
    fetch_blast,
    fetch_queries,
    load_hits,
    load_query_record,
    save_hits,
)
from fungal_annot.core.blast_runner import BlastHit
from fungal_annot.core.gb_fetcher import GbFetchError


class _Handle:
    def __init__(self, text: str):
        self._text = text

    def read(self):
        return self._text

    def close(self):
        pass


def _row(acc: str) -> ManifestRow:
    return ManifestRow(
        accession=acc,
        marker="tef1",
        set="dev",
        species="Fusarium referenceus",
        genus="Fusarium",
        phylum="Ascomycota",
        order="Hypocreales",
        length=2000,
        title="Fusarium referenceus tef1 partial cds",
        seed=1,
        selected_at="2026-12-08T00:00:00Z",
    )


def test_hits_roundtrip_including_flags_and_empty(tmp_path):
    p1 = tmp_path / "hits.json"
    hits = [
        BlastHit(
            accession="REF00001.1",
            title="Fusarium solani isolate CBS 123 tef1, complete cds",
            pident=98.5,
            qcovs=100.0,
            evalue=1e-50,
            subject_len=1200,
            subject_start=100,
            subject_end=700,
            flags={"refseq": False, "culture": True, "complete_cds": True, "partial_cds": False},
        )
    ]
    save_hits(p1, hits)
    assert load_hits(p1) == hits

    p2 = tmp_path / "empty.json"
    save_hits(p2, [])
    assert p2.exists()
    assert load_hits(p2) == []


def test_fetch_queries_caches_and_loads_record(tmp_path, ref_gb_text, monkeypatch):
    calls = []
    monkeypatch.setattr(Entrez, "efetch", lambda **params: calls.append(params) or _Handle(ref_gb_text))
    rows = [_row("REF00001.1")]
    fetch_queries(rows, tmp_path, email="me@host.org")
    assert len(calls) == 1
    rec = load_query_record(tmp_path, "REF00001.1")
    assert rec.id == "REF00001.1"


def test_fetch_blast_skips_cached_and_passes_spec_parameters(tmp_path, ref_gb_text, monkeypatch):
    queries_dir = tmp_path / "queries"
    blast_dir = tmp_path / "blast"
    queries_dir.mkdir()
    blast_dir.mkdir()

    monkeypatch.setattr(Entrez, "efetch", lambda **params: _Handle(ref_gb_text))
    rows = [_row("REF00001.1"), _row("REF00002.1")]
    fetch_queries(rows, queries_dir, email="me@host.org")
    save_hits(blast_dir / "REF00001.1.json", [])

    calls = []

    def fake_blast(seq, **kw):
        calls.append((seq, kw))
        return [BlastHit("HIT00001.1", "Fusarium solani tef1", pident=97.0, qcovs=100.0)]

    fetch_blast(rows, queries_dir, blast_dir, email="me@host.org", blast=fake_blast)
    assert len(calls) == 1
    seq_sent, kw = calls[0]
    assert kw == {"organism": "Fungi", "hitlist_size": 100, "email": "me@host.org"}
    rec = load_query_record(queries_dir, "REF00002.1")
    assert seq_sent == str(rec.seq).upper()
    assert (blast_dir / "REF00002.1.json").exists()
    meta = json.loads((blast_dir / "_meta.json").read_text(encoding="utf-8"))
    assert "fetched_at" in meta


def test_fetch_blast_writes_file_even_when_no_hits(tmp_path, ref_gb_text, monkeypatch):
    queries_dir = tmp_path / "queries"
    blast_dir = tmp_path / "blast"
    monkeypatch.setattr(Entrez, "efetch", lambda **params: _Handle(ref_gb_text))
    rows = [_row("REF00001.1")]
    fetch_queries(rows, queries_dir, email="me@host.org")

    fetch_blast(rows, queries_dir, blast_dir, email="me@host.org", blast=lambda seq, **kw: [])
    assert (blast_dir / "REF00001.1.json").exists()
    assert load_hits(blast_dir / "REF00001.1.json") == []


def test_load_query_record_is_cache_only(tmp_path):
    with pytest.raises(GbFetchError):
        load_query_record(tmp_path, "KX000001.1")


def test_fetch_blast_retries_on_timeout(tmp_path, ref_gb_text, monkeypatch):
    from fungal_annot.core.blast_runner import BlastError

    queries_dir = tmp_path / "queries"
    blast_dir = tmp_path / "blast"
    monkeypatch.setattr(Entrez, "efetch", lambda **params: _Handle(ref_gb_text))
    rows = [_row("REF00001.1"), _row("REF00002.1")]
    fetch_queries(rows, queries_dir, email="me@host.org")

    attempts = {}

    def flaky_blast(seq, **kw):
        n = attempts.get(seq[:16], 0) + 1
        attempts[seq[:16]] = n
        if n == 1:
            raise BlastError("Online BLAST timed out after 1200 s (RID TEST)")
        return [BlastHit("HIT00001.1", "Fusarium solani tef1", pident=97.0, qcovs=100.0)]

    fetch_blast(
        rows,
        queries_dir,
        blast_dir,
        email="me@host.org",
        blast=flaky_blast,
        workers=2,
        timeout_retries=1,
    )
    assert (blast_dir / "REF00001.1.json").exists()
    assert (blast_dir / "REF00002.1.json").exists()
