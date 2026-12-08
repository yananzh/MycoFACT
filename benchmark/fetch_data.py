"""Fetch query GenBank records and cache online BLAST hits."""
import argparse
import json
import os
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

from benchmark.common import DATA_DIR, ManifestRow, read_manifest
from fungal_annot.core.blast_runner import BlastHit, run_blast
from fungal_annot.core.gb_fetcher import fetch_gb_text, parse_gb


def _write_json_atomic(path: Path, obj) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, ensure_ascii=False, indent=2), encoding="utf-8")
    os.replace(tmp, path)


def save_hits(path: Path, hits: list[BlastHit]) -> None:
    _write_json_atomic(path, [asdict(h) for h in hits])


def load_hits(path: Path) -> list[BlastHit]:
    raw = json.loads(path.read_text(encoding="utf-8"))
    return [BlastHit(**item) for item in raw]


def load_query_record(queries_dir: Path, accession: str):
    text, region = fetch_gb_text(accession, email="", cache_dir=str(queries_dir))
    return parse_gb(text, region)


def fetch_queries(rows: list[ManifestRow], queries_dir: Path, email: str) -> None:
    queries_dir.mkdir(parents=True, exist_ok=True)
    seen: set[str] = set()
    for r in rows:
        if r.accession in seen:
            continue
        seen.add(r.accession)
        fetch_gb_text(r.accession, email=email, cache_dir=str(queries_dir))


def fetch_blast(
    rows: list[ManifestRow],
    queries_dir: Path,
    blast_dir: Path,
    email: str,
    blast=run_blast,
) -> None:
    blast_dir.mkdir(parents=True, exist_ok=True)
    seen: set[str] = set()
    for r in rows:
        if r.accession in seen:
            continue
        seen.add(r.accession)
        out = blast_dir / f"{r.accession}.json"
        if out.exists():
            continue
        rec = load_query_record(queries_dir, r.accession)
        seq = str(rec.seq).upper()
        hits = blast(seq, organism="Fungi", hitlist_size=100, email=email)
        save_hits(out, hits)
    meta_path = blast_dir / "_meta.json"
    _write_json_atomic(
        meta_path,
        {"fetched_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")},
    )


def main(argv: list[str] | None = None, *, data_dir: Path = DATA_DIR) -> int:
    parser = argparse.ArgumentParser(description="Fetch queries and cache BLAST hits")
    parser.add_argument("--email", required=True, help="NCBI contact email")
    parser.add_argument("--sets", default="dev,test", help="Comma-separated sets (dev,test)")
    args = parser.parse_args(argv)

    requested_sets = {s.strip() for s in args.sets.split(",") if s.strip()}
    rows = [r for r in read_manifest(data_dir / "manifest.csv") if r.set in requested_sets]
    queries_dir = data_dir / "queries"
    blast_dir = data_dir / "blast"
    fetch_queries(rows, queries_dir, args.email)
    fetch_blast(rows, queries_dir, blast_dir, args.email)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
