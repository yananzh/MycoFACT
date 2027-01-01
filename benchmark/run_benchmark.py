"""Benchmark runner with freeze-tag and offline-cache guards."""
import argparse
import json
import subprocess
import unittest.mock
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

from benchmark.common import DATA_DIR, SCENARIOS, ManifestRow, candidate_hits, read_manifest, species_of_record
from benchmark.fetch_data import load_hits, load_query_record
from fungal_annot import __version__
from fungal_annot.core.blast_runner import BlastHit, default_hits
from fungal_annot.core.gb_fetcher import GbFetchError, fetch_gb_text
from fungal_annot.core.models import SeqInput
from fungal_annot.core.presets import get as get_preset
from fungal_annot.services.pipeline import PipelineConfig, annotate_sequence
from fungal_annot.services.project_store import _feature_to_dict


class CacheMissError(Exception):
    pass


class NotFrozenError(Exception):
    pass


@dataclass(frozen=True)
class FreezeInfo:
    commit: str
    tag: str | None
    dirty: bool
    frozen: bool


def _git(args: list[str]) -> str:
    return subprocess.check_output(["git", *args], text=True, stderr=subprocess.DEVNULL).strip()


def check_frozen(
    set_name: str,
    force: bool = False,
    git: Callable[[list[str]], str] | None = None,
) -> FreezeInfo:
    if git is None:
        git = _git
    try:
        commit = git(["rev-parse", "HEAD"])
        dirty = bool(
            git(["status", "--porcelain", "--", ".", ":(exclude)benchmark/results"]).strip()
        )
    except (subprocess.CalledProcessError, FileNotFoundError, OSError):
        commit = ""
        dirty = False
    try:
        tag = (git(["describe", "--exact-match", "--tags", "HEAD"]) or None) if commit else None
    except Exception:
        tag = None
    frozen = bool(commit) and (not dirty) and (tag is not None)
    if set_name == "test" and not frozen and not force:
        raise NotFrozenError(
            "Test set requires a clean working tree on a tagged commit "
            f"(commit={commit[:7]}, tag={tag}, dirty={dirty}). "
            "Pass --force to override and mark the run as unfrozen."
        )
    return FreezeInfo(commit=commit, tag=tag, dirty=dirty, frozen=frozen)


def offline_fetch(real=fetch_gb_text) -> Callable:
    def wrapper(accession: str, **kw):
        kw["email"] = ""
        try:
            return real(accession, **kw)
        except GbFetchError as ex:
            raise CacheMissError(f"Offline cache miss for {accession}: {ex}") from ex

    return wrapper


def run_one(
    row: ManifestRow,
    record,
    hits: list[BlastHit],
    scenario: str,
    cfg: PipelineConfig,
    fetch,
    refs_used_dir: Path,
    diagnostic: bool = False,
) -> dict:
    seq = str(record.seq).upper()
    query_species = species_of_record(record) or row.species
    preset = get_preset(row.marker)
    cands = candidate_hits(
        hits,
        query_accession=row.accession,
        query_species=query_species,
        query_len=len(seq),
        preset=preset,
        scenario=scenario,
    )
    cands = default_hits(cands, len(seq))
    if not cands:
        return {
            "accession": row.accession,
            "marker": row.marker,
            "set": row.set,
            "scenario": scenario,
            "diagnostic": diagnostic,
            "status": None,
            "issues": [],
            "no_reference": True,
            "reference": None,
            "region": None,
            "reference_file": None,
            "pident": None,
            "qcovs": None,
            "nt_identity": None,
            "features": [],
            "error": None,
        }

    fetched_texts: dict[tuple[str, str], str] = {}

    def fetch_wrapper(accession: str, **kw):
        text, region = fetch(accession, **kw)
        fetched_texts[(accession, region)] = text
        return text, region

    with unittest.mock.patch("fungal_annot.services.pipeline.fetch_gb_text", fetch_wrapper):
        res = annotate_sequence(
            SeqInput(seq_id=row.accession, seq=seq, gene_type=row.marker, source_qualifiers={"organism": query_species}),
            cfg,
            hits=cands,
        )

    ref_acc = res.provenance.reference or None
    ref_reg = res.provenance.region or None
    ref_file = None
    if ref_acc and ref_reg and (ref_acc, ref_reg) in fetched_texts:
        safe_reg = ref_reg.replace("..", "-")
        fname = f"{ref_acc}__{safe_reg}.gb"
        refs_used_dir.mkdir(parents=True, exist_ok=True)
        (refs_used_dir / fname).write_text(fetched_texts[(ref_acc, ref_reg)], encoding="utf-8")
        ref_file = f"{refs_used_dir.name}/{fname}"

    issues_list = [{"level": i.level, "code": i.code, "message": i.message} for i in res.issues]
    no_ref = any(i.code == "no_reference_features" for i in res.issues)
    err = "; ".join(i.message for i in res.issues if i.code == "pipeline") or None
    return {
        "accession": row.accession,
        "marker": row.marker,
        "set": row.set,
        "scenario": scenario,
        "diagnostic": diagnostic,
        "status": res.status,
        "issues": issues_list,
        "no_reference": no_ref,
        "reference": ref_acc,
        "region": ref_reg,
        "reference_file": ref_file,
        "pident": res.provenance.pident,
        "qcovs": res.provenance.qcovs,
        "nt_identity": res.provenance.nt_identity,
        "features": [_feature_to_dict(f) for f in res.features],
        "error": err,
    }


def run_set(
    rows: list[ManifestRow],
    set_name: str,
    *,
    diagnostic: bool = False,
    online: bool = False,
    email: str = "",
    force: bool = False,
    data_dir: Path = DATA_DIR,
    out_dir: Path | None = None,
) -> Path:
    freeze = check_frozen(set_name, force=force)
    started_at = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    target_out = out_dir or (Path(__file__).resolve().parent / "results" / set_name)
    target_out.mkdir(parents=True, exist_ok=True)
    refs_used_dir = target_out / "refs_used"

    cfg = PipelineConfig(
        email=email if online else "",
        cache_dir=str(data_dir / "refs"),
        identity_threshold=0.0 if diagnostic else 97.0,
        online=online,
    )
    fetch = fetch_gb_text if online else offline_fetch()

    set_rows = [r for r in rows if r.set == set_name]
    records = []
    for row in set_rows:
        rec = load_query_record(data_dir / "queries", row.accession)
        hits = load_hits(data_dir / "blast" / f"{row.accession}.json")
        for scenario in SCENARIOS:
            records.append(
                run_one(
                    row,
                    rec,
                    hits,
                    scenario,
                    cfg,
                    fetch,
                    refs_used_dir,
                    diagnostic=diagnostic,
                )
            )

    runs_name = "runs_diagnostic.jsonl" if diagnostic else "runs.jsonl"
    runs_path = target_out / runs_name
    with runs_path.open("w", encoding="utf-8", newline="\n") as fh:
        for item in records:
            fh.write(json.dumps(item, ensure_ascii=False) + "\n")

    blast_meta_path = data_dir / "blast" / "_meta.json"
    blast_fetched_at = None
    if blast_meta_path.exists():
        blast_fetched_at = json.loads(blast_meta_path.read_text(encoding="utf-8")).get("fetched_at")

    meta_name = "meta_diagnostic.json" if diagnostic else "meta.json"
    meta = {
        "commit": freeze.commit,
        "tag": freeze.tag,
        "frozen": freeze.frozen,
        "dirty": freeze.dirty,
        "set": set_name,
        "diagnostic": diagnostic,
        "software_version": __version__,
        "started_at": started_at,
        "blast_fetched_at": blast_fetched_at,
    }
    (target_out / meta_name).write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
    return runs_path


def main(argv: list[str] | None = None, *, data_dir: Path = DATA_DIR) -> int:
    parser = argparse.ArgumentParser(description="Run MycoFACT benchmark on a dataset split")
    parser.add_argument("--set", dest="set_name", required=True, choices=("dev", "test"))
    parser.add_argument("--diagnostic", action="store_true", help="Run with identity_threshold=0")
    parser.add_argument("--online", action="store_true", help="Allow fetching uncached references")
    parser.add_argument("--email", default="", help="NCBI contact email (required with --online)")
    parser.add_argument("--force", action="store_true", help="Allow unfrozen test run")
    args = parser.parse_args(argv)

    if args.online and not args.email.strip():
        parser.error("--online requires --email")

    rows = read_manifest(data_dir / "manifest.csv")
    out = run_set(
        rows,
        args.set_name,
        diagnostic=args.diagnostic,
        online=args.online,
        email=args.email,
        force=args.force,
        data_dir=data_dir,
    )
    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
