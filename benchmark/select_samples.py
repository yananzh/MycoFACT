"""Stratified sample selection from NCBI GenBank."""
import argparse
import hashlib
import http.client
import random
import sys
import time
from collections import Counter
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable, Iterable
from urllib.error import URLError

from Bio import Entrez

from benchmark.common import (
    DATA_DIR,
    ManifestRow,
    genus_of,
    read_manifest,
    species_of_record,
    taxonomy_of_record,
    write_manifest,
)
from benchmark.markers import MARKERS, Marker, build_term
from benchmark.truth import truth_problem
from fungal_annot.core.gb_fetcher import (
    GbFetchError,
    Throttle,
    _is_complete_gb,
    _read_text,
    _write_atomic,
    fetch_gb_text,
    parse_gb,
)

_PRIORITY_PHYLA = ("Ascomycota", "Basidiomycota", "Mucoromycota")


@dataclass(frozen=True)
class Candidate:
    accession: str
    marker: str
    species: str
    genus: str
    phylum: str
    order: str
    length: int
    title: str


def species_set(species: str, seed: int, dev_percent: int = 16) -> str:
    digest = hashlib.sha1(f"{seed}:{species}".encode("utf-8")).digest()
    bucket = int.from_bytes(digest[:4], "big") % 100
    return "dev" if bucket < dev_percent else "test"


def collect_candidates(
    marker: Marker,
    records: Iterable,
    *,
    seed: int = 1,
    n_dev: int = 4,
    n_test: int = 10,
    per_species: int = 2,
    per_genus: int = 4,
    pool_size: int = 60,
    target_sets: tuple[str, ...] = ("dev", "test"),
) -> tuple[list[Candidate], dict[str, int]]:
    dev_cap = max(2 * n_dev, pool_size // 5)
    test_cap = max(2 * n_test, pool_size)
    reasons: dict[str, int] = {}
    cands: list[Candidate] = []
    seen_acc: set[str] = set()
    sp_counts = {"dev": Counter(), "test": Counter()}
    gen_counts = {"dev": Counter(), "test": Counter()}
    cap_counts = {"dev": 0, "test": 0}

    for rec in records:
        prob = truth_problem(rec, marker)
        if prob is not None:
            reasons[prob] = reasons.get(prob, 0) + 1
            continue
        acc = rec.id
        if acc in seen_acc:
            continue
        seen_acc.add(acc)
        species = species_of_record(rec)
        genus = genus_of(species)
        phylum, order = taxonomy_of_record(rec)
        cand = Candidate(
            accession=acc,
            marker=marker.name,
            species=species,
            genus=genus,
            phylum=phylum,
            order=order,
            length=len(rec.seq),
            title=rec.description or "",
        )
        cands.append(cand)
        s = species_set(species, seed)
        if sp_counts[s][species] < per_species and gen_counts[s][genus] < per_genus:
            sp_counts[s][species] += 1
            gen_counts[s][genus] += 1
            cap_counts[s] += 1
        dev_ok = ("dev" not in target_sets) or (cap_counts["dev"] >= dev_cap)
        test_ok = ("test" not in target_sets) or (cap_counts["test"] >= test_cap)
        if dev_ok and test_ok:
            break

    return cands, reasons


def _phylum_order_key(phylum: str) -> tuple[int, str]:
    if phylum in _PRIORITY_PHYLA:
        return (_PRIORITY_PHYLA.index(phylum), phylum)
    return (len(_PRIORITY_PHYLA), phylum)


def _sample_group(
    pool: list[Candidate],
    target_n: int,
    seed: int,
    marker: str,
    set_name: str,
    per_species: int,
    per_genus: int,
    per_order: int,
) -> list[Candidate]:
    if target_n <= 0 or not pool:
        return []
    rng = random.Random(f"{seed}:{marker}:{set_name}")
    shuffled = list(pool)
    rng.shuffle(shuffled)

    by_phylum: dict[str, list[Candidate]] = {}
    for c in shuffled:
        by_phylum.setdefault(c.phylum, []).append(c)
    phyla = sorted(by_phylum, key=_phylum_order_key)

    chosen: list[Candidate] = []
    chosen_acc: set[str] = set()
    sp_cnt: Counter[str] = Counter()
    gen_cnt: Counter[str] = Counter()
    ord_cnt: Counter[str] = Counter()

    def can_take(c: Candidate, enforce_order: bool) -> bool:
        if c.accession in chosen_acc:
            return False
        if sp_cnt[c.species] >= per_species or gen_cnt[c.genus] >= per_genus:
            return False
        if enforce_order and ord_cnt[c.order] >= per_order:
            return False
        return True

    def take(c: Candidate) -> None:
        chosen.append(c)
        chosen_acc.add(c.accession)
        sp_cnt[c.species] += 1
        gen_cnt[c.genus] += 1
        ord_cnt[c.order] += 1

    # Round 1: rotate across phyla with per_order cap
    while len(chosen) < target_n:
        progressed = False
        for ph in phyla:
            if len(chosen) >= target_n:
                break
            queue = by_phylum[ph]
            for i, c in enumerate(queue):
                if can_take(c, enforce_order=True):
                    take(c)
                    queue.pop(i)
                    progressed = True
                    break
        if not progressed:
            break

    # Round 2: relax per_order if still short
    if len(chosen) < target_n:
        for c in shuffled:
            if len(chosen) >= target_n:
                break
            if can_take(c, enforce_order=False):
                take(c)

    return chosen


def split_and_sample(
    candidates: list[Candidate],
    n_dev: int = 4,
    n_test: int = 10,
    seed: int = 1,
    per_species: int = 2,
    per_genus: int = 4,
    per_order: int = 6,
    selected_at: str | None = None,
) -> list[ManifestRow]:
    stamp = selected_at or datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    grouped: dict[tuple[str, str], list[Candidate]] = {}
    for c in candidates:
        s = species_set(c.species, seed)
        grouped.setdefault((c.marker, s), []).append(c)

    rows: list[ManifestRow] = []
    for (marker, set_name), pool in grouped.items():
        target = n_dev if set_name == "dev" else n_test
        picked = _sample_group(pool, target, seed, marker, set_name, per_species, per_genus, per_order)
        for c in picked:
            rows.append(
                ManifestRow(
                    accession=c.accession,
                    marker=c.marker,
                    set=set_name,
                    species=c.species,
                    genus=c.genus,
                    phylum=c.phylum,
                    order=c.order,
                    length=c.length,
                    title=c.title,
                    seed=seed,
                    selected_at=stamp,
                )
            )
    return rows


def _esearch(term: str, retmax: int, email: str) -> list[str]:
    throttle = Throttle(1.2)
    for attempt in range(3):
        handle = None
        try:
            throttle.wait()
            handle = Entrez.esearch(
                db="nuccore", term=term, retmax=retmax, idtype="acc", email=email
            )
            res = Entrez.read(handle)
            return list(res.get("IdList", []))
        except (URLError, OSError, http.client.HTTPException) as ex:
            if attempt == 2:
                raise GbFetchError(f"Entrez esearch failed after 3 attempts: {ex}") from ex
            time.sleep(5 * (2**attempt))
        finally:
            if handle is not None:
                handle.close()
    return []


def _split_gb_records(text: str) -> list[str]:
    blocks: list[str] = []
    cur: list[str] = []
    for line in text.splitlines(keepends=True):
        if not cur and not line.strip():
            continue
        cur.append(line)
        if line.rstrip() == "//":
            blocks.append("".join(cur))
            cur = []
    return blocks


def prefetch_batch(
    accessions: list[str],
    *,
    email: str,
    cache_dir: Path,
    throttle: Throttle | None = None,
) -> None:
    cache_dir.mkdir(parents=True, exist_ok=True)
    missing: list[str] = []
    for acc in accessions:
        cf = cache_dir / f"{acc.replace('.', '_')}_full.gb"
        if not _is_complete_gb(_read_text(str(cf))):
            missing.append(acc)
    if not missing:
        return
    th = throttle or Throttle(1.2)
    text = ""
    for attempt in range(3):
        handle = None
        try:
            th.wait()
            handle = Entrez.efetch(
                db="nuccore",
                id=",".join(missing),
                rettype="gb",
                retmode="text",
                email=email,
            )
            text = handle.read()
            break
        except (URLError, OSError, http.client.HTTPException):
            if attempt == 2:
                return
            time.sleep(5 * (2**attempt))
        finally:
            if handle is not None:
                handle.close()
    if not text:
        return
    by_acc = {a: a for a in missing}
    by_base = {a.split(".", 1)[0]: a for a in missing}
    for block in _split_gb_records(text):
        if not _is_complete_gb(block):
            continue
        try:
            rec = parse_gb(block)
        except Exception:
            continue
        target = by_acc.get(rec.id) or by_base.get(rec.id.split(".", 1)[0])
        if target:
            cf = cache_dir / f"{target.replace('.', '_')}_full.gb"
            _write_atomic(str(cf), block)


def main(
    argv: list[str] | None = None,
    *,
    manifest_path: Path | None = None,
    candidates_dir: Path | None = None,
    esearch_fn: Callable[[str, int, str], list[str]] | None = None,
    fetch_fn: Callable[..., tuple[str, str]] | None = None,
) -> int:
    parser = argparse.ArgumentParser(description="Select benchmark samples from NCBI")
    parser.add_argument("--email", required=True, help="NCBI contact email")
    parser.add_argument("--sets", default="dev,test", help="Comma-separated sets (dev,test)")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--retmax", type=int, default=2000)
    parser.add_argument("--n-dev", type=int, default=4)
    parser.add_argument("--n-test", type=int, default=10)
    args = parser.parse_args(argv)

    requested_sets = tuple(s.strip() for s in args.sets.split(",") if s.strip())
    if not requested_sets or any(s not in ("dev", "test") for s in requested_sets):
        parser.error("--sets must be a comma-separated subset of dev,test")

    m_path = manifest_path or (DATA_DIR / "manifest.csv")
    c_dir = candidates_dir or (DATA_DIR / "candidates")
    esearch = esearch_fn or _esearch
    fetch = fetch_fn or fetch_gb_text
    use_batch = fetch_fn is None
    batch_throttle = Throttle(1.2)

    new_rows: list[ManifestRow] = []
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    for name, marker in MARKERS.items():
        term = build_term(marker)
        accs = list(esearch(term, args.retmax, args.email))
        rng = random.Random(f"{args.seed}:{name}:esearch")
        rng.shuffle(accs)

        def iter_records(acc_list=accs):
            for i in range(0, len(acc_list), 50):
                chunk = acc_list[i : i + 50]
                if use_batch:
                    prefetch_batch(
                        chunk,
                        email=args.email,
                        cache_dir=c_dir,
                        throttle=batch_throttle,
                    )
                for acc in chunk:
                    try:
                        text, region = fetch(acc, email=args.email, cache_dir=str(c_dir))
                        yield parse_gb(text, region)
                    except GbFetchError as ex:
                        print(f"[{name}] skip {acc}: {ex}", file=sys.stderr)

        cands, reasons = collect_candidates(
            marker,
            iter_records(),
            seed=args.seed,
            n_dev=args.n_dev,
            n_test=args.n_test,
            target_sets=requested_sets,
        )
        sampled = [
            r
            for r in split_and_sample(
                cands,
                n_dev=args.n_dev,
                n_test=args.n_test,
                seed=args.seed,
                selected_at=stamp,
            )
            if r.set in requested_sets
        ]
        new_rows.extend(sampled)

        for s in requested_sets:
            s_rows = [r for r in sampled if r.set == s]
            target = args.n_dev if s == "dev" else args.n_test
            phyla_dist = dict(Counter(r.phylum for r in s_rows))
            order_dist = dict(Counter(r.order for r in s_rows))
            print(
                f"[{name}][{s}] selected={len(s_rows)}/{target} "
                f"phyla={phyla_dist} orders={order_dist}"
            )
            if len(s_rows) < target:
                print(
                    f"WARNING: [{name}][{s}] shortfall: got {len(s_rows)} < target {target}",
                    file=sys.stderr,
                )
        print(f"[{name}] rejection reasons: {reasons}")

    existing = read_manifest(m_path)
    preserved = [r for r in existing if r.set not in requested_sets]
    write_manifest(m_path, preserved + new_rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
