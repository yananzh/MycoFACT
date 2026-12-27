"""Run from repository root with the current source checked out at v0.5.1."""

# ruff: noqa: E402
import sys
import subprocess
import hashlib
import csv
import json
import time
import io
import random
import shutil
import platform
import Bio
from datetime import datetime, timezone
from pathlib import Path
from collections import defaultdict
from urllib.request import urlopen
from urllib.parse import urlencode
from Bio import SeqIO
from dataclasses import asdict

root = Path.cwd()
rev = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
sys.path.insert(0, str(root))
from fungal_annot.core import genome_reference as genome
from fungal_annot.services.project_store import load_settings
from benchmark.run_benchmark import (
    read_manifest,
    candidate_hits,
    load_query_record,
    load_hits,
    get_preset,
)
from benchmark.markers import MARKERS
from benchmark.truth import truth_feature
from benchmark.compare import compare_feature
from fungal_annot.core.blast_runner import default_hits
from fungal_annot.services import pipeline as pipe
from fungal_annot.core.consensus import review, record_evidence
from fungal_annot.core.models import Provenance, SeqInput
from fungal_annot.core.feature_parser import extract_features

data = Path("benchmark/data")
out = Path("benchmark/results/v051")
cache = Path("build/evidence051")
for folder in (out, cache):
    folder.mkdir(parents=True, exist_ok=True)
manifest = read_manifest(data / "manifest.csv")
samples = [r for r in manifest if r.set == "test"]
records = {
    r.accession: load_query_record(data / "queries", r.accession) for r in manifest
}


def pool(r, scenario):
    hits = load_hits(data / "blast" / (r.accession + ".json"))
    ranked = candidate_hits(
        hits,
        query_accession=r.accession,
        query_species=r.species,
        query_len=int(r.length),
        preset=get_preset(r.marker),
        scenario=scenario,
    )
    return ranked


pools = {
    (r.accession, s): default_hits(pool(r, s), int(r.length))
    for r in samples
    for s in ("self", "species")
}


def prepare():
    need = {h.accession for hits in pools.values() for h in hits[:5]}
    for a in sorted(need):
        name = a.replace(".", "_") + "_full.gb"
        for folder in [data / "refs", Path("build/bench050/refs")]:
            if (folder / name).exists() and not (cache / name).exists():
                shutil.copyfile(folder / name, cache / name)
    missing = sorted(
        a for a in need if not (cache / (a.replace(".", "_") + "_full.gb")).exists()
    )
    print("missing", len(missing), flush=True)
    for i in range(0, len(missing), 35):
        time.sleep(0.6)
        params = dict(
            db="nuccore",
            id=",".join(missing[i : i + 35]),
            rettype="gb",
            retmode="text",
            tool="MycoFACT",
        )
        try:
            with urlopen(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
                + urlencode(params),
                timeout=35,
            ) as f:
                text = f.read().decode()
            for block in text.split("\n//"):
                if not block.strip():
                    continue
                gb = block.strip() + "\n//\n"
                rec = SeqIO.read(io.StringIO(gb), "genbank")
                if rec.id in missing:
                    (cache / (rec.id.replace(".", "_") + "_full.gb")).write_text(
                        gb, encoding="utf8"
                    )
        except Exception as e:
            print(type(e).__name__, flush=True)


if "prepare" in sys.argv:
    prepare()
    sys.exit()


def evidence(rec):
    p = Provenance()
    record_evidence(rec, p)
    return set(p.evidence_ids)


def sample_ids(rec):
    return {v for v in evidence(rec) if not v.startswith("sequence:")}


def query(r):
    return SeqInput(
        r.accession, str(records[r.accession].seq), r.marker, {"organism": r.species}
    )


def rescue(r, live):
    q = query(r)
    folder = (Path("build/evidence050") if "paired" in sys.argv else cache) / "genome"
    folder.mkdir(exist_ok=True)
    cfg = pipe.PipelineConfig(
        email=load_settings().get("email", "") if live else "replay@example.invalid",
        cache_dir=str(folder),
        genome_only=True,
    )
    trace = []
    refs = {}

    def lookup(provider, species, preset, cfg):
        key = folder / (species + "_" + preset.name + provider.__name__ + ".json")
        if not key.exists() or (live and "failure" in key.read_text()):
            if not live:
                raise RuntimeError(str(key))
            try:
                items = [asdict(locus) for locus in provider(species, preset, cfg)]
            except Exception as e:
                items = {"failure": type(e).__name__}
            key.write_text(json.dumps(items))
        items = json.loads(key.read_text())
        trace.append(
            [provider.__name__, len(items) if isinstance(items, list) else "error"]
        )
        if isinstance(items, dict):
            raise genome.GbFetchError("provider unavailable")
        return [genome.Locus(**item) for item in items]

    cfg.lookup_cache.get = lookup
    original = genome.fetch_gb_text

    def fetch(a, **kw):
        if not live:
            kw["email"] = ""
        kw["cache_dir"] = str(folder)
        try:
            text, region = original(a, **kw)
        except genome.GbFetchError as exc:
            if not live:
                raise RuntimeError("Missing frozen window " + a) from exc
            raise
        rec = genome.parse_gb(text, region)
        refs[a] = rec
        if (
            sample_ids(rec) & sample_ids(records[r.accession])
            or a.split(".")[0] == r.accession.split(".")[0]
        ):
            trace.append([a, "excluded"])
            raise genome.GbFetchError("shared source")
        return text, region

    genome.fetch_gb_text = fetch
    try:
        if live:
            result = pipe.annotate_sequence(q, cfg, hits=[])
        else:
            from unittest.mock import patch

            cfg.genome_only = False
            cfg.cache_dir = str(cache)
            ranked = pool(r, "self")

            def local_fetch(a, **kw):
                kw["email"] = ""
                return original(a, **kw)

            with (
                patch.object(pipe, "run_blast", return_value=ranked),
                patch.object(pipe, "fetch_gb_text", local_fetch),
            ):
                result = pipe.annotate_sequence(q, cfg)

    finally:
        genome.fetch_gb_text = original
    ref = refs.get(result.provenance.reference)
    verified = bool(
        ref
        and any(x.startswith("sample:") for x in sample_ids(ref))
        and any(x.startswith("sample:") for x in sample_ids(records[r.accession]))
    )
    return result, verified, trace


if "capture" in sys.argv:
    for r in samples:
        if (
            not pools[r.accession, "self"] and "only" not in sys.argv
        ) or r.accession in sys.argv:
            res, verified, trace = rescue(r, True)
            print(
                r.accession,
                res.status,
                res.provenance.reference,
                verified,
                trace,
                flush=True,
            )
    sys.exit()


def save(name, rows):
    with (out / name).open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def score(r, res):
    rec = records[r.accession]
    truth = truth_feature(rec, MARKERS[r.marker])
    feats = res.features if res else []
    check = compare_feature(feats, truth)
    targets = [f for f in feats if f.ftype == truth.ftype]
    t = targets[0] if len(targets) == 1 else None

    def coords(f):
        return [(p.start, p.end) for p in f.parts]

    def junctions(f):
        return [(p.end, q.start) for p, q in zip(f.parts, f.parts[1:])]

    def gene(fs):
        return sorted(
            (f.start, f.end, f.strand, f.parts[0].partial_low, f.parts[-1].partial_high)
            for f in fs
            if f.ftype == "gene" and f.parts
        )

    expected = gene(extract_features(rec, get_preset(r.marker)))
    observed = gene(feats)
    match = expected == observed if expected else None
    strict = bool(t and check.strict)
    return dict(
        strict=strict,
        complete=strict and match is not False,
        gene=match,
        expected_gene=expected,
        observed_gene=observed,
        segments=bool(t and coords(t) == coords(truth)),
        splice=bool(t and junctions(t) == junctions(truth))
        if junctions(truth) or (t and junctions(t))
        else None,
        strand=check.strand_agree,
        partial=check.partial_agree,
        frame=check.codon_start_agree,
        tolerant=bool(
            t
            and check.tolerant
            and check.codon_start_agree is not False
            and check.partial_agree
        ),
        expected=coords(truth),
        observed=coords(t) if t else [],
        extras=check.n_extra,
    )


def audit():
    dev = [r for r in manifest if r.set == "dev"]
    blocked = set().union(*(evidence(records[r.accession]) for r in dev))
    species = {r.species.casefold() for r in dev}
    rows = []
    for r in samples:
        shared = blocked & evidence(records[r.accession])
        rows.append(
            dict(
                id=r.accession,
                species=r.species,
                marker=r.marker,
                shared=sorted(shared),
                eligible=not shared and r.species.casefold() not in species,
            )
        )
    save("split.csv", rows)
    return {x["id"] for x in rows if x["eligible"]}


def regular():
    eligible = audit()
    rows = []
    candidates = []
    cfg = pipe.PipelineConfig(online=False, cache_dir=str(cache))
    for r in samples:
        sid = r.accession
        q = query(r)
        for scenario in ("self", "species"):
            hits = pools[sid, scenario][:5]
            variants = {}
            base = dict(
                id=sid,
                marker=r.marker,
                species=r.species,
                scenario=scenario,
                heldout=sid in eligible,
            )
            for h in hits:
                res = pipe.annotate_sequence(q, cfg, hits=[h])
                if not res.provenance.reference:
                    raise RuntimeError((h.accession, res.issues))
                shared = evidence(records[sid]) & set(res.provenance.evidence_ids)
                excluded = bool(
                    shared
                    or (
                        scenario == "species"
                        and res.provenance.organism.casefold().split()[:2]
                        == r.species.casefold().split()[:2]
                    )
                )
                candidates.append(
                    dict(
                        **base,
                        ref=h.accession,
                        excluded=excluded,
                        shared=sorted(shared),
                        status=res.status,
                        issues=[i.code for i in res.issues],
                        **score(r, res),
                    )
                )
                if not excluded:
                    variants[h.accession] = res
            for k in (1, 5):
                sub = dict(list(variants.items())[:k])
                comp = review(sub, sub, r.species)
                best = comp.recommended or next(iter(comp.order), None)
                winner = sub.get(best)
                rows.append(
                    dict(
                        **base,
                        k=k,
                        n=len(sub),
                        ref=best,
                        grade=comp.grades.get(best),
                        status=winner.status if winner else "no_reference",
                        support=comp.support.get(best),
                        sources=comp.sources.get(best),
                        recommended=bool(comp.recommended),
                        any_correct=any(score(r, v)["complete"] for v in sub.values()),
                        any_usable=any(
                            v.status in ("green", "yellow") and score(r, v)["complete"]
                            for v in sub.values()
                        ),
                        rescue_needed=not sub
                        or all(v.status == "red" for v in sub.values()),
                        issues=[i.code for i in winner.issues] if winner else [],
                        **score(r, winner),
                    )
                )
    save("regular.csv", rows)
    save("candidates.csv", candidates)
    print(
        "eligible",
        len(eligible),
        "excluded references",
        sum(x["excluded"] for x in candidates),
    )
    print(
        "additional rescue",
        [
            x["id"]
            for x in rows
            if x["scenario"] == "self"
            and x["k"] == 5
            and x["rescue_needed"]
            and pools[x["id"], "self"]
        ],
    )


if "regular" in sys.argv:
    regular()
    sys.exit()


def read(name):
    with (out / name).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def frozen_files():
    files = [data / "manifest.csv", Path("benchmark/release051.py")]
    files.append(Path("benchmark/results/v050/freeze.json"))
    files.extend(p for p in Path("build/evidence050/genome").rglob("*") if p.is_file())
    files.extend(Path("fungal_annot").rglob("*.py"))
    files.append(Path("fungal_annot/resources/presets.json"))
    files.extend(p for p in cache.rglob("*") if p.is_file())
    files.extend(
        p for sub in ("queries", "blast") for p in (data / sub).glob("*") if p.is_file()
    )
    return {
        p.as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(files)
    }


def replay():
    baseline = {
        x["id"]: x
        for x in read("regular.csv")
        if x["k"] == "5" and x["scenario"] == "self"
    }
    rows = []
    for r in samples:
        b = baseline[r.accession]
        if b["rescue_needed"] != "True":
            continue
        res, verified, trace = rescue(r, False)
        p = res.provenance
        key = r.accession
        trigger = (
            "QC failure"
            if int(b["n"])
            else ("partial" if pool(r, "self") else "empty after exclusion")
        )
        if not trace:
            raise ValueError("Genome rescue was never triggered for " + key)
        matched = score(r, res)
        rows.append(
            dict(
                id=key,
                marker=r.marker,
                species=r.species,
                trigger=trigger,
                baseline=b["status"],
                baseline_match=b["complete"],
                status=res.status,
                ref=p.reference if p.source == "genome" else "",
                region=p.region,
                locus=p.genome_label,
                trace=trace,
                verified=verified,
                reviewable=res.status != "red",
                issues=[i.message for i in res.issues],
                attempts=p.attempts,
                **matched,
            )
        )
    save("paired_rescue.csv" if "paired" in sys.argv else "rescue.csv", rows)


def interval(rows, fn):
    groups = defaultdict(list)
    for row in rows:
        groups[row["species"]].append(int(fn(row)))
    n = len(rows)
    if not n:
        return "—"
    units = [(sum(v), len(v)) for v in groups.values()]
    k = sum(a for a, b in units)
    val = f"{k}/{n} ({100 * k / n:.1f}%)"
    if k in (0, n) or len(units) < 2:
        return val
    rng = random.Random(503)
    draws = []
    for _ in range(2000):
        hits, counts = zip(*rng.choices(units, k=len(units)))
        draws.append(sum(hits) / sum(counts))
    draws.sort()
    return val + f" [{100 * draws[49]:.1f}, {100 * draws[1949]:.1f}]"


def summarize():
    rows = read("regular.csv")
    summary = []
    for s in ("self", "species"):
        for k in ("1", "5"):
            subset = [
                x
                for x in rows
                if x["scenario"] == s and x["k"] == k and x["heldout"] == "True"
            ]
            for field, values in (
                ("all", ["all"]),
                ("marker", sorted(MARKERS)),
                ("grade", "ABCD"),
            ):
                for value in values:
                    group = [x for x in subset if field == "all" or x[field] == value]
                    if not group:
                        continue
                    ready = [x for x in group if x["status"] == "green"]
                    available = [x for x in group if int(x["n"])]
                    recommended = [x for x in group if x["recommended"] == "True"]
                    accessible = [x for x in group if x["any_correct"] == "True"]

                    def count(items, metric):
                        return interval(items, lambda x: x[metric] == "True")

                    entry = dict(
                        scenario=s,
                        k=k,
                        group=value,
                        N=len(group),
                        coverage=interval(group, lambda x: int(x["n"]) > 0),
                        ready=interval(group, lambda x: x["status"] == "green"),
                        ready_target_error=interval(
                            ready, lambda x: x["strict"] != "True"
                        ),
                        ready_full_error=interval(
                            ready, lambda x: x["complete"] != "True"
                        ),
                        candidate_recall=count(group, "any_correct"),
                        usable_recall=count(group, "any_usable"),
                        usable_selection=count(
                            [x for x in accessible if x["any_usable"] == "True"],
                            "complete",
                        ),
                        top1=count(group, "complete"),
                        recommended=count(recommended, "complete"),
                        conditional=count(accessible, "complete"),
                        usable_exact=interval(
                            group,
                            lambda x: (
                                x["complete"] == "True"
                                and x["status"] in ("green", "yellow")
                            ),
                        ),
                    )
                    for metric in (
                        "strict",
                        "gene",
                        "segments",
                        "splice",
                        "strand",
                        "partial",
                        "frame",
                        "tolerant",
                    ):
                        entry[metric] = count(
                            [x for x in available if x[metric]], metric
                        )
                    summary.append(entry)
    save("summary.csv", summary)
    pairs = []
    for scenario in ("self", "species"):
        by_key = {
            (x["id"], x["k"]): x
            for x in rows
            if x["scenario"] == scenario and x["heldout"] == "True"
        }
        for r in samples:
            if (r.accession, "1") not in by_key:
                continue

            def accepted(row):
                return (
                    row["status"] in ("green", "yellow") and row["complete"] == "True"
                )

            one = by_key[r.accession, "1"]
            five = by_key[r.accession, "5"]
            pairs.append(
                dict(
                    id=r.accession,
                    scenario=scenario,
                    marker=r.marker,
                    species=r.species,
                    single=one["ref"],
                    multi=five["ref"],
                    delta=int(accepted(five)) - int(accepted(one)),
                )
            )
    save("paired.csv", pairs)
    save(
        "review.csv",
        [
            x
            for x in rows
            if x["k"] == "5" and x["status"] == "green" and x["complete"] != "True"
        ],
    )
    for row in summary:
        if row["group"] == "all":
            print(row)


if "paired" in sys.argv:
    replay()
if "summary" in sys.argv:
    summarize()
if "freeze" in sys.argv:
    lock = out / "freeze.json"
    if lock.exists():
        raise RuntimeError("Freeze already exists")
    lock.write_text(
        json.dumps(
            dict(
                revision=rev,
                version="0.5.1",
                created=datetime.now(timezone.utc).isoformat(),
                python=platform.python_version(),
                biopython=Bio.__version__,
                identity=97,
                protein_warning=95,
                candidates=[1, 5],
                bootstrap=2000,
                seed=503,
                hashes=frozen_files(),
            ),
            indent=2,
        )
    )
if "replay" in sys.argv:
    lock = json.loads((out / "freeze.json").read_text())
    if (
        lock["python"] != platform.python_version()
        or lock["biopython"] != Bio.__version__
    ):
        raise RuntimeError("Runtime differs from freeze")
    if lock["hashes"] != frozen_files():
        raise RuntimeError("Frozen inputs changed")
    regular()
    replay()
    summarize()
    if lock["hashes"] != frozen_files():
        raise RuntimeError("Inputs changed during run")
