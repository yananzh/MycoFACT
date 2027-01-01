"""Offline paired replay. Run from repository root with python -m benchmark.release052."""

import csv
from collections import Counter
from pathlib import Path
import json

from benchmark import release051 as bench
from fungal_annot import __version__

baseline = bench.out
output = baseline.with_name("v052")
output.mkdir(exist_ok=True)


def read(directory, name):
    with (directory / name).open(encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def key(row):
    return row["scenario"], row["k"], row["id"]


def usable(r):
    return r["status"] in ("green", "yellow")


def exact(r):
    return usable(r) and r["complete"] == "True"


def compare_results():
    old = {key(r): r for r in read(baseline, "regular.csv")}
    rows = bench.read("regular.csv")
    assert len(rows) == len(old) == 320 and set(old) == {key(r) for r in rows}
    cohort = {
        key(r)
        for r in read(baseline, "changes.csv")
        if key(r)[:2] == ("self", "5")
        and r["old_status"] == "green"
        and r["new_status"] == "yellow"
    }
    assert len(cohort) == 21
    changes = []
    for r in rows:
        prev = old[key(r)]
        assert all(
            prev[k] == r[k]
            for k in ("species", "marker", "expected", "expected_gene", "n")
        )
        changes.append(
            dict(
                scenario=r["scenario"],
                k=r["k"],
                id=r["id"],
                marker=r["marker"],
                old_ref=prev["ref"],
                new_ref=r["ref"],
                old_status=prev["status"],
                new_status=r["status"],
                old_match=exact(prev),
                new_match=exact(r),
                old_issues=prev["issues"],
                new_issues=r["issues"],
                support=r["support"],
                sources=r["sources"],
                gene_testable=r["expected_gene"] != "[]",
                false_clearance=prev["status"] != "green"
                and r["status"] == "green"
                and not exact(r),
            )
        )
    subset = [r for r in changes if key(r) in cohort]
    bench.save("changes.csv", changes)
    bench.save("warnings21.csv", subset)
    stats = []
    for scenario in ("self", "species"):
        for k in ("1", "5"):
            for version, source in (("0.5.1", old.values()), ("0.5.2", rows)):
                group = [r for r in source if key(r)[:2] == (scenario, k)]
                ready = [r for r in group if r["status"] == "green"]
                known = [r for r in group if r["expected_gene"] != "[]"]
                cds = [r for r in group if r["marker"].lower() != "lsu"]
                stats.append(
                    dict(
                        scenario=scenario,
                        k=k,
                        version=version,
                        total=len(group),
                        ready=len(ready),
                        ready_mismatch=sum(not exact(r) for r in ready),
                        warnings=sum(r["status"] == "yellow" for r in group),
                        usable_match=sum(map(exact, group)),
                        cds_strict=sum(
                            usable(r) and r["strict"] == "True" for r in cds
                        ),
                        cds_total=len(cds),
                        gene_evaluable=len(known),
                        gene_match=sum(
                            usable(r) and r["gene"] == "True" for r in known
                        ),
                        joint_match=sum(exact(r) for r in known),
                        ready_unverified=sum(r["expected_gene"] == "[]" for r in ready),
                    )
                )
    bench.save("comparison.csv", stats)
    print(stats[3], stats[7])
    print(Counter((r["new_status"], r["new_match"]) for r in subset))
    print("False clearances", sum(r["false_clearance"] for r in changes))
    print(
        "Rescue",
        [
            (r["id"], r["complete"])
            for r in bench.read("rescue.csv")
            if r["reviewable"] == "True"
        ],
    )


def main():
    lock = json.loads((baseline / "freeze.json").read_text())
    hashes = bench.frozen_files()
    for file, digest in lock["hashes"].items():
        if not file.startswith("fungal_annot/") and hashes.get(file) != digest:
            raise ValueError(file)
    assert (
        lock["hashes"]["fungal_annot/resources/presets.json"]
        == hashes["fungal_annot/resources/presets.json"]
    )
    assert (
        lock["python"] == bench.platform.python_version()
        and lock["biopython"] == bench.Bio.__version__
    )
    bench.out = output
    bench.regular()
    bench.replay()
    bench.summarize()
    compare_results()
    assert hashes == bench.frozen_files()
    hashes["benchmark/release052.py"] = bench.hashlib.sha256(
        Path(__file__).read_bytes()
    ).hexdigest()
    for name in ("regular.csv", "changes.csv", "rescue.csv", "freeze.json"):
        f = baseline / name
        hashes[f.as_posix()] = bench.hashlib.sha256(f.read_bytes()).hexdigest()
    lock.update(
        version=__version__,
        revision=bench.rev,
        hashes=hashes,
        created=bench.datetime.now(bench.timezone.utc).isoformat(),
    )
    (output / "freeze.json").write_text(json.dumps(lock, indent=2))


if __name__ == "__main__":
    main()
