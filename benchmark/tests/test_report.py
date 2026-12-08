import csv
import sys

from benchmark.common import ManifestRow, write_manifest
from benchmark.compare import COMPARISON_COLUMNS
from benchmark.report import (
    accuracy_table,
    apply_verdicts,
    boundary_table,
    build_report,
    calibration_table,
    coverage_table,
    defect_table,
    rate,
)
from benchmark.stats import IDENTITY_BINS, identity_bin, wilson


def _row(**overrides):
    base = {
        "accession": "ACC00001.1",
        "marker": "tef1",
        "set": "dev",
        "scenario": "species",
        "diagnostic": False,
        "status": "green",
        "reference": "REF00001.1",
        "nt_identity": 0.995,
        "pident": 99.5,
        "no_reference": False,
        "outcome": "ok",
        "strict": True,
        "tolerant": True,
        "coords_exact_match": True,
        "strand_agree": True,
        "partial_agree": True,
        "codon_start_agree": True,
        "n_extra": 0,
        "bin_0": 2,
        "bin_1_3": 0,
        "bin_4_10": 0,
        "bin_gt10": 0,
    }
    base.update(overrides)
    return base


def test_rate_uses_wilson():
    r = rate(5, 10)
    lo, hi = wilson(5, 10)
    assert r == {"k": 5, "n": 10, "rate": 0.5, "lo": lo, "hi": hi}
    assert rate(0, 0) == {"k": 0, "n": 0, "rate": 0.0, "lo": 0.0, "hi": 1.0}


def test_accuracy_excludes_no_reference_from_denominator_but_reports_conservative():
    rows = [
        _row(accession="A1", strict=True, outcome="ok"),
        _row(accession="A2", strict=False, outcome="ok"),
        _row(accession="A3", strict=False, outcome="no_reference", no_reference=True, status=""),
    ]
    tbl = accuracy_table(rows, group=lambda r: r["marker"])
    assert len(tbl) == 1
    r = tbl[0]
    assert r["k"] == 1 and r["n"] == 2 and r["rate"] == 0.5
    assert r["n_total"] == 3 and abs(r["rate_conservative"] - (1 / 3)) < 1e-9


def test_accuracy_by_identity_bin_groups_with_spec_bins():
    rows = [
        _row(accession="A1", nt_identity=0.995, strict=True),
        _row(accession="A2", nt_identity=0.980, strict=False),
        _row(accession="A3", nt_identity=0.960, strict=False),
        _row(accession="A4", nt_identity=0.930, strict=False),
    ]
    tbl = accuracy_table(rows, group=lambda r: identity_bin(r["nt_identity"]))
    groups = {r["group"]: r for r in tbl}
    assert set(groups) == set(IDENTITY_BINS)
    assert groups["≥99"]["rate"] == 1.0
    assert groups["97–99"]["rate"] == 0.0


def test_default_and_diagnostic_runs_are_reported_separately_including_gated_and_calibration():
    rows = [
        _row(accession="A1", diagnostic=False, nt_identity=0.96, status="red", strict=True),
        _row(accession="A2", diagnostic=False, nt_identity=0.96, status="red", strict=False),
        _row(accession="A1", diagnostic=True, nt_identity=0.96, status="green", strict=True),
        _row(accession="A2", diagnostic=True, nt_identity=0.96, status="green", strict=False),
    ]
    gated = accuracy_table(rows, group=lambda r: "all", status_filter="non_red")
    by_diag = {r["diagnostic"]: r for r in gated}
    assert by_diag[False]["accepted_rate"] == 0.0 and by_diag[False]["n"] == 0
    assert by_diag[True]["accepted_rate"] == 1.0 and by_diag[True]["n"] == 2 and by_diag[True]["rate"] == 0.5

    cal = calibration_table(rows)
    fg = {(r["diagnostic"], r["category"]): r for r in cal}
    assert fg[(False, "false_green_strict")]["n"] == 0
    assert fg[(True, "false_green_strict")]["k"] == 1 and fg[(True, "false_green_strict")]["n"] == 2


def test_false_green_counts_green_rows_that_are_not_strict():
    rows = [
        _row(accession="A1", status="green", strict=True, tolerant=True),
        _row(accession="A2", status="green", strict=False, tolerant=True),
        _row(accession="A3", status="green", strict=False, tolerant=False),
        _row(accession="A4", status="yellow", strict=False, tolerant=False),
    ]
    cal = {r["category"]: r for r in calibration_table(rows)}
    assert cal["false_green_strict"]["k"] == 2 and cal["false_green_strict"]["n"] == 3
    assert cal["false_green_tolerant"]["k"] == 1 and cal["false_green_tolerant"]["n"] == 3


def test_nongreen_among_correct():
    rows = [
        _row(accession="A1", status="green", strict=True),
        _row(accession="A2", status="yellow", strict=True),
        _row(accession="A3", status="red", strict=True),
        _row(accession="A4", status="yellow", strict=False),
    ]
    cal = {r["category"]: r for r in calibration_table(rows)}
    assert cal["nongreen_among_correct"]["k"] == 2 and cal["nongreen_among_correct"]["n"] == 3


def test_boundary_and_coverage_tables():
    rows = [
        _row(accession="A1", outcome="ok", bin_0=3, bin_1_3=1, bin_4_10=0, bin_gt10=0),
        _row(accession="A2", outcome="structural", bin_0=0, bin_1_3=0, bin_4_10=0, bin_gt10=0),
        _row(accession="A3", outcome="no_output", bin_0=0, bin_1_3=0, bin_4_10=0, bin_gt10=0),
        _row(accession="A4", outcome="no_reference", no_reference=True),
    ]
    cov = coverage_table(rows)
    assert cov[0]["k"] == 3 and cov[0]["n"] == 4
    bt = {r["category"]: r for r in boundary_table(rows)}
    assert bt["0"]["k"] == 3 and bt["0"]["n"] == 4
    assert bt["1-3"]["k"] == 1 and bt["1-3"]["n"] == 4
    assert bt["structural"]["k"] == 1 and bt["structural"]["n"] == 3
    assert bt["no_output"]["k"] == 1 and bt["no_output"]["n"] == 3


def test_apply_verdicts_updates_accuracy_and_calibration_and_keeps_unlabelled_wrong():
    rows = [
        _row(accession="A1", diagnostic=False, status="green", strict=False, tolerant=False),
        _row(accession="A1", diagnostic=True, status="green", strict=False, tolerant=False),
        _row(accession="A2", diagnostic=False, status="green", strict=False, tolerant=False),
        _row(accession="A2", diagnostic=True, status="green", strict=False, tolerant=False),
        _row(accession="A3", diagnostic=False, status="green", strict=False, tolerant=False),
        _row(accession="A3", diagnostic=True, status="green", strict=False, tolerant=False),
    ]
    disagreements = [
        {"accession": "A1", "scenario": "species", "verdict": "equivalent"},
        {"accession": "A2", "scenario": "species", "verdict": "truth_error"},
        {"accession": "A3", "scenario": "species", "verdict": ""},
    ]
    post, info = apply_verdicts(rows, disagreements)
    assert info == {"unlabelled": 1}
    assert len(post) == 4  # A2 dropped for both diagnostic=False and diagnostic=True
    for r in post:
        if r["accession"] == "A1":
            assert r["strict"] is True and r["tolerant"] is True
        elif r["accession"] == "A3":
            assert r["strict"] is False and r["tolerant"] is False


def test_defect_table_reports_detection_rate_per_defect_and_unapplied_count():
    drows = [
        {"accession": "A1", "marker": "tef1", "defect": "stop", "applied": "True", "detected": "True", "detected_any_nongreen": "True"},
        {"accession": "A2", "marker": "tef1", "defect": "stop", "applied": "True", "detected": "False", "detected_any_nongreen": "True"},
        {"accession": "L1", "marker": "LSU", "defect": "stop", "applied": "False", "detected": "False", "detected_any_nongreen": "False"},
    ]
    tbl = {r["defect"]: r for r in defect_table(drows)}
    assert tbl["stop"]["applied"] == 2 and tbl["stop"]["not_applied"] == 1
    assert tbl["stop"]["k"] == 1 and tbl["stop"]["n"] == 2 and tbl["stop"]["any_k"] == 2


def _setup_report_dir(tmp_path):
    data_dir = tmp_path / "data"
    out_dir = tmp_path / "results" / "dev"
    data_dir.mkdir()
    out_dir.mkdir(parents=True)

    write_manifest(
        data_dir / "manifest.csv",
        [
            ManifestRow("A1", "tef1", "dev", "Fusarium oxysporum", "Fusarium", "Ascomycota", "Hypocreales", 600, "t", 1, "2026"),
            ManifestRow("A2", "tef1", "dev", "Fusarium solani", "Fusarium", "Ascomycota", "Hypocreales", 600, "t", 1, "2026"),
        ],
    )
    comp = [
        _row(accession="A1", diagnostic=False, nt_identity=0.99, status="green", strict=True, tolerant=True),
        _row(accession="A2", diagnostic=False, nt_identity=0.96, status="green", strict=False, tolerant=False),
        _row(accession="A1", diagnostic=True, nt_identity=0.99, status="green", strict=True, tolerant=True),
        _row(accession="A2", diagnostic=True, nt_identity=0.96, status="green", strict=False, tolerant=False),
    ]
    with (out_dir / "comparison.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COMPARISON_COLUMNS)
        w.writeheader()
        w.writerows(comp)

    with (out_dir / "disagreements.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["accession", "marker", "scenario", "reference", "tool_coords", "truth_coords", "mismatch_type", "max_boundary_error", "protein_identical", "view_file", "verdict", "notes"],
        )
        w.writeheader()
        w.writerow(
            {
                "accession": "A2",
                "marker": "tef1",
                "scenario": "species",
                "reference": "REF00001.1",
                "tool_coords": "+(cs=1):1..500",
                "truth_coords": "+(cs=1):1..600",
                "mismatch_type": "boundary",
                "max_boundary_error": "100",
                "protein_identical": "False",
                "view_file": "views/A2__species.txt",
                "verdict": "",
                "notes": "",
            }
        )

    with (out_dir / "defects.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["accession", "marker", "defect", "applied", "status", "codes", "detected", "detected_any_nongreen", "info"],
        )
        w.writeheader()
        w.writerow(
            {
                "accession": "A1",
                "marker": "tef1",
                "defect": "stop",
                "applied": "True",
                "status": "red",
                "codes": "internal_stop",
                "detected": "True",
                "detected_any_nongreen": "True",
                "info": "{}",
            }
        )
    return data_dir, out_dir


def test_build_report_writes_pre_and_post_verdict_accuracy_and_calibration_and_notes_incomplete(tmp_path):
    data_dir, out_dir = _setup_report_dir(tmp_path)
    build_report("dev", data_dir=data_dir, out_dir=out_dir)

    tables = out_dir / "tables"
    for name in (
        "composition.csv",
        "accuracy_by_marker_pre_verdict.csv",
        "accuracy_by_marker_post_verdict.csv",
        "accuracy_by_identity_pre_verdict.csv",
        "accuracy_by_identity_post_verdict.csv",
        "accuracy_gated_pre_verdict.csv",
        "accuracy_gated_post_verdict.csv",
        "calibration_pre_verdict.csv",
        "calibration_post_verdict.csv",
        "boundary.csv",
        "coverage.csv",
        "defects.csv",
    ):
        assert (tables / name).exists(), f"missing {name}"

    md = (out_dir / "report.md").read_text(encoding="utf-8")
    assert "incomplete: 1 unlabelled" in md


def test_build_report_works_without_matplotlib(tmp_path, monkeypatch):
    data_dir, out_dir = _setup_report_dir(tmp_path)
    monkeypatch.setitem(sys.modules, "matplotlib", None)
    build_report("dev", data_dir=data_dir, out_dir=out_dir)
    assert not (out_dir / "figures" / "accuracy_vs_identity.png").exists()
    assert (out_dir / "report.md").exists()
