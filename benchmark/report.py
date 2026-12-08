"""Generate paper-ready summary tables, markdown report, and accuracy plot."""
import argparse
import csv
from pathlib import Path
from typing import Callable

from benchmark.common import DATA_DIR, read_manifest
from benchmark.stats import IDENTITY_BINS, identity_bin, wilson


def _as_bool(v) -> bool:
    if isinstance(v, bool):
        return v
    return str(v).strip().lower() == "true"


def _as_float(v) -> float | None:
    if v in (None, ""):
        return None
    return float(v)


def _as_int(v) -> int:
    if v in (None, ""):
        return 0
    return int(float(v))


def rate(k: int, n: int) -> dict:
    lo, hi = wilson(k, n)
    return {"k": k, "n": n, "rate": (k / n) if n > 0 else 0.0, "lo": lo, "hi": hi}


def accuracy_table(
    rows: list[dict],
    group: Callable[[dict], str],
    metric: str = "strict",
    status_filter: str = "all",
) -> list[dict]:
    if status_filter not in ("all", "non_red", "green"):
        raise ValueError(f"Unsupported status_filter: {status_filter}")

    grouped: dict[tuple[str, bool, str], list[dict]] = {}
    for r in rows:
        key = (str(r.get("scenario", "")), _as_bool(r.get("diagnostic")), str(group(r)))
        grouped.setdefault(key, []).append(r)

    out: list[dict] = []
    for (scenario, diagnostic, grp_name), grp in grouped.items():
        n_total = len(grp)
        avail = [r for r in grp if r.get("outcome") != "no_reference" and not _as_bool(r.get("no_reference"))]
        n_avail = len(avail)
        if status_filter == "all":
            sub = avail
        elif status_filter == "non_red":
            sub = [r for r in avail if r.get("status") in ("green", "yellow")]
        else:
            sub = [r for r in avail if r.get("status") == "green"]

        n_sub = len(sub)
        k = sum(1 for r in sub if _as_bool(r.get(metric)))
        main_r = rate(k, n_sub)
        cons_r = rate(k, n_total)
        acc_r = rate(n_sub, n_avail)
        out.append(
            {
                "scenario": scenario,
                "diagnostic": diagnostic,
                "group": grp_name,
                "metric": metric,
                "status_filter": status_filter,
                **main_r,
                "n_total": n_total,
                "rate_conservative": cons_r["rate"],
                "lo_conservative": cons_r["lo"],
                "hi_conservative": cons_r["hi"],
                "accepted_k": acc_r["k"],
                "accepted_n": acc_r["n"],
                "accepted_rate": acc_r["rate"],
                "accepted_lo": acc_r["lo"],
                "accepted_hi": acc_r["hi"],
            }
        )
    return out


def boundary_table(rows: list[dict]) -> list[dict]:
    grouped: dict[tuple[str, bool], list[dict]] = {}
    for r in rows:
        if r.get("outcome") == "no_reference" or _as_bool(r.get("no_reference")):
            continue
        key = (str(r.get("scenario", "")), _as_bool(r.get("diagnostic")))
        grouped.setdefault(key, []).append(r)

    out: list[dict] = []
    for (scenario, diagnostic), grp in grouped.items():
        n_runs = len(grp)
        b0 = sum(_as_int(r.get("bin_0")) for r in grp if r.get("outcome") == "ok")
        b1_3 = sum(_as_int(r.get("bin_1_3")) for r in grp if r.get("outcome") == "ok")
        b4_10 = sum(_as_int(r.get("bin_4_10")) for r in grp if r.get("outcome") == "ok")
        bgt10 = sum(_as_int(r.get("bin_gt10")) for r in grp if r.get("outcome") == "ok")
        b_tot = b0 + b1_3 + b4_10 + bgt10

        for cat, cnt in (("0", b0), ("1-3", b1_3), ("4-10", b4_10), (">10", bgt10)):
            out.append({"scenario": scenario, "diagnostic": diagnostic, "category": cat, **rate(cnt, b_tot)})

        n_struct = sum(1 for r in grp if r.get("outcome") == "structural")
        n_noout = sum(1 for r in grp if r.get("outcome") == "no_output")
        out.append({"scenario": scenario, "diagnostic": diagnostic, "category": "structural", **rate(n_struct, n_runs)})
        out.append({"scenario": scenario, "diagnostic": diagnostic, "category": "no_output", **rate(n_noout, n_runs)})
    return out


def calibration_table(
    rows: list[dict],
    group: Callable[[dict], str] | None = None,
) -> list[dict]:
    grouped: dict[tuple[str, bool, str], list[dict]] = {}
    for r in rows:
        if r.get("outcome") == "no_reference" or _as_bool(r.get("no_reference")):
            continue
        grp_val = str(group(r)) if group is not None else "all"
        key = (str(r.get("scenario", "")), _as_bool(r.get("diagnostic")), grp_val)
        grouped.setdefault(key, []).append(r)

    out: list[dict] = []
    for (scenario, diagnostic, grp_val), grp in grouped.items():
        for status_val in ("green", "yellow", "red"):
            sub = [r for r in grp if r.get("status") == status_val]
            ks = sum(1 for r in sub if _as_bool(r.get("strict")))
            kt = sum(1 for r in sub if _as_bool(r.get("tolerant")))
            rs = rate(ks, len(sub))
            rt = rate(kt, len(sub))
            out.append(
                {
                    "scenario": scenario,
                    "diagnostic": diagnostic,
                    "group": grp_val,
                    "category": status_val,
                    **rs,
                    "k_tolerant": rt["k"],
                    "rate_tolerant": rt["rate"],
                    "lo_tolerant": rt["lo"],
                    "hi_tolerant": rt["hi"],
                }
            )

        greens = [r for r in grp if r.get("status") == "green"]
        fg_s = rate(sum(1 for r in greens if not _as_bool(r.get("strict"))), len(greens))
        fg_t = rate(sum(1 for r in greens if not _as_bool(r.get("tolerant"))), len(greens))
        strict_ok = [r for r in grp if _as_bool(r.get("strict"))]
        ng_corr = rate(sum(1 for r in strict_ok if r.get("status") != "green"), len(strict_ok))

        for cat, rd in (
            ("false_green_strict", fg_s),
            ("false_green_tolerant", fg_t),
            ("nongreen_among_correct", ng_corr),
        ):
            out.append(
                {
                    "scenario": scenario,
                    "diagnostic": diagnostic,
                    "group": grp_val,
                    "category": cat,
                    **rd,
                    "k_tolerant": "",
                    "rate_tolerant": "",
                    "lo_tolerant": "",
                    "hi_tolerant": "",
                }
            )
    return out


def coverage_table(rows: list[dict]) -> list[dict]:
    grouped: dict[tuple[str, bool], list[dict]] = {}
    for r in rows:
        key = (str(r.get("scenario", "")), _as_bool(r.get("diagnostic")))
        grouped.setdefault(key, []).append(r)

    out: list[dict] = []
    for (scenario, diagnostic), grp in grouped.items():
        k = sum(
            1
            for r in grp
            if r.get("outcome") != "no_reference" and not _as_bool(r.get("no_reference"))
        )
        out.append({"scenario": scenario, "diagnostic": diagnostic, **rate(k, len(grp))})
    return out


def defect_table(defect_rows: list[dict]) -> list[dict]:
    grouped: dict[str, list[dict]] = {}
    for r in defect_rows:
        grouped.setdefault(str(r.get("defect", "")), []).append(r)

    order = ["frameshift", "stop", "donor", "junk"]
    keys = [k for k in order if k in grouped] + [k for k in grouped if k not in order]
    out: list[dict] = []
    for d in keys:
        grp = grouped[d]
        applied = [r for r in grp if _as_bool(r.get("applied"))]
        not_applied = len(grp) - len(applied)
        k_det = sum(1 for r in applied if _as_bool(r.get("detected")))
        k_any = sum(1 for r in applied if _as_bool(r.get("detected_any_nongreen")))
        r_det = rate(k_det, len(applied))
        r_any = rate(k_any, len(applied))
        out.append(
            {
                "defect": d,
                "applied": len(applied),
                "not_applied": not_applied,
                **r_det,
                "any_k": r_any["k"],
                "any_rate": r_any["rate"],
                "any_lo": r_any["lo"],
                "any_hi": r_any["hi"],
            }
        )
    return out


def apply_verdicts(rows: list[dict], disagreements: list[dict]) -> tuple[list[dict], dict]:
    verdict_by_key: dict[tuple[str, str], str] = {}
    unlabelled = 0
    for d in disagreements:
        key = (str(d.get("accession", "")), str(d.get("scenario", "")))
        v = str(d.get("verdict") or "").strip()
        verdict_by_key[key] = v
        if not v:
            unlabelled += 1

    updated: list[dict] = []
    for r in rows:
        key = (str(r.get("accession", "")), str(r.get("scenario", "")))
        v = verdict_by_key.get(key, "")
        if v == "truth_error":
            continue
        item = dict(r)
        if v == "equivalent":
            item["strict"] = True
            item["tolerant"] = True
        updated.append(item)

    return updated, {"unlabelled": unlabelled}


def _composition_table(manifest_rows, set_name: str) -> list[dict]:
    grouped: dict[tuple[str, str], list] = {}
    for r in manifest_rows:
        if r.set == set_name:
            grouped.setdefault((r.marker, r.set), []).append(r)
    out: list[dict] = []
    for (marker, sname), grp in grouped.items():
        out.append(
            {
                "marker": marker,
                "set": sname,
                "n": len(grp),
                "n_species": len({r.species for r in grp}),
                "n_genera": len({r.genus for r in grp}),
                "n_phyla": len({r.phylum for r in grp}),
                "n_orders": len({r.order for r in grp}),
            }
        )
    return out


def _write_csv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    cols = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def _md_table(rows: list[dict]) -> str:
    if not rows:
        return "_(empty)_\n"
    cols = list(rows[0].keys())
    lines = ["| " + " | ".join(cols) + " |", "| " + " | ".join("---" for _ in cols) + " |"]
    for r in rows:
        vals = []
        for c in cols:
            v = r.get(c, "")
            if isinstance(v, float):
                vals.append(f"{v:.4f}")
            else:
                vals.append(str(v))
        lines.append("| " + " | ".join(vals) + " |")
    return "\n".join(lines) + "\n"


def _plot_accuracy_vs_identity(rows: list[dict], out_png: Path) -> None:
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return

    acc_rows = accuracy_table(
        [r for r in rows if not _as_bool(r.get("diagnostic"))],
        group=lambda r: identity_bin(_as_float(r.get("nt_identity"))),
        metric="strict",
    )
    if not acc_rows:
        return

    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    x_idx = list(range(len(IDENTITY_BINS)))
    for scenario in ("self", "species"):
        by_bin = {r["group"]: r for r in acc_rows if r["scenario"] == scenario}
        ys = [by_bin[b]["rate"] if b in by_bin and by_bin[b]["n"] > 0 else float("nan") for b in IDENTITY_BINS]
        yerr_lo = [
            max(0.0, by_bin[b]["rate"] - by_bin[b]["lo"]) if b in by_bin and by_bin[b]["n"] > 0 else 0.0
            for b in IDENTITY_BINS
        ]
        yerr_hi = [
            max(0.0, by_bin[b]["hi"] - by_bin[b]["rate"]) if b in by_bin and by_bin[b]["n"] > 0 else 0.0
            for b in IDENTITY_BINS
        ]
        ax.errorbar(x_idx, ys, yerr=[yerr_lo, yerr_hi], marker="o", capsize=4, label=scenario)

    ax.set_xticks(x_idx)
    ax.set_xticklabels(IDENTITY_BINS)
    ax.set_ylim(-0.05, 1.05)
    ax.set_xlabel("Alignment nucleotide identity (%)")
    ax.set_ylabel("Strict accuracy (with 95% Wilson CI)")
    ax.set_title("MycoFACT Accuracy vs. Reference Similarity")
    ax.legend()
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def build_report(
    set_name: str,
    data_dir: Path = DATA_DIR,
    out_dir: Path | None = None,
) -> None:
    target_out = out_dir or (Path(__file__).resolve().parent / "results" / set_name)
    tables_dir = target_out / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows = read_manifest(data_dir / "manifest.csv")
    comp_path = target_out / "comparison.csv"
    with comp_path.open("r", encoding="utf-8", newline="") as fh:
        comp_rows = list(csv.DictReader(fh))

    disagreements_path = target_out / "disagreements.csv"
    disagreements: list[dict] = []
    if disagreements_path.exists():
        with disagreements_path.open("r", encoding="utf-8", newline="") as fh:
            disagreements = list(csv.DictReader(fh))

    defects_path = target_out / "defects.csv"
    defect_rows: list[dict] = []
    if defects_path.exists():
        with defects_path.open("r", encoding="utf-8", newline="") as fh:
            defect_rows = list(csv.DictReader(fh))

    composition = _composition_table(manifest_rows, set_name)
    coverage = coverage_table(comp_rows)
    boundary = boundary_table(comp_rows)
    defects = defect_table(defect_rows)

    def _compute_suite(rows: list[dict]) -> dict[str, list[dict]]:
        by_marker = accuracy_table(rows, group=lambda r: str(r.get("marker", "")), metric="strict") + accuracy_table(
            rows, group=lambda r: str(r.get("marker", "")), metric="tolerant"
        )
        by_id = accuracy_table(
            rows, group=lambda r: identity_bin(_as_float(r.get("nt_identity"))), metric="strict"
        ) + accuracy_table(
            rows, group=lambda r: identity_bin(_as_float(r.get("nt_identity"))), metric="tolerant"
        )
        gated = (
            accuracy_table(rows, group=lambda r: "all", metric="strict", status_filter="non_red")
            + accuracy_table(rows, group=lambda r: "all", metric="tolerant", status_filter="non_red")
            + accuracy_table(rows, group=lambda r: "all", metric="strict", status_filter="green")
            + accuracy_table(rows, group=lambda r: "all", metric="tolerant", status_filter="green")
        )
        cal = calibration_table(rows) + calibration_table(
            rows, group=lambda r: identity_bin(_as_float(r.get("nt_identity")))
        )
        return {
            "accuracy_by_marker": by_marker,
            "accuracy_by_identity": by_id,
            "accuracy_gated": gated,
            "calibration": cal,
        }

    pre = _compute_suite(comp_rows)
    post_rows, v_info = apply_verdicts(comp_rows, disagreements)
    post = _compute_suite(post_rows)

    _write_csv(tables_dir / "composition.csv", composition)
    _write_csv(tables_dir / "coverage.csv", coverage)
    _write_csv(tables_dir / "boundary.csv", boundary)
    _write_csv(tables_dir / "defects.csv", defects)
    for stem in ("accuracy_by_marker", "accuracy_by_identity", "accuracy_gated", "calibration"):
        _write_csv(tables_dir / f"{stem}_pre_verdict.csv", pre[stem])
        _write_csv(tables_dir / f"{stem}_post_verdict.csv", post[stem])
        _write_csv(tables_dir / f"{stem}.csv", post[stem])

    _plot_accuracy_vs_identity(post_rows, target_out / "figures" / "accuracy_vs_identity.png")

    unlabelled = v_info["unlabelled"]
    post_note = f" (incomplete: {unlabelled} unlabelled)" if unlabelled > 0 else ""

    sections = [
        f"# MycoFACT Benchmark Report ({set_name})",
        "",
        "## Composition",
        _md_table(composition),
        "## Reference Coverage",
        _md_table(coverage),
        "## Accuracy by Marker (Pre-verdict)",
        _md_table(pre["accuracy_by_marker"]),
        f"## Accuracy by Marker (Post-verdict){post_note}",
        _md_table(post["accuracy_by_marker"]),
        "## Accuracy by Identity Bin (Pre-verdict)",
        _md_table(pre["accuracy_by_identity"]),
        f"## Accuracy by Identity Bin (Post-verdict){post_note}",
        _md_table(post["accuracy_by_identity"]),
        "## Gated Accuracy (Pre-verdict)",
        _md_table(pre["accuracy_gated"]),
        f"## Gated Accuracy (Post-verdict){post_note}",
        _md_table(post["accuracy_gated"]),
        "## Boundary Error Distribution",
        _md_table(boundary),
        "## Status Calibration (Pre-verdict)",
        _md_table(pre["calibration"]),
        f"## Status Calibration (Post-verdict){post_note}",
        _md_table(post["calibration"]),
        "## Synthetic Defect Detection",
        _md_table(defects),
    ]
    (target_out / "report.md").write_text("\n".join(sections), encoding="utf-8")


def main(
    argv: list[str] | None = None,
    *,
    data_dir: Path = DATA_DIR,
    results_dir: Path | None = None,
) -> int:
    parser = argparse.ArgumentParser(description="Generate MycoFACT benchmark report")
    parser.add_argument("--set", dest="set_name", required=True, choices=("dev", "test"))
    args = parser.parse_args(argv)
    build_report(args.set_name, data_dir=data_dir, out_dir=results_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
