"""Compare MycoFACT outputs against NCBI GenBank ground-truth annotations."""
import argparse
import csv
import json
from dataclasses import dataclass
from pathlib import Path

from Bio.Seq import Seq

from benchmark.common import DATA_DIR, ManifestRow, read_manifest
from benchmark.fetch_data import load_query_record
from benchmark.markers import MARKERS
from benchmark.truth import truth_feature
from fungal_annot.core.feature_transfer import _spliced_cds
from fungal_annot.core.models import Feature
from fungal_annot.services.project_store import _feature_from_dict

TOLERANCE = 3
BIN_KEYS: tuple[str, ...] = ("0", "1-3", "4-10", ">10")

COMPARISON_COLUMNS: list[str] = [
    "accession",
    "marker",
    "set",
    "scenario",
    "diagnostic",
    "status",
    "reference",
    "nt_identity",
    "pident",
    "no_reference",
    "outcome",
    "strict",
    "tolerant",
    "coords_exact_match",
    "strand_agree",
    "partial_agree",
    "codon_start_agree",
    "n_extra",
    "bin_0",
    "bin_1_3",
    "bin_4_10",
    "bin_gt10",
]

DISAGREEMENT_COLUMNS: list[str] = [
    "accession",
    "marker",
    "scenario",
    "reference",
    "tool_coords",
    "truth_coords",
    "mismatch_type",
    "max_boundary_error",
    "protein_identical",
    "view_file",
    "verdict",
    "notes",
]


@dataclass(frozen=True)
class FeatureComparison:
    outcome: str
    strand_agree: bool
    strict: bool
    tolerant: bool
    coords_exact_match: bool
    partial_agree: bool
    codon_start_agree: bool | None
    bins: dict[str, int]
    n_extra: int


def format_coords(feature: Feature | None) -> str:
    if feature is None:
        return ""
    sign = "+" if feature.strand >= 0 else "-"
    if feature.ftype == "CDS":
        cs = (feature.qualifiers.get("codon_start") or ["1"])[0]
        prefix = f"{sign}(cs={cs}):"
    else:
        prefix = f"{sign}:"
    parts = sorted(feature.parts, key=lambda p: (p.start, p.end))
    segs = [
        f"{'<' if p.partial_low else ''}{p.start}..{'>' if p.partial_high else ''}{p.end}"
        for p in parts
    ]
    return prefix + ",".join(segs)


def _overlap_bp(a: Feature, b: Feature) -> int:
    total = 0
    for pa in a.parts:
        for pb in b.parts:
            ov = min(pa.end, pb.end) - max(pa.start, pb.start) + 1
            if ov > 0:
                total += ov
    return total


def _pick_best_feature(tool_features: list[Feature], truth: Feature) -> tuple[Feature | None, int]:
    same_type = [f for f in tool_features if f.ftype == truth.ftype]
    best = None
    best_ov = 0
    for f in same_type:
        ov = _overlap_bp(f, truth)
        if ov > best_ov:
            best_ov = ov
            best = f
    if best is None:
        return None, len(same_type)
    return best, len(same_type) - 1


def _bin_name(err: int) -> str:
    if err == 0:
        return "0"
    if err <= TOLERANCE:
        return "1-3"
    if err <= 10:
        return "4-10"
    return ">10"


def compare_feature(tool_features: list[Feature], truth: Feature) -> FeatureComparison:
    empty_bins = {k: 0 for k in BIN_KEYS}
    best, n_extra = _pick_best_feature(tool_features, truth)
    is_cds = truth.ftype == "CDS"

    if best is None:
        return FeatureComparison(
            outcome="no_output",
            strand_agree=False,
            strict=False,
            tolerant=False,
            coords_exact_match=False,
            partial_agree=False,
            codon_start_agree=(False if is_cds else None),
            bins=empty_bins,
            n_extra=n_extra,
        )

    strand_agree = best.strand == truth.strand
    codon_start_agree: bool | None = None
    if is_cds:
        b_cs = str((best.qualifiers.get("codon_start") or ["1"])[0])
        t_cs = str((truth.qualifiers.get("codon_start") or ["1"])[0])
        codon_start_agree = b_cs == t_cs

    if len(best.parts) != len(truth.parts):
        return FeatureComparison(
            outcome="structural",
            strand_agree=strand_agree,
            strict=False,
            tolerant=False,
            coords_exact_match=False,
            partial_agree=False,
            codon_start_agree=codon_start_agree,
            bins=empty_bins,
            n_extra=n_extra,
        )

    b_parts = sorted(best.parts, key=lambda p: (p.start, p.end))
    t_parts = sorted(truth.parts, key=lambda p: (p.start, p.end))
    bins = {k: 0 for k in BIN_KEYS}
    max_err = 0
    coords_match = True
    partial_agree = True
    for bp, tp in zip(b_parts, t_parts):
        ds = abs(bp.start - tp.start)
        de = abs(bp.end - tp.end)
        bins[_bin_name(ds)] += 1
        bins[_bin_name(de)] += 1
        max_err = max(max_err, ds, de)
        if bp.start != tp.start or bp.end != tp.end:
            coords_match = False
        if bp.partial_low != tp.partial_low or bp.partial_high != tp.partial_high:
            partial_agree = False

    cs_ok = True if codon_start_agree is None else codon_start_agree
    coords_exact_match = strand_agree and coords_match and cs_ok
    strict = coords_exact_match and partial_agree
    tolerant = strand_agree and (max_err <= TOLERANCE)

    return FeatureComparison(
        outcome="ok",
        strand_agree=strand_agree,
        strict=strict,
        tolerant=tolerant,
        coords_exact_match=coords_exact_match,
        partial_agree=partial_agree,
        codon_start_agree=codon_start_agree,
        bins=bins,
        n_extra=n_extra,
    )


def translate_feature(seq: str, feature: Feature, table: int = 1) -> str:
    spliced = _spliced_cds(feature.parts, feature.strand, seq.upper())
    cs = int((feature.qualifiers.get("codon_start") or ["1"])[0])
    tt_vals = feature.qualifiers.get("transl_table")
    tt = int(tt_vals[0]) if tt_vals else table
    frame = spliced[cs - 1 :]
    trimmed = frame[: len(frame) // 3 * 3]
    if not trimmed:
        return ""
    return str(Seq(trimmed).translate(table=tt))


def compare_run(run: dict, row: ManifestRow, record) -> dict:
    base = {
        "accession": run["accession"],
        "marker": run["marker"],
        "set": run["set"],
        "scenario": run["scenario"],
        "diagnostic": bool(run["diagnostic"]),
        "status": run.get("status") or "",
        "reference": run.get("reference") or "",
        "nt_identity": run.get("nt_identity"),
        "pident": run.get("pident"),
        "no_reference": bool(run.get("no_reference")),
    }
    if base["no_reference"]:
        return {
            **base,
            "outcome": "no_reference",
            "strict": False,
            "tolerant": False,
            "coords_exact_match": False,
            "strand_agree": False,
            "partial_agree": False,
            "codon_start_agree": None,
            "n_extra": 0,
            "bin_0": 0,
            "bin_1_3": 0,
            "bin_4_10": 0,
            "bin_gt10": 0,
        }

    truth = truth_feature(record, MARKERS[row.marker])
    if truth is None:
        raise ValueError(f"{row.accession}: missing unique truth feature for {row.marker}")
    tool_feats = [_feature_from_dict(d) for d in run.get("features", [])]
    comp = compare_feature(tool_feats, truth)
    return {
        **base,
        "outcome": comp.outcome,
        "strict": comp.strict,
        "tolerant": comp.tolerant,
        "coords_exact_match": comp.coords_exact_match,
        "strand_agree": comp.strand_agree,
        "partial_agree": comp.partial_agree,
        "codon_start_agree": comp.codon_start_agree,
        "n_extra": comp.n_extra,
        "bin_0": comp.bins["0"],
        "bin_1_3": comp.bins["1-3"],
        "bin_4_10": comp.bins["4-10"],
        "bin_gt10": comp.bins[">10"],
    }


def write_disagreements(path: Path, items: list[dict]) -> None:
    exact_prev: dict[tuple[str, str, str, str], tuple[str, str]] = {}
    slot_prev: dict[tuple[str, str], str] = {}
    if path.exists():
        with path.open("r", encoding="utf-8", newline="") as fh:
            for prev in csv.DictReader(fh):
                ekey = (
                    prev.get("accession", ""),
                    prev.get("scenario", ""),
                    prev.get("reference", ""),
                    prev.get("tool_coords", ""),
                )
                exact_prev[ekey] = (prev.get("verdict", ""), prev.get("notes", ""))
                slot_prev[(prev.get("accession", ""), prev.get("scenario", ""))] = prev.get("notes", "")

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=DISAGREEMENT_COLUMNS)
        writer.writeheader()
        for item in items:
            ekey = (
                str(item["accession"]),
                str(item["scenario"]),
                str(item.get("reference") or ""),
                str(item.get("tool_coords") or ""),
            )
            skey = (str(item["accession"]), str(item["scenario"]))
            if ekey in exact_prev:
                verdict, notes = exact_prev[ekey]
            elif skey in slot_prev:
                old_notes = slot_prev[skey]
                verdict = ""
                notes = f"[changed] {old_notes}".strip() if old_notes else "[changed]"
            else:
                verdict = item.get("verdict", "")
                notes = item.get("notes", "")
            row = {col: item.get(col, "") for col in DISAGREEMENT_COLUMNS}
            row["verdict"] = verdict
            row["notes"] = notes
            writer.writerow(row)


def _flank_snippet(seq: str, pos: int, flank: int) -> str:
    lo = max(0, pos - 1 - flank)
    hi = min(len(seq), pos - 1 + flank)
    cut = (pos - 1) - lo
    seg = seq[lo:hi]
    return f"{seg[:cut]}|{seg[cut:]}"


def write_view(path: Path, seq: str, tool: Feature | None, truth: Feature, flank: int = 20) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    seq_u = seq.upper()
    lines = [
        f"Truth ({truth.ftype}): {format_coords(truth)}",
        f"Tool  ({tool.ftype if tool else 'none'}): {format_coords(tool) or '<no output>'}",
        "",
        "Truth boundaries:",
    ]
    for i, p in enumerate(sorted(truth.parts, key=lambda x: (x.start, x.end)), start=1):
        lines.append(f"  part {i} start {p.start}: {_flank_snippet(seq_u, p.start, flank)}")
        lines.append(f"  part {i} end   {p.end}: {_flank_snippet(seq_u, p.end, flank)}")
    lines.append("")
    lines.append("Tool boundaries:")
    if tool is None:
        lines.append("  <none>")
    else:
        for i, p in enumerate(sorted(tool.parts, key=lambda x: (x.start, x.end)), start=1):
            lines.append(f"  part {i} start {p.start}: {_flank_snippet(seq_u, p.start, flank)}")
            lines.append(f"  part {i} end   {p.end}: {_flank_snippet(seq_u, p.end, flank)}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _mismatch_type(comp: FeatureComparison, best: Feature | None, truth: Feature) -> str:
    if comp.outcome in ("no_output", "structural"):
        return comp.outcome
    if not comp.strand_agree:
        return "strand"
    if not comp.coords_exact_match:
        if best is not None and len(best.parts) == len(truth.parts):
            b_parts = sorted(best.parts, key=lambda p: (p.start, p.end))
            t_parts = sorted(truth.parts, key=lambda p: (p.start, p.end))
            if all(bp.start == tp.start and bp.end == tp.end for bp, tp in zip(b_parts, t_parts)):
                return "codon_start"
        return "boundary"
    return "partial"


def _max_boundary_err(comp: FeatureComparison, best: Feature | None, truth: Feature) -> int | str:
    if comp.outcome != "ok" or best is None:
        return ""
    b_parts = sorted(best.parts, key=lambda p: (p.start, p.end))
    t_parts = sorted(truth.parts, key=lambda p: (p.start, p.end))
    return max(
        max(abs(bp.start - tp.start), abs(bp.end - tp.end))
        for bp, tp in zip(b_parts, t_parts)
    )


def main(
    argv: list[str] | None = None,
    *,
    data_dir: Path = DATA_DIR,
    results_dir: Path | None = None,
) -> int:
    parser = argparse.ArgumentParser(description="Compare benchmark runs against NCBI ground truth")
    parser.add_argument("--set", dest="set_name", required=True, choices=("dev", "test"))
    args = parser.parse_args(argv)

    out_dir = results_dir or (Path(__file__).resolve().parent / "results" / args.set_name)
    manifest = {r.accession: r for r in read_manifest(data_dir / "manifest.csv") if r.set == args.set_name}

    runs: list[dict] = []
    for fname in ("runs.jsonl", "runs_diagnostic.jsonl"):
        p = out_dir / fname
        if p.exists():
            with p.open("r", encoding="utf-8") as fh:
                for line in fh:
                    if line.strip():
                        runs.append(json.loads(line))

    comp_rows: list[dict] = []
    disagreements: list[dict] = []
    rec_cache: dict[str, object] = {}

    for run in runs:
        acc = run["accession"]
        row = manifest[acc]
        if acc not in rec_cache:
            rec_cache[acc] = load_query_record(data_dir / "queries", acc)
        record = rec_cache[acc]
        comp_row = compare_run(run, row, record)
        comp_rows.append(comp_row)

        if not run["diagnostic"] and not run.get("no_reference") and not comp_row["strict"]:
            truth = truth_feature(record, MARKERS[row.marker])
            assert truth is not None
            tool_feats = [_feature_from_dict(d) for d in run.get("features", [])]
            best, _ = _pick_best_feature(tool_feats, truth)
            comp = compare_feature(tool_feats, truth)
            seq_str = str(record.seq).upper()

            if truth.ftype == "CDS":
                tt = int((truth.qualifiers.get("transl_table") or ["1"])[0])
                prot_id: bool | str = (
                    translate_feature(seq_str, best, table=tt)
                    == translate_feature(seq_str, truth, table=tt)
                    if best is not None
                    else False
                )
            else:
                prot_id = ""

            view_rel = f"views/{acc}__{run['scenario']}.txt"
            write_view(out_dir / view_rel, seq_str, best, truth)
            disagreements.append(
                {
                    "accession": acc,
                    "marker": row.marker,
                    "scenario": run["scenario"],
                    "reference": run.get("reference") or "",
                    "tool_coords": format_coords(best),
                    "truth_coords": format_coords(truth),
                    "mismatch_type": _mismatch_type(comp, best, truth),
                    "max_boundary_error": _max_boundary_err(comp, best, truth),
                    "protein_identical": prot_id,
                    "view_file": view_rel,
                    "verdict": "",
                    "notes": "",
                }
            )

    comp_path = out_dir / "comparison.csv"
    comp_path.parent.mkdir(parents=True, exist_ok=True)
    with comp_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COMPARISON_COLUMNS)
        writer.writeheader()
        for r in comp_rows:
            writer.writerow({k: ("" if r[k] is None else r[k]) for k in COMPARISON_COLUMNS})

    write_disagreements(out_dir / "disagreements.csv", disagreements)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
