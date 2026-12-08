"""Synthetic defect injection to evaluate MycoFACT error-detection sensitivity."""
import argparse
import csv
import json
import random
from pathlib import Path
from typing import Callable

from benchmark.common import DATA_DIR
from benchmark.fetch_data import load_query_record
from benchmark.markers import MARKERS
from benchmark.truth import truth_feature
from fungal_annot.core.models import Feature, SeqInput
from fungal_annot.services.pipeline import PipelineConfig, annotate_sequence

DEFECT_COLUMNS: list[str] = [
    "accession",
    "marker",
    "defect",
    "applied",
    "status",
    "codes",
    "detected",
    "detected_any_nongreen",
    "info",
]


def cds_host_positions(feature: Feature) -> list[int]:
    parts = sorted(feature.parts, key=lambda p: (p.start, p.end))
    if feature.strand >= 0:
        return [pos for p in parts for pos in range(p.start, p.end + 1)]
    return [pos for p in reversed(parts) for pos in range(p.end, p.start - 1, -1)]


def inject_frameshift(seq: str, feature: Feature, rng: random.Random) -> tuple[str, dict] | None:
    if feature.ftype != "CDS":
        return None
    positions = cds_host_positions(feature)
    if len(positions) <= 60:
        return None
    parts = sorted(feature.parts, key=lambda p: (p.start, p.end))

    def _safe(pos: int) -> bool:
        for p in parts:
            if p.start <= pos <= p.end:
                return (pos - p.start >= 15) and (p.end - pos >= 15)
        return False

    candidates = [pos for pos in positions[30:-30] if _safe(pos)]
    if not candidates:
        return None
    pos = rng.choice(candidates)
    idx = pos - 1
    if rng.random() < 0.5:
        return seq[: idx + 1] + "A" + seq[idx + 1 :], {"position": pos, "kind": "insert"}
    return seq[:idx] + seq[idx + 1 :], {"position": pos, "kind": "delete"}


def inject_stop(seq: str, feature: Feature, rng: random.Random) -> tuple[str, dict] | None:
    if feature.ftype != "CDS":
        return None
    cs = int((feature.qualifiers.get("codon_start") or ["1"])[0])
    positions = cds_host_positions(feature)[cs - 1 :]
    n_codons = len(positions) // 3
    if n_codons <= 20:
        return None

    step = 1 if feature.strand >= 0 else -1
    candidates: list[tuple[int, list[int]]] = []
    for ci in range(10, n_codons - 10):
        c_pos = positions[ci * 3 : ci * 3 + 3]
        if c_pos[1] == c_pos[0] + step and c_pos[2] == c_pos[1] + step:
            candidates.append((ci, c_pos))
    if not candidates:
        return None

    ci, c_pos = rng.choice(candidates)
    lo = min(c_pos) - 1
    patch = "TAA" if feature.strand >= 0 else "TTA"
    new_seq = seq[:lo] + patch + seq[lo + 3 :]
    return new_seq, {"codon": ci, "codon_start": cs}


def inject_donor(seq: str, feature: Feature) -> tuple[str, dict] | None:
    if feature.ftype != "CDS" or len(feature.parts) < 2:
        return None
    parts = sorted(feature.parts, key=lambda p: (p.start, p.end))
    if feature.strand >= 0:
        a, b = parts[0], parts[1]
        lo = a.end  # 0-based start of intron (1-based a.end + 1)
        if b.start - a.end - 1 < 2:
            return None
        new_seq = seq[:lo] + "CC" + seq[lo + 2 :]
        return new_seq, {"intron_start": a.end + 1, "intron_end": b.start - 1}
    a, b = parts[-2], parts[-1]
    if b.start - a.end - 1 < 2:
        return None
    lo = b.start - 3  # 0-based start of highest 2 intron bases (1-based b.start - 2 .. b.start - 1)
    new_seq = seq[:lo] + "GG" + seq[lo + 2 :]
    return new_seq, {"intron_start": a.end + 1, "intron_end": b.start - 1}


def inject_junk(seq: str, end: str, rng: random.Random, n: int = 15) -> tuple[str, dict]:
    if end not in ("5p", "3p"):
        raise ValueError(f"end must be '5p' or '3p', got {end!r}")
    junk = "".join(rng.choice("ACGT") for _ in range(n))
    new_seq = (junk + seq) if end == "5p" else (seq + junk)
    return new_seq, {"end": end, "n": n}


DEFECTS: dict[str, tuple[Callable, frozenset[str]]] = {
    "frameshift": (inject_frameshift, frozenset({"cds_phase", "internal_stop"})),
    "stop": (inject_stop, frozenset({"internal_stop"})),
    "donor": (inject_donor, frozenset({"splice_site_noncanonical"})),
    "junk": (inject_junk, frozenset({"pipeline"})),
}


def _as_bool(v) -> bool:
    if isinstance(v, bool):
        return v
    return str(v).strip().lower() == "true"


def start_rows(comparison_rows: list[dict]) -> list[dict]:
    return [
        r
        for r in comparison_rows
        if r.get("scenario") == "species"
        and not _as_bool(r.get("diagnostic"))
        and _as_bool(r.get("strict"))
        and r.get("status") == "green"
    ]


def run_defects(
    set_name: str,
    seed: int = 1,
    data_dir: Path = DATA_DIR,
    out_dir: Path | None = None,
) -> Path:
    target_out = out_dir or (Path(__file__).resolve().parent / "results" / set_name)
    with (target_out / "comparison.csv").open("r", encoding="utf-8", newline="") as fh:
        comp_rows = list(csv.DictReader(fh))
    starts = start_rows(comp_rows)

    runs_by_key: dict[tuple[str, str], dict] = {}
    with (target_out / "runs.jsonl").open("r", encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                r = json.loads(line)
                runs_by_key[(r["accession"], r["scenario"])] = r

    rng = random.Random(seed)
    cfg = PipelineConfig(identity_threshold=97.0, online=False)
    out_rows: list[dict] = []

    for sr in starts:
        acc = sr["accession"]
        marker_name = sr["marker"]
        rec = load_query_record(data_dir / "queries", acc)
        seq = str(rec.seq).upper()
        truth = truth_feature(rec, MARKERS[marker_name])
        if truth is None:
            raise ValueError(f"{acc}: missing unique truth feature for {marker_name}")
        ref_rel = runs_by_key[(acc, "species")]["reference_file"]
        ref_text = (target_out / ref_rel).read_text(encoding="utf-8")

        for defect_name, (fn, expected_codes) in DEFECTS.items():
            if defect_name in ("frameshift", "stop", "donor") and truth.ftype != "CDS":
                out_rows.append(
                    {
                        "accession": acc,
                        "marker": marker_name,
                        "defect": defect_name,
                        "applied": False,
                        "status": "",
                        "codes": "",
                        "detected": False,
                        "detected_any_nongreen": False,
                        "info": "not_applicable_to_rRNA",
                    }
                )
                continue

            if defect_name == "junk":
                end = rng.choice(("5p", "3p"))
                res = fn(seq, end, rng)
            elif defect_name == "donor":
                res = fn(seq, truth)
            else:
                res = fn(seq, truth, rng)

            if res is None:
                out_rows.append(
                    {
                        "accession": acc,
                        "marker": marker_name,
                        "defect": defect_name,
                        "applied": False,
                        "status": "",
                        "codes": "",
                        "detected": False,
                        "detected_any_nongreen": False,
                        "info": "cannot_apply",
                    }
                )
                continue

            mut_seq, info = res
            ann = annotate_sequence(
                SeqInput(seq_id=acc, seq=mut_seq, gene_type=marker_name),
                cfg,
                reference_gb_text=ref_text,
            )
            codes = sorted({i.code for i in ann.issues})
            detected_any = ann.status != "green"
            detected = detected_any and bool(expected_codes & set(codes))
            if defect_name == "junk":
                detected = detected and (ann.status == "red")

            out_rows.append(
                {
                    "accession": acc,
                    "marker": marker_name,
                    "defect": defect_name,
                    "applied": True,
                    "status": ann.status,
                    "codes": ";".join(codes),
                    "detected": detected,
                    "detected_any_nongreen": detected_any,
                    "info": json.dumps(info, ensure_ascii=False),
                }
            )

    defects_path = target_out / "defects.csv"
    with defects_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=DEFECT_COLUMNS)
        writer.writeheader()
        writer.writerows(out_rows)
    return defects_path


def main(
    argv: list[str] | None = None,
    *,
    data_dir: Path = DATA_DIR,
    results_dir: Path | None = None,
) -> int:
    parser = argparse.ArgumentParser(description="Run synthetic defect injection evaluation")
    parser.add_argument("--set", dest="set_name", required=True, choices=("dev", "test"))
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args(argv)
    out = run_defects(args.set_name, seed=args.seed, data_dir=data_dir, out_dir=results_dir)
    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
