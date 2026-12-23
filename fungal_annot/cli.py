"""命令行入口（M1–M2 交付物）。UI（M3–M5）复用 services/pipeline 同一编排。"""
import argparse
import math
import os
import sys

from Bio import SeqIO

from . import __version__
from .core.models import SeqInput
from .core.presets import load_presets
from .services.pipeline import PipelineConfig, annotate_sequence, write_outputs


def _identity_threshold(value):
    try:
        number = float(value)
        if not math.isfinite(number) or not 0 <= number <= 100:
            raise ValueError
    except ValueError as ex:
        raise argparse.ArgumentTypeError("identity must be a finite percentage between 0 and 100") from ex
    return number


def load_fasta(path: str) -> list[SeqInput]:
    seqs = []
    try:
        for rec in SeqIO.parse(path, "fasta"):
            seqs.append(SeqInput.from_fasta(rec))
    except ValueError as ex:    # SeqInput 的核苷酸字符集校验（gap 等非法字符）
        raise SystemExit(f"Invalid sequence in FASTA {path}: {ex}")
    except OSError as ex:       # 路径不存在/是目录等 → 同样给出友好退出而非 traceback
        raise SystemExit(f"Cannot read FASTA {path}: {ex}")
    if not seqs:
        raise SystemExit(f"No sequences in FASTA: {path}")
    return seqs


def main(argv=None) -> int:
    p = argparse.ArgumentParser(
        prog="mycofact",
        description="MycoFACT - fungal feature annotation & comparison tool "
                    "(reference annotation transfer)")
    p.add_argument("--version", action="version", version=f"MycoFACT {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("run", help="FASTA -> annotation transfer -> .tbl/.fsa + combined "
                                  "all_features.tbl + validation report")
    r.add_argument("--input", required=True, help="input FASTA (one or more sequences)")
    r.add_argument("--out", required=True, help="output directory")
    r.add_argument("--gene-type", default="",
                   help="gene preset name (tef1/rpb2/LSU/cox1/..., see presets); "
                        "optional - auto-detected from BLAST hit titles or the offline "
                        "reference annotation when omitted")
    r.add_argument("--email", default="", help="NCBI contact email (required for online mode)")
    r.add_argument("--api-key", default="", help="Entrez API key (optional, higher rate limit); prefer the "
                        "NCBI_API_KEY environment variable to keep it out of shell history")
    r.add_argument("--organism", default="", help="BLAST Entrez query filter (e.g. 'Fusarium')")
    r.add_argument("--db", default="core_nt",
                   help="BLAST database (default core_nt; NCBI has merged nt into core_nt)")
    r.add_argument("--identity", type=_identity_threshold, default=97.0, help="nucleotide identity threshold (default 97)")
    r.add_argument("--ref-gb", default="", help="offline mode: local reference GenBank file")
    r.add_argument("--accession", default="", help="reference accession directly (skip BLAST)")
    r.add_argument("--no-auto-partial", action="store_true",
                   help="disable auto-partial for features touching sequence ends")

    sub.add_parser("presets", help="list gene presets")

    args = p.parse_args(argv)
    if args.cmd == "presets":
        for name, pr in load_presets().items():
            kind = pr.kind + ("/mito" if pr.mito else "")
            extra = " (manual confirm)" if pr.manual_confirm else ""
            print(f"{name:8s} {kind:12s} transl_table={pr.transl_table}{extra}")
        return 0

    seqs = load_fasta(args.input)
    cfg = PipelineConfig(
        email=args.email, api_key=args.api_key or os.environ.get("NCBI_API_KEY", ""),
        organism_filter=args.organism,
        blast_db=args.db, identity_threshold=args.identity,
        auto_partial=not args.no_auto_partial,
        online=bool(args.ref_gb or args.accession or args.email),
    )
    ref_text = None
    if args.ref_gb:
        try:
            with open(args.ref_gb, encoding="utf-8") as fh:
                ref_text = fh.read()
        except OSError as ex:
            print(f"Cannot read reference GenBank file: {ex}", file=sys.stderr)
            return 2
        except UnicodeDecodeError as ex:
            # 非 UTF-8 编码的本地文件（Latin-1 旧记录等）：给出指引而非裸 traceback
            print(f"Cannot read reference GenBank file '{args.ref_gb}': "
                  f"not UTF-8 text ({ex.reason} at byte {ex.start}). "
                  "Re-save the record as UTF-8 or download it from NCBI.",
                  file=sys.stderr)
            return 2

    results = []
    for s in seqs:
        s.gene_type = args.gene_type
        print(f"[{s.seq_id}] Processing ({s.gene_type}, {len(s.seq)} bp)...")
        res = annotate_sequence(s, cfg, reference_gb_text=ref_text,
                                reference_accession=args.accession or None)
        results.append(res)
        for i in res.issues:
            print(f"  [{i.level}] {i.message}")
        print(f"  Status: {res.status}"
              + (" (RED - manual confirmation required)" if res.status == "red" else ""))

    try:
        written = write_outputs(results, args.out, seqs)
    except (OSError, ValueError) as ex:
        print(f"Export failed: {ex}", file=sys.stderr)
        return 2
    print(f"\nOutput directory: {args.out}")
    for w in written:
        print(f"  {w}")
    n_red = sum(1 for r in results if r.status == "red")
    if n_red:
        print(f"WARNING: {n_red} sequence(s) are RED - files are for manual review; do not submit to GenBank without confirmation.")
    return 1 if n_red else 0


if __name__ == "__main__":
    sys.exit(main())
