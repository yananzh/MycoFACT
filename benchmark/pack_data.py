"""Package frozen benchmark datasets and results into a reproducible archive."""
import argparse
import zipfile
from pathlib import Path

from benchmark.common import DATA_DIR


def _add_tree(zf: zipfile.ZipFile, root: Path, arc_prefix: str) -> None:
    if not root.exists():
        return
    for p in sorted(root.rglob("*")):
        if p.is_file():
            zf.write(p, f"{arc_prefix}/{p.relative_to(root).as_posix()}")


def pack(
    set_name: str,
    out_zip: Path,
    data_dir: Path = DATA_DIR,
    results_dir: Path | None = None,
) -> Path:
    res_dir = results_dir or (Path(__file__).resolve().parent / "results" / set_name)
    out_zip.parent.mkdir(parents=True, exist_ok=True)

    with zipfile.ZipFile(out_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        manifest = data_dir / "manifest.csv"
        if manifest.exists():
            zf.write(manifest, "data/manifest.csv")
        for sub in ("queries", "blast", "refs"):
            _add_tree(zf, data_dir / sub, f"data/{sub}")

        res_prefix = f"results/{set_name}"
        for pattern in ("runs*.jsonl", "meta*.json"):
            for p in sorted(res_dir.glob(pattern)):
                if p.is_file():
                    zf.write(p, f"{res_prefix}/{p.name}")
        for fname in ("comparison.csv", "disagreements.csv", "defects.csv"):
            p = res_dir / fname
            if p.is_file():
                zf.write(p, f"{res_prefix}/{fname}")
        for sub in ("refs_used", "tables"):
            _add_tree(zf, res_dir / sub, f"{res_prefix}/{sub}")

    return out_zip


def main(
    argv: list[str] | None = None,
    *,
    data_dir: Path = DATA_DIR,
    results_dir: Path | None = None,
) -> int:
    parser = argparse.ArgumentParser(description="Package benchmark data and results into a zip")
    parser.add_argument("--set", dest="set_name", required=True, choices=("dev", "test"))
    parser.add_argument("--out", required=True, type=Path, help="Output zip path")
    args = parser.parse_args(argv)
    out = pack(args.set_name, args.out, data_dir=data_dir, results_dir=results_dir)
    print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
