import zipfile

from benchmark.pack_data import main, pack


def test_pack_includes_data_and_results_but_excludes_candidates(tmp_path):
    data_dir = tmp_path / "data"
    results_dir = tmp_path / "results" / "dev"
    (data_dir / "queries").mkdir(parents=True)
    (data_dir / "blast").mkdir(parents=True)
    (data_dir / "refs").mkdir(parents=True)
    (data_dir / "candidates").mkdir(parents=True)
    (results_dir / "refs_used").mkdir(parents=True)
    (results_dir / "tables").mkdir(parents=True)

    (data_dir / "manifest.csv").write_text("accession\nA1\n", encoding="utf-8")
    (data_dir / "queries" / "A1_full.gb").write_text("LOCUS\n//\n", encoding="utf-8")
    (data_dir / "blast" / "A1.json").write_text("[]", encoding="utf-8")
    (data_dir / "blast" / "_meta.json").write_text("{}", encoding="utf-8")
    (data_dir / "refs" / "R1_full.gb").write_text("LOCUS\n//\n", encoding="utf-8")
    (data_dir / "candidates" / "C1_full.gb").write_text("LOCUS\n//\n", encoding="utf-8")

    (results_dir / "runs.jsonl").write_text("{}\n", encoding="utf-8")
    (results_dir / "runs_diagnostic.jsonl").write_text("{}\n", encoding="utf-8")
    (results_dir / "meta.json").write_text("{}", encoding="utf-8")
    (results_dir / "meta_diagnostic.json").write_text("{}", encoding="utf-8")
    (results_dir / "refs_used" / "R1__full.gb").write_text("LOCUS\n//\n", encoding="utf-8")
    (results_dir / "comparison.csv").write_text("accession\n", encoding="utf-8")
    (results_dir / "disagreements.csv").write_text("accession\n", encoding="utf-8")
    (results_dir / "defects.csv").write_text("accession\n", encoding="utf-8")
    (results_dir / "tables" / "coverage.csv").write_text("scenario\n", encoding="utf-8")

    out_zip = tmp_path / "dev-data.zip"
    got = pack("dev", out_zip, data_dir=data_dir, results_dir=results_dir)
    assert got == out_zip and out_zip.exists()

    with zipfile.ZipFile(out_zip) as zf:
        names = set(zf.namelist())
    assert "data/manifest.csv" in names
    assert "data/queries/A1_full.gb" in names
    assert "data/blast/A1.json" in names
    assert "data/refs/R1_full.gb" in names
    assert "results/dev/runs.jsonl" in names
    assert "results/dev/runs_diagnostic.jsonl" in names
    assert "results/dev/meta.json" in names
    assert "results/dev/meta_diagnostic.json" in names
    assert "results/dev/refs_used/R1__full.gb" in names
    assert "results/dev/comparison.csv" in names
    assert "results/dev/disagreements.csv" in names
    assert "results/dev/defects.csv" in names
    assert "results/dev/tables/coverage.csv" in names
    assert not any("candidates/" in n for n in names)

    out_zip2 = tmp_path / "cli-out.zip"
    assert (
        main(
            ["--set", "dev", "--out", str(out_zip2)],
            data_dir=data_dir,
            results_dir=results_dir,
        )
        == 0
    )
    assert out_zip2.exists()
