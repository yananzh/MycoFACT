"""CLI reports actionable errors instead of silently weakening validation."""
import pytest

from fungal_annot.cli import main


@pytest.mark.parametrize("threshold", ["nan", "inf", "-1", "101"])
def test_cli_rejects_invalid_identity_threshold(threshold):
    with pytest.raises(SystemExit) as ex:
        main(["run", "--input", "unused.fa", "--out", "unused", "--identity", threshold])
    assert ex.value.code == 2


def test_cli_preserves_existing_unmanaged_output(tmp_path, ref_record_seq, ref_gb_text, capsys):
    fasta = tmp_path / "query.fa"
    fasta.write_text(">s\n" + ref_record_seq[0][300:1600] + "\n")
    reference = tmp_path / "ref.gb"
    reference.write_text(ref_gb_text, encoding="utf-8")
    out = tmp_path / "out"
    out.mkdir()
    (out / "s.tbl").write_text("keep")
    code = main(["run", "--input", str(fasta), "--out", str(out), "--ref-gb", str(reference)])
    assert code == 2 and "Export failed" in capsys.readouterr().err
    assert (out / "s.tbl").read_text() == "keep"


def test_cli_reports_non_utf8_reference(tmp_path, ref_record_seq, capsys):
    """回归：非 UTF-8 编码的本地参考（Latin-1 旧记录等）曾以裸 UnicodeDecodeError
    traceback 崩出；现在给出可操作的指引并以退出码 2 结束。"""
    fasta = tmp_path / "query.fa"
    fasta.write_text(">s\n" + ref_record_seq[0][300:1600] + "\n")
    reference = tmp_path / "ref_latin1.gb"
    reference.write_bytes("LOCUS       REF00001            1 bp    DNA".encode("latin-1")
                          + b"\xe9\xff")     # Latin-1 é + 非 UTF-8 首字节
    code = main(["run", "--input", str(fasta), "--out", str(tmp_path / "out"),
                 "--ref-gb", str(reference)])
    err = capsys.readouterr().err
    assert code == 2
    assert "not UTF-8" in err and "Re-save" in err
