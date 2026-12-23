import pytest
from PyQt6.QtWidgets import QPushButton

from fungal_annot.core.models import Issue, SeqInput
from fungal_annot.services.pipeline import SeqResult, write_outputs
from fungal_annot.services.reports import ReviewReports
from fungal_annot.tests.test_consensus import result


def test_button_cleanup(window):
    labels = [b.text() for b in window.findChildren(QPushButton)]
    assert window.page_export.b_export.text() == "Export Results"
    assert not {"View match", "Re-check all", "Export Feature Table"}.intersection(labels)


def test_review_export_matches_user_choice_and_skipped(tmp_path):
    seq = SeqInput("s", "A" * 240, "tef1", {"organism": "Genus species"})
    inputs = [seq, SeqInput("untested", "ACGT"), SeqInput("failed", "ACGT")]
    best, chosen = result("A"), result("B", status="yellow")
    chosen.features[0].strand = -1
    chosen.features[0].qualifiers["note"] = ["test, one"]
    chosen.issues = [Issue("warning", "example", "line 1,\nline 2")]
    failed = SeqResult("failed", issues=[Issue("error", "pipeline", "No match")])
    variants = {"s": {"B": chosen, "A": best}, "failed": {"X": failed}}
    review = ReviewReports(variants, {}, {"failed"}, 97)
    write_outputs([chosen, failed], str(tmp_path), inputs, with_fsa=False, with_report=False, review=review)
    report = tmp_path / "annotation_report.html"
    html = report.read_text(encoding="utf8")
    assert "130..210, &lt;1..81" in html and "note=test, one" in html
    assert "No feature table entry" in html
    write_outputs([chosen, failed], str(tmp_path), inputs, with_report=False, review=review)
    assert ".csv" not in html and not list(tmp_path.glob("*.csv"))
    assert "Genus species" in html and "Not annotated" in html and "No match" in html
    assert "<td>A</td><td>Recommended</td>" in html
    assert "<td>B</td><td>Selected</td>" in html and "line 1,\nline 2" in html
    assert "Export confirmed with unresolved errors" in html
    report.write_text("manual changes", encoding="utf8")
    with pytest.raises(FileExistsError):
        write_outputs([chosen], str(tmp_path), inputs, with_report=False, review=review)
    assert report.read_text() == "manual changes"


def test_all_failed_still_exports_reports(tmp_path):
    seq = SeqInput("s", "ACGT")
    r = SeqResult("s", issues=[Issue("error", "pipeline", "Coverage failure")])
    review = ReviewReports({"s": {"A": r}}, {}, {"s"}, 97)
    written = write_outputs([r], str(tmp_path), [seq], with_report=False, review=review)
    assert len(written) == 1 and not list(tmp_path.glob("*.tbl"))
    assert "Coverage failure" in (tmp_path / "annotation_report.html").read_text(encoding="utf8")


def test_embedded_manifest_protects_tbl_and_html_escapes_input(tmp_path):
    seq = SeqInput("s", "ACG" * 80, "tef1", {"organism": "<script>alert(1)</script>"})
    r = result("A")
    review = ReviewReports({"s": {"A": r}}, {}, set(), 97)
    write_outputs([r], str(tmp_path), [seq], review=review)
    html = (tmp_path / "annotation_report.html").read_text(encoding="utf8")
    assert "&lt;script&gt;alert(1)&lt;/script&gt;" in html and "<script>alert(1)" not in html
    report = tmp_path / "all_features.tbl"
    report.write_text("changed by user")
    with pytest.raises(FileExistsError):
        write_outputs([r], str(tmp_path), [seq], review=review)
    assert report.read_text() == "changed by user"


@pytest.mark.parametrize("count", [1, 3, 5])
def test_review_table_shows_every_reference(window, qtbot, count):
    window.add_sequence(SeqInput("s", "ACG" * 80, "tef1"))
    window.results["s"] = {k: result(k) for k in "ABCDE"[:count]}
    window.resize(1060, 700)
    window.go_page(2)
    window.show()
    page = window.page_review
    page.seq_list.setCurrentRow(0)
    table = page.variant_table
    qtbot.waitUntil(lambda: table.isVisible() and table.rowCount() == count)
    assert table.verticalScrollBar().maximum() == 0
    assert table.rowViewportPosition(0) == 0
    assert table.rowViewportPosition(count - 1) + table.rowHeight(count - 1) <= table.viewport().height()
