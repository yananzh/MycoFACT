from copy import deepcopy

from PyQt6.QtWidgets import QDialog, QLineEdit, QPushButton, QTableWidget, QComboBox

from fungal_annot.core.consensus import direct_ends, review
from fungal_annot.core.models import Feature, FeaturePart, Issue, Mapping, SeqInput
from fungal_annot.services.pipeline import AnnotateDetail
from fungal_annot.services.project_store import load_project, save_project
from fungal_annot.tests.test_consensus import result


def mapped(key):
    r = result(key)
    r.provenance.evidence_ids = [key]
    seq = "A" * 210
    m = Mapping(ref_seq=seq, query_seq=seq, ref_to_query={i: i for i in range(1, 211)})
    r.detail = AnnotateDetail(mapping=m, ref_features=deepcopy(r.features))
    r.features.append(Feature("gene", 1, [FeaturePart(1, 210)]))
    return r


def test_evidence_and_repeated_review():
    data = {"a": mapped("a"), "b": mapped("b"), "c": result("c")}
    for _ in range(2):
        c = review(data)
        assert not c.conflict and c.evidence["a"]["gene"] == "2/2"
        assert (
            c.evidence["a"]["available"] == "2/3" and c.evidence["a"]["target"] == "3/3"
        )
        assert data["a"].status == "green" and len(data["a"].issues) == 1
    data["b"].detail.ref_features[0].parts[-1].end += 1
    review(data)
    assert data["a"].issues[0].code == "terminal_boundary_uncertain"
    data["b"].provenance.evidence_ids = ["a"]
    review(data)
    assert data["a"].issues[0].code == "gene_evidence_limited"


def test_reverse_ends_and_mismatch():
    r = mapped("a")
    m = r.detail.mapping
    m.orientation = "reverse"
    f = r.features[0]
    f.strand = -1
    f.parts[0].partial_low = False
    f.parts[-1].partial_high = True
    assert direct_ends(r)
    m.query_seq = "C" + m.query_seq[1:]
    assert not direct_ends(r)


def test_conflict_preserves_other_warnings():
    data = {"a": mapped("a"), "b": mapped("b")}
    data["b"].features[0].qualifiers["codon_start"] = ["2"]
    data["a"].issues.append(Issue("warning", "manual", "Inspect"))
    data["a"].status = "yellow"
    review(data)
    assert {i.code for i in data["a"].issues} == {"manual", "frame_conflict"}
    review({"a": data["a"]})
    assert data["a"].status == "yellow" and len(data["a"].issues) == 1


def test_queue_filter_history(window, monkeypatch, tmp_path):
    for sid, code in (("a", "gene_missing"), ("b", "frame_conflict")):
        r = result(sid, status="yellow")
        r.seq_id = sid
        r.issues = [Issue("warning", code if sid == "a" else "terminal_gap", "check")]
        window.sequences.append(SeqInput(sid, "A" * 210, gene_type="tef1"))
        window.results[sid] = {sid: r}
        window.chosen_ref[sid] = sid

    def select(dialog):
        box = dialog.findChildren(QComboBox)[-1]
        box.setCurrentText("Medium")
        dialog.findChild(QTableWidget).selectAll()
        dialog.findChild(QLineEdit).setText("reviewed")
        next(
            b for b in dialog.findChildren(QPushButton) if b.text() == "Record review"
        ).click()

    monkeypatch.setattr(QDialog, "exec", select)
    window.page_review._batch_review()
    assert window.results["a"]["a"].status == "yellow"
    assert not window.results["b"]["b"].review_history
    path = str(tmp_path / "test.json")
    save_project(path, window.sequences, {}, {}, window.results)
    assert load_project(path)[3]["a"]["a"].review_history[0]["reason"] == "reviewed"
