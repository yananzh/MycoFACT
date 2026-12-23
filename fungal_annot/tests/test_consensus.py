"""Reference selection, review and coverage regressions. No network needed."""
import json
from itertools import permutations

import pytest
from Bio import SeqIO
from io import StringIO

from fungal_annot import __version__
from fungal_annot.core.align_mapper import build_mapping, CoverageError, revcomp
from fungal_annot.core.consensus import compare
from fungal_annot.core.models import BlastHit, Feature, FeaturePart, Issue, Provenance, SeqInput
from fungal_annot.services import pipeline
from fungal_annot.services.project_store import load_project, save_project


def result(acc, start=1, frame="1", identity=.99, status="green"):
    f = Feature("CDS", 1, [FeaturePart(start, 81, True), FeaturePart(130, 210)],
                {"codon_start": [frame]})
    return pipeline.SeqResult("s", status, features=[f], gene_type="tef1",
                              provenance=Provenance(reference=acc, nt_identity=identity))


def test_deterministic_consensus():
    data = {"A": result("A", frame="2", identity=1), "B": result("B"), "C": result("C")}
    for keys in permutations(data):
        c = compare({k: data[k] for k in keys}, ["A", "C", "B"])
        assert c.order == ["C", "B", "A"] and c.recommended == "C"
        assert c.conflict and c.support == {"C": "2/3", "B": "2/3", "A": "1/3"}
        assert "splice pattern 3/3" in c.reasons["C"] and "codon_start 2/3" in c.reasons["B"]
        assert "(67%)" in c.summary


def test_duplicates_and_disagreements():
    data = {k: result(k) for k in "ABCDE"}
    data["A"].provenance.evidence_ids = ["sample:strain1"]
    data["B"].provenance.evidence_ids = ["sample:strain1", "sequence:shared"]
    data["C"].provenance.evidence_ids = ["sequence:shared"]
    data["D"].provenance.reference = "NC_000001.1"
    data["E"].provenance.reference = "NC_000001.2"
    assert set(compare(data).support.values()) == {"5/5"}
    assert "2/2 distinct sources" in compare(data).reasons["A"]
    data["B"].features[0].strand = -1
    c = compare(data)
    assert c.conflict and c.support == {k: ("1/5" if k == "B" else "4/5") for k in data}
    assert "No vote" in c.reasons["A"]
    data["E"].features[0].parts[0].partial_low = False
    assert compare(data).recommended is None


def test_gene_boundaries_count_per_reference_even_with_identical_dna():
    data = {k: result(k) for k in "ABC"}
    for k, r in data.items():
        r.features.append(Feature("gene", 1, [FeaturePart(1, 249 if k == "C" else 245)]))
    for k in "BC":
        data[k].provenance.evidence_ids = ["sequence:shared"]
    c = compare(data)
    assert c.support == {"A": "2/3", "B": "2/3", "C": "1/3"}
    assert c.conflict and "Gene boundaries differ" in c.summary
    assert "gene 1–249" in c.reasons["C"] and "2/2 distinct sources" in c.reasons["C"]
    assert "Support 2/3" in c.summary


def test_vote_eligibility():
    data = {k: result(k) for k in "ABCDE"}
    data["B"].validation_pending = True
    data["C"].status = "red"
    data["D"].issues = [Issue("error", "internal_stop", "Error")]
    data["E"].features[0].ftype = "gene"
    assert compare(data).support == {"A": "1/1"}
    data["B"].validation_pending = False
    data["B"].gene_type = "rpb2"
    assert compare(data).recommended is None


def test_rank_species_quality_and_identity():
    a, b = result("A", identity=1), result("B", identity=.98)
    b.provenance.organism = "Fusarium referenceus strain 1"
    data = dict(A=a, B=b)
    assert compare(data, species="Fusarium referenceus").recommended == "B"
    assert compare(data).recommended == "A"
    a.status = "yellow"
    a.issues = [Issue("warning", "reference_irregular", "pseudo")]
    assert compare(data).recommended == "B"


@pytest.mark.parametrize("marker", ["tef1", "his3", "LSU", "5.8S", "Generic"])
def test_gene_alone_not_green(marker, ref_gb_text):
    rec = SeqIO.read(StringIO(ref_gb_text), "genbank")
    rec.features = [f for f in rec.features if f.type in ("source", "gene")]
    if marker == "Generic":
        rec.features[-1].qualifiers = {"gene": ["unrecognized"]}
    s = SeqInput("s", str(rec.seq[200:1149]), marker)
    r = pipeline.annotate_sequence(s, pipeline.PipelineConfig(online=False),
                                   reference_gb_text=rec.format("genbank"))
    assert r.status == ("yellow" if marker == "Generic" else "red")
    assert any(i.code in ("missing_target", "target_unknown") for i in r.issues)


@pytest.mark.parametrize("reverse", [False, True])
def test_short_reference_reports_original_ends(ref_record_seq, reverse):
    q = ref_record_seq[0][100:400]
    ref = q[5:-9]
    with pytest.raises(CoverageError) as caught:
        build_mapping(revcomp(ref) if reverse else ref, q)
    d = caught.value.diagnostics
    assert (d["aligned"], d["length"], d["five"], d["three"]) == (286, 300, 5, 9)
    assert d["orientation"] == ("reverse" if reverse else "forward")
    assert "95.33%" in str(caught.value)


def test_cli_compares_after_validation(ref_record_seq, ref_gb_text, monkeypatch):
    s = SeqInput("s", ref_record_seq[0][300:1600], "tef1")
    rec = SeqIO.read(StringIO(ref_gb_text), "genbank")
    rec.features[-1].qualifiers["pseudo"] = [""]
    refs = {"A": rec.format("genbank"), "B": ref_gb_text}
    monkeypatch.setattr(pipeline, "fetch_gb_text", lambda acc, **kw: (refs[acc], "full"))
    r = pipeline.annotate_sequence(s, pipeline.PipelineConfig(online=False),
                                   hits=[BlastHit(k, "tef1") for k in refs])
    assert r.provenance.reference == "B"
    assert "One distinct source" in r.report_row()["issues"]


def test_worker_order_and_manual_choice(window):
    window.add_sequence(SeqInput("s", "ACG" * 80, "tef1"))
    window.selected_refs["s"] = ["A", "B", "C"]
    window._annotate_pending = 3
    for k in "ACB":
        r = result(k, frame="2" if k == "A" else "1")
        window._on_annotate_finished(window.annotate_queue.gen, "s", k, r)
    assert window.chosen_accession("s") == "B"
    page = window.page_review
    page.refresh()
    page.seq_list.setCurrentRow(0)
    assert page.variant_table.item(0, 0).text() == "B"
    assert page.variant_table.item(0, 5).text() == "2/3"
    page._adopt("A")
    window._reconcile_chosen()
    assert window.chosen_accession("s") == "A"
    assert "Recommended: B" in page.consensus_label.text()


def test_project_remembers_evidence_and_rejects_legacy_gene_only(tmp_path):
    path = tmp_path / "p.json"
    seq = SeqInput("s", "ACG" * 80, "tef1")
    bad, good = result("bad"), result("good")
    bad.features[0].ftype = "gene"
    good.provenance.evidence_ids = ["sample:1"]
    save_project(str(path), [seq], {}, {}, {"s": {"bad": bad, "good": good}}, chosen_ref={"s": "good"})
    assert json.loads(path.read_text(encoding="utf8"))["software_version"] == __version__
    variants = load_project(str(path))[3]["s"]
    assert variants["bad"].status == "red"
    assert variants["good"].provenance.evidence_ids == ["sample:1"]
    assert compare(variants).recommended == "good"

def test_coverage_view_and_csv(window, ref_record_seq, ref_gb_text, tmp_path):
    import csv
    seq = SeqInput("s", "NNNNNN" + ref_record_seq[0][0:740], "tef1")
    res = pipeline.annotate_sequence(seq, pipeline.PipelineConfig(online=False), reference_gb_text=ref_gb_text)
    assert res.status == "red" and not res.features
    window.add_sequence(seq)
    window.results["s"] = {"ref": res}
    page = window.page_review
    page.refresh()
    text = page._coverage_text(res)
    assert "5'  6 bp  NNNNNN" in text and "740/746" in text
    assert "3'  0 bp  -" in text
    pipeline.write_outputs([res], str(tmp_path), [seq])
    with (tmp_path / "validation_report.csv").open(encoding="utf-8") as fh:
        row = next(csv.DictReader(fh))
    assert row["unaligned_5p_bp"] == "6" and row["query_aligned_bp"] == "740"
    assert row["software_version"] == __version__
    assert not list(tmp_path.glob("*.tbl"))


def test_splice_disagreement_and_rrna():
    a, b = result("A"), result("B")
    for res in (a, b):
        res.features[0].ftype = "rRNA"
        res.gene_type = "LSU"
    b.features[0].parts[1].start += 1
    c = compare({"B": b, "A": a})
    assert c.conflict and "No majority" in c.summary
    assert "splice pattern 1/2" in c.reasons["B"] and "codon_start" not in c.reasons["B"]


def test_explicit_marker_conflict(ref_record_seq, ref_gb_text):
    query = SeqInput("s", ref_record_seq[0][200:1149], "his3")
    res = pipeline.annotate_sequence(query, pipeline.PipelineConfig(online=False),
                                     reference_gb_text=ref_gb_text)
    assert res.status == "red" and any(i.code == "marker_conflict" for i in res.issues)
    assert not compare({"ref": res}).recommended
