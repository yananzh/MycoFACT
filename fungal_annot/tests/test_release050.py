"""Offline release checks, including GUI task recovery and SVG rendering."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.etree import ElementTree

import pytest
from PyQt6.QtSvg import QSvgRenderer

from fungal_annot.core import gb_fetcher, genome_reference as genome
from fungal_annot.core.consensus import compare
from fungal_annot.core.models import BlastHit, Feature, FeaturePart, SeqInput
from fungal_annot.core.validator import relationship_issues
from fungal_annot.services import pipeline, project_store
from fungal_annot.services.structure_view import metrics, structure_svg
from fungal_annot.tests.test_consensus import result
from fungal_annot.tests.test_genome_reference import case  # noqa: F401


def test_rank_complete_annotation():
    data = {k: result(k, identity=1 if k == "C" else .99) for k in "ABC"}
    for k, r in data.items():
        r.features.append(Feature("gene", 1, [FeaturePart(1, 249 if k == "C" else 245)]))
    c = compare(data)
    assert c.recommended in ("A", "B") and c.sources["C"] == "1/3"
    assert set(c.grades.values()) == {"C"}
    data["C"].features[-1].parts[0].end = 245
    assert compare(data).grades["C"] == "A"
    for r in data.values():
        r.provenance.reference = "ONE.1"
    c = compare(data)
    assert c.support["C"] == "3/3" and c.sources["C"] == "1/1" and c.grades["C"] == "B"
    data["C"].status = "red"
    assert compare(data).grades["C"] == "D"


@pytest.mark.parametrize("strand,end,code", [(1, 250, None), (-1, 250, "gene_strand"),
                                             (1, 209, "cds_outside_gene")])
def test_relationship(strand, end, code):
    cds = result("A").features[0]
    gene = Feature("gene", strand, [FeaturePart(1, end)])
    assert [i.code for i in relationship_issues([gene, cds])] == ([code] if code else [])
    assert not list(relationship_issues([cds]))
    cds.parts[1].start = 81
    assert "cds_overlap" in {i.code for i in relationship_issues([cds])}


def test_empty_hits_lookup(case, monkeypatch):
    seq, cfg, calls, _ = case
    seq.gene_type = "tef1"
    monkeypatch.setattr(pipeline, "run_blast", lambda *a, **kw: [])
    r = pipeline.annotate_sequence(seq, cfg)
    assert r.provenance.source == "genome" and calls == ["esearch", "esummary"]


def test_rejected_gene_continues_to_protein(case, monkeypatch):
    seq, cfg, _, _ = case
    seq.gene_type = "tef1"
    original_fetch = genome.fetch_gb_text
    monkeypatch.setattr(genome, "fetch_gb_text",
                        lambda acc, **kw: original_fetch(acc, window=(501, 1500)))
    second = genome.Locus("Protein NP_999.1", "REF00001.1", 201, 1149, "protein_id", "NP_999.1")
    monkeypatch.setattr(genome, "_protein_loci", lambda *args: [second])
    finish = pipeline._finish

    def reject_first(*args):
        r = finish(*args)
        if r.provenance.genome_label.startswith("GeneID"):
            r.issues.append(pipeline.Issue("error", "missing_target", "synthetic rejection"))
            r.status = "red"
        return r

    monkeypatch.setattr(pipeline, "_finish", reject_first)
    r = pipeline.annotate_sequence(seq, cfg, hits=[BlastHit("SHORT", "tef1")])
    assert r.status == "yellow" and r.provenance.genome_label.startswith("Protein")
    assert [a["status"] for a in r.provenance.attempts] == ["red", "yellow"]


def test_saved_reverse_mapping_and_metrics(tmp_path, ref_record_seq, ref_gb_text):
    from fungal_annot.core.align_mapper import revcomp
    seq = SeqInput("s", revcomp(ref_record_seq[0][200:1149]), "tef1")
    r = pipeline.annotate_sequence(seq, pipeline.PipelineConfig(online=False), reference_gb_text=ref_gb_text)
    path = str(tmp_path / "saved.json")
    project_store.save_project(path, [seq], {}, {}, {"s": {"A": r}})
    restored = project_store.load_project(path)[3]["s"]["A"]
    assert restored.detail.mapping.ref_to_query == r.detail.mapping.ref_to_query
    assert restored.detail.mapping.orientation == "reverse"
    assert metrics(restored.provenance)["CDS identity"] == "100.00%"


def test_svg_escape_and_differences(qapp):
    data = {"A&B": result("A"), "<C>": result("C", start=3)}
    svg = structure_svg(300, data, list(data), "A&B")
    ElementTree.fromstring(svg)
    assert "&amp;" in svg and "&lt;C&gt;" in svg and "#d96b15" in svg
    assert QSvgRenderer(svg.encode()).isValid()


def test_one_download_per_record(monkeypatch, tmp_path, ref_gb_text):
    import io
    calls = []
    def fetch(**kw):
        calls.append(1)
        return io.StringIO(ref_gb_text)
    monkeypatch.setattr(gb_fetcher.Entrez, "efetch", fetch)
    def load(_):
        return gb_fetcher.fetch_gb_text("REF00001.1", email="t@example.invalid",
                                        cache_dir=str(tmp_path), throttle=gb_fetcher.Throttle(0))
    with ThreadPoolExecutor(4) as pool:
        assert len(set(pool.map(load, range(4)))) == 1
    assert len(calls) == 1


def test_resume_only_unfinished(window, monkeypatch):
    window.add_sequence(SeqInput("s", "ACG" * 80, "tef1"))
    window.selected_refs["s"] = ["A", "B"]
    window.results["s"] = {"A": result("A")}
    jobs = []
    monkeypatch.setattr(window.annotate_queue, "submit", jobs.append)
    window.start_annotation(retry=True)
    window._annotate_pending = 0
    assert [job.ref_key for job in jobs] == ["B"]
    assert Path(window._recovery_path).exists()
    assert "A" in project_store.load_project(window._recovery_path)[3]["s"]


def test_gui_rescues_only_once(window, monkeypatch, case):
    seq, cfg, _, _ = case
    seq.gene_type = "tef1"
    window.settings["email"] = cfg.email
    window.add_sequence(seq)
    window.hits[seq.seq_id] = [BlastHit(k, "TEF1", qcovs=100) for k in "AB"]
    window.page_reference.refresh()
    jobs = []
    monkeypatch.setattr(window.annotate_queue, "submit", jobs.append)
    window.start_annotation()
    for job in list(jobs):
        window._on_annotate_finished(job.gen, seq.seq_id, job.ref_key, pipeline.SeqResult(seq.seq_id))
    window._annotate_pending = 0
    assert [j.ref_key for j in jobs] == ["A", "B", "Genome"]


def test_gui_empty_blast_is_distinct_from_missing_result(window, case):
    seq, cfg, _, _ = case
    seq.gene_type = "tef1"
    window.settings["email"] = cfg.email
    window.add_sequence(seq)
    assert not window.page_reference.can_rescue(seq)
    window.hits[seq.seq_id] = []
    window.page_reference.refresh()
    assert window.page_reference.can_rescue(seq)
    assert window.page_reference.b_annotate.isEnabled()


def test_retry_transient_only(monkeypatch):
    from urllib.error import HTTPError
    monkeypatch.setattr(genome.time, "sleep", lambda *_: None)
    calls = []
    def transient():
        calls.append(1)
        if len(calls) < 3:
            raise TimeoutError()
        return "ok"
    assert genome._retry(transient) == "ok"
    def permanent():
        calls.append(1)
        raise HTTPError("", 400, "bad request", {}, None)
    with pytest.raises(HTTPError):
        genome._retry(permanent)
    assert len(calls) == 4


def test_cache_integrity(tmp_path, ref_gb_text, monkeypatch):
    import io
    monkeypatch.setattr(gb_fetcher.Entrez, "efetch", lambda **kw: io.StringIO(ref_gb_text))
    cfg = dict(email="t@example.invalid", cache_dir=str(tmp_path), throttle=gb_fetcher.Throttle(0))
    gb_fetcher.fetch_gb_text("REF00001.1", **cfg)
    cached = next(tmp_path.glob("*.gb"))
    cached.write_text(ref_gb_text.replace("Fusarium", "Changed"), encoding="utf8")
    assert gb_fetcher.fetch_gb_text("REF00001.1", **cfg)[0] == ref_gb_text


def test_near_tie_flagged(case, monkeypatch):
    seq, cfg, _, _ = case
    seq.gene_type = "tef1"
    first = genome.Locus("first", "REF00001.1", 501, 1500, "db_xref", "GeneID:999")
    second = genome.Locus("second", "REF00002.1", 501, 1500, "db_xref", "GeneID:999")
    monkeypatch.setattr(genome, "_gene_loci", lambda *args: [first, second])
    fetch = genome.fetch_gb_text
    def get(acc, **kw):
        text, region = fetch(acc, **kw)
        if acc == second.accession:
            rec = genome.parse_gb(text, region)
            from Bio.Seq import Seq
            s = str(rec.seq)
            rec.seq = Seq(s[:650] + ("A" if s[650] != "A" else "T") + s[651:])
            text = rec.format("genbank").replace("REF00001", "REF00002")
            if "REGION:" not in text:
                text = text.replace("ACCESSION   REF00002", "ACCESSION   REF00002 REGION: 1..2000")
        return text, region
    monkeypatch.setattr(genome, "fetch_gb_text", get)
    r = pipeline.annotate_sequence(seq, cfg, hits=[BlastHit("short", "TEF1")])
    assert any(i.code == "near_tied_loci" for i in r.issues)
