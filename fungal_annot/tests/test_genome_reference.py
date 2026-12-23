"""Offline regression tests for genome-assisted annotation."""
import io
import json
from urllib.parse import parse_qsl, urlsplit

import pytest
from Bio import SeqIO

from fungal_annot.core import genome_reference as genome
from fungal_annot.core.models import BlastHit
from fungal_annot.services import pipeline
from fungal_annot.ui.pages.page_import import parse_pasted_input


@pytest.fixture
def case(monkeypatch, ref_gb_text):
    rec = genome.parse_gb(ref_gb_text)
    seq = parse_pasted_input(f">q [organism=Fusarium referenceus]\n{rec.seq[200:1149]}")[0]
    short = rec[0:600]
    short.annotations.update(molecule_type="DNA", organism="Fusarium referenceus")
    out = io.StringIO()
    SeqIO.write(short, out, "genbank")
    monkeypatch.setattr(pipeline, "fetch_gb_text", lambda *a, **kw: (out.getvalue(), "full"))
    data = {"name": "TEF1", "organism": {"scientificname": "Fusarium referenceus strain A"},
            "genomicinfo": [{"chraccver": rec.id, "chrstart": 1499, "chrstop": 500}]}
    calls = []

    def request(endpoint, **params):
        calls.append(endpoint)
        if endpoint == "esearch":
            assert '"Fusarium referenceus"[Organism]' in params["term"]
            return {"esearchresult": {"idlist": ["999"]}}
        return {"result": {"999": data}}

    def fetch(acc, **kw):
        assert kw["window"] == (501, 1500)
        return ref_gb_text.replace("ACCESSION   REF00001", "ACCESSION   REF00001 REGION: 1..2000"), "1..2000"

    def respond(url, timeout):
        parts = urlsplit(url)
        endpoint = parts.path.split("/")[-1].split(".")[0]
        return io.BytesIO(json.dumps(request(endpoint, **dict(parse_qsl(parts.query)))).encode())

    monkeypatch.setattr(genome, "urlopen", respond)
    monkeypatch.setattr(genome._THROTTLE, "wait", lambda: None)
    monkeypatch.setattr(genome, "fetch_gb_text", fetch)
    return seq, pipeline.PipelineConfig(email="test@example.invalid"), calls, data


def run(seq, cfg):
    return pipeline.annotate_sequence(seq, cfg, hits=[BlastHit("SHORT", "TEF1", qcovs=50)])


def test_partial_hits_go_directly_to_genome(case, monkeypatch, window):
    seq, cfg, calls, _ = case
    hits = [BlastHit(str(i), "TEF1", qcovs=c) for i, c in enumerate([98.2, 98.5, 99.999])]
    monkeypatch.setattr(pipeline, "fetch_gb_text", lambda *a, **kw: pytest.fail("partial hit fetched"))
    window.settings["email"] = cfg.email
    window.add_sequence(seq)
    window.hits[seq.seq_id] = hits
    page = window.page_reference
    page.refresh()
    assert not window.selected_refs[seq.seq_id] and page.b_annotate.isEnabled()
    assert not any(cb.isChecked() for cb in page.hit_table._checks)
    assert "Recommended" not in page.hit_table.item(0, 0).toolTip()
    assert page.hit_table.item(2, 3).text() == "<100"
    assert "genome" in page.coverage_note.text()
    jobs = []
    monkeypatch.setattr(window.annotate_queue, "submit", jobs.append)
    window.start_annotation()
    window._annotate_pending = 0  # intercepted jobs never signal completion
    assert len(jobs) == 1 and jobs[0].cfg.genome_only
    res = pipeline.annotate_sequence(seq, jobs[0].cfg, hits=jobs[0].hits)
    assert res.provenance.source == "genome" and res.status == "yellow"
    assert calls == ["esearch", "esummary"]
    monkeypatch.setattr(pipeline, "run_blast", lambda *a, **kw: hits)
    assert pipeline.annotate_sequence(seq, cfg).provenance.source == "genome"


def test_mixed_coverage_defaults(window, case):
    seq, *_ = case
    window.add_sequence(seq)
    window.hits[seq.seq_id] = [BlastHit("PART", "TEF1", qcovs=99.95),
                               BlastHit("LOW", "uncultured", qcovs=100),
                               BlastHit("FULL", "TEF1", qcovs=100)]
    page = window.page_reference
    page.refresh()
    assert window.selected_refs[seq.seq_id] == ["FULL"]
    assert "Recommended" in page.hit_table.item(2, 0).toolTip()
    assert [cb.isChecked() for cb in page.hit_table._checks] == [False, False, True]


def test_success(case):
    seq, cfg, calls, _ = case
    res = run(seq, cfg)
    assert calls == ["esearch", "esummary"]
    assert res.provenance.source == "genome" and res.provenance.qcovs is None
    assert res.provenance.region == "1..2000"
    assert res.status == "yellow" and res.gene_type == "tef1"
    assert [f.ftype for f in res.features] == ["CDS"]  # unrelated gene lacks matching GeneID
    assert "GeneID:999" in res.report_row()["issues"]
    assert "genome_fallback" in [i.code for i in res.detail.base_issues]


def test_inferred_species_requires_review(case):
    seq, cfg, _, _ = case
    seq.source_qualifiers.clear()
    res = run(seq, cfg)
    assert res.features and res.status == "red"
    assert any(i.code == "species_inferred" for i in res.issues)


def test_identity_gate(case):
    seq, cfg, _, _ = case
    seq.seq = seq.seq[:100] + ("A" if seq.seq[100] != "A" else "C") + seq.seq[101:]
    cfg.identity_threshold = 100
    res = run(seq, cfg)
    assert res.status == "red" and any(i.code == "low_identity" for i in res.issues)


@pytest.mark.parametrize("reason", ["species", "ambiguous", "network", "no_match", "conflict"])
def test_reject(case, reason, monkeypatch):
    seq, cfg, calls, data = case
    if reason == "species":
        data["organism"]["scientificname"] = "Fusarium other"
    elif reason == "ambiguous":
        data["genomicinfo"] *= 2
    elif reason == "network":
        def unavailable(*args, **kwargs):
            raise TimeoutError
        monkeypatch.setattr(genome, "urlopen", unavailable)
    elif reason == "no_match":
        data["name"] = "unrelated"
    else:
        cfg.organism_filter = "Fusarium other"
    res = run(seq, cfg)
    assert not res.features and res.status == "red"
    assert "shorter" in res.issues[-1].message and "Genome lookup" in res.issues[-1].message


def test_no_lookup_when_full_or_offline(case, ref_gb_text, monkeypatch):
    seq, cfg, calls, _ = case
    short, _ = pipeline.fetch_gb_text("SHORT")
    local = pipeline.annotate_sequence(seq, cfg, reference_gb_text=short)
    assert local.status == "red" and local.provenance.source == "local-gb"
    cfg.online = False
    assert run(seq, cfg).status == "red"
    cfg.online = True
    monkeypatch.setattr(pipeline, "fetch_gb_text", lambda *a, **kw: (ref_gb_text, "full"))
    assert run(seq, cfg).provenance.source == "blast"
    assert not calls


def test_unaligned_end_and_reverse_strand(case, ref_gb_text, monkeypatch):
    seq, cfg, _, _ = case
    rec = genome.parse_gb(ref_gb_text)
    seq.seq = str(rec.seq[240:980].reverse_complement())
    rec.seq = rec.seq[:850] + "N" * 1150
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    monkeypatch.setattr(pipeline, "fetch_gb_text", lambda *a, **kw: (buf.getvalue(), "full"))
    res = pipeline.annotate_sequence(seq, cfg, reference_accession="REF00001.1")
    assert res.provenance.source == "genome" and res.provenance.orientation == "reverse"
    assert res.features[0].strand == -1
    assert res.tbl_text.splitlines()[1:3] == ["<740\t381\tCDS", "280\t>1"]


def test_fallback_only_after_regular_candidates(case, ref_gb_text, monkeypatch):
    seq, cfg, calls, _ = case
    short, _ = pipeline.fetch_gb_text("SHORT")
    monkeypatch.setattr(pipeline, "fetch_gb_text",
                        lambda acc, **kw: (short if acc == "SHORT" else ref_gb_text, "full"))
    hits = [BlastHit("SHORT", "TEF1"), BlastHit("FULL", "TEF1")]
    res = pipeline.annotate_sequence(seq, cfg, hits=hits)
    assert res.provenance.reference == "FULL" and not calls


def test_histone_three_alias():
    from fungal_annot.core.presets import detect_from_titles
    assert detect_from_titles(["isolate Q histone 3, partial cds"]).name == "his3"
    assert detect_from_titles(["histone 30"]) is None


@pytest.mark.parametrize("source", ["Protein", "Assembly"])
def test_non_gene_fallback(case, monkeypatch, ref_gb_text, source):
    import gzip
    from Bio.Seq import Seq
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio.SeqRecord import SeqRecord

    seq, cfg, _, _ = case
    protein = SeqRecord(Seq("M" * 60), id="AAA12345.1", description="histone 3 [Fusarium referenceus]")
    protein.annotations.update(organism="Fusarium referenceus", molecule_type="protein")
    protein.features = [SeqFeature(SimpleLocation(0, 60), type="CDS", qualifiers={
        "coded_by": ["complement(join(ABCD01000001.1:201..600,ABCD01000001.1:701..1149))"]})]
    gp = io.StringIO()
    SeqIO.write(protein, gp, "genbank")
    stages = []

    def request(endpoint, cfg, db="gene", **params):
        if endpoint == "esearch":
            stages.append(db)
            ids = [] if db == "gene" or (db == "protein" and source == "Assembly") else ["2"]
            return {"esearchresult": {"idlist": ids}}
        if db == "protein":
            return gp.getvalue()
        return {"result": {"2": {"speciesname": "Fusarium referenceus", "assemblyaccession": "GCA_000123456.1",
                "propertylist": ["has_annotation"],
                "ftppath_genbank": "ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/123/456/GCA_000123456.1_Test"}}}

    def download(url, timeout):
        assert url.endswith("GCA_000123456.1_Test_genomic.gff.gz")
        rows = [f"ABCD01000001.1\t.\tCDS\t{s}\t{e}\t.\t-\t0\tID=cds1;product=histone%203;protein_id=AAA12345.1"
                for s, e in [(701, 1149), (201, 600)]]
        return io.BytesIO(gzip.compress("\n".join(rows).encode()))

    def fetch(acc, **kw):
        assert acc == "ABCD01000001.1" and kw["window"] == (201, 1149)
        text = ref_gb_text.replace("REF00001", "ABCD01000001").replace("NP_999.1", "AAA12345.1")
        text = text.replace("ACCESSION   ABCD01000001", "ACCESSION   ABCD01000001 REGION: 1..2000")
        return text.replace("translation elongation factor 1-alpha", "histone 3"), "1..2000"

    monkeypatch.setattr(genome, "_request", request)
    monkeypatch.setattr(genome, "urlopen", download)
    monkeypatch.setattr(genome, "fetch_gb_text", fetch)
    for _ in range(2):
        res = pipeline.annotate_sequence(seq, cfg, hits=[BlastHit("SHORT", "histone 3")])
        assert res.provenance.source == "genome" and res.gene_type == "his3", res.issues
        assert source in res.report_row()["issues"] and res.status == "yellow"
    assert stages == (["gene", "protein"] if source == "Protein" else ["gene", "protein", "assembly"])


def test_same_protein_and_assembly_locus_is_not_retried(case, monkeypatch):
    seq, cfg, _, _ = case
    first = genome.Locus("Protein NP_999.1", "REF00001.1", 201, 1149, "protein_id", "NP_999.1")
    second = genome.Locus("Assembly test", "REF00001.1", 201, 1149, "protein_id", "NP_999.1")
    monkeypatch.setattr(genome, "_gene_loci", lambda *a: [])
    monkeypatch.setattr(genome, "_protein_loci", lambda *a: [first])
    monkeypatch.setattr(genome, "_assembly_loci", lambda *a: [second])
    fetch = genome.fetch_gb_text
    seen = []

    def counted(acc, **kw):
        seen.append(acc)
        return fetch(acc, window=(501, 1500))

    monkeypatch.setattr(genome, "fetch_gb_text", counted)
    seq.seq = "N" * 15 + seq.seq
    res = run(seq, cfg)
    assert res.status == "red" and not res.features
    assert "same locus as Protein" in res.issues[-1].message and len(seen) == 1


def test_his3_requires_histone_product(case):
    seq, cfg, _, _ = case
    seq.gene_type = "his3"
    res = run(seq, cfg)
    assert not res.features and res.status == "red"
