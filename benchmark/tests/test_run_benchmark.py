import io
import json

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from benchmark.common import ManifestRow
from benchmark.fetch_data import save_hits
from benchmark.run_benchmark import (
    CacheMissError,
    NotFrozenError,
    check_frozen,
    offline_fetch,
    run_one,
    run_set,
)
from fungal_annot.core.blast_runner import BlastHit
from fungal_annot.core.gb_fetcher import GbFetchError
from fungal_annot.services.pipeline import PipelineConfig


def _query_record(ref_record_seq, acc="QRY00001.1", organism="Fusarium referenceus"):
    seq_full, _ = ref_record_seq
    rec = SeqRecord(Seq(seq_full[150:1450]), id=acc, name=acc)
    rec.annotations["organism"] = organism
    return rec


def _manifest_row(acc="QRY00001.1", marker="tef1", set_name="dev", species="Fusarium referenceus"):
    return ManifestRow(
        accession=acc,
        marker=marker,
        set=set_name,
        species=species,
        genus=species.split()[0],
        phylum="Ascomycota",
        order="Hypocreales",
        length=1300,
        title=f"{species} {marker} partial cds",
        seed=1,
        selected_at="2026-12-08T00:00:00Z",
    )


def _fake_git(dirty: bool, tag: str | None):
    def git_fn(args):
        if args[:2] == ["status", "--porcelain"]:
            return " M foo.py\n" if dirty else ""
        if args[:2] == ["describe", "--exact-match"]:
            if tag is None:
                raise RuntimeError("no tag")
            return tag
        if args[:2] == ["rev-parse", "HEAD"]:
            return "abc1234deadbeef"
        raise AssertionError(f"unexpected git args: {args}")

    return git_fn


def test_check_frozen_ignores_benchmark_results_in_real_git_repo(tmp_path, monkeypatch):
    import subprocess

    def g(*args):
        return subprocess.check_output(["git", *args], cwd=tmp_path, text=True).strip()

    g("init")
    g("config", "user.email", "t@example.com")
    g("config", "user.name", "Test")
    (tmp_path / "code.py").write_text("x = 1\n", encoding="utf-8")
    g("add", "code.py")
    g("commit", "-m", "init")
    g("tag", "v1.0")

    monkeypatch.chdir(tmp_path)
    (tmp_path / "benchmark" / "results" / "test").mkdir(parents=True)
    (tmp_path / "benchmark" / "results" / "test" / "runs.jsonl").write_text("{}\n", encoding="utf-8")
    info = check_frozen("test")
    assert info.frozen is True and info.dirty is False and info.tag == "v1.0"

    (tmp_path / "code.py").write_text("x = 2\n", encoding="utf-8")
    with pytest.raises(NotFrozenError):
        check_frozen("test")


def test_check_frozen_outside_git_repo_allows_dev_and_force(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    dev_info = check_frozen("dev")
    assert dev_info.commit == "" and dev_info.frozen is False
    with pytest.raises(NotFrozenError):
        check_frozen("test")
    forced = check_frozen("test", force=True)
    assert forced.commit == "" and forced.frozen is False


@pytest.mark.parametrize(
    "dirty,tag,force,raises",
    [
        (True, "v1", False, True),
        (False, None, False, True),
        (False, "v1", False, False),
        (True, None, True, False),
    ],
)
def test_test_set_requires_clean_tagged_tree(dirty, tag, force, raises):
    git_fn = _fake_git(dirty, tag)
    if raises:
        with pytest.raises(NotFrozenError):
            check_frozen("test", force=force, git=git_fn)
    else:
        info = check_frozen("test", force=force, git=git_fn)
        assert info.frozen is (not dirty and tag is not None)


def test_dev_set_never_blocked():
    info = check_frozen("dev", force=False, git=_fake_git(dirty=True, tag=None))
    assert info.frozen is False


def test_run_set_refuses_unfrozen_test_run_before_writing_anything(tmp_path, monkeypatch):
    out_dir = tmp_path / "results_test"
    monkeypatch.setattr("benchmark.run_benchmark._git", _fake_git(dirty=True, tag=None))
    with pytest.raises(NotFrozenError):
        run_set([_manifest_row(set_name="test")], "test", data_dir=tmp_path, out_dir=out_dir)
    assert not out_dir.exists()


def test_run_one_species_scenario_uses_other_species_reference(tmp_path, ref_record_seq):
    rec = _query_record(ref_record_seq)
    row = _manifest_row()
    hits = [BlastHit("REF00001.1", "Fusarium referenceus isolate REF001 tef1", pident=99.0, qcovs=100.0, subject_len=2000)]
    cfg = PipelineConfig(email="", identity_threshold=97.0)
    called = []

    def fail_if_called(*a, **kw):
        called.append(True)
        raise AssertionError("pipeline should not be called")

    res = run_one(
        row,
        rec,
        hits,
        "species",
        cfg,
        fetch=fail_if_called,
        refs_used_dir=tmp_path / "refs_used",
    )
    assert res["no_reference"] is True
    assert res["status"] is None
    assert not called


def test_run_one_self_scenario_never_uses_own_accession(tmp_path, ref_record_seq, ref_gb_text):
    rec = _query_record(ref_record_seq, acc="REF00001.1")
    row = _manifest_row(acc="REF00001.1")
    hits = [
        BlastHit("REF00001.1", "Fusarium referenceus isolate REF001 tef1", pident=99.0, qcovs=100.0, subject_len=2000),
        BlastHit("REF00002.1", "Fusarium solani isolate REF002 tef1", pident=98.0, qcovs=100.0, subject_len=2000),
    ]
    cfg = PipelineConfig(email="", identity_threshold=97.0)
    fetched = []

    def fake_fetch(acc, **kw):
        fetched.append(acc)
        return ref_gb_text, "full"

    res = run_one(
        row,
        rec,
        hits,
        "self",
        cfg,
        fetch=fake_fetch,
        refs_used_dir=tmp_path / "refs_used",
    )
    assert fetched == ["REF00002.1"]
    assert res["reference"] == "REF00002.1"


def test_run_one_records_reference_and_saves_only_chosen_reference_text(
    tmp_path, ref_record_seq, ref_gb_text
):
    rec = _query_record(ref_record_seq)
    row = _manifest_row()
    # First hit has no annotation (source only); second hit has full CDS annotation
    unannot = SeqIO.read(io.StringIO(ref_gb_text), "genbank")
    unannot.features = [f for f in unannot.features if f.type == "source"]
    buf = io.StringIO()
    SeqIO.write(unannot, buf, "genbank")
    unannot_text = buf.getvalue()

    hits = [
        BlastHit("UNANNOT1.1", "Fusarium solani isolate U1 tef1", pident=99.8, qcovs=100.0, subject_len=2000),
        BlastHit("REF00001.1", "Fusarium solani isolate REF001 tef1", pident=99.5, qcovs=100.0, subject_len=2000),
    ]
    cfg = PipelineConfig(email="", identity_threshold=97.0)
    refs_used = tmp_path / "refs_used"

    def fake_fetch(acc, **kw):
        return (unannot_text if acc == "UNANNOT1.1" else ref_gb_text), "full"

    out = run_one(
        row,
        rec,
        hits,
        "species",
        cfg,
        fetch=fake_fetch,
        refs_used_dir=refs_used,
    )
    assert out["reference"] == "REF00001.1"
    assert out["nt_identity"] > 0.99
    assert out["reference_file"] == "refs_used/REF00001.1__full.gb"
    assert (refs_used / "REF00001.1__full.gb").read_text(encoding="utf-8") == ref_gb_text
    assert not (refs_used / "UNANNOT1.1__full.gb").exists()


def test_diagnostic_run_sets_threshold_zero_and_default_97(tmp_path, ref_record_seq, ref_gb_text, monkeypatch):
    rec = _query_record(ref_record_seq)
    row = _manifest_row()
    hits = [BlastHit("REF00001.1", "Fusarium solani tef1", pident=99.0, qcovs=100.0, subject_len=2000)]

    data_dir = tmp_path / "data"
    (data_dir / "queries").mkdir(parents=True)
    (data_dir / "blast").mkdir(parents=True)
    (data_dir / "refs").mkdir(parents=True)
    q_rec = SeqRecord(rec.seq, id="QRY00001.1", name="QRY00001")
    q_rec.annotations["molecule_type"] = "DNA"
    q_rec.annotations["organism"] = "Fusarium referenceus"
    q_rec.features = [SeqFeature(SimpleLocation(0, len(q_rec.seq)), type="source")]
    buf = io.StringIO()
    SeqIO.write(q_rec, buf, "genbank")
    (data_dir / "queries" / "QRY00001_1_full.gb").write_text(buf.getvalue(), encoding="utf-8")
    (data_dir / "refs" / "REF00001_1_full.gb").write_text(ref_gb_text, encoding="utf-8")
    save_hits(data_dir / "blast" / "QRY00001.1.json", hits)

    seen_thresholds = []
    from fungal_annot.services import pipeline as pl

    orig_annotate = pl.annotate_sequence

    def spy_annotate(seq_input, cfg, **kw):
        seen_thresholds.append(cfg.identity_threshold)
        return orig_annotate(seq_input, cfg, **kw)

    monkeypatch.setattr("benchmark.run_benchmark.annotate_sequence", spy_annotate)
    monkeypatch.setattr("benchmark.run_benchmark._git", _fake_git(dirty=True, tag=None))

    out_dir = tmp_path / "results"
    p_def = run_set([row], "dev", diagnostic=False, data_dir=data_dir, out_dir=out_dir)
    p_diag = run_set([row], "dev", diagnostic=True, data_dir=data_dir, out_dir=out_dir)
    assert p_def.name == "runs.jsonl" and p_diag.name == "runs_diagnostic.jsonl"
    assert (out_dir / "meta.json").exists() and (out_dir / "meta_diagnostic.json").exists()
    assert json.loads((out_dir / "meta.json").read_text())["diagnostic"] is False
    assert json.loads((out_dir / "meta_diagnostic.json").read_text())["diagnostic"] is True
    assert seen_thresholds == [97.0, 97.0, 0.0, 0.0]


def test_cache_miss_aborts_instead_of_becoming_a_red_result(tmp_path, ref_record_seq):
    rec = _query_record(ref_record_seq)
    row = _manifest_row()
    hits = [BlastHit("REF00001.1", "Fusarium solani tef1", pident=99.0, qcovs=100.0, subject_len=2000)]
    cfg = PipelineConfig(email="", identity_threshold=97.0)

    def raises_gb(*a, **kw):
        raise GbFetchError("missing cache")

    with pytest.raises(CacheMissError):
        run_one(
            row,
            rec,
            hits,
            "species",
            cfg,
            fetch=offline_fetch(real=raises_gb),
            refs_used_dir=tmp_path / "refs_used",
        )


def test_empty_blast_hits_give_no_reference(tmp_path, ref_record_seq):
    rec = _query_record(ref_record_seq)
    row = _manifest_row()
    cfg = PipelineConfig(email="", identity_threshold=97.0)
    res = run_one(
        row,
        rec,
        [],
        "self",
        cfg,
        fetch=lambda *a, **kw: ("", "full"),
        refs_used_dir=tmp_path / "refs_used",
    )
    assert res["no_reference"] is True
    assert res["status"] is None


def test_run_set_output_is_byte_identical_on_rerun(tmp_path, ref_record_seq, ref_gb_text, monkeypatch):
    rec = _query_record(ref_record_seq)
    row = _manifest_row()
    hits = [BlastHit("REF00001.1", "Fusarium solani tef1", pident=99.0, qcovs=100.0, subject_len=2000)]

    data_dir = tmp_path / "data"
    (data_dir / "queries").mkdir(parents=True)
    (data_dir / "blast").mkdir(parents=True)
    (data_dir / "refs").mkdir(parents=True)
    q_rec = SeqRecord(rec.seq, id="QRY00001.1", name="QRY00001")
    q_rec.annotations["molecule_type"] = "DNA"
    q_rec.annotations["organism"] = "Fusarium referenceus"
    q_rec.features = [SeqFeature(SimpleLocation(0, len(q_rec.seq)), type="source")]
    buf = io.StringIO()
    SeqIO.write(q_rec, buf, "genbank")
    (data_dir / "queries" / "QRY00001_1_full.gb").write_text(buf.getvalue(), encoding="utf-8")
    (data_dir / "refs" / "REF00001_1_full.gb").write_text(ref_gb_text, encoding="utf-8")
    save_hits(data_dir / "blast" / "QRY00001.1.json", hits)

    monkeypatch.setattr("benchmark.run_benchmark._git", _fake_git(dirty=True, tag=None))
    out1 = tmp_path / "out1"
    out2 = tmp_path / "out2"
    b1 = run_set([row], "dev", data_dir=data_dir, out_dir=out1).read_bytes()
    b2 = run_set([row], "dev", data_dir=data_dir, out_dir=out2).read_bytes()
    assert b1 == b2
