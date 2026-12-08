import csv
import io
import json
import random

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from benchmark.compare import COMPARISON_COLUMNS, translate_feature
from benchmark.inject_defects import (
    cds_host_positions,
    inject_donor,
    inject_frameshift,
    inject_junk,
    inject_stop,
    run_defects,
    start_rows,
)
from fungal_annot.core.align_mapper import revcomp
from fungal_annot.core.models import Feature, FeaturePart


def test_cds_host_positions_plus_and_minus():
    f = Feature("CDS", 1, [FeaturePart(201, 600), FeaturePart(701, 1149)])
    p = cds_host_positions(f)
    assert len(p) == 849 and p[0] == 201 and p[399] == 600 and p[400] == 701
    m = Feature("CDS", -1, f.parts)
    q = cds_host_positions(m)
    assert q[0] == 1149 and q[-1] == 201 and q == sorted(q, reverse=True)


def test_frameshift_changes_length_by_one_inside_the_safe_interior(ref_record_seq):
    seq, _ = ref_record_seq
    f = Feature("CDS", 1, [FeaturePart(201, 600), FeaturePart(701, 1149)])
    p = cds_host_positions(f)
    new, info = inject_frameshift(seq, f, random.Random(1))
    assert abs(len(new) - len(seq)) == 1 and info["position"] in p[30:-30]


def test_frameshift_avoids_internal_exon_boundaries_and_short_cds(ref_record_seq):
    seq, _ = ref_record_seq
    f = Feature("CDS", 1, [FeaturePart(201, 600), FeaturePart(701, 1149)])
    forbidden = set(range(586, 601)) | set(range(701, 716))
    for seed in range(30):
        _, info = inject_frameshift(seq, f, random.Random(seed))
        assert info["position"] not in forbidden

    short_f = Feature("CDS", 1, [FeaturePart(201, 250)])
    assert inject_frameshift(seq, short_f, random.Random(1)) is None


@pytest.mark.parametrize("defect_fn", [inject_frameshift, inject_stop, inject_donor])
def test_coding_and_splice_defects_return_none_for_rrna(defect_fn, ref_record_seq):
    seq, _ = ref_record_seq
    rrna = Feature("rRNA", 1, [FeaturePart(100, 900, True, True)])
    if defect_fn is inject_donor:
        assert defect_fn(seq, rrna) is None
    else:
        assert defect_fn(seq, rrna, random.Random(1)) is None


@pytest.mark.parametrize("strand", [1, -1])
def test_stop_creates_exactly_one_internal_stop_and_changes_only_three_bases(strand, ref_record_seq):
    seq, _ = ref_record_seq
    f = Feature("CDS", strand, [FeaturePart(201, 600), FeaturePart(701, 1149)])
    if strand < 0:
        # Build a valid minus-strand coding sequence by placing revcomp(seq) at the same coordinates
        seq = revcomp(seq)
        L = len(seq)
        f = Feature(
            "CDS",
            -1,
            [FeaturePart(L + 1 - 1149, L + 1 - 701), FeaturePart(L + 1 - 600, L + 1 - 201)],
        )
    new_seq, info = inject_stop(seq, f, random.Random(1))
    assert sum(a != b for a, b in zip(seq, new_seq)) <= 3
    prot = translate_feature(new_seq, f)
    core = prot[:-1] if prot.endswith("*") else prot
    assert core.count("*") == 1
    assert info["codon_start"] == 1


def test_stop_respects_nonzero_codon_start_phase():
    # Leading 'A' before 30 codons of 'GCC' + 'TAA' -> codon_start=2
    coding = "A" + ("GCC" * 30) + "TAA"
    seq = "T" * 100 + coding + "T" * 100
    f = Feature("CDS", 1, [FeaturePart(101, 100 + len(coding))], qualifiers={"codon_start": ["2"]})
    new_seq, info = inject_stop(seq, f, random.Random(1))
    assert info["codon_start"] == 2
    prot = translate_feature(new_seq, f)
    core = prot[:-1] if prot.endswith("*") else prot
    assert core.count("*") == 1


@pytest.mark.parametrize("strand", [1, -1])
def test_donor_dinucleotide_reads_CC_in_reading_order(strand, ref_record_seq):
    seq, _ = ref_record_seq
    f = Feature("CDS", strand, [FeaturePart(201, 600), FeaturePart(701, 1149)])
    new_seq, _ = inject_donor(seq, f)
    intron = new_seq[600:700]
    if strand < 0:
        intron = revcomp(intron)
    assert intron[:2] == "CC"


def test_donor_is_none_for_single_exon_feature(ref_record_seq):
    seq, _ = ref_record_seq
    f = Feature("CDS", 1, [FeaturePart(201, 600)])
    assert inject_donor(seq, f) is None


def test_junk_is_added_on_the_requested_end_and_is_reproducible(ref_record_seq):
    seq, _ = ref_record_seq
    s1, info1 = inject_junk(seq, "5p", random.Random(7), n=15)
    s2, _ = inject_junk(seq, "5p", random.Random(7), n=15)
    s3, info3 = inject_junk(seq, "3p", random.Random(7), n=15)
    assert s1 == s2 and len(s1) == len(seq) + 15 and s1.endswith(seq) and info1 == {"end": "5p", "n": 15}
    assert len(s3) == len(seq) + 15 and s3.startswith(seq) and info3 == {"end": "3p", "n": 15}


def test_start_rows_keeps_only_strict_green_species_default_rows():
    base = {k: "" for k in COMPARISON_COLUMNS}
    keep = {**base, "accession": "A1", "scenario": "species", "diagnostic": False, "strict": True, "status": "green"}
    keep_str = {**base, "accession": "A2", "scenario": "species", "diagnostic": "False", "strict": "True", "status": "green"}
    drop_diag = {**keep, "accession": "A3", "diagnostic": True}
    drop_self = {**keep, "accession": "A4", "scenario": "self"}
    drop_yellow = {**keep, "accession": "A5", "status": "yellow"}
    drop_wrong = {**keep, "accession": "A6", "strict": False}
    got = start_rows([keep, keep_str, drop_diag, drop_self, drop_yellow, drop_wrong])
    assert [r["accession"] for r in got] == ["A1", "A2"]


def test_run_defects_end_to_end_detects_donor_and_junk(tmp_path, ref_record_seq, ref_gb_text):
    seq_full, _ = ref_record_seq
    q_seq = seq_full[150:1450]
    rec = SeqRecord(Seq(q_seq), id="QRY00001.1", name="QRY00001")
    rec.annotations["molecule_type"] = "DNA"
    rec.annotations["organism"] = "Fusarium referenceus"
    rec.features = [
        SeqFeature(SimpleLocation(0, len(q_seq)), type="source"),
        SeqFeature(
            CompoundLocation([SimpleLocation(50, 450, strand=1), SimpleLocation(550, 999, strand=1)]),
            type="CDS",
            qualifiers={"codon_start": ["1"]},
        ),
    ]
    data_dir = tmp_path / "data"
    (data_dir / "queries").mkdir(parents=True)
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    (data_dir / "queries" / "QRY00001_1_full.gb").write_text(buf.getvalue(), encoding="utf-8")

    # Also add an LSU rRNA record to verify not_applicable_to_rRNA and junk-only
    lsu_rec = SeqRecord(Seq(q_seq[:800]), id="LSU00001.1", name="LSU00001")
    lsu_rec.annotations["molecule_type"] = "DNA"
    lsu_rec.annotations["organism"] = "Fusarium referenceus"
    lsu_rec.features = [
        SeqFeature(SimpleLocation(0, 800), type="source"),
        SeqFeature(SimpleLocation(0, 800, strand=1), type="rRNA", qualifiers={"product": ["28S rRNA"]}),
    ]
    buf2 = io.StringIO()
    SeqIO.write(lsu_rec, buf2, "genbank")
    (data_dir / "queries" / "LSU00001_1_full.gb").write_text(buf2.getvalue(), encoding="utf-8")

    out_dir = tmp_path / "results" / "dev"
    (out_dir / "refs_used").mkdir(parents=True)
    (out_dir / "refs_used" / "REF00001.1__full.gb").write_text(ref_gb_text, encoding="utf-8")

    runs = [
        {
            "accession": "QRY00001.1",
            "marker": "tef1",
            "set": "dev",
            "scenario": "species",
            "diagnostic": False,
            "reference_file": "refs_used/REF00001.1__full.gb",
        },
        {
            "accession": "LSU00001.1",
            "marker": "LSU",
            "set": "dev",
            "scenario": "species",
            "diagnostic": False,
            "reference_file": "refs_used/REF00001.1__full.gb",
        },
    ]
    (out_dir / "runs.jsonl").write_text("\n".join(json.dumps(r) for r in runs) + "\n", encoding="utf-8")

    comp_rows = [
        {
            **{k: "" for k in COMPARISON_COLUMNS},
            "accession": "QRY00001.1",
            "marker": "tef1",
            "set": "dev",
            "scenario": "species",
            "diagnostic": False,
            "status": "green",
            "strict": True,
        },
        {
            **{k: "" for k in COMPARISON_COLUMNS},
            "accession": "LSU00001.1",
            "marker": "LSU",
            "set": "dev",
            "scenario": "species",
            "diagnostic": False,
            "status": "green",
            "strict": True,
        },
    ]
    with (out_dir / "comparison.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=COMPARISON_COLUMNS)
        w.writeheader()
        w.writerows(comp_rows)

    defects_csv = run_defects("dev", seed=1, data_dir=data_dir, out_dir=out_dir)
    with defects_csv.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))

    by_key = {(r["accession"], r["defect"]): r for r in rows}
    assert by_key[("QRY00001.1", "donor")]["detected"] == "True"
    assert by_key[("QRY00001.1", "stop")]["detected"] == "True"
    assert by_key[("QRY00001.1", "junk")]["detected"] == "True"
    assert by_key[("QRY00001.1", "junk")]["status"] == "red"
    assert by_key[("LSU00001.1", "frameshift")]["applied"] == "False"
    assert by_key[("LSU00001.1", "frameshift")]["info"] == "not_applicable_to_rRNA"
    assert by_key[("LSU00001.1", "junk")]["applied"] == "True"
    assert by_key[("LSU00001.1", "junk")]["status"] == "red"
