import csv
import json

from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from benchmark.common import ManifestRow, write_manifest
from benchmark.compare import (
    COMPARISON_COLUMNS,
    compare_feature,
    compare_run,
    format_coords,
    main,
    translate_feature,
    write_disagreements,
    write_view,
)
from fungal_annot.core.models import Feature, FeaturePart
from fungal_annot.services.project_store import _feature_to_dict


def _cds(parts, strand=1, cs="1"):
    return Feature("CDS", strand, parts, qualifiers={"codon_start": [cs]})


def test_identical_is_strict_and_all_boundaries_in_bin_0():
    truth = _cds([FeaturePart(1, 300, True, False), FeaturePart(400, 700, False, True)], cs="2")
    tool = _cds([FeaturePart(1, 300, True, False), FeaturePart(400, 700, False, True)], cs="2")
    c = compare_feature([tool], truth)
    assert c.outcome == "ok"
    assert c.strict is True and c.tolerant is True and c.coords_exact_match is True
    assert c.strand_agree is True and c.partial_agree is True and c.codon_start_agree is True
    assert c.bins == {"0": 4, "1-3": 0, "4-10": 0, ">10": 0}
    assert c.n_extra == 0


def test_shift_of_2_is_tolerant_not_strict_and_shift_of_5_is_neither():
    truth = _cds([FeaturePart(1, 300), FeaturePart(400, 700)])
    tool2 = _cds([FeaturePart(1, 302), FeaturePart(400, 700)])
    c = compare_feature([tool2], truth)
    assert (c.strict, c.tolerant, c.bins["1-3"]) == (False, True, 1)

    tool5 = _cds([FeaturePart(1, 305), FeaturePart(400, 700)])
    c5 = compare_feature([tool5], truth)
    assert c5.strict is False and c5.tolerant is False and c5.bins["4-10"] == 1


def test_partial_flag_or_codon_start_difference_breaks_strict_only():
    truth = _cds([FeaturePart(1, 300, True, False)], cs="1")
    tool_p = _cds([FeaturePart(1, 300, False, False)], cs="1")
    cp = compare_feature([tool_p], truth)
    assert cp.strict is False and cp.tolerant is True and cp.coords_exact_match is True and cp.partial_agree is False

    tool_cs = _cds([FeaturePart(1, 300, True, False)], cs="2")
    ccs = compare_feature([tool_cs], truth)
    assert ccs.strict is False and ccs.tolerant is True and ccs.codon_start_agree is False


def test_different_part_count_is_structural():
    truth = _cds([FeaturePart(1, 300), FeaturePart(400, 700)])
    tool = _cds([FeaturePart(1, 700)])
    c = compare_feature([tool], truth)
    assert c.outcome == "structural" and c.strict is False and c.tolerant is False


def test_no_tool_feature_of_that_type_is_no_output():
    truth = _cds([FeaturePart(1, 300)])
    gene = Feature("gene", 1, [FeaturePart(1, 300)])
    c = compare_feature([gene], truth)
    assert c.outcome == "no_output" and c.strict is False and c.n_extra == 0


def test_picks_the_tool_feature_with_largest_overlap_and_counts_extras():
    truth = _cds([FeaturePart(100, 500)])
    small = _cds([FeaturePart(100, 150)])
    big = _cds([FeaturePart(100, 500)])
    c = compare_feature([small, big], truth)
    assert c.strict is True and c.n_extra == 1


def test_minus_strand_features_compare_correctly():
    truth = _cds([FeaturePart(100, 400, False, True), FeaturePart(500, 800, True, False)], strand=-1, cs="2")
    tool = _cds([FeaturePart(100, 400, False, True), FeaturePart(500, 800, True, False)], strand=-1, cs="2")
    c = compare_feature([tool], truth)
    assert c.strict is True and c.strand_agree is True
    assert format_coords(truth) == "-(cs=2):100..>400,<500..800"

    wrong_strand = _cds([FeaturePart(100, 400, False, True), FeaturePart(500, 800, True, False)], strand=1, cs="2")
    cw = compare_feature([wrong_strand], truth)
    assert cw.strand_agree is False and cw.strict is False and cw.tolerant is False


def test_rrna_truth_has_no_codon_start_comparison():
    truth = Feature("rRNA", 1, [FeaturePart(1, 800, True, True)])
    tool = Feature("rRNA", 1, [FeaturePart(1, 800, True, True)])
    c = compare_feature([tool], truth)
    assert c.strict is True and c.codon_start_agree is None
    assert format_coords(truth) == "+:<1..>800"


def test_translate_feature_matches_for_equivalent_boundaries():
    # Equivalent splice-site ambiguity: shifting 'G' from end of exon 1 to start of exon 2
    seq = "A" * 200 + "ATGGCC" + "G" + "GT" + "A" * 10 + "AG" + "G" + "CCTAA" + "A" * 50
    f1 = _cds([FeaturePart(201, 207), FeaturePart(223, 227)])  # ATGGCC + G + CCTAA = ATGGCCGCCTAA
    f2 = _cds([FeaturePart(201, 206), FeaturePart(222, 227)])  # ATGGCC + G + CCTAA = ATGGCCGCCTAA
    assert translate_feature(seq, f1) == translate_feature(seq, f2) == "MAA*"


def test_regenerating_disagreements_keeps_verdicts_for_unchanged_rows(tmp_path):
    p = tmp_path / "disagreements.csv"
    base_item = {
        "accession": "ACC1.1",
        "marker": "tef1",
        "scenario": "species",
        "reference": "REF1.1",
        "tool_coords": "+(cs=1):<1..300",
        "truth_coords": "+(cs=1):1..300",
        "mismatch_type": "partial",
        "max_boundary_error": 0,
        "protein_identical": True,
        "view_file": "views/ACC1.1__species.txt",
    }
    write_disagreements(p, [base_item])
    with p.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    rows[0]["verdict"] = "equivalent"
    rows[0]["notes"] = "same repeat"
    with p.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Unchanged regeneration preserves verdict/notes
    write_disagreements(p, [base_item])
    with p.open("r", encoding="utf-8", newline="") as fh:
        rows2 = list(csv.DictReader(fh))
    assert rows2[0]["verdict"] == "equivalent" and rows2[0]["notes"] == "same repeat"

    # Changed codon_start clears verdict and marks [changed]
    write_disagreements(p, [{**base_item, "tool_coords": "+(cs=2):<1..300"}])
    with p.open("r", encoding="utf-8", newline="") as fh:
        rows3 = list(csv.DictReader(fh))
    assert rows3[0]["verdict"] == "" and rows3[0]["notes"].startswith("[changed]")

    # Changed partial flag only also clears verdict
    write_disagreements(p, [{**base_item, "tool_coords": "+(cs=1):1..300"}])
    with p.open("r", encoding="utf-8", newline="") as fh:
        rows4 = list(csv.DictReader(fh))
    assert rows4[0]["verdict"] == "" and rows4[0]["notes"].startswith("[changed]")


def test_write_view_lists_both_feature_sets_with_flanks(tmp_path, ref_record_seq):
    seq, _ = ref_record_seq
    truth = _cds([FeaturePart(201, 600), FeaturePart(701, 1149)])
    tool = _cds([FeaturePart(201, 602), FeaturePart(701, 1149)])
    vpath = tmp_path / "views" / "view.txt"
    write_view(vpath, seq, tool, truth, flank=20)
    txt = vpath.read_text(encoding="utf-8")
    assert "201..600" in txt and "201..602" in txt and "|" in txt


def test_compare_run_and_main_end_to_end(tmp_path, ref_record_seq):
    seq_full, _ = ref_record_seq
    q_seq = seq_full[150:1450]
    rec = SeqRecord(Seq(q_seq), id="QRY00001.1", name="QRY00001")
    rec.annotations["molecule_type"] = "DNA"
    rec.annotations["organism"] = "Fusarium referenceus"
    from Bio.SeqFeature import CompoundLocation

    rec.features = [
        SeqFeature(SimpleLocation(0, len(q_seq)), type="source"),
        SeqFeature(
            CompoundLocation([SimpleLocation(50, 450, strand=1), SimpleLocation(550, 999, strand=1)]),
            type="CDS",
            qualifiers={"codon_start": ["1"]},
        ),
    ]
    from Bio import SeqIO
    import io

    (tmp_path / "queries").mkdir()
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    (tmp_path / "queries" / "QRY00001_1_full.gb").write_text(buf.getvalue(), encoding="utf-8")

    row = ManifestRow(
        accession="QRY00001.1",
        marker="tef1",
        set="dev",
        species="Fusarium referenceus",
        genus="Fusarium",
        phylum="Ascomycota",
        order="Hypocreales",
        length=len(q_seq),
        title="t",
        seed=1,
        selected_at="2026-12-08T00:00:00Z",
    )
    write_manifest(tmp_path / "manifest.csv", [row])

    wrong_feat = _cds([FeaturePart(51, 452), FeaturePart(551, 999)])
    run_def = {
        "accession": "QRY00001.1",
        "marker": "tef1",
        "set": "dev",
        "scenario": "species",
        "diagnostic": False,
        "status": "green",
        "issues": [],
        "no_reference": False,
        "reference": "REF00001.1",
        "region": "full",
        "reference_file": "refs_used/REF00001.1__full.gb",
        "pident": 99.0,
        "qcovs": 100.0,
        "nt_identity": 0.99,
        "features": [_feature_to_dict(wrong_feat)],
        "error": None,
    }
    res_dir = tmp_path / "results" / "dev"
    res_dir.mkdir(parents=True)
    (res_dir / "runs.jsonl").write_text(json.dumps(run_def) + "\n", encoding="utf-8")

    comp_row = compare_run(run_def, row, rec)
    assert list(comp_row.keys()) == COMPARISON_COLUMNS
    assert comp_row["strict"] is False and comp_row["tolerant"] is True

    assert main(["--set", "dev"], data_dir=tmp_path, results_dir=res_dir) == 0
    assert (res_dir / "comparison.csv").exists()
    assert (res_dir / "disagreements.csv").exists()


def test_protein_identical_uses_truth_transl_table_12(tmp_path):
    import io
    from Bio import SeqIO

    # CTG encodes Ser in table 12 vs Leu in table 1
    q_seq = "A" * 50 + "ATGCTGTAA" + "A" * 50
    rec = SeqRecord(Seq(q_seq), id="QRY00012.1", name="QRY00012")
    rec.annotations["molecule_type"] = "DNA"
    rec.annotations["organism"] = "Candida albicans"
    rec.features = [
        SeqFeature(SimpleLocation(0, len(q_seq)), type="source"),
        SeqFeature(
            SimpleLocation(50, 59, strand=1),
            type="CDS",
            qualifiers={"codon_start": ["1"], "transl_table": ["12"]},
        ),
    ]
    (tmp_path / "queries").mkdir()
    buf = io.StringIO()
    SeqIO.write(rec, buf, "genbank")
    (tmp_path / "queries" / "QRY00012_1_full.gb").write_text(buf.getvalue(), encoding="utf-8")

    row = ManifestRow(
        accession="QRY00012.1",
        marker="tef1",
        set="dev",
        species="Candida albicans",
        genus="Candida",
        phylum="Ascomycota",
        order="Saccharomycetales",
        length=len(q_seq),
        title="t",
        seed=1,
        selected_at="2026-12-08T00:00:00Z",
    )
    write_manifest(tmp_path / "manifest.csv", [row])

    # Tool feature has identical coordinates (no transl_table qualifier) but differs in partial flag
    tool_feat = _cds([FeaturePart(51, 59, partial_low=True)])
    run_def = {
        "accession": "QRY00012.1",
        "marker": "tef1",
        "set": "dev",
        "scenario": "species",
        "diagnostic": False,
        "status": "green",
        "issues": [],
        "no_reference": False,
        "reference": "REF00001.1",
        "region": "full",
        "reference_file": "refs_used/REF00001.1__full.gb",
        "pident": 99.0,
        "qcovs": 100.0,
        "nt_identity": 0.99,
        "features": [_feature_to_dict(tool_feat)],
        "error": None,
    }
    res_dir = tmp_path / "results" / "dev"
    res_dir.mkdir(parents=True)
    (res_dir / "runs.jsonl").write_text(json.dumps(run_def) + "\n", encoding="utf-8")

    assert main(["--set", "dev"], data_dir=tmp_path, results_dir=res_dir) == 0
    with (res_dir / "disagreements.csv").open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 1
    assert rows[0]["protein_identical"] == "True"
