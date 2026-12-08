import copy
import io

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation

from benchmark.markers import MARKERS, build_term
from benchmark.truth import truth_feature, truth_problem
from fungal_annot.core.presets import get as get_preset


def _record(gb_text: str):
    return SeqIO.read(io.StringIO(gb_text), "genbank")


def test_markers_are_the_eight_in_the_spec():
    assert set(MARKERS) == {"tef1", "rpb2", "tub2", "act", "cal", "gapdh", "his3", "LSU"}
    assert all(get_preset(n) is not None for n in MARKERS)
    assert MARKERS["LSU"].truth_ftype == "rRNA" and MARKERS["LSU"].min_len == 400


def test_build_term_contains_the_spec_filters():
    t = build_term(MARKERS["tef1"])
    for part in ('"partial cds"[Title]', "Fungi[Organism]", "300:1500[SLEN]", '"tef1"[Title]'):
        assert part in t
    assert " NOT (" in t and "AND NOT" not in t and "uncultured" in t
    assert '"partial sequence"[Title]' in build_term(MARKERS["LSU"])


def test_build_term_his3_targets_histone_h3_only():
    t = build_term(MARKERS["his3"])
    assert '"histone H3"[Title]' in t
    assert '"HIS3"[Title]' not in t and '"his3"[Title]' not in t
    assert "imidazoleglycerol" in t


def test_clean_reference_record_is_eligible(ref_gb_text):
    rec = _record(ref_gb_text)
    f = truth_feature(rec, MARKERS["tef1"])
    assert f is not None and len(f.parts) == 2
    assert truth_problem(rec, MARKERS["tef1"]) is None


def test_transl_table_12_is_allowed_for_cds(ref_gb_text):
    rec = _record(ref_gb_text)
    cds = next(f for f in rec.features if f.type == "CDS")
    cds.qualifiers["transl_table"] = ["12"]
    assert truth_problem(rec, MARKERS["tef1"]) is None


def test_clean_lsu_rrna_record_is_eligible(ref_gb_text):
    rec = _record(ref_gb_text)
    rec.features = [f for f in rec.features if f.type == "source"]
    rec.features.append(SeqFeature(SimpleLocation(0, 800, strand=1), type="rRNA", qualifiers={"product": ["28S rRNA"]}))
    f = truth_feature(rec, MARKERS["LSU"])
    assert f is not None and f.ftype == "rRNA"
    assert truth_problem(rec, MARKERS["LSU"]) is None


def _mut_invalid_seq(rec):
    s = str(rec.seq)
    rec.seq = Seq(s[:10] + "-" + s[11:])


def _mut_low_quality(rec):
    rec.description = "Uncultured Fusarium tef1 gene, partial cds"


def _mut_non_binomial(rec):
    rec.annotations["organism"] = "Fusarium sp."


def _mut_no_truth(rec):
    rec.features = [f for f in rec.features if f.type != "CDS"]


def _mut_multiple_truth(rec):
    cds = next(f for f in rec.features if f.type == "CDS")
    rec.features.append(copy.deepcopy(cds))


def _mut_pseudo(rec):
    cds = next(f for f in rec.features if f.type == "CDS")
    cds.qualifiers["pseudo"] = [""]


def _mut_bad_codon_start(rec):
    cds = next(f for f in rec.features if f.type == "CDS")
    cds.qualifiers["codon_start"] = ["4"]


def _mut_bad_transl_table(rec):
    cds = next(f for f in rec.features if f.type == "CDS")
    cds.qualifiers["transl_table"] = ["4"]


def _mut_internal_stop(rec):
    s = str(rec.seq)
    rec.seq = Seq(s[:215] + "TAA" + s[218:])


@pytest.mark.parametrize(
    "mutate,reason",
    [
        (_mut_invalid_seq, "invalid_sequence"),
        (_mut_low_quality, "low_quality_title"),
        (_mut_non_binomial, "non_binomial_organism"),
        (_mut_no_truth, "no_truth_feature"),
        (_mut_multiple_truth, "multiple_truth_features"),
        (_mut_pseudo, "pseudo_or_exception"),
        (_mut_bad_codon_start, "bad_codon_start"),
        (_mut_bad_transl_table, "bad_transl_table"),
        (_mut_internal_stop, "internal_stop"),
    ],
)
def test_truth_problem_reasons(ref_gb_text, mutate, reason):
    rec = _record(ref_gb_text)
    mutate(rec)
    assert truth_problem(rec, MARKERS["tef1"]) == reason
