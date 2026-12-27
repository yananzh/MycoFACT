"""Regression checks for reference choice and reversible review flags."""
from fungal_annot.core.consensus import review
from fungal_annot.core.genome_reference import _names, _product_name
from fungal_annot.core.models import Feature, FeaturePart
from fungal_annot.core.presets import get
from fungal_annot.tests.test_consensus import result


def test_missing_gene_majority_and_reversible_conflict():
    variants = {k: result(k) for k in "ABC"}
    variants["C"].features.append(Feature("gene", 1, [FeaturePart(1, 230)]))
    for _ in range(2):
        comparison = review(variants)
        assert comparison.recommended == "C"
        assert comparison.support["C"] == "1/3"
        assert all(r.status == "yellow" for r in variants.values())
        assert all(len(r.issues) == 1 for r in variants.values())
    review({"C": variants["C"]})
    assert variants["C"].status == "green"


def test_aliases_require_exact_product():
    names = _names(get("tub2"))
    assert _product_name("Predicted: tubulin beta chain") in names
    assert _product_name("tubulin beta chain binding protein") not in names
