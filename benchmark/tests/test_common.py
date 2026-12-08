from types import SimpleNamespace

import pytest

from benchmark.common import (
    DATA_DIR,
    SCENARIOS,
    ManifestRow,
    candidate_hits,
    filter_hits,
    genus_of,
    read_manifest,
    species_of_record,
    species_of_title,
    strip_version,
    taxonomy_of_record,
    write_manifest,
)
from fungal_annot.core.blast_runner import BlastHit
from fungal_annot.core.presets import get as get_preset


@pytest.mark.parametrize(
    "title,want",
    [
        ("gi|123|gb|KX000001.1| Fusarium oxysporum isolate A tef1 gene", "Fusarium oxysporum"),
        ("emb|AM123456.1| PREDICTED: [Candida] auris isolate B tef1 gene", "Candida auris"),
        ("ref|NR_123456.1| UNVERIFIED: Fusarium solani 28S rRNA", "Fusarium solani"),
        ("dbj|AB123456.1| TPA_exp: Aspergillus fumigatus tef1", "Aspergillus fumigatus"),
        ("tpg|BK000001.1| TPA_inf: MAG: Trichoderma reesei gene", "Trichoderma reesei"),
        ("Fusarium oxysporum f. sp. lycopersici strain Fol4287", "Fusarium oxysporum"),
        ("Fusarium cf. solani strain X", "Fusarium solani"),
        ("Fusarium aff. tricinctum strain Y", "Fusarium tricinctum"),
        ("Fusarium sp. FIESC 5 tef1", None),
        ("Fusarium spp. isolate 1", None),
        ("Beta-tubulin gene, partial cds", None),
        ("Uncultured fungus clone X", None),
        ("", None),
        (None, None),
    ],
)
def test_species_of_title(title, want):
    assert species_of_title(title) == want


def test_filter_hits_self_removes_own_accession_and_identical_only():
    hits = [
        BlastHit("KX000001.2", "Fusarium oxysporum isolate A", pident=99.5, qcovs=100.0),
        BlastHit("KX000009.1", "Fusarium oxysporum isolate B", pident=100.0, qcovs=100.0),
        BlastHit("KX000002.1", "Fusarium oxysporum isolate C", pident=99.0, qcovs=100.0),
        BlastHit("KX000003.1", "Fusarium solani isolate D", pident=96.0, qcovs=100.0),
    ]
    kept = [h.accession for h in filter_hits(hits, "KX000001.1", "Fusarium oxysporum", "self")]
    assert kept == ["KX000002.1", "KX000003.1"]


def test_filter_hits_species_also_removes_same_species_and_unparsable_titles():
    hits2 = [
        BlastHit("KX000001.1", "Fusarium oxysporum isolate A", pident=100.0, qcovs=100.0),
        BlastHit("KX000002.1", "Fusarium oxysporum isolate C", pident=99.0, qcovs=100.0),
        BlastHit("KX000004.1", "Fusarium sp. X tef1", pident=98.0, qcovs=100.0),
        BlastHit("KX000005.1", "Uncultured fungus clone", pident=98.0, qcovs=100.0),
        BlastHit("KX000003.1", "Fusarium solani isolate D", pident=96.0, qcovs=100.0),
    ]
    kept = [h.accession for h in filter_hits(hits2, "KX000001.1", "Fusarium oxysporum", "species")]
    assert kept == ["KX000003.1"]
    assert filter_hits(hits2, "KX000001.1", "", "species") == []


def test_candidate_hits_ranks_with_query_length():
    hits = [
        BlastHit("REF_SHORT.1", "Fusarium solani isolate S", pident=99.5, qcovs=100.0, subject_len=200),
        BlastHit("REF_LONG.1", "Fusarium solani isolate L", pident=98.0, qcovs=100.0, subject_len=800),
    ]
    ranked = candidate_hits(
        hits,
        query_accession="KX000001.1",
        query_species="Fusarium oxysporum",
        query_len=500,
        preset=get_preset("tef1"),
        scenario="species",
    )
    assert [h.accession for h in ranked] == ["REF_LONG.1", "REF_SHORT.1"]


def test_species_of_record_rejects_undetermined_and_keeps_subspecies():
    def rec(org):
        return SimpleNamespace(annotations={"organism": org})

    assert species_of_record(rec("Fusarium sp.")) == ""
    assert species_of_record(rec("Fusarium sp. FIESC 5")) == ""
    assert species_of_record(rec("Fusarium spp.")) == ""
    assert species_of_record(rec("Fusarium cf. solani")) == ""
    assert species_of_record(rec("Fusarium aff. solani")) == ""
    assert species_of_record(rec("Uncultured fungus")) == ""
    assert species_of_record(rec("Fungi")) == ""
    assert species_of_record(rec("")) == ""
    assert species_of_record(rec("Fusarium oxysporum f. sp. lycopersici")) == "Fusarium oxysporum"
    assert species_of_record(rec("Fusarium oxysporum var. cubense")) == "Fusarium oxysporum"
    assert species_of_record(rec("[Candida] auris")) == "Candida auris"


def test_taxonomy_of_record_extracts_phylum_and_order():
    r1 = SimpleNamespace(annotations={"taxonomy": ["Eukaryota", "Fungi", "Ascomycota", "Sordariomycetes", "Hypocreales"]})
    assert taxonomy_of_record(r1) == ("Ascomycota", "Hypocreales")
    r2 = SimpleNamespace(annotations={"taxonomy": ["Eukaryota", "Fungi"]})
    assert taxonomy_of_record(r2) == ("unknown", "unknown")
    assert taxonomy_of_record(SimpleNamespace(annotations={})) == ("unknown", "unknown")


def test_strip_version_genus_and_constants():
    assert SCENARIOS == ("self", "species")
    assert DATA_DIR.parts[-2:] == ("benchmark", "data")
    assert strip_version("KX000001.2") == "KX000001"
    assert strip_version("KX000001") == "KX000001"
    assert genus_of("Fusarium oxysporum") == "Fusarium"
    assert genus_of("") == ""


def test_manifest_roundtrip(tmp_path):
    rows = [
        ManifestRow(
            accession="KX000001.1",
            marker="tef1",
            set="dev",
            species="Fusarium oxysporum",
            genus="Fusarium",
            phylum="Ascomycota",
            order="Hypocreales",
            length=650,
            title="Fusarium oxysporum isolate A tef1 gene, partial cds",
            seed=1,
            selected_at="2026-12-08T00:00:00Z",
        ),
        ManifestRow(
            accession="KX000002.1",
            marker="LSU",
            set="test",
            species="Agaricus bisporus",
            genus="Agaricus",
            phylum="Basidiomycota",
            order="Agaricales",
            length=820,
            title="Agaricus bisporus 28S rRNA gene, partial sequence",
            seed=1,
            selected_at="2026-12-08T00:00:01Z",
        ),
    ]
    path = tmp_path / "manifest.csv"
    write_manifest(path, rows)
    assert read_manifest(path) == rows
