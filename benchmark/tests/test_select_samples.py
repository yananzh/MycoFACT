import copy
import io
from collections import Counter

from Bio import SeqIO

from benchmark.common import ManifestRow, read_manifest, write_manifest
from benchmark.markers import MARKERS
from benchmark.select_samples import (
    Candidate,
    collect_candidates,
    main,
    prefetch_batch,
    species_set,
    split_and_sample,
)


def _alpha(i: int) -> str:
    # Encode non-negative integer as lowercase letters (a..z) so binomials match ^[A-Z][a-z]+$
    chars = []
    n = i
    for _ in range(4):
        chars.append(chr(ord("a") + (n % 26)))
        n //= 26
    return "".join(reversed(chars))


def _pool(markers=("tef1",), n=200):
    phyla = [
        ("Ascomycota", "Hypocreales"),
        ("Ascomycota", "Eurotiales"),
        ("Basidiomycota", "Agaricales"),
        ("Mucoromycota", "Mucorales"),
    ]
    out = []
    for m in markers:
        for i in range(n):
            phylum, order = phyla[i % len(phyla)]
            genus = f"Genus{i % 40}"
            species = f"{genus} sp{i % 80}"
            out.append(
                Candidate(
                    accession=f"ACC{m}{i:04d}.1",
                    marker=m,
                    species=species,
                    genus=genus,
                    phylum=phylum,
                    order=order,
                    length=600,
                    title=f"{species} {m} gene, partial cds",
                )
            )
    return out


def test_species_set_is_deterministic_and_about_16_percent():
    names = [f"Genus{i % 50} sp{i}" for i in range(1000)]
    dev = [n for n in names if species_set(n, 1) == "dev"]
    assert species_set("Fusarium solani", 1) == species_set("Fusarium solani", 1)
    assert 100 <= len(dev) <= 220


def test_split_and_sample_respects_limits_and_keeps_sets_disjoint():
    rows = split_and_sample(_pool(markers=("tef1", "rpb2"), n=400), n_dev=4, n_test=20, seed=1)
    test = [r for r in rows if r.set == "test" and r.marker == "tef1"]
    assert len(test) == 20 and len({r.species for r in test}) >= 10
    assert max(Counter(r.species for r in test).values()) <= 2
    assert max(Counter(r.genus for r in test).values()) <= 4
    assert {r.species for r in rows if r.set == "dev"}.isdisjoint(
        {r.species for r in rows if r.set == "test"}
    )


def test_split_and_sample_stratifies_phyla_and_orders_before_relaxing():
    # Build candidates with many Ascomycota/Hypocreales plus smaller Basidiomycota and Mucoromycota pools
    cands = []
    idx = 0
    for g in range(30):
        sp = f"Asco{g} sp{g}"
        cands.append(Candidate(f"A{idx}.1", "tef1", sp, f"Asco{g}", "Ascomycota", "Hypocreales", 600, "t"))
        idx += 1
    for g in range(15):
        sp = f"Euro{g} sp{g}"
        cands.append(Candidate(f"E{idx}.1", "tef1", sp, f"Euro{g}", "Ascomycota", "Eurotiales", 600, "t"))
        idx += 1
    for g in range(8):
        sp = f"Basi{g} sp{g}"
        cands.append(Candidate(f"B{idx}.1", "tef1", sp, f"Basi{g}", "Basidiomycota", "Agaricales", 600, "t"))
        idx += 1
    for g in range(6):
        sp = f"Muco{g} sp{g}"
        cands.append(Candidate(f"M{idx}.1", "tef1", sp, f"Muco{g}", "Mucoromycota", "Mucorales", 600, "t"))
        idx += 1

    # Force all into test by picking species with species_set == "test"
    test_cands = [c for c in cands if species_set(c.species, 1) == "test"]
    rows = [r for r in split_and_sample(test_cands, n_dev=0, n_test=20, seed=1, per_order=6) if r.set == "test"]
    assert len(rows) == 20
    phyla = {r.phylum for r in rows}
    assert {"Ascomycota", "Basidiomycota", "Mucoromycota"}.issubset(phyla)
    assert max(Counter(r.order for r in rows).values()) <= 6

    # When only one order has 12 candidates, round 2 relaxes per_order=6 to reach 12
    single_order = [c for c in cands if c.order == "Hypocreales" and species_set(c.species, 1) == "test"][:12]
    rows2 = [r for r in split_and_sample(single_order, n_dev=0, n_test=12, seed=1, per_order=6) if r.set == "test"]
    assert len(rows2) == 12


def test_collect_candidates_does_not_stop_early_when_one_genus_dominates(ref_gb_text):
    base = SeqIO.read(io.StringIO(ref_gb_text), "genbank")
    recs = []
    # 50 records in one genus (only fills per_genus=4 slots)
    for i in range(50):
        r = copy.deepcopy(base)
        r.id = f"DOM{i:04d}.1"
        r.annotations["organism"] = f"Dominantus sp{_alpha(i)}"
        r.annotations["taxonomy"] = ["Eukaryota", "Fungi", "Ascomycota", "Hypocreales"]
        recs.append(r)
    # 40 records across distinct genera
    for i in range(40):
        r = copy.deepcopy(base)
        r.id = f"DIV{i:04d}.1"
        r.annotations["organism"] = f"Divgenus{_alpha(i)} spec{_alpha(i)}"
        r.annotations["taxonomy"] = ["Eukaryota", "Fungi", "Ascomycota", "Hypocreales"]
        recs.append(r)

    cands, reasons = collect_candidates(
        MARKERS["tef1"],
        recs,
        seed=1,
        n_dev=2,
        n_test=10,
        pool_size=20,
        target_sets=("test",),
    )
    assert reasons == {}
    assert any(c.genus.startswith("Divgenus") for c in cands)


def test_collect_candidates_stops_when_requested_sets_filled(ref_gb_text):
    base = SeqIO.read(io.StringIO(ref_gb_text), "genbank")
    seen = 0

    def gen():
        nonlocal seen
        for i in range(500):
            seen += 1
            r = copy.deepcopy(base)
            r.id = f"DEV{i:04d}.1"
            r.annotations["organism"] = f"Gen{_alpha(i)} spec{_alpha(i)}"
            r.annotations["taxonomy"] = ["Eukaryota", "Fungi", "Ascomycota", "Hypocreales"]
            yield r

    cands, _ = collect_candidates(
        MARKERS["tef1"],
        gen(),
        seed=1,
        n_dev=4,
        n_test=20,
        pool_size=120,
        target_sets=("dev",),
    )
    dev_cands = [c for c in cands if species_set(c.species, 1) == "dev"]
    assert len(dev_cands) >= 24
    assert seen < 500


def test_same_species_lands_in_same_set_across_markers():
    c1 = _pool(markers=("tef1",), n=100)
    c2 = _pool(markers=("rpb2",), n=100)
    rows = split_and_sample(c1 + c2, n_dev=4, n_test=20, seed=1)
    by_sp = {}
    for r in rows:
        by_sp.setdefault(r.species, set()).add(r.set)
    assert all(len(s) == 1 for s in by_sp.values())


def test_sampling_is_reproducible_and_seed_sensitive():
    pool = _pool(markers=("tef1",), n=300)
    r1a = split_and_sample(pool, n_dev=4, n_test=20, seed=1)
    r1b = split_and_sample(pool, n_dev=4, n_test=20, seed=1)
    r2 = split_and_sample(pool, n_dev=4, n_test=20, seed=2)
    assert [r.accession for r in r1a] == [r.accession for r in r1b]
    assert [r.accession for r in r1a] != [r.accession for r in r2]


def test_shortfall_returns_what_exists_without_error():
    rows = split_and_sample(_pool(markers=("LSU",), n=7), n_test=20)
    assert 0 < len(rows) <= 7


def test_collect_candidates_counts_reasons_and_stops_when_both_sets_filled(ref_gb_text):
    base = SeqIO.read(io.StringIO(ref_gb_text), "genbank")
    bad = copy.deepcopy(base)
    bad.id = "BAD0001.1"
    bad.annotations["organism"] = "Fusarium sp."

    good_recs = [bad]
    for i in range(200):
        r = copy.deepcopy(base)
        r.id = f"OK{i:04d}.1"
        r.annotations["organism"] = f"Goodgen{_alpha(i)} spec{_alpha(i)}"
        r.annotations["taxonomy"] = ["Eukaryota", "Fungi", "Ascomycota", "Hypocreales"]
        good_recs.append(r)

    cands, reasons = collect_candidates(
        MARKERS["tef1"], good_recs, seed=1, n_dev=2, n_test=5, pool_size=20
    )
    assert reasons == {"non_binomial_organism": 1}
    assert len(cands) < 200


def test_main_preserves_unrequested_set_rows(tmp_path, ref_gb_text):
    manifest = tmp_path / "manifest.csv"
    existing_test = ManifestRow(
        accession="KEEP0001.1",
        marker="tef1",
        set="test",
        species="Keepus keepi",
        genus="Keepus",
        phylum="Ascomycota",
        order="Hypocreales",
        length=600,
        title="Keepus keepi tef1 partial cds",
        seed=1,
        selected_at="2026-12-08T00:00:00Z",
    )
    write_manifest(manifest, [existing_test])

    esearch_calls = []

    def fake_esearch(term, retmax, email):
        esearch_calls.append((term, retmax, email))
        return [f"NEW{i:04d}.1" for i in range(40)]

    base = SeqIO.read(io.StringIO(ref_gb_text), "genbank")

    def fake_fetch(acc, email="", cache_dir=None):
        idx = int(acc[3:7])
        r = copy.deepcopy(base)
        r.id = acc
        r.annotations["organism"] = f"Newgen{_alpha(idx)} spec{_alpha(idx)}"
        r.annotations["taxonomy"] = ["Eukaryota", "Fungi", "Ascomycota", "Hypocreales"]
        buf = io.StringIO()
        SeqIO.write(r, buf, "genbank")
        return buf.getvalue(), "full"

    rc = main(
        ["--email", "u@example.org", "--sets", "dev", "--seed", "1"],
        manifest_path=manifest,
        candidates_dir=tmp_path / "cand",
        esearch_fn=fake_esearch,
        fetch_fn=fake_fetch,
    )
    assert rc == 0
    assert len(esearch_calls) == len(MARKERS)
    rows = read_manifest(manifest)
    assert existing_test in rows
    assert any(r.set == "dev" for r in rows)


def test_default_n_test_is_10():
    rows = split_and_sample(_pool(markers=("tef1",), n=200), seed=1)
    test = [r for r in rows if r.set == "test" and r.marker == "tef1"]
    assert len(test) == 10


def test_prefetch_batch_splits_and_caches_records(tmp_path, ref_gb_text, monkeypatch):
    from Bio import Entrez
    from fungal_annot.core.gb_fetcher import fetch_gb_text

    r1 = SeqIO.read(io.StringIO(ref_gb_text), "genbank")
    r2 = copy.deepcopy(r1)
    r2.id = "REF00002.1"
    r2.name = "REF00002"
    buf = io.StringIO()
    SeqIO.write([r1, r2], buf, "genbank")
    combined = buf.getvalue()

    class _H:
        def read(self):
            return combined

        def close(self):
            pass

    calls = []
    monkeypatch.setattr(Entrez, "efetch", lambda **p: calls.append(p) or _H())
    prefetch_batch(["REF00001.1", "REF00002.1"], email="u@example.org", cache_dir=tmp_path)
    assert len(calls) == 1
    assert calls[0]["id"] == "REF00001.1,REF00002.1"

    t1, _ = fetch_gb_text("REF00001.1", email="", cache_dir=str(tmp_path))
    t2, _ = fetch_gb_text("REF00002.1", email="", cache_dir=str(tmp_path))
    assert "REF00001.1" in t1 and "REF00002.1" in t2
