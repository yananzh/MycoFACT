"""Find annotated genomic windows via NCBI Gene, Protein and Assembly."""
import gzip
import http.client
import io
import json
import re
import threading
import time
from urllib.error import HTTPError
import zlib
from dataclasses import dataclass
from urllib.parse import unquote, urlencode
from urllib.request import urlopen

from Bio import SeqIO
from Bio.SeqFeature import Location

from .align_mapper import AlignmentError, CoverageError, build_mapping
from .gb_fetcher import GbFetchError, Throttle, extract_region, fetch_gb_text, parse_gb

_THROTTLE = Throttle(0.36)
_MAX_WINDOWS = 12


def _species(name):
    words = (name or "").split()
    if len(words) < 2 or words[0].lower() in {"uncultured", "unidentified", "environmental"}:
        return ""
    if not all(re.fullmatch("[a-zA-Z][a-zA-Z-]+", w) for w in words[:2]):
        return ""
    if words[1].lower() in {"sp", "spp", "cf", "aff", "bacterium", "fungus"}:
        return ""
    return words[0].capitalize() + " " + words[1].lower()


def target_species(seq, cfg, reference):
    supplied = seq.source_qualifiers.get("organism", "")
    filt = cfg.organism_filter.strip()
    tagged = re.fullmatch(r'"?([A-Za-z-]+ [A-Za-z-]+)"?(?:\[Organism\])?', filt, re.I)
    requested = _species(tagged[1]) if tagged else ""
    if supplied:
        species = _species(supplied)
        if requested and requested != species:
            raise GbFetchError("FASTA organism conflicts with the species filter")
        return species, False
    if requested:
        return requested, False
    if reference is None:
        return "", False
    return _species(reference.annotations.get("organism")), True


@dataclass(frozen=True)
class Locus:
    label: str
    accession: str
    start: int
    end: int
    qualifier: str
    value: str


class LookupCache:
    """Reuse public locus metadata across a batch. Align each query independently."""

    def __init__(self):
        self.lock = threading.Lock()
        self.data = {}

    def get(self, provider, species, preset, cfg):
        key = provider, species, preset.name, tuple(preset.aliases)
        with self.lock:
            if key not in self.data:
                self.data[key] = provider(species, preset, cfg)
            return self.data[key]


def _retry(operation):
    for attempt in range(3):
        try:
            return operation()
        except (OSError, http.client.HTTPException, EOFError) as exc:
            if isinstance(exc, HTTPError) and exc.code not in (408, 429, 500, 502, 503, 504):
                raise
            if attempt == 2:
                raise
            time.sleep(0.5 * 2 ** attempt)


def _request(endpoint, cfg, db="gene", **params):
    params.setdefault("retmode", "json")
    params.update(db=db, tool="MycoFACT", email=cfg.email)
    if cfg.api_key:
        params["api_key"] = cfg.api_key
    def get_response():
        _THROTTLE.wait()
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}.fcgi?"
        with urlopen(url + urlencode(params), timeout=25) as response:
            if params["retmode"] == "text":
                return response.read().decode()
            data = json.load(response)
        if not isinstance(data, dict) or data.get("error"):
            raise ValueError
        return data
    try:
        return _retry(get_response)
    except (ValueError, OSError, http.client.HTTPException) as exc:
        raise GbFetchError(f"NCBI {db} {endpoint} request failed") from exc


def _gene_loci(species, preset, cfg):
    names = _names(preset)
    terms = []
    for name in names:
        if " " not in name:
            terms.append(f'"{name}"[Gene Name]')
        if len(name) >= 5:
            terms.append(f'"{name}"[Protein Name]')
    term = f'"{species}"[Organism] AND (' + " OR ".join(terms) + ")"
    search = _request("esearch", cfg, term=term, retmax=60)["esearchresult"]
    ids = search["idlist"]
    if not ids:
        return []
    result = _request("esummary", cfg, id=",".join(ids))["result"]
    entries = []
    for uid in ids:
        item = result[uid]
        if _species(item["organism"]["scientificname"]) != species or item.get("status"):
            continue
        # A protein phrase can also hit e.g. actin-binding proteins.
        labels = [item["name"], item.get("description", "")]
        labels.extend(item.get("otheraliases", "").split(","))
        labels.extend(item.get("otherdesignations", "").split("|"))
        if not any(_product_name(label) in names for label in labels):
            continue
        for loc in item.get("genomicinfo", []):
            # Gene summary endpoints are zero-based, inclusive and strand ordered.
            start, end = sorted((int(loc["chrstart"]), int(loc["chrstop"])))
            if start >= 0 and loc.get("chraccver"):
                entries.append((item["name"].lower() not in names, uid,
                                loc["chraccver"], start + 1, end + 1))
    return [Locus(f"GeneID:{uid}", acc, start, end, "db_xref", f"GeneID:{uid}")
            for _, uid, acc, start, end in sorted(entries, key=lambda e: e[0])[:_MAX_WINDOWS]]


_GENOME_NAMES = {
    "tub2": ("tubulin beta chain", "tubulin beta-2 chain", "beta tubulin", "beta-tubulin 2", "tubulin beta"),
    "tef1": ("elongation factor 1-alpha", "elongation factor 1 alpha", "elongation factor 1alpha"),
    "rpb2": ("DNA-directed RNA polymerase II subunit RPB2", "DNA-directed RNA polymerase II subunit 2", "RNA polymerase II second largest subunit RPB2"),
    "gapdh": ("glyceraldehyde-3-phosphate dehydrogenase 1", "glyceraldehyde-3-phosphate dehydrogenase, cytosolic"),
    "act": ("actin-1", "actin 1"),
    "lsu": ("28S ribosomal RNA", "25S ribosomal RNA", "26S ribosomal RNA"),
}


def _product_name(value):
    name = " ".join(value.lower().split())
    for prefix in ("predicted: ", "putative ", "probable "):
        name = name.removeprefix(prefix)
    return name.removesuffix(", putative")


def _names(preset):
    names = {n.strip().lower() for n in [preset.name, *preset.aliases] if n.strip()}
    names.update(n.lower() for n in _GENOME_NAMES.get(preset.name.lower(), ()))
    return sorted(n for n in names if not re.search(r'["\[\]]', n))


def _protein_loci(species, preset, cfg):
    if preset.kind != "CDS":
        return []
    terms = " OR ".join(f'"{name}"[Title]' for name in _names(preset))
    term = f'"{species}"[Organism] AND ({terms}) NOT partial[Title]'
    ids = _request("esearch", cfg, db="protein", term=term, retmax=50)["esearchresult"]["idlist"]
    if not ids:
        return []
    text = _request("efetch", cfg, db="protein", id=",".join(ids), rettype="gp", retmode="text")
    entries = []
    for rec in SeqIO.parse(io.StringIO(text), "genbank"):
        if _species(rec.annotations.get("organism")) != species:
            continue
        title = rec.description.split(" [")[0].lower().removeprefix("predicted: ")
        if _product_name(title) not in _names(preset):
            continue
        for f in rec.features:
            if f.type != "CDS":
                continue
            for coded in f.qualifiers.get("coded_by", []):
                try:
                    loc = Location.fromstring("".join(coded.split()))
                except ValueError:
                    continue
                if loc is None:
                    continue
                refs = {p.ref for p in loc.parts}
                if len(refs) != 1 or None in refs:
                    continue
                acc = refs.pop()
                # Require a genomic RefSeq or a versioned WGS contig, never an mRNA.
                if not re.fullmatch(r"(?:(?:NC|NW|NT|NG|NZ)_(?:[A-Z]+)?|[A-Z]{4,6})\d+\.\d+", acc):
                    continue
                entries.append(Locus(f"Protein {rec.id}", acc, int(loc.start) + 1,
                                     int(loc.end), "protein_id", rec.id))
    return entries[:_MAX_WINDOWS]


def _gff_loci(lines, assembly, preset):
    """Group split GFF3 features by ID. GenBank supplies the actual exon model."""
    groups = {}
    names = _names(preset)
    for line in lines:
        if line.startswith("##FASTA"):
            break
        if line.startswith("#"):
            continue
        cols = line.rstrip().split("\t")
        if len(cols) != 9 or cols[2] != preset.kind:
            continue
        attrs = dict(pair.split("=", 1) for pair in cols[8].split(";") if "=" in pair)
        if not any(_product_name(unquote(attrs.get(k, ""))) in names for k in ("gene", "product", "Name")):
            continue
        key = "protein_id" if attrs.get("protein_id") else "locus_tag"
        if not attrs.get(key) or not attrs.get("ID"):
            continue
        tag = (cols[0], attrs["ID"], key, unquote(attrs[key]))
        start, end = int(cols[3]), int(cols[4])
        lo, hi = groups.get(tag, (start, end))
        groups[tag] = min(lo, start), max(hi, end)
    return [Locus(f"Assembly {assembly} ({value})", acc, lo, hi, key, value)
            for (acc, _, key, value), (lo, hi) in groups.items()]


def _assembly_loci(species, preset, cfg):
    term = f'"{species}"[Organism] AND "has annotation"[Properties]'
    ids = _request("esearch", cfg, db="assembly", term=term, retmax=10)["esearchresult"]["idlist"]
    if not ids:
        return []
    data = _request("esummary", cfg, db="assembly", id=",".join(ids))["result"]
    entries, failed = [], []
    for uid in ids:
        row = data[uid]
        if (_species(row.get("speciesname") or row.get("organism")) != species
                or "has_annotation" not in row.get("propertylist", [])):
            continue
        base = (row.get("ftppath_refseq") or row.get("ftppath_genbank") or "").replace("ftp://", "https://")
        if not re.fullmatch(r"https://ftp\.ncbi\.nlm\.nih\.gov/genomes/all/GC[AF]/(?:\d{3}/){3}GC[AF]_[\w.-]+", base):
            continue
        folder = base.rsplit("/", 1)[1]
        url = f"{base}/{folder}_genomic.gff.gz"
        try:
            def read_loci():
                _THROTTLE.wait()
                with urlopen(url, timeout=45) as response, gzip.open(response, "rt") as lines:
                    return list(_gff_loci(lines, "_".join(folder.split("_", 2)[:2]), preset))
            entries.extend(_retry(read_loci))
        except (OSError, EOFError, zlib.error, http.client.HTTPException, ValueError):
            failed.append(row["assemblyaccession"])
        if len(entries) >= _MAX_WINDOWS:
            break
    if failed and not entries:
        raise GbFetchError("Could not read GFF3 for " + ", ".join(failed))
    return entries[:_MAX_WINDOWS]


def _isolate(rec, locus, preset, region):
    candidates = [f for f in rec.features if f.location is not None and
                  locus.value in f.qualifiers.get(locus.qualifier, [])]
    targets = [f for f in candidates if f.type == preset.kind]
    if len(targets) != 1:
        return None
    target = targets[0]
    if locus.qualifier != "db_xref":
        offset = int(region.split("..")[0]) - 1
        if (int(target.location.start) + 1 + offset, int(target.location.end) + offset) != (locus.start, locus.end):
            return None
        tags = set(target.qualifiers.get("locus_tag", []))
        if tags:
            candidates = [f for f in rec.features if f.location is not None and
                          (f is target or tags.intersection(f.qualifiers.get("locus_tag", [])))]
            if sum(f.type == preset.kind for f in candidates) != 1:
                return None
    rec.features = [f for f in rec.features if f.type == "source"] + candidates
    return target


class GenomeLookupError(GbFetchError):
    def __init__(self, message, attempts):
        super().__init__(message)
        self.attempts = attempts


def find_genome(seq, cfg, preset, species, progress, evaluate):
    """Evaluate the entire provider pool through transfer and QC before accepting a locus."""
    rejected = []
    history = []
    tried, reasons, attempts = {}, [], []
    for index, (source, provider) in enumerate((
            ("Gene", _gene_loci), ("Protein", _protein_loci), ("Assembly", _assembly_loci))):
        if progress:
            progress(f"NCBI {source}: {species} {preset.name}", 0.45 + 0.07 * index)
        try:
            loci = cfg.lookup_cache.get(provider, species, preset, cfg)
        except (GbFetchError, KeyError, ValueError, TypeError, AttributeError) as exc:
            history.append(dict(provider=source, status="lookup failed", errors=[str(exc)]))
            reasons.append(f"{source}: {exc}")
            continue
        if not loci:
            history.append(dict(provider=source, status="no suitable locus"))
            reasons.append(f"{source}: no suitable annotated locus")
            continue
        matches = []
        for locus in loci:
            key = locus.accession, locus.start, locus.end, locus.qualifier, locus.value
            if key in tried and tried[key] != source:
                reasons.append(f"{locus.label}: same locus as {tried[key]}")
                continue
            try:
                flank = max(cfg.window_flank, len(seq.seq) - (locus.end - locus.start + 1))
                text, region = fetch_gb_text(
                    locus.accession, email=cfg.email, api_key=cfg.api_key,
                    window=(locus.start, locus.end), flank=flank,
                    max_window=cfg.max_window, cache_dir=cfg.cache_dir, throttle=_THROTTLE)
                rec = parse_gb(text, region)
                if (extract_region(text) != region or rec.id != locus.accession
                        or _species(rec.annotations.get("organism")) != species):
                    continue
                target = _isolate(rec, locus, preset, region)
                if target is None:
                    continue
                # HIS3 also names a histidine biosynthesis enzyme in some fungi.
                if preset.name == "his3" and not any(
                        re.search(r"\bhistone\s+h?3\b", product, re.I)
                        for product in target.qualifiers.get("product", [])):
                    continue
                tried[key] = source
                mapping = build_mapping(str(rec.seq).upper(), seq.seq)
                if not any(int(pos) - 1 in target.location for pos in mapping.ref_to_query):
                    continue
                candidate = evaluate(locus.label, rec, region, mapping)
                history.append(dict(provider=source, locus=locus.label, accession=rec.id,
                                    region=region, status=candidate.status,
                                    errors=[i.code for i in candidate.issues if i.level == "error"]))
                if candidate.status == "red" and any(i.level == "error" and i.code != "species_inferred"
                                                    for i in candidate.issues):
                    rejected.append(candidate)
                    continue
                matches.append((mapping.identity(), candidate))
            except AlignmentError as exc:
                if isinstance(exc, CoverageError) and exc.diagnostics:
                    attempts.append(dict(exc.diagnostics, reference=locus.accession, source=locus.label))
                reasons.append(f"{locus.label}: {exc}")
            except (GbFetchError, OSError, ValueError) as exc:
                reasons.append(f"{locus.label}: {exc}")
        if not matches:
            if source not in tried.values():
                reasons.append(f"{source}: no additional verified target")
            continue
        matches.sort(key=lambda m: m[0], reverse=True)
        if len(matches) > 1 and matches[0][0] == matches[1][0]:
            raise GbFetchError("Multiple genomic loci match equally well. Verify the gene manually")
        winner = matches[0][1]
        if len(matches) > 1 and matches[0][0] - matches[1][0] <= 0.005:
            from .models import Issue
            warning = Issue("warning", "near_tied_loci",
                            "Two validated loci differ by at most 0.5 percentage points. Check locus identity.")
            winner.issues.append(warning)
            winner.detail.base_issues.append(warning)
        winner.provenance.attempts = history
        return winner
    if rejected:
        winner = max(rejected, key=lambda r: (bool(r.features), r.provenance.nt_identity))
        winner.provenance.attempts = history
        return winner
    detail = " | ".join(reasons)
    raise GenomeLookupError(
        f"No unambiguous annotated {preset.name} locus covered the query "
        f"in {species} via Gene, Protein or Assembly. {detail}", attempts)
