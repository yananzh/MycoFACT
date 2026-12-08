"""Shared paths, manifest IO, species/taxonomy parsing, and hit filtering."""
import csv
import re
from dataclasses import dataclass, fields
from pathlib import Path

from fungal_annot.core.blast_runner import BlastHit, rank_hits

DATA_DIR: Path = Path(__file__).resolve().parent / "data"
SCENARIOS: tuple[str, ...] = ("self", "species")

_GENUS_RE = re.compile(r"^[A-Z][a-z]+$")
_EPITHET_RE = re.compile(r"^[a-z][a-z-]{2,}$")
_PIPE_PREFIX_RE = re.compile(r"^(?:[A-Za-z]{1,6}\|[^|\s]*\|)+\s*")
_STATUS_PREFIX_RE = re.compile(
    r"^(?:PREDICTED|TPA_exp|TPA_inf|TPA_asm|TPA|UNVERIFIED|MAG):\s*", re.I
)
_NON_GENUS_WORDS = frozenset(
    {"Uncultured", "Environmental", "Metagenome", "Metagenomic", "Synthetic", "Unidentified", "Unknown"}
)
_NON_EPITHET_WORDS = frozenset(
    {
        "sp",
        "spp",
        "cf",
        "aff",
        "of",
        "isolate",
        "strain",
        "clone",
        "voucher",
        "genomic",
        "mitochondrion",
        "fungus",
        "fungi",
        "endophyte",
    }
)


@dataclass(frozen=True)
class ManifestRow:
    accession: str
    marker: str
    set: str
    species: str
    genus: str
    phylum: str
    order: str
    length: int
    title: str
    seed: int
    selected_at: str


_MANIFEST_FIELDS = [f.name for f in fields(ManifestRow)]


def read_manifest(path: Path) -> list[ManifestRow]:
    if not path.exists():
        return []
    rows: list[ManifestRow] = []
    with path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for d in reader:
            rows.append(
                ManifestRow(
                    accession=d["accession"],
                    marker=d["marker"],
                    set=d["set"],
                    species=d["species"],
                    genus=d["genus"],
                    phylum=d["phylum"],
                    order=d["order"],
                    length=int(d["length"]),
                    title=d["title"],
                    seed=int(d["seed"]),
                    selected_at=d["selected_at"],
                )
            )
    return rows


def write_manifest(path: Path, rows: list[ManifestRow]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=_MANIFEST_FIELDS)
        writer.writeheader()
        for r in rows:
            writer.writerow({k: getattr(r, k) for k in _MANIFEST_FIELDS})


def strip_version(acc: str) -> str:
    return re.sub(r"\.\d+$", "", (acc or "").strip())


def genus_of(species: str) -> str:
    parts = (species or "").strip().split()
    return parts[0] if parts else ""


def _strip_title_prefixes(text: str) -> str:
    s = (text or "").strip()
    while True:
        nxt = _PIPE_PREFIX_RE.sub("", s)
        nxt = _STATUS_PREFIX_RE.sub("", nxt).lstrip()
        if nxt == s:
            break
        s = nxt
    if s.startswith("["):
        s = re.sub(r"^\[([A-Za-z]+)\]", r"\1", s)
    return s.strip()


def species_of_title(title: str | None) -> str | None:
    s = _strip_title_prefixes(title or "")
    if not s:
        return None
    tokens = s.split()
    if len(tokens) < 2:
        return None
    genus = tokens[0].strip("[]")
    if not _GENUS_RE.fullmatch(genus) or genus in _NON_GENUS_WORDS:
        return None
    idx = 1
    if tokens[idx].lower().rstrip(".") in {"cf", "aff"}:
        idx += 1
    if idx >= len(tokens):
        return None
    epithet = tokens[idx].rstrip(",;:")
    if not _EPITHET_RE.fullmatch(epithet) or epithet in _NON_EPITHET_WORDS:
        return None
    return f"{genus} {epithet}"


def species_of_record(record) -> str:
    org = (record.annotations.get("organism") or "").strip()
    if not org:
        return ""
    tokens = org.split()
    if len(tokens) < 2:
        return ""
    genus = tokens[0].strip("[]")
    if not _GENUS_RE.fullmatch(genus) or genus in _NON_GENUS_WORDS:
        return ""
    epithet = tokens[1]
    if not _EPITHET_RE.fullmatch(epithet) or epithet in _NON_EPITHET_WORDS:
        return ""
    return f"{genus} {epithet}"


def taxonomy_of_record(record) -> tuple[str, str]:
    tax = record.annotations.get("taxonomy") or []
    phylum = next((t for t in tax if isinstance(t, str) and t.lower().endswith("mycota")), "unknown")
    order = next((t for t in tax if isinstance(t, str) and t.lower().endswith("ales")), "unknown")
    return phylum, order


def filter_hits(hits: list[BlastHit], query_accession: str, query_species: str, scenario: str) -> list[BlastHit]:
    if scenario not in SCENARIOS:
        raise ValueError(f"Unknown scenario: {scenario}")
    q_acc = strip_version(query_accession)
    q_sp = (query_species or "").strip().lower()
    if scenario == "species" and not q_sp:
        return []
    kept: list[BlastHit] = []
    for h in hits:
        if strip_version(h.accession) == q_acc:
            continue
        if h.pident >= 100.0 and h.qcovs >= 99.95:
            continue
        if scenario == "species":
            h_sp = species_of_title(h.title)
            if h_sp is None or h_sp.lower() == q_sp:
                continue
        kept.append(h)
    return kept


def candidate_hits(
    hits: list[BlastHit],
    *,
    query_accession: str,
    query_species: str,
    query_len: int,
    preset,
    scenario: str,
) -> list[BlastHit]:
    filtered = filter_hits(hits, query_accession, query_species, scenario)
    return rank_hits(filtered, preset, query_len=query_len)
