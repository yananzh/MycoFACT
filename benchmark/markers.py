"""Marker definitions and Entrez search term builder."""
from dataclasses import dataclass

from fungal_annot.core.presets import get as get_preset


@dataclass(frozen=True)
class Marker:
    name: str
    truth_ftype: str
    partial_phrase: str
    min_len: int
    max_len: int
    title_terms: tuple[str, ...] | None = None
    exclude_terms: tuple[str, ...] = ()


MARKERS: dict[str, Marker] = {
    "tef1": Marker("tef1", "CDS", "partial cds", 300, 1500),
    "rpb2": Marker("rpb2", "CDS", "partial cds", 300, 1500),
    "tub2": Marker("tub2", "CDS", "partial cds", 300, 1500),
    "act": Marker("act", "CDS", "partial cds", 300, 1500),
    "cal": Marker("cal", "CDS", "partial cds", 300, 1500),
    "gapdh": Marker("gapdh", "CDS", "partial cds", 300, 1500),
    "his3": Marker(
        "his3",
        "CDS",
        "partial cds",
        300,
        1500,
        title_terms=("histone H3",),
        exclude_terms=("imidazoleglycerol", "dehydratase"),
    ),
    "LSU": Marker("LSU", "rRNA", "partial sequence", 400, 1500),
}


def build_term(marker: Marker) -> str:
    if marker.title_terms:
        terms = list(marker.title_terms)
    else:
        preset = get_preset(marker.name)
        raw = [marker.name] + (list(preset.aliases) if preset else [])
        terms = []
        seen: set[str] = set()
        for t in raw:
            if t.isascii() and len(t) >= 3 and t not in seen:
                seen.add(t)
                terms.append(t)
    title_clause = " OR ".join(f'"{t}"[Title]' for t in terms)
    excludes = ("uncultured", "environmental", "metagenome", "synthetic") + marker.exclude_terms
    excl_clause = " OR ".join(excludes)
    return (
        f'({title_clause}) AND "{marker.partial_phrase}"[Title] '
        f"AND Fungi[Organism] AND {marker.min_len}:{marker.max_len}[SLEN] "
        f"AND NOT ({excl_clause})"
    )
