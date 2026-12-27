"""Compare transferred features in query coordinates. Votes never change features or waive QC."""
from collections import Counter
from dataclasses import dataclass, field
from hashlib import sha256

from .presets import load_presets
from .models import Issue


def record_evidence(record, provenance):
    """Conservative duplicate keys, including independent lookups of the same genome."""
    species = record.annotations.get("organism", "")
    provenance.organism = species
    # Reverse-complement copies are not independent evidence.
    direct = bytes(record.seq).upper()
    reverse = bytes(record.seq.reverse_complement()).upper()
    ids = {"sequence:" + sha256(min(direct, reverse)).hexdigest()}
    for db in record.dbxrefs:
        if db.startswith(("BioSample:", "Assembly:")):
            ids.add(db)
    for f in record.features:
        if f.type == "source" and species:
            binomial = " ".join(species.split()[:2])
            for name in ("strain", "isolate", "culture_collection"):
                for value in f.qualifiers.get(name, []):
                    if value.strip().lower() not in ("", "unknown", "na", "n/a", "unidentified"):
                        ids.add(f"sample:{binomial} {value.strip()}".casefold())
    provenance.evidence_ids = sorted(ids)


@dataclass
class Comparison:
    order: list
    recommended: str | None = None
    support: dict = field(default_factory=dict)
    reasons: dict = field(default_factory=dict)
    summary: str = ""
    conflict: bool = False
    grades: dict = field(default_factory=dict)
    sources: dict = field(default_factory=dict)
    distinct: int = 0


def _structure(features, kind):
    """Full structure, splice junctions and reading frames, all in input orientation."""
    targets = [f for f in features if f.ftype == kind and f.parts]
    if not targets:
        return None
    result = []
    for f in targets:
        parts = tuple((p.start, p.end, p.partial_low, p.partial_high) for p in f.parts)
        frame = str((f.qualifiers.get("codon_start") or ["1"])[0]) if kind == "CDS" else ""
        result.append((f.strand, parts, frame))
    full = tuple(sorted(result))
    splice = tuple((strand, tuple((a[1], b[0]) for a, b in zip(parts, parts[1:])))
                   for strand, parts, _ in full)
    return full, splice, tuple(frame for _, _, frame in full)


def _groups(variants, eligible):
    """Connected components: one record can link two otherwise separate duplicate sets."""
    groups = []
    for key in eligible:
        p = variants[key].provenance
        tags = set(p.evidence_ids) | {"accession:" + (p.reference or key).split(".")[0].upper()}
        members = [key]
        for ids, keys in groups.copy():
            if ids & tags:
                groups.remove((ids, keys))
                tags.update(ids)
                members.extend(keys)
        groups.append((tags, members))
    return [keys for _, keys in groups]


def compare(variants, preferred=(), species=""):
    """Rank validated alternatives deterministically. Never pool different markers."""
    index = {k: i for i, k in enumerate(preferred)}
    order = sorted(variants, key=lambda k: (index.get(k, len(index)), k))
    # If no recommendation is possible, show a usable candidate before an empty failure.
    order.sort(key=lambda k: (variants[k].status not in ("green", "yellow"),
                              not bool(variants[k].features), not bool(variants[k].provenance.reference)))
    out = Comparison(order)
    out.grades = {k: "D" if variants[k].status == "red" or
                  any(i.level == "error" for i in variants[k].issues) else "C" for k in order}
    presets = load_presets()
    shapes = {}
    for key in order:
        r = variants[key]
        preset = presets.get(r.gene_type)
        if (r.status not in ("green", "yellow") or getattr(r, "validation_pending", False)
                or getattr(r, "edit_error", "") or any(i.level == "error" for i in r.issues)):
            out.reasons[key] = "Excluded from voting until validation passes."
        elif not preset or preset.name == "Generic" or r.provenance.marker_match is False:
            out.reasons[key] = "Marker unknown or inconsistent."
        else:
            shape = _structure(r.features, preset.kind)
            if shape:
                shapes[key] = shape
            else:
                out.reasons[key] = f"No {preset.kind} annotation."
    markers = {variants[key].gene_type for key in shapes}
    if len(markers) > 1:
        out.conflict = True
        out.summary = "Different markers detected. Check the reference identities before choosing."
        return out
    if not shapes:
        out.summary = "No validated target available for comparison."
        return out
    # Show agreement per eligible row, even when duplicate sources share a ranking vote.
    annotations = {}
    for key, shape in shapes.items():
        gene = _structure(variants[key].features, "gene")
        annotations[key] = (shape[0], gene[0] if gene else ())
    totals = Counter(annotations.values())
    out.support = {k: f"{totals[sig]}/{len(shapes)}" for k, sig in annotations.items()}
    gene_conflict = len({sig[1] for sig in annotations.values()}) > 1
    out.conflict = len(totals) > 1
    votes = []
    duplicates = {}
    groups = _groups(variants, shapes)
    out.distinct = len(groups)
    # A group with inconsistent gene boundaries cannot corroborate either full annotation.
    independent = Counter()
    for keys in groups:
        structures = {annotations[k] for k in keys}
        if len(structures) == 1:
            independent[annotations[keys[0]]] += 1
    out.sources = {k: f"{independent[sig]}/{len(groups)}" for k, sig in annotations.items()}
    for keys in groups:
        if len({shapes[k] for k in keys}) > 1:
            out.conflict = True
            for key in keys:
                out.reasons[key] = "Conflicting annotations from the same source. No vote."
            continue
        if len(keys) > 1:
            for key in keys:
                duplicates[key] = ", ".join(sorted(keys))
        votes.append(shapes[keys[0]])
    n = len(votes)
    if not n:
        out.summary = "Conflicting duplicate annotations. Review manually."
        return out
    counts = [Counter(v[i] for v in votes) for i in range(3)]
    target_conflict = len({shape[0] for shape in shapes.values()}) > 1
    scores = {}
    for key, sig in shapes.items():
        if key in out.reasons:
            continue
        r = variants[key]
        p = r.provenance
        full, splice, frame = [counts[i][value] for i, value in enumerate(sig)]
        warnings = [i.code for i in r.issues if i.level == "warning"]
        same = bool(species and p.organism and len(species.split()) >= 2 and
                    species.casefold().split()[:2] == p.organism.casefold().split()[:2])
        nt = p.nt_identity if p.nt_identity is not None else -1
        aa = p.protein_identity if p.protein_identity is not None else -1
        # Rank by independently corroborated structure, then QC, identity and stable input rank.
        corroborated = independent[annotations[key]]
        uncertain = (out.conflict or warnings or r.status != "green" or
                     p.source == "genome" or not p.reference or p.nt_identity is None)
        out.grades[key] = "C" if uncertain else ("A" if corroborated >= 2 else "B")
        # An absent gene is missing evidence, never a vote against a documented gene.
        linked_gene = bool(annotations[key][1]) and not any(
            i.code in ("gene_unlinked", "gene_ambiguous") for i in r.issues)
        scores[key] = (full, linked_gene, corroborated, r.status == "green", -len(warnings),
                       p.marker_match is True, same, nt, aa)
        notes = [f"Matching annotations {out.support[key]}", f"Independent support {out.sources[key]}",
                 f"Reliability {out.grades[key]}"]
        if gene_conflict:
            bounds = ", ".join(f"{part[0]}–{part[1]}" for _, parts, _ in annotations[key][1]
                               for part in parts)
            notes.append(f"gene {bounds or 'absent'}")
        notes.extend([f"Target structure {full}/{n} distinct sources", f"splice pattern {splice}/{n}"])
        if sig[2][0]:
            notes.append(f"codon_start {frame}/{n}")
        notes.append(f"{len(warnings)} warning(s)")
        if same:
            notes.append("same species")
        if nt >= 0:
            notes.append(f"alignment {nt:.2%}")
        if aa >= 0:
            notes.append(f"protein {aa:.2%}")
        if key in duplicates:
            notes.append(f"one shared vote: {duplicates[key]}")
        out.reasons[key] = " · ".join(notes)
    ranked = sorted(scores, key=scores.get, reverse=True)
    out.order = ranked + [key for key in order if key not in scores]
    best = out.recommended = ranked[0]
    support = out.support[best]
    out.summary = f"Support {support} references ({totals[annotations[best]]/len(shapes):.0%})."
    if len(groups) == 1:
        out.summary += " One distinct source. No independent consensus."
    else:
        out.summary += f" Independent support {out.sources[best]}."
    if gene_conflict:
        out.summary += " Gene boundaries differ."
    if target_conflict:
        if 2 * scores[best][0] <= len(groups):
            out.summary += " No majority among distinct sources. Review the differences."
        else:
            out.summary += " Conflicting structures. Review the differences."
    return out


def review(variants, preferred=(), species=""):
    """Recompute cross-reference warnings without feeding them back into ranking."""
    from .validator import status_of
    for result in variants.values():
        if any(i.code == "structure_conflict" for i in result.issues):
            result.issues = [i for i in result.issues if i.code != "structure_conflict"]
            if result.status == "yellow":
                result.status = status_of(result.issues)
    comparison = compare(variants, preferred, species)
    if comparison.conflict:
        for key, result in variants.items():
            if result.status not in ("green", "yellow") or getattr(result, "validation_pending", False):
                continue
            if key not in comparison.support and comparison.support:
                continue
            result.issues.append(Issue("warning", "structure_conflict",
                                       "Reference annotations disagree. Compare gene and target boundaries before export."))
            result.status = "yellow"
    return comparison
