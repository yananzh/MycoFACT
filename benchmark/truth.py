"""Truth feature extraction and sample eligibility checks."""
import re

from Bio.Data.CodonTable import TranslationError
from Bio.Seq import Seq

from benchmark.common import species_of_record
from benchmark.markers import Marker
from fungal_annot.core.feature_parser import extract_features
from fungal_annot.core.feature_transfer import _spliced_cds
from fungal_annot.core.models import NUC_CHARS, Feature
from fungal_annot.core.presets import get as get_preset

_LOW_QUALITY_TITLE_RE = re.compile(
    r"uncultured|environmental sample|metagenom|\bMAG\b|synthetic", re.I
)
_IRREGULAR_QUALS = ("pseudo", "pseudogene", "transl_except", "exception", "ribosomal_slippage")
_ALLOWED_TRANSL_TABLES = frozenset({1, 12})


def truth_feature(record, marker: Marker) -> Feature | None:
    preset = get_preset(marker.name)
    if preset is None:
        return None
    feats = [f for f in extract_features(record, preset) if f.ftype == marker.truth_ftype]
    return feats[0] if len(feats) == 1 else None


def truth_problem(record, marker: Marker) -> str | None:
    seq_str = str(record.seq).upper().replace("U", "T")
    if not seq_str or (set(seq_str) - NUC_CHARS):
        return "invalid_sequence"

    if _LOW_QUALITY_TITLE_RE.search(record.description or ""):
        return "low_quality_title"

    if not species_of_record(record):
        return "non_binomial_organism"

    preset = get_preset(marker.name)
    if preset is None:
        return "no_truth_feature"
    feats = [f for f in extract_features(record, preset) if f.ftype == marker.truth_ftype]
    if not feats:
        return "no_truth_feature"
    if len(feats) > 1:
        return "multiple_truth_features"

    feat = feats[0]
    if any(k in feat.qualifiers for k in _IRREGULAR_QUALS):
        return "pseudo_or_exception"

    if marker.truth_ftype == "CDS":
        cs_vals = feat.qualifiers.get("codon_start", ["1"])
        if len(cs_vals) != 1:
            return "bad_codon_start"
        try:
            cs = int(cs_vals[0])
        except (TypeError, ValueError):
            return "bad_codon_start"
        if cs not in (1, 2, 3):
            return "bad_codon_start"

        tt_vals = feat.qualifiers.get("transl_table", ["1"])
        if len(tt_vals) != 1:
            return "bad_transl_table"
        try:
            tt = int(tt_vals[0])
        except (TypeError, ValueError):
            return "bad_transl_table"
        if tt not in _ALLOWED_TRANSL_TABLES:
            return "bad_transl_table"

        spliced = _spliced_cds(feat.parts, feat.strand, seq_str)
        frame = spliced[cs - 1 :]
        trimmed = frame[: len(frame) // 3 * 3]
        if trimmed:
            try:
                aa = str(Seq(trimmed).translate(table=tt))
            except TranslationError:
                return "invalid_sequence"
            core = aa[:-1] if aa.endswith("*") else aa
            if "*" in core:
                return "internal_stop"

    return None
