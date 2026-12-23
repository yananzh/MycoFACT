"""Build the offline desktop review report."""
from dataclasses import dataclass

from ..core.consensus import compare
from .html_report import report_html, sequence_section


@dataclass
class ReviewReports:
    variants: dict
    preferred: dict
    confirmed: set
    identity_threshold: float

    def render(self, inputs, chosen, tables):
        sections = []
        for sid, seq in inputs.items():
            variants = self.variants.get(sid, {})
            species = seq.source_qualifiers.get("organism", "")
            selected = chosen.get(sid)
            selected_key = next((k for k, v in variants.items() if v is selected), "")
            comparison = compare(variants, self.preferred.get(sid, []), species)
            sections.append(sequence_section(seq, selected, variants, comparison, selected_key,
                                             sid in self.confirmed, not sections))
        return {"annotation_report.html": report_html(
            sections, chosen, len(inputs), len(tables), self.identity_threshold)}
