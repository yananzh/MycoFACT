"""Offline report. All sample and reference text is escaped before rendering."""
from collections import Counter
from datetime import datetime, timezone
from .structure_view import metrics, structure_svg
from html import escape

from .. import __version__
from ..core.tbl_writer import ordered_features


_STYLE = """
*{box-sizing:border-box}body{margin:0;background:#f5f7fa;color:#183044;font:15px/1.55 "Segoe UI",sans-serif}
main{max-width:1120px;margin:auto;padding:32px 24px}header,summary,.line,nav{display:flex;align-items:center;
justify-content:space-between;gap:12px;flex-wrap:wrap}header{border-bottom:2px solid #20476b;padding-bottom:18px}
h1{margin:2px 0 0;font-size:29px;letter-spacing:-.6px}h2{font-size:19px;margin:26px 0 8px}
h3{font-size:15px;margin:18px 0 7px}small,.sub{color:#516980}a{color:#155e99;text-underline-offset:3px}
.brand{font-weight:700;letter-spacing:1px;color:#1466a2}nav{justify-content:flex-start;margin:16px 0;font-size:14px}
#cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(118px,1fr));gap:10px;margin:22px 0}
article,details{background:white;border:1px solid #d8e2ec;border-radius:10px}
article{padding:14px 17px}article b{display:block;font-size:26px}details{margin:10px 0;overflow:hidden}
summary{padding:15px 18px;cursor:pointer;list-style:none}summary::-webkit-details-marker{display:none}
summary:before{content:"+";font-size:20px;color:#1767a0}details[open] summary:before{content:"−"}
summary strong{flex:1;overflow-wrap:anywhere}details[open] summary{background:#edf4fa}
section{padding:1px 18px 18px}p{margin:8px 0}.scroll{overflow-x:auto}
table{width:100%;border-collapse:collapse;font-size:14px}th,td{text-align:left;border-bottom:1px solid #e5edf4;
padding:8px;vertical-align:top;overflow-wrap:anywhere}th{color:#48627b;background:#f4f7fa}
.green{color:#086c4d}.yellow,.warning{color:#8b5705}.red,.error{color:#ab3030}.not_annotated,.info{color:#53677b}
.tag{font-weight:600;font-size:13px;border-radius:5px;padding:3px 8px;background:#f0f4f7}
code{font:13px/1.55 Consolas,monospace}li{margin:6px 0;overflow-wrap:anywhere}ul{padding-left:20px}
svg{display:block;width:100%;min-width:720px;height:auto} .methods{background:#e7eff5;padding:14px 20px;border-radius:10px;margin-bottom:16px}
footer{color:#516980;font-size:13px;margin-top:24px}button,input{font:inherit;color:#184364;border:1px solid #c1d3e2;
padding:6px 11px;border-radius:6px;background:white}button{cursor:pointer}button:hover{background:#e5f2fc}
@media print{body{background:white}nav,button,input{display:none}details{break-inside:avoid}.scroll{overflow:visible}}
"""
_LABELS = {"green": "Ready", "yellow": "Warnings", "red": "Needs review", "not_annotated": "Not annotated"}


def _text(value):
    return escape(str(value)) if value is not None and value != "" else "—"


def _table(headers, rows):
    head = "".join(f"<th>{escape(h)}</th>" for h in headers)
    body = "".join("<tr>" + "".join(f"<td>{_text(c)}</td>" for c in row) + "</tr>" for row in rows)
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def sequence_section(seq, selected, variants, comparison, key, confirmed, expanded):
    status = selected.status if selected else "not_annotated"
    marker = (selected.gene_type if selected else "") or seq.gene_type
    species = seq.source_qualifiers.get("organism", "")
    label = _LABELS.get(status, status)
    parts = [f"""<details{' open' if expanded else ''}><summary><strong>{_text(seq.seq_id)}</strong>
    <span>{_text(species)}</span><span class="sub">{len(seq.seq):,} bp · {_text(marker)}</span>
    <span class="tag {_text(status)}">{_text(label)}</span></summary><section>"""]
    if confirmed:
        parts.append('<p class="red">Export confirmed with unresolved errors.</p>')
    if selected and getattr(selected, "review_history", []):
        parts.append("<h3>Review history · recorded snapshots</h3>")
        parts.append(_table(["UTC", "Reason", "Snapshot"], [
            (entry["date"], entry["reason"], entry["token"][:12]) for entry in selected.review_history]))
    if selected and selected.features:
        rows = []
        for feat in ordered_features(selected.features):
            segments = feat.parts if feat.strand == 1 else reversed(feat.parts)
            coords = ", ".join(f"{'<' if p.partial_low else ''}{p.start}..{'>' if p.partial_high else ''}{p.end}"
                               for p in segments)
            qualifiers = " · ".join(f"{k}={v}" for k, values in feat.qualifiers.items()
                                    if k != "codon_start" for v in values)
            rows.append((feat.ftype, "+" if feat.strand == 1 else "-", coords,
                         (feat.qualifiers.get("codon_start") or [""])[0], qualifiers))
        parts.append("<h3>Exported features</h3>")
        parts.append(_table(["Feature", "Strand", "Segments (1-based)", "codon_start", "Qualifiers"], rows))
    else:
        parts.append("<p>No feature table entry for this sequence.</p>")
    if variants:
        parts.append("<h3>Reference comparison</h3>")
        parts.append('<div class="scroll">' + structure_svg(len(seq.seq), variants, comparison.order, key) + '</div>')
        rows = []
        for k in comparison.order:
            r = variants[k]
            p = r.provenance
            role = " · ".join(x for x, yes in (("Selected", k == key),
                                              ("Recommended", k == comparison.recommended)) if yes)
            rows.append((k, role, p.reference, p.region,
                         metrics(p)["Alignment identity"],
                         comparison.support.get(k), comparison.sources.get(k), comparison.grades[k], _LABELS.get(r.status, r.status)))
        parts.append(_table(["Candidate", "Decision", "Reference", "Region", "Alignment", "Support", "Sources", "Grade", "Status"], rows))
        if len(variants) > 1:
            parts.append(f'<p class="sub">{_text(comparison.summary)}</p>')
        parts.append("<h3>Evidence &amp; quality control</h3>")
        measurements = []
        reasons = []
        origins = []
        findings = []
        history = []
        for k in comparison.order:
            result = variants[k]
            p = result.provenance
            measurements.append([k, *metrics(p).values()])
            reasons.append([k, comparison.reasons.get(k, comparison.summary)])
            origins.append([k, p.source, p.organism, p.reference, p.region, p.orientation, p.genome_label])
            for attempt in p.attempts:
                history.append([k, attempt.get("provider"), attempt.get("locus"), attempt.get("accession"),
                                attempt.get("region"), attempt.get("status"), ", ".join(attempt.get("errors", []))])
            findings.extend((k, issue.level, issue.code, issue.message) for issue in result.issues)
        if comparison.conflict:
            findings.append(("Consensus", "warning", "reference_disagreement", comparison.summary))
        parts.append(_table(["Candidate", *metrics(p)], measurements))
        parts.append(_table(["Candidate", "Source", "Organism", "Accession", "Window", "Orientation", "Locus"], origins))
        parts.append(_table(["Candidate", "Ranking evidence"], reasons))
        if history:
            parts.append("<h3>Genome candidates checked</h3>")
            parts.append(_table(["Candidate", "Database", "Locus", "Accession", "Window", "Status", "Errors"], history))
        if findings:
            parts.append(_table(["Candidate", "Level", "Code", "Finding"], findings))
        else:
            parts.append("<p>No findings recorded.</p>")
    return "".join(parts) + "</section></details>"


def report_html(sections, chosen, total, exported, threshold):
    generated = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    counts = Counter(r.status for r in chosen.values())
    counts["not_annotated"] = total - len(chosen)
    cards = f"<article>Sequences<b>{total}</b></article><article>In table<b>{exported}</b></article>"
    cards += "".join(f'<article>{title}<b class="{status}">{counts[status]}</b></article>'
                     for status, title in _LABELS.items())
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>MycoFACT · Annotation report</title><style>{_STYLE}</style></head>
<body><main><header><div><div class="brand">MycoFACT &nbsp; v{__version__}</div>
<h1>Annotation report</h1></div><span>Identity threshold &nbsp; <b>{threshold:g}%</b></span></header>
<div id="cards">{cards}</div>
{'<nav><a href="all_features.tbl">Feature table</a></nav>' if exported else ''}
<div class="line"><h2>Sequence review</h2><div class="line">
<input type="search" placeholder="ID, species or marker" aria-label="Search sequences">
<button type="button">Expand all</button></div></div>
<p class="sub">Open a sequence to review its features and references. Support counts eligible references matching both gene boundaries and target structure.</p>
{''.join(sections)}
<section class="methods"><h3>Methods &amp; interpretation</h3>
<p>MycoFACT {__version__} · Report generated {generated}. Automatic BLAST selection requires 100% query coverage.
Manual selections are checked by local alignment. Genome rescue uses same-species Gene, Protein and Assembly evidence when available.</p>
<p>Feature transfer uses input coordinates. The {threshold:g}% nucleotide gate uses mapped CDS exons for coding records
and the alignment for noncoding records. Protein identity below 95% triggers a warning.</p>
<p>Support counts matching eligible records. Sources counts concordant groups after deduplication. Shared accession,
sample, assembly or identical DNA can reduce independent support. A conflicting group cannot corroborate a full structure.</p>
<p>A · independently corroborated. B · limited evidence. C · review warnings, ambiguity or conflict.
D · failed validation. Grades describe evidence, not statistical confidence. A dash indicates unavailable evidence.</p></section>
<footer>Segment coordinates include both ends. &lt; and &gt; indicate partial boundaries.
Check all warnings and errors before submission.</footer></main>
<script>
const items = [...document.querySelectorAll('details')], input=document.querySelector('input'), button=document.querySelector('button');
input.oninput=()=>items.forEach(d=>d.hidden=!d.querySelector('summary').textContent.toLowerCase().includes(input.value.trim().toLowerCase()));
button.onclick=()=>{{const open=button.textContent==='Expand all';items.forEach(d=>d.open=open);button.textContent=open?'Collapse all':'Expand all'}};
</script></body></html>"""
