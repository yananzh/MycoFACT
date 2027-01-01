"""Shared, offline SVG for the Qt review and HTML export."""
from html import escape


def metrics(p):
    def pct(x):
        return "—" if x is None else ("<100%" if 0.99995 <= x < 1 else f"{x:.2%}")
    def blast(x):
        return "—" if x is None else ("<100%" if 99.995 <= x < 100 else f"{x:.2f}%")
    coverage = p.alignment_coverage
    d = p.coverage or {}
    if coverage is None and d.get("length") and "aligned" in d:
        coverage = d["aligned"] / d["length"]
    return {"BLAST identity": blast(p.pident), "BLAST coverage": blast(p.qcovs),
            "Query coverage": pct(coverage), "Alignment identity": pct(p.nt_identity),
            "CDS identity": pct(p.cds_identity), "Protein identity": pct(p.protein_identity)}


def structure_svg(length, variants, order, selected, differences_only=False):
    """Draw each feature on its own row. Ends are inclusive, coordinates on input strand."""
    colors = {"gene": "#4681bc", "CDS": "#08776e", "rRNA": "#8552a0"}
    def tracks(k):
        return [f for f in variants[k].features if f.parts and f.ftype in colors]
    def ends(f):
        return {(f.ftype, f.strand, side, pos, partial) for p in f.parts
                for side, pos, partial in (("left", p.start, p.partial_low), ("right", p.end, p.partial_high))}
    sets = [set().union(*(ends(f) for f in tracks(k))) for k in order if tracks(k)]
    shared = set()
    for kind in colors:
        present = [{e for e in row if e[0] == kind} for row in sets]
        known = [row for row in present if row]
        if known:
            shared.update(set.intersection(*known))
    frames = {str((f.qualifiers.get("codon_start") or ["1"])[0]) for k in order
              for f in tracks(k) if f.ftype == "CDS"}
    y = 66
    items = []
    def text(x, y, s, color="#243d54", size=13):
        items.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}">{escape(str(s))}</text>')
    def rect(x, y, w, h, color):
        items.append(f'<rect x="{x:.2f}" y="{y}" width="{w:.2f}" height="{h}" fill="{color}" rx="2"/>')
    def x(pos):
        return 206 + 660 * max(0, min(length, pos)) / max(length, 1)
    text(12, 20, "QUERY  /  bp", "#53677b", 12)
    for i in range(5):
        pos = 1 + round(i * (length-1) / 4)
        text(x(pos-1)-4, 20, pos)
    rect(206, 29, 660, 1, "#aec3d3")
    text(12, 47, "Orange marks differing boundaries.   + / − strand     < / > partial ends     Thin line = gap between segments", "#805200", 12)
    for k in order:
        fs = tracks(k)
        if differences_only:
            fs = [f for f in fs if ends(f) - shared or
                  (f.ftype == "CDS" and len(frames) > 1)]
        height = max(1, len(fs)) * 37 + 31
        rect(0, y-13, 920, height-6, "#e8f5f2" if k == selected else "#f3f6fa")
        text(12, y+4, ("Selected   " if k == selected else "") + k, "#075e62", 14)
        y += 23
        if not fs and tracks(k):
            note = "Known boundaries agree"
            if not any(f.ftype == "gene" for f in tracks(k)):
                note += " · gene unavailable"
            text(12, y, note)
            y += 37
        elif not fs:
            text(12, y, "No mapped gene, CDS or rRNA")
            y += 37
        for f in fs:
            color = colors[f.ftype]
            frame = (f.qualifiers.get("codon_start") or ["1"])[0]
            label = f.ftype + ("  +" if f.strand == 1 else "  −")
            text(12, y, label + (f"   frame {frame}" if f.ftype == "CDS" else ""), color)
            rect(x(f.start-1), y-5, max(1, x(f.end)-x(f.start-1)), 2, color)
            for p in f.parts:
                rect(x(p.start-1), y-10, max(2, x(p.end)-x(p.start-1)), 12, color)
            for _, _, side, pos, _ in sorted(ends(f)-shared):
                rect(x(pos-1 if side == "left" else pos)-2, y-13, 4, 18, "#d96b15")
            coords = ", ".join(f"{'<' if p.partial_low else ''}{p.start}..{'>' if p.partial_high else ''}{p.end}"
                               for p in f.parts)
            text(206, y+17, coords, "#385469", 12)
            y += 37
        y += 8
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="920" height="{y}" viewBox="0 0 920 {y}" '
            'font-family="Segoe UI, sans-serif" role="img" aria-label="Reference structures">'
            + "".join(items) + "</svg>")
