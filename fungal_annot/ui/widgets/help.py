"""简明帮助：四页操作步骤、全流程概览和就地术语解释，共用 HTML 弹窗。"""
from PyQt6.QtWidgets import (QDialog, QDialogButtonBox, QFrame, QHBoxLayout,
                             QTextBrowser, QVBoxLayout)

# ---- 调色板（与主窗口步骤条/红绿灯状态色一致）----
ACCENT = "#2D7DD2"          # 当前步骤/主按钮的品牌蓝
ACCENT_DARK = "#1B5A9C"     # 标题深蓝
MUTED = "#57606a"
GREEN = "#1a7f37"
YELLOW = "#9a6700"
RED = "#cf222e"

# 红绿灯状态的配色与动作化文案（第 3/4 页共用；页面代码 import 这两个）
STATUS_COLOR = {"green": GREEN, "yellow": YELLOW, "red": RED, "pending": MUTED}
STATUS_MARK = {"green": "✓ Ready", "yellow": "⚠ Warnings", "red": "✗ Needs review",
               "pending": "○ Awaiting validation"}

# "Marker" 列的就地解释（第 1/2/4 页共用）：说明自动判定机制与其影响
MARKER_HINT = ("Marker inferred from BLAST titles or reference annotation; controls "
               "transferred features and genetic code. 'auto-detect' means not yet identified.")

# 提交免责声明（APP_GUIDE / 旧 About / 新 About 弹窗共用一句，避免多处漂移）
DISCLAIMER = ("Results are drafting aids - verify against current NCBI rules "
              "before submitting.")


# ---- 渲染基建：小块拼装 ----------------------------------------------------
_SUBMISSION_LINKS = (
    '<a href="https://submit.ncbi.nlm.nih.gov/subs/genbank/">'
    'NCBI BankIt submission portal</a>',
    '<a href="https://www.ncbi.nlm.nih.gov/genbank/feature_table/">'
    'NCBI feature-table guide</a>',
)


# ---- 渲染基建：弹窗外壳 ----------------------------------------------------
_DOC_CSS = f"""
body {{ color: #24292f; }}
h3 {{ color: {ACCENT_DARK}; font-size: 11.5pt; margin: 11px 0 5px 0; }}
p {{ margin: 4px 0 7px 0; }}
li {{ margin: 3px 0; }}
code {{ color: #143b63; background-color: #edf4fc; font-weight: 600; }}
a {{ color: {ACCENT_DARK}; }}
td {{ vertical-align: top; }}
"""


def _wrap(title: str, subtitle: str, body: str) -> str:
    banner = f"""
    <table width="100%" cellspacing="0" cellpadding="14"><tr bgcolor="#edf5ff"><td>
    <span style="color:{ACCENT_DARK}; font-size:9pt; font-weight:600;">{subtitle}</span><br>
    <span style="color:#152f4c; font-size:16pt; font-weight:600;">{title}</span>
    </td></tr></table>"""
    return f"<style>{_DOC_CSS}</style>{banner}{body}"


def _help_dialog(title: str, html: str, size: tuple, parent=None) -> QDialog:
    """统一样式帮助弹窗：浅色标题栏+ 可滚动正文 + Close。"""
    dlg = QDialog(parent)
    dlg.setWindowTitle(title)
    dlg.resize(*size)
    v = QVBoxLayout(dlg)
    v.setContentsMargins(0, 0, 0, 0)
    v.setSpacing(0)
    browser = QTextBrowser()
    browser.setOpenExternalLinks(True)  # 官方文档在默认浏览器打开，页内目录仍就地跳转
    browser.setFrameShape(QFrame.Shape.NoFrame)
    browser.setStyleSheet("QTextBrowser { background: white; border: none; }")
    browser.document().setDocumentMargin(18)
    browser.setHtml(html)
    v.addWidget(browser, 1)
    row = QHBoxLayout()
    row.setContentsMargins(12, 6, 12, 8)
    bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
    bb.rejected.connect(dlg.reject)
    row.addWidget(bb)
    v.addLayout(row)
    return dlg


# ---- 页面指南：操作步骤与关键提示 ----
_PAGE_META = {
    "page_import": ("Import &amp; BLAST", "Step 1 of 4"),
    "page_reference": ("Select Reference", "Step 2 of 4"),
    "page_review": ("Review Annotation", "Step 3 of 4"),
    "page_export": ("Export Results", "Step 4 of 4"),
}

_FASTA = "<code>&gt;Seq01 [organism=Colletotrichum karstii] [isolate=G2]</code>"
_GENOME = """<p>When no eligible match is available or all regular candidates fail QC, MycoFACT checks the same species
in NCBI <b>Gene</b>, <b>Protein</b> (CDS only) and <b>Assembly</b>, in order.
The query must still align end to end. No bases are added.</p>"""
_STATUS = f"""
<table width="100%" cellpadding="3" cellspacing="0">
<tr><td width="28%" style="color:{GREEN}"><b>Ready</b></td><td>Checks passed. Verify the annotation.</td></tr>
<tr><td style="color:{YELLOW}"><b>Warnings</b></td><td>Read the issues. Verify any genomic reference.</td></tr>
<tr><td style="color:{RED}"><b>Needs review</b></td><td>Fix errors or confirm unresolved ones at export.</td></tr>
<tr><td style="color:{MUTED}"><b>Awaiting validation</b></td><td>Wait for checks to finish. Correct invalid cells.</td></tr>
</table>"""

PAGE_HELP = {
    "page_import": ("How to use: Import & BLAST", f"""
<h3>Prepare your sequences</h3>
<p>Check Sanger traces and trim low-quality ends. Give each sequence a unique ID.
Put the DNA on the line below its FASTA header.</p>
<p>{_FASTA}</p>
<p><b>Species</b> reads the organism tag. A dash means no species was supplied.
The species guides the genome search.</p>
<h3>Run BLAST</h3>
<p>Set your NCBI email in <b>Settings</b>. Paste DNA or FASTA, drag in files,
or choose <b>Browse</b>. Click <b>BLAST</b> to import and search online.</p>
<p><b>Example</b> loads three records. <b>STOP</b> cancels searches.
<b>Clear</b> removes the input and imported sequences.</p>
"""),
    "page_reference": ("How to use: Select Reference", f"""
<h3>Choose a close match</h3>
<p>Select a sequence and check <b>1–5 references</b> (default 5). Only eligible hits with 100% query coverage are preselected.
If none qualify, supply species and email for automatic genome lookup or select a hit manually. Hover over a grey accession to see why it ranks lower.</p>
<p>Click <b>Start Annotation</b> to compare results.</p>
<h3>When coverage is incomplete</h3>
{_GENOME}
<p>Supply <code>[organism=Genus species]</code> in the FASTA header.
If the species comes from the reference, verify it manually in step 3.</p>
"""),
    "page_review": ("How to use: Review Annotation", f"""
<h3>Compare and select</h3>
<p><b>Support</b> counts eligible references with matching gene boundaries and CDS or RNA structure.
Hover over Identity for BLAST, alignment, CDS and protein metrics. Ranking counts duplicate sources once.
Use <b>Compare structures</b> to inspect orange boundary differences and strand direction.</p>
<p><b>Grade</b> A corroborated · B limited evidence · C review · D QC error.
A missing gene for a CDS or a reference conflict triggers a review warning. Hover over Support for target, known gene, availability, frame, boundary and independent evidence.
Missing gene annotations among candidates require two independent, directly aligned CDS ends and matching genes for informational status.
Use <b>Batch review</b> to filter warnings by priority, marker or reason. Double-click to inspect a sequence.
Recording a reason preserves QC and attaches it to the selected result snapshot. Check <b>Recommended</b> against <b>Issues</b>, then select <b>Use</b> to export.</p>
<p>An arrow indicates a genomic reference. <b>View alignment</b> shows unmatched query ends
when coverage fails.</p>
{_STATUS}
<h3>Edit features</h3>
<p>Coordinates start at 1. Use <code>&lt;1..300, 401..520</code> for a split feature
with an incomplete low end. Enter one <code>key: value</code> qualifier per line.</p>
<p>New projects retain editable alignments. Re-annotate older read-only results to enable editing.</p>
"""),
    "page_export": ("How to use: Export Results", f"""
<h3>Check your selection</h3>
<p>Verify the result chosen with <b>Use</b> for each sequence. Choose an output folder
and click <b>Export Results</b>. Review red results before confirming.</p>
<h3>Find your files</h3>
<p>Open <code>annotation_report.html</code> to inspect selected features and compare
references offline. <code>all_features.tbl</code> combines all sequences with features.</p>
<p>Reopen <code>MycoFACT_project.json</code> to edit and revalidate saved alignments.
For an interrupted batch use <b>File → Recover batch</b>, then <b>Retry failed or unfinished tasks</b>.</p>
<h3>Submit to NCBI</h3>
<p>Pair the table with the matching FASTA IDs. Enter organism and source details in the
{_SUBMISSION_LINKS[0]}.</p>
"""),
}


def build_page_help_dialog(term: str, parent=None) -> QDialog:
    """构建页面指南弹窗（统一样式、可滚动）；供 show_page_help 与测试使用。"""
    title, body = PAGE_HELP[term]
    page, subtitle = _PAGE_META[term]
    html = _wrap(page, subtitle, body)
    height = 500 if term in ("page_review", "page_export") else 460
    return _help_dialog(title, html, (640, height), parent)


def show_page_help(term: str, parent=None):
    """弹出当前页的简明操作指南。"""
    build_page_help_dialog(term, parent).exec()


# ---- 术语词条（就地解释）：统一弹窗样式 ----
HELP = {
    "partial": ("Partial feature",
                "<p>A feature can extend beyond a sequenced fragment even when the entire "
                "query aligns. <code>&lt;1</code> marks an incomplete low end and "
                "<code>&gt;520</code> an incomplete high end.</p>"),
    "codon_start": ("codon_start",
                    "<p>For a CDS missing its 5′ end, count from the first base in the coding "
                    "direction. The first complete codon starts at base <b>1</b>, "
                    "<b>2</b> or <b>3</b>. Check the frame against the reference.</p>"),
    "transl_table": ("Genetic code (transl_table)",
                     "<p>Check the reference genetic code before translating a CDS. "
                     "Common codes include <b>1</b> (standard), <b>12</b> (alternative yeast), "
                     "<b>4</b> (mold mitochondria) and <b>3</b> (yeast mitochondria).</p>"),
    "identity": ("Identity threshold",
                 "<p>MycoFACT checks nucleotide identity across CDS exons when present, "
                 "or across the full alignment otherwise. BLAST identity can differ.</p>"
                 "<p>Results below the threshold in <b>Settings</b> (default <b>97%</b>) "
                 "need review.</p>"),
}


def build_term_help_dialog(term: str, parent=None) -> QDialog:
    """构建术语词条弹窗（统一样式）；供 show_help 与测试使用。"""
    title, body = HELP[term]
    html = _wrap(title, "Glossary", body)
    return _help_dialog(title, html, (540, 260), parent)


def show_help(term: str, parent=None):
    """按词条名弹出富文本术语解释（issue 行点击等入口共用）。"""
    build_term_help_dialog(term, parent).exec()


# ---- 全软件使用指南（菜单 Guide）----
APP_GUIDE = ("User Guide", f"""
<h3>Before you start</h3>
<p>Set your NCBI email in <b>Settings</b>. Use unique FASTA IDs and include the species when known.</p>
<p>{_FASTA}</p>
<h3>From FASTA to a feature table</h3>
<table width="100%" cellspacing="0" cellpadding="3">
<tr><td width="28%"><b>1 &nbsp; Import &amp; BLAST</b></td><td>Load FASTA or try <b>Example</b>, then click <b>BLAST</b>.</td></tr>
<tr><td><b>2 &nbsp; Select Reference</b></td><td>Choose 1–5 matches and click <b>Start Annotation</b>.</td></tr>
<tr><td><b>3 &nbsp; Review Annotation</b></td><td>Check issues and select <b>Use</b> for one result per sequence.</td></tr>
<tr><td><b>4 &nbsp; Export Results</b></td><td><b>Export Results</b> saves <code>all_features.tbl</code>, an offline HTML report and a project.</td></tr>
</table>
<h3>Genome search</h3>
{_GENOME}
<h3>Review status</h3>
{_STATUS}
<h3>Save and resume</h3>
<p><b>File → Save</b> stores your project. Use <b>Open</b> to resume saved alignments. For interrupted runs choose <b>File → Recover batch</b> and retry unfinished tasks.</p>
<p>{_SUBMISSION_LINKS[0]} &nbsp; · &nbsp; {_SUBMISSION_LINKS[1]}</p>
""")

_APP_SUBTITLE = "MycoFACT  /  User Guide"


def build_app_guide_dialog(parent=None) -> QDialog:
    """构建全软件使用指南弹窗（菜单 Guide 的内容）。"""
    title, body = APP_GUIDE
    html = _wrap("Annotate fungal markers", _APP_SUBTITLE, body)
    return _help_dialog(title, html, (740, 680), parent)


def show_app_guide(parent=None):
    """弹出全软件使用指南（菜单 Guide）。"""
    build_app_guide_dialog(parent).exec()
