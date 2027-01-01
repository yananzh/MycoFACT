"""P4 注释审核页（§7.2，核心交互页）：两个列表——左侧基因名单，右侧注释结果列表
（该序列每个参考一行：Reference / Status / Identity / Issues / Use，点行查看该
variant，Use 列单选采纳，Issues 列悬停可见完整问题与建议）；feature 表格编辑后
600ms 防抖自动重验（无比对上下文的项目加载态禁编辑并给行内提示）；不提供行增删——
微调直接改导出的 .tbl 即可。红灯序列在导出页导出时确认后才能导出（确认弹窗见
page_export）。"""
import html
from datetime import datetime, timezone
from PyQt6.QtWidgets import QComboBox, QLineEdit, QCheckBox
from ...core.consensus import REVIEW_CODES, priority

from Bio.Data.CodonTable import TranslationError
from PyQt6.QtCore import Qt, QTimer, QByteArray
from PyQt6.QtSvgWidgets import QSvgWidget
from PyQt6.QtWidgets import QScrollArea
from ...services.structure_view import metrics, structure_svg
from PyQt6.QtGui import QColor, QTextCursor
from PyQt6.QtWidgets import (QAbstractItemView, QDialog, QHBoxLayout,
                             QHeaderView, QLabel, QListWidget, QListWidgetItem,
                             QMessageBox, QPlainTextEdit, QPushButton, QRadioButton,
                             QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from ...core.feature_transfer import _spliced_cds, resolve_transl_table
from ...core.models import Issue
from ...core.tbl_writer import tbl_text_from, write_tbl
from ...core.validator import (_match_ref_cds, _protein_aligner, _translate,
                               status_of, validate)
from ..widgets.feature_table import FeatureTable
from ..widgets.help import (STATUS_COLOR as _STATUS_COLOR,
                            STATUS_MARK as _STATUS_MARK,
                            show_page_help)
_SEVERITY = {"error": ("⛔ ", QColor("#cf222e")),
             "warning": ("⚠ ", QColor("#9a6700")),
             "info": ("ℹ ", QColor("#57606a"))}

# 已知问题 → 一句建议动作（§11：验证报告用自然语言解释）
HINTS = {
    "internal_stop": "Most often a frameshift: the query is missing or has an extra "
                     "base (check for sequencing errors). A wrong transl table can "
                     "also create false stop codons.",
    "exon_outside_aligned": "Normal for partial amplicons - your query simply does not "
                            "cover the whole gene. No action needed.",
    "exon_map_fail": "A reference exon has no counterpart in your sequence (indel/gap). "
                     "Review the affected segment manually.",
    "low_identity": "The reference may be too distant - pick a closer one in step 2, "
                    "or accept it knowingly.",
    "modifier_missing": "Fill the missing source qualifiers on the Import page "
                        "(batch apply) or edit the source row here.",
    "modifier_format": "Fix the format in the source row (see NCBI qualifier rules: "
                       "country, collection_date, lat_lon).",
    "country_unverified": "Check spelling against the official NCBI country list.",
    "seqid_invalid": "Rename the sequence on the Import page "
                     "(double-click its Seq ID in the sequence list).",
    "n_boundary": "Trim or resolve ambiguous N bases around the boundary before submission.",
    "transl_table_conflict": "Pick the intended genetic code for this CDS after checking "
                             "the reference record.",
    "no_start_codon": "Verify the 5' end is genuinely partial; otherwise the reference "
                      "annotation may be wrong.",
    "no_stop_codon": "Verify the 3' end is genuinely partial; otherwise the reference "
                     "annotation may be wrong.",
    "cds_phase": "A length that is not a multiple of three usually means a frameshift "
                 "(missing/extra base) - verify the sequence; only mark the end "
                 "partial if it genuinely is.",
    "protein_identity": "Protein differs a lot from the reference - it may be misannotated "
                        "or from a distant species.",
    "splice_site_noncanonical": "Fungal introns almost always start GT and end AG; check "
                                "the exon boundary against the alignment (View alignment).",
    "intron_too_short": "Introns under ~20 bp are unusual - the exon boundary is probably "
                        "shifted by a gap placement in the alignment.",
    "large_indel": "The query has a long insertion/deletion inside a coding segment - "
                   "confirm it is real (not a mis-alignment or a different paralog).",
    "reference_irregular": "The reference record flags this feature as a pseudogene or "
                           "coding exception - consider choosing a regular reference "
                           "in step 2.",
}


def _issues_tooltip(issues) -> str:
    """结果列表 Issues 列的悬停文本：完整问题清单（级别 + 说明 + 建议动作）。"""
    if not issues:
        return ""
    lines = []
    for i in issues:
        mark, _ = _SEVERITY.get(i.level, ("· ", None))
        line = f"{mark}{i.level.capitalize()}: {i.message}"
        hint = HINTS.get(i.code)
        if hint:
            line += f"\n   → {hint}"
        lines.append(line)
    text = "\n".join(lines)
    return text if len(text) <= 900 else text[:900].rstrip() + "…"


def _alignment_text(mapping, ref_seq, width: int = 60) -> str:
    """参考 vs 查询（RC 空间）逐列比对文本。

    列坐标逐列跟踪：行首标签为该行第一个有坐标列的真实参考/查询坐标；
    仅渲染对齐区间（端部侧翼不显示，内部 indel 完整展示）。
    三行前缀宽度一致（11 列），'|' 与碱基逐列对齐。
    """
    r_chars, q_chars, m_chars = [], [], []
    r_coord, q_coord = [], []          # 每列的参考/查询坐标（gap 列为 None）
    prev_re = prev_qe = None
    for (rs, re_, qs, qe) in mapping.blocks:
        if prev_re is not None:
            gref = rs - prev_re - 1            # 查询侧缺失（deletion）
            gq = qs - prev_qe - 1              # 查询侧插入（insertion）
            w = max(gref, gq)
            rseg = ref_seq[prev_re:rs - 1]
            qseg = mapping.query_seq[prev_qe:qs - 1]
            for j in range(w):
                r_have = j < gref
                q_have = j >= (w - gq)
                r_chars.append(rseg[j] if r_have else "-")
                q_chars.append(qseg[j - (w - gq)] if q_have else "-")
                m_chars.append(" ")
                r_coord.append(prev_re + 1 + j if r_have else None)
                q_coord.append(prev_qe + 1 + (j - (w - gq)) if q_have else None)
        for k in range(re_ - rs + 1):
            a = ref_seq[rs - 1 + k]
            b = mapping.query_seq[qs - 1 + k]
            r_chars.append(a)
            q_chars.append(b)
            m_chars.append("|" if a == b else " ")
            r_coord.append(rs + k)
            q_coord.append(qs + k)
        prev_re, prev_qe = re_, qe

    total = len(r_chars)
    out = []
    for i in range(0, total, width):
        chunk = range(i, min(i + width, total))
        r_lab = next((str(r_coord[j]) for j in chunk if r_coord[j] is not None), "-")
        q_lab = next((str(q_coord[j]) for j in chunk if q_coord[j] is not None), "-")
        out.append(f"R {r_lab:>7}  {''.join(r_chars[i:i + width])}")
        out.append(f"{'':>9}  {''.join(m_chars[i:i + width])}")
        out.append(f"Q {q_lab:>7}  {''.join(q_chars[i:i + width])}")
        out.append("")
    head = ("Orientation: reverse complement (query shown on its RC strand)"
            if mapping.orientation == "reverse" else "Orientation: forward")
    return head + "  (| = match)\n\n" + "\n".join(out)


def _codon_start(feat) -> int:
    """qualifier codon_start → int（qualifier 是用户可编辑文本，异常按 1 处理）。"""
    try:
        return int((feat.qualifiers.get("codon_start") or ["1"])[0])
    except (TypeError, ValueError):
        return 1


def _aligned_pair(a: str, b: str) -> tuple[str, str]:
    """全局比对两条蛋白（与 validator 蛋白回检同一比对器参数），
    返回等长的带 gap 串 (a', b')，供逐列并排展示。"""
    best = _protein_aligner().align(a, b)[0]     # 惰性：不得对结果集调用 len()
    t_arr, q_arr = best.aligned
    ta, qb = [], []
    prev_t = prev_q = 0
    for (ts, te), (qs, qe) in zip(t_arr, q_arr):
        # 块间为一侧缺失的 gap 区（块内已含错配列）：两侧都补齐到等宽，极端
        # 情况下两侧同时有残基时以较短一侧的 gap 数兜底，保证列数一致
        gap = max(ts - prev_t, qs - prev_q)
        ta.append("-" * (gap - (ts - prev_t)) + a[prev_t:ts])
        qb.append("-" * (gap - (qs - prev_q)) + b[prev_q:qs])
        ta.append(a[ts:te])
        qb.append(b[qs:qe])
        prev_t, prev_q = te, qe
    tail_t, tail_q = a[prev_t:], b[prev_q:]
    gap = max(len(tail_t), len(tail_q))
    ta.append(tail_t + "-" * (gap - len(tail_t)))
    qb.append(tail_q + "-" * (gap - len(tail_q)))
    return "".join(ta), "".join(qb)


def _pair_blocks(a: str, b: str, width: int = 60) -> str:
    """两条**已比对**（等长，含 gap '-'）蛋白序列的并排展示：R=参考 / Q=查询，
    行首为各自原始 1-based 残基位（gap 不计数），行宽 width，'|' 标记相同残基。"""
    out = []
    pos_a = pos_b = 1
    for i in range(0, len(a), width):
        ra, rb = a[i:i + width], b[i:i + width]
        marks = "".join("|" if x == y else " " for x, y in zip(ra, rb))
        # 三行前缀必须等宽（10 列）：否则 '|' 相对残基整体偏移（回归缺陷）
        out.append(f"R {pos_a:>6}  {ra}")
        out.append(f"{'':>8}  {marks}")
        out.append(f"Q {pos_b:>6}  {rb}")
        out.append("")
        pos_a += len(ra) - ra.count("-")
        pos_b += len(rb) - rb.count("-")
    return "\n".join(out).rstrip()


class AlignmentDialog(QDialog):
    def __init__(self, title: str, text: str, parent=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.resize(960, 640)
        v = QVBoxLayout(self)
        view = QPlainTextEdit()
        view.setObjectName("MonoViewer")   # QSS 等宽字体规则的目标（setFont 会被全局 QSS 覆盖）
        view.setReadOnly(True)
        view.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        view.setPlainText(text)
        view.moveCursor(QTextCursor.MoveOperation.Start)
        v.addWidget(view)
        b = QPushButton("Close")
        b.clicked.connect(self.accept)
        v.addWidget(b)


class PageReview(QWidget):
    title = "3. Review Annotation"
    help_key = "page_review"

    def __init__(self, win):
        super().__init__()
        self.win = win
        self.current: str | None = None
        outer = QVBoxLayout(self)
        outer.setContentsMargins(16, 16, 16, 16)
        outer.setSpacing(10)

        # ---- 顶部计数条：总览 ----
        ribbon = QHBoxLayout()
        self.lbl_ribbon = QLabel("")
        self.lbl_ribbon.setTextFormat(Qt.TextFormat.RichText)
        ribbon.addWidget(self.lbl_ribbon)
        ribbon.addStretch(1)
        queue = QPushButton("Batch review")
        queue.clicked.connect(self._batch_review)
        ribbon.addWidget(queue)
        outer.addLayout(ribbon)

        body = QHBoxLayout()
        left = QVBoxLayout()
        left.addWidget(QLabel("Sequences"))
        self.seq_list = QListWidget()
        self.seq_list.setMaximumWidth(300)   # 名单列不挤占 feature 表格
        self.seq_list.currentRowChanged.connect(self._on_seq_selected)
        left.addWidget(self.seq_list, 1)
        body.addLayout(left, 1)

        right = QVBoxLayout()
        # ---- Annotation results：右侧列表——左侧选中基因的全部注释结果，
        #      点行查看该 variant，Use 列单选采纳（导出与步骤状态取采纳者）----
        self.viewed_ref: str | None = None      # 当前查看的 variant（切换序列时回落采纳者）
        self._use_radios: list[QRadioButton] = []
        right.addWidget(QLabel("Annotation results"))
        self.variant_table = QTableWidget(0, 7)
        self.variant_table.setHorizontalHeaderLabels(
            ["Reference", "Status", "Identity", "Issues", "Use", "Support", "Grade"])
        self.variant_table.verticalHeader().setVisible(False)
        self.variant_table.setSelectionBehavior(
            QAbstractItemView.SelectionBehavior.SelectRows)
        self.variant_table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.variant_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.variant_table.horizontalHeader().setDefaultAlignment(
            Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
        self.variant_table.horizontalHeader().setSectionResizeMode(
            0, QHeaderView.ResizeMode.Stretch)
        self.variant_table.horizontalHeader().moveSection(5, 3)
        self.variant_table.horizontalHeader().moveSection(6, 4)
        self.variant_table.horizontalHeaderItem(6).setToolTip(
            "A: corroborated · B: limited support · C: review · D: QC error. Grades are not probabilities.")
        self.variant_table.setColumnWidth(6, 64)
        self.variant_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        for column, width in ((2, 80), (3, 90), (4, 50), (5, 82)):
            self.variant_table.setColumnWidth(column, width)
        self.variant_table.horizontalHeaderItem(5).setToolTip(
            "Matching gene and target structures / eligible references. Hover over a value for details.")
        self.variant_table.clicked.connect(self._on_variant_clicked)
        self.variant_table.itemDoubleClicked.connect(self._on_variant_double_clicked)
        right.addWidget(self.variant_table)
        self.consensus_label = QLabel()
        self.consensus_label.setTextFormat(Qt.TextFormat.PlainText)
        self.consensus_label.setWordWrap(True)
        self.consensus_label.hide()
        right.addWidget(self.consensus_label)

        # ---- 行内问题提示：当前查看 variant 的 error/warning 与建议动作，
        #      直接可见，不只藏在 Issues 列的悬停 tooltip 里 ----
        self.lbl_issues = QLabel("")
        self.lbl_issues.setTextFormat(Qt.TextFormat.RichText)
        self.lbl_issues.setWordWrap(True)
        self.lbl_issues.setVisible(False)
        right.addWidget(self.lbl_issues)

        self.feature_table = FeatureTable()
        self.feature_table.edited.connect(self._on_edited)
        right.addWidget(self.feature_table, 2)

        # ---- 工具栏：查看类与全局操作 ----
        toolbar = QHBoxLayout()
        b_align = QPushButton("View alignment")
        b_align.setToolTip("Reference vs query alignment, with match marks and "
                           "coordinates; includes the protein alignment when a "
                           "CDS can be translated")
        b_align.clicked.connect(self._show_alignment)
        self.b_ref_feat = QPushButton("View reference features")
        self.b_ref_feat.setToolTip("Show the reference record's own five-column feature table")
        self.b_ref_feat.clicked.connect(self._show_reference_features)
        self.b_structures = QPushButton("Compare structures")
        self.b_structures.clicked.connect(self._compare_structures)
        toolbar.addWidget(self.b_structures)
        toolbar.addWidget(b_align)
        toolbar.addWidget(self.b_ref_feat)
        b_help = QPushButton("Help")
        b_help.setToolTip("How to use this page: steps, terms, tips")
        b_help.clicked.connect(lambda: show_page_help("page_review", self))
        toolbar.addWidget(b_help)
        toolbar.addStretch(1)
        right.addLayout(toolbar)
        body.addLayout(right, 3)
        outer.addLayout(body, 1)

        # 项目加载态提示（无比对上下文 → 禁编辑，替代原 Re-validate 弹窗）
        self.lbl_project_hint = QLabel(
            "No alignment context is available for this result. Editing is disabled; "
            "re-annotate in step 2 to restore the alignment and enable editing.")
        self.lbl_project_hint.setObjectName("Hint")
        self.lbl_project_hint.setWordWrap(True)
        self.lbl_project_hint.setVisible(False)
        outer.addWidget(self.lbl_project_hint)

        # ---- 编辑后防抖自动重验 ----
        self._reval_timer = QTimer(self)
        self._reval_timer.setSingleShot(True)
        self._reval_timer.timeout.connect(self._auto_revalidate)
        self._pending = set()  # (seq_id, accession), independent of the visible row
        self._drafts = {}      # invalid/in-flight cell text survives page navigation

    # ---- variant 辅助（同序列多参考结果）----
    def _variants(self, sid: str) -> dict:
        return self.win.results.get(sid) or {}

    def _viewed_acc(self, sid: str) -> str | None:
        """当前查看的 variant accession；未显式切换时跟随采纳者。"""
        variants = self._variants(sid)
        if not variants:
            return None
        if self.viewed_ref in variants:
            return self.viewed_ref
        return self.win.chosen_accession(sid)

    def _viewed_result(self, sid: str):
        acc = self._viewed_acc(sid)
        return self._variants(sid).get(acc) if acc else None

    # ---- 计数条 ----
    def _update_ribbon(self):
        n = len(self.win.sequences)
        done = sum(1 for s in self.win.sequences if self.win.results.get(s.seq_id))
        g = y = e = 0
        for s in self.win.sequences:
            res = self.win.chosen_result(s.seq_id)
            if res is None:
                continue
            if res.status == "green":
                g += 1
            elif res.status == "yellow":
                y += 1
            else:
                e += 1
        self.lbl_ribbon.setText(
            f'<span style="color:#24292f">{n} sequences</span> · '
            f'<span style="color:#57606a">{done} annotated</span> &nbsp;&nbsp; '
            f'<span style="color:#1a7f37">✓ {g} ready</span> &nbsp; '
            f'<span style="color:#9a6700">⚠ {y} warnings</span> &nbsp; '
            f'<span style="color:#cf222e">✗ {e} need review</span>')

    # ---- 数据加载 ----
    def refresh(self):
        self._update_ribbon()
        keep = self.current          # clear() 会把 currentRow 重置为 -1，先记下原序列
        self.seq_list.blockSignals(True)
        self.seq_list.clear()
        for s in self.win.sequences:
            res = self.win.chosen_result(s.seq_id)
            state = res.status if res else "pending"
            mark = _STATUS_MARK.get(state, "○ not annotated")
            item = QListWidgetItem(f"{mark}  {s.seq_id}")
            item.setData(Qt.ItemDataRole.UserRole, s.seq_id)
            item.setForeground(QColor(_STATUS_COLOR.get(state, "#8b949e")))
            self.seq_list.addItem(item)
        self.seq_list.blockSignals(False)
        if self.seq_list.count():
            # 回到原序列（重新验证 / 确认导出 / 切页后浏览位置不丢）；不在了则回第一行
            row = next((i for i in range(self.seq_list.count())
                        if self.seq_list.item(i).data(Qt.ItemDataRole.UserRole) == keep), 0)
            self.seq_list.setCurrentRow(row)
        else:
            self.current = None
            self.viewed_ref = None
            self.load_result("")

    def _batch_review(self):
        if self.win._annotate_pending or not self.flush_validation():
            QMessageBox.warning(self, "Batch review", "Finish annotation and validate edits first.")
            return
        self.refresh()
        items = []
        for seq in self.win.sequences:
            result = self.win.chosen_result(seq.seq_id)
            if result and result.status == "yellow":
                issues = [i for i in result.issues if i.level == "warning"]
                items.append((seq.seq_id, result, priority(result), issues))
        if not items:
            QMessageBox.information(self, "Batch review", "No selected results have warnings.")
            return
        dialog = QDialog(self)
        dialog.setWindowTitle("Batch review · selected references")
        dialog.resize(940, 540)
        layout = QVBoxLayout(dialog)
        filters = QHBoxLayout()
        layout.addLayout(filters)
        marker, reason, level = QComboBox(), QComboBox(), QComboBox()
        for box, title, choices in (
                (marker, "All markers", sorted({r.gene_type for _, r, _, _ in items})),
                (reason, "All warnings", sorted({i.code for *_, issues in items for i in issues})),
                (level, "All priorities", ["High", "Medium", "Low"])):
            box.addItem(title)
            box.addItems(choices)
            filters.addWidget(box)
        table = QTableWidget(len(items), 6)
        table.setHorizontalHeaderLabels(["Sequence", "Marker", "Priority", "Reference", "Warnings", "Reviewed"])
        table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        layout.addWidget(table)
        note = QLineEdit()
        note.setPlaceholderText("Review reason (required). QC warnings remain active.")
        layout.addWidget(note)
        actions = QHBoxLayout()
        layout.addLayout(actions)
        select = QPushButton("Select visible")
        save = QPushButton("Record review")
        close = QPushButton("Close")
        for button in (select, save, close):
            actions.addWidget(button)
        close.clicked.connect(dialog.accept)
        tokens = {}
        items.sort(key=lambda row: ("High", "Medium", "Low").index(row[2]))
        for row, (sid, result, risk, issues) in enumerate(items):
            tokens[sid] = self.win.confirmation_token(sid)
            history = getattr(result, "review_history", [])
            current = history and history[-1]["token"] == tokens[sid]
            for col, value in enumerate((sid, result.gene_type, risk, self.win.chosen_accession(sid),
                                         ", ".join(i.code for i in issues), "Yes" if current else "No")):
                cell = QTableWidgetItem(value)
                cell.setToolTip("\n".join(i.message for i in issues) if col != 5 else
                                "\n".join(h["date"] + " " + h["reason"] for h in history))
                table.setItem(row, col, cell)
        table.resizeColumnsToContents()
        table.horizontalHeader().setSectionResizeMode(4, QHeaderView.ResizeMode.Stretch)

        def apply_filters():
            table.clearSelection()
            for row, (_, result, risk, issues) in enumerate(items):
                visible = ((not marker.currentIndex() or marker.currentText() == result.gene_type)
                           and (not level.currentIndex() or level.currentText() == risk)
                           and (not reason.currentIndex() or any(i.code == reason.currentText() for i in issues)))
                table.setRowHidden(row, not visible)

        def record():
            rows = [i.row() for i in table.selectionModel().selectedRows() if not table.isRowHidden(i.row())]
            if not rows or not note.text().strip():
                QMessageBox.warning(dialog, "Review", "Select rows and enter a reason.")
                return
            if any(tokens[items[n][0]] != self.win.confirmation_token(items[n][0]) for n in rows):
                QMessageBox.warning(dialog, "Review", "Results changed. Reopen the queue.")
                return
            for row in rows:
                sid, result, _, _ = items[row]
                result.review_history.append(dict(token=tokens[sid], date=datetime.now(timezone.utc).isoformat(),
                                                  reason=note.text().strip()))
            self.win.mark_dirty()
            self.win.exported = False
            dialog.accept()

        for box in (marker, level, reason):
            box.currentIndexChanged.connect(apply_filters)
        select.clicked.connect(table.selectAll)
        save.clicked.connect(record)
        table.cellDoubleClicked.connect(lambda row, col: self.seq_list.setCurrentRow(
            next(n for n, seq in enumerate(self.win.sequences) if seq.seq_id == items[row][0])))
        table.cellDoubleClicked.connect(dialog.accept)
        dialog.exec()

    def _refresh_seq_row(self, seq_id: str):
        """只刷新清单中该序列的状态行（自动重验时避免整表重建打断编辑）。"""
        res = self.win.chosen_result(seq_id)
        state = res.status if res else "pending"
        mark = _STATUS_MARK.get(state, "○ not annotated")
        for row in range(self.seq_list.count()):
            item = self.seq_list.item(row)
            if item.data(Qt.ItemDataRole.UserRole) == seq_id:
                item.setText(f"{mark}  {seq_id}")
                item.setForeground(QColor(_STATUS_COLOR.get(state, "#8b949e")))
                return

    def _on_seq_selected(self, row):
        if not (0 <= row < len(self.win.sequences)):
            return
        sid = self.win.sequences[row].seq_id
        self.current = sid
        self.viewed_ref = None       # 切换序列 → 回到查看其采纳的 variant
        self.load_result(sid)

    def load_result(self, seq_id: str):
        variants = self._variants(seq_id)
        if not variants:
            self.viewed_ref = None
            self._use_radios = []
            self.variant_table.setRowCount(0)
            self.variant_table.setVisible(False)
            self.consensus_label.hide()
            self.feature_table.setRowCount(0)
            self.feature_table.set_editable(False)
            self.lbl_project_hint.setVisible(False)
            self.lbl_issues.setVisible(False)
            return
        if self.viewed_ref not in variants:
            self.viewed_ref = self.win.chosen_accession(seq_id)
        self._populate_variant_table(seq_id)
        self._update_issues_hint(seq_id)
        res = variants[self.viewed_ref]
        # 无比对上下文（项目加载态）→ 禁编辑并给出常驻提示
        editable = res.detail is not None
        self.feature_table.set_editable(editable)
        self.lbl_project_hint.setVisible(not editable and not getattr(res.provenance, "coverage", {}))
        self.feature_table.build_from_features(res.features)
        draft = self._drafts.get((seq_id, self.viewed_ref))
        if draft is not None and draft[0] is res:
            self.feature_table._loading = True
            try:
                for row, cells in enumerate(draft[1]):
                    for col, value in enumerate(cells):
                        self.feature_table.item(row, col).setText(value)
            finally:
                self.feature_table._loading = False

    # ---- Annotation results ----
    def _compare_structures(self):
        if not self.current or not self.flush_validation():
            return
        seq = next(s for s in self.win.sequences if s.seq_id == self.current)
        comp = self.win.compare_references(self.current)
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Compare structures · {seq.seq_id}")
        layout = QVBoxLayout(dlg)
        summary = QLabel(comp.summary)
        summary.setWordWrap(True)
        layout.addWidget(summary)
        scroll = QScrollArea()
        view = QSvgWidget()
        differences = QCheckBox("Show differing features only")
        layout.addWidget(differences)

        def draw(checked=False):
            svg = structure_svg(len(seq.seq), self._variants(self.current), comp.order,
                                self.win.chosen_accession(self.current), checked)
            view.load(QByteArray(svg.encode()))
            view.resize(view.renderer().defaultSize())

        differences.toggled.connect(draw)
        draw()
        scroll.setWidget(view)
        layout.addWidget(scroll)
        dlg.resize(980, min(720, view.height() + 105))
        dlg.exec()

    def _populate_variant_table(self, seq_id: str):
        """结果列表：该序列的每个参考一行（按选择排名序）；点行查看该 variant，
        Use 列单选采纳，Issues 列悬停查看完整问题清单。"""
        variants = self._variants(seq_id)
        comparison = self.win.compare_references(seq_id)
        accs = comparison.order
        best = comparison.recommended
        prefix = f"Recommended: {best}   ·   " if best else ""
        self.consensus_label.setText(prefix + comparison.summary)
        self.consensus_label.setStyleSheet("color: " + ("#9a6700" if comparison.conflict else "#1b5a9c"))
        self.consensus_label.setToolTip(comparison.reasons.get(best, ""))
        self.consensus_label.setVisible(len(accs) > 1 and self.win._annotate_pending == 0)
        self.variant_table.setColumnHidden(5, len(accs) < 2)
        chosen_acc = self.win.chosen_accession(seq_id)
        self.variant_table.setRowCount(0)
        self.variant_table.setVisible(True)
        self._use_radios = []
        for acc in accs:
            res = variants[acc]
            row = self.variant_table.rowCount()
            self.variant_table.insertRow(row)
            self.variant_table.setItem(row, 0, QTableWidgetItem(acc))
            self.variant_table.item(row, 0).setToolTip(acc)
            vote = QTableWidgetItem(comparison.support.get(acc, "—"))
            vote.setToolTip(comparison.reasons.get(acc, comparison.summary))
            if acc == best:
                vote.setForeground(QColor("#1b5a9c"))
                font = vote.font()
                font.setBold(True)
                vote.setFont(font)
            self.variant_table.setItem(row, 5, vote)
            grade = QTableWidgetItem(comparison.grades[acc])
            grade.setToolTip(comparison.reasons.get(acc, comparison.summary))
            self.variant_table.setItem(row, 6, grade)
            st = QTableWidgetItem(_STATUS_MARK.get(res.status, res.status))
            st.setForeground(QColor(_STATUS_COLOR.get(res.status, "#24292f")))
            self.variant_table.setItem(row, 1, st)
            prov = getattr(res, "provenance", None)
            if prov and prov.source == "genome":
                label = self.variant_table.item(row, 0)
                label.setData(Qt.ItemDataRole.UserRole, acc)
                label.setText(f"{acc} → {prov.reference}")
                label.setToolTip(f"{acc} → {prov.reference} ({prov.region}) · {prov.genome_label}")
            ident = getattr(prov, "nt_identity", None) if prov else None
            identity = QTableWidgetItem(("<100%" if .9995 <= ident < 1 else f"{ident:.1%}") if ident is not None else "-")
            if prov:
                lines = [f"{k}  {v}" for k, v in metrics(prov).items()]
                lines.append(f"QC threshold  {self.win.make_config().identity_threshold:g}%")
                identity.setToolTip("\n".join(lines))
            self.variant_table.setItem(row, 2, identity)
            n_err = sum(1 for i in res.issues if i.level == "error")
            n_warn = sum(1 for i in res.issues if i.level == "warning")
            issues_item = QTableWidgetItem(
                f"{len(res.issues)}"
                + (f" ({n_err}E/{n_warn}W)" if res.issues else ""))
            issues_item.setToolTip(_issues_tooltip(res.issues))
            if n_err:
                issues_item.setForeground(QColor("#cf222e"))
            elif n_warn:
                issues_item.setForeground(QColor("#9a6700"))
            self.variant_table.setItem(row, 3, issues_item)
            use = QRadioButton()
            use.setChecked(acc == chosen_acc)   # 先设状态再连信号，避免误触发采纳
            use.setToolTip("Use this result for export")
            use.toggled.connect(lambda on, a=acc: self._on_use_toggled(on, a))
            self.variant_table.setCellWidget(row, 4, use)
            self._use_radios.append(use)
        # Measure Qt's styled header and rows in logical pixels, including DPI scaling.
        table = self.variant_table
        header = table.horizontalHeader().sizeHint().height()
        rows = sum(table.rowHeight(i) for i in range(min(6, table.rowCount())))
        table.setFixedHeight(header + rows + 2 * table.frameWidth() + 2)
        if self.viewed_ref in accs:      # 当前查看行保持选中
            self.variant_table.selectRow(accs.index(self.viewed_ref))

    def _update_issues_hint(self, seq_id: str):
        """行内提示当前查看 variant 的 error/warning（error 优先，附建议动作）。"""
        res = self._viewed_result(seq_id)
        issues = [i for i in (res.issues if res else [])
                  if i.level in ("error", "warning")]
        if not issues:
            self.lbl_issues.setText("")
            self.lbl_issues.setVisible(False)
            return
        shown, rest = issues[:3], issues[3:]
        lines = []
        for i in shown:
            mark, color = (("⛔", "#cf222e") if i.level == "error" else ("⚠", "#9a6700"))
            message = i.message
            if i.code == "pipeline" and getattr(res.provenance, "coverage", {}):
                message = message.partition(" Genome lookup:")[0]
                message += " Open View alignment for end details. Hover over Issues for the full report."
            line = f"<span style='color:{color}'><b>{mark} {html.escape(message)}</b>"
            hint = HINTS.get(i.code)
            if hint:
                line += f"<br>&nbsp;&nbsp;→ {html.escape(hint)}"
            lines.append(line + "</span>")
        if rest:
            lines.append(f"<span style='color:#57606a'>+{len(rest)} more - hover the "
                         "Issues column for the full list</span>")
        self.lbl_issues.setText("<br>".join(lines))
        self.lbl_issues.setVisible(True)

    def _on_use_toggled(self, on: bool, acc: str):
        """Use 列单选：勾选即采纳该 variant（导出与步骤状态随之切换）。"""
        if not on:
            return
        sid = self.current
        if not sid or acc not in self._variants(sid):
            return
        if acc != self.win.chosen_accession(sid):
            self._adopt(acc)

    def _on_variant_clicked(self, index):
        """点结果列表行 → 切换查看该 variant（feature 表 / Confirm 随之刷新）。"""
        sid = self.current
        if not sid or not index.isValid():
            return
        acc_item = self.variant_table.item(index.row(), 0)
        acc = (acc_item.data(Qt.ItemDataRole.UserRole) or acc_item.text()) if acc_item else None
        if acc and acc != self.viewed_ref and acc in self._variants(sid):
            self.viewed_ref = acc
            self.load_result(sid)

    def _on_variant_double_clicked(self, item):
        acc_item = self.variant_table.item(item.row(), 0)
        if acc_item:
            self._adopt(acc_item.data(Qt.ItemDataRole.UserRole) or acc_item.text())

    def _adopt(self, acc: str):
        sid = self.current
        if not sid or acc not in self._variants(sid):
            return
        self.viewed_ref = acc
        self.win.invalidate_result(sid)
        self.win.chosen_ref[sid] = acc
        self.win.log(f"[{sid}] Adopted annotation from {acc}")
        self.win._reconcile_gene_types()     # 采纳者变化 → 序列基因型标签随之校正
        self.load_result(sid)            # 重建结果列表 / 清单标记 / 计数条
        self.win._refresh_nav()
        self.win.page_export.refresh()

    # ---- 编辑重验 ----
    def _on_edited(self):
        res = self._viewed_result(self.current) if self.current else None
        if res is None or res.detail is None:
            return
        key = (self.current, self._viewed_acc(self.current))
        self._drafts[key] = (res, [[self.feature_table.item(r, c).text()
                                   for c in range(self.feature_table.columnCount())]
                                  for r in range(self.feature_table.rowCount())])
        self.win.invalidate_result(self.current)
        res.validation_pending = True
        res.status = "pending"
        try:
            res.features = self.feature_table.to_features()
        except ValueError as ex:
            res.edit_error = str(ex)
            self.win.log(f"⚠ Invalid edit: {ex}")
            res.status = "red"
            res.issues = list(res.detail.base_issues) + [Issue("error", "edit_invalid", str(ex))]
        else:
            res.edit_error = ""
            res.issues = list(res.detail.base_issues) + [Issue(
                "info", "validation_pending", "Edited annotation is waiting for validation")]
            res.tbl_text = tbl_text_from(res.features, res.seq_id)
        self._pending.add(key)
        self._populate_variant_table(self.current)
        self._refresh_seq_row(self.current)
        self._update_issues_hint(self.current)
        self.win.update_summary()
        self._reval_timer.start(600)

    def _validate_result(self, sid, acc):
        res = self._variants(sid).get(acc)
        if res is None:
            self._pending.discard((sid, acc))
            self._drafts.pop((sid, acc), None)
            return True
        if getattr(res, "edit_error", ""):
            return False
        if res.detail is None:
            return True  # saved results are read-only until re-annotated
        s = next((x for x in self.win.sequences if x.seq_id == sid), None)
        if s is None:
            return True
        old_issues = [(i.level, i.code, i.message) for i in res.issues if i.code not in REVIEW_CODES]
        issues = validate(s, res.features, res.detail.mapping, res.detail.ref_features,
                          res.detail.ref_seq, res.detail.preset, self.win.make_config(),
                          provenance=res.provenance)
        res.issues = list(res.detail.base_issues) + issues
        res.status = status_of(res.issues)
        res.validation_pending = False
        res.tbl_text = tbl_text_from(res.features, sid)
        if old_issues != [(i.level, i.code, i.message) for i in res.issues]:
            self.win.invalidate_result(sid)
        self._pending.discard((sid, acc))
        self._drafts.pop((sid, acc), None)
        return True

    def _auto_revalidate(self):
        self._reval_timer.stop()
        for sid, acc in list(self._pending):
            self._validate_result(sid, acc)
            self.win.compare_references(sid)
            self._refresh_seq_row(sid)
        if self.current:
            self._populate_variant_table(self.current)
            self._update_issues_hint(self.current)
        self._update_ribbon()
        self.win.update_summary()

    def flush_validation(self, chosen_only=False):
        """Validate model snapshots before export/save; never read another visible row."""
        self._auto_revalidate()
        valid = True
        for s in self.win.sequences:
            variants = self._variants(s.seq_id)
            accs = ([self.win.chosen_accession(s.seq_id)] if chosen_only else list(variants))
            for acc in accs:
                valid = self._validate_result(s.seq_id, acc) and valid
            self.win.compare_references(s.seq_id)
        return valid

    def clear_edits(self):
        self._reval_timer.stop()
        self._pending.clear()
        self._drafts.clear()

    def _recheck_all(self):
        """用当前设置重查全部已注释序列的全部 variant（如改了 identity threshold 后）。"""
        self.flush_validation()
        n = sum(res.detail is not None for variants in self.win.results.values()
                for res in variants.values())
        self.refresh()
        if self.current:
            self._update_issues_hint(self.current)
        self.win.log(f"Re-checked {n} result variant(s) with current settings")

    def _reference_features_text(self):
        """参考记录自身的五列 feature table（不含 source，只读对照用）。"""
        res = self._viewed_result(self.current) if self.current else None
        if res is None or res.detail is None:
            return None
        d = res.detail
        features = [f for f in d.ref_features if f.ftype != "source"]
        acc = res.provenance.reference or "reference"
        return write_tbl(features, acc)

    def _show_reference_features(self):
        text = self._reference_features_text()
        if text is None:
            QMessageBox.information(self, "No reference features",
                                    "The current result lacks alignment context (loaded from "
                                    "a project file). Re-annotate in step 2 first.")
            return
        acc = self._viewed_result(self.current).provenance.reference or "reference"
        dlg = AlignmentDialog(f"Reference features - {acc}", text, self)
        dlg.exec()

    # ---- 蛋白比对（View alignment 附加节）----
    def _protein_alignment_text(self, res):
        """参考 vs 查询的蛋白比对文本（逐 CDS）；无任何可翻译 CDS 时返回 None。

        CDS 配对（ref_key → 参考 CDS）、密码表解析与翻译全部复用 validator 蛋白
        回检的同一套逻辑——弹窗里展示的就是蛋白回检实际比较的两条序列，用户据此
        直观核对 internal_stop / protein_identity 等告警。查询侧按宿主序列原方向
        拼接翻译（与 mapping 的 RC 空间无关）；末位终止符不展示，内部终止子保留
        （移框排查时肉眼可见）。
        """
        d = res.detail
        if d is None:
            return None
        seq_in = next((x for x in self.win.sequences
                       if x.seq_id == res.seq_id), None)
        if seq_in is None:
            return None
        user_table = self.win.make_config().user_transl_table
        ref_cds = [f for f in d.ref_features if f.ftype == "CDS"]
        sections = []
        for f in res.features:
            if f.ftype != "CDS":
                continue
            ref_f = _match_ref_cds(f, ref_cds)
            table, _conflict, _certain = resolve_transl_table(
                ref_f, d.preset, user_table)
            if ref_f is None or table is None:
                continue
            try:
                aa = _translate(_spliced_cds(f.parts, f.strand, seq_in.seq)[
                    _codon_start(f) - 1:], table)
                ref_aa = _translate(_spliced_cds(ref_f.parts, ref_f.strand,
                                                 d.ref_seq)[_codon_start(ref_f) - 1:],
                                    table)
            except TranslationError:
                continue
            if not aa or not ref_aa:
                continue
            aa = aa[:-1] if aa.endswith("*") else aa
            ref_aa = ref_aa[:-1] if ref_aa.endswith("*") else ref_aa
            coords = ", ".join(f"{p.start}..{p.end}" for p in f.parts)
            extra = f", codon_start {_codon_start(f)}" if _codon_start(f) != 1 else ""
            sections.append(
                f"Protein alignment - CDS {coords} (transl_table {table}{extra})\n"
                f"reference vs query · global alignment · | = identical residue\n\n"
                + _pair_blocks(*_aligned_pair(ref_aa, aa)))
        return "\n".join(sections) if sections else None

    def _coverage_text(self, res):
        data = getattr(res.provenance, "coverage", {})
        if not data:
            return ""
        seq = next(s.seq for s in self.win.sequences if s.seq_id == self.current)
        lines = ["Unaligned ends in the original FASTA direction", ""]
        for d in [data, *data.get("genome_attempts", [])]:
            lines.append(d.get("reference", res.provenance.reference) + "  " + d.get("source", ""))
            if "aligned" not in d:
                lines.append("No reliable aligned interval.")
                continue
            five, three = d["five"], d["three"]
            lines.append(f"{d['orientation']}  {d['aligned']}/{d['length']} bp "
                         f"({d['aligned']/d['length']:.2%})")
            lines.append(f"5'  {five} bp  {seq[:five] or '-'}")
            lines.append(f"3'  {three} bp  {seq[len(seq)-three:] or '-'}")
            lines.append("")
        lines.append("Check the original trace and reference. No bases were removed.")
        return "\n".join(lines)

    def _show_alignment(self):
        res = self._viewed_result(self.current) if self.current else None
        if res is not None and (diagnosis := self._coverage_text(res)):
            AlignmentDialog("Query coverage", diagnosis, self).exec()
            return
        if res is None or res.detail is None:
            QMessageBox.information(self, "No alignment",
                                    "Missing alignment context (annotate in this session first).")
            return
        text = _alignment_text(res.detail.mapping, res.detail.ref_seq)
        prot = self._protein_alignment_text(res)
        if prot:
            text += "\n\n\n" + prot
        dlg = AlignmentDialog("Reference vs Query - alignment view", text, self)
        dlg.exec()
