"""P5 导出页（§7.2 + 多参考对比）：汇总表、输出目录、导出（红灯需确认后放行）。

界面导出合并表 all_features.tbl、离线 HTML 报告 和项目文件。
organism 等来源信息在门户表单录入，因此 table2asn 预检不适用，已移除。
"""
import os

from PyQt6.QtCore import Qt, QUrl
from PyQt6.QtGui import QColor, QDesktopServices
from PyQt6.QtWidgets import (QFileDialog, QHBoxLayout, QLabel, QLineEdit,
                             QMessageBox, QPushButton, QTableWidget,
                             QTableWidgetItem, QVBoxLayout, QWidget)

from ...services.pipeline import write_outputs
from ...services.reports import ReviewReports
from ..widgets.help import MARKER_HINT, STATUS_COLOR, STATUS_MARK, show_page_help

_N_COLS = 7


class PageExport(QWidget):
    title = "4. Export Results"
    help_key = "page_export"

    def __init__(self, win):
        super().__init__()
        self.win = win
        self._default_directory = self.win.last_export_dir
        self._directory_selected = False
        layout = QVBoxLayout(self)
        layout.setContentsMargins(16, 16, 16, 16)
        layout.setSpacing(10)

        self.table = QTableWidget(0, _N_COLS)
        self.table.setHorizontalHeaderLabels(
            ["Seq ID", "Marker", "Status", "Features", "Reference", "Region",
             "Orientation"])
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setDefaultAlignment(
            Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter)
        self.table.horizontalHeaderItem(1).setToolTip(MARKER_HINT)
        self.table.horizontalHeader().setStretchLastSection(True)   # 表格铺满行宽
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        layout.addWidget(self.table, 1)

        dir_layout = QHBoxLayout()
        dir_layout.addWidget(QLabel("Output directory:"))
        self.dir_edit = QLineEdit()
        self.dir_edit.setToolTip("Shared folder for the feature table, HTML report and the project")
        self.dir_edit.setText(str(self.win.last_export_dir))
        self.dir_edit.textChanged.connect(self._on_directory_changed)
        dir_layout.addWidget(self.dir_edit, 1)
        b_dir = QPushButton("Browse...")
        b_dir.clicked.connect(self._pick_dir)
        dir_layout.addWidget(b_dir)
        layout.addLayout(dir_layout)

        btns = QHBoxLayout()
        self.b_export = QPushButton("Export Results")
        self.b_export.setObjectName("PrimaryButton")
        self.b_export.clicked.connect(self._export)
        b_open = QPushButton("Open output folder")
        b_open.clicked.connect(self._open_folder)
        b_help = QPushButton("Help")
        b_help.setToolTip("How to use this page: steps, terms, tips")
        b_help.clicked.connect(lambda: show_page_help("page_export", self))
        btns.addWidget(self.b_export)
        btns.addWidget(b_open)
        btns.addWidget(b_help)
        layout.addLayout(btns)

    def _on_directory_changed(self, text):
        self._directory_selected = True
        self.win.last_export_dir = text.strip()
        self.win.mark_dirty()

    def suggest_directory(self, paths):
        """Use the first loaded FASTA's folder until a directory has been selected."""
        if paths and not self._directory_selected:
            self.dir_edit.setText(os.path.join(
                os.path.dirname(os.path.abspath(paths[0])), "MycoFACT_out"))
            self._directory_selected = True

    def reset_directory(self, directory=None):
        self.dir_edit.setText(self._default_directory if directory is None else directory)
        self._directory_selected = directory is not None

    def _pick_dir(self):
        d = QFileDialog.getExistingDirectory(
            self, "Select output directory", self.dir_edit.text().strip())
        if d:
            self.dir_edit.setText(d)
            self._directory_selected = True

    def refresh(self):
        self.table.clearSpans()
        self.table.setRowCount(0)
        if not self.win.sequences:
            # 空状态：一行跨全表的引导，替代只有表头的空白
            self.table.setRowCount(1)
            self.table.setSpan(0, 0, 1, _N_COLS)
            hint = QTableWidgetItem(
                "Nothing here yet - import and annotate sequences in steps 1-3, "
                "then the export summary fills in")
            hint.setFlags(hint.flags() & ~Qt.ItemFlag.ItemIsEditable)
            hint.setForeground(QColor("#8b949e"))
            self.table.setItem(0, 0, hint)
        for s in self.win.sequences:
            variants = self.win.results.get(s.seq_id) or {}
            chosen_acc = self.win.chosen_accession(s.seq_id)
            res = variants.get(chosen_acc) if chosen_acc else None
            row = self.table.rowCount()
            self.table.insertRow(row)
            if res is None:
                values = [s.seq_id, s.gene_type or "auto-detect", "○ not annotated",
                          "-", "-", "-", "-", "-"]
                for col, text in enumerate(values):
                    self.table.setItem(row, col, QTableWidgetItem(text))
                continue
            p = res.provenance
            # 确认状态并入 Status 列：只有红灯才谈"知情确认"——未确认显示
            # Needs review（导出会拦），已确认显示 Red · confirmed（不再拦）；
            # 绿/黄序列无确认概念，不显示任何确认信息
            status_item = QTableWidgetItem(
                "✗ Red · confirmed" if res.status == "red"
                and self.win.is_confirmed(s.seq_id)
                else STATUS_MARK.get(res.status, res.status))
            status_item.setForeground(
                QColor(STATUS_COLOR.get(res.status, "#24292f")))
            if res.status == "red":
                status_item.setToolTip(
                    "Knowingly accepted at a previous export - further exports "
                    "will not ask again" if self.win.is_confirmed(s.seq_id)
                    else "Export will ask to confirm this sequence knowingly")
            # Seq ID / Marker / Features / Reference / Region / Orientation 按列布局，
            # Status(2) 带颜色单独填
            plain = [s.seq_id, s.gene_type, str(len(res.features)),
                     p.reference or "-", p.region or "-", p.orientation]
            for col, text in zip((0, 1, 3, 4, 5, 6), plain):
                item = QTableWidgetItem(text)
                if len(variants) > 1:
                    item.setToolTip(f"{len(variants)} variants compared; exporting "
                                    f"the adopted one ({chosen_acc})")
                self.table.setItem(row, col, item)
            self.table.setItem(row, 2, status_item)
        # 无结果时禁用导出（点击才弹提示没有意义）
        has_results = any(self.win.results.values())
        self.b_export.setEnabled(has_results)
        self.b_export.setToolTip("Save the combined table, HTML report and project" if has_results else
                                 "Nothing to export yet - annotate sequences in "
                                 "steps 1-3 first")

    def _export(self):
        if self.win._annotate_pending or self.win._blast_pending:
            QMessageBox.warning(self, "Tasks running", "Wait for the current tasks before exporting.")
            return
        if not self.win.page_review.flush_validation(chosen_only=True):
            QMessageBox.warning(self, "Invalid annotation edits",
                                "Fix the invalid cells on step 3 before exporting.")
            return
        self.refresh()
        # 红灯序列在导出时知情确认（Review 页原 Confirm 按钮已并入本弹窗）；
        # 只看采纳（导出）的 variant，未采纳 variant 供比选，不拦
        red_open = []
        for s in self.win.sequences:
            res = self.win.chosen_result(s.seq_id)
            if res is not None and res.status == "red" \
                    and not self.win.is_confirmed(s.seq_id):
                red_open.append(s.seq_id)
        if red_open:
            answer = QMessageBox.question(
                self, "Confirm export of red sequences",
                "These RED sequences have unfixed errors:\n"
                + "\n".join(red_open)
                + "\n\nExport them anyway? Only do this if you reviewed the "
                  "issues knowingly.")
            if answer != QMessageBox.StandardButton.Yes:
                return
            for sid in red_open:
                self.win.confirmed[sid] = self.win.confirmation_token(sid)
                self.win.mark_dirty()
                self.win.log(f"[{sid}] Manually confirmed at export")
            self.refresh()
        if not any(self.win.results.values()):
            QMessageBox.information(self, "No results", "Nothing to export yet.")
            return
        out = self.dir_edit.text().strip()
        if not out:
            QMessageBox.warning(self, "Missing directory", "Select an output directory.")
            return
        inputs = list(self.win.sequences)
        chosen_results = []
        for s in inputs:
            variants = self.win.results.get(s.seq_id) or {}
            if not variants:
                continue
            chosen_results.append(variants[self.win.chosen_accession(s.seq_id)])
        skipped: list[str] = []
        review = ReviewReports(
            self.win.results, self.win.selected_refs,
            {s.seq_id for s in inputs if self.win.is_confirmed(s.seq_id)},
            self.win.make_config().identity_threshold)
        try:
            written = write_outputs(chosen_results, out, inputs,
                                    with_fsa=False, with_report=False,
                                    skipped=skipped, review=review)
        except OSError as ex:
            # 无效盘符/只读目录等写盘失败：弹窗告知，而非全局 excepthook 兜底成
            # 状态栏一行 traceback 尾巴
            QMessageBox.warning(self, "Export failed",
                                f"Could not write to '{out}':\n{ex}")
            return
        self.win.last_export_dir = out
        n_tables = sum(w.endswith(".tbl") for w in written)
        self.win.exported = bool(n_tables)
        self.win.mark_dirty()
        self.win.update_summary()
        # 项目文件随本次导出默认写进输出目录：正常流程导出后即已保存，
        # 关闭/新建/打开不再弹"未保存项目"提示；失败不拦导出，只附说明
        note = self.win.autosave_project(out)
        counts = f"{n_tables} feature table(s) and 1 HTML report"
        msg = (f"Saved {counts} in\n{out}\n\n"
               + "\n".join(os.path.basename(w) for w in written))
        if skipped:
            # 零产出序列不写文件（只有 >Feature 头的表 BankIt 会拒收），
            # 但必须让用户知道是哪些序列、以及数量对不上
            msg += ("\n\nAbsent from all_features.tbl: " + ", ".join(skipped)
                    + "\n(no feature could be transferred - check the reference "
                      "and the gene preset for these sequences)")
        if note:
            msg += "\n\nProject file not saved: " + note
        else:
            msg += ("\n\nProject file saved: "
                    + os.path.basename(self.win.project_path))
        self.win.log(f"Exported {counts} to {out}"
                     + (f" ({len(skipped)} sequence(s) produced no feature table)"
                        if skipped else ""))
        QMessageBox.information(self, "Export done", msg)

    def _open_folder(self):
        out = self.dir_edit.text().strip()
        if out and os.path.isdir(out):
            QDesktopServices.openUrl(QUrl.fromLocalFile(out))
        else:
            QMessageBox.information(self, "Folder not found",
                                    f"The directory does not exist yet:\n{out or '(empty)'}")
