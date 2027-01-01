"""单序列流水线编排（§4 数据流）：参考获取 → 比对 → 迁移 → source 组装 →
验证 → 导出文本。核心层复用：CLI 与未来 UI/后台线程共用同一入口。
"""
import os
import re
import math
from dataclasses import dataclass, field, replace

from Bio.Data.CodonTable import TranslationError

from ..core.align_mapper import AlignmentError, CoverageError, build_mapping
from ..core.blast_runner import BlastError, default_hits, rank_hits, run_blast
from ..core.consensus import review, record_evidence
from ..core.feature_parser import extract_features
from ..core.feature_transfer import transfer_features
from ..core.gb_fetcher import GbFetchError, fetch_gb_text, parse_gb
from ..core.genome_reference import LookupCache, find_genome, target_species
from ..core.models import Issue, Provenance, SeqInput
from ..core.presets import detect_from_titles, get as get_preset
from ..core.tbl_writer import (diagnostic_fields, has_feature_lines, tbl_text_from, write_combined_tbl,
                               write_fsa, write_report_csv)
from ..core.validator import status_of, validate
from .output_store import publish_outputs
from .reports import ReviewReports


@dataclass
class PipelineConfig:
    email: str = ""
    api_key: str = ""
    blast_db: str = "core_nt"   # NCBI 已将 nt 并入 core_nt（空库名会被 Message ID#56 拒绝）
    organism_filter: str = ""
    hitlist_size: int = 50
    identity_threshold: float = 97.0
    window_flank: int = 500
    max_window: int = 500_000
    cache_dir: str | None = None
    auto_partial: bool = True
    user_transl_table: int | None = None
    online: bool = True
    genome_only: bool = False
    lookup_cache: LookupCache = field(default_factory=LookupCache, repr=False, compare=False)

    def __post_init__(self):
        if not math.isfinite(self.identity_threshold) or not 0 <= self.identity_threshold <= 100:
            raise ValueError("Identity threshold must be a finite percentage between 0 and 100")


@dataclass
class AnnotateDetail:
    """P4 审核页编辑后即时重验所需的对齐上下文（v3 项目保存比对快照）。"""
    mapping: object = None
    ref_features: list = field(default_factory=list)
    ref_seq: str = ""
    preset: object = None
    ref_len: int = 0                                  # 参考全长（参考 feature table 展示用）
    ref_source_quals: dict = field(default_factory=dict)  # 参考 source 修饰符（只读展示）
    # 管线早期（gene_type 自动判定等）与迁移期（exon_outside_aligned 等）的提示：
    # 重验只替换 validate() 的输出，这部分必须原样保留，否则重查后 warning 凭空消失
    base_issues: list = field(default_factory=list)


@dataclass
class SeqResult:
    seq_id: str
    status: str = "red"
    features: list = field(default_factory=list)
    issues: list = field(default_factory=list)
    provenance: Provenance = field(default_factory=Provenance)
    tbl_text: str = ""
    fsa_text: str = ""
    gene_type: str = ""      # 本结果实际使用的基因类型（显式指定或自动判定）
    detail: AnnotateDetail | None = None
    validation_pending: bool = False
    edit_error: str = ""
    review_history: list = field(default_factory=list)

    def report_row(self) -> dict:
        p = self.provenance
        return {
            "seq_id": self.seq_id,
            "length": "",
            "gene_type": "",
            "status": self.status,
            "n_features": len(self.features),
            **diagnostic_fields(p),
            "source": p.source,
            "reference": p.reference,
            "region": p.region,
            "orientation": p.orientation,
            "pident": p.pident,
            "qcovs": p.qcovs,
            "nt_identity": (f"{p.nt_identity:.4f}" if p.nt_identity is not None else ""),
            "issues": "; ".join(f"[{i.level}] {i.code}: {i.message}" for i in self.issues),
        }


MAX_REFERENCE_ATTEMPTS = 5


def needs_rescue(seq, cfg, variants):
    if not (cfg.online and cfg.email.strip() and variants and
            all(r.status == "red" for r in variants.values())):
        return False
    try:
        return bool(target_species(seq, cfg, None)[0])
    except GbFetchError:
        return False


def _compare_hits(seq_input, cfg, hits, progress):
    """Evaluate regular hits first. A genome rescue must not mask a usable regular hit."""
    pool = {h.accession: h for h in hits[:MAX_REFERENCE_ATTEMPTS]}
    regular = replace(cfg, online=False)
    variants = {key: annotate_sequence(seq_input, regular, hits=[hit])
                for key, hit in pool.items()}
    if needs_rescue(seq_input, cfg, variants):
        rescue = annotate_sequence(seq_input, replace(cfg, genome_only=True), hits=list(pool.values()), progress=progress)
        variants["Genome"] = rescue
    assessment = review(variants, pool, seq_input.source_qualifiers.get("organism", ""))
    chosen = assessment.recommended or assessment.order[0]
    winner = variants[chosen]
    if "Genome" in variants and chosen != "Genome":
        failed = variants["Genome"]
        winner.issues.extend(i for i in failed.issues if i.code == "pipeline")
        winner.provenance.attempts.extend(failed.provenance.attempts)
    skipped = []
    for key, result in variants.items():
        if key == chosen:
            break
        if not result.provenance.reference:
            skipped.append((key, "fetch_error"))
        elif result.provenance.coverage:
            skipped.append((key, "alignment_error"))
        elif not result.features:
            skipped.append((key, "no_annotation"))
    extra = []
    if skipped:
        extra.append(Issue("info", "reference_fallback", _format_fallback_message(skipped, chosen)))
    reason = assessment.reasons.get(chosen, "")
    extra.append(Issue("warning" if assessment.conflict else "info", "reference_comparison",
                       f"{chosen} selected. {assessment.summary} {reason}".strip()))
    winner.issues.extend(extra)
    if winner.detail:
        winner.detail.base_issues.extend(extra)
    winner.status = status_of(winner.issues)
    return winner


def _format_fallback_message(skipped: list[tuple[str, str]], chosen_acc: str) -> str:
    failed = [acc for acc, reason in skipped if reason == "fetch_error"]
    no_annot = [acc for acc, reason in skipped if reason == "no_annotation"]
    align_err = [acc for acc, reason in skipped if reason == "alignment_error"]
    parts = []
    if failed:
        parts.append(f"{', '.join(failed)} failed to download")
    if no_annot:
        parts.append(f"{', '.join(no_annot)} have no annotated feature to transfer")
    if align_err:
        parts.append(f"{', '.join(align_err)} failed to cover the query alignment")
    return f"Higher-ranked hit(s) {'; '.join(parts)}; used {chosen_acc} instead"


def annotate_sequence(seq_input: SeqInput, cfg: PipelineConfig, hits=None,
                      reference_gb_text: str | None = None,
                      reference_accession: str | None = None,
                      progress=None) -> SeqResult:
    """处理单条序列。reference_gb_text（离线）/ reference_accession / hits 任选其一；
    三者皆无时走在线 BLAST。"""
    res = SeqResult(seq_id=seq_input.seq_id)
    L = len(seq_input.seq)
    preset = get_preset(seq_input.gene_type) if seq_input.gene_type else None
    explicit_unknown = bool(seq_input.gene_type) and preset is None
    if explicit_unknown:
        res.issues.append(Issue("error", "preset_unknown",
                                f"Unknown gene type '{seq_input.gene_type}' (see the presets command)"))
        res.status = "red"
        return res
    if preset is not None and preset.manual_confirm:
        res.issues.append(Issue("warning", "preset_manual_confirm",
                                f"{preset.name} is a mitochondrial/minor marker: few reference records, mostly auto-annotated;"
                                "manual confirmation required"))
    if seq_input.gene_type == "Generic":
        # Generic 是自动判定的兜底标签而非用户选择：重试识别，使 presets.json
        # 后续补充的基因（如 chs）对已标注序列生效，否则补预设只对新导入有效。
        preset = None

    try:
        # ---- 1. 参考获取 ----
        rec = None
        if reference_gb_text:
            rec = parse_gb(reference_gb_text)
            res.provenance.source = "local-gb"
            res.provenance.region = "full"
            res.provenance.reference = rec.id
        elif reference_accession:
            text, region = fetch_gb_text(reference_accession, email=cfg.email,
                                         api_key=cfg.api_key, cache_dir=cfg.cache_dir)
            rec = parse_gb(text, region)
            res.provenance.source = "accession"
            res.provenance.region = region
            res.provenance.reference = reference_accession
        else:
            genome_only = cfg.genome_only
            if hits is None:
                if progress:
                    progress("blast", 0.0)
                if not cfg.online:
                    raise BlastError("Offline mode requires --ref-gb or --accession")
                hits = run_blast(seq_input.seq, blast_db=cfg.blast_db,
                                 organism=cfg.organism_filter,
                                 hitlist_size=cfg.hitlist_size, email=cfg.email)
                hits = rank_hits(hits, preset, query_len=L)   # preset 可为 None（RefSeq 加分跳过）
                candidates = default_hits(hits, L)
                genome_only = not candidates
                if candidates:
                    return _compare_hits(seq_input, cfg, candidates, progress)
            if not hits and not genome_only:
                raise BlastError("BLAST returned no hits")
            if not genome_only:
                if len(hits) > 1:
                    return _compare_hits(seq_input, cfg, hits, progress)
                hit = hits[0]
                window = ((hit.subject_start, hit.subject_end)
                          if hit.subject_len > max(4 * L, 20000) else None)
                text, region = fetch_gb_text(
                    hit.accession, email=cfg.email, api_key=cfg.api_key, window=window,
                    flank=cfg.window_flank, max_window=cfg.max_window, cache_dir=cfg.cache_dir,
                    seq_len=hit.subject_len or None)
                rec = parse_gb(text, region)
                res.provenance.source = "blast"
                res.provenance.region = region
                res.provenance.reference = hit.accession
                res.provenance.pident = hit.pident
                res.provenance.qcovs = hit.qcovs

        # ---- 1b. 基因类型自动判定（§6.1：从命中标题/参考注释推断）----
        # 注意：不得回写 seq_input.gene_type——UI 的多参考对比会把同一 SeqInput
        # 并发提交多个 worker（main_window.start_annotation），共享标签会被
        # 竞争改写并影响兄弟任务的判定；判定结果记在本结果的 gene_type 上，
        # 由 UI 线程统一落账（main_window._reconcile_gene_types）。
        if preset is None:
            titles = [h.title for h in (hits or [])[:5]]
            if rec is not None:
                for f in rec.features:
                    for qk in ("product", "gene"):
                        titles.extend(f.qualifiers.get(qk, []))
            detected = detect_from_titles(titles)
            if detected is not None:
                preset = detected
                src_desc = "BLAST hit titles" if hits else "reference annotation"
                res.issues.append(Issue(
                    "info", "gene_type_auto",
                    f"Gene type auto-detected as '{detected.name}' from {src_desc}; "
                    "if wrong, add the correct gene to presets.json"))
            else:
                preset = get_preset("Generic")
                res.issues.append(Issue(
                    "warning", "gene_type_generic",
                    "Gene not recognized from hit titles/annotation - using the Generic "
                    "preset (broad feature whitelist, transl table from the reference "
                    "record only). Verify manually, or add the gene to presets.json "
                    "to enable tailored transfer."))
            if progress:
                progress(f"gene type: {preset.name}", 0.2)
        res.gene_type = preset.name

        # ---- 2. 比对与映射 ----
        if progress:
            progress("align", 0.4)
        genome_only_lookup = rec is None
        try:
            if genome_only_lookup:
                raise CoverageError("No eligible BLAST hit covers 100% of the query.")
            ref_seq = str(rec.seq).upper()
            mapping = build_mapping(ref_seq, seq_input.seq)
        except CoverageError as original:
            res.provenance.coverage = original.diagnostics or {"length": L}
            res.provenance.orientation = original.diagnostics.get("orientation", "unknown")
            if not cfg.online or reference_gb_text or not cfg.email.strip():
                raise
            if preset.name == "Generic" or explicit_unknown:
                raise CoverageError(f"{original} Genome lookup requires a known marker.") from original
            try:
                species, inferred = target_species(seq_input, cfg, rec)
                if not species:
                    raise GbFetchError("No reliable species name. Add [organism=Genus species] to FASTA")
                def evaluate(label, record, window, aligned):
                    old = res.provenance.reference
                    reason = "No usable regular reference. " if genome_only_lookup else f"{old} did not cover the query. "
                    candidate = SeqResult(seq_input.seq_id, gene_type=preset.name, issues=list(res.issues),
                                          provenance=Provenance(source="genome", reference=record.id,
                                                                region=window, genome_label=label))
                    candidate.issues.append(Issue("warning", "genome_fallback",
                        reason + f"Used {species} {label} on {record.id} ({window}). Verify the locus and feature boundaries."))
                    if inferred:
                        candidate.issues.append(Issue("error", "species_inferred",
                            f"{species} was inferred from {old}. Confirm the sample species manually."))
                    return _finish(seq_input, cfg, preset, record, aligned, candidate, progress)

                return find_genome(seq_input, cfg, preset, species, progress, evaluate)
            except GbFetchError as exc:
                res.provenance.coverage["genome_attempts"] = getattr(exc, "attempts", [])
                raise CoverageError(f"{original} Genome lookup: {exc}") from exc
        return _finish(seq_input, cfg, preset, rec, mapping, res, progress)
    except (GbFetchError, BlastError, AlignmentError) as ex:
        res.issues.append(Issue("error", "pipeline", str(ex)))
        res.status = "red"
    except (ValueError, TranslationError) as ex:
        # TranslationError 不是 ValueError 子类：序列含 gap 等不可翻译字符时
        # 若不在此兜底，会穿出本函数使 CLI 整批终止（UI 侧仅剩裸堆栈）
        res.issues.append(Issue("error", "pipeline", f"Parse failed: {ex}"))
        res.status = "red"
    return res


def _finish(seq_input, cfg, preset, rec, mapping, res, progress):
    """Same feature transfer and QC for every regular and genome candidate."""
    L = len(seq_input.seq)
    ref_seq = str(rec.seq).upper()
    res.provenance.orientation = mapping.orientation
    res.provenance.nt_identity = mapping.identity()
    res.provenance.alignment_coverage = 1.0
    record_evidence(rec, res.provenance)

    # ---- 3. 迁移 ----
    if progress:
        progress("transfer", 0.7)
    ref_features = extract_features(rec, preset)
    outcome = transfer_features(ref_features, mapping, L,
                                auto_partial=cfg.auto_partial,
                                query_seq=seq_input.seq)

    # ---- 4. 验证（source 不在 .tbl 中，由 BankIt 门户采集，§7.2）----
    features = outcome.features
    if preset.name != "Generic":
        labels = [value for f in features if f.ftype == preset.kind
                  for name in ("product", "gene") for value in f.qualifiers.get(name, [])]
        identified = detect_from_titles(labels)
        if identified:
            res.provenance.marker_match = identified.name == preset.name
            if not res.provenance.marker_match:
                res.issues.append(Issue("error", "marker_conflict",
                                        f"Expected {preset.name}, found {identified.name} in the target feature."))
    v_issues = validate(seq_input, features, mapping, ref_features, ref_seq,
                        preset, cfg, provenance=res.provenance)
    res.features = features
    base_issues = res.issues + outcome.issues   # 早期提示 + 迁移提示：重验时保留
    res.issues = base_issues + v_issues
    res.status = status_of(res.issues)
    src_feat = next((f for f in rec.features if f.type == "source"), None)
    res.detail = AnnotateDetail(
        mapping=mapping, ref_features=ref_features, ref_seq=ref_seq, preset=preset,
        ref_len=len(ref_seq),
        ref_source_quals=dict(src_feat.qualifiers) if src_feat else {},
        base_issues=base_issues)

    # ---- 5. 导出文本 ----
    # 无 feature 时留空串（而非只有记录头的文本）：零产出不得看起来像产物，
    # 导出侧也据此跳过该序列（core.tbl_writer.has_feature_lines）
    res.tbl_text = tbl_text_from(features, seq_input.seq_id)
    res.fsa_text = write_fsa(seq_input.seq_id, seq_input.seq)
    if progress:
        progress("done", 1.0)
    return res


def run_batch(seq_inputs, cfg: PipelineConfig, **kwargs) -> list[SeqResult]:
    return [annotate_sequence(s, cfg, **kwargs) for s in seq_inputs]


# Windows 保留文件名字符——其中 : | 是 GenBank Seq ID 的合法字符（validator 的
# SEQID_RE 放行），直接用作文件名会在导出时抛 WinError 123
_WIN_UNSAFE = re.compile(r'[<>:"/\\|?*]')
_WIN_DEVICES = {"CON", "PRN", "AUX", "NUL"} | {
    f"{prefix}{n}" for prefix in ("COM", "LPT") for n in range(1, 10)}


def _safe_stem(seq_id: str) -> str:
    """Seq ID → 文件名安全主名（Windows 保留字符与首尾点/空格处理）。"""
    stem = _WIN_UNSAFE.sub("_", seq_id).strip(". ") or "sequence"
    return "sequence_" + stem if stem.split(".", 1)[0].upper() in _WIN_DEVICES else stem


def _unique_path(out_dir: str, stem: str, ext: str, used: set[str]) -> str:
    """清洗后的名字若与其他序列冲突（如 'a|b' 与 'a:b' 都变 'a_b'）则追加序号；
    大小写不敏感比较（Windows 文件系统不区分大小写）。"""
    path = os.path.join(out_dir, stem + ext)
    n = 2
    while path.lower() in used:
        path = os.path.join(out_dir, f"{stem}_{n}{ext}")
        n += 1
    used.add(path.lower())
    return path


def write_outputs(results: list[SeqResult], out_dir: str,
                  seq_inputs: list[SeqInput] | None = None,
                  with_fsa: bool = True, with_report: bool = True,
                  with_combined: bool = True,
                  stems: list[str] | None = None,
                  skipped: list[str] | None = None,
                  review: ReviewReports | None = None) -> list[str]:
    """写出 .tbl（每条序列一个）与可选的 .fsa / 验证报告 CSV / 多记录汇总
    all_features.tbl，返回文件路径列表。

    stems 与 results 对齐的文件名主干覆盖（多参考对比导出未采纳 variant 时用
    "<seq_id>__<accession>"）；缺省取 _safe_stem(seq_id)。

    零产出的结果（无 feature 行——迁移全部落空或管线失败）**不写 .tbl/.fsa**：
    只有 >Feature 记录头的表 BankIt 会拒收，0 字节文件混在产物里会被误当成功。
    其 seq_id 收进 skipped（可选输出参数，供界面提示"哪些序列没有产出"）；
    验证报告仍逐条记录（失败也要留证据）。

    .tbl 文本一律由 features 现算（core.tbl_writer.tbl_text_from），不读结果对象
    上缓存的文本——否则审核页编辑后导出会写出旧表。

    BankIt 门户模式（GB2sequin 同款工作流）：.tbl 只含 gene/CDS 等 feature，
    不含 source——organism 与来源修饰符在门户表单采集（§7.2 P1/P5）。
    汇总文件按 SeqResult 顺序拼接各序列的 >Feature 块（多记录格式，可整文件
    提交 BankIt）；没有任何序列产出 feature 时不产出汇总文件。界面用 review 输出审核报告。

    产物先整批暂存，再通过 .mycofact-outputs.json 清单替换此前未被手工修改的
    本程序产物；失败/移除序列的旧文件同时清理。无清单的同名文件拒绝覆盖。
    """
    texts = {}
    table_names = {}
    rows = []
    combined_texts = []
    inputs = {s.seq_id: s for s in (seq_inputs or [])}
    used: set[str] = set()
    for i, r in enumerate(results):
        if getattr(r, "validation_pending", False) or getattr(r, "edit_error", ""):
            raise ValueError(f"{r.seq_id}: finish validating annotation edits before export")
        if with_report and review is None:
            row = r.report_row()
            s = inputs.get(r.seq_id)
            if s:
                row["length"] = len(s.seq)
                if row.get("query_coverage_pct") == "100.00" and row.get("query_aligned_bp") == "":
                    row["query_aligned_bp"] = len(s.seq)
                # 结果自身记录的基因类型优先（多参考对比时各 variant 可不同，
                # 且工作线程不得回写共享 SeqInput）；项目加载态回退序列标签
                row["gene_type"] = r.gene_type or s.gene_type
            rows.append(row)
        body = tbl_text_from(r.features, r.seq_id, r.tbl_text)
        if not has_feature_lines(body):
            if skipped is not None:
                skipped.append(r.seq_id)
            continue
        if review is not None:
            table_names[r.seq_id] = "all_features.tbl"
            combined_texts.append(body)
            continue
        stem = _safe_stem(stems[i]) if stems and i < len(stems) else _safe_stem(r.seq_id)
        tbl = _unique_path(out_dir, stem, ".tbl", used)
        texts[os.path.basename(tbl)] = body
        combined_texts.append(body)
        if with_fsa:
            fsa = _unique_path(out_dir, stem, ".fsa", used)
            s = inputs.get(r.seq_id)
            sequence_text = write_fsa(r.seq_id, s.seq) if s else r.fsa_text
            if sequence_text:
                _, _, bases = sequence_text.partition("\n")
                sequence_text = f">{r.seq_id}\n{bases}"
            texts[os.path.basename(fsa)] = sequence_text
    if (with_combined or review is not None) and combined_texts:
        # 走 _unique_path：序列名恰为 "all_features" 时汇总文件自动改名，不互相覆盖
        combined = _unique_path(out_dir, "all_features", ".tbl", used)
        texts[os.path.basename(combined)] = write_combined_tbl(combined_texts)
    if with_report and review is None:
        report = os.path.join(out_dir, "validation_report.csv")
        texts[os.path.basename(report)] = write_report_csv(rows)
    if review is not None:
        texts.update(review.render(inputs, {r.seq_id: r for r in results}, table_names))
    return publish_outputs(out_dir, texts)
