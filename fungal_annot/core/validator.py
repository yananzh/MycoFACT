"""自动验证（§6.6）：翻译 / 边界 / 密码表一致性 / identity 门禁 / Seq ID / N 区段边界。
所有问题输出为结构化 Issue，驱动状态灯。source 修饰符由 BankIt 门户采集，不在
.tbl 中，也不在本工具校验范围。

状态判定：status_of(issues) → red（任一 error）/ yellow（有 warning）/ green。
"""
import re

from Bio.Data.CodonTable import TranslationError
from Bio.Seq import Seq

from .align_mapper import revcomp
from .feature_transfer import _spliced_cds, resolve_transl_table
from .models import Issue

SEQID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._:\-|+]*$")
SEQID_MAX_LEN = 50      # NCBI Seq-id 长度上限
LARGE_INDEL_BP = 15     # CDS 段内单个 indel 达到此长度即提示核对
MIN_INTRON_BP = 20      # 真菌内含子下限（更短几乎必是边界错位）
# 供体/受体二核苷酸：GT-AG 为主，GC-AG 与 AT-AC 少见但真实存在
CANONICAL_SPLICE = {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}
_STOPS = ("TAA", "TAG", "TGA")


def _check_splice_sites(feature, seq: str) -> list:
    """CDS 相邻区段之间的内含子：长度下限 + 供体/受体二核苷酸（按读码方向）。"""
    issues = []
    parts = feature.parts
    for a, b in zip(parts, parts[1:]):
        intron = seq[a.end:b.start - 1]
        if feature.strand < 0:
            intron = revcomp(intron)
        where = f"{a.end + 1}..{b.start - 1}"
        if len(intron) < MIN_INTRON_BP:
            issues.append(Issue("warning", "intron_too_short",
                                f"Intron {where} is only {len(intron)} bp (< {MIN_INTRON_BP}); "
                                "the exon boundary is likely misplaced"))
            continue
        donor, acceptor = intron[:2], intron[-2:]
        if "N" in donor + acceptor:
            continue
        if (donor, acceptor) not in CANONICAL_SPLICE:
            issues.append(Issue("warning", "splice_site_noncanonical",
                                f"Intron {where} has non-canonical splice sites {donor}..{acceptor} "
                                "(expected GT..AG); verify the exon boundaries"))
    return issues


def status_of(issues) -> str:
    levels = {i.level for i in issues}
    if "error" in levels:
        return "red"
    if "warning" in levels:
        return "yellow"
    return "green"


def _in_n_run(seq: str, pos: int, min_run: int = 5) -> bool:
    """1-based 边界坐标是否落在长度 ≥ min_run 的连续 N 区段（或紧邻其边缘）。"""
    n = len(seq)

    def run_len(idx):
        left = right = idx
        while left > 0 and seq[left - 1] == "N":
            left -= 1
        while right < n - 1 and seq[right + 1] == "N":
            right += 1
        return right - left + 1

    if seq[pos - 1] == "N":
        return run_len(pos - 1) >= min_run
    if pos > 1 and seq[pos - 2] == "N" and run_len(pos - 2) >= min_run:
        return True
    if pos < n and seq[pos] == "N" and run_len(pos) >= min_run:
        return True
    return False


def _protein_aligner():
    """蛋白回检的全局比对器（match 2 / mismatch -1 / open -5 / extend -1）。

    独立成函数：审核页 View alignment 的蛋白比对展示复用同一参数，
    保证弹窗里看到的与蛋白回检实际比较的口径完全一致。"""
    from Bio.Align import PairwiseAligner
    al = PairwiseAligner()
    al.mode = "global"
    al.match_score = 2
    al.mismatch_score = -1
    al.open_gap_score = -5
    al.extend_gap_score = -1
    return al


def _aa_identity(a: str, b: str):
    if not a or not b:
        return None
    al = _protein_aligner()
    res = al.align(a, b)
    best = res[0]   # 不调用 len()：最优解数量可能极大（惰性求值）
    t_arr, q_arr = best.aligned
    eq = tot = 0
    for (ts, te), (qs, qe) in zip(t_arr, q_arr):
        for i in range(te - ts):
            tot += 1
            if a[ts + i] == b[qs + i]:
                eq += 1
    return (eq / tot) if tot else None


def _translate(aa_seq: str, table: int) -> str:
    trimmed = aa_seq[:len(aa_seq) // 3 * 3]
    return str(Seq(trimmed).translate(table=table))


def _codon_start(feature):
    values = feature.qualifiers.get("codon_start", ["1"])
    try:
        if len(values) != 1:
            return None
        value = int(values[0])
    except (TypeError, ValueError, IndexError):
        return None
    return value if value in (1, 2, 3) else None


def refresh_reference_spans(features, mapping, query_len):
    """Rebuild edited query intervals in reference coordinates, including RC queries.

    ref_key identifies the original feature and is intentionally preserved. A manual
    feature without that provenance stays explicitly uncheckable.
    """
    for feature in features:
        if feature.ref_key is None:
            continue
        for part in feature.parts:
            part.ref_start = part.ref_end = 0
            if not (1 <= part.start <= part.end <= query_len):
                continue
            low, high = part.start, part.end
            if mapping.orientation == "reverse":
                low, high = query_len + 1 - high, query_len + 1 - low
            spans = []
            for rs, re_, qs, qe in mapping.blocks:
                start, end = max(low, qs), min(high, qe)
                if start <= end:
                    spans.append((rs + start - qs, rs + end - qs))
            if spans:
                part.ref_start = min(s for s, _ in spans)
                part.ref_end = max(e for _, e in spans)


def target_issues(features, preset):
    """A gene or an exon alone does not validate a marker annotation."""
    if not features:
        return []
    kinds = {f.ftype for f in features if f.parts}
    if not preset or preset.name == "Generic":
        if not kinds.intersection({"CDS", "rRNA", "tRNA"}):
            return [Issue("warning", "target_unknown",
                          "No CDS or RNA feature. Verify the intended feature type manually.")]
    elif preset.kind not in kinds:
        return [Issue("error", "missing_target",
                      f"{preset.name} requires a {preset.kind} feature. Choose an annotated reference.")]
    return []


def relationship_issues(features):
    """Check linked features in native coordinates. UTRs and CDS-only records are valid."""
    genes = [f for f in features if f.ftype == "gene" and f.parts]

    def names(feature, field):
        return {s.strip().casefold() for s in feature.qualifiers.get(field, []) if s.strip()}

    for cds in features:
        if cds.ftype != "CDS" or not cds.parts:
            continue
        if any(a.end >= b.start for a, b in zip(cds.parts, cds.parts[1:])):
            yield Issue("error", "cds_overlap", "CDS segments overlap or are out of order.")
        if not genes:
            yield Issue("warning", "gene_missing",
                        "CDS has no corresponding gene feature. Verify gene boundaries before submission.")
            continue
        linked = genes
        for field in ("locus_tag", "gene"):
            values = names(cds, field)
            if values and any(names(g, field) for g in genes):
                linked = [g for g in genes if values & names(g, field)]
                break
        if not linked:
            yield Issue("warning", "gene_unlinked", "CDS identifiers do not match a gene. Check the association.")
            if len(genes) != 1:
                continue
            linked = genes
        covering = [g for g in linked if all(any(q.start <= p.start and p.end <= q.end
                                                 for q in g.parts) for p in cds.parts)]
        if not covering:
            yield Issue("error", "cds_outside_gene", "CDS extends outside the corresponding gene.")
        elif not any(g.strand == cds.strand for g in covering):
            yield Issue("error", "gene_strand", "The gene and CDS are on opposite strands.")
        elif len(covering) > 1:
            yield Issue("warning", "gene_ambiguous", "Multiple genes contain this CDS. Verify the association.")


def validate(seq_input, features, mapping, ref_features, ref_seq, preset, cfg, *, provenance=None):
    """返回 issues 列表；状态由 status_of() 汇总。"""
    issues = []
    seq = seq_input.seq
    L = len(seq)
    refresh_reference_spans(features, mapping, L)
    issues.extend(target_issues(features, preset))
    issues.extend(relationship_issues(features))
    if provenance is not None:
        provenance.protein_identity = None
        provenance.cds_identity = None

    # ---- Seq ID 合法性 ----
    if not SEQID_RE.fullmatch(seq_input.seq_id or "") or len(seq_input.seq_id) > SEQID_MAX_LEN:
        issues.append(Issue("error", "seqid_invalid",
                            f"Seq ID '{seq_input.seq_id}' is invalid (allowed: alphanumerics and "
                            f". _ : - | +, at most {SEQID_MAX_LEN} characters, no spaces); "
                            "must match the FASTA header"))

    # ---- 零产出：没有任何可提交 feature 时必须报错，不得绿灯放行 ----
    # 只有 >Feature 记录头的 .tbl 会被 BankIt 拒收，导出侧也会跳过它；
    # 若不在这里报 error，用户看到的是"绿灯 + 空表"这一最坏组合。
    if not features:
        if not ref_features:
            issues.append(Issue(
                "error", "no_reference_features",
                f"The reference record has no feature matching the "
                f"'{preset.name if preset else 'selected'}' preset whitelist - "
                "choose another reference or gene preset"))
        else:
            issues.append(Issue(
                "error", "no_features_transferred",
                "No feature could be transferred from the reference (every candidate "
                "segment was dropped) - manual review required"))

    # ---- 坐标范围 + N 区段边界 ----
    for f in features:
        for p in f.parts:
            if not (1 <= p.start <= p.end <= L):
                issues.append(Issue("error", "coord_out_of_range",
                                    f"{f.ftype} segment {p.start}..{p.end} is outside the sequence range 1..{L}"))
        for p in f.parts:
            if not (1 <= p.start <= p.end <= L):
                continue        # 越界区段已记 error，跳过 N 检查避免索引越界
            if any(_in_n_run(seq, pos) for pos in (p.start, p.end)):
                issues.append(Issue("warning", "n_boundary",
                                    f"{f.ftype} boundary falls in a run of N bases; coordinates may be unreliable"))
                break

    # source 修饰符不校验：BankIt 门户模式下 source 不在 .tbl 中，
    # organism/来源信息由门户表单采集并校验（§7.2 P1/P5）。

    # ---- CDS 逐条检查 ----
    ref_cds = [f for f in ref_features if f.ftype == "CDS"]
    new_cds = [f for f in features if f.ftype == "CDS"]
    if len(ref_cds) != len(new_cds):
        issues.append(Issue("info", "cds_pairing",
                            "Transferred CDS count differs from the reference (some skipped/dropped); pairing by reference coordinates"))
    for f in new_cds:
        cs = _codon_start(f)
        if cs is None:
            issues.append(Issue("error", "codon_start_invalid",
                                "CDS codon_start must be one integer: 1, 2, or 3"))
            continue
        if not f.parts or any(not (1 <= p.start <= p.end <= L) for p in f.parts):
            continue
        issues.extend(_check_splice_sites(f, seq))
        ref_f = _match_ref_cds(f, ref_cds)
        table, conflict, certain = resolve_transl_table(ref_f, preset, cfg.user_transl_table)
        if conflict:
            issues.append(Issue(
                "warning", "transl_table_conflict",
                f"Reference /transl_table={ref_val_of(ref_f)} differs from the selected "
                f"table={table}; not silently resolved - manual confirmation required (§2.3)"))
        if table is None:
            issues.append(Issue("info", "table_uncertain",
                                "Transl table undetermined (no reference qualifier, no preset default); translation check skipped"))
        else:
            cds_seq = _spliced_cds(f.parts, f.strand, seq)
            frame = cds_seq[cs - 1:]
            try:
                aa = _translate(frame, table)
            except TranslationError:
                # 含不可翻译字符（如比对导出的 gap '-'）：结构化报错，跳过该 CDS
                # 的后续检查，而不是让 TranslationError 穿出管线使整批崩溃
                issues.append(Issue(
                    "error", "invalid_residue",
                    "CDS contains characters that cannot be translated "
                    "(e.g. alignment gaps '-') - clean up the sequence first"))
                continue
            core = aa[:-1] if aa.endswith("*") else aa
            if "*" in core:
                level = "error" if certain else "warning"
                issues.append(Issue(
                    level, "internal_stop",
                    "CDS translation contains an internal stop codon"
                    + ("" if certain else " (transl table uncertain - possibly a wrong table)")))
            p5 = (f.strand < 0 and f.parts[-1].partial_high) or \
                 (f.strand > 0 and f.parts[0].partial_low)
            p3 = (f.strand < 0 and f.parts[0].partial_low) or \
                 (f.strand > 0 and f.parts[-1].partial_high)
            if not p3:
                if len(frame) % 3 != 0:
                    issues.append(Issue("error", "cds_phase",
                                        "3' end is not partial but CDS length is not a multiple of "
                                        "three - possible frameshift (missing/extra base)"))
                elif aa and aa[-1] != "*" and frame[-3:] not in _STOPS:
                    issues.append(Issue("warning", "no_stop_codon", "3' end complete but no stop codon"))
            if not p5 and frame[:3] != "ATG":
                issues.append(Issue("warning", "no_start_codon", "5' end complete but no ATG start codon"))
            # 蛋白回检：与参考蛋白 pairwise identity（§6.6）
            if ref_f is not None and aa:
                ref_cs = _codon_start(ref_f)
                if ref_cs is None:
                    issues.append(Issue("warning", "reference_codon_start_invalid",
                                        "Reference CDS has an invalid codon_start; protein back-check skipped"))
                    continue
                try:
                    ref_aa = _translate(
                        _spliced_cds(ref_f.parts, ref_f.strand, ref_seq)[ref_cs - 1:],
                        table)
                except TranslationError:    # 参考含异常字符 → 跳过回检，不阻塞验证
                    ref_aa = None
                if ref_aa is not None:
                    ident = _aa_identity(core, ref_aa[:-1] if ref_aa.endswith("*") else ref_aa)
                    if ident is not None and provenance is not None:
                        old = provenance.protein_identity
                        provenance.protein_identity = float(ident if old is None else min(old, ident))
                    if ident is not None and ident < 0.95:
                        hint = " (possible frameshift or wrong reading frame)" if ident < 0.80 else ""
                        issues.append(Issue(
                            "warning", "protein_identity",
                            f"Protein identity vs reference {ident:.1%} < 95%{hint}"))

    # ---- Nucleotide identity 门禁：非编码用全局，CDS 按 exon 加权（§6.6）----
    if new_cds:
        eq = tot = 0
        max_indel = 0
        missing_context = False
        for f in new_cds:
            for p in f.parts:
                if p.ref_start and p.ref_end:
                    span = (p.ref_start, p.ref_end)
                    e, t = mapping.identity_counts(span)
                    eq += e
                    tot += t
                    max_indel = max(max_indel, mapping.max_indel(span))
                else:
                    missing_context = True
        if max_indel >= LARGE_INDEL_BP:
            issues.append(Issue(
                "warning", "large_indel",
                f"An indel of {max_indel} bp lies inside a CDS segment relative to the reference; "
                "verify the alignment and exon boundaries"))
        nt = (eq / tot) if tot else None
        if provenance is not None and not missing_context:
            provenance.cds_identity = nt
        if nt is None or missing_context:
            # 查不了 ≠ 通过：CDS 全无参考坐标（手工新增的行、或溯源丢失）时
            # 门禁无法计算，必须显式提示，不得静默跳过（历史缺陷：编辑后
            # 该门禁消失，低相似序列被误判为绿灯）
            issues.append(Issue(
                "warning", "ref_context_missing",
                "No reference coordinates are available for the CDS, so the nucleotide "
                "identity gate and the reference back-checks were skipped; "
                "verify the coordinates against the reference manually"))
    else:
        nt = mapping.identity()
    if nt is not None and nt * 100 < cfg.identity_threshold:
        scope = "CDS exon nucleotide identity" if new_cds else "Nucleotide identity"
        issues.append(Issue(
            "error", "low_identity",
            f"{scope} {nt:.1%} is below threshold {cfg.identity_threshold}%; "
            "confirm the reference choice manually"))

    return issues


def _match_ref_cds(feature, ref_cds):
    """按参考坐标把迁移后的 CDS 配回来源参考 CDS（迁移会跳过/丢弃部分 feature，
    按下标配对会错位，导致密码表与蛋白回检取自错误的基因）。"""
    key = getattr(feature, "ref_key", None)
    if key is None:
        return None
    for rf in ref_cds:
        if not rf.parts:
            continue
        lo = min(p.start for p in rf.parts)
        hi = max(p.end for p in rf.parts)
        if lo <= key[0] and key[1] <= hi:      # 保留段必落在来源 CDS 区间内
            return rf
    return None


def ref_val_of(ref_feature):
    v = (ref_feature.qualifiers.get("transl_table") or [None])[0] if ref_feature else None
    return v
