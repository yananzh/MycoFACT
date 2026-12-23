"""局部比对（Smith-Waterman）+ ref→query 坐标映射（§6.4 核心算法）。

比对范围约束：调用方必须传入已截取的参考窗口（短参考可整体），
禁止对未截取的长记录做全序列比对。
"""
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

from .models import Mapping


class AlignmentError(Exception):
    pass


class CoverageError(AlignmentError):
    """A shorter reference or an unaligned query end."""

    def __init__(self, message, *, length=0, ends=None, reverse=False):
        self.diagnostics = {}
        if length and ends is not None:
            five, three = ends
            aligned = length - five - three
            self.diagnostics = dict(length=length, aligned=aligned, five=five, three=three,
                                    orientation="reverse" if reverse else "forward")
            message += (f" Aligned {aligned}/{length} bp ({aligned/length:.2%}), "
                        f"5' unaligned {five} bp, 3' unaligned {three} bp.")
        super().__init__(message)


def revcomp(s: str) -> str:
    return str(Seq(s).reverse_complement())


def _make_aligner():
    """Smith-Waterman 局部比对。查询是参考（BLAST 窗口或 marker 记录）的内部片段，
    局部比对天然把非匹配侧翼排除在比对之外。

    实测（Biopython 1.86）：计划最初设想的 "global + target end gap=0" 的 glocal
    写法会把查询错位锚定到侧翼（总体得分反而更低），不可用；"查询 100% 覆盖"
    改由 _blocks_and_map 的覆盖断言保证，断言失败即 AlignmentError。
    """
    al = PairwiseAligner()
    al.mode = "local"
    al.match_score = 2
    al.mismatch_score = -1
    al.open_gap_score = -5
    al.extend_gap_score = -1
    return al


MAX_TERMINAL_EXT = 3
_TERM_WINDOW = 15
_TERM_MIN_BLOCK = 10
_TERM_MIN_ID = 0.75


def _can_extend_5p(ref_seq: str, query_seq: str, blocks: list, lead: int, r_start0: int) -> bool:
    if not (0 < lead <= MAX_TERMINAL_EXT) or r_start0 < lead:
        return False
    block_len = blocks[0][1] - blocks[0][0] + 1
    if block_len < _TERM_MIN_BLOCK:
        return False
    win = min(_TERM_WINDOW, len(query_seq), block_len + lead)
    r0 = r_start0 - lead
    eq = sum(1 for i in range(win) if ref_seq[r0 + i] == query_seq[i])
    return eq / win >= _TERM_MIN_ID


def _can_extend_3p(ref_seq: str, query_seq: str, blocks: list, tail: int, r_end0: int, q_end0: int) -> bool:
    if not (0 < tail <= MAX_TERMINAL_EXT) or (len(ref_seq) - r_end0) < tail:
        return False
    block_len = blocks[-1][1] - blocks[-1][0] + 1
    if block_len < _TERM_MIN_BLOCK:
        return False
    win = min(_TERM_WINDOW, len(query_seq), block_len + tail)
    r0 = r_end0 + tail - win
    q0 = len(query_seq) - win
    eq = sum(1 for i in range(win) if ref_seq[r0 + i] == query_seq[q0 + i])
    return eq / win >= _TERM_MIN_ID


def _blocks_and_map(alignment, ref_seq: str, query_used: str, reverse: bool = False):
    t_arr, q_arr = alignment.aligned
    blocks, d = [], {}
    for (ts, te), (qs, qe) in zip(t_arr, q_arr):
        blocks.append((ts + 1, te, qs + 1, qe))
        for i in range(te - ts):
            d[ts + 1 + i] = qs + 1 + i
    # 查询 100% 进入比对的判定用 coordinates（含 gap 列）：查询中插入参考的碱基
    # 比对到参考 gap，不出现在 aligned 块里，但确实被比对消费。
    coords = alignment.coordinates
    r_span, q_span = coords[0], coords[1]
    if not blocks:
        raise AlignmentError("The query could not be aligned to the reference at all; "
                             "check that the reference matches this gene and species")
    lead, tail = int(q_span[0]), len(query_used) - int(q_span[-1])
    r_start0, r_end0 = int(r_span[0]), int(r_span[-1])
    q_end0 = int(q_span[-1])
    if _can_extend_5p(ref_seq, query_used, blocks, lead, r_start0):
        for k in range(1, lead + 1):
            d[r_start0 - lead + k] = k
        if blocks[0][0] == r_start0 + 1 and blocks[0][2] == lead + 1:
            blocks[0] = (r_start0 - lead + 1, blocks[0][1], 1, blocks[0][3])
        else:
            blocks.insert(0, (r_start0 - lead + 1, r_start0, 1, lead))
        lead = 0
    if _can_extend_3p(ref_seq, query_used, blocks, tail, r_end0, q_end0):
        for k in range(1, tail + 1):
            d[r_end0 + k] = q_end0 + k
        if blocks[-1][1] == r_end0 and blocks[-1][3] == q_end0:
            blocks[-1] = (blocks[-1][0], r_end0 + tail, blocks[-1][2], q_end0 + tail)
        else:
            blocks.append((r_end0 + 1, r_end0 + tail, q_end0 + 1, q_end0 + tail))
        tail = 0
    if lead or tail:
        # reverse 时比对在 RC 空间，其头部对应用户序列的 3' 端；按用户原始方向报告
        five, three = (tail, lead) if reverse else (lead, tail)
        parts = []
        if five:
            parts.append(f"first {five} bp (5' end)")
        if three:
            parts.append(f"last {three} bp (3' end)")
        raise CoverageError(
            "The query is not fully covered by the alignment: " + " and ".join(parts)
            + " could not be aligned to the reference.", length=len(query_used),
            ends=(five, three), reverse=reverse)
    blocks.sort()
    return blocks, d


def build_mapping(ref_seq: str, query_seq: str) -> Mapping:
    """正向/反向互补各比一次，取得分高者（并列取正向）。

    反向时映射字典的值处于 RC 空间，query_seq 字段存 RC 序列；
    坐标换算由 feature_transfer 统一处理。
    注意：不得对 alignments 对象调用 len()——end gap 置 0 时最优解数量是
    天文数字，len 会溢出；.score 与 [0] 均为惰性求值，安全。
    """
    if not ref_seq or not query_seq:
        raise AlignmentError("Cannot align an empty sequence")
    al = _make_aligner()
    fwd = al.align(ref_seq, query_seq)
    qry_rc = revcomp(query_seq)
    rev = al.align(ref_seq, qry_rc)
    if len(ref_seq) < len(query_seq):
        reverse = rev.score > fwd.score
        best = rev if reverse else fwd
        ends = None
        if best.score > 0:
            span = best[0].coordinates[1]
            ends = (int(span[0]), len(query_seq) - int(span[-1]))
            if reverse:
                ends = ends[::-1]
        raise CoverageError(
            f"Reference ({len(ref_seq)} bp) is shorter than query ({len(query_seq)} bp): "
            "reference must cover the whole query.", length=len(query_seq), ends=ends, reverse=reverse)
    if max(rev.score, fwd.score) <= 0:
        raise AlignmentError("No local alignment found. Check the marker, species and input sequence.")
    if rev.score > fwd.score:
        blocks, d = _blocks_and_map(rev[0], ref_seq, qry_rc, reverse=True)
        m = Mapping(orientation="reverse", ref_to_query=d, blocks=blocks,
                    ref_seq=ref_seq, query_seq=qry_rc)
    else:
        blocks, d = _blocks_and_map(fwd[0], ref_seq, query_seq)
        m = Mapping(orientation="forward", ref_to_query=d, blocks=blocks,
                    ref_seq=ref_seq, query_seq=query_seq)
    m._sorted_refs = sorted(d)
    return m


def to_native(pos_rc: int, query_len: int) -> int:
    """RC 空间坐标 → 宿主（FASTA 原始方向）坐标。"""
    return query_len + 1 - pos_rc
