"""§6.4 坐标映射单元测试：完全一致 / indel / 末端截断 / 反向互补 / 长参考窗口。"""
import random
import re
import pytest

from fungal_annot.core.align_mapper import AlignmentError, build_mapping, revcomp, to_native


def test_forward_internal_fragment(ref_record_seq):
    seq, _ = ref_record_seq
    q = seq[300:1600]
    m = build_mapping(seq, q)
    assert m.orientation == "forward"
    assert m.aligned_ref_interval == (301, 1600)
    assert m.identity() == pytest.approx(1.0)
    assert m.ref_to_query[301] == 1
    assert m.ref_to_query[1600] == 1300


def test_reverse_orientation(ref_record_seq):
    seq, _ = ref_record_seq
    q = revcomp(seq[300:1600])
    m = build_mapping(seq, q)
    assert m.orientation == "reverse"
    assert m.ref_to_query[301] == 1            # RC 空间坐标
    assert to_native(m.ref_to_query[301], len(q)) == 1300
    assert to_native(m.ref_to_query[1600], len(q)) == 1


def test_insertion_mapping(ref_record_seq):
    seq, _ = ref_record_seq
    q = seq[300:1600]
    q = q[:402] + "GCA" + q[402:]
    m = build_mapping(seq, q)
    assert m.aligned_ref_interval == (301, 1600)
    d = m.ref_to_query
    assert len(d) == 1300                            # 参考侧全部有映射
    missing_q = sorted(set(range(1, 1304)) - set(d.values()))
    assert len(missing_q) == 3                       # 恰好 3 个查询碱基（插入）无参考对应
    assert m.identity() > 0.99


def test_deletion_mapping(ref_record_seq):
    seq, _ = ref_record_seq
    q = seq[300:1600]
    q = q[:500] + q[503:]                            # 删除 3bp（对应 ref 801..803）
    m = build_mapping(seq, q)
    d = m.ref_to_query
    assert m.aligned_ref_interval == (301, 1600)
    missing_ref = [p for p in range(301, 1601) if p not in d]
    assert len(missing_ref) == 3                     # 恰好 3 个参考碱基落入 gap，无映射
    assert sorted(d.values()) == list(range(1, len(q) + 1))   # 查询侧无空洞
    assert m.identity() > 0.99


def test_identity_counts_gap_columns(ref_record_seq):
    """30bp 缺失而无错配：identity 按比对列数（含 gap）计，不能仍是 100%。"""
    seq, _ = ref_record_seq
    q = seq[300:1600]
    q = q[:500] + q[530:]
    m = build_mapping(seq, q)
    assert m.identity() == pytest.approx(1270 / 1300)


def test_identity_span_counts_only_gaps_inside_span(ref_record_seq):
    """ref_span 只统计该区间内的 gap：缺失在 ref 801..830，span 不含它则仍为 100%。"""
    seq, _ = ref_record_seq
    q = seq[300:1600]
    q = q[:500] + q[530:]
    m = build_mapping(seq, q)
    assert m.identity((301, 700)) == pytest.approx(1.0)
    assert m.identity((701, 1149)) == pytest.approx(419 / 449)


def test_long_reference_window_scale(ref_record_seq):
    """查询仅为长参考（~22.6kb）的内部片段：§6.4 禁止全序列比对的前提是先窗口截取，
    此处验证对长参考本身做一次 glocal 比对的坐标正确性。"""
    seq, _ = ref_record_seq
    rng = random.Random(7)
    big = ("".join(rng.choice("ACGT") for _ in range(10000))
           + seq
           + "".join(rng.choice("ACGT") for _ in range(10000)))
    q = seq[300:1600]
    m = build_mapping(big, q)
    assert m.aligned_ref_interval == (10301, 11600)
    assert m.ref_to_query[10301] == 1
    assert m.identity() == pytest.approx(1.0)


def test_unaligned_ends_error_reports_which_end_and_how_many(ref_record_seq):
    """查询两端有无法比对的序列（引物/载体残留等）：报错要说明哪一端、多少 bp，
    反向互补的查询按其原始方向报告（5' 端仍是用户序列的第一个碱基）。"""
    seq, _ = ref_record_seq

    def mismatching(base):
        return "A" if base != "A" else "C"

    # 垃圾序列的每个碱基都取与对角线上对应参考碱基不同的（偶然匹配会被局部比对
    # 吸收几个碱基，所以不断言具体 bp 数，而断言朝向换算这一性质）
    left = "".join(mismatching(seq[288 + i]) for i in range(12))
    right = "".join(mismatching(seq[1600 + i]) for i in range(8))
    q = left + seq[300:1600] + right

    def unaligned(query):
        with pytest.raises(AlignmentError) as ex:
            build_mapping(seq, query)
        five = re.search(r"first (\d+) bp \(5' end\)", str(ex.value))
        three = re.search(r"last (\d+) bp \(3' end\)", str(ex.value))
        assert five and three
        return int(five.group(1)), int(three.group(1))

    five, three = unaligned(q)
    assert five > 0 and three > 0 and five != three      # 两端数字不同，互换才可辨
    assert unaligned(revcomp(q)) == (three, five)         # 反向互补：按用户原始方向换算


def test_unaligned_single_end_only_names_that_end(ref_record_seq):
    seq, _ = ref_record_seq
    left = "".join(("A" if seq[288 + i] != "A" else "C") for i in range(12))
    with pytest.raises(AlignmentError) as ex:
        build_mapping(seq, left + seq[300:1600])
    assert "5' end" in str(ex.value) and "3' end" not in str(ex.value)


def test_ref_shorter_than_query_rejected(ref_record_seq):
    seq, _ = ref_record_seq
    with pytest.raises(AlignmentError):
        build_mapping(seq[300:1600], seq[200:1700])


def test_terminal_mismatch_up_to_3bp_is_extended_when_ref_has_room(ref_record_seq):
    seq, _ = ref_record_seq
    base = seq[300:1600]
    flip = lambda c: "A" if c != "A" else "C"  # noqa: E731
    # 1 bp mismatch at 5' end + 3 bp mismatches at 3' end
    q = flip(base[0]) + base[1:-3] + "".join(flip(c) for c in base[-3:])

    for query, want_ori in ((q, "forward"), (revcomp(q), "reverse")):
        m = build_mapping(seq, query)
        assert m.orientation == want_ori
        assert m.aligned_ref_interval == (301, 1600)
        assert m.ref_to_query[301] == 1
        assert m.ref_to_query[1600] == len(q)
        assert m.identity() == pytest.approx((len(q) - 4) / len(q))


def test_terminal_mismatch_not_extended_past_reference_bounds(ref_record_seq):
    seq, _ = ref_record_seq
    # Query has 2 extra bases upstream of ref pos 1
    q = "AA" + seq[:500]
    with pytest.raises(AlignmentError, match="5' end"):
        build_mapping(seq, q)


def test_terminal_mismatch_over_3bp_still_raises(ref_record_seq):
    seq, _ = ref_record_seq
    base = seq[300:1600]
    # 8 bp mismatching tail (same style as test_unaligned_ends_error_reports_which_end_and_how_many)
    tail = "".join(("A" if seq[1600 + i] != "A" else "C") for i in range(8))
    with pytest.raises(AlignmentError, match="3' end"):
        build_mapping(seq, base + tail)
