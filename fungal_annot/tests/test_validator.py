"""§6.6 验证器测试：翻译判级（P0-4）/ identity 门禁 / 修饰符格式 / SeqID / N 区段。"""
from fungal_annot.core.models import SeqInput
from fungal_annot.services.pipeline import PipelineConfig, annotate_sequence

CFG = PipelineConfig(online=False)


def _run(seq, ref_gb_text, seq_id="test_seq", **cfg_kw):
    s = SeqInput(seq_id=seq_id, seq=seq, gene_type="tef1",
                 source_qualifiers={"organism": "Fusarium testicum", "strain": "USER001",
                                    "country": "China", "collection_date": "2021-Mar",
                                    "lat_lon": "30.5 N 114.3 E"})
    cfg = PipelineConfig(online=False, **cfg_kw)
    return annotate_sequence(s, cfg, reference_gb_text=ref_gb_text)


def _codes(res, level=None):
    return {i.code for i in res.issues if level is None or i.level == level}


def test_internal_stop_is_error_when_table_certain(ref_record_seq, ref_gb_text):
    """表确定（参考 qualifier=预设=1）时，框内插入终止子 → error（红灯）。"""
    seq, _ = ref_record_seq
    q = seq[300:1600]
    q = q[:402] + "TAA" + q[402:]     # 与 GCA 插入同位（读码框内）
    res = _run(q, ref_gb_text)
    assert "internal_stop" in _codes(res, "error")
    assert res.status == "red"


def test_low_identity_gate(ref_record_seq, ref_gb_text):
    seq, _ = ref_record_seq
    q = list(seq[300:1600])
    # 仅内部突变：局部比对会裁掉持续错配的末端（该行为本身正确），突变放内部
    for i in range(20, len(q) - 20, 13):   # ~7.5% 突变 → exon identity < 97%
        q[i] = "A" if q[i] != "A" else "C"
    res = _run("".join(q), ref_gb_text)
    assert "low_identity" in _codes(res, "error")
    assert res.status == "red"


def test_seqid_invalid(ref_record_seq, ref_gb_text):
    seq, _ = ref_record_seq
    q = seq[300:1600]
    res = _run(q, ref_gb_text, seq_id="my seq")
    assert "seqid_invalid" in _codes(res, "error")


def test_seqid_over_50_chars_invalid(ref_record_seq, ref_gb_text):
    """NCBI Seq-id 上限 50 字符：50 通过，51 报错。"""
    q = ref_record_seq[0][300:1600]
    assert "seqid_invalid" not in _codes(_run(q, ref_gb_text, seq_id="a" * 50))
    assert "seqid_invalid" in _codes(_run(q, ref_gb_text, seq_id="a" * 51), "error")


def test_seqid_trailing_newline_invalid(ref_record_seq, ref_gb_text):
    """fullmatch 必须拒绝末尾带换行的 Seq ID（.match() + $ 会误放行）。"""
    q = ref_record_seq[0][300:1600]
    assert "seqid_invalid" in _codes(_run(q, ref_gb_text, seq_id="abc\n"), "error")


def _warnings(res):
    return _codes(res, "warning")


def test_canonical_intron_has_no_splice_warning(ref_record_seq, ref_gb_text):
    """GT…AG 内含子：正向与反向互补查询都不得有剪接位点警告（链方向换算正确）。"""
    from fungal_annot.core.align_mapper import revcomp
    q = ref_record_seq[0][300:1600]
    for query in (q, revcomp(q)):
        w = _warnings(_run(query, ref_gb_text))
        assert not w & {"splice_site_noncanonical", "intron_too_short"}


def test_noncanonical_splice_site_warning(ref_record_seq, ref_gb_text):
    """供体 GT 被改成 CC：内含子边界不规范，必须提示（反向互补同样）。"""
    from fungal_annot.core.align_mapper import revcomp
    q = list(ref_record_seq[0][300:1600])
    q[300:302] = "CC"
    q = "".join(q)
    assert "splice_site_noncanonical" in _warnings(_run(q, ref_gb_text))
    assert "splice_site_noncanonical" in _warnings(_run(revcomp(q), ref_gb_text))


def test_too_short_intron_warning(ref_record_seq, ref_gb_text):
    """内含子被缩到 15bp（<20）：真菌内含子不会这么短，多半是边界错位。"""
    q = ref_record_seq[0][300:1600]
    q = q[:307] + q[392:]          # 内含子 100bp 删去 85bp，无论缺失落在何处都只剩 15bp
    assert "intron_too_short" in _warnings(_run(q, ref_gb_text))


def test_large_indel_in_cds_warning(ref_record_seq, ref_gb_text):
    """CDS 内 ≥15bp 的框内缺失/插入：蛋白框不破，但属于需要核对的结构差异。"""
    q = ref_record_seq[0][300:1600]
    deleted = q[:500] + q[515:]
    inserted = q[:500] + "GCC" * 5 + q[500:]
    assert "large_indel" in _warnings(_run(deleted, ref_gb_text))
    assert "large_indel" in _warnings(_run(inserted, ref_gb_text))
    small = q[:500] + q[503:]
    assert "large_indel" not in _warnings(_run(small, ref_gb_text))


def test_n_boundary_warning(ref_record_seq, ref_gb_text):
    seq, _ = ref_record_seq
    q = list(seq[300:1600])
    # N 区段横跨 exon2 起点（query pos 401），位于序列内部
    for i in range(398, 403):
        q[i] = "N"
    res = _run("".join(q), ref_gb_text)
    assert "n_boundary" in _codes(res, "warning")


def test_transl_table_conflict_warning(ref_record_seq, ref_gb_text):
    """§2.3：用户选择与参考 qualifier 不一致 → 不静默取其一，warning。"""
    seq, _ = ref_record_seq
    q = seq[300:1600]
    res = _run(q, ref_gb_text, user_transl_table=4)
    assert "transl_table_conflict" in _codes(res, "warning")


def test_preset_unknown_is_red():
    s = SeqInput(seq_id="x", seq="ACGT", gene_type="nonexist")
    res = annotate_sequence(s, CFG, reference_gb_text="dummy")
    assert res.status == "red"
    assert any(i.code == "preset_unknown" for i in res.issues)


def test_low_identity_distinguishes_cds_exon_scope(ref_record_seq, ref_gb_text):
    seq, _ = ref_record_seq
    q = list(seq[300:1600])
    for i in range(20, len(q) - 20, 13):
        q[i] = "A" if q[i] != "A" else "C"
    res = _run("".join(q), ref_gb_text)
    msg = next(i.message for i in res.issues if i.code == "low_identity")
    assert "CDS exon nucleotide identity" in msg


def test_severe_protein_drop_mentions_possible_frameshift(ref_record_seq, ref_gb_text):
    # Delete 1 bp inside 3'-partial CDS (without creating stop) -> severe aa drop (<80%)
    seq, _ = ref_record_seq
    q = seq[300:1050]  # 3'-partial (ends inside exon 2 before TAA)
    # Delete 1 bp near exon 2 start (pos 450 in q) so >35% of aa shifts without stop
    q_fs = q[:450] + q[451:]
    res = _run(q_fs, ref_gb_text)
    prot_issues = [i for i in res.issues if i.code == "protein_identity"]
    assert prot_issues and "possible frameshift" in prot_issues[0].message
