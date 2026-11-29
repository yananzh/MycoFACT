"""core.blast_runner 单元测试：并发池的共享提交节流 + run_blast（提交/轮询/超时/取消）。

全部离线：NCBI 与时钟都是替身，不访问网络、不真实等待。
"""
import threading

import pytest

from fungal_annot.core import blast_runner as br
from fungal_annot.core.models import BlastHit


# ---- 共享提交节流器 ---------------------------------------------------------
def test_submit_throttle_spaces_concurrent_submits(monkeypatch):
    """并发池下共享节流：3 个线程同时 wait()，提交时刻互相错开 ≥ min_interval。"""
    now = {"t": 100.0}
    monkeypatch.setattr(br.time, "monotonic", lambda: now["t"])
    monkeypatch.setattr(br.time, "sleep", lambda s: now.__setitem__("t", now["t"] + s))

    th = br._SubmitThrottle(10.0)
    barrier = threading.Barrier(3)
    ts = []

    def worker():
        barrier.wait()
        th.wait()
        ts.append(now["t"])

    threads = [threading.Thread(target=worker) for _ in range(3)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert ts == sorted(ts)
    for a, b in zip(ts, ts[1:]):
        assert b - a >= 10.0 - 1e-9      # 相邻提交间隔不小于节流窗口


def test_submit_throttle_no_wait_when_spaced(monkeypatch):
    """距上次提交已超过间隔时不 sleep。"""
    now = {"t": 100.0}
    monkeypatch.setattr(br.time, "monotonic", lambda: now["t"])
    slept = []
    monkeypatch.setattr(br.time, "sleep", lambda s: slept.append(s))

    th = br._SubmitThrottle(10.0)
    th.wait()                            # _last=0 → dt=100 ≥ 10，不等待
    now["t"] = 200.0
    th.wait(5.0)                         # 显式改窗口，仍远超间隔
    assert slept == []


# ---- run_blast：假 NCBI + 假时钟 ----------------------------------------------
PUT_OK = "<html>RID = R1\nRTOE = 5\n</html>"


class FakeNcbi:
    """替身 NCBI：按 CMD 区分提交/取结果并记录请求；页面项为异常实例时抛出。
    get_pages 用尽后重复最后一项。时钟是假的：sleep 只推进时间，测试瞬间完成。"""

    def __init__(self, monkeypatch, puts=(PUT_OK,), gets=("<BlastOutput/>",), parse=None):
        self.put_pages, self.get_pages = list(puts), list(gets)
        self.puts, self.gets, self.timeouts, self.throttle_waits = [], [], [], []
        self.now = 1000.0
        monkeypatch.setattr(br, "_post", self._post)
        monkeypatch.setattr(br, "parse_qblast_xml",
                            parse or (lambda xml, query_len: [{"len": query_len}]))
        monkeypatch.setattr(br._submit_throttle, "wait",
                            lambda iv=None: self.throttle_waits.append(iv))
        monkeypatch.setattr(br.time, "monotonic", lambda: self.now)
        monkeypatch.setattr(br.time, "sleep", self._sleep)

    def _sleep(self, seconds):
        self.now += seconds

    def _post(self, params, timeout):
        self.timeouts.append(timeout)
        if params["CMD"] == "Put":
            self.puts.append(params)
            pages = self.put_pages
        else:
            self.gets.append(params)
            pages = self.get_pages
        page = pages.pop(0) if len(pages) > 1 else pages[0]
        if isinstance(page, Exception):
            raise page
        return page


def test_run_blast_submits_params_and_throttles(monkeypatch):
    """提交参数透传 NCBI；经共享节流器；每次请求都带超时；organism 为空时不加 Entrez 过滤。"""
    net = FakeNcbi(monkeypatch)
    hits = br.run_blast("ACGT", blast_db="core_nt", organism="Fusarium",
                        hitlist_size=20, submit_interval=7, email="me@host.org")
    put = net.puts[0]
    assert (put["PROGRAM"], put["DATABASE"], put["QUERY"]) == ("blastn", "core_nt", "ACGT")
    assert str(put["HITLIST_SIZE"]) == "20" and put["ENTREZ_QUERY"] == '"Fusarium"[Organism]'
    assert put["email"] == "me@host.org" and put["tool"] == "MycoFACT"
    assert net.gets[0]["RID"] == "R1" and net.gets[0]["FORMAT_TYPE"] == "XML"
    assert net.throttle_waits == [7]
    assert hits == [{"len": 4}]
    assert set(net.timeouts) == {br.REQUEST_TIMEOUT}      # 没有无限期阻塞的请求

    br.run_blast("ACGT")
    assert "ENTREZ_QUERY" not in net.puts[1]               # 空 organism → 无过滤
    assert net.throttle_waits == [7, br.SUBMIT_SPACING]


@pytest.mark.parametrize("given, sent", [
    ("Fusarium", '"Fusarium"[Organism]'),
    ("  Fusarium oxysporum ", '"Fusarium oxysporum"[Organism]'),
    ("txid5506[Organism:exp]", "txid5506[Organism:exp]"),                 # 已带字段标签：原样
    ("Fusarium[Organism] NOT uncultured", "Fusarium[Organism] NOT uncultured"),
])
def test_organism_filter_is_scoped_to_the_organism_field(monkeypatch, given, sent):
    """回归：裸词 "Fusarium" 作为 Entrez 查询不限定物种（实测会返回细菌）；
    必须写成 "…"[Organism]。用户自己写了字段标签/布尔式时不改动。"""
    net = FakeNcbi(monkeypatch)
    br.run_blast("ACGT", organism=given)
    assert net.puts[0]["ENTREZ_QUERY"] == sent


def test_run_blast_polls_until_ready_without_resubmitting(monkeypatch):
    """结果未就绪（WAITING / 空页）只继续轮询同一个 RID，绝不重新提交任务。"""
    net = FakeNcbi(monkeypatch, gets=("Status=WAITING\n", "\n\n", "<BlastOutput/>"))
    assert br.run_blast("ACGT") == [{"len": 4}]
    assert len(net.puts) == 1 and len(net.gets) == 3
    assert {g["RID"] for g in net.gets} == {"R1"}


def test_poll_network_error_does_not_resubmit(monkeypatch):
    """轮询期的瞬时网络错误只重试轮询：重新提交会在 NCBI 侧多开一个任务。"""
    from urllib.error import URLError
    net = FakeNcbi(monkeypatch, gets=(URLError("blip"), "<BlastOutput/>"))
    assert br.run_blast("ACGT") == [{"len": 4}]
    assert len(net.puts) == 1 and len(net.gets) == 2


def test_poll_gives_up_after_repeated_network_errors(monkeypatch):
    """持续不通不能无限轮询：连续失败达上限即报错并带上 RID（便于人工到 NCBI 取回）。"""
    from urllib.error import URLError
    net = FakeNcbi(monkeypatch, gets=(URLError("down"),))
    with pytest.raises(br.BlastError, match="R1"):
        br.run_blast("ACGT")
    assert len(net.puts) == 1


def test_run_blast_times_out_with_rid(monkeypatch):
    """任务一直 WAITING：超过总时限即报错（含 RID），不再无限期占着线程。"""
    net = FakeNcbi(monkeypatch, gets=("Status=WAITING\n",))
    with pytest.raises(br.BlastError, match=r"timed out.*R1"):
        br.run_blast("ACGT", timeout=300)
    assert net.now - 1000.0 >= 300


def test_cancel_between_polls_raises_cancelled(monkeypatch):
    """取消在轮询间隙生效（不必等 NCBI 返回）；此前已提交的任务不会重复提交。"""
    net = FakeNcbi(monkeypatch, gets=("Status=WAITING\n",))
    with pytest.raises(br.BlastCancelled):
        br.run_blast("ACGT", should_cancel=lambda: len(net.gets) >= 1)
    assert len(net.puts) == 1 and len(net.gets) == 1


def test_cancel_before_submit_never_contacts_ncbi(monkeypatch):
    net = FakeNcbi(monkeypatch)
    with pytest.raises(br.BlastCancelled):
        br.run_blast("ACGT", should_cancel=lambda: True)
    assert net.puts == [] and net.gets == []


def test_ncbi_rejection_is_not_retried(monkeypatch):
    """NCBI 明确拒绝（Message ID）是确定性错误：立即报错，不重试、不退避。"""
    page = '<div class="error msInf">Message ID#24 Error: bogus request</div>'
    net = FakeNcbi(monkeypatch, puts=(page,))
    with pytest.raises(br.BlastError, match="bogus request"):
        br.run_blast("ACGT", retries=3)
    assert len(net.puts) == 1 and net.now == 1000.0


def test_database_name_rejection_gives_actionable_message(monkeypatch):
    page = '<div class="error msInf">Message ID#56 Error: Database string is empty</div>'
    FakeNcbi(monkeypatch, puts=(page,))
    with pytest.raises(br.BlastError, match="database name"):
        br.run_blast("ACGT")


@pytest.mark.parametrize("status", ["FAILED", "UNKNOWN"])
def test_failed_or_expired_job_is_an_error(monkeypatch, status):
    FakeNcbi(monkeypatch, gets=(f"Status={status}\n",))
    with pytest.raises(br.BlastError, match=rf"{status}.*R1"):
        br.run_blast("ACGT")


def test_submit_network_errors_retried_with_backoff(monkeypatch):
    """提交阶段（尚无 RID）的网络错误按 5/10 秒退避重试，成功后正常返回。"""
    from urllib.error import URLError
    net = FakeNcbi(monkeypatch, puts=(URLError("a"), URLError("b"), PUT_OK))
    assert br.run_blast("ACGT", retries=3) == [{"len": 4}]
    assert len(net.puts) == 3
    assert net.now - 1000.0 >= 5 + 10


def test_submit_gives_up_after_retries(monkeypatch):
    from urllib.error import URLError
    net = FakeNcbi(monkeypatch, puts=(URLError("down"),))
    with pytest.raises(br.BlastError, match="3 attempts"):
        br.run_blast("ACGT", retries=3)
    assert len(net.puts) == 3 and net.gets == []


# ---- rank_hits：参考排序 -----------------------------------------------------
def _hit(acc, qcovs, pident=99.0, flags=None):
    return BlastHit(accession=acc, title=acc, pident=pident, qcovs=qcovs,
                    flags=flags or {})


def test_rank_hits_prefers_full_coverage_then_completeness():
    """qcovs 满覆盖优先 → 注释完整度（complete_cds > 培养物线索 > partial）→ pident。"""
    full_partial = _hit("A", 100.0, flags={"partial_cds": True})
    full_culture = _hit("B", 100.0, flags={"culture": True})
    full_complete = _hit("C", 100.0, flags={"complete_cds": True})
    partial_cov = _hit("D", 90.0, flags={"complete_cds": True})
    ranked = br.rank_hits([partial_cov, full_culture, full_complete, full_partial], None)
    assert [h.accession for h in ranked] == ["C", "B", "A", "D"]


def test_rank_hits_refseq_bonus_only_for_rrna():
    """RefSeq 加分仅对 rRNA 类预设生效（蛋白编码 marker 无 RefSeq 覆盖）：
    其余线索相同时，rRNA 参考中 RefSeq 记录优先；CDS 参考中不起作用。"""
    refseq = _hit("R", 100.0, pident=98.0, flags={"refseq": True, "culture": True})
    plain = _hit("P", 100.0, pident=99.5, flags={"culture": True})
    cds = br.GenePreset(name="tef1", kind="CDS", transl_table=1,
                        feature_types=["gene", "CDS"])
    assert [h.accession for h in br.rank_hits([refseq, plain], cds)] == ["P", "R"]
    rrna = br.GenePreset(name="LSU", kind="rRNA", transl_table=None,
                         feature_types=["gene", "rRNA"])
    assert [h.accession for h in br.rank_hits([refseq, plain], rrna)] == ["R", "P"]


def _ranked(hits, query_len=None, preset=None):
    return [h.accession for h in br.rank_hits(hits, preset, query_len=query_len)]


def test_rank_hits_annotation_only_decides_among_near_best_identity():
    """先圈出"一致性近似最优"的集合，再在其中按注释线索选：差 1.4 个百分点的
    complete cds 值得换；差 5 个百分点的不值得——不能让注释线索压过明显更低的一致性。"""
    best = _hit("X", 100.0, pident=99.9)
    annotated_near = _hit("Y", 100.0, pident=98.5, flags={"complete_cds": True})
    annotated_far = _hit("Z", 100.0, pident=95.0, flags={"complete_cds": True})
    assert _ranked([best, annotated_far, annotated_near]) == ["Y", "X", "Z"]


def test_rank_hits_identity_is_weighted_by_coverage():
    """一致性按覆盖度加权：只有 40% 查询被覆盖的 100% 命中，不如覆盖 95% 的 97% 命中。"""
    short_perfect = _hit("A", 40.0, pident=100.0)
    long_good = _hit("B", 95.0, pident=97.0)
    assert _ranked([short_perfect, long_good]) == ["B", "A"]


def test_rank_hits_puts_too_short_references_last():
    """参考比查询还短时 build_mapping 必然报错：沉到最后（仍保留在列表里）。"""
    short = BlastHit(accession="S", title="s", pident=100.0, qcovs=100.0, subject_len=800,
                     flags={"complete_cds": True})
    ok = BlastHit(accession="N", title="n", pident=97.0, qcovs=100.0, subject_len=2000)
    assert _ranked([short, ok], query_len=1000) == ["N", "S"]
    assert _ranked([short, ok]) == ["S", "N"]            # 不给查询长度则不做该判断


def test_rank_hits_puts_low_quality_records_last():
    """uncultured / environmental sample / MAG 等记录的注释不可靠：沉到最后。"""
    titles = ["Uncultured fungus clone X18S", "Fusarium environmental sample isolate 3",
              "Fusarium sp. MAG bin 7 genomic sequence", "Synthetic construct tef1"]
    bad = [BlastHit(accession=f"B{i}", title=t, pident=100.0, qcovs=100.0)
           for i, t in enumerate(titles)]
    good = BlastHit(accession="G", title="Fusarium solani tef1 gene", pident=96.0, qcovs=100.0)
    ranked = _ranked(bad + [good])
    assert ranked[0] == "G" and set(ranked[1:]) == {"B0", "B1", "B2", "B3"}


def test_hit_issues_explains_why():
    short = BlastHit(accession="S", title="x", subject_len=800, pident=99.0, qcovs=100.0)
    junk = BlastHit(accession="U", title="Uncultured fungus", pident=99.0, qcovs=100.0)
    same = BlastHit(accession="I", title="x", subject_len=2000, pident=100.0, qcovs=100.0)
    fine = BlastHit(accession="F", title="x", subject_len=2000, pident=99.0, qcovs=100.0)
    codes = lambda h: [c for c, _ in br.hit_issues(h, 1000)]   # noqa: E731
    assert codes(short) == ["too_short"] and codes(junk) == ["low_quality"]
    assert codes(same) == ["identical"] and codes(fine) == []
    assert br.is_ineligible(short, 1000) and br.is_ineligible(junk, 1000)
    assert not br.is_ineligible(same, 1000)          # 自命中只提示，不降级


# ---- parse_qblast_xml：负链 HSP 的 subject 区间归一化 ------------------------
_BLAST_XML = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_program>blastn</BlastOutput_program>
  <BlastOutput_version>BLASTN 2.16.0+</BlastOutput_version>
  <BlastOutput_db>core_nt</BlastOutput_db>
  <BlastOutput_query-ID>Query_1</BlastOutput_query-ID>
  <BlastOutput_query-def>tef1</BlastOutput_query-def>
  <BlastOutput_query-len>400</BlastOutput_query-len>
  <BlastOutput_param><Parameters><Parameters_expect>0.05</Parameters_expect></Parameters></BlastOutput_param>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_num>1</Iteration_num>
      <Iteration_hits>
        <Hit>
          <Hit_num>1</Hit_num>
          <Hit_id>gnl|BL_ORD_ID|0</Hit_id>
          <Hit_def>ref|NC_000001.1| marker complete cds</Hit_def>
          <Hit_accession>NC_000001.1</Hit_accession>
          <Hit_len>5000</Hit_len>
          <Hit_hsps>
            <Hsp>
              <Hsp_num>1</Hsp_num>
              <Hsp_bit-score>250.0</Hsp_bit-score>
              <Hsp_score>500</Hsp_score>
              <Hsp_evalue>1e-60</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>200</Hsp_query-to>
              <Hsp_hit-from>800</Hsp_hit-from>
              <Hsp_hit-to>600</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>-1</Hsp_hit-frame>
              <Hsp_identity>198</Hsp_identity>
              <Hsp_positive>198</Hsp_positive>
              <Hsp_gaps>0</Hsp_gaps>
              <Hsp_align-len>200</Hsp_align-len>
              <Hsp_qseq>ACGT</Hsp_qseq>
              <Hsp_hseq>ACGT</Hsp_hseq>
            </Hsp>
            <Hsp>
              <Hsp_num>2</Hsp_num>
              <Hsp_bit-score>80.0</Hsp_bit-score>
              <Hsp_score>160</Hsp_score>
              <Hsp_evalue>1e-15</Hsp_evalue>
              <Hsp_query-from>301</Hsp_query-from>
              <Hsp_query-to>400</Hsp_query-to>
              <Hsp_hit-from>500</Hsp_hit-from>
              <Hsp_hit-to>400</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>-1</Hsp_hit-frame>
              <Hsp_identity>90</Hsp_identity>
              <Hsp_positive>90</Hsp_positive>
              <Hsp_gaps>0</Hsp_gaps>
              <Hsp_align-len>100</Hsp_align-len>
              <Hsp_qseq>ACGT</Hsp_qseq>
              <Hsp_hseq>ACGT</Hsp_hseq>
            </Hsp>
          </Hit_hsps>
        </Hit>
        <Hit>
          <Hit_num>2</Hit_num>
          <Hit_id>gnl|BL_ORD_ID|1</Hit_id>
          <Hit_def>some strain</Hit_def>
          <Hit_accession>AB000002.1</Hit_accession>
          <Hit_len>3000</Hit_len>
          <Hit_hsps>
            <Hsp>
              <Hsp_num>1</Hsp_num>
              <Hsp_bit-score>200.0</Hsp_bit-score>
              <Hsp_score>400</Hsp_score>
              <Hsp_evalue>1e-50</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>200</Hsp_query-to>
              <Hsp_hit-from>100</Hsp_hit-from>
              <Hsp_hit-to>299</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>1</Hsp_hit-frame>
              <Hsp_identity>196</Hsp_identity>
              <Hsp_positive>196</Hsp_positive>
              <Hsp_gaps>0</Hsp_gaps>
              <Hsp_align-len>200</Hsp_align-len>
              <Hsp_qseq>ACGT</Hsp_qseq>
              <Hsp_hseq>ACGT</Hsp_hseq>
            </Hsp>
          </Hit_hsps>
        </Hit>
      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>"""


def test_parse_qblast_xml_normalizes_minus_strand_subject_span():
    """legacy BLAST XML 的负链 HSP 以 hit-from > hit-to 报告；subject 区间须
    先按 HSP 归一化为 lo..hi 再跨 HSP 取包络，否则窗口截取失真/误报错误。"""
    hits = br.parse_qblast_xml(_BLAST_XML, query_len=400)
    minus, plus = hits
    # 负链两段 HSP：800..600 与 500..400 → 包络 400..800（旧实现给出 500..600）
    assert (minus.subject_start, minus.subject_end) == (400, 800)
    assert minus.subject_len == 5000
    assert minus.pident == 99.0          # 最佳 HSP：198/200
    assert minus.qcovs == 75.0           # (1..200)+(301..400) 合并 300bp / 400
    # 正链 HSP 不受影响
    assert (plus.subject_start, plus.subject_end) == (100, 299)
    assert plus.pident == 98.0
    assert plus.flags["complete_cds"] is False
    assert minus.flags["complete_cds"] is True   # title 线索解析仍工作


# ---- parse_qblast_xml：无 HSP 命中的守卫 -------------------------------------
_XML_HEADER = """<?xml version="1.0"?>
<BlastOutput>
  <BlastOutput_program>blastn</BlastOutput_program>
  <BlastOutput_version>BLASTN 2.16.0+</BlastOutput_version>
  <BlastOutput_db>core_nt</BlastOutput_db>
  <BlastOutput_query-ID>Query_1</BlastOutput_query-ID>
  <BlastOutput_query-def>tef1</BlastOutput_query-def>
  <BlastOutput_query-len>400</BlastOutput_query-len>
  <BlastOutput_param><Parameters><Parameters_expect>0.05</Parameters_expect></Parameters></BlastOutput_param>
  <BlastOutput_iterations>
    <Iteration>
      <Iteration_num>1</Iteration_num>
      <Iteration_hits>
"""

_XML_FOOTER = """      </Iteration_hits>
    </Iteration>
  </BlastOutput_iterations>
</BlastOutput>"""

_HSP = """        <Hit>
          <Hit_num>{n}</Hit_num>
          <Hit_id>gnl|BL_ORD_ID|{n}</Hit_id>
          <Hit_def>some strain</Hit_def>
          <Hit_accession>{acc}</Hit_accession>
          <Hit_len>3000</Hit_len>
          <Hit_hsps>{hsps}</Hit_hsps>
        </Hit>
"""

_GOOD_HSP = """<Hsp>
              <Hsp_num>1</Hsp_num>
              <Hsp_bit-score>200.0</Hsp_bit-score>
              <Hsp_score>400</Hsp_score>
              <Hsp_evalue>1e-50</Hsp_evalue>
              <Hsp_query-from>1</Hsp_query-from>
              <Hsp_query-to>200</Hsp_query-to>
              <Hsp_hit-from>100</Hsp_hit-from>
              <Hsp_hit-to>299</Hsp_hit-to>
              <Hsp_query-frame>1</Hsp_query-frame>
              <Hsp_hit-frame>1</Hsp_hit-frame>
              <Hsp_identity>196</Hsp_identity>
              <Hsp_positive>196</Hsp_positive>
              <Hsp_gaps>0</Hsp_gaps>
              <Hsp_align-len>200</Hsp_align-len>
              <Hsp_qseq>ACGT</Hsp_qseq>
              <Hsp_hseq>ACGT</Hsp_hseq>
            </Hsp>"""


def test_parse_qblast_xml_skips_hit_without_hsps():
    """回归：无 HSP 的命中（XML 只有描述没有区间）曾让 min() 抛 ValueError
    崩掉整个解析、丢掉全部命中；现在跳过该条，正常命中不受影响。"""
    xml = (_XML_HEADER
           + _HSP.format(n=1, acc="EMPTY00.1", hsps="")
           + _HSP.format(n=2, acc="AB000003.1", hsps=_GOOD_HSP)
           + _XML_FOOTER)
    hits = br.parse_qblast_xml(xml, query_len=400)
    assert [h.accession for h in hits] == ["AB000003.1"]
    assert (hits[0].subject_start, hits[0].subject_end) == (100, 299)


# ---- parse_qblast_xml：accession 带版本号（缓存键依赖它）------------------------
def test_parse_qblast_xml_recovers_version_from_hit_id():
    """Hit_accession 常不带版本号而 Hit_id 带（gb|AB000004.1|）：取带版本的，
    否则 GenBank 缓存键不含版本，记录修订后会一直读到旧文件。"""
    hit = _HSP.format(n=1, acc="AB000004", hsps=_GOOD_HSP).replace(
        "gnl|BL_ORD_ID|1", "gb|AB000004.1|")
    other = _HSP.format(n=2, acc="CD000005", hsps=_GOOD_HSP)   # Hit_id 无版本 → 保持原样
    hits = br.parse_qblast_xml(_XML_HEADER + hit + other + _XML_FOOTER, query_len=400)
    assert [h.accession for h in hits] == ["AB000004.1", "CD000005"]


# ---- run_blast：解析失败是确定性错误 -----------------------------------------
def test_run_blast_parse_error_propagates_without_retry(monkeypatch):
    """结果 XML 解析失败等确定性错误原样上抛：不重试，也不重新提交。"""
    def bad_parse(xml, query_len):
        raise ValueError("corrupt xml")

    net = FakeNcbi(monkeypatch, parse=bad_parse)
    with pytest.raises(ValueError, match="corrupt xml"):
        br.run_blast("ACGT", retries=3)
    assert len(net.puts) == 1


@pytest.mark.parametrize("page", [
    "<html><body>503 Service Unavailable</body></html>",
    "Status=READY\n<div class=\"error msInf\">NCBI busy</div>",
])
def test_wait_for_results_rejects_non_xml_response(monkeypatch, page):
    """CMD=Get 返回 HTML 错误页或不含 <BlastOutput 的 READY 页时，必须报含 RID 的 BlastError。"""
    FakeNcbi(monkeypatch, gets=(page,))
    with pytest.raises(br.BlastError, match="R1"):
        br.run_blast("ACGT")


def test_run_blast_clamps_poll_sleep_to_timeout(monkeypatch):
    """小 timeout 或接近截止时限时，轮询等待不得超出 timeout。"""
    net = FakeNcbi(monkeypatch, gets=("Status=WAITING\n",))
    with pytest.raises(br.BlastError, match=r"timed out.*R1"):
        br.run_blast("ACGT", timeout=5)
    assert net.now - 1000.0 == 5.0

    net2 = FakeNcbi(monkeypatch, gets=("Status=WAITING\n",))
    with pytest.raises(br.BlastError, match=r"timed out.*R1"):
        br.run_blast("ACGT", timeout=25)
    assert net2.now - 1000.0 == 25.0

