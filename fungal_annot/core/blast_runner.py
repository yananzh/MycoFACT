"""在线 BLAST（NCBI URL API）+ 命中解析 + 参考排序（§6.1）。

不使用 Biopython 的 NCBIWWW.qblast：它的每次 urlopen 都没有超时，轮询循环没有
总时限也无法取消，且用进程全局变量做节流。这里自己实现 Put/Get 两步协议——
请求带超时、轮询可取消、总时限可配、轮询期网络错误只重试轮询而不重新提交
（重新提交会在 NCBI 侧多开一个任务）。结果仍是 legacy XML，由 NCBIXML 解析。

排序规则：qcovs==100 优先 → 注释完整度（title 线索）→ 模式菌株/培养物记录 →
pident 降序。RefSeq 仅对 rRNA 类预设加分（蛋白编码 marker 无 RefSeq 覆盖）。
"""
import http.client
import re
import threading
import time
from io import StringIO
from urllib.error import URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from Bio.Blast import NCBIXML

from .models import BlastHit
from .presets import GenePreset

NCBI_BLAST_URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
REQUEST_TIMEOUT = 60.0        # 单次 HTTP 请求的超时（秒）
DEFAULT_TIMEOUT = 1200.0      # 提交后等待结果的总时限（秒）
POLL_FIRST_DELAY = 20.0       # 首次取结果前的等待
POLL_INTERVAL = 60.0          # NCBI 要求同一 RID 的轮询间隔 ≥ 1 分钟
MAX_POLL_FAILURES = 5         # 连续多少次轮询网络失败后放弃
_CANCEL_TICK = 1.0            # 等待期间检查取消的粒度（秒）
_NETWORK_ERRORS = (URLError, OSError, http.client.HTTPException)

_CULTURE_RE = re.compile(
    r"(CBS\s?\d|ATCC\s?\d|CMCC|NRRL|DAOM|MUCL|IFF\s?\d|JCM|VKM|"
    r"ex[- ]?type|holotype|neotype|epitype|paratype|isotype|type\s+strain)", re.I)
_REFSEQ_RE = re.compile(r"\b(?:NC|NR|NG)_[0-9]+")


class BlastError(Exception):
    pass


class BlastCancelled(BlastError):
    """调用方（STOP / 项目作废）要求中止；不是失败，UI 按"跳过"处理。"""


class _SubmitThrottle:
    """全局共享的 BLAST 提交节流：并发池下相邻两次提交仍间隔 ≥ min_interval。

    NCBI URL API 礼仪：提交间隔 ≥ ~10 s（状态轮询由 Biopython 内部控制）。
    gb_fetcher.Throttle 同样加锁（annotate 队列多线程，参考下载也可能并发）；
    这里的 wait() 会被多个工作线程同时调用，用锁保证排队线程拿到互相错开的
    提交时刻。
    """

    def __init__(self, min_interval: float):
        self.min_interval = min_interval
        self._last = 0.0
        self._lock = threading.Lock()

    def wait(self, min_interval: float | None = None):
        with self._lock:
            if min_interval is not None:
                self.min_interval = min_interval
            dt = time.monotonic() - self._last
            if dt < self.min_interval:
                time.sleep(self.min_interval - dt)
            self._last = time.monotonic()


SUBMIT_SPACING = 10.0            # NCBI URL API：提交间隔 ≥ ~10 s
_submit_throttle = _SubmitThrottle(SUBMIT_SPACING)


def _check_cancel(should_cancel):
    if should_cancel is not None and should_cancel():
        raise BlastCancelled("BLAST cancelled")


def _sleep(seconds: float, should_cancel=None):
    """可取消的等待：切成小段，每段之间检查一次取消。"""
    remaining = seconds
    while remaining > 0:
        _check_cancel(should_cancel)
        step = min(remaining, _CANCEL_TICK)
        time.sleep(step)
        remaining -= step


def _post(params: dict, timeout: float) -> str:
    """向 NCBI URL API 发一次 POST（测试替换点）。网络层异常原样抛出。"""
    from .. import __version__
    request = Request(NCBI_BLAST_URL, urlencode(params).encode(),
                      {"User-Agent": f"MycoFACT/{__version__}"})
    with urlopen(request, timeout=timeout) as resp:
        return resp.read().decode("utf-8", "replace")


def _extract_ncbi_error(page: str) -> str:
    for pattern in (r'<div class="error msInf">\s*([^<\n]+)',
                    r'<p class="error">\s*([^<\n]+)',
                    r"(Message ID#[^<\n]+)"):
        found = re.search(pattern, page)
        if found:
            return found.group(1).strip()
    return ""


def _parse_submit_page(page: str, blast_db: str) -> tuple[str, int]:
    """提交响应 → (RID, RTOE)。没有 RID 说明被 NCBI 拒绝：抽出其错误信息，
    这是确定性错误（重试不会改变结果）。"""
    rid = re.search(r"RID\s*=\s*(\S+)", page)
    if rid:
        rtoe = re.search(r"RTOE\s*=\s*(\d+)", page)
        return rid.group(1), int(rtoe.group(1)) if rtoe else 0
    msg = _extract_ncbi_error(page)
    if "Database string" in msg:
        raise BlastError(
            f"Online BLAST rejected the database name '{blast_db}' "
            "(NCBI Message ID#56). Check Settings > BLAST database (use core_nt).")
    raise BlastError(f"Error message from NCBI: {msg}" if msg else
                     "NCBI returned neither a request ID nor an error message")


def _submit(params: dict, retries: int, submit_interval: float, should_cancel) -> str:
    """提交任务并返回 RID。此时还没有 RID，网络类错误可以安全地重新提交。"""
    last_ex = None
    for attempt in range(retries):
        _submit_throttle.wait(submit_interval)
        _check_cancel(should_cancel)
        try:
            return _parse_submit_page(_post(params, REQUEST_TIMEOUT),
                                      params["DATABASE"])[0]
        except _NETWORK_ERRORS as ex:
            last_ex = ex
            if attempt < retries - 1:
                _sleep(5 * (2 ** attempt), should_cancel)
    raise BlastError(f"Online BLAST submission failed after {retries} attempts: {last_ex}")


def _wait_for_results(rid: str, timeout: float, should_cancel) -> str:
    """轮询同一个 RID 直到结果就绪。瞬时网络错误只重试轮询（不重新提交）；
    连续失败、超过总时限或 NCBI 报告任务失败/过期都以 BlastError 报出（带 RID，
    便于用户到 NCBI 网站取回结果）。"""
    query = {"CMD": "Get", "RID": rid, "FORMAT_TYPE": "XML",
             "ALIGNMENTS": 500, "DESCRIPTIONS": 500}
    deadline = time.monotonic() + timeout
    delay, failures = POLL_FIRST_DELAY, 0
    while True:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise BlastError(f"Online BLAST timed out after {timeout:.0f} s (RID {rid})")
        _sleep(min(delay, remaining), should_cancel)
        delay = POLL_INTERVAL
        if time.monotonic() >= deadline:
            raise BlastError(f"Online BLAST timed out after {timeout:.0f} s (RID {rid})")
        try:
            page = _post(query, REQUEST_TIMEOUT)
        except _NETWORK_ERRORS as ex:
            failures += 1
            if failures >= MAX_POLL_FAILURES:
                raise BlastError(f"Lost contact with NCBI while waiting for RID {rid}: {ex}") from ex
            continue
        failures = 0
        if not page.strip():
            continue                  # 处理中的空页
        status = re.search(r"Status=(\w+)", page)
        if status is None:
            if "<BlastOutput" in page:
                return page           # 就绪的 XML 不含 Status 行
            msg = _extract_ncbi_error(page)
            raise BlastError(
                f"NCBI returned an error for RID {rid}: {msg}" if msg else
                f"NCBI returned unexpected non-XML response for RID {rid}")
        state = status.group(1).upper()
        if state == "READY":
            if "<BlastOutput" in page:
                return page
            msg = _extract_ncbi_error(page)
            raise BlastError(
                f"NCBI returned READY without BLAST XML for RID {rid}"
                + (f": {msg}" if msg else ""))
        if state in ("FAILED", "UNKNOWN"):
            raise BlastError(f"NCBI reported status {state} for RID {rid} "
                             "(the search failed or the result expired)")


def _entrez_query(text: str) -> str:
    """普通名称（Fusarium）包装成 "Fusarium"[Organism]。NCBI 把裸词当全字段文本
    检索，并不限定物种（实测会返回细菌记录）；已带字段标签 […] 的自定义查询原样透传。"""
    text = text.strip()
    return text if "[" in text else f'"{text}"[Organism]'


def run_blast(seq: str, blast_db: str = "core_nt", organism: str = "",
              hitlist_size: int = 50, retries: int = 3,
              submit_interval: float = SUBMIT_SPACING, email: str = "",
              should_cancel=None, timeout: float = DEFAULT_TIMEOUT) -> list[BlastHit]:
    """提交在线 BLAST 并解析。organism 非空时作为 Entrez query 限定命中范围。

    NCBI URL API 单条通常 1–5 分钟；submit_interval 是**全局**相邻提交的
    最小间隔（由共享节流器执行）——并发池同时跑多条时，提交时刻仍互相
    错开。默认库为 core_nt（NCBI 已将 nt 并入 core_nt，API 层目前仍接受
    nt 别名）；库名为空时回退默认——空 DATABASE 会被 NCBI 以 Message
    ID#56 拒绝。email 随请求带给 NCBI（其使用条款要求可联系的邮箱）。

    should_cancel：无参回调，返回 True 即中止（抛 BlastCancelled），在提交前
    和每个等待间隙检查。timeout：提交后等待结果的总时限（秒）。

    只有网络类异常（URLError/OSError/HTTPException）才重试——提交阶段按指数
    退避重新提交，轮询阶段只重试轮询；NCBI 明确拒绝或 XML 解析失败等确定性
    错误立即上抛，重试不会改变结果，只会拖慢报错。
    """
    blast_db = (blast_db or "").strip() or "core_nt"
    _check_cancel(should_cancel)
    params = {"CMD": "Put", "PROGRAM": "blastn", "DATABASE": blast_db, "QUERY": seq,
              "HITLIST_SIZE": hitlist_size, "EXPECT": 10.0, "tool": "MycoFACT"}
    if organism.strip():
        params["ENTREZ_QUERY"] = _entrez_query(organism)
    if (email or "").strip():
        params["email"] = email.strip()
    rid = _submit(params, retries, submit_interval, should_cancel)
    xml = _wait_for_results(rid, timeout, should_cancel)
    return parse_qblast_xml(xml, query_len=len(seq))


def _with_version(accession: str, *texts) -> str:
    """Hit_accession 常不带版本号，而 Hit_id/Hit_def 里带（gb|AB000004.1|）。
    取带版本的形式——GenBank 缓存键依赖它，否则记录修订后会一直读到旧文件。"""
    if not accession or re.search(r"\.\d+$", accession):
        return accession
    pattern = re.compile(rf"(?<![A-Za-z0-9_]){re.escape(accession)}\.\d+(?!\d)")
    for text in texts:
        found = pattern.search(text or "")
        if found:
            return found.group(0)
    return accession


def parse_qblast_xml(xml: str, query_len: int) -> list[BlastHit]:
    hits = []
    for rec in NCBIXML.parse(StringIO(xml)):
        for aln in rec.alignments:
            if not aln.hsps:
                # 无 HSP 的命中（少数库/参数组合下 XML 只给描述不给区间）：
                # 无法取区间与身份指标，跳过该条而非让 min() 抛 ValueError 崩掉整个解析
                continue
            best_pid, best_hsp = -1.0, None
            spans = []
            for hsp in aln.hsps:
                pid = 100.0 * hsp.identities / max(1, hsp.align_length)
                if pid > best_pid:
                    best_pid, best_hsp = pid, hsp
                spans.append((hsp.query_start, hsp.query_end))  # NCBIXML: 1-based
            qcovs = 100.0 * _merged_len(spans) / max(1, query_len)
            flags = {
                "refseq": bool(_REFSEQ_RE.search(aln.accession)),
                "culture": bool(_CULTURE_RE.search(aln.title or "")),
                "complete_cds": "complete cds" in (aln.title or "").lower(),
                "partial_cds": "partial cds" in (aln.title or "").lower(),
            }
            hits.append(BlastHit(
                accession=_with_version(aln.accession, aln.hit_id, aln.hit_def),
                title=aln.title or aln.hit_def,
                pident=round(best_pid, 2),
                qcovs=qcovs,
                evalue=best_hsp.expect if best_hsp else 0.0,
                subject_len=aln.length,
                # legacy BLAST XML 的负链 HSP 以 sbjct_start > sbjct_end 报告，
                # 先按 HSP 归一化为 lo..hi 再取包络，避免倒置的 subject 区间
                subject_start=min(min(h.sbjct_start, h.sbjct_end) for h in aln.hsps),
                subject_end=max(max(h.sbjct_start, h.sbjct_end) for h in aln.hsps),
                flags=flags,
            ))
    return hits


_LOW_QUALITY_RE = re.compile(
    r"uncultured|environmental sample|metagenom|\bMAG\b|synthetic construct|unverified", re.I)
NEAR_BEST_IDENTITY = 2.0    # 与最佳一致性相差不超过此百分点的命中视为"同等相似"
_INELIGIBLE = {"too_short", "low_quality"}


def hit_issues(h: BlastHit, query_len: int | None = None) -> list[tuple[str, str]]:
    """命中不适合（或值得留意）作参考的原因：[(代码, 说明)]，供排序与界面共用。

    too_short / low_quality 会让命中沉到列表底部；identical 只提示：与查询完全
    一致且满覆盖，很可能就是用户自己已入库的记录，拿它的注释迁移回自己没有验证价值。
    """
    issues = []
    if query_len and h.subject_len and h.subject_len < query_len:
        issues.append(("too_short", f"Reference ({h.subject_len} bp) is shorter than the "
                                    f"query ({query_len} bp); it cannot be used for alignment"))
    if _LOW_QUALITY_RE.search(h.title or ""):
        issues.append(("low_quality", "Uncultured / environmental / MAG / synthetic record: "
                                      "its annotation is usually unreliable"))
    if h.pident >= 100.0 and h.qcovs == 100.0:
        issues.append(("identical", "Identical to the query - possibly your own record "
                                    "already in GenBank"))
    return issues


def is_ineligible(h: BlastHit, query_len: int | None = None) -> bool:
    return any(code in _INELIGIBLE for code, _ in hit_issues(h, query_len))


def default_hits(hits, query_len):
    """Keep ranked, eligible full-query matches only. Never pad with partial hits."""
    unique = {}
    for hit in hits:
        if hit.qcovs == 100.0 and not is_ineligible(hit, query_len):
            unique.setdefault(hit.accession, hit)
    return list(unique.values())


def rank_hits(hits: list[BlastHit], preset: GenePreset | None,
              query_len: int | None = None) -> list[BlastHit]:
    """参考排序（§6.1）。适合的命中在前、不适合的（参考过短 / 低质量记录）沉底；
    每一组内：

    1. 满覆盖（qcovs=100%）优先——BLAST 都没覆盖满的查询，局部比对多半也过不了；
    2. 在一致性（按覆盖度加权：pident × qcovs）"近似最优"的集合内，按注释线索排序
       （complete cds > partial cds，培养物/模式菌株，rRNA 的 RefSeq 加分）；
       线索不能压过明显更低的一致性；
    3. 集合之外按一致性降序。同分保持 NCBI 原顺序（其本身按得分排）。
    """

    def annotation(h: BlastHit) -> int:
        score = 3 if h.flags.get("complete_cds") else 1 if h.flags.get("partial_cds") else 0
        if h.flags.get("culture"):
            score += 2
        if h.flags.get("refseq") and preset and preset.kind == "rRNA":
            score += 1
        return score

    def identity(h: BlastHit) -> float:
        return h.pident * min(h.qcovs, 100.0) / 100.0

    def order_group(group: list[BlastHit]) -> list[BlastHit]:
        if not group:
            return []
        best = max(identity(h) for h in group)
        near = [h for h in group if identity(h) >= best - NEAR_BEST_IDENTITY]
        far = [h for h in group if identity(h) < best - NEAR_BEST_IDENTITY]
        return (sorted(near, key=lambda h: (annotation(h), identity(h)), reverse=True)
                + sorted(far, key=identity, reverse=True))

    eligible = [h for h in hits if not is_ineligible(h, query_len)]
    ineligible = [h for h in hits if is_ineligible(h, query_len)]
    ranked = []
    for pool in (eligible, ineligible):
        full = [h for h in pool if h.qcovs == 100.0]
        partial = [h for h in pool if h.qcovs != 100.0]
        ranked += order_group(full) + order_group(partial)
    return ranked


def _merged_len(spans) -> int:
    spans = sorted(spans)
    total, cur_s, cur_e = 0, None, None
    for s, e in spans:
        if cur_s is None:
            cur_s, cur_e = s, e
        elif s <= cur_e + 1:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s + 1
            cur_s, cur_e = s, e
    if cur_s is not None:
        total += cur_e - cur_s + 1
    return total
