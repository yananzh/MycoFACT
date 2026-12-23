"""Entrez 下载 GenBank（支持窗口截取）+ 磁盘缓存（§6.2）。

长记录（基因组/超长 contig）按 BLAST HSP 窗口 ±flank 截取，避免整条下载与
O(n·m) 全序列比对；efetch 的 seq_start/seq_stop 返回的子记录坐标帧已重建。
"""
import http.client
from hashlib import sha256
import os
import re
import threading
import time
from urllib.error import URLError

from Bio import Entrez, SeqIO

_REGION_RE = re.compile(r"REGION:\s*(\d+)\.\.(\d+)")
# accession 会成为缓存文件名的一部分，必须排除路径分隔符等字符；
# 同时覆盖 NZ_CP012345.1 / NZ_ABCD01000001.1 等带字母前缀的 RefSeq 记录
_ACCESSION_RE = re.compile(r"^(?:[A-Za-z]{2}_[A-Za-z]{2,6}|[A-Za-z]{1,6}_?)\d{5,12}(\.\d+)?$")


class GbFetchError(Exception):
    pass


class Throttle:
    """相邻两次 NCBI 请求的最小间隔（秒）。

    annotate 队列是多线程（默认 2），参考下载可能并发；wait() 加锁保证
    并发线程拿到的请求时刻同样互相错开（与 blast_runner._SubmitThrottle
    同一模式）。
    """

    def __init__(self, min_interval: float):
        self.min_interval = min_interval
        self._last = 0.0
        self._lock = threading.Lock()

    def wait(self):
        with self._lock:
            dt = time.monotonic() - self._last
            if dt < self.min_interval:
                time.sleep(self.min_interval - dt)
            self._last = time.monotonic()


def default_cache_dir() -> str:
    return os.path.join(os.path.expanduser("~"), ".fungal_annot", "cache")


def fetch_gb_text(accession: str, email: str = "", api_key: str = "",
                  window=None, flank: int = 500, max_window: int = 500_000,
                  cache_dir: str | None = None,
                  throttle: Throttle | None = None,
                  seq_len: int | None = None) -> tuple[str, str]:
    """下载 GenBank 文本。window=(subj_start, subj_end)（参考 1-based）时取 ±flank；
    seq_len（参考全长，来自 BLAST 命中）用于把窗口末端夹取到记录范围内，避免
    超出末端的请求被 NCBI 返回不同长度的子记录而触发帧校验失败。

    返回 (gb_text, region)；region 为 "full" 或 "a..b"。带 API key 时限速 10 req/s，
    否则按 NCBI 限制保守取 1.2s 间隔。
    """
    accession = (accession or "").strip()
    if not _ACCESSION_RE.fullmatch(accession):
        raise GbFetchError(f"Invalid accession '{accession}' (expected e.g. MN123456.1 or NC_000001.1)")
    if window:
        s = max(1, window[0] - flank)
        e = window[1] + flank
        if seq_len:
            s = min(s, seq_len)
            e = min(e, seq_len)
        if e - s + 1 > max_window:
            raise GbFetchError(
                f"Window of {e - s + 1} bp exceeds the {max_window} bp limit: {accession} looks like a genome-scale record;"
                "pick a single-marker record as reference")
        region = f"{s}..{e}"
    else:
        region = "full"

    cache_dir = cache_dir or default_cache_dir()
    os.makedirs(cache_dir, exist_ok=True)
    tag = region.replace("..", "-") if window else "full"
    cache_file = os.path.join(cache_dir, f"{accession.replace('.', '_')}_{tag}.gb")
    with _CACHE_LOCKS[hash(os.path.abspath(cache_file)) % len(_CACHE_LOCKS)]:
        cached = _read_text(cache_file)
        checksum = _read_text(cache_file + ".sha256").strip()
        if (_is_complete_gb(cached) and
                (not checksum or checksum == sha256(cached.encode()).hexdigest())):
            return cached, region
        return _download(accession, email, api_key, window, region, throttle, cache_file)


_CACHE_LOCKS = [threading.Lock() for _ in range(64)]
_PUBLIC_RATE = Throttle(1.2)
_KEY_RATE = Throttle(0.35)


def _download(accession, email, api_key, window, region, throttle, cache_file):
    if window:
        s, e = map(int, region.split(".."))

    # 不预设邮箱（NCBI 要求真实联系方式，必须由用户在 Settings / --email 提供）
    email = (email or "").strip()
    if not email:
        raise GbFetchError("NCBI contact email is missing - set it in menu ▸ Settings "
                           "(CLI: pass --email) before downloading.")
    if throttle is None:
        throttle = _KEY_RATE if api_key else _PUBLIC_RATE

    # 邮箱/API Key 随每次调用传入，不写 Entrez 的全局变量（多线程下互不覆盖）
    params = dict(db="nuccore", id=accession, rettype="gb", retmode="text", email=email)
    if api_key:
        params["api_key"] = api_key
    if window:
        params["seq_start"] = s
        params["seq_stop"] = e
    text = None
    for attempt in range(3):
        handle = None
        try:
            throttle.wait()
            handle = Entrez.efetch(**params)
            text = handle.read()
            break
        except (URLError, OSError, http.client.HTTPException) as ex:
            # HTTPException 覆盖截断响应的 IncompleteRead 等读取期协议错误，
            # 否则绕过重试并以原始 traceback 打崩调用方
            if attempt == 2:
                raise GbFetchError(f"Failed to download {accession} after 3 attempts ({type(ex).__name__})") from ex
            time.sleep(5 * (2 ** attempt))
        finally:
            if handle is not None:
                handle.close()
    if not _is_complete_gb(text):
        raise GbFetchError(f"{accession}: response is not GenBank text")
    text = text.replace("\r\n", "\n")
    _write_atomic(cache_file, text)
    _write_atomic(cache_file + ".sha256", sha256(text.encode()).hexdigest())
    return text, region


def _read_text(path: str) -> str:
    try:
        with open(path, encoding="utf-8") as fh:
            return fh.read()
    except (OSError, UnicodeDecodeError):
        return ""


def _is_complete_gb(text) -> bool:
    """GenBank 记录以 LOCUS 开头、以 '//' 结尾；被截断的响应或中断写坏的缓存都不满足。"""
    return bool(text) and "LOCUS" in text[:200] and text.rstrip().endswith("//")


def _write_atomic(path: str, text: str) -> None:
    """先写临时文件再原子替换：中途崩溃不会留下半截缓存。"""
    tmp = f"{path}.{os.getpid()}.{threading.get_ident()}.tmp"
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise


def parse_gb(text: str, region: str = "full"):
    """解析 GenBank 记录；窗口请求时断言返回记录长度与请求区间一致（§6.2 窗口帧守卫），
    防止坐标偏移静默污染全部迁移坐标。"""
    rec = SeqIO.read(_as_handle(text), "genbank")
    if rec is None or len(rec.seq) == 0:
        raise GbFetchError("Parsed GenBank record is empty")
    if region != "full":
        m = _REGION_RE.search(text)
        if m:
            a, b = int(m.group(1)), int(m.group(2))
            if len(rec.seq) != b - a + 1:
                raise GbFetchError(
                    f"Window frame mismatch: requested {a}..{b} ({b - a + 1} bp) but got {len(rec.seq)}bp")
        else:
            raise GbFetchError("Windowed response lacks a REGION declaration; coordinate frame cannot be verified")
    return rec


def extract_region(text: str) -> str:
    m = _REGION_RE.search(text)
    return f"{m.group(1)}..{m.group(2)}" if m else "full"


def _as_handle(text):
    import io
    return io.StringIO(text)
