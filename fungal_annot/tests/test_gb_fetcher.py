"""gb_fetcher 邮箱门禁（不预设邮箱）：缺失即报错、用户邮箱原样生效、缓存命中不受影响。"""
import threading

import pytest


def test_throttle_spaces_concurrent_requests(monkeypatch):
    """回归：annotate 队列多线程，并发 Entrez 下载经 Throttle 错开 ≥ min_interval
    （与 blast_runner._SubmitThrottle 同一保证；旧实现无锁，_last 存在竞争）。"""
    from fungal_annot.core import gb_fetcher as gf

    now = {"t": 100.0}
    monkeypatch.setattr(gf.time, "monotonic", lambda: now["t"])
    monkeypatch.setattr(gf.time, "sleep", lambda s: now.__setitem__("t", now["t"] + s))

    th = gf.Throttle(1.2)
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
        assert b - a >= 1.2 - 1e-9      # 相邻请求间隔不小于节流窗口


def test_missing_email_raises(tmp_path):
    """邮箱缺失/全空白：直接报错并指引用户填写（不得回退到任何预设地址）。"""
    from fungal_annot.core.gb_fetcher import GbFetchError, fetch_gb_text

    with pytest.raises(GbFetchError, match="contact email"):
        fetch_gb_text("XX000001.1", email="", cache_dir=str(tmp_path))
    with pytest.raises(GbFetchError, match="contact email"):
        fetch_gb_text("XX000001.1", email="   ", cache_dir=str(tmp_path))


@pytest.mark.parametrize("accession", ["../evil", "a/b", "a\\b", "", "XX 1", "X;rm"])
def test_malformed_accession_rejected(tmp_path, accession):
    """accession 直接拼进缓存文件名：路径分隔符等非法字符必须在触网/落盘前拒绝。"""
    from fungal_annot.core.gb_fetcher import GbFetchError, fetch_gb_text

    with pytest.raises(GbFetchError, match="accession"):
        fetch_gb_text(accession, email="me@host.org", cache_dir=str(tmp_path))
    assert list(tmp_path.iterdir()) == []


GB_OK = "LOCUS       fake\nORIGIN\n        1 acgt\n//\n"


def test_cached_record_needs_no_email(tmp_path):
    """缓存命中不触网：无需邮箱也返回缓存内容（离线复用不受影响）。"""
    from fungal_annot.core.gb_fetcher import fetch_gb_text

    (tmp_path / "XX000001_1_full.gb").write_text(GB_OK, encoding="utf-8")
    text, region = fetch_gb_text("XX000001.1", email="", cache_dir=str(tmp_path))
    assert text == GB_OK and region == "full"


class _Handle:
    def __init__(self, text):
        self._text = text

    def read(self):
        return self._text

    def close(self):
        pass


def test_user_email_and_key_passed_per_call_not_via_globals(tmp_path, monkeypatch):
    """邮箱/API Key 随每次 efetch 调用传入，不写 Entrez 全局状态——
    多线程下不同设置的任务不会互相覆盖。"""
    from Bio import Entrez

    from fungal_annot.core.gb_fetcher import fetch_gb_text

    captured = {}
    before = (Entrez.email, Entrez.api_key)

    def fake_efetch(**params):
        captured.update(params)
        return _Handle(GB_OK)

    monkeypatch.setattr(Entrez, "efetch", fake_efetch)
    text, _ = fetch_gb_text("XX000001.1", email="  me@host.org  ", api_key="K1",
                            cache_dir=str(tmp_path))
    assert captured["email"] == "me@host.org" and captured["api_key"] == "K1"
    assert (Entrez.email, Entrez.api_key) == before
    assert text == GB_OK


def _patch_efetch(monkeypatch, text):
    from Bio import Entrez
    calls = []
    monkeypatch.setattr(Entrez, "efetch",
                        lambda **params: calls.append(params) or _Handle(text))
    return calls


def test_truncated_cache_is_redownloaded(tmp_path, monkeypatch):
    """缓存文件被中断写坏（缺 '//' 结尾）：忽略并重新下载，而不是一直读到残缺记录。"""
    from fungal_annot.core.gb_fetcher import fetch_gb_text

    cache = tmp_path / "XX000001_1_full.gb"
    cache.write_text("LOCUS       fake\nORIGIN\n        1 ac", encoding="utf-8")
    calls = _patch_efetch(monkeypatch, GB_OK)
    text, _ = fetch_gb_text("XX000001.1", email="me@host.org", cache_dir=str(tmp_path))
    assert len(calls) == 1 and text == GB_OK
    assert cache.read_text(encoding="utf-8") == GB_OK


def test_truncated_download_is_rejected_and_not_cached(tmp_path, monkeypatch):
    """服务器返回被截断的记录：报错且不落盘，避免坏文件污染缓存。"""
    from fungal_annot.core.gb_fetcher import GbFetchError, fetch_gb_text

    _patch_efetch(monkeypatch, "LOCUS       fake\nORIGIN\n        1 ac")
    with pytest.raises(GbFetchError, match="not GenBank text"):
        fetch_gb_text("XX000001.1", email="me@host.org", cache_dir=str(tmp_path))
    assert list(tmp_path.iterdir()) == []


def test_cache_write_is_atomic(tmp_path, monkeypatch):
    """落盘经临时文件 + 原子替换：替换失败时既无缓存文件也无 .tmp 残留。"""
    from fungal_annot.core import gb_fetcher as gf

    _patch_efetch(monkeypatch, GB_OK)

    def boom(src, dst):
        raise OSError("disk error")

    monkeypatch.setattr(gf.os, "replace", boom)
    with pytest.raises(OSError):
        gf.fetch_gb_text("XX000001.1", email="me@host.org", cache_dir=str(tmp_path))
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("accession", [
    "NZ_CP012345.1",
    "NZ_ABCD01000001.1",
    "NZ_JAAABC010000001.1",
])
def test_refseq_letter_prefix_accessions_accepted(tmp_path, accession):
    """RefSeq 基因组/WGS 记录（如 NZ_CP012345.1、NZ_ABCD01000001.1）允许下划线后带字母前缀。"""
    from fungal_annot.core.gb_fetcher import fetch_gb_text

    (tmp_path / f"{accession.replace('.', '_')}_full.gb").write_text(GB_OK, encoding="utf-8")
    text, region = fetch_gb_text(accession, email="", cache_dir=str(tmp_path))
    assert text == GB_OK and region == "full"

