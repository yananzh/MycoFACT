"""BlastWorker 与取消：STOP / 项目作废后，进行中的 BLAST 立即响应并走 skipped 路径。"""
from fungal_annot.core.blast_runner import BlastCancelled
from fungal_annot.core.models import SeqInput
from fungal_annot.services import worker
from fungal_annot.services.pipeline import PipelineConfig


def _run_blast_worker(qtbot, monkeypatch, fake_run_blast):
    monkeypatch.setattr(worker, "run_blast", fake_run_blast)
    queue = worker.TaskQueue(1)
    events = []
    sig = queue.signals
    sig.finished.connect(lambda *a: events.append(("finished", a[1])))
    sig.failed.connect(lambda *a: events.append(("failed", a[1])))
    sig.skipped.connect(lambda *a: events.append(("skipped", a[1])))
    w = worker.BlastWorker(SeqInput("s1", "ACGT"), PipelineConfig(email="me@host.org"),
                           queue, queue.gen)
    queue.submit(w)
    qtbot.waitUntil(lambda: bool(events), timeout=5000)   # 信号跨线程排队，需要事件循环
    assert queue.wait(5000)
    return queue, events


def test_blast_worker_passes_email_and_cancel_hook(qtbot, monkeypatch):
    """worker 把联系邮箱和取消回调传给 run_blast；取消状态随队列变化。"""
    seen = {}

    def fake(seq, **kw):
        seen.update(kw)
        seen["cancelled_at_start"] = kw["should_cancel"]()
        return []

    queue, events = _run_blast_worker(qtbot, monkeypatch, fake)
    assert events == [("finished", "s1")]
    assert seen["email"] == "me@host.org" and seen["cancelled_at_start"] is False
    queue.cancel()
    assert seen["should_cancel"]() is True


def test_blast_worker_reports_cancelled_as_skipped_not_failed(qtbot, monkeypatch):
    """进行中被取消：走 skipped（与排队中被跳过同一路径），不当作失败弹堆栈。"""
    def fake(seq, **kw):
        raise BlastCancelled("cancelled")

    _, events = _run_blast_worker(qtbot, monkeypatch, fake)
    assert events == [("skipped", "s1")]
