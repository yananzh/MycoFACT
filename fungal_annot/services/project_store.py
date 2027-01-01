"""JSON 项目存取（§7.3）：保存/加载完整中间状态，可随时关闭续作。

v2 格式（多参考对比）：results[seq_id] = {chosen, variants{accession → 结果}}，
selected_refs[seq_id] = [accession, ...]（1-5 个，按排名序）。
v1 格式（单参考）加载时迁移：单结果 → 单 variant（accession 取 provenance.reference），
即为采纳者；selected_ref 单值 → 单元素列表。

v3 保存参考快照与比对区段，支持离线重验。
"""
import json
import os
import time
from dataclasses import dataclass, field

from .. import __version__
from ..core.presets import get as get_preset
from ..core.validator import target_issues, relationship_issues, status_of
from ..core.tbl_writer import diagnostic_fields, tbl_text_from

PROJECT_VERSION = 3
# 项目文件会随导出目录被分享，联系方式与密钥只留在本机 settings.json
_PRIVATE_SETTINGS = ("email", "api_key")


def _shareable(settings) -> dict:
    return {k: v for k, v in (settings or {}).items() if k not in _PRIVATE_SETTINGS}


def _settings_path() -> str:
    return os.path.join(os.path.expanduser("~"), ".fungal_annot", "settings.json")


def load_settings() -> dict:
    try:
        with open(_settings_path(), encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, json.JSONDecodeError):
        return {}


def save_settings(settings: dict) -> None:
    os.makedirs(os.path.dirname(_settings_path()), exist_ok=True)
    # 原子替换（与 save_project 同一标准）：中途崩溃/磁盘满不留半写文件，
    # 否则 load_settings 会把截断的 JSON 静默重置为 {}，丢失全部用户设置
    path = _settings_path()
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(settings, fh, ensure_ascii=False, indent=1)
    os.replace(tmp, path)


def _feature_to_dict(f) -> dict:
    return {
        "ftype": f.ftype, "strand": int(f.strand),
        "parts": [[int(p.start), int(p.end), bool(p.partial_low),
                   bool(p.partial_high), int(p.ref_start), int(p.ref_end)]
                  for p in f.parts],
        "qualifiers": {k: list(v) for k, v in f.qualifiers.items()},
        "ref_key": list(f.ref_key) if f.ref_key else None,
    }


def _feature_from_dict(d):
    from ..core.models import Feature, FeaturePart
    return Feature(
        ftype=d["ftype"], strand=int(d["strand"]),
        parts=[FeaturePart(*p) for p in d["parts"]],
        qualifiers={k: list(v) for k, v in d["qualifiers"].items()},
        ref_key=tuple(d["ref_key"]) if d.get("ref_key") else None)


def _snapshot(detail):
    if not detail or not detail.mapping:
        return None
    from hashlib import sha256
    m = detail.mapping
    return dict(reference=detail.ref_seq, orientation=m.orientation,
                query_digest=sha256(m.query_seq.encode()).hexdigest(),
                reference_digest=sha256(detail.ref_seq.encode()).hexdigest(),
                blocks=[list(map(int, block)) for block in m.blocks],
                features=[_feature_to_dict(f) for f in detail.ref_features],
                source=detail.ref_source_quals, base=[vars(i) for i in detail.base_issues])


def _restore(snapshot, seq, result):
    from hashlib import sha256
    from ..core.align_mapper import revcomp
    from ..core.models import Issue, Mapping
    from .pipeline import AnnotateDetail
    orientation = snapshot["orientation"]
    query = revcomp(seq) if orientation == "reverse" else seq
    ref = snapshot["reference"]
    if (orientation not in ("forward", "reverse") or not isinstance(ref, str) or
            snapshot["reference_digest"] != sha256(ref.encode()).hexdigest() or
            snapshot["query_digest"] != sha256(query.encode()).hexdigest()):
        raise ValueError("Project alignment does not match query or reference")
    mapping = Mapping(orientation=orientation, ref_seq=ref, query_seq=query)
    last_r = last_q = 0
    for a, b, c, d in snapshot["blocks"]:
        if not (last_r < a <= b <= len(ref) and last_q < c <= d <= len(query) and b-a == d-c):
            raise ValueError("Invalid saved alignment block")
        mapping.blocks.append((a, b, c, d))
        mapping.ref_to_query.update((r, c+r-a) for r in range(a, b+1))
        last_r, last_q = b, d
    if not mapping.blocks or mapping.blocks[0][2] != 1 or last_q != len(query):
        raise ValueError("Incomplete saved alignment")
    mapping._sorted_refs = sorted(mapping.ref_to_query)
    result.detail = AnnotateDetail(mapping, [_feature_from_dict(f) for f in snapshot["features"]],
                                   ref, get_preset(result.gene_type), len(ref), snapshot["source"],
                                   [Issue(**i) for i in snapshot["base"]])
    result.provenance.nt_identity = mapping.identity()
    result.provenance.alignment_coverage = 1.0


def _result_to_dict(r) -> dict:
    if getattr(r, "validation_pending", False) or getattr(r, "edit_error", ""):
        raise ValueError(f"{r.seq_id}: finish validating annotation edits before saving")
    return {
        "seq_id": r.seq_id,
        "status": r.status,
        "gene_type": getattr(r, "gene_type", ""),
        "issues": [{"level": i.level, "code": i.code, "message": i.message}
                   for i in r.issues],
        "provenance": vars(r.provenance),
        "review_history": getattr(r, "review_history", []),
        "alignment": _snapshot(getattr(r, "detail", None)),
        # 与 features 现算保持一致：结果对象上缓存的文本可能落后于表格编辑，
        # 直接存会把"表与文本不符"冻结进项目文件
        "tbl_text": tbl_text_from(r.features, r.seq_id, r.tbl_text),
        "fsa_text": r.fsa_text,
        "features": [_feature_to_dict(f) for f in (r.features or [])],
    }


def _result_from_dict(r, marker=""):
    from ..core.models import Issue, Provenance
    res = SeqResultLite(seq_id=r["seq_id"], status=r["status"],
                        tbl_text=r["tbl_text"], fsa_text=r["fsa_text"])
    res.review_history = r.get("review_history", [])
    if not isinstance(res.review_history, list) or any(
        not isinstance(entry, dict) or not all(isinstance(entry.get(k), str) for k in ("token", "date", "reason"))
        for entry in res.review_history
    ):
        raise ValueError("Invalid review history")
    res.gene_type = r.get("gene_type") or marker
    res.features = [_feature_from_dict(d) for d in r.get("features", [])]
    # 旧项目文件里可能存着与 features 不符的文本：加载时按 features 校正
    res.tbl_text = tbl_text_from(res.features, res.seq_id, res.tbl_text)
    res.issues = [Issue(i["level"], i["code"], i["message"]) for i in r["issues"]]
    prov = Provenance()
    for f, v in r["provenance"].items():
        setattr(prov, f, v)
    res.provenance = prov
    for issue in [*target_issues(res.features, get_preset(res.gene_type)), *relationship_issues(res.features)]:
        if not any(i.code == issue.code for i in res.issues):
            res.issues.append(issue)
            if res.status != "red":
                res.status = status_of(res.issues)
    return res


def save_project(path: str, sequences, hits: dict, selected_refs: dict,
                 results: dict, settings: dict | None = None,
                 confirmed: dict | None = None, exported: bool = False,
                 chosen_ref: dict | None = None, workspace: dict | None = None) -> None:
    """results 形如 {seq_id: {accession: SeqResult}}；chosen_ref[seq_id] 为采纳导出的
    variant（缺省时取该序列的第一个 variant）。"""
    data = {
        "version": PROJECT_VERSION,
        "software_version": __version__,
        "saved_at": time.strftime("%Y-%m-%d %H:%M:%S"),
        "sequences": [
            {"seq_id": s.seq_id, "seq": s.seq, "gene_type": s.gene_type,
             "source_qualifiers": s.source_qualifiers}
            for s in sequences
        ],
        "hits": {k: [vars(h) | {"flags": dict(h.flags)} for h in v]
                 for k, v in hits.items()},
        "selected_refs": {k: list(v) for k, v in (selected_refs or {}).items()},
        "results": {k: {
            "chosen": (chosen_ref or {}).get(k, ""),
            "variants": {acc: _result_to_dict(r) for acc, r in v.items()},
        } for k, v in results.items()},
        # 审核状态一并持久化：红灯手动确认与已导出标记必须跨会话保留，
        # 否则重新打开项目后导出被再次拦截（确认作废）
        "confirmed": dict(confirmed or {}),
        "exported": bool(exported),
        "settings": _shareable(settings),
        "workspace": workspace or {},
    }
    tmp = path + ".tmp"
    try:
        with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
            json.dump(data, fh, ensure_ascii=False, indent=1)
        os.replace(tmp, path)   # 原子替换，避免半写文件
    except BaseException:
        try:
            os.remove(tmp)      # 中途失败不留 .tmp 垃圾文件
        except OSError:
            pass
        raise


def _load_v1_results(data: dict):
    """v1（单参考）→ v2 结构：单结果成为唯一 variant，accession 取 provenance.reference。"""
    variants_by_sid = {}
    for sid, r in data.get("results", {}).items():
        acc = ((r.get("provenance") or {}).get("reference")
               or (data.get("selected_ref", {}) or {}).get(sid) or "reference")
        variants_by_sid[sid] = {acc: r}
    selected_refs = {k: ([v] if v else [])
                     for k, v in (data.get("selected_ref", {}) or {}).items()}
    return variants_by_sid, selected_refs


def load_project(path: str, with_workspace: bool = False):
    """返回 (sequences, hits, selected_refs, results, settings, confirmed,
    exported, chosen_ref)。

    results 形如 {seq_id: {accession: SeqResultLite}}；
    chosen_ref[seq_id] 为采纳导出的 variant accession。"""
    from ..core.blast_runner import BlastHit
    from ..core.models import SeqInput

    with open(path, encoding="utf-8") as fh:
        data = json.load(fh)
    version = data.get("version", 0)
    if version > PROJECT_VERSION:
        raise ValueError(f"Project file version {version} is newer than the supported version {PROJECT_VERSION}")

    sequences = [SeqInput(seq_id=d["seq_id"], seq=d["seq"],
                          gene_type=d.get("gene_type", ""),
                          source_qualifiers=d.get("source_qualifiers", {}))
                 for d in data.get("sequences", [])]
    hits = {k: [BlastHit(accession=h["accession"], title=h["title"],
                         pident=h["pident"], qcovs=h["qcovs"], evalue=h["evalue"],
                         subject_len=h["subject_len"], subject_start=h["subject_start"],
                         subject_end=h["subject_end"], flags=h["flags"])
                for h in v]
            for k, v in data.get("hits", {}).items()}
    if version >= 2:
        selected_refs = {k: list(v) for k, v in data.get("selected_refs", {}).items()}
        raw = {sid: (v.get("variants", {}), v.get("chosen", ""))
               for sid, v in data.get("results", {}).items()}
    else:
        raw_variants, selected_refs = _load_v1_results(data)
        raw = {sid: (variants, "") for sid, variants in raw_variants.items()}

    results: dict[str, dict] = {}
    chosen_ref: dict[str, str] = {}
    markers = {s.seq_id: s.gene_type for s in sequences}
    queries = {s.seq_id: s.seq for s in sequences}
    for sid, (variants_raw, chosen) in raw.items():
        variants = {acc: _result_from_dict(r, markers.get(sid, "")) for acc, r in variants_raw.items()}
        for acc, raw_result in variants_raw.items():
            if raw_result.get("alignment"):
                _restore(raw_result["alignment"], queries[sid], variants[acc])
        results[sid] = variants
        chosen_ref[sid] = chosen if chosen in variants else (
            next(iter(variants)) if variants else "")

    raw_settings = data.get("settings", {})
    settings = _shareable(raw_settings) if isinstance(raw_settings, dict) else raw_settings
    state = (sequences, hits, selected_refs, results, settings,
             data.get("confirmed", {}), bool(data.get("exported", False)), chosen_ref)
    return (*state, data.get("workspace", {})) if with_workspace else state


@dataclass
class SeqResultLite:
    """加载项目时的轻量结果。

    features 从项目文件恢复，因此审核表格与导出汇总对已加载项目同样正确；
    旧项目没有映射上下文时保持只读。
    """
    seq_id: str
    status: str = "red"
    tbl_text: str = ""
    fsa_text: str = ""
    gene_type: str = ""
    issues: list = field(default_factory=list)
    provenance: object = None
    features: list = field(default_factory=list)
    detail: object = None

    def report_row(self) -> dict:
        """与 pipeline.SeqResult.report_row 同构（键与取值语义完全一致）。"""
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
            "nt_identity": (f"{p.nt_identity:.4f}"
                            if p.nt_identity is not None else ""),
            "issues": "; ".join(f"[{i.level}] {i.code}: {i.message}"
                                for i in self.issues),
        }
