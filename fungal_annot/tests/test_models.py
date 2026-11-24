"""SeqInput 输入规范化：RNA 的 U 与 DNA 流水线的一致性。"""
from fungal_annot.core.models import SeqInput


def test_rna_u_is_converted_to_t():
    """U 在字符集内但后续比对/翻译只认 DNA：必须在入口转成 T。"""
    assert SeqInput("s", "acguNacgu").seq == "ACGTNACGT"
