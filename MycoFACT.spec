# -*- mode: python ; coding: utf-8 -*-
"""MycoFACT PyInstaller 打包配置（开发计划 §10 / M6）：--onedir 三平台分发。

数据文件按源码树布局落进解包目录，运行时由 fungal_annot.paths.resource_path
解析。macOS 额外产出 MycoFACT.app（未签名，首启需右键 → 打开绕过 Gatekeeper）。
"""
import re
import sys
from datetime import datetime
from pathlib import Path

from PyInstaller.utils.hooks import collect_submodules


def _win_version_info_path() -> str:
    """生成 Windows 版本资源文件（EXE 的 version= 参数）并返回其路径。

    CompanyName / ProductName / FileVersion 全空的 exe 是 Defender/SmartScreen
    机器学习误报（如 Trojan:Win32/Bearfoos.A!ml）的主要诱因。版本号以包内
    __version__ 为单一事实源；产物写进 workpath 根（build/），不入库。
    """
    src = Path("fungal_annot/__init__.py").read_text(encoding="utf-8")
    m = re.search(r'^__version__\s*=\s*"([^"]+)"', src, re.MULTILINE)
    ver = m.group(1) if m else "0.0.0"
    quad = ([int(p) for p in ver.split(".")] + [0, 0, 0, 0])[:4]
    dotted = ".".join(str(x) for x in quad)
    # 0409/04B0 = 美国英语 + Unicode 代码页，对应 Translation(1033, 1200)
    body = f"""\
VSVersionInfo(
    ffi=FixedFileInfo(
        filevers={tuple(quad)},
        prodvers={tuple(quad)},
        mask=0x3F,
        flags=0x0,
        OS=0x40004,
        fileType=0x1,
        subtype=0x0,
        date=(0, 0),
    ),
    kids=[
        StringFileInfo([
            StringTable("040904B0", [
                StringStruct("CompanyName", "MycoFACT Project"),
                StringStruct("FileDescription",
                             "MycoFACT - Fungal Feature Annotation & Comparison Tool"),
                StringStruct("FileVersion", "{dotted}"),
                StringStruct("InternalName", "MycoFACT"),
                StringStruct("LegalCopyright",
                             "Copyright (C) {datetime.now().year} MycoFACT Project"),
                StringStruct("OriginalFilename", "MycoFACT.exe"),
                StringStruct("ProductName", "MycoFACT"),
                StringStruct("ProductVersion", "{dotted}"),
            ])
        ]),
        VarFileInfo([VarStruct("Translation", [1033, 1200])]),
    ],
)
"""
    Path("build").mkdir(exist_ok=True)
    path = Path("build") / "version_info.txt"
    path.write_text(body, encoding="utf-8")
    return str(path)


a = Analysis(
    ["main.py"],
    datas=[
        ("fungal_annot/resources/presets.json", "fungal_annot/resources"),
        ("fungal_annot/resources/style.qss", "fungal_annot/resources"),
        # 运行时窗口图标（main._set_app_icon / About 弹窗按 resource_path 取用）
        ("fungal_annot/resources/icons", "fungal_annot/resources/icons"),
        ("demo/example.fasta", "demo"),
    ],
    hiddenimports=[
        m for m in collect_submodules("fungal_annot")
        if not m.startswith("fungal_annot.tests")
    ],
    noarchive=False,
)
pyz = PYZ(a.pure)

exe_kwargs = {}
if sys.platform == "win32":
    # Explorer/任务栏显示的 EXE 图标（多尺寸 .ico，scripts/build_icons.py 生成）
    exe_kwargs["icon"] = "fungal_annot/resources/icons/mycofact.ico"
    # 版本资源见 _win_version_info_path：空字段会显著提高 Defender 误报率
    exe_kwargs["version"] = _win_version_info_path()

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="MycoFACT",
    debug=False,
    strip=False,
    upx=False,
    console=False,
    **exe_kwargs,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    name="MycoFACT",
)

if sys.platform == "darwin":
    app = BUNDLE(
        coll,
        name="MycoFACT.app",
        icon="fungal_annot/resources/icons/mycofact.icns",
    )
