<div align="right">

[English](./README.md) | 简体中文

</div>

<div align="center">

<img src="assets/logos/logo_a_helix_mushroom_preview.png" alt="MycoFACT logo" width="128"/>

# MycoFACT

[![CI](https://github.com/yananzh/MycoFACT/actions/workflows/ci.yml/badge.svg)](https://github.com/yananzh/MycoFACT/actions/workflows/ci.yml)
[![Build](https://github.com/yananzh/MycoFACT/actions/workflows/build.yml/badge.svg)](https://github.com/yananzh/MycoFACT/actions/workflows/build.yml)

**真菌多基因鉴定序列 Feature Table 自动生成工具**

</div>

**MycoFACT**（**F**ungal **F**eature **A**nnotation & **C**omparison **T**ool，包名
`fungal_annot`）为真菌 marker 基因序列准备 NCBI BankIt 提交材料。选定参考序列后，
参考 GenBank 记录的注释会按比对坐标迁移到查询序列上——自动产出可直接提交的五列
feature table（.tbl）。界面同时导出一份离线 HTML 报告并保存项目。命令行另有配套 .fsa 文件和验证报告。

内置常见 marker 的专属预设：5.8S、LSU、SSU、tef1、rpb1、rpb2、tub2、tub1、act、cal、
chs、gapdh、his3、tsr1、mcm7，以及线粒体 marker（mtLSU、mtSSU、cox1、cob、
nad1/nad2/nad4/nad5、atp6、rps3——均需人工确认）。不在列表中的基因同样支持：自动落入
Generic 兜底预设（宽松的 feature 白名单，密码表取自参考记录）。

## 工作流程

> [!IMPORTANT]
> **注释之前，先核查桑格测序的峰图质量。** 用 SnapGene 等峰图查看软件（如 Chromas、
> 4Peaks）打开每条测序的原始 .ab1 文件，检查峰形质量，切除前、后端的低质量序列
> （引物之后的杂峰起始段与测序末端的衰减段），只把干净、高置信度的区域导出为 FASTA
> 再导入本工具。注释是按你提供的碱基逐一迁移的——输入序列不准确，产出的
> feature table 同样不准确。

1. **导入 & BLAST** — 拖入 / 浏览 / 粘贴 FASTA，命中结果按排名返回。
2. **参考选择** — 在命中表中选定参考记录（默认预选推荐行）。
3. **注释审核** — 迁移得到的 feature 表格可编辑，修改后即时重验；比对视图辅助
   人工核查，红灯项需人工确认。
4. **验证导出** — 点击 **Export Results** 保存下方列出的三个文件。

窗口顶部的水平步骤条可点击跳转到任意已解锁步骤；项目可保存（JSON）并随时续作。
BLAST 与解析在后台线程执行，界面保持响应。

## 功能特性

- **参考注释迁移** — 参考 GenBank 的注释按比对坐标迁移到查询序列，自动生成
  BankIt 门户格式的五列 feature table（只含 gene/CDS 等 feature，organism 在
  BankIt 门户表单录入）。
- **多基因预设** — 基因类型自动从 BLAST 命中标题 / 参考注释识别，无法识别时
  回退通用 Generic 预设。
- **参考选择** — 在线 BLAST 查找参考，勾选命中记录参与对比。
  命令行还支持指定 accession 或本地 GenBank 参考。
- **审核编辑即时重验** — 红灯项需人工确认方可导出。

### 常规参考不能覆盖查询序列时

在线注释需要设置 NCBI 联系邮箱。如果常规参考太短，或重新比对后查询序列的末端仍未覆盖，
界面和命令行都会按物种与基因预设依次检索 NCBI Gene、Protein（仅 CDS）和 Assembly。
程序通过 Gene 坐标、Protein 的 `coded_by` 或组装的 GFF3 定位目标并获取对应的 GenBank 区段。
`histone 3` 和 `histone H3` 均识别为 `his3`。
建议在 FASTA 标题中写明样本物种，例如 `>sample1 [organism=Saccharomyces cerevisiae]`。
命令行也可用 `--organism "Saccharomyces cerevisiae"` 指定种名。两者冲突时停止回退。
如果只能从常规参考推断物种，结果标红，需要人工核实。

每个来源最多检查 6 个候选区段，检索范围为前 30 条 Gene、20 条 Protein、5 个已注释组装。
同批样本共用检索结果，各自独立比对。通过 GeneID、protein_id 或 locus_tag 筛选目标注释。
多转录本无法唯一确定、多个最佳位点同分或仍不能覆盖查询时，不自动选用不明确的注释。
成功时至少显示黄色提示，审核页和验证报告可查到实际使用的参考及坐标。
原有比对、partial 标记、翻译、剪接和一致性检查保持不变，不补写查询碱基。
无法识别的基因和离线 `--ref-gb` 不启用联网回退。缺少可核验注释的组装不能自动迁移。

### 结构审核与任务恢复（v0.5.2）

**Compare structures** 按输入序列坐标绘图，橙色标出差异边界。悬停 Identity 可查看 BLAST、比对、CDS 与蛋白一致性。
Grade A 代表独立来源支持，B 代表证据有限，C 提示复核，D 存在错误。等级不改变质控标准。
CDS 缺少关联 gene 时提示警告。允许较长的 gene。关联 gene 与 CDS 反链、CDS 越出 gene、外显子重叠均报错。

批次中断后使用 **File → Recover batch** 打开快照，再选择 **Retry failed or unfinished tasks**。
缺失的 BLAST 会优先补跑，随后请核对第二步选择。快照包含序列数据，保存在本机 `~/.fungal_annot/recovery`，
不进入结果目录，可自行清理不再需要的旧快照。物种、标记和联系邮箱明确时，无合格命中或常规候选均未通过质控，
每条查询执行一次基因组补救。逐一验证候选，完全并列时报告歧义，分差在 0.5 个百分点以内时提示复核。

### 多参考审核（v0.5.2）

在 Support 上悬停查看目标、已有 gene、gene 可用率、阅读框、边界及独立来源支持。部分参考缺 gene 时，只有其余结构一致且至少两个独立来源直接支持 CDS 两端及 gene，才将该项记为信息。Batch review 可按标记、原因和优先级筛选，双击定位序列。勾选多行并记录审核理由，项目及 HTML 报告保存记录，原始质控仍然有效。

第二步默认选取最多 5 条符合筛选标准且查询覆盖率为 100% 的参考，可调整为 1–5 条。没有合格命中时，提供物种和邮箱可直接检索同物种基因组。所有任务完成后，审核页按可靠性排序。命令行自动检索时同样只选择最多 5 个合格的满覆盖候选。
**Recommended** 是建议，**Use** 决定实际导出。手动更改选择或重新验证时，软件不会用推荐结果覆盖你的选择。

- **Support** 显示 gene 边界和目标结构均相同的参考条数 / 符合条件的参考条数。结构比较包括链方向、区段坐标、partial 标记及 CDS 阅读框。
  悬停可查看剪接边界、codon_start、警告和一致性。只比较同一标记，不拼接多条参考。
- 可靠性排序时，同一 accession、BioSample、组装、已知同种同菌株或相同参考序列（含反向互补）保守地合并为一票。
  同组注释冲突时该组弃票。来源信息不完整时仍可能存在相关记录。支持度不是正确概率。
- 红灯、验证中、缺少目标特征和 Generic 不投票。结构支持数优先，其次比较质控状态、警告数、
  标记证据、物种匹配、核苷酸与蛋白质一致性。同分按参考选择顺序和 accession 稳定排序。
  结构无多数时请核对差异。不同标记或全部来源冲突时不推荐。
- 蛋白编码标记缺少 CDS、核糖体标记缺少 rRNA 会标红。无法覆盖时，第三步的 **View alignment**
  可查看原始方向的未比对末端。报告区分实际比对覆盖率和 BLAST qcovs。

## 安装

需要 Python ≥ 3.10（CI 在 3.12 上测试，覆盖 Windows / macOS / Linux）。

```bash
git clone https://github.com/yananzh/MycoFACT.git
cd MycoFACT
pip install -r requirements.txt
```

免安装的打包版：`Build` workflow 用 PyInstaller（--onedir）在每次 push 到 `main`
与 `v*` tag 时产出三平台包（Windows zip / macOS .app zip / Linux tar.gz），打 tag
（如 `v0.1.0`）会自动附到 GitHub Releases。

> [!WARNING]
> 当前二进制未签名。Windows 首次运行 SmartScreen 会告警（点"仍要运行"），
> macOS 首启需右键 → 打开。

应用图标（蘑菇 + DNA 螺旋，见 [assets/logos](assets/logos)）三平台统一：Windows
EXE 内嵌多尺寸 `.ico`，macOS .app 使用 `.icns`，各平台窗口/任务栏图标用多尺寸
PNG。修改 logo 后用 `python scripts/build_icons.py` 重新生成（依赖 PyQt6 +
Pillow）。

## 使用

### 图形界面

```bash
python main.py
```

在 **Settings** 填写自己的 NCBI 邮箱，载入 FASTA（或点 **Example**），再点
**BLAST**。依次选择参考、审核注释并导出 `.tbl` 文件。
第 2 步可勾选参与比较的参考记录，第 4 步点击 **Export Results** 保存结果。

通过 **Save / Save As** 保存 JSON 项目，通过 **Open** 恢复。项目包含已导入序列、
尚未导入的文本、参考、结果、确认状态、设置和任务日志。
新版项目保存参考及比对快照，重新打开可离线编辑并复核。旧项目缺少快照时保持只读。**Log** 保留任务消息与失败详情；
导出时项目文件会自动随 feature table 写入输出目录，因此以导出收尾的会话关闭时
不再弹保存提示；仅当存在未随导出保存的改动时，关闭或替换项目才会让用户选择
保存、丢弃或取消。

编辑后显示 **Awaiting validation**，导出前会完成验证；无法解析的单元格必须先修正。
人工确认绑定采纳结果，编辑、切换参考、重新注释或验证变化后会失效。

### 命令行

```bash
# 一键演示：生成参考 GB + 两条查询（正链带插入 / 反向互补），离线跑通端到端
python scripts/make_demo.py
python main.py run --input demo/tef1_queries.fasta --out demo_out --gene-type tef1 \
    --ref-gb demo/reference.gb

# 离线模式：用本地参考 GenBank 文件（测试 / 无网络环境）
python main.py run --input seqs.fasta --out outdir --gene-type tef1 --ref-gb reference.gb
# 省略 --gene-type 时自动从命中标题 / 参考注释判定；无法识别则用 Generic 通用预设

# 在线模式：BLAST 选参考
python main.py run --input seqs.fasta --out outdir --gene-type tef1 --email you@example.org

# 直接指定参考 accession（跳过 BLAST）
python main.py run --input seqs.fasta --out outdir --gene-type tef1 --accession LCxxxxxx.1

# 查看全部基因预设
python main.py presets
```

> [!NOTE]
> 在线 BLAST 需要联网，NCBI 要求提供联系邮箱（`--email`）。可选参数：
> `--api-key`（更高的 Entrez 限速；也可设置环境变量 `NCBI_API_KEY`，避免密钥进入 shell 历史）、
> `--organism`（Entrez 过滤，如 `Fusarium`）、
> `--db`（BLAST 数据库，默认 `core_nt`）、`--identity`（命中一致性阈值，默认 97）、
> `--no-auto-partial`（关闭对触及序列末端的 feature 自动 partial）。

### 输出文件

| 文件 | 说明 |
| ---- | ---- |
| `all_features.tbl` | 汇总所有采纳结果。没有可导出特征时不生成空表。 |
| `MycoFACT_project.json` | 用 **Open** 重新打开项目。 |
| `annotation_report.html` | 可离线搜索和展开查看特征坐标、参考比较与审核信息。 |

请保留 HTML 报告，重复导出时通过其中的校验信息保护手工修改过的文件。
命令行仍保留单序列 .tbl 和 .fsa、原有验证汇总 CSV 和独立的输出清单。

导出会先整批暂存，再替换上一批产物。重复导出到同一目录时，只更新清单内未被手工
修改的文件，并清理过时产物，包括本次失败序列的旧表。手工修改的文件和无清单的
同名文件会被保留，此时请选择新目录。旧版本生成的输出目录也请改用新的空目录。

没有任何 feature 可迁移的序列（参考记录无匹配白名单的 feature，或全部区段被丢弃）
会报 error，且**不产出 `.tbl`/`.fsa`**：只有 `>Feature` 记录头的空表会被 BankIt 拒收，
因此"没有文件"意味着该序列需要人工处理，而不是"没问题"。

## 项目结构

```text
MycoFACT/
├── main.py                # 入口：python main.py → GUI；run / presets → CLI
├── fungal_annot/
│   ├── core/              # 核心层：BLAST、参考获取、注释迁移、验证、.tbl 写出
│   ├── services/          # 流水线、后台线程、项目 JSON 存取
│   ├── ui/                # PyQt6 四页向导界面
│   ├── resources/         # 样式表、图标、基因预设
│   └── tests/             # pytest 测试
├── scripts/
│   ├── make_demo.py       # 一键生成演示数据
│   └── build_icons.py     # 从 SVG logo 重新生成图标
└── demo/                  # 内置示例（查询 FASTA / 参考 GenBank）
```

## Benchmark

MycoFACT v0.5.2 在由 160 条公共 GenBank 记录组成的留出集上进行评价，覆盖 154 个物种、117 个属。ACT、CAL、GAPDH、HIS3、RPB2、TEF1、TUB2 和 LSU 各 20 条。

| 分析场景 | 单参考 | 最多五条参考 |
| --- | ---: | ---: |
| 常规参考选择（主要分析） | 79/160（49.4%） | 94/160（58.8%） |
| 排除同物种参考（次要分析） | 49/160（30.6%） | 58/160（36.3%） |

常规组增加参考后，新增 16 条可用且匹配的注释，失去 1 条，净增 9.38 个百分点（95% CI 4.49–14.38）。Warnings 从 25 条增至 40 条。Ready 结果中与 GenBank 记录存在偏差的比例从 8/77 降至 3/66。次要分析新增 9 条匹配，无匹配损失。

同物种基因组补注单独评价。常规五参考下未得到可用结果的 54 条查询中，2 条 HIS3 经补注后匹配，两条均保留警告。合并补注后，常规流程获得 96/160 条可用且匹配的注释（60.0%）。

可用且匹配指状态为 Ready 或 Warnings，且目标结构与原始 GenBank 注释一致。如果原记录提供 gene 注释，还要求 gene 结构一致。上述比例以全部 160 条查询为分母。原始注释未经独立专家裁定。

论文的 Benchmark 补充材料包含 accession 清单、冻结的查询和参考记录、逐条结果、SHA-256 校验清单及离线复现说明。早期的 80 条序列用于回归测试。

## 当前状态

- **核心层 + CLI + 测试**（M0–M2）与 **PyQt6 向导界面**（M3–M5：后台线程队列、
  项目 JSON 存取、审核编辑即时重验）均已完成。（此前提到的 table2asn 应用内预检
  入口已移除：organism 等来源信息改在 BankIt 门户表单录入，预检不适用。）
- **待办**：独立专家审核注释边界、
  table2asn CI 门禁（需 BankIt 模板 .sbt）、Windows 代码签名与 macOS 公证。

运行测试：

```bash
pytest
```

## 许可证

[MIT](LICENSE) © 2026 yanan zhang
