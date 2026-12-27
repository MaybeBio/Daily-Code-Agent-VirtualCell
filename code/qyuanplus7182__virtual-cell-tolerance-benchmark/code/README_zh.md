# 虚拟细胞评测与移植耐受干预筛选

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25472512.svg)](https://doi.org/10.5281/zenodo.25472512)

**为期两天的虚拟细胞 AI 模型系统压力测试——带真值答案库、盲测检验，与一份完整的自我修正史。**

[English](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/README.md) · [Full research report (EN PDF)](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/reports/Virtual_Cell_Tolerance_Benchmark_Research_Report_v2_EN.pdf) · [研究报告·中文 (PDF)](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/reports/%E8%99%9A%E6%8B%9F%E7%BB%86%E8%83%9E%E8%80%90%E5%8F%97%E7%AD%9B%E9%80%89%E7%A0%94%E7%A9%B6%E6%8A%A5%E5%91%8A_v2.pdf) · [科普解释版 (中文 PDF)](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/reports/%E8%99%9A%E6%8B%9F%E7%BB%86%E8%83%9E%E7%A0%94%E7%A9%B6%E7%A7%91%E6%99%AE%E7%89%88_%E4%B8%AD%E6%96%87.pdf) · [Plain-language explainer (EN)](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/reports/Virtual_Cell_Project_Explained_EN.pdf)

---

## 这是什么

我们让两个"虚拟细胞"AI 模型（OrbitCell 云端 API 与本地 CellGemma）预测免疫细胞
对细胞因子与药物的响应，然后逐条对照真实单细胞真值（约 970 万 PBMC、90 种细胞
因子扰动）。本项目不寻常之处在于：我们把**模型评测本身**当作实验来做——

- **真值对账（答案库）**：预测与 Parse HumanCytokineDict 真值（24 细胞类型）
  的 Spearman 秩相关。
- **盲测检验**：美国队列构建的耐受方向签名，拿到模型管线从未见过的韩国队列
  上检验。
- **完整修正史**：我们自己的六个结论被更严格的检验证伪或修正——每次修正都在
  下面如实记录。

> **前置保留意见（未决——供应方未回应）**：主力预测模型（OrbitCell）为闭源
> 云端模型；其训练数据是否包含本研究所对打的真值数据集（如 Parse
> HumanCytokineDict）无法确认——2026-12-12 已询问，截至 2026-12-16 无回应，
> 按<b>未决</b>处理。在证伪之前，基于真值的打分（如 T1 计分卡）应视为可能
> 是<b>样本内记忆检验</b>而非独立泛化检验——对齐上界，而非验证。本项目自带
> 缓解：跨队列盲测（核心发现 #2）用的是模型管线从未见过的韩国队列。

## 核心发现

| # | 发现 | 关键数字 |
|---|------|----------|
| 1 | **一个模型没通过基本体检** | CellGemma 对 IL-10 的预测与真值<b>反相关</b>（−0.21）；OrbitCell 通过（+0.49）。CellGemma 退役。 |
| 2 | **耐受有明确的细胞配方** | 耐受血 = B/浆细胞更多 + 毒性 NK/T 更多 + 拉警报的单核细胞更少；"髓系清扫程序"（F13A1/CD163/MERTK/MARCO/EDNRB）获真值、临床文献、模型三方收敛。 |
| 3 | **排斥一半是"比例问题"** | 88,940 细胞带标签队列：排斥差异的 49% 来自细胞<b>组成</b>位移而非细胞内表达（此前 96% 表达的先导数字是单核染色失败的伪影）。 |
| 4 | **senolytic 预测失败——且原因查清后又被修正** | 预测与 navitoclax 真值弱反相关（三对 −0.066/−0.112/−0.087，n≈2,500）；组成感知复测（同型内 delta + veh 比例重加权）后 rho 纹丝不动（Δ≈−0.004）：组成<b>不是</b>充分解释——模型没学到这类药物的<b>细胞内</b>转录响应本身；BCL2L1 药理锚反转依旧成立。 |
| 5 | **闭源云后端会静默漂移** | 同刻请求逐位一致（max_diff=0.0），但一次未公告的后端更新让主效基因幅度跨天变化约 50%（IFIT3 0.588→0.315）。强信号稳健（IL-10 +0.494→+0.502），弱信号翻号。版本纪律与先跑正对照是必须项。（下一版后端 12-11→12-16 连续六天逐位零漂移。） |
| 6 | **组合空间是非线性的** | 沉默单体在组合里可以很响：TGFB1 单独≈0 却把 IFNG 攻击放大 2.4×；IL10 单独压制干扰素轴并在 IL10+IFNG 共处理中胜出；IL37 在 24h 与 72h 都是盲区；未见组合 NMN+雷帕霉素（SMILES 通道）涌现任何单药都没有的强 anti-interferonomic 表型（72h max&#124;Δ&#124;=1.16）。三联超出 API（供应方：每次查询 1–2 个扰动）。见 [docs/COMBINATION_EXPERIMENTS.md](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/docs/COMBINATION_EXPERIMENTS.md)。 |

## 六次自我修正（全部由更严格的检验触发）

| 原结论 | 修正后 | 触发 |
|--------|--------|------|
| "IL-10 点亮 B 细胞耐受程序" | 髓系清扫程序 | 24 细胞类型真值核查 |
| 跨队列复现 +0.733（n=27） | +0.307（n=332） | 全基因诚实复算 |
| "对比类型异质性，两轴反相关 −0.421" | 各耐受轴同向（+0.421）——方向标签缺陷 | 平台映射验收复算 |
| "IL-27 有 ≥120h 耐受窗" | 端点吸引子伪影，撤回 | IFNγ 正对照 |
| "表达项占 96%" | 组成 49% / 表达 51% | 干净带标签队列复验 |
| "senolytic 真值由清除后组成位移主导" | 组成位移温和且去除后不救预测——胞内药物响应本身未被捕获 | 组成感知复测（同型内 delta + veh 重加权） |

## 仓库结构

```
├── README.md / README_zh.md      # 本文件 / English
├── requirements.txt              # 依赖声明（pip install -r requirements.txt）
├── docs/
│   ├── METHODS.md                # 完整管线与口径定义+对拍清单
│   ├── results_master.csv        # 唯一真源：每个数字→产物文件
│   ├── SENOLYTIC_LESSONS.md      # senolytic 负结果的可迁移评估设计教训
│   ├── PLATFORM_LIMITS.md       # 平台硬边界（扰动数上限/响应板范围/自定义基线路线）
│   ├── DATA_AVAILABILITY.md      # 全部原始数据直链+MD5
│   ├── COMPLIANCE.md             # 使用声明+逐数据集许可
│   ├── 数据许可合规调研.md        # 数据许可调研全文
│   ├── W5_reannotation_brief.md  # 8轴×88因子重注简报
│   └── W5_SELFTEST_BLOCK.md      # 后端漂移诊断报告
├── scripts/                      # 主管线（分类归档）
│   ├── 01_真值与打分/            # 真值构建与计分
│   ├── 02_盲测管线/              # 87+1 细胞因子盲筛
│   ├── 03_逆推与靶态/            # 反推引擎/靶态构建
│   ├── 04_模型接口/              # OrbitCell API：接口封装、轨迹
│   └── 05_验收与杂项/            # 质检+报告/PDF 生成器
├── deputy_pipeline/              # 批量执行脚本（采集/计分/分解）
├── results/                      # 策展产物 JSON/CSV（含 91 个因子向量 + 组合实验轮 A1/A2/B1/B2/D72/E1/E2）
└── reports/                      # 正式研究报告+双语科普版
```

## 快速上手

```bash
# 需要 Python 3.14（标准库 compression.zstd）
pip install -r requirements.txt   # numpy / scipy / pandas / anndata / h5py / reportlab / pypdf
set ORBITCELL_KEYS=your-key      # 永不提交真实 key
python deputy_pipeline/download_data.py  # 拉取全部公开原始数据（见 docs/DATA_AVAILABILITY.md）
```

建议从这些文件开始读：`docs/results_master.csv`（每个数字及仓库内产物路径，
作者工作站原始路径另存于 original_local_path 列）、
`results/cross_cohort_matrix_v4.json`（方向修正后的跨队列矩阵）、
`results/senolytic/`（解释完整的负结果）、`results/il27_trajectory/`
（轨迹+正对照）。

## 可复现性纪律（血泪教训）

1. **正对照先行**：解读任何新端点/新模式前，先在已知答案的扰动上跑一遍
   （IFNγ 对照抓住了一个晚期吸引子伪影，避免了一次错误生物学结论）。
2. **确定性有范围**：同刻重复逐位一致；跨天后端更新不一致。每个数字都标注
   后端日期。
3. **永不混用向量版本**：重打分前先重采集并 checkpoint；确定性只以 self-repeat
   为判据。
4. **key 卫生**：key 只存环境变量（`ORBITCELL_KEYS`）或本地文件；仓库内零 key。

## 数据可用性

全部原始数据公开（GEO / Zenodo / GitHub）。直链、大小与 MD5 见
[docs/DATA_AVAILABILITY.md](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/docs/DATA_AVAILABILITY.md)；`deputy_pipeline/download_data.py`
一键重取。

## 声明

本研究是<b>计算假设生成器</b>：全部内容均为供未来实验室验证的候选与教训，
不构成任何医疗建议；药物与剂量只出现在模型预测的语境中。任何候选进入实际
研究前须湿实验验证与伦理审查。

## 联系与侵权处理

如您认为本仓库的任何内容侵犯您的权利——包括知识产权、许可协议或数据使用
等问题——请<b>及时联系作者</b>：在本仓库提交 issue，或通过 GitHub
**@qyuanplus7182** 私信。经核实的诉求将尽快处理，必要时立即移除或替换
相关内容。

<b>采取任何行动前请先联系作者。</b>如您认为自身权益受到影响，请先向作者
（**@qyuanplus7182**）提出。未事先告知即对作者追责，既不应当也不合理；作者请求
获得说明与改正的机会。

**历史版本已被取代。** v1.0.0 – v1.2.0 各版本的发布说明与存档副本中，部分措辞在
事后已作修改。这些存档未重新推送，现已全部被取代，以当前 `main` 分支（最新、
最干净的版本）为唯一准据。仅见于历史版本的表述、措辞与内容，是作者在研究过程中
作出的一时编辑选择，不代表本人现时的意志，不构成对任何人行为的引导，也不存在任何
侵权意图。如对其中的内容仍有疑虑，请按上述方式告知作者，将及时处理。

## 生成式 AI 与 AI 辅助技术声明

按期刊政策惯例——ICMJE（"聊天机器人……不应被列为作者，因为它们无法对
工作的准确性、完整性与原创性负责"；不披露"可能被认定为学术不端"）、
Springer Nature（"人类责任不可转移"）、Science、COPE 立场声明——
**AI 系统不构成作者**。本研究的唯一人类作者为 **qyuan**：研究设计、全部
结果裁决与内容责任均由其承担。

工具与角色（名称、平台、时间窗；按 Science 要求披露工具与版本）：

- **GLM 5.3 Flash**（使用于 2026-12-10~16）：
  *推理与分析辅助*——实验设计草拟、指标口径起草、报告撰写辅助。全部工单、
  口径与裁决均由人类作者下达并验收。
- **Hy4-Flash**（使用于 2026-12-10~16）：*代码与数据处理
  辅助*——数据采集、API 批跑、文档草拟。依据书面工单执行，产出原样带回
  供验收（登记簿：`deputy_pipeline/CHANGES.md`；工单与逐字输出均存档于
  项目日志）。

出于成本与作者当下情况的考虑，本项目刻意采用极简的模型配置：GLM 负责思考
并下达工单，Hy4-Flash 负责执行并原样回报供验收。

**披露声明**：两个模型均以*工具*身份在人类指示与验收之下使用；凡科学性
内容均对照公开真值核查。无任何 AI 系统被列为作者或贡献者，无任何 AI 生成
材料被引用为主要来源（ICMJE §II.A.4；COPE 立场 2023-02-13；CRediT 分类
无 AI 角色——AI 使用以自由文本形式在此披露）。

政策出处：[ICMJE — AI use by authors](https://icmje.org/recommendations/browse/artificial-intelligence/ai-use-by-authors.html) ·
[Springer Nature AI policies](https://www.nature.com/nature-portfolio/editorial-policies/ai) ·
[Science policy update on generative AI](https://www.science.org/content/blog-post/change-policy-use-generative-ai-and-large-language-models) ·
[COPE: Authorship and AI tools](https://publicationethics.org/guidance/cope-position/authorship-and-ai-tools)

## 基于 OrbitCell 构建

本研究的全部虚拟细胞预测均由 **OrbitCell**（Zhang Cheng 等，2026）产生——
一个专有闭源模型，经其公开学术 API 使用（Lightweight Edition，
`api.orbitcell.cn`，backend-20261210/1211）。我们遵守供应方使用条款：
**未使用 OrbitCell 输出训练、蒸馏或基准对齐任何模型**——每一条预测都对
公开真值打分；自定义基线经服务自带的基线上传选项提交
（`scripts/04_模型接口/oc_wire_upload.py`；第三方可直接用官方 SDK）。

如使用 OrbitCell，请引用供应方技术报告：

```bibtex
@techreport{zhang2026orbitcell,
  title       = {OrbitCell: A Unified Multi-Omics Cellular World Model},
  author      = {Zhang, Cheng and Wen, Shuai and Li, Shihong and Chen, Xiaowei and Chen, Runsheng},
  institution = {Zenodo},
  year        = {2026},
  doi         = {10.5281/zenodo.24947912},
  url         = {https://doi.org/10.5281/zenodo.24947912}
}
```

后端漂移注记（见"可复现性纪律"节）：我们量化的跨天漂移，此后被供应方
自己的公开公告证实——其 Lightweight Edition 大版本优化（零样本性能
+20–30%）恰在本研究窗口内上线（公告见供应方仓库：https://github.com/lanbai212/OrbitCell）。

## 如何引用

仓库含 `CITATION.cff`——GitHub 会据此在仓库首页生成 "Cite this repository"
按钮，Zenodo 发 release 时也复用其元数据生成 DOI。引用署名**唯一人类作者
qyuan**，被评测模型用上方 OrbitCell BibTeX。

**DOI（v1.2.2 最新）：[10.5281/zenodo.25472512](https://doi.org/10.5281/zenodo.25472512)** ·
DOI（v1.2.1）：[10.5281/zenodo.25394431](https://doi.org/10.5281/zenodo.25394431) ·
DOI（v1.2.0）：[10.5281/zenodo.25296641](https://doi.org/10.5281/zenodo.25296641) ·
DOI（v1.1.0）：[10.5281/zenodo.25246731](https://doi.org/10.5281/zenodo.25246731) ·
DOI（v1.0.1）：[10.5281/zenodo.25101717](https://doi.org/10.5281/zenodo.25101717) ·
DOI（v1.0.0 冻结存档）：[10.5281/zenodo.25099178](https://doi.org/10.5281/zenodo.25099178)

## 许可


MITNC-1.0（MIT 式宽松条款、排除 Anthropic）—— 见 [LICENSE](https://github.com/qyuanplus7182/virtual-cell-tolerance-benchmark/blob/HEAD/LICENSE)。
2026-12-21 之前的许可证为 MIT；截至 v1.2.1 的 Zenodo 冻结存档仍为 MIT。

反对 Anthropic，我愿尽萤火之力。
