# scBridge-FM

**跨测序平台单细胞转录组基础模型与虚拟基因扰动分析系统**  
*Cross-Platform Single-Cell Transcriptomic Foundation Model and In-Silico Gene Perturbation Workbench*

scBridge-FM 是一个面向《生物信息学》课程设计与开源发布的端到端单细胞转录组（scRNA-seq）基础模型与可解释虚拟扰动分析原型系统。针对现有单细胞基因 Transformer 在消费级显卡（8 GB 显存）上普遍面临的 **$O(G^2)$ 显存瓶颈**、**跨测序平台批次偏移**、**黑箱决策缺乏标志基因因果验证**以及**本地大语言模型基因命名幻觉风险**，本系统将**线性复杂度共表达图基因骨干（BioGraph-ISAB）、多器官自监督预训练（MGM + InfoNCE）、无监督深层相关对齐（Deep CORAL）、公理化积分梯度 Marker 归因、单/双基因计算机虚拟敲除（In-Silico Knockout）、开放集未见亚群发现**以及**本地 Ollama 32B / 离线权威知识库双模 GPTCelltype 命名**整合为可复现工程管线与零外部 CDN 交互式 Web 工作台。

---

## 核心特性

1. **BioGraph-ISAB 线性复杂度共表达基因骨干**：引入 $M=64$ 个可学习的隐式基因调控程序瓶颈（Native SDPA，$O(G \cdot M)$），并在每层残差注入对称 L1 行归一化稀疏基因共表达图消息传递（Base/Large 为 Top-32、Light 为 Top-24 正负共调控边，配合 `RMSNorm`、`SwiGLU` 与 `[CELL]` 全局词元），在单卡 8 GB 显存下支撑 `Light`（512 基因 / 4L / 1.22M）、`Base`（1024 基因 / 6L / 6.83M）乃至 `Large`（2048 基因 / 8L / 20.07M）全流程训练（峰值显存仅 **1.74 GB / 2.10 GB / 3.63 GB**）。
2. **多器官自监督预训练与跨平台域对齐**：在全部 5 套真实人类单细胞图谱（71,658 细胞，50,542 参考预训练语料）上联合非零加权掩码基因表达重建（Weighted MSE + Pearson $r$）与半批次双掩码视图对比学习（InfoNCE，$\tau=0.15$）完成 Stage-1 泛器官预训练；Stage-2 挂载有效样本数（Effective-Number）类平衡余弦原型分类头与无监督直推式 Deep CORAL（均值 + 二阶协方差）对齐，并完整内置 RBF-MMD、DANN、Linear Probe 与 LoRA（$r \in \{8, 16\}$）等 **14 组**严格消融对照。
3. **公理化标志基因归因与因果虚拟敲除闭环**：融合 `0.75 ×` 归一化 Integrated Gradients 与 `0.25 ×` `[CELL]` 程序注意力回溯（Rollout），定量检验经典标志基因 Top-10 命中率（达 **45.11%**，显著领先 Deep MLP 的 36.83% 与 Scratch 的 32.97%）；内置单/双基因虚拟敲除引擎，在胰岛 $\alpha$、$\beta$ 与腺泡细胞中验证了经典 Marker 敲除引发的潜空间状态漂移高达 25 个随机对照基因的 **83.43×**、**49.73×** 与 **17.64×**（$p < 3\times 10^{-3}$），并观测到 `IAPP+HADH`、`REG1A+PRSS1` 的显著超加性协同扰动效应。
4. **开放集未见亚群发现与双模 GPTCelltype 协同**：离线开放集评测融合 `0.6 ×` 余弦距离与 `0.4 ×` 正则化马氏距离新颖性评分（在线单文件推理由余弦原型距离 $1 - \max\cos$ 实现）并自动触发 Wilcoxon DEG 差异基因挖掘；支持按需调用本地 Ollama 32B 文本模型（`qwen2.5:32b` / `deepseek-r1:32b`，严格排除视觉模型且推理完毕自动发送 `keep_alive=0` 释放显存），离线或无大模型环境下自动优雅降级至确定性权威经典标志基因知识库。
5. **跨平台硬件自适应与零外部 CDN 工作台**：自动侦测本机算力（NVIDIA CUDA GPU / Apple Silicon MPS / 纯 CPU）并匹配模型规格与安全精度（8 GB Apple MPS / CPU 默认推荐 6.72 MB 轻量 `Light` 档位）；原生 HTML5 Canvas 渲染 UMAP 细胞图谱与敲除矢量场，提供 `start_web.bat`（Windows）、`start_web.sh`（macOS / Linux）、`scbridge` CLI 及 7 张 300 DPI 实验图表放大看板。

---

## 支持图谱与生物信息学任务

| 公开单细胞图谱 | 组织来源与任务 | 细胞规模 | 基因数 | 跨平台 / 跨队列划分设定 |
| :--- | :--- | :---: | :---: | :--- |
| **Human Pancreas** | 人胰岛跨测序平台注释 | 14,818 | 3,000 | 参考 10,600（13 类）→ 查询 4,218（10 已知 + 1 未见） |
| **Pan-Cancer Myeloid** | 泛癌肿瘤浸润髓系免疫 | 13,178 | 3,000 | 参考 9,748（77 批次，21 类）→ 查询 3,430（24 批次，11 类） |
| **Multiple Sclerosis (MS)** | 中枢神经健康 → 病变迁移 | 21,312 | 3,000 | 健康对照 7,844（18 类）→ MS 病灶 13,468（18 类） |
| **Human Lung** | 人类肺脏多批次预训练 | 10,360 | 16,327 | 4 批次，仅用于 Stage-1 无监督多器官预训练 |
| **PBMC 10K** | 人类外周血单核细胞预训练 | 11,990 | 3,346 | 2 批次，仅用于 Stage-1 无监督多器官预训练 |

---

## 目录结构

```text
scbridge-fm/
├── app/
│   ├── server.py                # FastAPI 跨平台注释、归因、敲除与实验看板服务
│   └── static/                  # 零外部 CDN 交互式生物信息学工作台 (HTML/CSS/Canvas JS)
├── data/
│   └── demo/                    # 3 套轻量真实跨平台演示切片 (.h5ad，开箱即测)
├── docs/                        # Web 生物信息学工作台实机界面截图
├── outputs/
│   ├── figures/                 # 基于本地实测 JSON 生成的 7 张 300 DPI 高清实验图表
│   └── summary/                 # 全量基准、14 组消融、虚拟敲除与 32B 评测原始实测 JSON
├── scripts/
│   ├── download_weights.py      # 从 GitHub Release (v0.1.0) 一键拉取并校验 5 份收敛权重
│   ├── download_datasets.py     # 下载并 SHA256 校验 5 套公开人类单细胞图谱 (71,658 细胞)
│   ├── run_experiments.py       # 一键复现预训练、三大基准、14 组消融、缩放律与敲除实验
│   ├── benchmark_gptcelltype_32b.py  # 本地 Ollama 32B 模型 vs 离线 Marker 知识库评测
│   ├── inspect_datasets.py      # 校验 5 套原始图谱元信息并统计跨器官基因交集
│   └── generate_figures.py      # 基于实测 JSON 自动生成全部 7 张论文高清图表
├── src/scbridge_fm/
│   ├── configs.py               # Light / Base / Large 三档架构与基准注册表
│   ├── hardware.py              # CUDA / Apple Silicon MPS / CPU 硬件探测与安全 AMP
│   ├── paths.py                 # 路径与项目内 .cache 本地缓存隔离配置
│   ├── data.py                  # 内存驻留多器官语料加载、测得基因掩码与共表达图构建
│   ├── model.py                 # BioGraph-ISAB、双通道编码、余弦原型头与 LoRA 适配
│   ├── losses.py                # MGM+PCC、InfoNCE、Deep CORAL、RBF-MMD 与 DANN
│   ├── baselines.py             # Scanpy PCA+kNN、LogReg、Linear SVM 与 Deep MLP 基线
│   ├── train.py                 # Stage-1/2 训练引擎、原子断点续跑与 scIB 联合评测
│   ├── interpret.py             # 公理化积分梯度归因、单/双基因虚拟敲除与开放集检测
│   ├── markers.py               # 多器官权威经典标志基因知识库与离线 GPTCelltype 引擎
│   ├── ollama_bio.py            # 本地 Ollama 32B 文本客户端 (含 keep_alive=0 显存释放)
│   ├── pipeline.py              # 端到端单细胞注释、归因、虚拟敲除与命名推理引擎
│   └── cli.py                   # scbridge 命令行入口 (status/annotate/attribute/perturb/gptcelltype)
├── tests/                       # 核心算法单元测试与 FastAPI 接口集成测试
├── requirements.txt
├── requirements-lock.txt        # 实测完整锁定依赖版本 (Python 3.12+ 可复现冻结清单)
├── pyproject.toml
├── start_web.bat                # Windows 一键启动 Web 工作台
└── start_web.sh                 # macOS (Apple Silicon / Intel) & Linux 一键启动脚本
```

---

## 快速安装与使用

### 1. 环境准备（Python 3.10+）

```powershell
# Windows (PowerShell)
git clone https://github.com/mi1tsu1ki/Bioinformatics.git
cd Bioinformatics
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install torch --index-url https://download.pytorch.org/whl/cu124
pip install -r requirements.txt
# 若本机为 Python 3.12+，也可改用精确锁定清单（需先安装上方 PyTorch）：pip install -r requirements-lock.txt
pip install --no-deps -e .
```

```bash
# macOS (Apple Silicon M1/M2/M3/M4 原生 MPS / Intel) 或纯 CPU 环境
git clone https://github.com/mi1tsu1ki/Bioinformatics.git
cd Bioinformatics
python3 -m venv .venv
source .venv/bin/activate
pip install torch
pip install -r requirements.txt
# 若本机为 Apple Silicon (arm64) + Python 3.12，也可改用精确锁定清单（需先安装上方 PyTorch）：pip install -r requirements-lock.txt
pip install --no-deps -e .
```

### 2. 获取模型权重（二选一：免重训直接下载 或 本地训练）

**方式 A（推荐）：从 GitHub Release (`v0.1.0`) 一键拉取 5 份实测收敛权重**（含 6.72 MB 轻量 `Light`、34 MB `Base` 三大基准主力权重及 108.85 MB `Large` 权重，自动校验 SHA256；实验看板同时完整加载 `outputs/summary/` 全部实测 JSON 与 7 张 300 DPI 图表）：

```bash
python scripts/download_weights.py --repo mi1tsu1ki/Bioinformatics --tag v0.1.0
```

| 权重文件 | 适用组织与模型规格 | 体积 | SHA256 |
| :--- | :--- | :---: | :--- |
| `scbridge_hpancreas_light.pt` | Human Pancreas Light (512g / 4L / 1.22M，Mac 8GB/CPU 推荐) | 6.72 MB | `0fb4a7fb91dcd1713663707befbcdcb85aab4fc35127e81e627287de34201984` |
| `scbridge_hpancreas_base.pt` | Human Pancreas Base (1024g / 6L / 6.83M，MPS 16GB+/GPU) | 34.20 MB | `32dc8e98c277abf97fd0ba278055733cfa569be167d1c559e47ebdbd69b63364` |
| `scbridge_hpancreas_large.pt` | Human Pancreas Large (2048g / 8L / 20.07M，GPU) | 108.85 MB | `5bdbe802f1293510bdb42224383d30131975286fdfad8249515e6fa0b7cd40c4` |
| `scbridge_myeloid_base.pt` | Pan-Cancer Myeloid Base (1024g / 6L / 6.83M) | 34.38 MB | `8aa89c38e3042850448a3cfa7262d6ee016bee452c810f7da6fe31dd6d59d9f7` |
| `scbridge_ms_base.pt` | Multiple Sclerosis CNS Base (1024g / 6L / 6.83M) | 34.33 MB | `0257d6ce4c1624e5bb29b430ca5c99a537130bb484060488dfb00f1fa7b570a8` |

**方式 B：自行下载 5 套单细胞图谱并复现全套实验**

```bash
# 1. 下载 5 套真实人类单细胞图谱（共 71,658 个细胞，含 SHA256 校验）并校验统计元信息
python scripts/download_datasets.py
python scripts/inspect_datasets.py

# 2. 一键复现 Stage-1 预训练、三大基准、14 组消融、缩放律、少样本、归因、虚拟敲除与开放集实验（支持断点续跑）
python scripts/run_experiments.py

# 3. 生成全部 7 张 300 DPI 实验图表（3 套轻量演示切片已随仓库内置于 data/demo/）
python scripts/generate_figures.py
```

### 3. 可选：本地 Ollama 32B GPTCelltype 协同评测

确保本机 Ollama 已拉取文本模型（如 `ollama pull qwen2.5:32b`、`ollama pull deepseek-r1:32b`）并在 `http://127.0.0.1:11434` 运行（离线环境自动启用内置经典 Marker 知识库，无需外网或大模型即可完整使用）：

```bash
python scripts/benchmark_gptcelltype_32b.py
```

### 4. 启动 Web 工作台、CLI 推理与运行测试

```bash
# 启动 Web 工作台（默认 http://127.0.0.1:8000，就绪后自动打开浏览器）
# Windows 可双击 start_web.bat；macOS / Linux 可运行 bash start_web.sh（亦兼容 zsh start_web.sh；若 8000 端口被占用自动切换空闲端口）
scbridge status
scbridge annotate --input data/demo/hpancreas_demo.h5ad --dataset hpancreas
scbridge attribute --input data/demo/hpancreas_demo.h5ad --cell-type beta --top-k 15
scbridge perturb --input data/demo/hpancreas_demo.h5ad --cell-type beta --genes IAPP HADH
scbridge gptcelltype --genes INS IAPP ADCYAP1 HADH --tissue "Human Pancreas" --model offline_kb

# 运行单元测试与 FastAPI 集成测试
pytest -v
```

---

## 免责声明

本项目为《生物信息学》课程开源研究原型，所有单细胞注释结果、标志基因归因排序、计算机虚拟基因敲除推演及本地大语言模型通路解读仅用于计算生物学方法演示与科研辅助参考，不能替代湿实验验证或临床病理诊断。

---

## 实测基准结果（RTX 4060 Laptop 8GB）

### 三器官跨平台与跨队列基准对比

在 Human Pancreas、Pan-Cancer Myeloid 与 Multiple Sclerosis 三套标准跨平台/跨队列测试集上的本地实测性能：

| 基准队列 | 方法 | Accuracy | Macro-F1 | Rare Recall | scIB 综合分 | Batch Mixing |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| Human Pancreas | PCA+kNN (Scanpy) | 97.48% | 89.92% | 90.48% | -- | -- |
| Human Pancreas | Logistic Regression | 97.27% | 92.63% | 100.00% | -- | -- |
| Human Pancreas | Linear SVM | 96.99% | 90.58% | 90.48% | -- | -- |
| Human Pancreas | Deep MLP | 97.51% | 92.81% | 100.00% | -- | -- |
| Human Pancreas | scBridge-FM (Scratch) | 94.42% | 81.53% | 71.43% | 0.9150 | 0.9153 |
| **Human Pancreas** | **scBridge-FM (Pan-Organ Base)** | **96.82%** | **91.65%** | **85.71%** | **0.9243** | **0.9411** |
| **Human Pancreas** | **scBridge-FM (w/o Rank 变体)** | **97.32%** | **94.04%** | **90.48%** | 0.9199 | -- |
| Pan-Cancer Myeloid | Logistic Regression | 61.28% | 64.57% | 87.95% | -- | -- |
| Pan-Cancer Myeloid | scBridge-FM (Scratch) | 61.78% | 58.87% | 70.52% | 0.5468 | 0.5257 |
| **Pan-Cancer Myeloid** | **scBridge-FM (Pan-Organ Base)** | 58.72% | 59.84% | **84.65%** | **0.5859** | **0.6454** |
| Multiple Sclerosis | Logistic Regression | 76.27% | 65.12% | 54.74% | -- | -- |
| Multiple Sclerosis | Deep MLP | 76.94% | 65.07% | 56.81% | -- | -- |
| Multiple Sclerosis | scBridge-FM (Scratch) | 60.65% | 48.43% | 35.46% | 0.7059 | 0.9449 |
| **Multiple Sclerosis** | **scBridge-FM (Pan-Organ Base)** | 57.57% | 48.41% | **43.74%** | **0.7142** | **0.9917** |

关键消融、少样本迁移与因果扰动实证结论（Human Pancreas）：
- **稀疏共表达图先验是最关键架构支柱**：在 14 组系统消融中，移除 BioGraph-ISAB 共表达图消息传递（`w/o Co-Expression Graph Bias`）导致 Macro-F1 由 **91.65% 断崖跌落至 77.23%（-14.42 pp）**，稀有细胞召回率由 **85.71% 骤降至 47.62%（-38.09 pp）**；关闭双通道秩离散化（`w/o Dual-Channel Rank Encoding`）则达到 **94.04% Macro-F1**，全面超越所有基线。
- **显著的少样本标签效率增益（Scratch → Pan-Organ Pretrain）**：在 `5%` 标注样本下 Macro-F1 从 `19.06%` 跃升至 **`51.60%`（+32.54 pp）**；`10%` 标注下从 `26.65%` 跃升至 **`76.85%`（+50.20 pp）**；`25%` 标注下即达 **`86.48%`**（超越 100% 标注 Scratch 的 `81.53%`）。参数高效微调呈单调提升：`Linear Probe 34.89%` → `LoRA r=8 (1.3% 参数) 70.96%` → `LoRA r=16 (2.6% 参数) 79.22%`。
- **生物学标志基因归因与虚拟敲除因果富集**：经典 Marker Hit@10 达 **`45.11%`**（Deep MLP `36.83%`，Scratch `32.97%`）；单基因虚拟敲除相对 25 个随机对照基因的潜空间漂移富集倍数在胰岛 $\alpha$、$\beta$ 与腺泡细胞中分别达 **`83.43×`**（$p=9.75\times 10^{-5}$）、**`49.73×`**（$p=2.99\times 10^{-3}$）与 **`17.64×`**（$p=2.73\times 10^{-6}$），且双基因联合敲除 `IAPP+HADH`（+17.5%）与 `REG1A+PRSS1`（+12.6%）均表现出显著超加性协同扰动效应。
- **跨队列诚实边界分析（Myeloid & MS）**：在万级消费级预训练语料规模下，面对 Pan-Cancer Myeloid 与 Multiple Sclerosis 极端队列偏移时，轻量线性/MLP 基线在闭集 Macro-F1 上仍具抗过拟合优势（`64.57%` / `65.12%`），而 scBridge-FM 的核心不可替代价值体现在稀有细胞召回拉升（`+14.13 pp` / `+8.28 pp`）、超高批次混合度（MS 达 `0.9917`）、高保真标志基因归因与因果虚拟敲除推演。

### 本地 32B 大语言模型 GPTCelltype 零样本命名与通路解读实测对比

在 Human Pancreas 10 个细胞亚群上，对比离线权威 Marker 知识库、非推理大模型 `qwen2.5:32b` 与长思维链推理模型 `deepseek-r1:32b` 的实测表现：

| 命名推理引擎 | 输入 scBridge 基因 | 输入 Deep MLP 基因 | 单簇平均耗时 | 关键行为与幻觉观察 |
| :--- | :---: | :---: | :---: | :--- |
| **离线权威 Marker 知识库** | **90.0% (9/10)** | **100.0% (10/10)** | **< 0.01 s** | 零幻觉、确定性可复现，仅 $\delta$ 簇因共表达 `GCG` 误归 $\alpha$ |
| Ollama `qwen2.5:32b`（非推理） | 60.0% (6/10) | 50.0% (5/10) | 45.34 s | 存在强烈候选首位偏置（反复误选 `PP`）及标志基因事实幻觉 |
| Ollama `deepseek-r1:32b`（长思维链） | 60.0% (6/10) | 70.0% (7/10) | 220.17 s | 消除首位偏置并精准解读敲除下游 `PDIA4`（内质网应激）与 `HADH/PGM1` 代谢通路 |

### Web 生物信息学工作台实机界面

**跨平台单细胞图谱注释工作台**：自动探测本机硬件（CUDA / MPS / CPU）与本地 Ollama 状态，支持上传 `.h5ad` 或载入内置真实切片，零外部 CDN 实时对比原始 PCA 与 Deep CORAL 对齐潜空间 UMAP。

![Cross-Platform Single-Cell Atlas Workbench](https://github.com/mi1tsu1ki/Bioinformatics/raw/HEAD/docs/ui_tab1_umap.png)

**驱动基因归因与经典 Marker 验证**：实时计算公理化积分梯度并展示 Top-15 驱动基因贡献条形图、表达检出率与经典标志基因库命中标注。

![Marker Gene Attribution Panel](https://github.com/mi1tsu1ki/Bioinformatics/raw/HEAD/docs/ui_tab2_markers.png)

**计算机虚拟基因敲除实验室**：支持单/双基因联合置零扰动，实时渲染二维潜空间状态漂移矢量场并展示 MLM 共表达头预测的下游受牵连基因与通路机理分析。

![In-Silico Gene Knockout Lab](https://github.com/mi1tsu1ki/Bioinformatics/raw/HEAD/docs/ui_tab3_knockout.png)

**模型消融与缩放律看板**：直接聚合本地实测实验指标 JSON 与 `outputs/figures/` 全部 7 张 300 DPI 高清图表，克隆仓库后无需重训即可浏览放大。

![Benchmark and Scaling Dashboard](https://github.com/mi1tsu1ki/Bioinformatics/raw/HEAD/docs/ui_tab5_benchmarks.png)

### 典型实验可视化

![Cross-Platform Benchmarks](https://github.com/mi1tsu1ki/Bioinformatics/raw/HEAD/outputs/figures/fig1_cross_platform_benchmarks.png)
![Ablation and Scaling Laws](https://github.com/mi1tsu1ki/Bioinformatics/raw/HEAD/outputs/figures/fig2_ablation_and_scaling.png)
![Marker Attribution and Dotplot](https://github.com/mi1tsu1ki/Bioinformatics/raw/HEAD/outputs/figures/fig5_marker_attribution_and_dotplot.png)
![In-Silico Knockout and Synergy](https://github.com/mi1tsu1ki/Bioinformatics/raw/HEAD/outputs/figures/fig6_in_silico_knockout_and_synergy.png)
