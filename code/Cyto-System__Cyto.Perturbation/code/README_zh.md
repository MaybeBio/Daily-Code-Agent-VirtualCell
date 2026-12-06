<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/cyto_banner_zh_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/cyto_banner_zh_light.svg">
    <img alt="Cyto.Perturbation — 北京中关村学院 · 华大研究院" src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/cyto_banner_zh_light.svg" width="84%">
  </picture>
</p>

<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/cyto_logo_dark.svg">
    <source media="(prefers-color-scheme: light)" srcset="assets/cyto_logo_light.svg">
    <img alt="Cyto" src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/cyto_logo_light.svg" width="28" align="absmiddle">
  </picture>
  &nbsp;Cyto.Perturbation (RELAY)
</h1>

<p align="center">
  <a href="https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/README.md">English</a> &nbsp;|&nbsp; <strong>简体中文</strong>
</p>

<p align="center">
  <strong><a href="https://arxiv.org/abs/2611.37414">面向未见扰动判别的稠密响应对比迁移方法（arXiv:2611.37414）</a></strong>
</p>

<p align="center">
  <strong>北京中关村学院 · 华大研究院联合研发</strong><br>
  <sub>时空细胞模型家族 <strong>Cyto</strong> 的扰动预测模块</sub>
</p>

<p align="center">
  <a href="https://arxiv.org/abs/2611.37414"><img src="https://img.shields.io/badge/arXiv-2611.37414-b31b1b.svg" alt="arXiv:2611.37414"></a>
  <a href="https://cyto-system.github.io/#model-perturbation"><img src="https://img.shields.io/badge/%E5%AE%98%E7%BD%91-cyto--system.github.io-059669.svg" alt="项目官网"></a>
  <a href="https://github.com/Cyto-System/Cyto.Perturbation"><img src="https://img.shields.io/badge/%E7%A0%94%E5%8F%91%E6%9C%BA%E6%9E%84-%E5%8C%97%E4%BA%AC%E4%B8%AD%E5%85%B3%E6%9D%91%E5%AD%A6%E9%99%A2%20%7C%20%E5%8D%8E%E5%A4%A7%E7%A0%94%E7%A9%B6%E9%99%A2-2f7d68.svg" alt="北京中关村学院 | 华大研究院"></a>
  <a href="https://huggingface.co/KassdinZheng/Cyto.Perturbation"><img src="https://img.shields.io/badge/HuggingFace-KassdinZheng%2FCyto.Perturbation-yellow.svg" alt="Hugging Face 权重"></a>
  <a href="https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/LICENSE"><img src="https://img.shields.io/badge/%E4%BB%A3%E7%A0%81%E5%8D%8F%E8%AE%AE-Apache--2.0-blue.svg" alt="Apache-2.0"></a>
  <a href="https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/MODEL_LICENSE.md"><img src="https://img.shields.io/badge/%E6%9D%83%E9%87%8D%E5%8D%8F%E8%AE%AE-CC%20BY--NC%204.0-lightgrey.svg" alt="CC BY-NC 4.0"></a>
  <a href="https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/pyproject.toml"><img src="https://img.shields.io/badge/Python-3.10%2B-green.svg" alt="Python 3.10+"></a>
  <a href="#快速开始"><img src="https://img.shields.io/badge/%E6%8E%A8%E7%90%86%E7%8E%AF%E5%A2%83-%E7%BA%AFCPU%20(~7.6s)-brightgreen.svg" alt="纯 CPU 推理"></a>
</p>

---

## 项目简介

**Cyto.Perturbation / RELAY** 是由**北京中关村学院**与**华大研究院**联合研发的 **Cyto** 时空细胞模型家族中的扰动预测模块。该方法不依赖大语言模型、仅需纯 CPU 即可秒级运行，面向**未见遗传敲低与未见小分子化合物扰动**输出校准后的差异表达判定 DE、上下调方向判定 DIR、联合三分类结果 `non_de` / `down` / `up` 以及全转录组连续响应谱。

<table>
  <tr>
    <td width="62%" align="center" valign="middle">
      <img src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/relay_teaser.png" alt="四类扰动预测范式对比" width="100%">
      <br><sub><strong>图 a：范式对比</strong>——机制推理、稀疏标签检索、连续表达解码器与 RELAY 的均值锚定稠密对比迁移。</sub>
    </td>
    <td width="38%" align="center" valign="middle">
      <img src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/relay_pareto.png" alt="PerturbQA 全局 Macro-F1 与基因内平衡准确率 WG-BAcc 对比" width="100%">
      <br><sub><strong>图 b：PerturbQA 全局与基因内指标对比</strong>——RELAY 在全局 Macro-F1 与基因内判别力 WG-BAcc 上同时领先基因先验与全部基线。</sub>
    </td>
  </tr>
</table>

### 为什么需要 RELAY？

单细胞扰动后的基因表达变化由两个截然不同的部分构成：**一是目标基因在各类扰动下的固有基线倾向**，**二是特定扰动施加于同一目标基因上的特异性效应**。

- 仅依据训练集统计每个目标基因多数类的**基因先验**在 PerturbQA 上即可达到 **0.8814 DE Macro-F1**，全局分数超越所有参评大语言模型与连续表达模型，但在同一目标基因内对不同扰动的判别力仅为随机水平 **0.5000**。
- **机制推理类大语言模型**如 AROMA 在 96.77% 的 DE 查询上与基因先验一致，基因内判别力仍接近随机，WG-BAcc 为 0.5169。
- **标签检索类大语言模型**如 SUMMER 仅检索少量稀疏离散标签，虽能提升基因内判别力，却以 12.5 个百分点的全局 DE Macro-F1 损失为代价，降至 0.7560，且未能利用全量连续表达测量。
- **直接连续表达预测器**如 GEARS、STATE 与函数扩散模型 PerturbDiff 会错估基因均值偏移或高估对比幅度（$\eta \gg \rho$），导致测试集表达谱 MSE 反而不如直接预测训练集基因均值。
- **对比相似性迁移方法**如 PertOmni 可将表达谱 MSE 降至基因均值以下并取得基线中最强的基因内判别力，但直接对其预测响应幅度设阈值仍使 DE Macro-F1 落后基因先验 7.9 个百分点。

**RELAY** 通过简洁透明的三阶段设计同时兼顾全局校准与基因内判别力：

<p align="center">
  <img src="https://github.com/Cyto-System/Cyto.Perturbation/raw/HEAD/assets/relay_overview.png" alt="RELAY 响应对比迁移架构图" width="92%">
</p>

1. **均值锚定的对比分解**：围绕训练集逐基因均值 $\mu(g), \nu(g)$ 对连续响应 $R$ 与幅度 $|R|$ 中心化，避免同通路正负调节邻居在迁移时相互抵消。
2. **五源生物知识核与核岭回归迁移**：基于 **GO、Reactome、CORUM、STRING、BioPlex** 五个公共生物知识库构建分源均衡的无符号 TF-IDF 知识核（对小分子化合物采用靶蛋白聚合编码），通过正则化核岭回归迁移全量稠密符号对比与幅度对比，显式抑制冗余邻居与幅度过冲。
3. **任务定制校准读出头**：DIR 采用解析均值锚定读出 $s_{\mathrm{DIR}} = \tanh((\widehat{d}+\mu)/\tau)$；DE 采用 3 种子、仅 **6,434 参数**的 PCA 全局上下文 MLP 读出头，并在具备 $(F, \mathrm{SE})$ 统计量时叠加标准化效应增量。

---

## 核心实验结果

### 1. PerturbQA 同细胞未见 CRISPRi 敲低

在 **K562、HepG2、Jurkat、RPE1** 四个细胞系上的等权均值，共覆盖 116,041 条 DE 与 16,208 条 DIR 测试查询。相对全部基线的配对自助法 95% 置信区间均严格不包含零；在基因内 WG-BAcc 上，RELAY 在 DE 与 DIR 上分别领先最强基线 PertOmni **+4.65** 与 **+4.41** 个百分点。

| 方法 | 建模范式 | DE Macro-F1 | DE WG-BAcc | DE pgAUROC | DIR Macro-F1 | DIR WG-BAcc | DIR pgAUROC |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 基因先验 | 训练集经验先验 | .8814 | .5000 | .5000 | .7973 | .5000 | .5000 |
| AROMA | 机制推理 | .8618 | .5169 | .5152 | .7265 | .6029 | .5526 |
| SUMMER | 标签检索 | .7560 | .5827 | .5891 | .8215 | .7019 | .6637 |
| GEARS | 连续表达预测 | .7202 | .5119 | .5143 | .7085 | .5109 | .5462 |
| STATE | 连续表达预测 | .6795 | .5559 | .5452 | .7414 | .6171 | .6584 |
| PerturbDiff | 函数扩散生成 | .7370 | .5433 | .5336 | .7792 | .6445 | .6788 |
| PertOmni | 对比近邻迁移 | .8021 | .6109 | .6479 | .8441 | .7231 | .8020 |
| CORE-Voting\* | 标签检索 | ≈.8859 | — | .7025 | — | — | — |
| **RELAY** | **知识核对比迁移** | **.8941** | **.6574** | **.7732** | **.8722** | **.7672** | **.8611** |

<sub>\*CORE-Voting 引用原文报告的 DE 指标。不使用辅助 $(F,\mathrm{SE})$ 统计量的 RELAY 亦达到 **0.9045** DE Macro-F1、**0.6228** DE WG-BAcc、**0.7672** DE pgAUROC 以及完全一致的 DIR 指标。在统一读出头的受控对照实验中，为 PertOmni 近邻响应接入 RELAY 读出头可将 DE Macro-F1 与 WG-BAcc 分别提升至 **0.8850** 与 **0.6278**，DIR 为 **0.8417 / 0.7241**，而完整 RELAY 在全部指标上仍显著领先。</sub>

### 2. 连续表达响应谱正交 MSE 误差分解

覆盖 1,264 个测试扰动的四细胞等权均值（$\mathrm{MSE}\times 10^3 = \text{基因偏移项} + \text{幅度误差项} + \text{未解释对比项}$）：

| 预测器 | MSE ($\times 10^3$) $\downarrow$ | 基因偏移 $\downarrow$ | 幅度误差 $\downarrow$ | 未解释对比 $\downarrow$ | 均值回归斜率（理想为 1） | $\rho \uparrow$ | $\eta$ | 逐扰动 $r \uparrow$ | 逐基因 $r \uparrow$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 零响应 | 7.905 | 1.784 | 0.000 | 6.120 | 0.000 | — | 0.000 | — | — |
| 训练集基因均值 | 6.154 | 0.033 | 0.000 | 6.120 | 1.000 | — | 0.000 | .4190 | — |
| GEARS | 6.851 | 0.570 | 0.341 | 5.940 | 0.829 | .119 | .362 | .3019 | .0535 |
| STATE | 6.504 | 0.430 | 0.434 | 5.640 | 0.569 | .257 | .479 | .3335 | .1811 |
| PerturbDiff | 6.322 | 0.138 | 0.586 | 5.599 | 0.946 | .289 | .594 | .4064 | .1904 |
| PertOmni | 5.160 | 0.032 | 0.062 | 5.066 | 1.078 | .415 | .481 | .4924 | .2781 |
| **RELAY** | **4.849** | **0.023** | **0.053** | **4.772** | **1.053** | **.470** | **.512** | **.5165** | **.3141** |

### 3. 跨细胞系零样本迁移与未见小分子化合物

- **未见细胞系 RPE1 零样本迁移**：覆盖 37,942 条查询，目标 RPE1 仅提供未扰动对照细胞，三分类 Macro-F1 达 **0.7597**（非 DE `0.9566`、上调 `0.6243`、下调 `0.6980`），优于 AROMA 的 `0.73` 与源细胞基因先验的 `0.6843`；DE WG-BAcc 达 **0.5933**，DIR WG-BAcc 达 **0.7333**。
- **GeneTAK 未见小分子化合物迁移**：覆盖 Tahoe-100M 五个肿瘤细胞系 C32 / HepG2-C3A / HOP62 / Hs 766T / PANC-1，284 训练 / 95 未见化合物，共 166,202 条 DE 与 85,832 条 DIR 测试查询：

| 方法 | DE Macro-F1 | DE WG-BAcc | DE pgAUROC | DIR Macro-F1 | DIR WG-BAcc | DIR pgAUROC |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 基因先验 | **.9196** | .5000 | .5000 | **.7894** | .5000 | .5000 |
| STATE | .8298 | .5113 | .5254 | .6475 | .5337 | .5561 |
| PertOmni | .8671 | .5013 | .5422 | .7790 | .5049 | .5335 |
| VCWorld | .6988 | .5282 | .5297 | .5949 | .5179 | .5140 |
| **RELAY** | .9179 | **.5463** | **.6138** | .7828 | **.5574** | **.6284** |

---

## 开源预训练权重

两套严格按任务边界隔离、经过 SHA-256 完整性校验的**精简 `float32`** 冻结权重托管在 Hugging Face 仓库 [`KassdinZheng/Cyto.Perturbation`](https://huggingface.co/KassdinZheng/Cyto.Perturbation)，采用 **CC BY-NC 4.0** 协议（详见 [`MODEL_LICENSE.md`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/MODEL_LICENSE.md)）。两套权重均与归档 `float64` 版本逐条比对验收，**全量 0 决策偏差**：

| 子目录 | 适用场景 | 覆盖细胞系 | 体积 | 纯 CPU 全量评测耗时（8 线程） | 与 `float64` 数值对齐 |
| :--- | :--- | :--- | :---: | :---: | :--- |
| `perturbqa-samecell-v1` | 未见 CRISPRi 基因敲低 | `k562`, `hepg2`, `jurkat`, `rpe1` | ~633 MB | **约 7.6 秒**（116,041 对） | DE `0` 偏差 / 三分类 `0` 偏差，最大分数差 `7.8e-6` |
| `genetak-compounds-v1` | 未见小分子化合物扰动 | `c32`, `hop62`, `hepg2_c3a`, `hs_766t`, `panc-1` | ~39 MB | **约 11.5 秒**（166,202 DE + 85,832 DIR） | DE `0` 偏差 / DIR `0` 偏差，最大分数差 `6.7e-7` |

> **零泄漏与零 Pickle 风险保障**：所有开源权重均已剥离测试集参考预测与真实标签；所有 `.npy` 与 `.npz` 文件强制关闭 pickle 加载，`.pt` 读出头强制仅加载张量权重，`RelayEngine` 启动时自动校验 `manifest.json` 中全部文件的 SHA-256 摘要。

---

## 快速开始

### 1. 安装（推荐纯 CPU 环境）

```bash
git clone https://github.com/Cyto-System/Cyto.Perturbation.git
cd Cyto.Perturbation

python3 -m venv .venv && source .venv/bin/activate

# 安装纯 CPU 版 PyTorch，无需 GPU 或 CUDA
pip install torch==2.10.0 --index-url https://download.pytorch.org/whl/cpu

# 安装 RELAY 及 Hugging Face 自动下载支持
pip install -e ".[hub]"
```

精确验收版本锁定清单见 [`requirements-lock.txt`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/requirements-lock.txt)，可运行 `bash scripts/00_env_check.sh` 核验运行环境。

### 2. Python 接口（支持从 Hugging Face 自动拉取）

```python
from relay import RelayEngine

# 1) PerturbQA 未见 CRISPRi 基因扰动预测
pq = RelayEngine.from_pretrained("perturbqa-samecell-v1", threads=8)
rows, warnings = pq.predict("k562", [("MYC", "CDKN1A"), ("TP53", "MDM2")])
print(rows[0])
# {'perturbation': 'MYC', 'gene': 'CDKN1A', 'de_score': ..., 'dir_score': ...,
#  'is_de': ..., 'direction': 'up'|'down', 'label': 'non_de'|'down'|'up'}

# 2) 全转录组连续响应谱预测
profiles = pq.predict_profiles("k562", ["MYC", "TP53"])
print(profiles["signed_profile"].shape)  # (2, 8248)

# 3) GeneTAK / Tahoe-100M 未见小分子化合物扰动预测
gt = RelayEngine.from_pretrained("genetak-compounds-v1", threads=8)
rows, warnings = gt.predict("c32", [("AFATINIB", "CDKN1A")])
```

> 若访问私有状态的权重仓库，请在环境变量中设置 `HF_TOKEN=hf_...` 或传入 `token="hf_..."`。

### 3. 命令行工具

```bash
# 下载权重并自动完成 SHA-256 完整性校验
relay download --checkpoint perturbqa-samecell-v1 --output ./weights
relay verify-manifest --model-root ./weights/perturbqa-samecell-v1

# 批量预测（输入支持含 perturbation/pert, gene 列的 CSV 或 JSON）
relay predict \
  --model-root ./weights/perturbqa-samecell-v1 \
  --cell k562 \
  --input pairs.csv \
  --output predictions.csv \
  --threads 8

# 评测任意模型的预测 CSV，支持自动计算基因先验与 2,000 次配对自助法置信区间
relay evaluate \
  --gold data/PerturbQA/official_k562_de_test.csv \
  --pred predictions.csv \
  --train data/PerturbQA/official_k562_de_train.csv \
  --task de \
  --bootstrap 2000 \
  --output eval_k562_de.json
```

---

## 复现脚本与评测脚本

完整分表复现说明请参见 [`scripts/README.md`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/README.md)。

### 一键纯 CPU 复现表 1 与表 A2（约 10 秒）

```bash
bash scripts/06_reproduce_from_hf.sh
```

该脚本自动拉取官方 PerturbQA 数据划分与 `perturbqa-samecell-v1` 权重，校验 SHA-256，在 CPU 上推理全量 116,041 条 DE 与 16,208 条 DIR 测试查询，计算基因先验基线及 2,000 次配对自助法 95% 置信区间，并自动核对论文表 1 指标。

### 脚本总览

| 脚本 | 功能说明 | 对应论文位置 |
| :--- | :--- | :--- |
| [`scripts/00_env_check.sh`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/00_env_check.sh) | 检查 Python、PyTorch、NumPy、SciPy、scikit-learn 版本与 CPU 线程配置 | 环境准备 |
| [`scripts/01_download_public_data.sh`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/01_download_public_data.sh) | 下载官方 PerturbQA 划分及带 SHA-256 校验的 Hugging Face 开源权重 | 第 2 节 / 附录 A |
| [`scripts/02_eval_perturbqa.py`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/02_eval_perturbqa.py) | PerturbQA 四细胞端到端评测，输出 `Macro-F1`、`WG-BAcc`、`pgBAcc`、`pgAUROC`、三分类 `F1`、基因先验与配对置信区间 | 表 1、表 A1、表 A2 |
| [`scripts/03_eval_genetak.py`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/03_eval_genetak.py) | GeneTAK 五细胞未见化合物端到端评测，支持共享化合物簇配对置信区间 | 表 6、表 A4 |
| [`scripts/04_eval_predictions.py`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/04_eval_predictions.py) | 模型无关多细胞对比评测器，可对任意方法的预测 CSV 进行统一打分与配对检验 | 第 3.1 节、附录 D.1 |
| [`scripts/05_eval_profile_decomposition.py`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/05_eval_profile_decomposition.py) | 连续响应谱正交 MSE 误差分解，计算基因偏移、幅度误差、未解释对比、斜率、$\rho$、$\eta$ 及逐扰动/逐基因相关性 | 第 3.4 节、表 4 与表 5 |
| [`scripts/06_reproduce_from_hf.sh`](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/scripts/06_reproduce_from_hf.sh) | 基于预训练权重的一键纯 CPU 复现流程 | 表 1、表 A2 |

### 在 Python 中直接调用评测指标库

```python
from relay import (
    compute_binary_metrics,
    compute_three_class_metrics,
    compute_profile_decomposition,
    fit_gene_prior,
    paired_bootstrap_perturbqa,
)

# 1) 全局 Macro-F1、支持度加权基因内平衡准确率 WG-BAcc、pgBAcc 与 pgAUROC
metrics = compute_binary_metrics(y_true, de_scores, de_preds, target_genes)

# 2) 连续表达谱正交 MSE 分解
decomp = compute_profile_decomposition(observed_R, predicted_R, train_gene_means=mu_train)
assert decomp["decomposition_residual"] < 1e-12
```

### 运行单元测试

自包含纯 CPU 单元测试覆盖 PerturbQA 与 GeneTAK 推理、SHA-256 篡改与路径穿越防护、`WG-BAcc` 与正交 MSE 分解恒等式、配对自助法以及命令行契约：

```bash
pip install -e ".[dev]"
pytest
```

---

## 输出语义与使用边界

- **`de_score` 与 `dir_score`** 取值区间为 `[-1, 1]`，为校准后的读出打分，**并非**后验概率。
- **联合三分类**：请直接使用 `label` 字段，取值为 `non_de`、`down` 或 `up`，该字段先应用 DE 门控阈值，再判定上下调方向。
- **无知识注释扰动**：若查询扰动在五源知识库中无任何有效特征，模型平滑退回至训练集基因均值，并在 `warnings` 中显式返回 `zero_knowledge_fallback:<PERTURBATION>`。
- **未知读出基因**：超出当前细胞系冻结基因轴的靶基因会抛出明确异常，不静默伪造预测值。
- **严格隔离任务域**：请勿将同细胞 CRISPRi 权重 `perturbqa-samecell-v1` 用于零样本跨细胞 RPE1 评测或小分子化合物预测；化合物任务请使用 `genetak-compounds-v1`。

---

## 仓库目录结构

```text
Cyto.Perturbation/
├── LICENSE                          # Apache License 2.0 源代码协议
├── MODEL_LICENSE.md                 # CC BY-NC 4.0 权重协议与上游数据库归属声明
├── CITATION.cff                     # 标准引用元数据
├── README.md                        # 英文主说明文档
├── README_zh.md                     # 简体中文说明文档
├── pyproject.toml                   # Python 包配置与命令行入口
├── requirements-lock.txt            # 已验证的纯 CPU 参考依赖锁定版本
├── assets/                          # Cyto 标志、机构横幅与论文核心配图
├── .github/workflows/ci.yml         # 纯 CPU 自动化测试工作流
├── src/relay/
│   ├── engine.py                    # 统一纯 CPU 推理引擎
│   ├── hub.py                       # 预训练权重下载与 SHA-256 校验封装
│   ├── metrics.py                   # 论文核心指标、基因先验、配对自助法与正交 MSE 分解
│   └── cli.py                       # 命令行工具入口
├── scripts/                         # 基准划分下载、推理与评测复现脚本
├── tools/                           # 已发布权重的全量数值回归验收工具
└── tests/                           # 自包含纯 CPU 推理单元测试与真实权重契约测试
```

---

## 研发机构

**Cyto.Perturbation / RELAY** 由以下机构联合研发：
- **北京中关村学院**
- **华大研究院**

---

## 许可协议与上游数据致谢

- **源代码**：采用 **[Apache License 2.0](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/LICENSE)** 开源。
- **预训练权重**：采用 **[CC BY-NC 4.0](https://github.com/Cyto-System/Cyto.Perturbation/blob/HEAD/MODEL_LICENSE.md)** 发布于 [`KassdinZheng/Cyto.Perturbation`](https://huggingface.co/KassdinZheng/Cyto.Perturbation)。
- 本仓库**不再分发**任何第三方原始数据集或知识图谱压缩包，上游科学资源包括：
  - **PerturbQA 与五源知识图谱**：Wu et al., 2025，Zenodo DOI [`10.5281/zenodo.14915312`](https://doi.org/10.5281/zenodo.14915312)，整合 GO、Reactome、CORUM、STRING、BioPlex。
  - **CRISPRi Perturb-seq 与效应统计量**：Replogle et al., 2022, *Cell*；Nadig et al., 2025，Figshare DOI [`10.6084/m9.figshare.29498366.v1`](https://doi.org/10.6084/m9.figshare.29498366.v1)。
  - **小分子扰动基准**：Tahoe-100M，Zhang et al., 2025；GeneTAK / VCWorld，Wei et al., 2026；PrimeKG，Chandak et al., 2023。

---

## 引用方式

论文链接：[Transferring Dense Response Contrasts to Distinguish Unseen Perturbations](https://arxiv.org/abs/2611.37414)（[arXiv:2611.37414](https://arxiv.org/abs/2611.37414) · [PDF](https://arxiv.org/pdf/2611.37414)）。

如果 **Cyto.Perturbation / RELAY** 的代码、预训练权重或评测工具对您的研究有所帮助，欢迎引用：

```bibtex
@article{zheng2026transferring,
  title         = {Transferring Dense Response Contrasts to Distinguish Unseen Perturbations},
  author        = {Haoran Zheng and Sheng Yin and Yunlong Bie and Qiuyi Li and Yuan He and Yong Zhang and Yan Gao and Ziqing Deng and Tao Qin and Yuxiang Li and Haiguang Liu and Qijin Yin and Shaoshuai Li},
  journal       = {arXiv preprint arXiv:2611.37414},
  year          = {2026},
  eprint        = {2611.37414},
  archivePrefix = {arXiv},
  primaryClass  = {cs.LG},
  url           = {https://arxiv.org/abs/2611.37414}
}
```
