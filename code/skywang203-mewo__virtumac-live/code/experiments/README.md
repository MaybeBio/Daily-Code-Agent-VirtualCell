# Upstream Training & Ablation Scripts (`experiments/`)

> **Note:** These scripts are modularized from previously executed Colab experiment notebooks and have been verified statically (`py_compile` and AST import checks). They have not been re-run end-to-end in the local environment due to missing training dependencies; please install `requirements_train.txt` before execution.

> **说明：** 本目录脚本系由已执行的实验笔记本模块化整理而成，已完成静态语法（`py_compile`）与跨模块引用核对，但尚未在本地环境完成端到端重跑。实际运行前请先按 `requirements_train.txt` 安装训练依赖。

本目录是 VirtuMac-Live 上游研发/训练流程的**可复现工程化移植**：全部由原始 Colab 笔记本改写为无 Colab 依赖、命令行驱动、注释全英文的 `.py` 脚本，不包含任何 `.ipynb`、原始图片或中间数据表。

This folder is the **reproducible, CLI-driven port** of the upstream research notebooks (segmentation, feature extraction, benchmarking, ablation, live-asset export and the independent paracrine-GAT branch). Everything is plain `.py`; no `.ipynb`, raw images or intermediate tables are shipped here.

---

## 1. 环境 / Environment

```bash
pip install -r experiments/requirements_train.txt
```

`requirements_train.txt` 显式列出训练与评估依赖（`numpy, scipy, scikit-image, opencv-python-headless, Pillow, matplotlib, tifffile, torch, timm, cellpose, scikit-learn, lightgbm, umap-learn, pandas, openpyxl, seaborn`），**不继承**根目录 `requirements.txt`，因此不会把在线演示用的 `gradio` 拖进训练环境。全部脚本支持 `--device auto|cuda|cpu`，纯 CPU 可跑通（耗时更长）。

---

## 2. 数据流顺序 / Pipeline order

```text
segment_2h_6h_patches.py
        │  VirtuMac_Patches_128x128_{2h,6h}.npz + VirtuMac_Metadata_{2h,6h}.csv
        ▼
extract_features_fluonorm.py  (可选并行: extract_features_backbones.py)
        │  Features_{tp}_<backbone>_FluoNorm.npy   (以及 Fluo / Silhouette 特征)
        ▼
benchmark_baselines.py  /  ablation_cross_time.py
        │  VirtuMac_Benchmark_CV_Metrics.csv / VirtuMac_Final_Ablation_CV_Metrics.csv ...
        ▼
export_live_assets.py
        │  model_bundle.npz + gallery_6h.npz + live_config.json
        ▼
build_demo_fovs.py
           demo_fovs.npz  (4 组脱敏 2h 展示视野)
```

### 2.1 `data_prep/segment_2h_6h_patches.py`

* 输入：`--raw-dir` 下 `<timepoint>/<group>/{DAPI,ACTIN}/` 原始 TIFF/PNG。
* 处理：自然排序配对 → 自动识别信号通道与位深（8/16-bit 统一到 0-255）→ 下采样滚球去背景 → Cellpose 双通道整细胞分割 → 去边界残缺细胞 → 每细胞 128×128 去背景切片（荧光纹理 + 纯轮廓）→ 9 维手工形态 + M0 锚定 `MPI = 2.3·Z_e + Z_c`。
* 输出：`VirtuMac_Patches_128x128_{tp}.npz`、`VirtuMac_Metadata_{tp}.csv`、`VirtuMac_Skeleton_2h6h_Morphology_Baseline.xlsx`、`VirtuMac_Skeleton_{tp}_Segmentation_QC.png`。
* 备注：形态学长短轴已改用 `axis_major_length` / `axis_minor_length`（兼容 scikit-image ≥ 0.26 / 2.0 的推荐属性名，旧名 `major_axis_length` / `minor_axis_length` 在 0.26 触发 `FutureWarning`），CSV 列名保持 `major_axis_length` / `minor_axis_length` 以兼容下游表结构。

### 2.2 `data_prep/extract_features_fluonorm.py`

* 输入：`--patches-dir`（上一步的 `.npz`）、可选 `--meta-dir`（打印归一化前后组间亮度对比）。
* 处理：单细胞内部 `[P1, P99] → [10, 255]` 的 FluoNorm 归一化（背景置 0），再用 3 个冻结骨干提特征：`DINOv2 ViT-S/14 (126 px, 384-D)`、`DINOv3 ViT-S/16 (128 px, 384-D)`、`DINOv3 ConvNeXt-S (128 px, 768-D)`。
* 输出：`Features_{tp}_{backbone}_FluoNorm.npy`（6 个矩阵）。

### 2.3 `data_prep/extract_features_backbones.py`（消融用）

* 与 2.2 相同的 3 个骨干，但输入是原始 `patches_fluo` 与 `patches_silhouette`，输出 `Features_{tp}_{backbone}_Fluo.npy` 与 `..._Silhouette.npy`，用于“纹理 vs 纯剪影”对照。

### 2.4 `training/benchmark_baselines.py`

* 输入：`--data-dir` 下的 `VirtuMac_Metadata_{tp}.csv` 与 `Features_{tp}_<suffix>.npy`（7 组特征：手工形态 + 3 骨干 × Fluo/Silhouette）。
* 处理：M0 锚定 robust 缩放 + 正则化 ZCA；M1 vs M2 单细胞 5 折 `StratifiedGroupKFold`（按 `image_id` 分组）；3 个下游头：LinearProbe、LightGBM、单种子 Gated Attention-MIL；M0 与 BLK 视野作为未见组做零样本打分。
* 输出：`VirtuMac_Benchmark_CV_Metrics.csv`、`VirtuMac_Benchmark_FOV_Predictions.csv`、`VirtuMac_2h_MIL_CellAttention.csv`。

### 2.5 `training/ablation_cross_time.py`

* 处理：10 组特征 × 3 个下游 × 2 个时间点的四阶梯消融（手工形态 → 原始 Fluo → FluoNorm → 剪影）；2h ↔ 6h 跨时间零样本迁移；2h `DINOv3 ViTS16 FluoNorm` 的 PCA-30 → UMAP 潜空间轨迹。
* 输出：`VirtuMac_Final_Ablation_CV_Metrics.csv`、`VirtuMac_Final_FOV_Predictions.csv`、`VirtuMac_CrossTime_Transfer_Results.csv`、`VirtuMac_UMAP_DINOv3_ViTS16_FluoNorm.{csv,png}`。

### 2.6 `training/export_live_assets.py`

* 输入：`--data-dir`（metadata + `Features_{2h,6h}_dinov2_vits14_FluoNorm.npy`）、`--patches-dir`（`VirtuMac_Patches_128x128_6h.npz`）、`--anchors-json`（**默认值为脚本按自身位置解析出的 `<repo>/assets/live_config.json`**：`DEFAULT_ANCHORS = REPO_ROOT / "assets" / "live_config.json"`，其中 `REPO_ROOT = Path(__file__).resolve().parents[2]`，与当前工作目录无关；不再硬编码 18h 锚点）。
* 处理：M0 锚定白化（2h/6h）→ 2h 线性探针 + 5 种子（42/102/202/302/402，70 epoch）Gated Attention-MIL → PCA-30 与 2,400 点 UMAP 参考底图（每组最多 600）→ 6h 扰动方向向量 → 1,200 颗 6h 真实细胞检索库（每组 300）。
* 输出（全脱敏）：`model_bundle.npz`（11 个基础数组 + 5 种子 × 12 个 `mil_{i}_*` = 71 个数组，扰动方向键为 `delta_blockade_shift_6h`）、`gallery_6h.npz`（7 个数组）、`live_config.json`（`BLK` 标签 + `blockade_drop_pct` / `blockade_increase_pct` 键）、`VirtuMac_2h_FOV_Candidates.csv`。
* 与在线端对齐：把生成的三个文件复制到仓库 `assets/`（或设置 `VIRTUMAC_ASSETS_DIR`）即可被 `src/config.py` 读取。**注意：`v1.0.0` Release 中的预计算资产为历史键名版本**（`delta_a2a_shift_6h`、分组键 `A2A`、`a2a_*` 锚点键），由 `src/config.py` 的向后兼容层在加载时映射为 `delta_blockade_shift_6h` / `BLK` / `blockade_*`；重新运行本脚本导出的则是**脱敏新键名**（`delta_blockade_shift_6h`、`BLK`、`blockade_drop_pct` / `blockade_increase_pct`），两者在线端均可直接读取。

### 2.7 `demo/build_demo_fovs.py`

* 输入：`--assets-dir`（上一步的 `model_bundle.npz` + `live_config.json`）、`--raw-dir`（4 组各 1 张 2h F-actin + 1 张 DAPI，默认命名 `<group>_actin.tif` / `<group>_dapi.tif`，也可用 `--pairs-json` 显式指定）。
* 处理：Cellpose 分割 → 128×128 FluoNorm 切片 → DINOv2 ViT-S/14 特征 → 纯 NumPy 推理（白化 → 线性探针 → 5 种子 MIL → PCA/k-NN 投影）→ 每组 15 个数组（`{group}_rgb_disp`、`..._top4_attn` 等）。
* 输出：`demo_fovs.npz`、可选 `--qc-png` 四视野质控图。**注意：4 组原始 2h 原图不在本仓库内**，需自备。

### 2.8 辅助脚本

* `data_prep/quantify_18h_if.py`：18h 单通道（ARG1 / iNOS）定量——DAPI 核分割 + Voronoi 胞质外扩 + 0-255 线性定量 + M0 锚定 z-score 与带符号分子得分 + Mann-Whitney（Bonferroni）+ 可选 18h 128×128 切片导出。产出 `VirtuMac_18h_IF_Unified_Results.xlsx`（`SingleCell_Data / FOV_Summary / Group_Summary / Stats_Tests`）。
* `data_prep/fov_quality_control.py`：无监督视野质控（4 项指标的中位数/MAD 修正 z-score，阈值 2.5，单组最多剔除 25%，保护性降级为 `PASS_BORDERLINE`）。
* `common/pairing_qc.py`：配对 / 位深 / 通道体检。
* `common/io_utils.py`：路径、配对、分组标签归一化（`--group-map-json`）、图像与 Excel 读写等公共函数。

---

## 3. 分组标签口径 / Group label policy

* 全仓库只使用四个泛化标签：`M0 (Unactivated Control)`、`M1 (Pro-inflammatory Control)`、`M2 (Anti-inflammatory Polarized)`、`BLK (M2 + Virtual Pathway Blockade)`。
* 所有脚本只使用多组参数 `--groups`（`argparse` 写法为 `nargs="+"`，默认 `list(CANONICAL_GROUPS)` 即全部四组）：完整写法 `--groups M0 M1 M2 BLK`，只跑单组时写 `--groups BLK`（**代码中不存在单数 `--group` 参数**）。带 `--groups` 的脚本为 `common/pairing_qc.py`、`data_prep/segment_2h_6h_patches.py`、`data_prep/quantify_18h_if.py`、`demo/build_demo_fovs.py`；`training/` 与 `paracrine_gat_ot/` 下的脚本直接读取 metadata / 数据表中的 `group` 列（取值须为上述四个规范名）。**不做任何按文件名猜测分组**的逻辑。
* 外部旧表若仍带历史标签，用 `--group-map-json mapping.json` 传入映射，例如 `{"OLD_LABEL_A": "BLK", "OLD_LABEL_B": "M2"}`；未提供映射且标签不在四个规范名内时脚本会直接报错。
* 原始实验名、药物名、菌株/样本前缀与旧组键已从代码、字符串、示例注释与默认参数中彻底移除。

---

## 4. 关键数字（均来自上游运行日志，未做任何重算）/ Key numbers from upstream logs

> 以下数字是原始笔记本**运行日志**中的读数，仅作追溯与核对；重跑结果会因环境、随机种子与硬件差异略有浮动。

* 细胞规模：2h `5,553` 颗、6h `5,916` 颗；特征维度 ViT 骨干 `384`、ConvNeXt 骨干 `768`。
* 18h 切片导出：ARG1 `37,290` 颗、iNOS `27,994` 颗。
* 18h 湿实验锚点（与 `assets/live_config.json` 一致）：ARG1 M0 `1.20` / M1 `1.98` / M2 `110.53` / BLK `14.64`，阻断后下降 `86.8%`（`p = 3.34e-4`）；iNOS M0 `1.04` / M1 `84.56` / M2 `23.04` / BLK `45.56`，阻断后上升 `97.8%`（`p = 0.038`），iNOS 检测 `Z' = 0.758`。
* 2h 基准示例（5 折 OOF，均为 **LinearProbe 线性探针** 单细胞头）：`DINOv2_ViTS14_FluoNorm` 单细胞 AUC `0.996`，`DINOv3_ViTS16_FluoNorm` 单细胞 AUC `0.998`；手工形态（`Handcrafted_Morph`）单细胞 AUC `0.701`。（原始日志中同表另有 `LinearProbe` / `LightGBM` / `AttentionMIL` 三个下游头，此处数值对应 `CellAUC(Lin)` 一列。）
* 4 个 demo 视野细胞数：M0 `235`、M1 `266`、M2 `87`、BLK `286`；线性/MIL 视野概率分别为 `0.275/0.141`、`0.016/0.011`、`0.963/0.989`、`0.374/0.304`。
* 资产规模：`model_bundle.npz` 71 个数组；`gallery_6h.npz` 1,200 颗（每组 300）；UMAP 参考底图 2,400 点（每组最多 600）。
* **旁分泌-GAT 分支**：日志中 Fold 1/5 的单折读数为 `Paracrine_Full Val AUC = 0.8932`、`LR Val AUC = 0.7756`、学得尺度 `λ = 45.1 µm`。**这是第 1 折的单折日志，不是五折均值**；脚本运行时会打印全部 5 折与汇总表。
* **视野质控**：质控前 `77` 个视野、剔除 `15` 个、保留 `62` 个；细胞数 `15,626 → 11,979`。
* **捷径压力测试**：`Intensity_Only AUC = 0.7290`（整视野严格分折下的亮度捷径强度）。

---

## 5. 独立对照分支 `paracrine_gat_ot/`

该分支来自更早的端到端研究稿，与 DINOv2 + MIL 主线**并行保留**，用于展示“空间图 + 最优传输 + 捷径压力测试”的完整对照：

```text
features_and_truth.py → models.py → train_cv_ablation.py
                                  ↘ stress_test.py
```

* `features_and_truth.py`：2h/6h 单细胞表 → 12 维鬼笔环肽骨架特征（M0 锚定 z-score，无 MPI）+ 18h 双通道分子真值（`log1p` 后 M0 锚定 log-z）+ 视野级 5 折空间块（M1/M2 进训练，M0 与 BLK 全程不进训练）+ 稀疏旁分泌图（半径 100 µm，额外 1 维对数局部密度）。输出 `paracrine_dataset.pt`。
* `models.py`：`SparseParacrineGATLayer`（距离指数衰减的可学习长度尺度 λ）、`VelocityFieldNet`（2h → 6h 连续流场，RK4 积分）、`ParacrineFateModel`（18h 双分子头 + 连续命运头）、`MLPBaseline`、非平衡 Sinkhorn OT、1D 精确 OT 损失、监督对比损失。
* `train_cv_ablation.py`：5 折四路消融（完整 / 断边 / MLP / LogisticRegression），输出 `paracrine_cv_results.xlsx` 与 `paracrine_best_model.pt`。
* `stress_test.py`：整视野严格分折下的单特征 AUC、特征子集捷径拆解（Intensity-only / Density-only / 全 13 维 / 纯 10 维）、架构减法消融（GAT+OT 流场 / 仅 GAT / 纯 MLP，可用 `--skip-neural` 跳过）与逐视野辛普森审计；输出 `paracrine_stress_test.xlsx` 与 `paracrine_stress_dashboard.png`。

---

## 6. 已知边界 / Known limitations

* `build_demo_fovs.py` 需要 4 组原始 2h 原图，本仓库不提供；`demo_fovs.npz` 的键名与在线端 `src/config.py` 完全对齐。
* `export_live_assets.py` 的 `--anchors-json` 默认读取仓库 `assets/live_config.json`，因此重新导出前请确保该文件已存在且含 `gt_18h_fov_anchors`（`ARG1` / `INOS` × `M0/M1/M2/BLK` + `blockade_drop_pct` / `blockade_increase_pct`）。
* UMAP 依赖 `umap-learn` 与 `numba`；如安装失败可加 `--skip-umap`（此时 `model_bundle.npz` 不含 `umap_bg_*`，在线端无法投影轨迹）。
* 旁分泌分支的神经消融训练量较大，CPU 上建议先加 `--skip-neural` 只跑捷径审计。

---

## 7. Minimal Ablation & Verification Artifacts (experiments/repro/)

本轮在纯 CPU 环境复核了最小消融；原始全量特征与元数据**不随仓库分发**，仓库仅公开脱敏运行脚本、脱敏日志与预期指标 JSON。输入通过命令行参数以只读方式接入，日志仅记录逻辑标识、字节数与 SHA-256，不包含本机盘符或解释器路径。

### 复核环境与固定设置

* 已复核环境（读取自 `repro/minimal_ablation.log`）：Python `3.13.14`、numpy `2.2.6`、pandas `2.3.3`、scikit-learn `1.10.0`、torch `2.10.0+cpu`，device=`cpu`；固定 `SEED=42`。
* 数据子集与划分：仅 M1 vs. M2 二分类，5 折 `StratifiedGroupKFold(n_splits=5, groups=image_id)`；2h 子集 `n=2,827` 颗细胞 / 25 个视野（M1 7 个视野 1,918 颗；M2 18 个视野 909 颗），6h 子集 `n=4,263` 颗细胞 / 20 个视野（M1 6 个视野 1,685 颗；M2 14 个视野 2,578 颗）。所有 StandardScaler 与分类器均只在训练折拟合。
* 下游头：`LinearProbe_CellToFOVMean`（折内 StandardScaler + 细胞级 LogisticRegression `C=0.05`，视野概率取细胞概率均值；对齐上游 `training/benchmark_baselines.py`，单细胞训练折 N≈2,260）、`MeanPool_LR`（视野内细胞嵌入取均值 → 折内 StandardScaler + LogisticRegression `C=1.0`，即 scikit-learn 默认值；FOV 级训练折 N≈16–20，旧的 `C=0.05` 会在该小样本下严重欠拟合）、`GatedAttentionMIL`（复用 `training/mil.py`，每折 60 epoch，seed=`42+fold`，subbags/FOV=6，bag size=64）。
* 指标：FOV 级 AUROC / F1 / LogLoss / Brier 的 OOF、5 折均值±SD 与 1,000 次分层 FOV Bootstrap 95% CI；第 1 个头另给单细胞 AUROC 的 OOF、5 折均值±SD 与 1,000 次分层 FOV 分组 Bootstrap 95% CI。

### Command → Output Artifact → Expected Key Metrics → Notes

| Command | Output Artifact | Expected Key Metrics | Notes |
| :--- | :--- | :--- | :--- |
| `python experiments/repro/run_minimal_ablation.py --features-zip <path> --fluonorm-dir <path>` | [`repro/run_minimal_ablation.py`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/repro/run_minimal_ablation.py) | CPU 端到端重跑 ~2m47s；2h `2,827` cells/25 FOVs，6h `4,263` cells/20 FOVs；固定 `SEED=42` | CLI 不设任何本机绝对路径默认值；`--features-zip` 指向脱敏特征/元数据 zip，`--fluonorm-dir` 指向已提取的 FluoNorm 目录；可选 `--prior-metrics-dir <path>` 读取既有 CSV 作脱敏对照 |
| `python experiments/repro/run_minimal_ablation.py --features-zip <path> --fluonorm-dir <path>` | [`repro/minimal_ablation.log`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/repro/minimal_ablation.log) | 环境版本、`SEED=42`、输入字节数与 SHA-256、全部逐折/Bootstrap 指标；摘要如 2h Handcrafted 单细胞 AUROC `0.6990`，2h DINOv2 Raw Fluo `0.9971` vs. FluoNorm `0.9967` | 仅写脱敏逻辑标识；不包含原始分组名、原始逐细胞数据或本地路径 |
| `python experiments/repro/run_minimal_ablation.py --features-zip <path> --fluonorm-dir <path>` | [`repro/expected_metrics.json`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/repro/expected_metrics.json) | 机读 `results[]`（8 个时间点×特征块 × 3 个头），以及 `reference_from_prior_csv`（既有消融 60 行 + 跨时间迁移 20 行的去敏核心数值） | 与日志同源生成；表格内所有数字由该 JSON 程序化核对填入 |

说明：命令中的 `<path>` 为通用占位符；运行请在本机自备只读数据路径，仓库不包含原始全量特征与元数据。

### 已有跨时间迁移 CSV 的关键发现

* 现有 `VirtuMac_CrossTime_Transfer_Results.csv`（已脱敏收录于 `repro/expected_metrics.json` 的 `reference_from_prior_csv.cross_time_transfer`）显示：在 2h→6h / 6h→2h 两个方向上，`DINOv2_ViTS14_FluoNorm` 的目标细胞 AUROC 分别为 `0.8150` / `0.9301`，明显高于 `DINOv3_ViTS16_FluoNorm` 的 `0.7392` / `0.7327`。

### 关键对照表（2h / 6h × 4 种特征 × 3 个下游头）

所有数值均从 `repro/expected_metrics.json` 程序化读取；单元格格式为 `OOF [95% bootstrap CI] (5 折 mean±SD)`。

#### 2h 子集（n=2,827 颗细胞 / 25 个视野：M1 7 个、M2 18 个） — FOV 级指标

| Feature | Head | FOV AUROC | FOV LogLoss | FOV Brier | F1 OOF |
| :--- | :--- | :--- | :--- | :--- | :---: |
| Handcrafted_Morph | LinearProbe_CellToFOVMean | 0.9365 [0.7857, 1.0000] (fold 0.9500±0.1118) | 0.5728 [0.5386, 0.6081] (fold 0.5697±0.0355) | 0.1907 [0.1741, 0.2081] (fold 0.1892±0.0173) | 0.9189 |
| Handcrafted_Morph | MeanPool_LR | 0.9603 [0.8728, 1.0000] (fold 0.9750±0.0559) | 0.3279 [0.2237, 0.4354] (fold 0.3240±0.0885) | 0.0985 [0.0560, 0.1430] (fold 0.0976±0.0383) | 0.9091 |
| Handcrafted_Morph | GatedAttentionMIL | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.1948 [0.1095, 0.3072] (fold 0.1904±0.1164) | 0.0513 [0.0181, 0.0975] (fold 0.0497±0.0456) | 0.9714 |
| DINOv2_ViTS14_Fluo | LinearProbe_CellToFOVMean | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0367 [0.0242, 0.0523] (fold 0.0375±0.0225) | 0.0024 [0.0009, 0.0044] (fold 0.0025±0.0028) | 1.0000 |
| DINOv2_ViTS14_Fluo | MeanPool_LR | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0052 [0.0018, 0.0110] (fold 0.0054±0.0054) | 0.0002 [0.0000, 0.0004] (fold 0.0002±0.0003) | 1.0000 |
| DINOv2_ViTS14_Fluo | GatedAttentionMIL | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0193 [0.0126, 0.0301] (fold 0.0204±0.0123) | 0.0008 [0.0002, 0.0020] (fold 0.0010±0.0014) | 1.0000 |
| DINOv2_ViTS14_FluoNorm | LinearProbe_CellToFOVMean | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0438 [0.0285, 0.0704] (fold 0.0439±0.0255) | 0.0040 [0.0010, 0.0096] (fold 0.0040±0.0058) | 1.0000 |
| DINOv2_ViTS14_FluoNorm | MeanPool_LR | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0051 [0.0019, 0.0103] (fold 0.0053±0.0046) | 0.0001 [0.0000, 0.0004] (fold 0.0001±0.0002) | 1.0000 |
| DINOv2_ViTS14_FluoNorm | GatedAttentionMIL | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0183 [0.0126, 0.0270] (fold 0.0189±0.0083) | 0.0006 [0.0002, 0.0014] (fold 0.0007±0.0007) | 1.0000 |
| DINOv3_ViTS16_FluoNorm | LinearProbe_CellToFOVMean | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0447 [0.0293, 0.0669] (fold 0.0459±0.0242) | 0.0036 [0.0013, 0.0079] (fold 0.0038±0.0041) | 1.0000 |
| DINOv3_ViTS16_FluoNorm | MeanPool_LR | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0054 [0.0017, 0.0103] (fold 0.0055±0.0037) | 0.0001 [0.0000, 0.0003] (fold 0.0001±0.0001) | 1.0000 |
| DINOv3_ViTS16_FluoNorm | GatedAttentionMIL | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0284 [0.0138, 0.0544] (fold 0.0287±0.0257) | 0.0034 [0.0002, 0.0095] (fold 0.0034±0.0067) | 1.0000 |

#### 6h 子集（n=4,263 颗细胞 / 20 个视野：M1 6 个、M2 14 个） — FOV 级指标

| Feature | Head | FOV AUROC | FOV LogLoss | FOV Brier | F1 OOF |
| :--- | :--- | :--- | :--- | :--- | :---: |
| Handcrafted_Morph | LinearProbe_CellToFOVMean | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.4951 [0.4643, 0.5269] (fold 0.4951±0.0196) | 0.1532 [0.1388, 0.1682] (fold 0.1532±0.0093) | 1.0000 |
| Handcrafted_Morph | MeanPool_LR | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0762 [0.0318, 0.1358] (fold 0.0762±0.0685) | 0.0140 [0.0028, 0.0322] (fold 0.0140±0.0194) | 1.0000 |
| Handcrafted_Morph | GatedAttentionMIL | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0988 [0.0658, 0.1380] (fold 0.0988±0.0377) | 0.0134 [0.0056, 0.0230] (fold 0.0134±0.0090) | 1.0000 |
| DINOv2_ViTS14_Fluo | LinearProbe_CellToFOVMean | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.1072 [0.0863, 0.1313] (fold 0.1072±0.0315) | 0.0120 [0.0079, 0.0171] (fold 0.0120±0.0068) | 1.0000 |
| DINOv2_ViTS14_Fluo | MeanPool_LR | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0206 [0.0036, 0.0499] (fold 0.0206±0.0288) | 0.0032 [0.0000, 0.0093] (fold 0.0032±0.0067) | 1.0000 |
| DINOv2_ViTS14_Fluo | GatedAttentionMIL | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0186 [0.0164, 0.0210] (fold 0.0186±0.0029) | 0.0004 [0.0003, 0.0005] (fold 0.0004±0.0001) | 1.0000 |
| DINOv2_ViTS14_FluoNorm | LinearProbe_CellToFOVMean | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.2054 [0.1785, 0.2339] (fold 0.2054±0.0092) | 0.0364 [0.0283, 0.0453] (fold 0.0364±0.0027) | 1.0000 |
| DINOv2_ViTS14_FluoNorm | MeanPool_LR | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0496 [0.0043, 0.1261] (fold 0.0496±0.0751) | 0.0143 [0.0001, 0.0414] (fold 0.0143±0.0288) | 0.9630 |
| DINOv2_ViTS14_FluoNorm | GatedAttentionMIL | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0244 [0.0178, 0.0331] (fold 0.0244±0.0105) | 0.0009 [0.0003, 0.0017] (fold 0.0009±0.0008) | 1.0000 |
| DINOv3_ViTS16_FluoNorm | LinearProbe_CellToFOVMean | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.2050 [0.1818, 0.2280] (fold 0.2050±0.0193) | 0.0357 [0.0287, 0.0430] (fold 0.0357±0.0061) | 1.0000 |
| DINOv3_ViTS16_FluoNorm | MeanPool_LR | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0268 [0.0037, 0.0620] (fold 0.0268±0.0322) | 0.0044 [0.0000, 0.0123] (fold 0.0044±0.0080) | 1.0000 |
| DINOv3_ViTS16_FluoNorm | GatedAttentionMIL | 1.0000 [1.0000, 1.0000] (fold 1.0000±0.0000) | 0.0247 [0.0174, 0.0342] (fold 0.0247±0.0104) | 0.0010 [0.0003, 0.0020] (fold 0.0010±0.0010) | 1.0000 |

#### 第 1 个头单细胞 AUROC（LinearProbe_CellToFOVMean）

| Timepoint | Feature | Cell AUROC OOF | Fold Mean±SD | 95% Grouped Bootstrap CI |
| :--- | :--- | :---: | :---: | :---: |
| 2h | Handcrafted_Morph | 0.6990 | 0.7122±0.0873 | [0.6082, 0.7664] |
| 2h | DINOv2_ViTS14_Fluo | 0.9971 | 0.9972±0.0033 | [0.9936, 0.9995] |
| 2h | DINOv2_ViTS14_FluoNorm | 0.9967 | 0.9969±0.0032 | [0.9937, 0.9990] |
| 2h | DINOv3_ViTS16_FluoNorm | 0.9977 | 0.9975±0.0031 | [0.9951, 0.9993] |
| 6h | Handcrafted_Morph | 0.7727 | 0.7755±0.0212 | [0.7457, 0.8063] |
| 6h | DINOv2_ViTS14_Fluo | 0.9836 | 0.9855±0.0062 | [0.9771, 0.9898] |
| 6h | DINOv2_ViTS14_FluoNorm | 0.9405 | 0.9432±0.0115 | [0.9254, 0.9549] |
| 6h | DINOv3_ViTS16_FluoNorm | 0.9405 | 0.9439±0.0087 | [0.9269, 0.9541] |

### MeanPool_LR (C=1.0) vs. GatedAttentionMIL 对比结论

* **2h DINO 特征**（`DINOv2_ViTS14_Fluo`、`DINOv2_ViTS14_FluoNorm`、`DINOv3_ViTS16_FluoNorm`）：`MeanPool_LR (C=1.0)` 与 `GatedAttentionMIL` 的 FOV AUROC（`1.0000`）与 F1（`1.0000`）均达到饱和；`MeanPool_LR (C=1.0)` 在 2h 上 LogLoss 更低（`DINOv2_ViTS14_FluoNorm` `0.0051` vs. `0.0183`；`DINOv2_ViTS14_Fluo` `0.0052` vs. `0.0193`；`DINOv3_ViTS16_FluoNorm` `0.0054` vs. `0.0284`），Brier 也更低（`0.0001–0.0002` vs. `0.0006–0.0034`）。
* **GatedAttentionMIL 更稳的两处**：2h 手工形态（FOV AUROC `1.0000` vs. `0.9603`、F1 `0.9714` vs. `0.9091`、LogLoss `0.1948` vs. `0.3279`）与 6h `DINOv2_ViTS14_FluoNorm`（F1 `1.0000` vs. `0.9630`、LogLoss `0.0244` vs. `0.0496`、Brier `0.0009` vs. `0.0143`）。更重要的是 MIL 能给出单细胞注意力权重（pioneer cells），这是均值池化不具备的可解释能力。
* **正则敏感性**：`C=10.0` 的 `MeanPool_LR` 临时抽查未改变上述大方向（2h 手工形态 AUROC `0.9921`、LogLoss `0.1430`；6h `DINOv2_ViTS14_FluoNorm` 的 F1 升至 `1.0000`、LogLoss `0.0218`），说明在 20–25 张视野上不同正则强度主要影响概率锐度。
* **小样本提醒**：M1 仅 6–7 张视野，FOV AUROC 易饱和，LogLoss/Brier 仅作辅助参考，不作模型优劣的单一判据。

### 部署资产划分透明性说明

* `export_live_assets.py` 导出的部署版 `clf_2h`（2h LinearProbe）与 5 种子 GatedAttentionMIL 均拟合于**全量 2h `M1 + M2`**（无留出折或视野排除规则），因此内置 `demo_fovs.npz` 中的 `M1`/`M2` 演示视野属于**训练集内参考**，并非留出测试集。
* `M0` 与 `BLK` 对监督分类头全程未见（不进入 `clf_2h` 与 MIL 的标签训练），但参与无监督预处理与投影：`M0` 用于 M0-anchored robust scaling / ZCA 白化锚定（`fit_m0_sphering`），四组共同拟合 PCA 与 UMAP 参考底图，6h `M2` 与 `BLK` 的均值差用于计算 `delta_blockade_shift_6h`。

### 方法学备注

1. 本次统一使用折内 StandardScaler（仅在训练折拟合），因此与历史 CSV 使用的 M0 锚定 robust scaling/ZCA 存在轻微数值差异，例如 2h Handcrafted 单细胞 AUROC 为 `0.6990`（本次）vs. `0.7015`（历史 CSV）；两种口径趋势一致。
2. 视野总数较少（M1 仅 6–7 个视野），FOV AUROC 易饱和（多数组合达到 `1.0000`）；单细胞 `LinearProbe` 用 `C=0.05`（N≈2,260），FOV 级 `MeanPool_LR` 用 scikit-learn 默认 `C=1.0`（N≈16–20），且 60-epoch MIL 输出的概率锐度不同，故 LogLoss/Brier 仅作辅助参考，不作模型优劣的单一判据；`C=10.0` 抽查未改变结论方向（见上）。
3. NumPy 2.x 下 `experiments/training/mil.py` 的 `build_bags` 中字符串比较返回 Python `bool`、没有 `.astype(...)` 方法；`repro/run_minimal_ablation.py` 通过轻量标签包装层解决了该兼容 quirk，未修改 `mil.py`。
