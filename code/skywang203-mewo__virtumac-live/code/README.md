# VirtuMac-Live: 2h-to-18h Macrophage Morphogenetic & Virtual Pathway Blockade Simulator

[![Live Demo - ModelScope](https://img.shields.io/badge/Live%20Demo-ModelScope%20Studio-624AFF?style=for-the-badge)](https://modelscope.cn/studios/skywang5950/VirtuMac-Live)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB?style=for-the-badge&logo=python&logoColor=white)](https://www.python.org/)
[![Gradio 5](https://img.shields.io/badge/UI-Gradio%205-F97316?style=for-the-badge)](https://gradio.app/)
[![License: MIT](https://img.shields.io/badge/License-MIT-22C55E?style=for-the-badge)](LICENSE)

<!-- Uncomment after adding visuals to docs/ -->
<!-- ![Architecture Overview](https://github.com/skywang203-mewo/virtumac-live/raw/HEAD/docs/architecture.png) -->
![Interactive Simulator UI](https://github.com/skywang203-mewo/virtumac-live/raw/HEAD/docs/ui_preview.png)

[English](#english) | [中文说明](#中文说明)

---

<a id="english"></a>

## English

**VirtuMac-Live** is a modular computational bioimaging and virtual-cell simulation research prototype and interactive demo that predicts **18-hour macrophage polarization fates** (anti-inflammatory M2 `ARG-1` vs. pro-inflammatory M1 `iNOS`) directly from **2-hour early F-actin cytoskeletal morphology** using **DINOv2 (FluoNorm) + 5-seed Gated Attention-MIL**, identifies the first-responding **"pioneer cells"**, and lets users explore phenotypic reversal in real time with an *in-silico* Virtual Pathway Blockade slider.

### Core Pipeline & Anti-Shortcut Engineering

Fluorescence microscopy datasets frequently suffer from exposure drift and batch effects that allow deep vision models to exploit global brightness shortcuts. VirtuMac-Live enforces strict domain-specific safeguards throughout its inference pipeline:

- **Anti-shortcut preprocessing:** single-cell rolling-ball background subtraction + neighbor masking + FluoNorm (per-cell P1–P99 intensity normalization) isolates target cell signal and mitigates global exposure shortcuts.
- **Unified blind inference:** the 4 built-in desensitized test FOVs (M0 / M1 / M2 / BLK) and newly uploaded images share exactly the same latent-space inference engine, with no hard-coded group-label shortcuts.
- **Lightweight CPU-first deployment:** all core inference weights and manifold backdrops are exported as pure NumPy assets (about 9.77 MB in total, about 9.3 MiB), which — together with startup-prerendered backdrops and OpenCV compositing — deliver a smooth ~150–300 ms drag response on an ordinary 2-core CPU.
- **Non-generative visualization:** instead of black-box generative diffusion models, it pairs model-probability-driven biomechanical elastic deformation with latent-space retrieval from 1,200 real 6h cells, keeping the display intuitive and scientifically rigorous.

```text
2h F-actin (+ optional DAPI) Microscopy FOV
   │
   ├── 1. Background Subtraction & Instance Segmentation (src/preprocessing.py)
   │      Rolling-ball background removal + neighbor masking -> isolates target cell signal
   │
   ├── 2. Single-Cell FluoNorm Normalization (128x128)
   │      Per-cell P1-P99 intensity normalization -> mitigates global exposure shortcuts
   │
   ├── 3. Frozen Foundation Model + M0-Anchored ZCA Whitening (src/inference.py)
   │      DINOv2 ViT-S/14 (384-D) aligned to unactivated M0 control baseline
   │
   ├── 4. Unified Blind Inference (src/inference.py & src/kinetics.py)
   │      ├── Cell-Level Linear Probe      -> Single-cell P(M2) score
   │      ├── 5-Seed Gated Attention-MIL   -> FOV fate + Top-4 "Pioneer Cell" attention weights
   │      └── Soft UMAP Latent Posterior   -> Unified blind estimation for demo & custom uploads
   │
   └── 5. Decoupled Non-Generative Visualization (src/morph_engine.py & src/visualization.py)
          ├── Biomechanical Elastic Morphing       (OpenCV cv2.remap driven by model predictions)
          ├── Real 6h Latent Nearest-Neighbor      (Retrieved from 1,200 real 6h cells, no GAN-generated pixels)
          └── 18h-Anchored Kinetics & UMAP Compass (Anchored to wet-lab 18h IF ground-truth stats)
```

### Benchmark Snapshot & Prototype Scope

**2h single-cell benchmark, M1 vs. M2 — 2h M1 vs. M2 subset: 2,827 cells / 25 FOVs (of 5,553 total across 4 groups); 5-fold field-grouped OOF; LinearProbe = logistic-regression linear probe; metric = single-cell AUROC:**

| Feature Pipeline | Input | Single-Cell AUROC |
| :--- | :--- | :---: |
| Handcrafted morphology | Handcrafted shape features | 0.701 |
| DINOv2 ViT-S/14 (Raw Fluo) | Per-cell raw Fluo patches (fold-wise StandardScaler rerun) | 0.9971 |
| DINOv2 ViT-S/14 (FluoNorm) | Per-cell FluoNorm patches | 0.996 |
| DINOv3 ViT-S/16 (FluoNorm) | Per-cell FluoNorm patches | 0.998 |

*Fold-wise StandardScaler rerun (2h M1 vs. M2 subset: 2,827 cells / 25 FOVs): DINOv2 Raw Fluo 0.9971 vs. FluoNorm 0.9967; at 6h the trade-off reverses (Raw Fluo 0.9836 vs. FluoNorm 0.9405). On cross-time transfer DINOv2 leads DINOv3: 0.8150 / 0.9301 vs. 0.7392 / 0.7327 (2h→6h / 6h→2h).*

**Built-in demo FOVs (desensitized 2h fields; P(M2) from the shipped model bundle):**

| Built-In Demo FOV (cell count) | Linear Probe P(M2) | 5-Seed MIL P(M2) | Split Role |
| :--- | :---: | :---: | :--- |
| M0 (235) | 0.275 | 0.141 | Unseen by classifiers (whitening/UMAP ref) |
| M1 (266) | 0.016 | 0.011 | In-sample pro-inflammatory ref |
| M2 (87) | 0.963 | 0.989 | In-sample anti-inflammatory ref |
| BLK (286) | 0.374 | 0.304 | Unseen by classifiers (UMAP/shift ref) |

> **Scope note:** Values above are historical upstream log readings (5-fold out-of-fold single-cell AUROC; LinearProbe head), and the built-in demo FOVs are illustrative samples from the desensitized 2h cohort rather than a held-out test set. This project is a research prototype and interactive demo, not a clinical or diagnostic tool. In the fold-wise rerun (2h: 2,827 cells / 25 FOVs — 7 M1, 18 M2; 6h: 4,263 cells / 20 FOVs — 6 M1, 14 M2), the single-cell `LinearProbe` uses C=0.05 (N≈2,260 cells per training fold, matching upstream `benchmark_baselines.py`), whereas FOV-level `MeanPool_LR` uses the scikit-learn default C=1.0 (N≈16–20 FOVs; C=0.05 severely underfits this small sample). On 2h DINO features, `MeanPool_LR` (C=1.0) and `GatedAttentionMIL` both saturate at FOV AUROC 1.0000 and F1 1.0000, and `MeanPool_LR` has lower 2h LogLoss (0.0051 vs. 0.0183 on DINOv2 FluoNorm; 0.0052 vs. 0.0193 on DINOv2 Fluo; 0.0054 vs. 0.0284 on DINOv3 FluoNorm). `GatedAttentionMIL` is steadier on 2h handcrafted morphology (FOV AUROC 1.0000 vs. 0.9603; F1 0.9714 vs. 0.9091) and 6h DINOv2 FluoNorm (F1 1.0000 vs. 0.9630; LogLoss 0.0244 vs. 0.0496), and—more importantly—provides single-cell attention weights (pioneer cells) that mean pooling lacks. With only 6–7 M1 fields, FOV AUROC saturates easily, and a C=10.0 sensitivity check did not change these directions (6h FluoNorm `MeanPool_LR` F1 rose to 1.0000; on 20–25 FOVs, regularization strength mainly affects probability sharpness), so LogLoss/Brier are supporting diagnostics only. Deployment-asset provenance: the shipped `clf_2h` and 5-seed MIL were fitted on all 2h M1 + M2 (so built-in M1/M2 demo fields are in-sample references, not held-out); M0 and BLK are unseen by classifiers but enter unsupervised preprocessing/projection (M0 anchors whitening; all four groups fit PCA/UMAP; the 6h M2–BLK mean difference defines `delta_blockade_shift_6h`). See [`experiments/README.md`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/README.md) and the desensitized log and expected metrics under [`experiments/repro/`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/repro) ([`minimal_ablation.log`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/repro/minimal_ablation.log), [`expected_metrics.json`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/repro/expected_metrics.json)).

### 18h Wet-Lab Statistical Anchors

The continuous kinetic trajectories (2h → 18h) and virtual blockade readouts are anchored to desensitized 18-hour immunofluorescence ground-truth statistics stored in `assets/live_config.json`:

| Phenotype Group | 18h ARG-1 (Mean ± SD) | 18h iNOS (Mean ± SD) | Key Perturbation Readout |
| :--- | :---: | :---: | :--- |
| **M0** (Unactivated Control) | 1.20 ± 1.07 | 1.04 ± 0.65 | Baseline resting state |
| **M1** (Pro-inflammatory Control) | 1.98 ± 1.09 | 84.56 ± 6.13 | Assay *Z*′ = 0.758 (iNOS, M1 vs. M0) |
| **M2** (Anti-inflammatory Polarized) | 110.53 ± 26.80 | 23.04 ± 7.91 | Spindle-like cytoskeletal elongation |
| **BLK** (M2 + Virtual Pathway Blockade) | 14.64 ± 3.51 | 45.56 ± 13.70 | vs. M2: ARG-1 **-86.8%** (*p* = 0.000334); iNOS **+97.8%** (*p* = 0.038) |

### Repository Structure

```text
virtumac-live/
├── app.py                        # Gradio UI assembly & CLI entry point
├── requirements.txt              # Runtime Python dependencies
├── LICENSE                       # MIT License
├── README.md                     # Bilingual project documentation
├── docs/                         # Architecture diagrams & UI screenshots
├── assets/
│   └── live_config.json          # Backbone config & 18h wet-lab statistical anchors
│   # Hosted on GitHub Releases (fetched via scripts/download_assets.py):
│   # ├── model_bundle.npz        (1.43 MB) ZCA whitening, linear probe, 5-seed MIL & UMAP
│   # ├── gallery_6h.npz          (4.47 MB) 1,200 real 6h FluoNorm patches & embeddings
│   # └── demo_fovs.npz           (3.87 MB) 4 desensitized 2h test FOVs (M0, M1, M2, BLK)
├── experiments/                  # Upstream training, ablation & asset-export CLI scripts
│   └── README.md                 # Pipeline order, CLI parameters & key log numbers
├── scripts/
│   └── download_assets.py        # Stdlib-only asset fetcher with SHA-256 check & local skip
└── src/
    ├── __init__.py
    ├── config.py                 # Relative path resolution & asset container
    ├── preprocessing.py          # Microscopy I/O, rolling-ball BG, watershed & FluoNorm
    ├── inference.py              # Lazy DINOv2 extractor & pure-NumPy Attention-MIL kernel
    ├── kinetics.py               # Blind latent posterior, kinetics & Virtual Pathway Blockade
    ├── morph_engine.py           # Biomechanical elastic cell deformation engine
    └── visualization.py          # Fast OpenCV FOV, 4x pioneer strip & dashboard rendering
```

### Prebuilt Release Assets

Binary weight bundles and desensitized demo archives are hosted under **GitHub Releases** (excluded from Git history to keep the repository lightweight):

| Asset File | Size | Description |
| :--- | :---: | :--- |
| `model_bundle.npz` | 1.43 MB | M0-anchored ZCA whitening matrix, linear probe, 5-seed MIL weights, PCA/UMAP manifold |
| `gallery_6h.npz` | 4.47 MB | 1,200 desensitized real 6h FluoNorm cell patches & L2-normalized DINOv2 embeddings |
| `demo_fovs.npz` | 3.87 MB | 4 desensitized 2h demonstration FOVs with masks and pre-extracted features |

Alternatively, download the three `.npz` files manually from the [Releases](https://github.com/skywang203-mewo/virtumac-live/releases) page and place them into `assets/`. You can also override the asset directory via the `VIRTUMAC_ASSETS_DIR` environment variable.

Sizes above are measured in decimal MB (10^6 bytes); the three archives total 9.77 MB (about 9.3 MiB).

### Quick Start

```bash
# 1. Clone the repository
git clone https://github.com/skywang203-mewo/virtumac-live.git
cd virtumac-live

# 2. Install dependencies
pip install -r requirements.txt

# 3. Download prebuilt .npz inference bundles from GitHub Releases into assets/
python scripts/download_assets.py --repo skywang203-mewo/virtumac-live --tag v1.0.0

# 4. Launch the interactive web app
python app.py
```

Open `http://127.0.0.1:7860` in your browser.

> **Note:** Built-in test FOVs run instantaneously in pure NumPy. Uploading a custom 2h image triggers a one-time ~85 MB download of `vit_small_patch14_dinov2.lvd142m` via `timm`.

> **Tip:** To display the architecture diagram in this README, place `architecture.png` into `docs/` and uncomment the corresponding image tag.

### Scientific Scope & Transparency

To maintain scientific rigor, VirtuMac-Live explicitly decouples neural inference from parametric rendering:

1. **Inference vs. Rendering:** Single-cell P(M2) scores, 5-seed MIL scores, pioneer attention weights, and UMAP projections are genuine neural outputs. The live 2h -> 18h cytoskeletal deformation canvas is an interpretable model-driven elastic warp (`cv2.remap`), deliberately avoiding generative diffusion models that risk biological hallucinations.
2. **Temporal Interpolation:** Intermediate trajectories between 2h and 18h use parametric Hill kinetics anchored to discrete 18h wet-lab immunofluorescence statistics rather than hourly live-cell fluorescence recordings.
3. **CPU Segmentation Trade-off:** Built-in demo FOVs were segmented offline with Cellpose; custom web uploads use an Otsu + nuclear-seeded watershed pipeline for fast CPU turnaround. Out-of-distribution magnifications or dense clumps may reduce segmentation accuracy.
4. **Data Desensitization:** All bundled assets, keys, and group labels (M0, M1, M2, BLK) are fully anonymized for research and engineering demonstration.

### Upstream Training & Ablation Scripts (experiments/)

Upstream data preparation, feature extraction, benchmarking, ablation and live-asset export scripts live in `experiments/` (pure `.py`, CLI-driven, Colab-free, English comments). The full pipeline is `segment_2h_6h_patches.py -> extract_features_fluonorm.py -> benchmark_baselines.py / ablation_cross_time.py -> export_live_assets.py -> build_demo_fovs.py`; the folder also includes 18h single-channel quantification, FOV quality control, and an independent spatial-graph + optimal-transport control branch in `experiments/paracrine_gat_ot/`. Training dependencies are listed in `experiments/requirements_train.txt`. See [`experiments/README.md`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/README.md) for the pipeline order, CLI parameters, key log numbers and the paracrine-GAT branch.

### Data Availability & License

This repository provides the complete modular inference pipeline, desensitized demonstration FOVs, and precomputed lightweight model artifacts for reproducible technical evaluation. Raw full-resolution microscopy datasets and proprietary experimental materials are withheld pending publication.

Released under the [MIT License](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/LICENSE).

---

<a id="中文说明"></a>

## 中文说明

**VirtuMac-Live** 是面向计算生物成像与虚拟细胞交互仿真的研究原型与交互演示。系统输入 **2 小时** 早期 F-actin 细胞骨架荧光图像，通过 **DINOv2 (FluoNorm) + 5 种子门控注意力多示例学习（Gated Attention-MIL）** 预测 **18 小时** 巨噬细胞极化终局（抗炎 M2 `ARG-1` vs. 促炎 M1 `iNOS`）、定位率先响应的“先锋细胞”，并支持通过 **虚拟通路阻断（*in-silico* Virtual Pathway Blockade）** 滑块实时观察细胞形态回缩与表型逆转。

### 核心流程与防捷径工程

荧光显微数据集常存在曝光漂移与批次效应，使深度视觉模型有机会利用全局亮度捷径。VirtuMac-Live 在整条推理链路上内置了严格的领域约束：

- **防捷径预处理**：单细胞滚球去背景 + 邻居掩码清零 + FluoNorm（单细胞 P1–P99 独立强度归一化），隔离目标细胞信号并抑制视觉模型利用全局曝光亮度作弊的通道。
- **统一盲测推理**：内置 4 组脱敏测试视野（M0 / M1 / M2 / BLK）与用户上传的新图像共用完全相同的潜空间推理引擎，不存在任何组别标签硬编码捷径。
- **轻量化 CPU 优先部署**：核心推理权重与流形底图全部导出为纯 NumPy 资产（合计约 9.77 MB，约 9.3 MiB），配合启动预渲染底图与 OpenCV 合成，在普通 2 核 CPU 上即可实现约 150–300 ms 的流畅拖拽响应。
- **非生成式可视化设计**：放弃黑盒生成式扩散模型，采用“模型概率驱动的生物力学弹性形变 + 1,200 颗真实 6h 细胞潜空间检索”双轨呈现，兼顾直观性与科研严谨度。

```text
2h F-actin（+ 可选 DAPI）显微视野
   │
   ├── 1. 去背景与实例分割（src/preprocessing.py）
   │      滚球去背景 + 邻居掩码清零 -> 隔离目标细胞信号
   │
   ├── 2. 单细胞 FluoNorm 归一化（128x128）
   │      单细胞 P1-P99 强度归一化 -> 抑制全局曝光捷径
   │
   ├── 3. 冻结基础模型 + M0 锚定 ZCA 白化（src/inference.py）
   │      DINOv2 ViT-S/14（384 维）对齐未激活 M0 对照基线
   │
   ├── 4. 统一盲测推理（src/inference.py 与 src/kinetics.py）
   │      ├── 细胞级线性探针       -> 单细胞 P(M2) 打分
   │      ├── 5 种子门控注意力 MIL -> 视野终局 + Top-4“先锋细胞”注意力权重
   │      └── 软 UMAP 潜空间后验   -> 内置演示与自定义上传共用统一盲测估计
   │
   └── 5. 解耦的非生成式可视化（src/morph_engine.py 与 src/visualization.py）
          ├── 生物力学弹性形变        （OpenCV cv2.remap，由模型预测驱动）
          ├── 真实 6h 潜空间最近邻    （从 1,200 颗真实 6h 细胞检索，无 GAN 生成像素）
          └── 18h 锚定动力学与 UMAP 罗盘（锚定湿实验 18h 免疫荧光真值统计）
```

### 基准结果速览与原型定位

**2h 单细胞基准，M1 vs. M2 —— 2h M1 vs. M2 子集：2,827 颗细胞 / 25 个视野（全四组共 5,553 颗）；按视野分组 5 折 OOF；LinearProbe 为逻辑回归线性探针；指标为单细胞 AUROC：**

| 特征方案 | 输入 | 单细胞 AUROC |
| :--- | :--- | :---: |
| 手工形态 | 手工形态特征 | 0.701 |
| DINOv2 ViT-S/14 (Raw Fluo) | 单细胞原始 Fluo 切片（折内 StandardScaler 复跑） | 0.9971 |
| DINOv2 ViT-S/14 (FluoNorm) | 单细胞 FluoNorm 切片 | 0.996 |
| DINOv3 ViT-S/16 (FluoNorm) | 单细胞 FluoNorm 切片 | 0.998 |

*折内 StandardScaler 复跑（2h M1 vs. M2 子集：2,827 颗细胞 / 25 个视野）：DINOv2 Raw Fluo 0.9971 vs. FluoNorm 0.9967；到 6h 权衡反转（Raw Fluo 0.9836 vs. FluoNorm 0.9405）。跨时间迁移中 DINOv2 领先 DINOv3：0.8150 / 0.9301 vs. 0.7392 / 0.7327（2h→6h / 6h→2h）。*

**内置演示视野（脱敏 2h 视野；P(M2) 由随仓库发布的模型资产计算）：**

| 内置演示视野（细胞数） | Linear Probe P(M2) | 5 种子 MIL P(M2) | 划分角色 |
| :--- | :---: | :---: | :--- |
| M0（235） | 0.275 | 0.141 | 分类头未见（白化/UMAP参考） |
| M1（266） | 0.016 | 0.011 | 训练集内促炎参考 |
| M2（87） | 0.963 | 0.989 | 训练集内抗炎参考 |
| BLK（286） | 0.374 | 0.304 | 分类头未见（UMAP/偏移参考） |

> **定位说明：** 上述历史数值为上游日志读数（按视野分组 5 折 OOF 的单细胞 AUROC；LinearProbe 头），内置演示视野为脱敏 2h 队列中的示例样本，并非留出测试集。本项目为研究原型与交互演示，不用于临床或诊断。折内复跑中（2h：2,827 颗细胞 / 25 个视野——M1 7 个、M2 18 个；6h：4,263 颗细胞 / 20 个视野——M1 6 个、M2 14 个），单细胞 `LinearProbe` 用 C=0.05（每训练折 N≈2,260 颗细胞，对齐上游 `benchmark_baselines.py`），FOV 级 `MeanPool_LR` 用 scikit-learn 默认 C=1.0（N≈16–20 张视野；C=0.05 在该小样本下会严重欠拟合）。在 2h DINO 特征上，`MeanPool_LR`（C=1.0）与 `GatedAttentionMIL` 的 FOV AUROC 与 F1 均饱和于 1.0000，且 `MeanPool_LR` 的 2h LogLoss 更低（DINOv2 FluoNorm 0.0051 vs. 0.0183；DINOv2 Fluo 0.0052 vs. 0.0193；DINOv3 FluoNorm 0.0054 vs. 0.0284）。`GatedAttentionMIL` 在 2h 手工形态（FOV AUROC 1.0000 vs. 0.9603；F1 0.9714 vs. 0.9091）与 6h DINOv2 FluoNorm（F1 1.0000 vs. 0.9630；LogLoss 0.0244 vs. 0.0496）上更稳，更重要的是能提供单细胞注意力权重（pioneer cells），这是均值池化不具备的可解释能力。由于 M1 视野仅 6–7 个，FOV AUROC 易饱和；C=10.0 敏感性抽查未改变上述方向（6h FluoNorm 的 `MeanPool_LR` F1 可升至 1.0000，说明 20–25 张视野上不同正则强度主要影响概率锐度），故 LogLoss/Brier 仅作辅助参考。部署资产口径：随仓库发布的 `clf_2h` 与 5 种子 MIL 拟合于全量 2h M1 + M2（内置 M1/M2 演示视野属训练集内参考，并非留出）；M0 与 BLK 对监督分类头全程未见，但参与无监督预处理/投影（M0 用于白化锚定，四组共同拟合 PCA/UMAP，6h M2–BLK 均值差用于计算 `delta_blockade_shift_6h`）。完整口径见 [`experiments/README.md`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/README.md) 及 [`experiments/repro/`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/repro) 下的脱敏日志 [`minimal_ablation.log`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/repro/minimal_ablation.log) 与 [`expected_metrics.json`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/repro/expected_metrics.json)。

### 18h 湿实验统计锚点

连续动力学轨迹（2h → 18h）与虚拟阻断读数均锚定 `assets/live_config.json` 中保存的脱敏 18 小时免疫荧光真值统计：

| 表型组别 | 18h ARG-1（均值 ± SD） | 18h iNOS（均值 ± SD） | 关键扰动读数 |
| :--- | :---: | :---: | :--- |
| **M0**（未激活对照） | 1.20 ± 1.07 | 1.04 ± 0.65 | 静息基线状态 |
| **M1**（促炎对照） | 1.98 ± 1.09 | 84.56 ± 6.13 | 检测体系 *Z*′ = 0.758（iNOS，M1 vs. M0） |
| **M2**（抗炎极化） | 110.53 ± 26.80 | 23.04 ± 7.91 | 纺锤样细胞骨架伸长 |
| **BLK**（M2 + 虚拟通路阻断） | 14.64 ± 3.51 | 45.56 ± 13.70 | 相对 M2：ARG-1 **-86.8%**（*p* = 0.000334）；iNOS **+97.8%**（*p* = 0.038） |

### 仓库目录结构

```text
virtumac-live/
├── app.py                        # Gradio 界面组装与命令行入口
├── requirements.txt              # 运行期 Python 依赖
├── LICENSE                       # MIT 开源协议
├── README.md                     # 中英双语项目文档
├── docs/                         # 架构图与界面截图
├── assets/
│   └── live_config.json          # 骨干网络配置与 18h 湿实验统计锚点
│   # 托管于 GitHub Releases（由 scripts/download_assets.py 下载）：
│   # ├── model_bundle.npz        (1.43 MB) ZCA 白化、线性探针、5 种子 MIL 与 UMAP
│   # ├── gallery_6h.npz          (4.47 MB) 1,200 颗真实 6h FluoNorm 细胞切片与嵌入
│   # └── demo_fovs.npz           (3.87 MB) 4 组脱敏 2h 测试视野（M0、M1、M2、BLK）
├── experiments/                  # 上游训练、消融与资产导出 CLI 脚本
│   └── README.md                 # 流程顺序、CLI 参数与关键日志读数
├── scripts/
│   └── download_assets.py        # 纯标准库资产下载器（SHA-256 校验与本地跳过）
└── src/
    ├── __init__.py
    ├── config.py                 # 相对路径解析与资产容器
    ├── preprocessing.py          # 显微图像读写、滚球去背景、分水岭与 FluoNorm
    ├── inference.py              # 懒加载 DINOv2 特征提取器与纯 NumPy 注意力 MIL 内核
    ├── kinetics.py               # 盲测潜空间后验、动力学与虚拟通路阻断
    ├── morph_engine.py           # 生物力学弹性细胞形变引擎
    └── visualization.py          # 快速 OpenCV 视野、4x 先锋细胞条带与仪表盘渲染
```

### 预计算 Release 资产

二进制权重包与脱敏演示归档托管在 **GitHub Releases**（不进入 Git 历史，以保持仓库轻量）：

| 资产文件 | 大小 | 说明 |
| :--- | :---: | :--- |
| `model_bundle.npz` | 1.43 MB | M0 锚定 ZCA 白化矩阵、线性探针、5 种子 MIL 权重、PCA/UMAP 流形 |
| `gallery_6h.npz` | 4.47 MB | 1,200 颗脱敏真实 6h FluoNorm 细胞切片与 L2 归一化 DINOv2 嵌入 |
| `demo_fovs.npz` | 3.87 MB | 4 组脱敏 2h 演示视野（含掩码与预提取特征） |

也可以从 [Releases](https://github.com/skywang203-mewo/virtumac-live/releases) 页面手动下载三个 `.npz` 文件并放入 `assets/`；也可通过 `VIRTUMAC_ASSETS_DIR` 环境变量覆盖资产目录。

表内大小为十进制 MB（10^6 字节）实测值，三个归档合计 9.77 MB（约 9.3 MiB）。

### 本地快速运行

```bash
# 1. 克隆仓库
git clone https://github.com/skywang203-mewo/virtumac-live.git
cd virtumac-live

# 2. 安装依赖（国内环境可选加清华镜像源 -i https://pypi.tuna.tsinghua.edu.cn/simple）
pip install -r requirements.txt

# 3. 从 GitHub Releases 自动下载并校验 .npz 资产（若本地 assets/ 已有对应文件则自动跳过）
python scripts/download_assets.py --repo skywang203-mewo/virtumac-live --tag v1.0.0

# 4. 启动交互式网页模拟器
python app.py
```

启动后在浏览器访问 `http://127.0.0.1:7860` 即可体验。

> **提示**：内置测试视野在纯 NumPy 下即时运行；上传自定义 2h 图像时，首次会通过 `timm` 下载约 85 MB 的 `vit_small_patch14_dinov2.lvd142m` 权重。

> **提示**：如需在 README.md 展示架构图，只需将 `architecture.png` 放入 `docs/` 目录并取消对应图片标签的注释即可。

### 科学边界与透明性说明

为保持科研严谨性，VirtuMac-Live 明确将神经网络推理与参数化渲染解耦：

1. **推理与渲染分离：** 单细胞 P(M2) 打分、5 种子 MIL 打分、先锋细胞注意力权重与 UMAP 投影均为真实神经网络输出；2h → 18h 的实时细胞骨架形变画布是基于模型预测驱动的可解释弹性形变（`cv2.remap`），有意避免生成式扩散模型带来的生物学幻觉风险。
2. **时间插值：** 2h 至 18h 的中间轨迹采用参数化 Hill 动力学，锚定离散的 18h 湿实验免疫荧光统计，而非逐小时活细胞荧光记录。
3. **CPU 分割权衡：** 内置演示视野为 Cellpose 离线分割结果；用户上传的自定义图像采用 Otsu + 核种子分水岭管线以获得更快的 CPU 响应。分布外放大倍数或密集粘连细胞可能降低分割精度。
4. **数据脱敏：** 所有随仓库分发的资产、键名与分组标签（M0、M1、M2、BLK）均已完成匿名脱敏，仅用于科研与工程演示。

### 上游训练与消融脚本（experiments/）

上游数据制备、特征提取、基准评估、消融与在线资产导出脚本已整理至 `experiments/`（全部为 `.py`、命令行驱动、无 Colab 依赖、注释英文）。完整数据流为 `segment_2h_6h_patches.py → extract_features_fluonorm.py → benchmark_baselines.py / ablation_cross_time.py → export_live_assets.py → build_demo_fovs.py`；另含 18h 单通道定量、视野质控，以及独立的空间图 + OT 对照分支 `experiments/paracrine_gat_ot/`。训练依赖见 `experiments/requirements_train.txt`，细节、参数说明与关键日志读数见 [`experiments/README.md`](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/experiments/README.md)。

### 数据说明与开源协议

本仓库公开完整模块化算法推理源码、脱敏演示视野与轻量化模型权重，供技术评审与可复现的技术评估；未发表的全量原始高清显微图像及专有实验材料暂不随公开仓库分发。

本项目采用 [MIT 开源协议](https://github.com/skywang203-mewo/virtumac-live/blob/HEAD/LICENSE)。
