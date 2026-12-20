# Paper A 统一口径统计汇总与图表交付说明

> 生成脚本：[compute_paperA_unified_stats.py](file:///C:/Users/aaa/Documents/deepseek-harness/default-workspace/new_plan/compute_paperA_unified_stats.py)（随机种子 `2026`）、[plot_paperA_three_regime.py](file:///C:/Users/aaa/Documents/deepseek-harness/default-workspace/new_plan/plot_paperA_three_regime.py)
> 声明：所有输出均写入本目录，**未修改任何论文正文（`manuscript/`）或原始数据**；对 UCE 仅客观报告数据校验结果与性能分档，不做未验证机制推测。

---

## 一、双环境口径差异（`0.7250` vs `0.7231`）溯源与统一口径规则

1. **差异来源**：在本地复跑与 AutoDL 完全相同的 `eval_paperA_frozen_main.py`（`StandardScaler + LogisticRegression(C=1.0, lbfgs, class_weight=balanced, random_state=0)`）后确认，GSE163973 `Geneformer V2` 本地得 `0.7250`、AutoDL 得 `0.7231`（差 `-0.0019`），GSE195452 三个既有模型两地差值仅 `0.0001–0.0006`——纯粹来自 Windows 与 Linux `scikit-learn`/`OpenBLAS` `lbfgs` 数值收敛精度差异，**并非协议不一致**。
2. **统一锚定规则**：
   - 两个队列主表中**全部 5 个冻结 FM（TF-Sapiens、Geneformer-V2、scGPT-whole、scGPT-CP、UCE 33L）**的点估计与折均值全部统一锚定至 AutoDL `out_paperA_main` 单一环境输出；
   - 传统基线（`PCA50+LR`、`HVG2000+MLP`、`CellTypist`）、`scVI+LR` 与微调 FM（`Geneformer V2 FT`、`scGPT FT`）保留原 OOF 预测口径，逐细胞/逐供体精确对齐；
   - `TF-Sapiens` 与 `UCE 33L` 的 13-subtype 列标 `n.a.`；由于 `eval_paperA_frozen_main.py` 未导出逐细胞 `y_pred`，两者的细胞级 bootstrap CI 客观标 `n.a.`，改由以下严格配对检验补足：
     - **GSE163973**：1 折 = 1 供体（6 折留一供体），直接对全部 11 个方法执行 **6 供体配对 Wilcoxon + Holm/BH 校正 + 6 供体 bootstrap 95% CI**；
     - **GSE195452**：主表报告 **5 折供体分组 bootstrap 95% CI 与 5 折配对胜率**，并在 `out_paperA_2d` 全部 16 个网格点上对全部 5 个冻结 FM 执行 **15 折（3 seeds × 5 folds）配对 Wilcoxon + Holm/BH 校正 + 95% bootstrap CI**。

---

## 二、核心数值摘要

### 1. GSE163973 主表（8 亚型，6 供体留一，11,915 细胞）
完整 CSV：`table1_gse163973_unified.csv`

| Family | Method | OOF F1 | Cell 95% CI | OOF BA | 6-Donor Mean±SD (F1) | ΔF1 vs PCA50+LR | 6-Donor Wins | Wilcoxon $p$ (Holm / BH) | 13-Subtype OOF F1 |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Traditional | HVG2000 + MLP (256) | 0.7556 | [0.7465, 0.7647] | 0.7542 | 0.7343±0.0478 | +0.0100 | 2/6 | 0.8438 (0.8750 / 0.8438) | 0.7560 |
| Deep generative | scVI + LR | 0.7493 | [0.7411, 0.7572] | 0.7953 | 0.7324±0.0573 | +0.0037 | 3/6 | 0.4375 (0.8750 / 0.4861) | n.a. |
| Traditional | **PCA50 + LR (ref)** | **0.7456** | [0.7378, 0.7538] | **0.7904** | **0.7352±0.0598** | **0.0000** | — | — | 0.7495 |
| Fine-tuned FM | Geneformer V2 (FT) | 0.7454 | [0.7367, 0.7544] | 0.7644 | 0.7215±0.0609 | -0.0002 | 2/6 | 0.2188 (0.6562 / 0.2734) | n.a. |
| Zero-shot FM | **TF-Sapiens (frozen)** | **0.7276** | n.a. (donor CI [0.6758, 0.7357]) | 0.7375 | 0.7101±0.0419 | -0.0180 | 2/6 | 0.1562 (0.6250 / 0.2232) | n.a. |
| Zero-shot FM | Geneformer V2 (frozen) | 0.7231 | [0.7148, 0.7318] | 0.7432 | 0.7000±0.0436 | -0.0225 | 1/6 | 0.0625 (0.3125 / 0.1042) | 0.7280 |
| Traditional | CellTypist | 0.7216 | [0.7123, 0.7304] | 0.7268 | 0.7026±0.0466 | -0.0240 | 0/6 | 0.0312 (0.3125 / 0.0625) | 0.7395 |
| Fine-tuned FM | scGPT whole (FT) | 0.7066 | [0.6975, 0.7155] | 0.7398 | 0.6868±0.0495 | -0.0390 | 0/6 | 0.0312 (0.3125 / 0.0625) | n.a. |
| Zero-shot FM | scGPT whole (frozen) | 0.6401 | [0.6304, 0.6497] | 0.6707 | 0.6108±0.0478 | -0.1055 | 0/6 | 0.0312 (0.3125 / 0.0625) | 0.6056 |
| Zero-shot FM | **UCE 33L (frozen)** | **0.6362** | n.a. (donor CI [0.5816, 0.6510]) | 0.6694 | 0.6172±0.0487 | -0.1094 | 0/6 | 0.0312 (0.3125 / 0.0625) | n.a. |
| Zero-shot FM | scGPT continual-pt | 0.5924 | [0.5825, 0.6020] | 0.6271 | 0.5596±0.0330 | -0.1532 | 0/6 | 0.0312 (0.3125 / 0.0625) | 0.5647 |

*(统计说明：$N=6$ 供体时双侧精确 Wilcoxon 最小可能 $p = 2/2^6 = 0.03125$，故 10 项多重比较 Holm 校正后最小为 $0.3125$；在 BA 上，BH-FDR 对 0/6 胜的方法给出 $q = 0.0446$。)*

### 2. GSE195452 外部验证表（10 亚型，141 供体 5 折，48,932 细胞）
完整 CSV：`table2_gse195452_unified.csv`

| Family | Method | OOF F1 | Cell 95% CI | OOF BA | 5-Fold Mean±SD (F1) | ΔF1 vs PCA | 5-Fold Wins | 141-Donor Wilcoxon $p$ (Holm / BH) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Fine-tuned FM | **Geneformer V2 (FT, 90%)** | **0.7747** | [0.7697, 0.7796] | 0.7865 | 0.7728±0.0171 | **+0.0205** | 5/5 (BA 0/5) | `1.54e-5` (`6.16e-5` / `2.46e-5`) |
| Fine-tuned FM | scGPT whole (FT, 90%) | 0.7614 | [0.7565, 0.7658] | 0.8045 | 0.7598±0.0085 | +0.0072 | 5/5 (BA 1/5) | `0.0181` (`0.0181` / `0.0181`) |
| Traditional | **PCA50 + LR (ref)** | **0.7542** | [0.7494, 0.7590] | **0.8145** | **0.7526±0.0093** | **0.0000** | — | — |
| Traditional | HVG2000 + MLP (256) | 0.7519 | [0.7466, 0.7574] | 0.7409 | 0.7504±0.0095 | -0.0023 | 1/5 (BA 0/5) | `0.0090` (`0.0181` / `0.0103`) |
| Zero-shot FM | **TF-Sapiens (frozen)** | **0.7455** | n.a. (5-fold CI [0.7360, 0.7516]) | 0.7671 | 0.7439±0.0105 | -0.0087 | 0/5 (BA 0/5) | *见 2D 网格 15 折配对检验* |
| Deep generative | scVI + LR | 0.7430 | [0.7380, 0.7478] | 0.8066 | 0.7417±0.0106 | -0.0112 | 0/5 (BA 0/5) | `0.0039` (`0.0117` / `0.0052`) |
| Zero-shot FM | Geneformer V2 (frozen) | 0.7177 | [0.7126, 0.7229] | 0.7533 | 0.7156±0.0145 | -0.0365 | 0/5 (BA 0/5) | `7.81e-12` (`3.90e-11` / `1.56e-11`) |
| Traditional | CellTypist | 0.7022 | [0.6967, 0.7075] | 0.7059 | 0.7007±0.0114 | -0.0520 | 0/5 (BA 0/5) | `8.53e-21` (`5.12e-20` / `2.27e-20`) |
| Zero-shot FM | scGPT whole (frozen) | 0.6581 | [0.6525, 0.6633] | 0.7160 | 0.6569±0.0071 | -0.0961 | 0/5 (BA 0/5) | `9.53e-24` (`6.67e-23` / `3.81e-23`) |
| Zero-shot FM | scGPT continual-pt | 0.6489 | [0.6438, 0.6543] | 0.7059 | 0.6467±0.0117 | -0.1053 | 0/5 (BA 0/5) | `2.01e-24` (`1.61e-23` / `1.61e-23`) |
| Zero-shot FM | **UCE 33L (frozen)** | **0.6276** | n.a. (5-fold CI [0.6170, 0.6340]) | 0.6730 | 0.6264±0.0111 | -0.1266 | 0/5 (BA 0/5) | *见 2D 网格 15 折配对检验* |

> **UCE 客观校验记录**：两库 `count_validation.json` 均通过非负整数校验；基因符号词表命中 `18,853`（GSE195452）与 `19,279`（GSE163973）；嵌入均无 NaN/Inf（`std = 0.279 / 0.280`）。在统一冻结探针协议下，UCE 33L 位于下游分档（两库 F1 `0.6362 / 0.6276`，2D 网格 0/16 胜，与 scGPT 系列接近，低于 TF-Sapiens 与 Geneformer-V2）。

### 3. FT 四角汇总（60 折完整表见 `supp_table_ft_corners_60folds.csv` 与 `.tex`）

| $N_{\text{donor}}$ | $k$ | 平均训练细胞 | Pooled F1 (3-seed) | Pooled BA (3-seed) | Fold-15 F1 (95% CI) | ΔF1 vs PCA50+LR (95% CI) | Wilcoxon $p$ (Holm) | ΔBA vs PCA50+LR (Holm $p$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 6 | 2 | 72 | 0.1920±0.0265 | 0.2200±0.0459 | 0.1617 [0.1148, 0.2059] | **-0.2929** [-0.3395, -0.2501] (0/15) | `6.10e-5` (`2.44e-4`) | **-0.2736** (`2.44e-4`) |
| 6 | all | 1,488 | 0.6374±0.0248 | 0.6459±0.0349 | 0.6242 [0.5843, 0.6557] | **-0.0388** [-0.0591, -0.0218] (1/15) | `1.83e-4` (`3.66e-4`) | -0.0150 (`0.3376`, n.s.) |
| 100 | 2 | 1,595 | 0.6801±0.0103 | 0.7543±0.0087 | 0.6810 [0.6674, 0.6938] | **-0.0212** [-0.0340, -0.0088] (4/15) | `0.0103` (`0.0103`) | -0.0066 (`0.3376`, n.s.) |
| 100 | all | 31,400 | **0.7766±0.0044** | 0.7959±0.0034 | 0.7748 [0.7696, 0.7805] | **+0.0237** [+0.0206, +0.0266] (15/15) | `6.10e-5` (`2.44e-4`) | **-0.0180** (`9.16e-4`) |

---

## 三、交付图表文件清单

1. **主图（直接替换原 M1 / `fig4_donor_scaling.pdf`，IEEE J-BHI 双栏宽 `7.16 in × 3.65 in`，600 DPI 矢量 PDF + PNG）**：
   - `figs/fig4_three_regime_crossover.pdf`
   - `figs/fig4_three_regime_crossover.png`
2. **补充材料全 5 模型 2D 热图（`7.16 in × 2.30 in`，600 DPI）**：
   - `figs/supp_fig_2d_all5_models.pdf`
   - `figs/supp_fig_2d_all5_models.png`
3. **补充材料 FT 四角 60 折完整表**：
   - `supp_table_ft_corners_summary.csv`（4 行汇总）
   - `supp_table_ft_corners_60folds.csv`（60 折完整明细，含逐折配对 `ΔF1`/`ΔBA`、训练细胞数、耗时与显存）
   - `supp_table_ft_corners_60folds.tex`（LaTeX 汇总表 + `longtable` 60 折表，可直接 `\input` 进 Supplement）
