# CellRank-UQ

**Uncertainty- and Applicability-Domain-Aware Multi-Objective Re-Ranker for `google/cellgemma-e4b`**

> **Research Use Only:** CellRank-UQ is designed strictly for **virtual screening and transcriptional perturbation experiment prioritization** in research settings. It is **NOT** validated or intended for clinical diagnosis, medical decision-making, or patient treatment.

CellRank-UQ wraps `google/cellgemma-e4b` (served on Colab T4 via `galinilin/cellgemma-e4b-GGUF:Q6_K` and `llama-server`, paired with the CPU `ExpressionDecoder`) in a 3-axis lower-confidence-bound (LCB) and Pareto multi-objective re-ranking pipeline. All benchmarks, ablations, publication plots, unit tests, and the interactive Streamlit dashboard reproduce **100% on CPU** using lightweight cached predictions in `data/cached_predictions/`.

---

## 1. Problem Statement: Why Naive CellGemma Ranking Fails

Single-shot perturbation foundation models excel at in-distribution transcriptomic ranking, but naive top-$K$ prioritization breaks down in real virtual screening workflows:

1. **Out-of-Distribution (OOD) Generalization Drop:** Official Google Cloud CellGemma documentation reports strong in-distribution Tahoe perturbation correlation (Pearson $\Delta \approx 0.76$), which drops sharply on unseen L1000 contexts ($\approx 0.15$). While DeepMind's GPNMB validation demonstrates biological signal recovery in targeted settings, CellGemma Stage 1 outputs provide no calibrated confidence intervals or p-values for novel chemical scaffolds.
2. **Structural Applicability Domain Blindness:** Virtual screening audits show that naive ML rankers frequently promote structurally distant molecules ($T_{\max} < 0.40$ Morgan r=2, 2048-bit Tanimoto similarity against training drugs), where rank correlation collapses. In our Track B audit of 30 unseen FDA drugs (0% SMILES overlap with Tahoe-100M), **24/30 fall below $T_{\max} < 0.40$**, yet naive single-seed `Raw CellGemma (M=1)` places **3/10** Track B OOD drugs and **1/10** PAINS-flagged compound in the combined Top-10.
3. **Zero-Inflation & Variance Collapse Across Multi-Seed Sampling:** When CellGemma (`temperature=0.7, top_k=64, top_p=0.95`) predicts no target-pathway genes above baseline across $M=3$ seeds (`42, 43, 44`), the reconstructed target LFC collapses to the global `Mean-Shift` baseline (`0.01747` on A549 ER/proteostasis, occurring in **25/60 = 41.7%** of Track A and **34/90 = 37.8%** of combined drugs). Naive median/IQR scaling divides by zero IQR, and naive $\sigma_{\text{LFC}} = 0$ rewards inactive predictions with a false $0.0$ uncertainty bonus.
4. **Baseline & Developability Rigor:** Following *Nature Methods* perturbation benchmarking standards (Ahlmann-Eltze et al., 2025), CellRank-UQ evaluates explicitly against `Mean-Shift Baseline` and `Morgan-FP k-NN Baseline` while incorporating medicinal chemistry developability (`QED`, `SA Score`, `BRENK`, and `PAINS` alerts).

---

## 2. System Architecture

```mermaid
flowchart LR
    A["Control Cell + Canonical SMILES<br/>(Tahoe-100M A549, 0.5 uM)"] --> B["Stage 1: llama-server (Colab T4)<br/>galinilin/cellgemma-e4b-GGUF:Q6_K<br/>M=3 seeds (42, 43, 44)"]
    B --> C["Drive JSONL Checkpoint<br/>(270/270 Track A+B runs)"]
    C --> D["Stage 2: CPU ExpressionDecoder<br/>+GENE / -GENE -> LFC Vector"]
    D --> E["3-Axis Re-Ranker (CPU)<br/>1. Clipped Z-Score Efficacy (eff_z)<br/>2. Zero-Inflation-Calibrated CV (P_unc)<br/>3. Morgan-FP AD Penalty (P_AD, T_max<0.40)<br/>4. RDKit Developability (S_dev) + PAINS"]
    E --> F["Pareto Non-Dominated Sorting<br/>& Streamlit Interactive Dashboard"]
```

- **Why GGUF Q6_K via `llama-server` on T4:** Loading `google/cellgemma-e4b` directly in BF16 (~14.4–15.5 GiB + KV cache) OOMs a 15–16 GB T4. `galinilin/cellgemma-e4b-GGUF:Q6_K` preserves all 20,096 custom gene tokens as `USER_DEFINED` and keeps 15 sensitive tensors in BF16 to prevent CUDA FP16 NaN overflow (achieving **69,059 / 69,063 = 99.994%** valid HGNC vocabulary match across all 270 runs).
- **Stage 2 on CPU:** `ExpressionDecoder("tahoe")` is a 3-layer MLP mapping ranked `+GENE`/`-GENE` tokens and baseline expression to predicted LFC vectors cleanly on CPU.

---

## 3. Biological Target Signature & Multi-Objective Re-Ranker

### Target Signature: A549 ER / Proteostasis Stress Response (10 Genes)
`HSPA5`, `DDIT3`, `ATF3`, `XBP1`, `HERPUD1`, `HSP90AA1`, `HMOX1`, `NQO1`, `SQSTM1`, `TXNRD1`

- Captures unfolded protein response (UPR: `HSPA5`/`BiP`, `DDIT3`/`CHOP`, `XBP1`, `HERPUD1`, `ATF3`), heat-shock chaperone buffering (`HSP90AA1`), and oxidative/autophagic proteostasis (`HMOX1`, `NQO1`, `SQSTM1`, `TXNRD1`).
- In Track A (`n=60` Tahoe-100M A549 drugs at `0.5 uM`), **11 / 60** drugs satisfy the ground-truth DESeq2 hit criterion (`true_pathway_lfc > 0` and $\ge 3$ significantly upregulated pathway genes at `padj < 0.05`).

### 3-Axis LCB Formulation

For each candidate drug $d$ (with optional RDKit `PAINS` hard-filtering):

$$S_{\text{final}}(d) = w_1\,\text{eff}_z(d) - w_2\,P_{\text{unc}}(d) - w_3\,P_{\text{AD}}(d) + w_4\,S_{\text{dev}}(d)$$

with balanced defaults $(w_1, w_2, w_3, w_4) = (1.00, 0.35, 0.35, 0.20)$ and non-dominated Pareto sorting over $(\text{eff}_z, -P_{\text{unc}}, -P_{\text{AD}}, S_{\text{dev}})$:

1. **Normalized Predicted Efficacy ($\text{eff}_z$):** Standard Z-score across candidates clipped to $[-3, 3]$ (`standard_zscore`), preserving unit scale for $w_1=1.0$ without zero-inflation IQR collapse.
2. **Zero-Inflation-Calibrated Uncertainty Penalty ($P_{\text{unc}} \in [0, 1]$):**
   - Active drugs use stabilized relative volatility $\text{CV}(d) = \frac{\sigma_{\text{LFC}}(d)}{|\mu_{\text{eff}}(d) - \mu_{\text{mean\_shift}}| + \epsilon}$, where $\epsilon$ is the median non-zero residual magnitude, min-max normalized and averaged (`0.5 / 0.5`) with top-50 signed gene rank disagreement ($1 - \text{mean pairwise Jaccard@50}$).
   - Drugs with zero target residual across all $M=3$ seeds receive a neutral `0.5` LFC volatility score instead of a `0.0` confidence bonus.
3. **Applicability Domain OOD Penalty ($P_{\text{AD}} \in [0, 1]$):**
   $$P_{\text{AD}}(d) = \frac{\max(0,\ 0.40 - T_{\max}(d))}{0.40}$$
   computed from Morgan Fingerprint (`radius=2, nBits=2048`) Tanimoto similarity against the Tahoe-100M reference drug pool.
4. **Developability Score ($S_{\text{dev}}$):**
   $$S_{\text{dev}}(d) = 0.5\,\text{QED}(d) + 0.5\left(1 - \frac{\text{SA}(d) - 1}{9}\right) - 0.25\,\mathbb{I}_{\text{BRENK}}(d)$$

---

## 4. Benchmark, Ablation & Track B OOD Audit Results

### Track A Benchmark & Ablation Summary (`Tahoe-100M A549`, `n=60`)

| Model | NDCG@10 | Hit Rate@10 | Spearman rho | AURC | AUGRC | Risk@70% Cov | Top-10 QED | Top-10 BRENK | Scaffold Div |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Mean-Shift Baseline | 0.207 | 0.200 | 0.000 | 0.739 | 0.400 | 0.786 | 0.513 | 0.500 | 1.000 |
| Morgan-FP k-NN Baseline | 0.062 | 0.100 | -0.128 | 0.859 | 0.425 | 0.786 | 0.366 | 0.700 | 1.000 |
| Raw CellGemma (M=1) | 0.754 | 0.700 | 0.567 | 0.584 | 0.360 | 0.762 | 0.401 | 0.500 | 1.000 |
| Raw CellGemma (M=3, mean only) | 0.769 | 0.600 | 0.590 | 0.593 | 0.363 | 0.762 | 0.452 | 0.700 | 1.000 |
| CellRank-UQ (+Unc) | 0.769 | 0.600 | 0.426 | 0.603 | 0.367 | 0.762 | 0.441 | 0.600 | 1.000 |
| CellRank-UQ (+Unc+AD) | 0.769 | 0.600 | 0.411 | 0.618 | 0.376 | 0.786 | 0.441 | 0.600 | 1.000 |
| CellRank-UQ (+Unc+Dev) | 0.769 | 0.600 | 0.413 | 0.602 | 0.367 | 0.762 | 0.441 | 0.600 | 1.000 |
| CellRank-UQ (Full, PAINS-flagged) | 0.769 | 0.600 | 0.385 | 0.618 | 0.376 | 0.786 | 0.441 | 0.600 | 1.000 |
| CellRank-UQ (Full, PAINS-hard-filtered) | 0.788 | 0.600 | 0.305 | 0.650 | 0.387 | 0.786 | 0.460 | 0.600 | 1.000 |

- **Key Takeaways:**
  - `Raw CellGemma (M=3, mean only)` improves `NDCG@10` (`0.754 -> 0.769`), `Spearman rho` (`0.567 -> 0.590`), and `Top-10 QED` (`0.401 -> 0.452`) over single-seed `M=1`.
  - Isolating PAINS filtering (`filter_pains=False` in `+Unc`, `+Unc+AD`, `+Unc+Dev`, and `Full, PAINS-flagged`) keeps `NDCG@10 = 0.769` while reducing `Top-10 BRENK` (`0.700 -> 0.600`). Enabling hard PAINS filtering (`Panobinostat`, `Delamanid`) raises `NDCG@10` to **0.788** and `Top-10 QED` to **0.460**, while transparently highlighting the precision-vs-recall tradeoff on `AURC`/`Spearman rho` when penalizing chemically novel or uncalibrated hits.
  - Top biologically concordant Track A hits prioritized by `CellRank-UQ`: **Harringtonine** (protein synthesis inhibitor, `T_max=0.931` IN, `true_pathway_lfc=1.172`, `8/10` sig up), **Dinaciclib** (CDK inhibitor, `true_pathway_lfc=0.548`, `5/10` sig up), and **Ixazomib citrate** (proteasome inhibitor, canonical UPR/ER stress activator, `T_max=0.523` IN).

### Track B Unseen FDA OOD Rejection Audit (`90-Drug Combined Pool`)
- **OOD Flagged in Track B (`T_max < 0.40`):** `24 / 30` (0% SMILES overlap with Tahoe-100M)
- **Top-10 PAINS Alerts:** Reduced from `1/10` (`Raw CellGemma M=1`) to `0/10` (`CellRank-UQ Full, PAINS-hard-filtered`)
- **Top-20 OOD Count:** Reduced from `12/20` (`Raw CellGemma M=1`) to `11/20` (`CellRank-UQ Full`)
- **Pareto-Optimal Frontier (Front 1):** `20` non-dominated candidates across efficacy, uncertainty, AD, and developability (see [`data/cached_predictions/ood_audit_report.md`](https://github.com/LEEGIYEONG/CellRank-UQ-CellGemmaBaseReRanker/blob/HEAD/data/cached_predictions/ood_audit_report.md)).

### Track A vs. Track B Trade-Off (`w3` AD Penalty Calibration)

Because `CellRank-UQ` jointly rewards transcriptional efficacy (`eff_z`), seed stability (`1 - P_unc`), applicability domain (`1 - P_AD`), and medicinal chemistry developability (`S_dev`), varying the AD penalty weight $w_3$ directly governs the trade-off between **suppressing uncalibrated Track B OOD drugs** and **preserving structurally novel true activators in Track A** (full 11-point sweep in [`data/cached_predictions/w3_sensitivity_sweep.csv`](https://github.com/LEEGIYEONG/CellRank-UQ-CellGemmaBaseReRanker/blob/HEAD/data/cached_predictions/w3_sensitivity_sweep.csv)):

| $w_3$ | Top-10 OOD | Top-10 Track B | Top-20 OOD | Top-20 Track B | Top-10 Mean $T_{\max}$ | Track A NDCG@10 | Track A Hit@10 | Track A AURC | Regime |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `0.00` | `7/10` | `3/10` | `11/20` | `8/20` | `0.380` | `0.779` | `0.500` | `0.637` | No AD penalty |
| `0.35` | `7/10` | `4/10` | `11/20` | `8/20` | `0.392` | `0.788` | `0.600` | `0.650` | Balanced default |
| `0.50` | `7/10` | `4/10` | `11/20` | `8/20` | `0.392` | `0.883` | `0.600` | `0.655` | Track A NDCG jump |
| `1.00` | `5/10` | `3/10` | `10/20` | `8/20` | `0.513` | `0.883` | `0.600` | `0.662` | **Practical sweet spot** |
| `2.00` | `5/10` | `3/10` | `9/20` | `8/20` | `0.513` | `0.882` | `0.600` | `0.664` | Moderate OOD suppression |
| `3.00` | `4/10` | `3/10` | `7/20` | `6/20` | `0.550` | `0.876` | `0.600` | `0.671` | Strict OOD suppression |
| `4.00` | `3/10` | `2/10` | `5/20` | `5/20` | `0.570` | `0.863` | `0.500` | `0.686` | Aggressive AD penalty |

- **Why Track B FDA drugs persist at default $w_3=0.35$:** FDA-approved Track B molecules such as `Sitagliptin` ($S_{\text{dev}}=0.436, \text{eff}_z=1.939$), `Loratadine` ($S_{\text{dev}}=0.768$), `Rivaroxaban` ($S_{\text{dev}}=0.779$), and `Rosuvastatin` ($S_{\text{dev}}=0.589, T_{\max}=0.386$) exhibit clean drug-likeness (high QED, low SA, zero BRENK/PAINS) and moderate predicted pathway residuals, allowing them to enter the combined Top-10 when $w_3=0.35$ ($-w_3 P_{\text{AD}} \approx -0.15\text{ to }-0.18$).
- **Why $w_3=1.00$ is the practical sweet spot:** Raising $w_3$ to `1.00` improves Track A `NDCG@10` from `0.788` to **`0.883`** while maintaining `Hit@10 = 0.600`, lifting Top-10 mean $T_{\max}$ from `0.392` to `0.513`, and cutting Top-10 OOD entries from `7/10` to `5/10` (`Track B: 4/10 -> 3/10`).
- **Over-penalization cost at $w_3 \ge 3.0\text{–}4.0$:** Aggressive AD penalties suppress Top-10 OOD (`3/10`) and Top-20 OOD (`5/20`), but also penalize structurally novel true Track A ER/proteostasis activators selected under MaxMin chemical diversity—specifically `Dinaciclib` (`T_max=0.234`, `true_pathway_lfc=0.548`, `5/10` sig up) and `Trametinib` (`T_max=0.312`)—causing `Hit@10` to drop (`0.600 -> 0.500`) and `AURC` to rise (`0.650 -> 0.686`).

### Publication Plots

![Track A Benchmark Comparison](https://github.com/LEEGIYEONG/CellRank-UQ-CellGemmaBaseReRanker/raw/HEAD/docs/assets/benchmark_comparison.png)

![Selective Prediction Risk-Coverage Curve](https://github.com/LEEGIYEONG/CellRank-UQ-CellGemmaBaseReRanker/raw/HEAD/docs/assets/risk_coverage_augrc.png)

![Pareto Frontier and Applicability Domain Audit](https://github.com/LEEGIYEONG/CellRank-UQ-CellGemmaBaseReRanker/raw/HEAD/docs/assets/pareto_and_ood_audit.png)

![w3 AD-Penalty OOD Suppression Curve](https://github.com/LEEGIYEONG/CellRank-UQ-CellGemmaBaseReRanker/raw/HEAD/docs/assets/w3_ood_suppression_sweep.png)

### Limitations & Biological Scope: Single Control Cell vs. Pseudobulk Ground Truth

- **Single Control Cell Conditioning vs. Pseudobulk DESeq2:** Stage 1 prompts condition on a single baseline cell (`controls_sample.json["tahoe"]`, `control_cell_idx=0`) rather than a multi-cell A549 control ensemble, whereas Track A ground truth comes from Tahoe-100M pseudobulk DESeq2 `log2FoldChange` aggregated across hundreds of treated and control A549 cells (`n_cells_trt`, `n_cells_ctrl`).
- **Single-Cell Sparsity & Zero-Inflation:** Because `Source:` encodes only the top 1,000 expressed genes of that single control cell, technical dropout and basal cell-state heterogeneity (e.g., cell-cycle phase and basal ER/chaperone levels such as `HSPA5`/`HSP90AA1`) amplify Stage 1 threshold effects—contributing to the `41.7%` (`25/60`) zero-residual collapse to `Mean-Shift` across all $M=3$ seeds.
- **Epistemic Decoding Variance vs. Biological Variance:** Multi-seed sampling ($M=3$ at fixed `control_cell_idx=0`) quantifies autoregressive decoding uncertainty conditional on one control transcriptome, **not** cell-to-cell biological variability across the A549 population. Extending Stage 1 inference to a $C \times M$ ensemble across diverse baseline control cells is a natural next step for capturing biological variance.

---

## 5. Quickstart: 1-Command CPU Reproduction

All evaluation metrics, plots, unit tests, and the interactive Streamlit demo run **without a GPU** using `data/cached_predictions/`:

```bash
# 1. Clone the repository
gh repo clone LEEGIYEONG/CellRank-UQ-CellGemmaBaseReRanker
cd CellRank-UQ-CellGemmaBaseReRanker

# 2. Install editable package with CPU dependencies
pip install -e .

# 3. Run full CPU unit test suite (17 tests)
CUDA_VISIBLE_DEVICES="" pytest -v

# 4. Regenerate all M3 benchmark tables, w3 sweep, OOD audit reports, and PNG/SVG plots
CUDA_VISIBLE_DEVICES="" python scripts/evaluate_m3.py

# 5. Launch the interactive Streamlit re-ranker dashboard
streamlit run app/streamlit_app.py
```

---

## 6. Repository Structure

```text
cellrank-uq/
├── .github/workflows/ci.yml             # CPU-only GitHub Actions CI (pytest + M3 eval + Streamlit check)
├── README.md
├── LICENSE                              # Apache-2.0
├── pyproject.toml
├── configs/
│   └── experiment_a549.yaml
├── notebooks/
│   ├── 01_prepare_tahoe_a549.ipynb      # Stream Tahoe-100M A549 DE + Track B FDA OOD set
│   ├── 02_colab_t4_cellgemma.ipynb      # Colab T4 llama-server GGUF Stage 1 inference
│   └── 03_evaluate_and_ablation.ipynb   # CPU-only M3 evaluation & plot generation (executed)
├── src/cellrank_uq/
│   ├── __init__.py
│   ├── paths.py                         # Centralized repo/data/config/assets path resolution
│   ├── prompt_builder.py                # Exact CellGemma prompt + Canonical Isomeric SMILES
│   ├── llama_client.py                  # llama-server /completion client + JSONL cache
│   ├── decoder.py                       # CPU ExpressionDecoder("tahoe") + HGNC parser
│   ├── cheminf.py                       # Morgan FP max-Tanimoto, QED, SA, PAINS/BRENK, Murcko
│   ├── reranker.py                      # Clipped Z-score, CV UQ, AD/Dev, w3 sweep & Pareto sorting
│   └── metrics.py                       # NDCG@K, Hit@K, Spearman, AURC, AUGRC, Scaffold Div
├── scripts/
│   ├── prepare_tahoe_a549.py
│   ├── smoke_test_m1.py
│   ├── run_batch_inference_m2.py
│   ├── verify_gate_m2.py
│   └── evaluate_m3.py
├── data/cached_predictions/             # Lightweight Parquet/JSONL/CSV/MD (< 25 MB total)
│   └── w3_sensitivity_sweep.csv         # 11-point w3 AD-penalty OOD suppression sweep
├── docs/assets/                         # PNG & SVG benchmark, AURC, Pareto, and w3 sweep plots
├── app/
│   └── streamlit_app.py                 # Interactive CPU-only Streamlit dashboard
└── tests/
    ├── test_cheminf.py
    ├── test_metrics_and_reranker.py
    └── test_prompt_and_decoder.py
```

---

## 7. License & Attributions

- **Code License:** Apache License 2.0 ([LICENSE](https://github.com/LEEGIYEONG/CellRank-UQ-CellGemmaBaseReRanker/blob/HEAD/LICENSE)).
- **Foundation Model & Decoder:** `google/cellgemma-e4b` and `ExpressionDecoder` (Google CellGemma); quantized T4 inference artifact `galinilin/cellgemma-e4b-GGUF:Q6_K`.
- **Perturbation Reference Dataset:** `tahoebio/Tahoe-100M` (CC-BY-4.0) pseudobulk differential expression and drug metadata.
- **Cheminformatics & Evaluation References:**
  - RDKit open-source cheminformatics (`QED`, `SA_Score`, `PAINS`, `BRENK`, Morgan Fingerprints, Murcko Scaffolds).
  - Ahlmann-Eltze et al. (2025), *Nature Methods* — perturbation model baseline standards (`Mean-Shift`, `Morgan-FP k-NN`).
  - Geifman & El-Yaniv (2018) — Selective Prediction Risk-Coverage (`AURC`).
  - Traub et al. (NeurIPS 2024) — Generalized Risk-Coverage (`AUGRC`).
