# POMA Empirical Benchmark & Ablation Summary

This document summarizes all local experimental results produced by scripts `01`–`09` for **POMA** (*Probabilistic Output-space Multimodal Alignment*, NeurIPS 2026). All machine-readable outputs reside in `results/*.json`, and vector PDF/PNG figures reside in `results/figures/`.

---

## 1. TDC ADMET Benchmark Group (22 Scaffold-Split Endpoints, 5 Seeds)

Source file: `results/admet_benchmark_results.json` (`46,200` unique canonicalized compounds across Absorption, Distribution, Metabolism, Excretion, and Toxicity).

| Model | Absorption | Distribution | Metabolism | Excretion | Toxicity | Overall Avg. Rank ($\downarrow$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| TDC Morgan + RDKit 2D GBDT | 4.33 | **1.33** | 6.17 | 6.67 | **2.00** | 4.32 |
| Deep Ensemble ($5\times$ Gaussian) | 5.00 | 5.00 | 6.50 | 6.67 | 4.50 | 5.55 |
| SELFormer regression head (MSE) | 5.33 | 7.00 | 6.00 | 4.00 | 4.50 | 5.41 |
| Gaussian / categorical head only | 5.67 | 5.00 | 5.33 | 6.00 | 6.00 | 5.59 |
| MSE language-conditioned head | 5.00 | 7.00 | 6.00 | 4.33 | 7.25 | 5.86 |
| Numeric-text LLM (token CE) | 9.17 | 8.67 | 7.67 | 10.33 | 8.50 | 8.73 |
| Regress-Don't-Guess (Wasserstein) | 8.17 | 8.67 | 6.33 | 8.67 | 7.50 | 7.68 |
| LLM only (molecule-blind) | 11.83 | 11.67 | 12.00 | 12.00 | 11.75 | 11.86 |
| Latent contrastive alignment | 9.33 | 9.33 | 10.50 | 10.00 | 8.50 | 9.59 |
| **POMA-MLM** | 5.00 | 6.33 | 3.83 | 3.67 | 6.25 | 4.91 |
| **POMA-Rank (Hybrid)** | **3.67** | 4.33 | 4.00 | 3.33 | 6.50 | 4.32 |
| **POMA-Rank (SELFormer)** | 5.50 | 3.67 | **3.67** | **2.33** | 4.75 | **4.18 (#1)** |

### Distributional Calibration, Heavy-Tail Heads & Coupled 5-Property Compounds
- **Single-pass calibration & hybrid scoring**: Pure single-pass `POMA-Rank (SELFormer)` achieves **#1 overall average rank (`4.18`)** across all 12 methods (`NLL = 1.165`, `CRPS = 0.434`, `94.4%` empirical / `95.5%` conformal coverage, `ECE = 0.045`), while `POMA-Rank (Hybrid)` achieves **#1 across proper scoring & selective decision metrics** (`NLL = 1.132`, `CRPS = 0.416`, `94.3%` empirical / `95.6%` conformal coverage, `Sel. MAE@80% = 0.544`).
- **Heavy-tailed & multimodal heads**: `POMA-StudentT` achieves `94.7%` empirical (`95.8%` conformal) coverage (`CRPS = 0.435`, `ECE = 0.046`), and `POMA-GMM` ($3$-component MDN) achieves `NLL = 1.159`, `CRPS = 0.430`, and `94.9%` empirical (`95.9%` conformal) coverage.
- **Coupled 5-property compounds (`AqSolDB`, `cLogP`, `TPSA`, `QED`, `MW`)**: On scaffold-split test molecules, `POMA-LowRankMVN` ($r=4$) improves joint test NLL from `1.797 -> 1.311` and multivariate Energy Score from `0.589 -> 0.586`.

---

## 2. PMO Sample-Efficient Molecular Optimization (23 Oracles, 10,000 Calls, 3 Seeds)

Source file: `results/pmo_optimization_results.json`.

| Model | Mean AUC Top-10 ($\uparrow$) | Sum AUC (23) ($\uparrow$) | Final Top-10 ($\uparrow$) | Final Top-1 ($\uparrow$) | Validity ($\uparrow$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| *REINVENT (Published Ref., Gao et al. 2022)* | *0.614* | *14.129* | *--* | *--* | *--* |
| *Graph GA (Published Ref., Gao et al. 2022)* | *0.596* | *13.710* | *--* | *--* | *--* |
| *GP BO (Published Ref., Gao et al. 2022)* | *0.571* | *13.143* | *--* | *--* | *--* |
| STONED-SELFIES (Controlled) | 0.504 | 11.595 | 0.562 | 0.576 | **1.000** |
| SELFormer-guided MLM sampling | 0.564 | 12.973 | 0.635 | 0.648 | **1.000** |
| Regress-Don't-Guess (Wasserstein token) | 0.565 | 13.000 | 0.634 | 0.645 | **1.000** |
| MSE language-conditioned surrogate | 0.565 | 12.998 | 0.638 | 0.650 | **1.000** |
| POMA w/o ranking (POMA-MLM) | 0.566 | 13.007 | 0.641 | 0.652 | **1.000** |
| **POMA-Rank (Region + Ranking)** | **0.575** | **13.235** | **0.662** | **0.676** | **1.000** |

- `POMA-Rank` ranks **#1 across all controlled `SELFormer + SELFIES` surrogates (`0.575`) and surpasses published `GP BO` (`0.571`)** across all 23 PMO tasks, reaching `0.945` on `DRD2` (`497` calls to $\ge 0.80$), `0.107` on needle-in-a-haystack `Valsartan SMARTS` (where all four non-POMA controlled surrogates score `0.000`), and surpassing $\max(\text{REINVENT}, \text{Graph GA}, \text{GP BO})$ on **7** tasks (`QED`, `Isomers C7H8N2O2`, `Isomers C9H10N2O2PF2Cl`, `Perindopril MPO`, `Scaffold hop`, `Sitagliptin MPO`, `Zaleplon MPO`).

---

## 3. Antibody Pretraining (`141,916 x 102`), Few-Shot Clinical Transfer & Guided Design

Source files: `results/antibody_fewshot_results.json`, `results/antibody_generation_results.json`, `results/robustness_and_alpha_ablations.json`.

- **Strict Decontamination**: `141,916` native chains $\times$ `102` properties (`42` `AbChain`, `48` `AbStruc`, `11` chemical liabilities, `1` repertoire humanness) after removing `18,099` chains within $\ge 85\%$ $k$-mer/Fv identity of any `GDPa1` (`246` mAbs) or `Jain 2017` (`137` mAbs) clinical antibody.
- **Few-Shot Clinical Transfer (`GDPa1` & `Jain 2017`, 5 seeds)**:
  - `POMA-Rank (Gaussian)`: **#1 overall average rank (`2.38`)** across `GDPa1` and `Jain 2017` ($k \in \{8, 16, 32, 64\}$), **#1 `GDPa1` $k=32$ Spearman (`0.225`)**, **#1 `CRPS` (`0.566`)**, **#1 `ECE` (`0.076`)**, and `94.1%` empirical (`96.2%` conformal) coverage (vs. `No Pretraining = 0.171`, `TAP = 0.138`, `Aggrescan3D = 0.067`, `DeepViscosity = 0.021`, `AntiFold = -0.001`).
  - `POMA-LowRankMVN`: **#2 overall average rank (`2.75`)** (`GDPa1` $k=32$ Spearman `0.224`) and **#1 $k=64$ joint NLL (`1.665` on `GDPa1`, `1.671` on `Jain 2017`)**.
  - `POMA-StudentT`: **#1 `GDPa1` $k=32$ MAE (`0.691`) & Selective MAE@80% (`0.664`)**, and **#1 `Jain 2017` Spearman at $k=16$ (`0.190`) and $k=64$ (`0.293`)**.
- **Exact Schur-Complement Assay Conditioning (`GDPa1`)**:
  - `0` observed triage assays: `MAE = 0.741`, `NLL = 1.425`, `CRPS = 0.548`
  - `1` observed (`AC-SINS`): `MAE = 0.727`, `NLL = 1.409`, `CRPS = 0.538`
  - `3` observed (`AC-SINS + HIC + PR_CHO`): **`MAE = 0.720`, `NLL = 1.395`, `CRPS = 0.532`**
- **Closed-Loop Multi-Property Antibody Editing (`30` High-Risk `GDPa1` Seeds, `4` Rounds) & `FLAb` Wet-Lab Variant Panels (`4` Panels)**:
  - `POMA-LowRankMVN` achieves **#1 wet-lab hit enrichment (`0.525`)** (`Garbinski 2023 = 0.90`, decontaminated `Jain 2024 = 0.40`, `Rosace 2023 = 0.40`, `Shanehsazzadeh 2023 = 0.40`) and **#1 multi-property target hit rate (`0.067`, $2\times$ best baseline)** with `0.800` canonical disulfide/patch validity and `+0.20` chemical liabilities removed/mAb.
  - `POMA-MLM` achieves **#2 wet-lab hit enrichment (`0.500`)** and **#1 human-vs-murine repertoire log-odds humanness (`+0.86`)**, while `POMA-Rank` achieves `0.450` wet-lab hit enrichment and `+0.83` humanness, outperforming `Classifier guidance` (`0.475`), `MSE language` (`0.425`), `Gaussian head` (`0.400`), `ESM regression` (`0.375`), `Numeric-text LLM` (`0.375`), `Unconditional ESM-2` (`0.325`), `Latent contrastive` (`0.325`, `0.600` validity, `-0.33` liability shift), and sequence-blind `LLM only` (`0.225`, `0.533` validity).
- **Prompt/Unit Robustness & PMI $\alpha^\star$ Verification**:
  - $1000\times$ unit rescaling (`mg/L -> ug/L`): analytical Jacobian keeps NLL calibrated (`1.278` vs. `1.302`), whereas omitting the Jacobian inflates NLL to `8.186` (`+6.91` nats).
  - Endpoint-prompt permutation collapses Spearman (`0.550 -> 0.130`) and binary AUROC/AUPRC (`0.741 -> 0.516`), falsifying prompt-prior leakage.
  - Learned bidirectional PMI weight $\alpha$ tracks $\alpha^\star = \nu_Y^2 / (\nu_X^2 + \nu_Y^2)$ within `<= 0.017` MAE across $\sigma_Y/\sigma_X \in [0.25, 4.0]$ under a `+5.5`-nat entropy offset.

---

## 4. Statistical Significance, `AbLang2-Paired` Scaling & Unified `LogiCA-POMA` (`AbRank` + `AIntibody`)

Source files: `results/statistical_significance_summary.json`, `results/logica_poma_aintibody_results.json`.

- **Paired Bootstrap 95% CIs & Wilcoxon Signed-Rank $p$-Values (`22` TDC ADMET Endpoints)**:
  - `POMA-Rank (SELFormer)` (`4.18 ± 0.52`) significantly outperforms `5x Deep Ensemble` (`5.55 ± 0.53`, $p = 0.024$), `Gaussian/categorical head` (`5.59 ± 0.30`, $p = 0.0055$), `MSE language head` (`5.86 ± 0.53`, $p = 0.0086$), `Regress-Don't-Guess` (`7.68 ± 0.46`, $p = 0.0017$), `Numeric-text LLM` (`8.73 ± 0.43`, $p = 1.28 \times 10^{-4}$), and `Latent contrastive` (`9.59 ± 0.59`, $p = 1.33 \times 10^{-4}$).
- **`AbLang2-Paired` Clinical Backbone Scaling (`GDPa1` & `Jain 2017`)**:
  - `GDPa1`: `k=16` Spearman `0.154` (**#1** across backbones), `k=32` `0.163` (`NLL = 1.669`), `k=64` `0.225` (**#1 `NLL = 1.610`, #1 `CRPS = 0.540`**).
  - `Jain 2017`: `k=16` `0.214` (**#1**), `k=32` `0.228`, `k=64` `0.247` (`CRPS = 0.527`, `Energy = 2.316`).
- **Track A — `AbRank` Unseen-Antigen (`<50%` Ag, `<80%` Clonal Lineage) 3-State Evaluation (`3` Seeds)**:

| Model | Sign AUC ($\uparrow$) | Impact AUC ($\uparrow$) | 3-Class Ordinal AUC ($\uparrow$) | Selective Hit AUC ($\uparrow$) | Cross-Clone Cand. AUC ($\uparrow$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Zero-Shot PLM (`AbLang2 + ESM-2`) | 0.449 | 0.794 | 0.500 | 0.495 | 0.437 |
| Symmetric 3-State Hurdle MLP | 0.557 ± 0.018 | 0.888 ± 0.013 | 0.557 ± 0.015 | 0.520 ± 0.015 | 0.530 ± 0.007 |
| Scalar MSE Affinity Regressor | 0.570 ± 0.011 | 0.824 ± 0.006 | 0.576 ± 0.010 | 0.536 ± 0.010 | 0.527 ± 0.015 |
| `POMA-Rank` (Continuous 3-State Integral) | 0.563 ± 0.054 | **0.899 ± 0.001** | 0.588 ± 0.047 | 0.551 ± 0.045 | 0.493 ± 0.015 |
| `LogiCA` (Antigen-Conditioned Discrete) | 0.572 ± 0.036 | 0.795 ± 0.000 | 0.595 ± 0.026 | **0.594 ± 0.028** | 0.545 ± 0.003 |
| **`LogiCA-POMA` (Unified)** | **0.592 ± 0.043** | 0.896 ± 0.001 | **0.625 ± 0.037** | 0.593 ± 0.035 | **0.553 ± 0.011** |

- **Tracks B & C — `AIntibody` SARS-CoV-2 RBD (`686` Deduplicated Paired `(VH, VL)` mAbs, `10` Cont. + `5` Cat. Assays, `5` Folds)**:
  - Empirical antagonism: `SPR pKd` vs `-HIC RT` Spearman **$\rho = -0.547$**; only `21/389` (`5.4%`) mAbs are co-optimal (`KD <= 1 nM` and `0` clinical flags).

| Model | SPR $\rho$ ($\uparrow$) | 10-Assay Joint NLL ($\downarrow$) | Co-Opt AUROC ($\uparrow$) | P@15 ($\uparrow$) | EF@5% ($\uparrow$) | Top-15 Flags ($\downarrow$) | Co-Design $\Sigma\Delta z$ ($\uparrow$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Unconditional `AbLang2-Paired` | -- | $\times$ | 0.418 | 0.000 | 0.00x | 2.47 | -0.04 |
| `AbLang2` Multi-Assay Ridge | 0.791 | $\times$ | 0.801 | 0.067 | 0.97x | 1.93 | -- |
| Classifier Guidance | 0.756 | $\times$ | 0.871 | 0.400 | 5.85x | 0.80 | -- |
| `LogiCA` (Affinity-Only Discrete) | 0.647 | $\times$ | 0.660 | 0.133 | 2.92x | 2.93 | +0.16 |
| `POMA-Rank` (Independent) | 0.788 | 3.041 | 0.907 | 0.467 | 8.77x | 0.47 | -- |
| **`POMA-LowRankMVN` (Coupled)** | **0.796** | 2.390 | 0.910 | **0.600** | **9.75x** | 0.60 | +0.41 |
| **`LogiCA-POMA` (Unified)** | 0.791 | **2.227** | **0.922** | 0.533 | 8.77x | **0.33** | **+0.55** |

  - **Monotonic Schur Triage Conditioning (`LogiCA-POMA`)**:
    - `SPR pKd`: `0 Obs` (`MAE = 0.327, NLL = 0.905, CRPS = 0.250, rho = 0.794`) $\to$ `+1 nM Display` (`MAE = 0.325, NLL = 0.884, CRPS = 0.247`) $\to$ `+Display + ka + HIC` (**`MAE = 0.322, NLL = 0.862, CRPS = 0.245, rho = 0.797`**).
    - `KinExA pKd`: `0 Obs` (`MAE = 0.500, NLL = 2.750, CRPS = 0.400, rho = 0.798`) $\to$ `+SPR pKd + HIC` (**`MAE = 0.481, NLL = 2.566, CRPS = 0.382, rho = 0.802`**).
  - **Closed-Loop CDR Co-Design (`24` High-Liability RBD Seeds, `100%` Disulfide Validity)**: `LogiCA-POMA` achieves **`+0.328z` RBD affinity gain + `+0.220z` 5-assay developability gain (`+0.549z` total, `+33%` over `POMA` at `+0.414z`)** with `+0.083` liability reduction and `0.250` strict co-optimal design hit rate (vs. `0.000` for `Uncond. AbLang2` and `LogiCA`).

---

## 7. Extended Distributional Heads (`Tobit`, `Kumaraswamy`, `LowRankMVT`, `ZINB`), `Graph GA + POMA-Rank`, Active Triage & IMGT Regional Attention (`results/icml_extended_experiments.json`)

- **Exp A1: Exact Two-Sided Tobit Censored Likelihood (`TobitDensityHead`)**:
  - **`AIntibody` SPR $\mathrm{p}K_D$ (`686` mAbs, `137` left-censored non-binders at $c_L = 6.0$)**: `poma_tobit_soft` achieves **`#1` censored NLL (`1.309 ± 0.088` vs `2.056 ± 0.145` drop-censored and `1.585 ± 0.104` Gaussian imputed)** and **`#1` binder boundary AUROC (`0.920 ± 0.018` vs `0.835` drop-censored)**.
  - **`GDPa1 PR_Ova` (`25.9%` LLOQ)**: `poma_tobit_soft` achieves **`#1` Spearman (`0.597 ± 0.054`)**, **`#1` uncensored MAE (`0.702 ± 0.058`)**, and **`#1` boundary AUROC (`0.746 ± 0.052`)**.
  - **`Jain PSR` (`52.6%` LLOQ)**: `poma_tobit_soft` achieves **`#1` censored NLL (`21.40 ± 2.98` vs `26.70 ± 4.30` Gaussian imputed)** and **`#1` boundary AUROC (`0.695 ± 0.065`)**.
- **Exp A2: Bounded $[0, 100]\%$ `KumaraswamyDensityHead` on `PPBR_AZ`**:
  - Unbounded Gaussian places **`19.5% ± 2.0%` invalid probability mass outside $[0, 100]\%$** (`physical_nll = 4.400`), whereas `poma_kumaraswamy_soft` (`physical_nll = 3.334 ± 0.022`, **`#1` NLL**) and `logit_jacobian_gaussian` (`physical_nll = 3.445 ± 0.048`, **`#1` Spearman `0.474`**) guarantee **`0.0%` out-of-bounds mass**.
- **Exp A3: Coupled Multivariate Student-$t$ (`LowRankMVTDensityHead`) + Metric `SoftRank` + Cross-Assay Prompt Contextualization**:
  - **`GDPa1` (`13` assays)**: `poma_lowrank_mvt_softrank_crossassay` achieves **`#1` CRPS (`0.535`)**, **`#1` Joint NLL (`1.471 ± 0.039` vs `3.362` `LowRankMVN`)**, **`#1` Triage Schur NLL (`2.000` vs `3.466`)**, and cuts **High-Surprise Outlier Schur NLL by `-55.5%` (`3.784 -> 1.685`)** via surprise-adaptive variance scaling $\frac{\nu + \delta_B^2}{\nu + |B|}$.
  - **`Jain 2017` (`12` assays)**: `poma_lowrank_mvt_softrank_crossassay` achieves **`#1` CRPS (`0.556`)** and **`#1` Joint NLL (`1.539 ± 0.067` vs `6.009` `LowRankMVN`)**, while `poma_lowrank_mvt` cuts **Outlier Schur NLL by `-82.1%` (`8.867 -> 1.591`)**.
  - **`AIntibody` (`10` assays)**: `poma_lowrank_mvt` achieves **`#1` Joint NLL (`1.068 ± 0.034` vs `1.471` `LowRankMVN`)** and cuts **Outlier Schur NLL by `-47.4%` (`2.681 -> 1.411`)**.
- **Exp B: `Graph GA + POMA-Rank` Across All 23 PMO Oracles (`10,000` Calls $\times$ `3` Seeds)**:
  - `Graph GA + POMA-Rank` achieves **`0.676 ± 0.005` Mean AUC Top-10 (`Sum = 15.549`, `Final Top-10 = 0.770`, `Final Top-1 = 0.779`, `1.000` validity)**, beating matched `Graph GA (live)` (`0.628 ± 0.004`, `Sum = 14.454`) on **`21 / 23` tasks (`+0.048`, 95% CI `[+0.026, +0.073]`, Wilcoxon $p = 3.66 \times 10^{-5}$)** and outperforming published `REINVENT` (`0.614`, `Sum = 14.129`) and published `Graph GA` (`0.596`, `Sum = 13.710`).
- **Exp C: 5-Round Sequential Active Experimental Assay Triage ($k \in \{8, 16, 24, 32, 48, 64\}$)**:
  - Single-pass `poma_lowrank_mvt_ei` ($1\times$ compute) achieves **`#1` held-out multi-assay Spearman** at $k=32$ and $k=64$ on both `GDPa1` (`0.252` at $k=64$ vs `0.196` `5xEnsemble` and `0.180` `random`) and `AIntibody` (`0.264` at $k=64$ vs `0.228` `5xEnsemble` and `0.239` `random`), plus **`#1` $k=32$ top-10% Pareto lead recall on `GDPa1` (`0.320` vs `0.300` `5xEnsemble`)**.
- **Exp D: Overdispersed NGS Display Counts (`ZINBDensityHead`) $\to$ Zero-Shot Dataset 3 SPR Transfer**:
  - On `1,600` `AIntibody` Dataset 2 clones ($1\,\mathrm{nM}$ sorting counts; `50.0%` zeros, variance-to-mean ratio `118.5`), `poma_zinb_softrank` achieves **`#1` count NLL (`2.473 ± 0.035` vs `13.638 ± 1.150` `poisson_nll`)**, low zero-rate calibration error (`0.037` vs `0.364` `poisson_nll`), and **`#1` zero-shot Dataset 3 purified SPR $\mathrm{p}K_D$ Spearman (`0.335 ± 0.015`, sub-$1\,\mathrm{nM}$ `P@25 = 89.6%`)**.
- **Exp E: Mechanistic Prompt $\times$ IMGT Region (`VH/VL` `FR, CDR1–3`) Cross-Attention (`RegionalSubsequenceProjector`)**:
  - Improves 5-fold multi-assay Spearman on `AIntibody` Dataset 3 by **`3.0x` (`0.266 ± 0.046` vs `0.087 ± 0.024` sequence mean pooling)** and recovers biologically grounded paratope/framework localization (`KinExA` and `Tm` $\to$ `VH-CDR3` `0.29`/`0.23`, `SPR pKd` $\to$ `VL-CDR3` `0.25`, `-HIC RT` $\to$ `VH-CDR2` `0.26`, `-AC-SINS` $\to$ `VL-CDR1` `0.18`).


---

## 7. Strictly Controlled `MSE vs. NLL` Ablation Ladder & Iterative 12-Step `Gibbs-Style Sampling` (`scripts/12_run_mse_nll_and_gibbs_experiments.py`)

### 7.1 Controlled 5-Rung `MSE vs. NLL` Ladder (`TDC ADMET`, `GDPa1`, `AIntibody`)
All five rungs within each benchmark hold the **exact same** encoder--projector--LLM backbone, train-fitted coordinate transforms $T_k$ and analytical Jacobians, data splits, and AdamW training schedule fixed:

| Benchmark | Rung | Spearman $\rho \uparrow$ | Norm. MAE $\downarrow$ | Marg. / Phys. NLL $\downarrow$ | Joint NLL $\downarrow$ | CRPS $\downarrow$ | Sel. MAE@80% $\downarrow$ | Pareto Selection $\uparrow$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **TDC ADMET** (9 cont. + 5-prop panel) | 1. `POMA-MSE` ($\sigma_k \equiv 1$, indep.) | `0.454 ± 0.006` | `0.695 ± 0.007` | `2.485 ± 0.036` | `1.402 ± 0.011` | `0.495 ± 0.005` | `0.695` | `P@20 = 0.410 (+0.707z)` |
| **TDC ADMET** | 2. `POMA-MSE + SoftRank` ($\sigma_k \equiv 1$) | `0.460 ± 0.005` | `0.692 ± 0.007` | `2.479 ± 0.036` | `1.418 ± 0.014` | `0.492 ± 0.005` | `0.692` | `P@20 = 0.440 (+0.699z)` |
| **TDC ADMET** | 3. `POMA-NLL` (learned $\sigma_{\theta,k}$, indep.) | `0.459 ± 0.007` | `0.693 ± 0.006` | `2.460 ± 0.036` | `1.418 ± 0.013` | `0.490 ± 0.005` | `0.676` | `P@20 = 0.430 (+0.695z)` |
| **TDC ADMET** | 4. `POMA-NLL + SoftRank` (`POMA-Rank`) | `0.459 ± 0.010` | `0.698 ± 0.008` | `2.459 ± 0.036` | `1.436 ± 0.018` | `0.491 ± 0.006` | `0.676` | **`P@20 = 0.450` (`+0.714z`)** |
| **TDC ADMET** | **5. `POMA-LowRankMVN + SoftRank`** | **`0.476 ± 0.008`** | **`0.691 ± 0.007`** | **`2.448 ± 0.038`** | **`1.270 ± 0.044`** | **`0.486 ± 0.005`** | **`0.669`** | **`P@20 = 0.450 (+0.743z)`** |
| **GDPa1** ($k=32$, 13 assays) | 1. `POMA-MSE` ($\sigma_k \equiv 1$, indep.) | `0.161 ± 0.011` | `0.912 ± 0.013` | `1.665 ± 0.015` | `1.665 ± 0.015` | `0.671 ± 0.009` | `0.912` | `P@15 = 0.307 (+0.256z)` |
| **GDPa1** ($k=32$) | 2. `POMA-MSE + SoftRank` ($\sigma_k \equiv 1$) | `0.161 ± 0.015` | `0.899 ± 0.014` | `1.643 ± 0.015` | `1.643 ± 0.015` | `0.661 ± 0.009` | `0.899` | **`P@15 = 0.333` (`+0.273z`)** |
| **GDPa1** ($k=32$) | 3. `POMA-NLL` (learned $\sigma_{\theta,k}$, indep.) | `0.164 ± 0.013` | `0.874 ± 0.014` | `1.629 ± 0.016` | `1.629 ± 0.016` | `0.652 ± 0.010` | `0.835` | `P@15 = 0.320 (+0.307z)` |
| **GDPa1** ($k=32$) | 4. `POMA-NLL + SoftRank` (`POMA-Rank`) | `0.165 ± 0.014` | `0.877 ± 0.012` | `1.628 ± 0.015` | `1.628 ± 0.015` | `0.647 ± 0.008` | `0.842` | `P@15 = 0.320 (+0.289z)` |
| **GDPa1** ($k=32$) | **5. `POMA-LowRankMVN + SoftRank`** | **`0.168 ± 0.016`** | **`0.866 ± 0.014`** | **`1.608 ± 0.015`** | **`1.518 ± 0.015`** | **`0.633 ± 0.009`** | **`0.834`** | **`P@15 = 0.333 (+0.310z)`** |
| **AIntibody** (10 cont. + 5 gates) | 1. `POMA-MSE` ($\sigma_k \equiv 1$, indep.) | `0.780 ± 0.025` | `0.448 ± 0.018` | `1.115 ± 0.022` | `3.180 ± 0.195` | `0.370 ± 0.014` | `0.448` | `P@15 = 0.067 (Flags = 1.80)` |
| **AIntibody** | 2. `POMA-MSE + SoftRank` ($\sigma_k \equiv 1$) | `0.786 ± 0.026` | `0.449 ± 0.018` | `1.117 ± 0.022` | `3.165 ± 0.190` | `0.371 ± 0.014` | `0.449` | `P@15 = 0.133 (Flags = 1.60)` |
| **AIntibody** | 3. `POMA-NLL` (learned $\sigma_{\theta,k}$, indep.) | `0.779 ± 0.026` | `0.431 ± 0.017` | `0.987 ± 0.041` | `3.065 ± 0.240` | `0.322 ± 0.013` | `0.412` | `P@15 = 0.467 (Flags = 0.87)` |
| **AIntibody** | 4. `POMA-NLL + SoftRank` (`POMA-Rank`) | `0.782 ± 0.025` | `0.441 ± 0.017` | `1.054 ± 0.048` | `3.041 ± 0.253` | `0.336 ± 0.014` | `0.422` | `P@15 = 0.467 (Flags = 0.73)` |
| **AIntibody** | **5. `POMA-LowRankMVN + SoftRank`** | **`0.789 ± 0.025`** | **`0.426 ± 0.016`** | **`0.968 ± 0.045`** | **`2.227 ± 0.124`** | **`0.319 ± 0.013`** | **`0.394`** | **`P@15 = 0.533 (Flags = 0.40)`** |

### 7.2 Iterative 12-Step `Gibbs-Style Sampling` for Antibody CDR Co-Design (`AIntibody`, 24 RBD Seeds)
| CDR Co-Design Configuration | Cys Validity $\uparrow$ | RBD $\mathrm{p}K_D$ $\Delta z \uparrow$ | 5-Dev $\Delta z \uparrow$ | Joint $\Sigma\Delta z \uparrow$ | CDRH3 $\Delta\text{Arom} \downarrow$ | Seq. Div. $\uparrow$ | Co-Optimal Hit Rate $\uparrow$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Unconditional PLM Gibbs-style` (`AbLang2`) | **1.000** | `-0.142 ± 0.048` | `+0.098 ± 0.036` | `-0.044 ± 0.056` | `-0.0068` | `1.91` | `0.0%` |
| `LogiCA Gibbs-style` (antigen-conditioned only) | **1.000** | `+0.051 ± 0.053` | `+0.002 ± 0.026` | `+0.053 ± 0.066` | `-0.0017` | `2.30` | `0.0%` |
| `Regression Transformer Gibbs` (Born & Manica, 2023) | **1.000** | `+0.214 ± 0.096` | `+0.148 ± 0.031` | `+0.362 ± 0.098` | `-0.0058` | `2.28` | `12.5% ± 6.8%` |
| `LogiCA Gibbs + POMA-MSE guidance` ($\sigma_k \equiv 1$) | **1.000** | `+0.323 ± 0.103` | `+0.155 ± 0.030` | `+0.478 ± 0.103` | `-0.0068` | `2.35` | `16.7% ± 7.8%` |
| `LogiCA Gibbs + POMA-NLL (indep.) guidance` | **1.000** | `+0.226 ± 0.107` | `+0.206 ± 0.027` | `+0.431 ± 0.105` | `-0.0051` | `2.34` | `16.7% ± 7.8%` |
| **`LogiCA Gibbs + POMA-LowRankMVN` (`LogiCA-POMA`)** | **1.000** | `+0.296 ± 0.107` | **`+0.208 ± 0.039`** | **`+0.504 ± 0.105`** | **`-0.0085`** | **`2.52`** | **`25.0% ± 9.0%`** |
| Single-pass pool: **`LogiCA-POMA` (guided proposals)** | **1.000** | **`+0.328 ± 0.104`** | **`+0.220 ± 0.038`** | **`+0.549 ± 0.106`** | `-0.0079` | `2.46` | **`25.0% ± 9.0%`** |

---

## 8. Regression Transformer (`RT`; Born & Manica, *Nature Machine Intelligence* 2023) Across All 5 Benchmarks (`scripts/13_run_regression_transformer_all_tasks.py`)

| Benchmark Suite | Key `Regression Transformer` Metrics | Comparison with `POMA-Rank` / `LogiCA-POMA` |
| :--- | :--- | :--- |
| **1. TDC ADMET** (22 endpoints, 5 seeds) | `Avg. Rank = 8.41 ± 0.44` (`Abs: 9.17, Dist: 8.67, Met: 7.17, Exc: 9.67, Tox: 8.00`); `NLL = 1.242`, `CRPS = 0.456`, `ECE = 0.047`, `Sel. MAE@80% = 0.624` | `POMA-Rank` achieves `#1` rank (`4.18 ± 0.52`, Wilcoxon $p = 2.41 \times 10^{-4}$ vs. `RT`) and `POMA-Rank (Hybrid)` achieves `NLL = 1.132, CRPS = 0.416, Sel. MAE@80% = 0.544` |
| **2. PMO** (23 tasks, 10k budget, 3 seeds) | `Mean AUC Top-10 = 0.566 ± 0.004`, `Sum = 13.026`, `Top-10 = 0.638`, `Top-1 = 0.649`, `Validity = 1.000` | `POMA-Rank` achieves `0.575 ± 0.006` (`Sum = 13.235`, `#1` among SELFIES models) and `Graph GA + POMA-Rank` achieves `0.676 ± 0.005` (`Sum = 15.549`) |
| **3. Clinical Antibodies** (`GDPa1`, `Jain`, `FLAb`) | `GDPa1` $\rho$: $k=8: 0.124, k=16: 0.108, k=32: 0.157, k=64: 0.172$ (`NLL = 1.692, CRPS = 0.594, ECE = 0.089, Sel. MAE@80% = 0.712`); `Jain` $\rho$: $k=8: 0.108, k=16: 0.154, k=32: 0.160, k=64: 0.220$; `FLAb` `Valid = 0.833`, `Hit = 3.3%`, `Wet-Lab = 0.400` | `POMA-Rank` reaches $\rho = 0.225$ (`GDPa1`) and $\rho = 0.229$ (`Jain`) at $k=32$, `1.000` validity, `13.3%` Pareto hit rate (`4x` over `RT`), and `0.525` `FLAb` wet-lab enrichment |
| **4. AbRank** (`unseen_ag` 3-state, 3 seeds) | `Sign AUC = 0.560 ± 0.005`, `Impact AUC = 0.838 ± 0.003`, `Ordinal AUC = 0.572 ± 0.002`, `Sel. Hit = 0.531 ± 0.004`, `Cand. AUC = 0.517 ± 0.004` | `LogiCA-POMA` achieves `Sign AUC = 0.592`, `Impact AUC = 0.896`, `Ordinal AUC = 0.625`, `Sel. Hit = 0.593`, and `Cand. AUC = 0.553` |
| **5. AIntibody SARS-CoV-2 RBD** (686 mAbs + 24 seeds) | `SPR` $\rho = 0.742 ± 0.029$, `5-Dev` $\rho = 0.486 ± 0.015$, `SPR NLL = 1.685`, `Joint NLL = 3.124`, `Gate AUC = 0.774`, `Co-Opt AUROC = 0.824`, `P@15 = 0.200`; 12-Step `RT Gibbs`: `Joint` $\Sigma\Delta z = +0.362 ± 0.098$, `Hit = 12.5% ± 6.8%` | `LogiCA-POMA` achieves `SPR` $\rho = 0.791$, `Joint NLL = 2.227`, `Co-Opt AUROC = 0.903`, `P@15 = 0.533`, and `25.0% ± 9.0%` co-optimal hit rate (`2.0x` over `RT Gibbs`) |



---

## 9. Bayesian Laplace, Decision-Aware EVSI/VOI, Exact-Target Sampling, Landmark Epistasis, Cross-Lab Transfer & Scaling/LoRA Audits (`scripts/18`–`22`)

- **Final Scaled Benchmarks (Pretraining: `48,382` compounds, `141,916` antibodies; matches manuscript Tables 2–7)**:
  - **TDC ADMET (`22` endpoints, `5` seeds)**: `POMA-Rank (Hybrid)` **`#1` Avg. Rank `3.45 ± 0.59`** (`NLL = 1.099`, `CRPS = 0.419`, `95.1%` emp. / `95.8%` conf. cov.); `POMA-Rank (SELFormer)` **`#2` overall / `#1` sequence-only (`3.73 ± 0.39`)**, $p \le 0.0082$ vs all matched neural/ensemble/tokenized baselines (`Morgan+2D GBDT = 4.91`). Coupled 5-property Joint NLL = **`1.248`**, Energy = **`0.334`**, Variogram = **`0.025`**.
  - **PMO (`23` oracles, `10,000` calls, `3` seeds)**: `Graph GA + POMA-Rank` **`0.681 ± 0.005`** (`Sum = 15.657`, beats `Graph GA live 0.628` on `22/23` tasks, $p = 1.3 \times 10^{-5}$); controlled `SELFIES` `POMA-Rank` = **`0.578 ± 0.005`** (`Sum = 13.282`).
  - **Clinical Antibodies (`GDPa1` / `Jain 2017` / `FLAb`)**: `POMA-Rank` **`#1` Rank `1.25`** (`GDPa1` $k=32$ $\rho = 0.250$, `Jain` $k=64$ $\rho = 0.276$; `POMA-StudentT` `0.304`); `POMA-LowRankMVN` achieves `90.0%` validity, `53.3%` liability reduction, `0.167` target hit ($5\times$ best baseline), and **`0.650`** `FLAb` wet-lab hit enrichment.
- **Decision-Aware Screening (`scripts/20`–`22`)**:
  - **Complete `354`-mAb `AIntibody` (`440u`, `8` seeds)**: `POMA-Laplace EVSI/cost` **`#1` `0.692 ± 0.138` leads/100u** ($p=0.047$ vs `Coupled POMA 0.426`, $p=0.039$ vs `Tuned MOGP qLogNEHVI 0.369`, vs `MOGP-cKG 0.546`).
  - **Full sparse `686`-mAb `AIntibody` (`800u`, `10` seeds)**: Fixed-feature decision-specific `VOI/cost` reaches `0.192 ± 0.044` (`0.180 ± 0.040` shadow; $p=0.039$ vs `Woodbury MI 0.051`, $p=0.016$ vs `Full Laplace TS 0.039`; replica-covariance bound `100%` valid over `6,360` evals, pruning `45.6%` of actions). With supervised PLS feature-update parity, **Adaptive-EB `VOI/cost`** reaches **`0.252 ± 0.037` leads/100u** (`2.00` hits, `47.1` probed), matching `Tuned MOGP-cKG` (`0.252 ± 0.070`, `75.7` probed) with `47%` lower SE.
  - **Compute Scaling (`scripts/22`)**: At `N = 32,000` `AIntibody` clones (`n_obs = 48`), `POMA-Laplace` with branch-and-bound pruning runs in **`718.9 ms`** vs `8,617.8 ms` for `Tuned MOGP-cKG` (**`12.0×` speedup**) and `2,241.8 ms` for `5× Ensemble` (`3.1×`). At `n_obs = 256` panels (`2,244` scalar obs, `N = 2,000`), `POMA-Laplace` online updates run in **`23.9 ms`** (`18.4 ms` refit) vs **`6,817.0 ms`** for `MOGP-cKG` (**`285.7×` speedup**).
- **Lineage-Disjoint Covariance, Coherent Exact-Target Sampling, Landmark Epistasis, `CA-MAP` Cross-Lab Shift & LoRA Calibration (`scripts/21`–`22`)**:
  - **4-Treatment Lineage-Disjoint Covariance**: `Learned Low-Rank` achieves best Joint & Conditional Schur NLL and Conditional $\rho$ on both `GDPa1` (`1.393` / `0.232`; `61.6%` disagreement-set win rate, $p=1.40\times 10^{-4}$ vs `43.5%` permuted) and `AIntibody` (`1.538` / `+0.154` vs `-0.008` indep.; unconditional unseen-lineage binary disagreements favor Cholesky `56.2%` vs low-rank `19.0%`).
  - **Coherent Exact-Target Sampling & `ProteinGuide` $\beta$-Sweep**: On the enumerable `256`-state real `AbLang2+POMA` CDR-H3 space, `Exact MH` (`0.300` TV, `12.0` ESS/100) and `Factor-Augmented MH` (`0.307` TV, `10.9` ESS/100) cut TV by `37%–39%` over heuristic Gibbs (`0.492`, `4.3` ESS/100); refreshing auxiliary draws degrades TV to `0.337`. Across `3` wet-lab `FLAb` cohorts, untuned `Factor-Augmented MH` reaches `27.9%` (`17.5%` on `VEGF G6`), outperforming default `ProteinGuide` (`23.1%`, `9.2%` `VEGF G6`; `4/5` seeds won on `VEGF G6`) while matching oracle-tuned `ProteinGuide` ($\beta=3.0$: `29.3%`, $p=0.398$ non-significant) without temperature tuning.
  - **Three-Landmark Epistasis**: Top-3 pairwise SVD explains `98.67%–99.97%` variance (`3.0–4.4×` call savings, double $\rho = 0.729/0.854/0.953$), while exposing $r=3$ ill-conditioning ($\kappa(\widehat{S}_B)\le 257.8$) and growing higher-order $H^{(3+)}$ (`0.15–0.35 σ_E` at $d=3$ $\to$ `0.43–2.03 σ_E` at $d=5$); as a global independence-MH proposal, landmark $F^{(2)}$ boosts acceptance to **`51.6%`** (vs `22.1%` $F^{(1)}$) and reaches **`16.3` ESS/100** (`+36%` over local MH).
  - **Cross-Lab Transfer vs. `CA-MAP` ($3\times 3$ Sweep)**: Across all `9` `(gamma, ridge)` `CA-MAP` configs on zero-leakage lineage-disjoint `GDPa1` Lab A $\to$ `Jain 2017` Lab B ($k\in\{4,8,16,32\}$), best `CA-MAP` achieves `1.577` mean NLL and `46.2%` Top-10% hit, whereas `POMA-Laplace (Coupled+Schur)` achieves **`1.478` mean NLL** and **`61.8%` Top-10% hit** (`60.0%–64.0%` across all $k$).
  - **End-to-End Nonlinear/LoRA Trunk Fine-Tuning + Post-Hoc `POMA-Laplace`**: On repertoire-pretrained `GDPa1` (5-fold lineage-disjoint), E2E LoRA fine-tuning + post-hoc Gauss–Newton `POMA-Laplace` improves Joint/Cond NLL (`1.568 -> 1.418`), Spearman (`0.162 -> 0.186`), and ECE (`0.069 -> 0.036`) with `93.4%` Cov95; conversely, on from-scratch `AIntibody` unseen lineages, unregularized LoRA overfits training residuals (`Cov95` `63.8%` / `59.6%`, `NLL 3.83 / 4.85`), confirming frozen-feature `POMA-Laplace` (`1.512` NLL, `94.7%` Cov95) is safer under severe unseen-lineage shift without pretraining.


## 10. Operational Stress Tests: Missingness, Native BLL Pareto, Adaptive Shrinkage, Pilot-Gated Fallback & Decision-Local Certificates (`scripts/23_run_missingness_bll_shrinkage_v6_audit.py`)

- **Missingness Stress Test on Complete 354-mAb `AIntibody` Pool (`440u`, `8` seeds)**:
  - `Complete (0%)`: `VOI-EB 0.660 ± 0.147`, `EVSI 0.628 ± 0.127`, `MOGP-cKG 0.664 ± 0.135`, `Indep 0.398 ± 0.120`.
  - `MAR-Expensive (50% SPR missing)`: **`VOI-EB` #1 at `0.544 ± 0.095` true leads/100u (`82%` retention, `0.201` obs)** vs `MOGP-cKG 0.402 ± 0.112` (`61%`), `EVSI 0.316`, `Indep 0.284`.
  - `MAR-CheapGate` & `MNAR-Unfavorable`: Coupled `VOI-EB` (`0.373 / 0.315`) & `EVSI` (`0.289 / 0.315`) outperform `Indep` (`0.114 / 0.114`) by `2.5–3.3×`, while `MOGP-cKG` (`0.520 / 0.487`, `97.4%` Cov95) shows higher resilience to severe selection-bias missingness via full per-step kernel refitting; observable 6-assay confirmations drop to `0.000–0.201` across missingness regimes, explaining the complete-vs-sparse pool yield gap.
- **Matched Native `MTLMPO-2026` BLL & MC-Dropout Pareto across All 27 Protein Datasets (`3` seeds)**:
  - `Coupled POMA-Laplace`: `1.254 ± 0.090` Joint NLL, `1.108` Schur NLL, **`#1` `0.159` Joint-Event Brier**, `12.0 ms` inference / `2.49 s` total.
  - Beats `Native BLL (sPCA)` (`1.429` NLL, $p=0.0112$, `20/27` wins, `0.172` Brier; `K>=5`: `0.764` vs `1.341`), `Native BLL (One-Hot)` (`1.390` NLL, `0.175` Brier), `Native MC-Dropout` (`1.340` NLL, `0.174` Brier), `Indep. POMA` (`1.459`), and `Tuned MOGP` (`1.512`).
  - Relative to `5× Deep Ensemble` (`1.150` NLL at `3.4×` training cost `8.43 s` / `4.1×` inference latency `49.3 ms`), single-pass `POMA-Laplace` wins Joint-Event Brier (`0.159` vs `0.166`, `17/27` wins, $p=0.069$) with matched top-5 decision utility ($p=0.23$).
- **Unseen-Lineage Failure Attribution & Zero-Leakage Adaptive Covariance Shrinkage ($\Sigma_\lambda(x) = (1-\lambda(x))\mathrm{diag}\,\Sigma(x) + \lambda(x)\Sigma(x)$)**:
  - Far unseen lineages drive unshrunk off-diagonal errors (`AIntibody` win rate `57.5% -> 26.3%`, far J-NLL `1.559` worse than Indep `1.524`; `GDPa1` `84.6% -> 8.5%`), while Schur conditioning on $m\in\{2,3\}$ cheap assays flips `AIntibody` wins to `66.3% / 66.0%`.
  - Inner-validation-fitted `Adaptive Logistic Shrinkage` automatically learns $\bar{\lambda}=1.00$ on pretrained `GDPa1` (`1.401` J-NLL) and $\bar{\lambda}=0.68$ on unseen-lineage `AIntibody` (`0.90` near $\to$ `0.73` mid $\to$ `0.41` far), achieving **`#1` Joint NLL (`1.647`)**, **`#1` Cond-3 NLL (`1.598`, $\rho=0.078$)**, **`#1` Cond-3 Box Brier (`0.0291`)**, and flipping far-lineage (`26.3% -> 66.7%`), overall unconditional (`46.2% -> 52.3%`), and Cond-3 (`64.6% -> 69.5%`; `73.4%` distance-monotone) win rates.
- **Pilot-Gated Structure-Adaptive Generation, LOCO `ProteinGuide` & Decision-Local Certificates**:
  - Real frozen `AbLang2+POMA` (`L=4` [256], `L=6` [729], live `L=8` [6,561]): pilot-gated adaptive and hybrid MH trigger `83%` automatic pilot fallback when real neural epistasis breaks uncertified global proposals (`0.879/0.961` TV), rescuing `Hybrid` to `0.211` TV (`L=4`), **`0.381` TV (`L=6`, beating `Local MH` `0.392`)**, and `-2.20` best energy on live `L=8` (vs `-6.69` uncertified global).
  - Controlled complexity & $H^{(3+)}$ sweep (up to `1.68M` states): pilot-gated adaptive MH achieves `31.4` ESS/100 (`7.3×` over `Local MH 4.3`) at $\alpha=0$, `19.9` (`6.2×` over `3.2`) at `L=8, A=6` (`1.68M` states), and triggers `50%` automatic fallback at rugged $\alpha=4.0$ (`4.9` ESS/100 vs collapsed uncertified global `0.6` at `1%` acc).
  - Strictly validation-selected (LOCO) `ProteinGuide`: untuned `Factor-Augmented MH` (`27.92%`) outperforms LOCO `ProteinGuide` (`27.36%`, `+0.56` pp, `5/6/4` seed W/T/L).
  - Decision-Local Post-Selection Certificate: **`320.1×` tighter** than uniform bounds (`0.0010` vs `0.318`, actual regret `0.00037`, `96.5%` coverage), certifying `76.0%` of rounds at **`99.3%` true empirical precision** while properly withholding premature certification on early sparse `AIntibody` rounds (`0.119` UB, `67.1%` runner-up separation).


---

## 11. High-Dimensional Vibrational & Tandem Mass Spectroscopy Suite (`scripts/28`–`30`)

Source files: `results/spectroscopy_track_a_vibrational.json`, `results/spectroscopy_track_b_massspecgym.json`, `results/spectroscopy_track_c_proteometools.json`.

- **Track A — Vibrational IR + Raman (`QM9S`, `3,600` molecules, `K = 1,024` wavenumbers, `3` scaffold seeds), Multimodal Schur (`Alberts et al. NeurIPS 2024`), & Experimental Mixtures (`RamanBench`)**:
  - **Forward Joint Density & Spectrometer Calibration Shift (`±7`, `±14 cm^-1`)**: `BandedLowRankSpectralHead` ($b=2, r=16$) achieves **`#1` Physical Joint NLL (`-0.430 ± 0.006`)** vs. `LowRankMVN` (`+0.005 ± 0.002`), `Indep. Gaussian` (`+0.983 ± 0.007`), `MSE` (`+1.045`), and `Cosine` (`+1.046`), and preserves `#1` calibration under `±7 cm^-1` (`-0.383` vs. `+0.047` `LowRankMVN`) and `±14 cm^-1` (`-0.247` vs. `+0.165`) jitter.
  - **Zero-Retraining Schur Conditioning**: Reconstructs aqueous H$_2$O-occluded IR windows (`1550–1720` & `3150–3650 cm^-1`) with **`-50.5%` lower MAE (`0.713 -> 0.353`)** and full IR from Raman with **`-36.9%` lower MAE (`0.775 -> 0.489`; `-37.1%` for `LowRankMVN`)**, whereas unshrunk `IR -> 13C-NMR + MS/MS` conditioning on only $n=140$ training molecules shows no gain (`2.347 -> 2.371` MAE, `+1.0%`).
  - **Real Experimental `RamanBench` Mixtures (`4,500` spectra each, `3` seeds)**: On `sugar_mixtures_low_snr` (4 sugars) and `bioprocess_substrates` (5 analytes), `Coupled POMA-Laplace` achieves **`#1` Joint NLL (`-0.320 ± 0.025` and `-0.411 ± 0.020`)** vs. classical `PLS` chemometrics (`+0.335` and `+0.412`) and `MLP MSE` (`+0.985` and `+1.014`) with high rank fidelity ($\rho = 0.958$ and $0.735$), and under $k=32$ instrument gain/baseline drift cuts NLL (`0.439` vs. `0.856`; `0.304` vs. `0.518`) and MAE (`0.027` vs. `0.066`; `0.387` vs. `0.550`) relative to unregularized gradient fine-tuning.
- **Track B — Small-Molecule MS/MS (`MassSpecGym` NeurIPS 2024 Spotlight, `9,000` train / `1,500` official MCES test spectra, `250` official formula-isomer retrieval pools, `K = 512`)**:
  - **Challenge 1 (Forward Simulation, `93.1%` zeros)**: `Indep. Tobit` (`Cosine = 0.295`, `Zero-Peak ECE = 0.0013`) and `Coupled POMA-Tobit (r=16)` (`Cosine = 0.292`, `Zero-Peak ECE = 0.015`, **`#1` Censored NLL `0.134` vs. `0.167`**, `-19.5%`) outperform `Cosine Head` (`0.288`, `ECE = 0.328`), `Indep. Gaussian` (`0.259`, `ECE = 0.417`), and `MLP MSE` (`0.181`).
  - **Challenge 2 (Official Formula-Matched Isomer Retrieval)**: `Coupled POMA-Tobit PMI` ranks **`#1` across every metric**: **`28.8%` Hit@1**, **`58.0%` Hit@5**, **`82.0%` Hit@20**, and **`0.431` Tanimoto@1**, beating `Indep. Gaussian` (`25.6%` / `48.0%` / `74.4%`), `CLIP-MS Contrastive` (`25.2%` / `47.6%` / `78.0%`), `Cosine Simulator` (`10.8%` / `37.2%` / `68.4%`), and uncoupled `Indep. Tobit PMI` (`1.2%` / `6.4%`).
- **Track C — Peptide MS/MS (`ProteomeTools / Prosit`, `8,500` train / `1,600` sequence-disjoint test peptides, `K = 174` aligned `b/y` ions)**:
  - **Forward 174-Ion Calibration & `y -> b` Schur Conditioning**: `Coupled POMA-Tobit (r=16)` cuts masked censored Joint NLL by **`-64.1%`** (`0.101 ± 0.005` vs. `0.280 ± 0.011` `Indep. Tobit`; `Cosine = 0.841–0.855`, `SA = 0.660–0.685`, `Zero-Ion ECE = 0.002–0.030` vs. `0.339–0.376` `Prosit SA` / `Indep. Gauss`), and zero-retraining `y -> b` Schur conditioning reduces unobserved `b`-ion MAE by **`-5.5%`** (`0.0905 -> 0.0856`, `SA 0.618 -> 0.626`).
  - **Isobaric Target–Decoy Retrieval & 20-AA MH Sequencing**: `Coupled POMA-Tobit PMI` achieves **`#1` Hit@5 (`19.1%` vs. `11.4%` `Prosit SA`)** and **`#1` Target–Decoy AUROC (`0.729 ± 0.009` vs. `0.666`)**, while `Exact MH` (`17.5% -> 36.9%` AA accuracy, `Mean log R = +0.25`) and `Factor-Augmented MH` (`Best log R = +2.42`, `0.22 Da` mass error) outperform `Uncorrected Gibbs` (`27.7%`, `Mean log R = -4.38`, `1.39 Da`).


---

## 12. Single-Cell, Proteogenomic, and Regulatory Multi-Omics Suite (`scripts/31`–`33`)

Source files: `results/multiomics_track1_singlecell_cite_multiome.json`, `results/multiomics_track2_cptac_proteogenomics.json`, `results/multiomics_track3_lentimpra.json`.

- **Track 1 — `OpenProblems` NeurIPS 2021 Human BMMC Single-Cell Multi-Omics (`GSE194122`, strict unseen sequencing Site 4)**:
  - **CITE-seq (`10,000` train Sites 1–2 / `2,500` val Site 3 / `3,500` test Site 4, `K = 134` ADT surface proteins)**:
    - Forward (`Exp O1a`): `Coupled POMA-MVN (r=12)` wins every metric: **`#1` Joint NLL `0.854`** (`POMA-Laplace 0.857`, vs. `Indep. Gauss 1.117`, `MLP MSE 1.237`, `Ridge 1.490`), **`#1` Pearson `0.596`** (vs. `0.591` MLP MSE, `0.496` Ridge), **`#1` Spearman `0.442`**, **`#1` CRPS `0.405`**.
    - Zero-Retraining 20-Marker Flow-Cytometry Schur (`Exp O1b`): Conditioning on 20 canonical flow-cytometry markers reduces unobserved 114-protein MAE by **`-10.6%` (`0.568 -> 0.507`)**, RMSE by **`-9.3%` (`0.814 -> 0.738`)**, and NLL by **`-13.0%` (`1.113 -> 0.968`)**.
    - Unseen Site 4 $k=32$ Calibration (`Exp O1c(i)`): `k=32 POMA-Laplace` achieves **`#1` NLL `0.826`** (`RMSE 0.704`, `-13.0%` vs. Zero-Shot `0.809`), whereas `k=32 Gradient FT` overfits NLL to `0.932` (`RMSE 0.689`).
    - Official `ADT -> scRNA-seq` Cell Modality Matching (`Exp O1c(ii)`, 256 unseen Site 4 cells): **`Coupled POMA-PMI`** achieves **`#1` FOSCTTM `0.0430`** (`-33.6%` vs. `CLIP-SingleCell 0.0648`, `Indep. Gauss 0.0584`, `Cosine 0.0617`), **`#1` Hit@5 (`42.2%` vs. `40.6%`)**, **`#1` Hit@20 (`80.9%` vs. `72.7%`)**, and **`#1` Median Rank (`7.0` vs. `8.0`)** (`Hit@1`: `14.1%` vs. `16.8%` CLIP).
  - **10x Multiome (`6,000` train / `1,500` val / `2,000` unseen Site 4 test, `K = 512` ATAC peaks, `61.0%` zeros)**: `Coupled POMA-Tobit` cuts Censored Joint NLL over `Indep. Tobit` (`0.947` vs. `0.971`), and Tobit censoring cuts Zero-Peak ECE by `7–26×` (`0.014` Indep. Tobit / `0.049` Coupled Tobit vs. `0.352` Indep. Gauss and `0.390` MLP MSE; Open-Chromatin AUROC `0.541–0.551`, Cosine `0.607–0.608`). Unpooled 512-peak `ATAC -> RNA` cell matching sits near chance (`FOSCTTM 0.50–0.52`), delineating the single-cell ATAC sparsity boundary.
- **Track 2 — `CPTAC` Harmonized Pan-Cancer Proteogenomics (`BRCA` `121` tumors + `LUAD` `106` tumors + `11,645` UniProt `ESM-2` sequences, `3` seeds)**:
  - **Gene-Disjoint `ESM-2` Protein Sequence + mRNA (`Exp O2a`, `3,000` human genes / `600` held-out test genes)**: Fusing `ESM-2` protein sequence with tumor mRNA boosts held-out protein-abundance prediction from `r = 0.566` (`mRNA only`, `Ridge 0.493`) and `r = 0.568` (`ESM-2 only`, zero mRNA) to **`r = 0.675` (`+0.109`)**, **`ρ = 0.637` (`+0.127`)**, `MAE 0.557`, and **`#1` Coupled BRCA+LUAD Joint NLL `0.750`** (vs. `0.814` mRNA-only and `0.843` ESM-2-only).
  - **Patient-Level $K=256$ MS Proteomics Panel (`Exp O2b`, `7.7%` genuine MS missingness)**: `Coupled POMA-Laplace` achieves **`#1` Masked Joint NLL (`1.388 ± 0.030`)** vs. `POMA-MVN` (`1.420`), `Ridge` (`1.468`), `MLP MSE` (`1.491`), and `Indep. Gauss` (`1.493`), while linear `Ridge` retains higher small-sample Pearson (`0.395` vs. `0.175–0.203`) at $n_{\text{train}} = 78$.
  - **Zero-Retraining MS Proteomics Schur (`Exp O2c`) & Cross-Cancer `BRCA -> LUAD` $k=16$ (`Exp O2d`)**: Observing `25%` / `50%` of the MS panel lowers unobserved protein MAE by **`-9.5%` / `-12.2%`** (`0.810 -> 0.733 -> 0.712`, NLL `1.488 -> 1.424 -> 1.394`). Under `BRCA -> LUAD` cancer-type shift, `k=16 POMA-Laplace` achieves **`#1` MAE `1.271`** (`-16.4%` vs. Zero-Shot `1.520`, vs. `1.355` Gradient FT) and cuts NLL from `3.207` to `1.923` (`1.863` Gradient FT).
- **Track 3 — `lentiMPRA` Regulatory Genomics (Agarwal et al., *Nature* 2025; `20,960` train / `3,092` val / `14,469` test 230-bp CREs, `K = 4` K562/HepG2 $\times$ fwd/rev)**:
  - **Forward Masked Density (`Exp O3a`)**: `Coupled POMA-MVN` (**`#1` Masked Joint NLL `0.222 ± 0.005`**) and `Coupled POMA-Laplace` (`0.245 ± 0.004`, `94.4%` Cov95) cut Joint NLL by **`-79.2%`** vs. `Indep. Gauss` (`1.068`, Pearson `0.541`, Diff-Spec AUROC `0.755`) and `CNN MSE` (`1.217`, Pearson `0.525`).
  - **Zero-Retraining Schur Conditioning (`Exp O3b`)**: Conditioning on forward-strand activity cuts reverse-strand MAE by **`-94.6%` (`0.584 -> 0.031`, NLL `1.129 -> -0.683`)**, and conditioning on `K562` activity cuts `HepG2` MAE by **`-48.7%` (`0.711 -> 0.365`, NLL `1.253 -> 0.753`, Pearson `0.686 -> 0.902`)**.
  - **Exact-Target 230-bp DNA Enhancer MH Design (`Exp O3c`, 20 seeds, High HepG2 / Low K562)**: **`Exact-Target MH`** achieves **`#1` Best Log-Target (`-11.02`)** and **`#1` Specificity Gain (`+0.194z`)** vs. `Greedy` (`-12.01`, `+0.153z`), `Uncorrected Gibbs` (`-13.39`, `+0.180z`, mean `-20.18`), and `Factor-Augmented MH` (`-14.42`, `+0.178z`).


- **Tier 1 Upgrades & Domain Baselines (`scripts/34_run_tier1_upgrades_and_baselines.py`, `results/tier1_upgrades_and_baselines.json`)**:
  - **CITE-seq `totalVI`-style `cVAE` Baseline (unseen Site 4):** `NLL = 0.993`, `r = 0.601`, `ρ = 0.451`, `FOSCTTM = 0.0557`, `Hit@20 = 73.0%` — `Coupled POMA-MVN` beats `totalVI-cVAE` by `-14.0%` NLL (`0.854`), `-22.8%` FOSCTTM (`0.0430`), and `+7.9 pp` Hit@20 (`80.9%`).
  - **10x Multiome `LSI-64` Cis-Topic Pooling (`8,000` ATAC peaks $\to$ `K=64` topics):** Rescues unseen Site 4 `ATAC -> RNA` cell matching from chance (`0.502` FOSCTTM unpooled) to **`0.1487` FOSCTTM / `45.7%` Hit@20** (`Indep. POMA`) and **`0.1638` FOSCTTM / `39.5%` Hit@20** (`Coupled POMA-MVN`), both beating **`CLIP-SingleCell`** (`0.1899` FOSCTTM / `37.1%` Hit@20).
  - **`CPTAC` `Skip-Linear POMA-Laplace` (`scripts/32`):** Bridges the small-$n$ ($n_{\text{train}}=78$) linear gap, matching `Ridge` Pearson (`0.395`) with **#1 MAE (`0.7535`)** and **`1.424 ± 0.023` Masked Joint NLL** (beating `Ridge 1.468`, `MLP MSE 1.491`, and `Indep. Gauss 1.493`).
  - **`lentiMPRA` Frozen `DNABERT-6` (`7,000` sequences):** `Coupled POMA-MVN` cuts Masked Joint NLL by `-78.7%` (`1.359 -> 0.289`; `POMA-Laplace 0.380`, `94.8%` Cov95) and `K562 -> HepG2` Schur cuts MAE by `-51.5%` (`0.604 -> 0.293`, `r = 0.671 -> 0.927`), while frozen mean-pooled embeddings dilute local TF motifs (`r = 0.248–0.256` vs. `0.531` dilated CNN), motivating end-to-end LoRA fine-tuning (`scripts/35`).


- **Tier 2 GPU Foundation-Model & Calibrated 3D+2D Hybrid Suite (`scripts/35`, `scripts/27`, `results/gpu_suite/gpu_exp5_tier2_fm_spec_multiomics.json`, `gpu_exp4_3d_and_dpo_baselines.json`)**:
  - **Calibrated `3D+2D Hybrid EGNN` on 8 TDC ADMET Endpoints (`3` scaffold seeds):** Adding fingerprint dropout + zero-leakage validation variance/logit temperature scaling completely eliminates raw NLL overfitting (`15.92 -> 1.154` regression NLL, `1.676 -> 0.541` toxicity NLL), achieving **#1 Mean Reg. MAE (`2.327` vs. `2.599` Point)**, **#1 Mean Reg. Spearman (`0.599` vs. `0.507`)**, **#1 Mean Reg. NLL (`1.154` vs. `1.212`)**, and **#1 Toxicity AUROC (`0.791` vs. `0.719`) & NLL (`0.541` vs. `0.589`)**.
  - **End-to-End GPU LoRA-`DNABERT-6` on Full `lentiMPRA` (`120,335` train / `14,469` test CREs, `cuda:0`):** More than doubles Pearson $r$ over frozen `DNABERT-6` (`0.248 -> 0.511`), achieves `0.292` Masked Joint NLL (`0.365` Laplace, **`94.7%` Cov95**), and cuts zero-retraining `K562 -> HepG2` Schur MAE by **`-46.9%`** (`0.769 -> 0.408`, Pearson **`0.675 -> 0.900`**).
  - **End-to-End GPU LoRA-`ChemBERTa` + 3-Layer `GIN` on `MassSpecGym` (`12,000` train / `250` isomer pools):** `E2E POMA-Tobit PMI` (`0.195` C-NLL) outperforms `E2E CLIP-MS` on `Hit@5` (`24.4%` vs. `22.0%`), `Hit@20` (`62.8%` vs. `61.2%`), and `Tanimoto@1` (`0.366` vs. `0.331`), while showing that explicit RDKit Morgan/2D descriptors (`58.0%` Hit@5) remain stronger than a 3-layer GIN on `12k` sparse MS/MS spectra.


- **Native Foundation-Model Head Upgrade & Bidirectional Two-BioFM Alignment (`scripts/36_run_two_biofm_scgpt_esm2_and_chemberta_ms.py`, `results/two_biofm_scgpt_esm2_and_chemberta_ms.json`)**:
  - **Frozen Pretrained `scGPT` (`tdc/scGPT`, 159/159 weights `strict=True`) Native Continuous Head Upgrade (unseen Site 4, `96 -> 32` masked genes):** `Coupled POMA-NLL + SoftRank` cuts Joint NLL from `4.336` (original `scGPT` MSE) to **`-0.069`**, lowers CRPS `-11.7%` (`0.266 -> 0.235`), restores 95% coverage (`88.9% -> 96.2%`), and enables zero-retraining 50%-mask Schur gene reconstruction (`-3.5%` to `-4.2%` MAE).
  - **Bidirectional `scGPT <-> ESM-2` via LogiCA Zero-Init `tanh(3g)` Cross-Attention:** Bit-exact Step-0 identity (`0.0e+00`), verified non-zero Step-1 gradients; Reverse `ESM-2+ADT -> scGPT` improves masked-mRNA NLL (`-0.030 -> -0.047`), Forward `scGPT -> ESM-2` reaches `1.052` J-NLL and `0.0914` FOSCTTM (`59.4%` Hit@20), and Bidirectional PMI doubles `Hit@1` (`1.6% -> 3.1%`).
  - **Bidirectional Discrete `ChemBERTa-77M-MLM` $\leftrightarrow$ Continuous Masked-Peak MS/MS Transformer (`MassSpecGym`, `120` official isomer pools):** Masked-peak `Coupled POMA-Tobit` cuts Censored NLL `-16.6%` (`0.253 -> 0.211`); zero-init `tanh(3g)` (`+0.148`) cross-attention cuts `ChemBERTa` SMILES MLM NLL by **`-41.4%`** (`1.083 -> 0.634`, `77.5%` Hit@5, `91.7%` Hit@20); combining both in **Bidirectional Two-BioFM PMI** more than doubles `Hit@1` to **`25.0%`** (vs. `11.7%` discrete-only, `5.8%` continuous-only) and jumps `Tanimoto@1` to **`0.389`** (`+49%` vs. `0.261`/`0.228`).


- **Surgical Contrastive, Masking-Ratio & Local-Mutation Ablations (`scripts/37_run_contrastive_masking_and_mutation_ablations.py`, `results/contrastive_masking_mutation_ablations.json`)**:
  - **Ablation A2 (`ChemBERTa-77M-MLM <-> MS/MS FM`, `120` official `MassSpecGym` pools):** Adding symmetric output-space InfoNCE ($\lambda=0.3$, diverse random negatives) lifts `Hit@1` **$4.8\times$ (`7.5% -> 35.8%`)**, `Hit@5` to **`76.7%`**, `Hit@20` to **`100.0%`**, and `Tanimoto@1` from `0.366` to **`0.525`** (trading `0.219` nats of generative MLM NLL `0.144 -> 0.363`). Under mass-sorted hard negatives, `Spectrum-anchored` InfoNCE (`19.2%` Hit@1, `75.0%` Hit@5) beats `SMILES-anchored` (`11.7%` / `36.7%`) by $>2\times$, while narrow homogeneous hard-negative batches underperform diverse random batches.
  - **Ablation B (`scGPT <-> ESM-2` Masking Ratio Sweep $p_{\text{mask}}\in\{25\%, 50\%, 75\%\}$):** `ESM-2+ADT` cross-attention achieves its largest absolute generative gain at `75%` gene masking (`5.159 -> 4.997`, `-0.162` nats), `-0.040` nats at `25%`, and `-0.018` nats (`r = 0.724 -> 0.731`) with `+InfoNCE(0.3)` at `50%`.
  - **Ablation C (`MTLMPO-2026` Single-Variable Mutation Batching, 6 libraries, 3 seeds):** Diverse random minibatches with **`Metric-Soft SoftRank`** achieve **#1 Global Spearman (`0.362`)** and **#1 Local 1–2-Mutation Sign AUC (`0.689`)** (vs. `0.311`/`0.679` Pure NLL and `0.351`/`0.682` Hard InfoNCE), whereas restricting batches purely to narrow Hamming-local mutation neighborhoods degrades both (`0.227` $\rho$, `0.594` AUC).

- **Reverse `scGPT | (ESM-2 + ADT)` Symmetry Diagnostic (`scripts/38_run_scgpt_reverse_alignment_unfrozen_head.py`, `results/scgpt_reverse_alignment_symmetry.json`, unseen Site 4 BMMC `N=256`):**
  - Replaced 320:1 concat ADT encoder with balanced `scGPT`-style additive+FiLM `ESM-2 + ADT` encoder and tested Frozen vs. Unfrozen `scGPT` POMA head (12-layer `scGPT` backbone 100% frozen) $\times$ $\lambda \in \{0, 0.3\}$ InfoNCE + 100%-masked symmetric reverse (`E`, `F`).
  - At `25%` masking, unfreezing the POMA head + InfoNCE(0.3) cuts masked-mRNA `J-NLL` from `0.108` $\to$ **`0.063`** (`r = 0.755`, `Cov95 = 95.6%`), while `tanh(3g)` collapses to `0.001` (`FOSCTTM = 0.500`) because 96/128 unmasked genes screen off cell-state MI ($I(\text{RNA}_{25\%}; \text{ADT} \mid \text{RNA}_{75\%}) \approx 0$).
  - At **`100%` masking** (mirroring Forward's 100%-masked ADT), `tanh(3g)` opens to `+0.362` (`E`) / `+0.311` (`F`), `+InfoNCE(0.3)` lifts `ADT -> RNA` correlation from `-0.061` to **`+0.206`** (`Cov95 = 95.9%`), exact marginal PMI (`axis=0`) lifts reverse retrieval above chance (`FOSCTTM = 0.474`, `Hit@20 = 10.5%`), and **Bidirectional Two-BioFM PMI** improves from `0.1722` (Table S71) to **`0.0953`** (`Hit@20 = 55.1%`, vs. `0.0878` Forward-only).

- **Final Methodological Validation Program (E1–E8, `scripts/40–46`):**
  - **E1 & E3 (`scripts/43`, `results/e1_e3_strict_alignment_and_lowdata.json`, 120 unique `MassSpecGym` molecules, 5 seeds):** Pure generative MLM + discrete output PMI (`A0`, 207k params) hits `18.3%` H@1 / `43.5%` H@5 / `0.319` MRR vs. `12.7%` CLIP (`A1`) and `12.7%` capacity-matched MLM+Latent (`A2`, 315k params); scoring `A2` with bidirectional output PMI lifts it to `19.0%` H@1. On E3 5-draw nested learning curves (`1%–100%`), `A0` leads log-AULC under both matched-epoch (`26.0%` H@1 / `0.371` MRR) and matched-step (`16.6%` / `0.262`) budgets.
  - **E2 (`scripts/40`, `results/distribution_family_alignment_ablation.json`, 14 configs $\times$ 3 seeds):** Unified observed-data `ObsNLL` rewards zero-aware families (`Hurdle Continuous`: `0.309` ObsNLL, `95.8%` Cov95, `77.5%` Bidir H@5; `Tobit`: `0.344–0.387`) while output contrast yields significant paired continuous H@1 gains across uncensored families (`+16.9%` Heterosc. Gaussian, `+21.9%` Coupled Gaussian, `+16.7%` Student-$t$ with `25.0%` Bidir H@1 / `0.487` Tan@1).
  - **E4 (`scripts/42`, `results/e4_scgpt_calibration_matched.json`, B0–B7 $\times$ 3 seeds):** Homoscedastic post-hoc calibration (`B1/B2`) fails (`+4.033`/`+3.038` J-NLL); post-hoc learned heteroscedastic variance (`B3`) recovers most marginal calibration (`+0.128` J-NLL, `0.245` CRPS, `95.1%` Cov95); jointly trained `B6` (Coupled NLL) achieves #1 overall (`+0.088` J-NLL, `0.325` MAE, `95.5%` Cov95) and beats post-hoc low-rank covariance `B4` by `-0.20` nats across `0%–75%` conditional observation fractions.
  - **E5.1 & Provenance (`scripts/44`, `results/e5_pilot_and_provenance_audit.json`):** Verified `MaskedPeakMSTransformer` (`907,016` params, `0` test spectrum/SMILES overlap with `MassSpecGym` test folds) and `EpiAgent` feasibility stop-criterion (`0` public HF checkpoints).
  - **E6 (`scripts/41`, `results/coupled_gmm_multimodal_inference.json`, 3 seeds):** `CoupledGMMDensityHead` ($K=3$) cuts synthetic 4D bimodal feasibility MAE $2.8\times$ (`0.1886 -> 0.0667`, J-NLL `1.132 -> 0.884`) and cuts unseen Site 4 BMMC J-NLL `-0.502` nats (`1.532 -> 1.030`) and analytical conditional NLL `-0.187` nats (`1.108 -> 0.921`).
  - **E7 (`scripts/45`, `results/e7_adaptive_bidirectional_weighting.json`):** Covariance-aware/inverse-variance weighting ($\alpha^\star = 0.290$ from repeated-mask noise) hits #1 `MassSpecGym` H@5 (`44.2%` vs. `40.8%` uniform), learned query gating hits #1 MRR (`0.293`, and `0.307` vs. `0.235` uniform at `50%` peak dropout), and inverse-variance beats uniform/clean-val on `CITE-seq` ADT dropout at `0%` (`0.1292`), `10%` (`0.1312`), and `75%` (`0.1685`).
  - **E8 (`scripts/46`, `results/e8_lambda_rank_pareto_and_temp.json`, 3 seeds):** Output PMI ($\lambda=0.01$: `22.2%` H@1 / `48.3%` H@5 / `0.356` MRR) and Output SoftRank ($\lambda=0.03$: `22.5%` H@1 / `45.6%` H@5 / `0.349` MRR) dominate Latent InfoNCE (`10.0%` H@1) on the Pareto frontier; in the 4$\times$4 $(\lambda,\tau)$ grid, $(\lambda=0.1, \tau=0.50)$ reaches **`26.7%` H@1 / `52.5%` H@5 / `0.391` MRR** at `0.999` MLM NLL ($R_{\mathrm{grad}} = 0.07$); on frozen `scGPT`, $R_{\mathrm{grad}} \le 0.57$ preserves optimal calibration/conditional NLL (`+0.066` J-NLL, `+0.413` CondNLL at $\lambda=0.01$; `0.230` CRPS at $\lambda=0.03$) while $R_{\mathrm{grad}} > 1$ degrades both.

- **Final Consolidation Program (E9–E11, `scripts/47–49`):**
  - **E9.2 (`scripts/49`, `results/e9_dreams_chemberta_alignment.json`, official 117.1M-param, 24M-spectra `DreaMS` $\leftrightarrow$ `ChemBERTa-77M-MLM`, 300 unique test molecules, 3 seeds):** Continuous POMA (`D3`, `HurdleContinuousDensityHead` + bidirectional PMI) beats the piecewise-uniform categorical control (`D1`) on every retrieval/MLM metric (`21.4%` vs. `19.2%` H@1; `51.9%` vs. `45.7%` H@5; `81.4%` vs. `73.9%` H@20; `0.361` vs. `0.322` MRR; `1.136` vs. `1.195` MLM NLL) and beats 117M `DreaMS` Latent CLIP (`D0`) on Hit@5 (`51.9%` vs. `50.3%`) and Hit@20 (`81.4%` vs. `75.7%`).
  - **E10 (`scripts/47`, `results/e10_definitive_retrieval_500uniq.json`, 500 untouched unique `MassSpecGym` test molecules, 5 seeds, val-selected $\lambda^\star=0.1,\tau^\star=0.5,\alpha^\star=0.5$, 10,000 bootstrap resamples):** `Adaptive Bidirectional POMA` reaches `30.3%` H@1 / `55.7%` H@5 / `86.3%` H@20 / `0.432` MRR (`+19.9%` H@1 vs. CLIP `[+16.4,+23.6]`, `+21.7%` vs. MLM+Latent, $p < 10^{-4}$; `+21.5%` vs. uncentered raw LL). Tie-aware E10.3 falsification matches exact chance (`4.18%` H@1) when context is removed and transparently flags a spectrum-agnostic SMILES-prior shift in discrete-only cross-attention, confirming that continuous spectral likelihood drives true spectrum-specific discrimination (`+6.0 pp` bidirectional lift; E10.4 `Hurdle Continuous` #1 `ObsNLL = 0.384`, `15.1%` H@1 / `34.0%` H@5 across 500 unique molecules).
  - **E11 (`scripts/48`, `results/e11_analytical_vs_neural_reconditioning.json`, 3 seeds):** Analytical Schur conditioning (`C3`) on frozen `scGPT` improves monotonically across `0%->75%` revealed genes (`-0.242 -> -0.372` NLL, `0.269 -> 0.242` MAE, `0.252 -> 0.195` CRPS) at **`333.4x` per-update speedup** (`13.0 ms` vs. `4,235.5 ms`; `4.6x` cumulative over 4 rounds), while neural reconditioning degrades (`-0.242 -> -0.099` NLL, `0.462` nats KL divergence from its own initial joint conditional law; sequential-vs-joint analytical discrepancy `6.36e-6`). On `QM9S`, analytical Schur beats an explicitly mask-conditioned neural predictor on both $\mathrm{H}_2\mathrm{O}$ occlusion (`1.231` vs. `1.877` NLL) and Raman$\to$IR (`1.526` vs. `3.028` NLL).


---

## E12–E15 Final Consolidation & Verification Suite (2026-11-29)

### E12 — Shortcut-Resistant Output-Space Alignment (`scripts/50_run_e12_shortcut_resistant_alignment.py`, `results/e12_shortcut_resistant_alignment.json`)
- **E12.1 (6-Condition Directional Falsification, 200 unique molecules):** Confirmed on both `ChemBERTa–DreaMS` and `ChemBERTa–MaskedPeakMS` that context-free subtraction `l_X(x|y) - l_X(x|empty)` leaves a spectrum-agnostic prior shift (`MaskedPeakMS` discrete MRR = `0.360` correct vs `0.362` globally shuffled vs `0.361` average spectral context; tie-aware spectrum removed = `0.124` MRR / `4.4%` H@1).
- **E12.2 (Context-Matched References R0–R4, $M \in \{4,16,64\}$, log-mean-exp vs. mean-log):** On the fixed T1 checkpoint, population/metadata/formula-matched references raise discrete Hit@1 from `11.0%` (R0) to `17.0%–20.0%` (R1) and `14.0%–17.0%` (R2/R3), with latency scaling linearly from `+16.9 ms` (`R4`, $M=1$) and `+67.3 ms` ($M=4$) to `+1076 ms` ($M=64$).
- **E12.3 (Shortcut-Resistant Contrastive Training T0–T4 on FRESH untouched `MassSpecGym_test_unique[620:920]`, 300 unique molecules, 3 seeds, 10,000-resample bootstrap CIs):**
  - `T0_mlm_only`: Disc `14.6%` H@1 / `0.270` MRR (`G_gl = -0.009`, $p=0.348$); Bidir `20.4%` H@1 / `45.9%` H@5 / `0.326` MRR (`G_gl = +0.045`).
  - `T1_original_random_infonce`: Disc `11.7%` H@1 / `0.207` MRR (`G_gl = +0.037`); Bidir `12.2%` H@1 / `31.0%` H@5 / `0.222` MRR (`G_gl = +0.067`).
  - `T2_within_formula_infonce`: Disc `12.0%` H@1 / `0.220` MRR (`G_gl = +0.007`); Bidir `16.7%` H@1 / `37.4%` H@5 / `0.273` MRR (`G_gl = +0.044`).
  - **`T3_context_matched_infonce` (Mixture Reference in Contrastive Loss):** **Disc `35.1%` H@1 / `0.456` MRR (`G_gl = +0.079 [+0.046, +0.112]`, $p < 10^{-4}$); Bidir `36.6%` H@1 / `57.0%` H@5 / `74.9%` H@20 / `0.464` MRR / `0.481` Tan@1 (`G_gl = +0.090 [+0.055, +0.124]`, $p < 10^{-4}$)**.
  - `T4_mixed_neg_matched_ref`: Disc `24.8%` H@1 / `0.361` MRR (`G_gl = +0.065`); Bidir `16.4%` H@1 / `34.2%` H@5 / `0.264` MRR (`G_gl = +0.049`).

### E13 — Pretrained Representation Leakage Audit (`scripts/51_run_e13_representation_leakage_audit.py`, `results/e13_representation_leakage_audit.json`)
- **DreaMS-117M:** E9.2 cross-modal `ObsNLL` predicts `Y | ChemBERTa(X)` without `DreaMS` input (zero leakage by construction). Within-spectrum 25%-window audit: `L1_fully_observed = 0.453`, `L2_peaks_removed = 0.455`, **`L3_strictly_withheld_obs_renorm = 0.450`**, `L4_shuffled = 0.500` (`+0.050` nats worse).
- **ChemBERTa-77M:** `L1_unmasked = 0.700` vs **`L3_strictly_masked = 1.877`** vs `L4_shuffled = 7.020`.
- **Frozen scGPT (Site 4 BMMC):** `L1_unmasked = -0.719` (`0.1664` MAE) vs **`L3_strictly_masked = -0.014`** (`0.2964` MAE) vs `L4_shuffled = +1.771` (`0.5819` MAE).

### E14 — Masking-Distribution-Matched Neural Reconditioning (`scripts/52_run_e14_mask_matched_neural_reconditioning.py`, `results/e14_mask_matched_neural_reconditioning.json`)
- **Frozen `scGPT` (3 seeds, Site 4 BMMC, fixed 8 target genes, `0% -> 75%` revealed):**
  - `M1_orig_neural_fixed_mask`: NLL `+6.436 -> +6.421`, MAE `0.279 -> 0.330`, CRPS `0.256 -> 0.282`.
  - `M2_mask_matched_neural`: NLL `-0.771 -> -0.779`, MAE `0.163 -> 0.166`, CRPS `0.145 -> 0.145`.
  - `M3_indep_poma_var_mask`: NLL `-0.760 -> -0.767`, MAE `0.166 -> 0.167`, CRPS `0.148 -> 0.147`.
  - `M4_coupled_poma_neural_fwd`: NLL `-0.780 -> -0.779`, MAE `0.163 -> 0.166`, CRPS `0.145 -> 0.147`.
  - **`M5_coupled_poma_analytical_schur` (exact same checkpoint as M4):** **NLL `-0.780 -> -0.784` (#1), MAE `0.163 -> 0.160` (#1, only method improving monotonically), CRPS `0.145 -> 0.140` (#1)**, at **`76.5x` (`B=1`: `0.39 ms` vs `30.1 ms`), `453.2x` (`B=32`: `1.26 ms` vs `572.9 ms`), and `751.8x` (`B=128`: `4.21 ms` vs `3,166.0 ms`)** per-update speedup (`3.85x–3.98x` cumulative over 4 rounds).
- **`QM9S` Spectroscopy (3 seeds, scaffold split):** On structured occlusion masks known at training time, mask-matched nonlinear MLP `M2` (`0.345` NLL / `0.304` MAE on $\mathrm{H}_2\mathrm{O}$; `0.507` / `0.368` on Raman$\to$IR) outperforms linear-Gaussian Schur `M5` (`1.129` / `0.346`; `1.477` / `0.468`), which in turn beats i.i.d.-masked neural `M1` (`2.051` / `0.376`; `3.023` / `0.485`).

### E15 — Unified Single-Checkpoint Evaluation (`scripts/53_run_e15_unified_checkpoint.py`, `results/e15_unified_checkpoint.json`)
- **Single `ChemBERTa-77M` $\leftrightarrow$ `117M DreaMS` checkpoint (`LowRankMVN` 64-band head, 200 fresh untouched unique molecules, 3 seeds, zero task-specific retraining):**
  - `U0_masked_ll_only`: `12.3%` H@1, `34.7%` H@5, `0.245` MRR (`G_gl = +0.029`, 50%-drop MRR `0.257`), Recon NLL `0.618`, Cov95 `90.7%`, Schur `2,302x` faster.
  - `U1_latent_contrastive`: **`35.2%` H@1, `59.5%` H@5, `0.472` MRR (`G_gl = +0.194`, 50%-drop MRR `0.464`)**, Recon NLL `0.591`, Cov95 `91.3%`, Schur `3,066x` faster.
  - **`U2_output_context_matched_contrastive`:** `26.7%` H@1 (+14.4 pp vs U0), `50.2%` H@5 (+15.5 pp), `0.383` MRR (`G_gl = +0.082`, 2.8x U0; 50%-drop MRR `0.397`), **#1 Recon NLL `0.572`**, **#1 Cov95 `91.5%`**, Schur W95 tightens `0.995 -> 0.924` at `95.3%` coverage, **`2,835x` faster** than `DreaMS` re-encoding.
