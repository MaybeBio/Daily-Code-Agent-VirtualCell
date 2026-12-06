# Experiment Log: POMA & LogiCA-POMA

## Contribution (One Sentence)
We introduce **Probabilistic Output-space Multimodal Alignment (`POMA`)** and its unified discrete–continuous extension **`LogiCA-POMA`**, aligning biological foundation models and language models in the native probability space of experimental measurements—via Jacobian-aware densities, low-rank + diagonal Woodbury/Schur multivariate heads, and unit-invariant PMI likelihood-ratio ranking—to enable calibrated single-pass prediction, exact assay-triage conditioning, and Pareto-guided molecular and antibody co-design.

---

## Experiments Run (Claim-to-Evidence Map)

### Experiment 1: Empirical Gaussianity, Tail Behavior & Cross-Assay Covariance Audit
- **Claim tested**: Canonical monotone coordinate transformations ($\log_{10}$, logit, Yeo–Johnson) paired with exact analytical Jacobians $\log |T_k'(v_k)|$ render continuous pharmacokinetic assays near-Gaussian while isolating heavy-tailed/censored clinical antibody liabilities (`Purity`, `SEC %Monomer`, `SMAC`, `CSI-BLI`) and exposing strong cross-property coupling ($\rho$ up to $+0.785$ on `GDPa1`, $-0.740$ on compounds, $-0.547$ on `AIntibody` RBD affinity vs. hydrophobicity).
- **Setup**: `46,200` canonicalized compounds across `22` TDC ADMET endpoints (`9` continuous, `13` binary); `246` `GDPa1` clinical mAbs (`13` assays); `137` `Jain 2017` clinical mAbs (`12` assays); `686` `AIntibody` paired `(VH, VL)` SARS-CoV-2 RBD mAbs (`10` continuous + `5` categorical assays). Transformations fitted strictly on training splits.
- **Key result**: $|$Skewness$|$ drops from up to `24.00` (`VDss`) and `11.93` (`Half-Life`) to `<= 0.38` across all `9` continuous ADMET endpoints; omitting $\log|T_k'|$ under a $1000\times$ unit shift (`mg/L -> ug/L`) inflates test NLL from `1.278` to `8.186` (`+6.91` nats).
- **Result files**: `results/data_and_distribution_audit.json`, `results/robustness_and_alpha_ablations.json`
- **Figures / Tables**: `Figure 2a`, `Table 7` (Appendix), `Figure S1a`

### Experiment 2: Small-Molecule Property Prediction & Single-Pass Calibration on TDC ADMET
- **Claim tested**: Aligning `SELFormer` and `Qwen3-0.6B` in calibrated output density space with PMI-centered ranking (`POMA-Rank`) outperforms scalar MSE heads, numeric-token LLMs, Wasserstein regression (`Regress-Don't-Guess`), latent contrastive alignment, and $5\times$ heteroscedastic deep ensembles on scaffold-split generalization while delivering calibrated uncertainty in one forward pass.
- **Setup**: `22` TDC ADMET endpoints $\times$ `5` scaffold seeds (`12` models + `Student-t` / `GMM` / `LowRankMVN` ablations); paired bootstrap (`5,000` resamples) + one-sided Wilcoxon signed-rank tests.
- **Key result**: `POMA-Rank (SELFormer)` achieves **#1 overall average rank (`4.18 ± 0.52`)**, significantly beating `5x Deep Ensemble` (`5.55 ± 0.53`, $p = 0.024$), `Gaussian/categorical head` (`5.59 ± 0.30`, $p = 0.0055$), `MSE language` (`5.86 ± 0.53`, $p = 0.0086$), `Regress-Don't-Guess` (`7.68 ± 0.46`, $p = 0.0017$), `Numeric-text LLM` (`8.73 ± 0.43`, $p = 1.28e-4$), and `Latent contrastive` (`9.59 ± 0.59`, $p = 1.33e-4$). `POMA-Rank (Hybrid)` achieves **#1 calibration** (`NLL = 1.132`, `CRPS = 0.416`, `95.6%` conformal coverage, `Sel. MAE@80% = 0.544`); `POMA-LowRankMVN` cuts 5-property joint NLL from `1.797 -> 1.311`.
- **Result files**: `results/admet_benchmark_results.json`, `results/statistical_significance_summary.json`
- **Figures / Tables**: `Figure 2b`, `Table 2`, `Table 5`, Appendix `Tables 8–10`

### Experiment 3: Sample-Efficient Molecular Optimization Across All 23 PMO Oracles
- **Claim tested**: Combining target-region log-probability $\log \mathbb{P}_\theta(Y \in \mathcal{R} \mid X)$ with PMI likelihood-ratio candidate ranking prevents out-of-support surrogate exploitation under a strict `10,000`-oracle-call budget.
- **Setup**: All `23` PMO tasks $\times$ `3` seeds (`10,000` calls/run); `6` controlled live surrogates sharing identical `SELFormer + SELFIES` mutation/crossover mechanics (`100%` chemical validity) + `3` published PMO reference optimizers (`REINVENT`, `Graph GA`, `GP BO`).
- **Key result**: `POMA-Rank` achieves **`0.575 ± 0.006` Mean AUC Top-10 (`Sum = 13.235`, `Final Top-10 = 0.662`)**, beating all controlled surrogates (`POMA-MLM = 0.566`, `RdG = 0.565`, `MSE = 0.565`, `SELFormer = 0.564`, `STONED = 0.504`, $p = 1.19e-7$) and **surpassing published `GP BO` (`0.571`, `Sum = 13.143`)**, while solving needle-in-a-haystack `Valsartan SMARTS` (`0.107` vs `0.000` for all non-POMA surrogates).
- **Result files**: `results/pmo_optimization_results.json`, `results/statistical_significance_summary.json`
- **Figures / Tables**: `Figure 2c`, `Table 3`, Appendix `Table 11`

### Experiment 4: Decontaminated Antibody Pretraining, Few-Shot Clinical Transfer, Schur Conditioning & Wet-Lab Editing
- **Claim tested**: Pretraining `POMA` on repertoire-scale computational biophysics transfers sample-efficiently to scarce clinical antibody panels, supports exact $\mathcal{O}(|S|r^2+r^3)$ Schur-complement triage conditioning without retraining, and guides multi-property closed-loop antibody editing validated on wet-lab mutational libraries.
- **Setup**: `141,916` native sequences $\times$ `102` properties (`<85%` $k$-mer/Fv identity decontaminated against all clinical test mAbs) $\to$ `GDPa1` (`246` mAbs $\times$ `13` assays) and `Jain 2017` (`137` mAbs $\times$ `12` assays) across $k \in \{8, 16, 32, 64\}$ (`5` seeds) and `4` backbones (`ESM-2-35M`, `ESM-2-150M`, `AntiBERTy`, `AbLang2-Paired`); `30` high-risk `GDPa1` seeds + `4` `FLAb` wet-lab mutational panels.
- **Key result**: `POMA-Rank` achieves **#1 average rank (`2.38`)** (`k=32` Spearman `0.225` vs `0.171` scratch, `TAP = 0.138`, `Aggrescan3D = 0.067`); `POMA-LowRankMVN` achieves **#2 rank (`2.75`)**, monotonic Schur triage conditioning (`MAE: 0.741 -> 0.727 -> 0.720`, `NLL: 1.425 -> 1.409 -> 1.395`), **$2\times$ strict target hit rate (`0.067` vs `0.033`)**, and **#1 wet-lab hit enrichment (`0.525` vs `0.475` classifier guidance)**; `POMA-StudentT` reaches `0.293` Spearman on `Jain 2017` ($k=64$) and `0.691` MAE on censored spikes; `AbLang2-Paired` reaches `NLL = 1.610`, `CRPS = 0.540` at $k=64$.
- **Result files**: `results/antibody_fewshot_results.json`, `results/antibody_generation_results.json`, `results/robustness_and_alpha_ablations.json`
- **Figures / Tables**: `Figure 3a–c`, `Table 4`, `Table 5`, Appendix `Tables 12–14`

### Experiment 5: Unified Discrete–Continuous Contextualization (`LogiCA-POMA`) on `AbRank` & `AIntibody` SARS-CoV-2 RBD Co-Design
- **Claim tested**: Unifying native residue-logit modulation (`LogiCA`) with coupled continuous/categorical density alignment (`POMA`) generalizes across `<50%` homology-disjoint antigens on `AbRank` and resolves the clinical affinity–hydrophobicity antagonism on `AIntibody` SARS-CoV-2 RBD antibodies.
- **Setup**: (A) `AbRank` (`<50%` antigen, `<80%` clonal lineage; `21,836` train, `1,010` test, `583` cross-clone candidate pairs over $y_{12}\in\{-1,0,+1\}$, `3` seeds); (B & C) `AIntibody` (`686` paired `(VH, VL)` RBD mAbs $\times$ `10` continuous + `5` 3-state categorical assays, `32,059` display clones, `5` stratified folds; `24` high-liability `27F/28F/47F` seeds for closed-loop CDR co-design).
- **Key result**: On `AbRank`, `LogiCA-POMA` achieves **#1 Sign AUC (`0.592 ± 0.043`), #1 3-Class Ordinal AUC (`0.625 ± 0.037`), and #1 Cross-Clone Candidate AUC (`0.553 ± 0.011`)** while `POMA-Rank` leads Impact AUC (`0.899 ± 0.001`). On `AIntibody` (where `SPR pKd` vs `-HIC RT` has $\rho = -0.547$ and only `5.4%` of mAbs have $K_D \le 1\,\mathrm{nM}$ with `0` flags), `LogiCA-POMA` achieves **#1 10-assay joint NLL (`2.227 ± 0.124` vs `3.041` independent)**, monotonic Schur conditioning (`SPR NLL: 0.905 -> 0.884 -> 0.862`; `KinExA NLL: 2.750 -> 2.566`), **#1 Co-Optimal Lead AUROC (`0.922`)**, **#1 cleanest Top-15 developability (`0.33` flags vs `2.93` `LogiCA` and `1.93` `AbLang2 Ridge`)**, and **#1 closed-loop CDR co-design joint gain (`+0.55z`: `+0.33z` RBD affinity + `+0.22z` developability, `+33%` over `POMA`)**.
- **Result files**: `results/logica_poma_aintibody_results.json`
- **Figures / Tables**: `Figure 4a–d`, `Table 6`, Appendix `Tables 15–18`

### Experiment 6: Extended Output Heads (`Tobit`, `Kumaraswamy`, `LowRankMVT`, `ZINB`), `Graph GA + POMA-Rank`, Active Triage & IMGT Regional Attention
- **Claim tested**: Specialized output-space distributions (`TobitDensityHead`, `KumaraswamyDensityHead`, `LowRankMVTDensityHead`, `ZINBDensityHead`), replicate-noise-aware continuous `SoftRank` ($\mathcal{L}_{\textsc{POMA}}^{\mathrm{soft}}$), fragment-crossover `Graph GA + POMA-Rank` acquisition, single-pass `LowRankMVT` active triage, and $R=8$ IMGT regional cross-attention resolve boundary censoring, $[0,100]\%$ support leakage, epistatic screening surprise, generator grammar limits, and pooled-sequence opacity.
- **Setup**: `5`-fold evaluations across `AIntibody` (`686` RBD mAbs with `137` LLOQ non-binders + `1,600` Dataset 2 NGS display clones), `GDPa1` (`246` mAbs $\times$ `13` assays), `Jain 2017` (`137` mAbs $\times$ `12` assays), and TDC `PPBR_AZ`; `23` PMO oracles $\times$ `3` seeds (`10,000` calls) for `Graph GA + POMA-Rank`; `5`-round sequential active triage ($k \in \{8, 16, 24, 32, 48, 64\}$).
- **Key result**: `POMA-Tobit` achieves `#1` censored NLL (`1.309` vs `2.056` drop-censored) and `#1` binder AUROC (`0.920`) on `AIntibody` and `#1` Spearman (`0.597`) on `GDPa1 PR_Ova`; `POMA-Kumaraswamy` achieves `#1` physical NLL (`3.334`) with `0.0%` out-of-bounds mass on `PPBR` (vs `19.5%` OOB for unbounded Gaussian); `POMA-LowRankMVT + SoftRank` cuts high-surprise outlier Schur NLL by `-55.5%` (`3.784 -> 1.685`) on `GDPa1` and `-82.1%` (`8.867 -> 1.591`) on `Jain`; `Graph GA + POMA-Rank` reaches **`0.676 ± 0.005` Mean AUC Top-10 (`Sum = 15.549`)**, beating `Graph GA (live)` (`0.628`) on `21/23` tasks ($p = 3.66 \times 10^{-5}$) and published `REINVENT` (`0.614`); `1x POMA-MVT` active triage achieves `#1` held-out Spearman on `GDPa1` (`0.252`) and `AIntibody` (`0.264`); `POMA-ZINB` achieves `#1` NGS count NLL (`2.473` vs `13.638` Poisson) and `#1` zero-shot Dataset 3 SPR transfer (`0.335`, sub-$1\,\mathrm{nM}$ `P@25 = 89.6%`); and $R=8$ IMGT regional cross-attention improves multi-assay Spearman by `3.0x` (`0.266` vs `0.087`).
- **Result files**: `results/icml_extended_experiments.json`, `results/pmo_optimization_results.json`, `results/statistical_significance_summary.json`
- **Figures / Tables**: `Figure 2c`, `Figure S2a–d`, `Table 3`, Appendix `Tables S10–S12`

---

## Figures Inventory
| Filename | Role in Narrative | Target Section |
| :--- | :--- | :--- |
| `figures/fig1_poma_architecture.pdf` | 3-column architectural overview (`Latent Contrastive` vs `Point / Token Head` vs `POMA / LogiCA-POMA`) | Abstract / Intro |
| `figures/fig2_distribution_admet_pmo.pdf` | Transform audit (`a`), 22-endpoint TDC ADMET rank (`b`), and 23-oracle PMO optimization incl. `GraphGA+POMA 0.676` (`c`) | Experiments 4.1 (`Figure 2`) |
| `figures/fig3_antibody_fewshot_and_design.pdf` | `GDPa1` few-shot scaling (`a`), Schur triage conditioning (`b`), and `FLAb` wet-lab design (`c`) | Experiments 4.2 (`Figure 3`) |
| `figures/fig4_logica_poma_aintibody.pdf` | `AbRank` 3-state generalization (`a`), `AIntibody` Schur conditioning (`b`), RBD Pareto frontier (`c`), and CDR co-design (`d`) | Experiments 4.3 (`Figure 4`) |
| `figures/figS1_robustness_and_alpha.pdf` | Prompt/unit falsification (`a`) and PMI $\alpha^\star$ precision-weighting verification (`b`) | Appendix (`Figure S1`) |
| `figures/figS2_distributions_active_interpretability.pdf` | `Tobit` & `MVT+SoftRank` outlier NLL (`a`), 5-round active triage (`b`), `ZINB` display-to-SPR transfer (`c`), and IMGT attention (`d`) | Appendix (`Figure S2`) |

## Honest Negative Results & Scope Boundaries Documented
- Sequence-only `SELFormer` trails `2D Morgan + RDKit GBDT` on bulk physicochemical partition tasks (`Lipophilicity`, `Toxicity`), motivating `POMA-Rank (Hybrid)`.
- While coupling `POMA-Rank` with fragment crossover (`Graph GA + POMA-Rank`) lifts 23-task PMO `AUC Top-10` to `0.676`, purely local `SELFIES` point-mutation proposals (`0.575`) remain bounded by step-size locality on complex structural isomers.


## Track G: Strictly Controlled `MSE vs. NLL` Ablation & 12-Step Iterative `Gibbs-Style Sampling` (`scripts/12_run_mse_nll_and_gibbs_experiments.py`)
- **Controlled 5-Rung `MSE vs. NLL` Ladder**:
  - Holding encoder, LLM prompt projector, train-fitted transforms $T_k$, data splits, and optimizer schedule strictly fixed across `POMA-MSE` ($\sigma_k \equiv 1$), `POMA-MSE + SoftRank`, `POMA-NLL` (learned $\sigma_{\theta,k}$), `POMA-NLL + SoftRank`, and `POMA-LowRankMVN + SoftRank` demonstrates that learning calibrated heteroscedastic variances unlocks selective prediction (`Sel. MAE@80%` drops `0.695 -> 0.669` on ADMET, `0.912 -> 0.834` on `GDPa1`, and `0.448 -> 0.394` on `AIntibody`) and lifts top-15 co-optimal lead precision on `AIntibody` 8-fold (`6.7% -> 53.3%`, cutting clinical flags from `1.80 -> 0.40`).
- **12-Step Iterative `Gibbs-Style Sampling` on 24 RBD Seeds (`AIntibody`)**:
  - Guiding `LogiCA` Gibbs trajectories with mean-only `POMA-MSE` ($\sigma_k \equiv 1$) over-optimizes affinity (`+0.323z`) at the expense of developability (`+0.155z`, `16.7%` co-optimal hit rate), whereas coupled `LogiCA Gibbs + POMA-LowRankMVN` (`LogiCA-POMA`) balances the negative affinity--HIC coupling ($\rho = -0.547$) to achieve the highest iterative joint gain (`+0.504z`), highest sequence diversity (`2.52`), and `25.0%` co-optimal hit rate (`100%` canonical cysteine preservation).

## Track H: Regression Transformer (`RT`; Born & Manica, *Nature Machine Intelligence* 2023) Baseline Across All 5 Tasks (`scripts/13_run_regression_transformer_all_tasks.py`)
- Implemented `RegressionTransformerBaseline` in `src/poma/models/architecture.py` (with numeric-magnitude embeddings $\phi_{\mathrm{NE}}$, alternating PLM/PLP masked objective, and property-token conditioned sequence generation) and benchmarked across all 5 suites:
  - **TDC ADMET (22 endpoints)**: `Avg. Rank = 8.41 ± 0.44` (Wilcoxon $p = 2.41 \times 10^{-4}$ vs `POMA-Rank` `4.18 ± 0.52`), `NLL = 1.242`, `CRPS = 0.456`, `ECE = 0.047`, `Sel. MAE@80% = 0.624`.
  - **PMO (23 tasks, 10k calls)**: `Mean AUC Top-10 = 0.566 ± 0.004` (`Sum = 13.026`), outperforming `Numeric-Text LLM` (`0.556`) and `RdG` (`0.561`) while trailing `POMA-Rank` (`0.575`) and `Graph GA + POMA-Rank` (`0.676`).
  - **Clinical Antibodies (`GDPa1`, `Jain`, `FLAb`)**: `GDPa1` $\rho = 0.157$ and `Jain` $\rho = 0.160$ at $k=32$ (`Overall Rank = 6.88`), `FLAb` `Valid = 0.833`, `Hit = 3.3%`, `Wet-Lab = 0.400`.
  - **AbRank (`unseen_ag`) & AIntibody RBD**: `AbRank` `Ordinal AUC = 0.572 ± 0.002`; `AIntibody` `SPR` $\rho = 0.742 ± 0.029$, `5-Dev` $\rho = 0.486 ± 0.015$, `Joint NLL = 3.124`, `P@15 = 0.200`; 12-Step `RT Gibbs`: `Joint` $\Sigma\Delta z = +0.362 ± 0.098$, `Hit = 12.5% ± 6.8%` vs `25.0% ± 9.0%` for `LogiCA-POMA`.

