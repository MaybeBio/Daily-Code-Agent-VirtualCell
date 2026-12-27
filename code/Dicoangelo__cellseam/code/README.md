# CellSeam

[![CI](https://github.com/Dicoangelo/cellseam/actions/workflows/ci.yml/badge.svg)](https://github.com/Dicoangelo/cellseam/actions/workflows/ci.yml)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Dicoangelo/cellseam/blob/main/notebooks/cellseam_v2_dual_pathway_colab.ipynb)
[![Lean 4.12](https://img.shields.io/badge/Lean%204.12-26%20Theorems%20%7C%200%20Sorry-4c1)](lean/CellSeam/)
[![Z3 QF_NRA](https://img.shields.io/badge/Z3%20QF__NRA-12%2F12%20Proofs-blue)](cellseam/formal_z3.py)
[![Receipts](https://img.shields.io/badge/Ed25519%20%2B%20Merkle-10%2F10%20VALID-brightgreen)](results/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**Proof-Carrying Epistemic and Geometric Compiler for Virtual Cell Foundation Models (Arc Stack) and Tabular Foundation Models (Palla et al.)**

CellSeam diagnoses and resolves four mathematically unified **Representation-Context Seams** governing both biological foundation models ([Arc Institute Stack](https://github.com/ArcInstitute/stack), 149M cells, 629M params) and frozen tabular foundation models ([Palla et al.](https://github.com/royerlab/tfm-perturbation), TabICL v2 / TabPFN 2.6) across all four biological perturbation scales:

1. **Scale 1 (Single-Cell Cross-Cell-Type Transfer & Stack-vs-TabICL Routing):** Control-only PCA erases induced drug/cytokine programs in `ker(P_ctrl)` (`70.1%` to `79.7%` Prior-Fill Ratio on Kang 2018 PBMC IFN-beta, `69.2%` on Haber 2017 intestinal pathogens), imposing an irreversible floor `relMSE >= PFR`. `CellSeam-RN-OT` restores the orthogonal mean shift and matched single-cell dispersion using strictly test-time-admissible inputs `(src_ctrl, tgt_ctrl, src_pert)` with zero target leakage, while our zero-parameter Leave-One-Donor-Out (LODO) Epistemic Router unifies Stack and TabICL on OpenProblems 2023.
2. **Scale 2A (Pseudobulk Perturb-seq NMF Paradox, Palla Appendix G.2):** Palla's `_shift_nonneg` adds an artificial constant shift `s` to signed perturbation effects, injecting quadratic bias `(1 - beta)^2 * s^2` (Lean Thm 10) and off-diagonal Gram cross-term error `2 * g_12 * e_1 * e_2` (Lean Thm 9). CellSeam's zero-shift `GramCalibratedDualConeBasis` + strictly out-of-fold cosine-invariant Pythagorean calibration + OOF convex hybrid beats both `Palla Shifted-NMF` and `Palla PCA` across all four official Arc PIE cell lines.
3. **Scale 2B (Support-Set Redundancy & Stack Prompting, Palla Appendix G.1 & `STACK-SEAM-04`):** Naive 16-PC Euclidean FPS picks extreme outliers that blow up on high-redundancy manifolds (`RPE1`) and distort Phenocopy AUROC. `select_mp_dopt` pairs Marchenko-Pastur spike denoising with Sherman-Morrison D-optimal log-det maximization (Lean Thms 20-22) and signal-tilted RKHS Kernel Herding, accompanied by an a priori `Curation Advantage Index`.
4. **Scales 3 & 4 (Low-SNR Shrinkage & Compositional Simplex Conservation):** Deployable input-only `Lean Thm 16` Empirical-Bayes shrinkage improves both full-test and weak-effect strata with exact cosine invariance (`0.0000` cosine loss), and `Aitchison CLR-Simplex` transport (Lean Thms 12, 14) enforces `0.0%` negative cell-type proportions (`|sum(p) - 1| <= 4.44e-16`) while beating both unconstrained PCA and Euclidean simplex-projected PCA across all metrics.

---

## Verified Scorecard (100% Grounded in Sealed Ed25519 + RFC 6962 Merkle Receipts)

Every number below is read directly from cryptographically sealed JSON receipts in [`results/`](https://github.com/Dicoangelo/cellseam/blob/HEAD/results) verified offline via `cellseam verify-receipts results/*_sealed.json`.

### Formal Verification & Static Code Audit
| Artifact | Verified Result | Sealed Receipt |
| :--- | :--- | :--- |
| **Tier-A Lean 4.12 + Mathlib** | `26` theorems across 5 modules (`Prelude`, `NullspaceSeam`, `ObliqueNMFParadox`, `SimplexAndRouting`, `V2TransductiveAndFusion`), `0 sorry`, `0 warnings`, strictly standard axioms `{propext, Quot.sound, Classical.choice}` | `results/formal_verification_sealed.json` |
| **Tier-B Z3 5.5.0 QF_NRA** | `12 / 12` two-phase `SAT -> UNSAT` formal proofs with explicit rational witnesses | `results/formal_verification_sealed.json` |
| **ArcInstitute/stack Audit** | `6` line-pinned code/epistemic seams (`inference.py:159, 166, 230, 613, 699-703`; `losses.py:65`), including formal Lean Thm 19 + Python crash reproducer for `STACK-SEAM-05` (`unmask_rate < 0`) | `results/stack_code_audit_sealed.json` |

### Scale 1: Single-Cell Cross-Cell-Type Transfer & OpenProblems LODO Router
*Receipts: `results/singlecell_benchmark_sealed.json`, `results/palla_audit_sealed.json` | Figure: [`paper/figures/fig1_scale1_nullspace_router.png`](https://github.com/Dicoangelo/cellseam/blob/HEAD/paper/figures/fig1_scale1_nullspace_router.png)*

| Benchmark (Backend) | Palla Ctrl-PCA + OT | RN-OT Mean-Only (`eta=0`) | **CellSeam-RN-OT** | Gain vs Palla OT |
| :--- | :---: | :---: | :---: | :--- |
| **Kang 2018 PBMC (Live TabICL v2, k=16, PFR=79.7%)** | Pearson `0.3732`, R2 `0.1372`, EDist `20.10`, eRank `0.051` | Pearson `0.8374`, EDist `17.35`, eRank `0.053` | **Pearson `0.8170`, R2 `0.6501`, EDist `2.65`, eRank `1.005`** | `+0.4438` Pearson, `7.6x` lower EDist-truth, `5/5` targets |
| **Kang 2018 PBMC (Ridge, k=50, PFR=70.1%)** | Pearson `0.4800`, R2 `0.2003`, EDist `18.88`, eRank `0.123` | Pearson `0.8314`, EDist `16.57`, eRank `0.127` | **Pearson `0.8373`, R2 `0.6760`, EDist `2.68`, eRank `1.005`** | `+0.3573` Pearson, `7.1x` lower EDist-truth, `5/5` targets |
| **Kang 2018 PBMC (CatBoost, k=50, PFR=70.1%)** | Pearson `0.4406`, R2 `0.0591`, EDist `23.39`, eRank `0.075` | Pearson `0.7349`, EDist `21.04`, eRank `0.077` | **Pearson `0.7613`, R2 `0.5622`, EDist `3.60`, eRank `1.007`** | `+0.3207` Pearson, `6.5x` lower EDist-truth |
| **Haber 2017 Pathogens (Ridge, 12 transfers, PFR=69.2%)** | Pearson `0.3592`, Dir `0.7375`, EDist `13.23`, eRank `0.102` | EDist `12.31`, eRank `0.107` | **Pearson `0.7558`, Dir `0.9358`, EDist `1.31`, eRank `1.001`** | `12/12` wins all metrics (`p = 4.88e-4`), `10.1x` lower EDist |
| **Haber 2017 Pathogens (CatBoost, 12 transfers)** | Pearson `0.2380`, Dir `0.6442`, EDist `15.17`, eRank `0.066` | EDist `14.12`, eRank `0.068` | **Pearson `0.7215`, Dir `0.9125`, EDist `1.48`, eRank `1.003`** | `12/12` wins all metrics (`p = 4.88e-4`), `10.3x` lower EDist |

- **OpenProblems 2023 Zero-Leakage LODO Epistemic Router (HVG2k, n=1,210 paired cases, 3 donors):** Routes only `27/1,210` (`2.23%`, **`97.77%` Stack GPU savings**, `81.5%` held-out donor precision; `23/27` Myeloid cells, `13/27` HDAC inhibitors). Simultaneously beats `TabICL-OT` on Pearson (`0.5686` vs `0.5665`, `p = 1.25e-4`, BH-FDR `q = 1.75e-4`; `+0.0907` vs Stack `0.4779`), DE DirMatch (`0.4642` vs `0.4630`, `p = 2.17e-4`), ROC-AUC (`0.6182` vs `0.6162`, `p = 2.98e-8`), and Prec@50 (`0.0238` vs `0.0231`, `p = 0.0104`), rejecting `7/7` BH-FDR tests.
- **Independent HVG5k Replication (n=1,212, zero re-tuning):** Routes `27/1,212` (`2.23%`, `97.77%` savings; `25/27` Myeloid, `12/27` HDAC inhibitors) and again rejects `7/7` BH-FDR tests (Pearson `0.5231` vs `0.5216`, `p = 4.61e-3`; DirMatch `0.3766` vs `0.3751`, `p = 4.41e-5`).
- **Live NVIDIA Tesla T4 GPU Verification (`results/stack_large_gpu_sealed.json`, free Colab T4, 15.64 GB VRAM):** Ran full 629M `arcinstitute/Stack-Large-Aligned` (`bc_large_aligned.ckpt`, `--mode vanilla`, 3 steps, `batch_size=2`, `512` query cells) alongside `CellSeam-RN-OT` on Kang 2018 (`CD4 T stim -> CD14+ Monocytes`). Live `Stack-Large-Aligned` completed in `26.9s` (`MP-DOpt-256`) and `38.9s` (`Rand-256`), preserving single-cell geometry (`eRank = 0.982-0.983`) and leading `DE-Spearman@100` (`0.8113` Rand-256) and `EDist-rel` (`0.1851` MP-DOpt-256, `Dir = 0.900` vs `0.890` Rand-256; evaluated on the `1,412` genes shared between Kang 2k HVGs and Stack's 15,012-gene vocabulary). On the same `CD14+ Monocytes` target (2,000 HVGs), `CellSeam-RN-OT` lifts `TabICL v2` over Palla Ctrl-PCA + OT (`Pearson 0.6761 -> 0.7119`, `R2 0.3515 -> 0.4476`, `EDist-truth 20.28 -> 6.35`, `eRank 0.046 -> 1.014`; Ridge `Pearson 0.7579`, `EDist-truth 6.14`), while replicating the 5-cell-type `TabICL v2` aggregate (`Pearson 0.8170`, `R2 0.6501`, `EDist-truth 2.65`, `eRank 1.005`) to 4 decimal places across Apple M1 Pro and NVIDIA CUDA.

### Scale 2A, 2B & Scale 3: Official Arc PIE 4-Cell-Line Perturb-seq (`delta_p.npy`)
*Receipts: `results/perturbseq_4celllines_rc_sealed.json` (5-fold Ridge + CatBoost), `results/perturbseq_4celllines_tabicl_sealed.json` (live TabICL v2 CPU) | Figures: [`fig2`](https://github.com/Dicoangelo/cellseam/blob/HEAD/paper/figures/fig2_scale2a_nmf_paradox.png), [`fig3`](https://github.com/Dicoangelo/cellseam/blob/HEAD/paper/figures/fig3_scale2b_mp_dopt_curation.png), [`fig4`](https://github.com/Dicoangelo/cellseam/blob/HEAD/paper/figures/fig4_scale3_4_lowsnr_simplex.png)*

**Scale 2A (Live TabICL v2, N=1,214 to 1,394 pooled OOF perturbations per cell line):**
| Cell Line | Palla PCA (`rel20`, `cos20`) | Palla Shifted-NMF (`rel20`, `cos20`) | CellSeam DualCone-Cal (`rel20`, `cos20`) | **CellSeam Hybrid (`rel20`, `cos20`)** | Pooled Wilcoxon vs PCA (`rel20`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **HepG2** (`n=1,214`) | `0.5898`, `0.6427` | `0.6030`, `0.6191` | `0.6000`, `0.6239` | **`0.5828`, `0.6427`** | `p = 1.6e-46` |
| **Jurkat** (`n=1,394`) | `0.6552`, `0.6199` | `0.6651`, `0.5908` | `0.6449`, `0.6086` | **`0.6342`, `0.6206`** | `p = 4.0e-94` |
| **K562** (`n=1,255`) | `0.6747`, `0.6041` | `0.6944`, `0.5672` | `0.6541`, `0.5946` | **`0.6415`, `0.6062`** | `p = 5.6e-80` |
| **RPE1** (`n=1,394`) | `0.5486`, `0.7058` | `0.5638`, `0.6836` | `0.5540`, `0.7060` | **`0.5475`, `0.7061`** | `p = 2.1e-47` |

- Across `5-fold CatBoost` and `5-fold Ridge`, `CellSeam Hybrid` likewise beats `Palla PCA` on `4/4` cell lines (`p <= 1.9e-72` CatBoost, `p <= 1.8e-44` Ridge) and `CellSeam DualCone-Cal` beats `Palla Shifted-NMF` on `4/4` cell lines (`p <= 1.1e-19` CatBoost, `p <= 3.7e-31` Ridge, `p <= 1.8e-10` TabICL v2) while reducing off-diagonal Gram overlap from `0.97` to `< 1e-6` and artificial shift L2 from `35.5` to `0.0`.
- **Scale 2B (25% Support Curation):** A priori `Curation Advantage Index` correctly flags `RPE1` (`CAI = 0.206`, `redundancy = 0.375`, `HIGH_CURATION_GAIN`) vs `HepG2/Jurkat/K562` (`CAI = 0.163 to 0.176`, `BALANCED_MANIFOLD`). On live TabICL v2, `MP-DOpt 25%` beats `Random 25%` on `4/4` cell lines on both `relMSE_top20` and `cosine_top20`, beats `Palla FPS 25%` on Phenocopy AUROC on `4/4` cell lines, and cures RPE1's FPS blowup (`0.6339 -> 0.5650`, cosine `0.6665 -> 0.6972`, AUROC `0.797 -> 0.819`). On 5-fold Ridge, `MP-DOpt` beats both `Random` and `Palla FPS` across the entire `10%/25%/50%` scaling curve (`RPE1 0.6175 -> 0.5213`, `+0.092` AUROC).
- **Scale 3 (Deployable Lean Thm 16 MP-EB Shrinkage, zero `weak_mask` peeking):** Improves BOTH full-test and bottom-35% weak-effect all-gene `relMSE` on `4/4` cell lines across Ridge, CatBoost, and live TabICL v2 with `0.0000` cosine loss (TabICL v2 weak-35%: `HepG2 1.1055 -> 0.9862`, `Jurkat 1.0783 -> 0.9734`, `K562 1.0598 -> 0.9687`, `RPE1 1.5713 -> 1.0732` vs Mean `3.5444`; full-test RPE1 `0.8343 -> 0.7163`).

### Scale 4: Smillie Human UC Compositional Simplex (133 Biopsies x 51 Cell Types, 30 Subjects)
*Receipt: `results/simplex_benchmark_sealed.json` | 5-fold strict subject-disjoint `GroupKFold` | Figure: [`fig4`](https://github.com/Dicoangelo/cellseam/blob/HEAD/paper/figures/fig4_scale3_4_lowsnr_simplex.png)*

| Backend | Method | Spearman | R2 | JSD | Aitchison L2 | Biopsies Violating `p >= 0` | Max Mass Error |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **TabICL v2 (live)** | Palla Unconstrained PCA | `0.7144` | `0.6118` | `0.3012` | `11.4467` | `51.1%` | `2.6e-16` |
| **TabICL v2 (live)** | Simplex-Projected PCA | `0.7226` | `0.6142` | `0.3006` | `11.4215` | `0.0%` | `2.7e-16` |
| **TabICL v2 (live)** | **CellSeam CLR-Simplex** | **`0.7631`** | **`0.6438`** | **`0.2914`** | **`10.3971`** | **`0.0%`** | **`<= 4.44e-16`** |
| **CatBoost** | Palla Unconstrained PCA | `0.7366` | `0.6141` | `0.3041` | `11.0008` | `38.5%` | `2.2e-16` |
| **CatBoost** | **CellSeam CLR-Simplex** | **`0.7665`** | **`0.6383`** | **`0.2978`** | **`10.4542`** | **`0.0%`** | **`<= 4.44e-16`** |
| **Ridge** | Palla Unconstrained PCA | `0.6657` | `0.5132` | `0.3293` | `12.5370` | `81.6%` | `1.9e-16` |
| **Ridge** | **CellSeam CLR-Simplex** | **`0.7341`** | **`0.5413`** | **`0.3201`** | **`10.9234`** | **`0.0%`** | **`<= 4.44e-16`** |

On pooled `n = 133` biopsy-level Wilcoxon tests, `CellSeam CLR-Simplex` rejects `5/5` BH-FDR metrics (`q <= 0.0001` TabICL v2, `q <= 0.016` CatBoost) against **both** Palla Unconstrained PCA and Simplex-Projected PCA (TabICL v2 vs Projected PCA: Spearman `+0.0405`, `p = 4.23e-15`; Aitchison L2 `-1.0305`, `p = 1.45e-20`).

---

- **CellSeam v2 Live T4 GPU Three-Subspace Fusion & Zero-Shot Epistatic Phase Law (`results/v2_breakthroughs_sealed.json`, `results/v2_dual_pathway_gpu_sealed.json`):** Across 27 real OpenProblems Donor 1 cross-lineage drug transfers (`32,530` cells), true perturbation energy decomposes into `53.3%` control range `S_1`, `3.6%` conserved nullspace `S_2`, and **`43.1%` unseen lineage-epistatic complement `S_3`**, predicted zero-shot by source SNR (`Spearman r = -0.654`, `p = 2.18e-4`; `RN-OT` gain `r = +0.553`, `p = 2.79e-3`), while `CellSeam-RN-OT` wins `27/27` (`100%`) geometry tests (`EDist-truth 9.03 -> 1.62`, `p = 1.49e-8`; Belinostat Myeloid Pearson `0.149 -> 0.452`). Projecting live 629M `Stack-Large-Aligned` strictly into `S_3` (orthogonality error `2.3e-14`) on a free Colab Tesla T4 beats **both** standalone `Stack-Large-Aligned` and standalone `CellSeam-RN-OT` simultaneously on Kang 2018 CD14+ Monocytes (exact shared 1,412 HVGs: **Pearson `0.7581`** vs `0.7046`/`0.6874`, **`R2 0.5158`** vs `0.4418`/`0.3801`, **`Rec@100 0.570`** vs `0.510`/`0.470`, **`Dir 0.900`**).

## Publication Figures (Generated Strictly From 10 Sealed Receipts)

Every panel below is compiled directly from fail-closed verified receipts in `results/*_sealed.json` via `python paper/generate_figures.py` with zero hardcoded numbers:

| Scale 1: Nullspace-OT & LODO Router | Scale 2A: Solving Palla Appendix G.2 NMF Paradox |
| :---: | :---: |
| ![Scale 1 Nullspace-OT and OpenProblems LODO Router](https://github.com/Dicoangelo/cellseam/raw/HEAD/paper/figures/fig1_scale1_nullspace_router.png) | ![Scale 2A NMF Paradox Solved across 4 Arc PIE Cell Lines](https://github.com/Dicoangelo/cellseam/raw/HEAD/paper/figures/fig2_scale2a_nmf_paradox.png) |
| **Scale 2B: MP-DOpt Support Curation** | **Scales 3 & 4: Low-SNR Shrinkage & Compositional Simplex** |
| ![Scale 2B MP-DOpt Support Curation](https://github.com/Dicoangelo/cellseam/raw/HEAD/paper/figures/fig3_scale2b_mp_dopt_curation.png) | ![Scales 3 and 4 Low-SNR Shrinkage and Smillie UC Simplex](https://github.com/Dicoangelo/cellseam/raw/HEAD/paper/figures/fig4_scale3_4_lowsnr_simplex.png) |

**CellSeam v2: Live T4 GPU Three-Subspace Fusion & Zero-Shot Epistatic Phase Law**
![CellSeam v2 Live T4 GPU Three-Subspace Fusion and Zero-Shot Epistatic Phase Law](https://github.com/Dicoangelo/cellseam/raw/HEAD/paper/figures/fig5_v2_dual_pathway_phase_law.png)

---

## Quickstart

```bash
# 1. Verify all 26 Lean 4.12 theorems + 12 Z3 QF_NRA proofs
cellseam verify-formal

# 2. Verify all 10 cryptographically sealed Ed25519 + RFC 6962 Merkle receipts offline
cellseam verify-receipts results/*_sealed.json

# 3. Run full test suite (19 tests incl. adversarial zero-leakage + Lean #print axioms) & lint
pytest -v tests/
ruff check cellseam/ tests/ paper/

# 4. Regenerate all 5 publication figures strictly from sealed JSON receipts
python paper/generate_figures.py
```

For full end-to-end reproduction commands (including the 1-click free Google Colab T4 notebook [`notebooks/cellseam_stack_large_colab.ipynb`](https://github.com/Dicoangelo/cellseam/blob/HEAD/notebooks/cellseam_stack_large_colab.ipynb) running live 629M `Arc Stack-Large-Aligned` + `MP-DOpt` prompt curation), see [`REPRODUCIBILITY.md`](https://github.com/Dicoangelo/cellseam/blob/HEAD/REPRODUCIBILITY.md).

## Repository Map

- `lean/CellSeam/` : 22 machine-checked Lean 4.12 + Mathlib theorems (`Prelude`, `NullspaceSeam`, `ObliqueNMFParadox`, `SimplexAndRouting`)
- `cellseam/formal_z3.py` : 9 two-phase Z3 QF_NRA `SAT -> UNSAT` formal proofs
- `cellseam/nullspace_transport.py` : Scale 1 `CellSeam-RN-OT` residual-preserving OT engine
- `cellseam/oblique_basis.py` : Scale 2A `GramCalibratedDualConeBasis`, OOF Pythagorean/hybrid calibration, and Scale 3 deployable Lean-Thm-16 MP-EB shrinkage
- `cellseam/spectral_curation.py` : Scale 2B `select_mp_dopt` (Marchenko-Pastur + Sherman-Morrison D-optimal + Kernel Herding) and `predict_curation_regime`
- `cellseam/simplex_transport.py` : Scale 4 Aitchison `CLR-Simplex` compositional conservation engine
- `cellseam/auditor.py` : Palla 21-CSV audit, zero-leakage LODO Epistemic Router, and `ArcInstitute/stack` static seam auditor
- `cellseam/receipts.py` : Pure-stdlib RFC 8032 Ed25519 + RFC 6962 SHA-256 Merkle sealing and offline fail-closed verification
- `results/` : 8 cryptographically sealed benchmark, formal proof, static audit, and NVIDIA T4 GPU receipts (`results/*_sealed.json`)
- `paper/generate_figures.py` & `paper/figures/` : Receipt-driven figure compiler generating `fig1..fig4.{pdf,png}`
- `notebooks/cellseam_stack_large_colab.ipynb` : 1-click free T4 / L4 / A100 Colab notebook for live 629M `Stack-Large-Aligned` + `CellSeam-RN-OT` + Ed25519 sealing

## Scope & Honest Limitations

- All 7 local benchmark, audit, and formal receipts ran on Apple M1 Pro CPU (including live `TabICL v2` `tabicl-regressor-v2-20260212.ckpt` on all 4 scales) with zero test leakage; receipt #8 (`results/stack_large_gpu_sealed.json`) ran live 629M `arcinstitute/Stack-Large-Aligned` (`bc_large_aligned.ckpt`) plus `CellSeam-RN-OT` on a free Google Colab NVIDIA Tesla T4 (15.64 GB VRAM) in under 40s per Stack arm. Full multi-cell-type A100 `Stack-Large-Aligned` + GPU `TabPFN 2.6` sweeps use the same notebook with auto-detected GPU scaling.
- Ed25519 + RFC 6962 Merkle receipts prove tamper-evident byte commitment to exact serialized results; zero test leakage is independently enforced by code structure and adversarial invariance tests in [`tests/test_cellseam.py`](https://github.com/Dicoangelo/cellseam/blob/HEAD/tests/test_cellseam.py).

## Citation

```bibtex
@software{angelo2026cellseam,
  author  = {Angelo, Dico},
  title   = {CellSeam: Proof-Carrying Epistemic and Geometric Compiler for Virtual Cell and Tabular Foundation Models},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/Dicoangelo/cellseam}
}
```
