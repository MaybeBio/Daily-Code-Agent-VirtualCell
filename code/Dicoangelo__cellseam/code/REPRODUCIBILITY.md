# CellSeam Reproducibility & Cryptographic Verification Guide

This document provides exact, deterministic instructions to reproduce every Lean 4 theorem, Z3 proof, static audit, live 4-scale biological benchmark, statistical test, and publication figure in CellSeam.

---

## 1. Environment & Toolchain

- **Local Verification Hardware:** Apple M1 Pro (macOS, CPU-only; `$0` cloud spend for all 7 local sealed receipts) + Free Google Colab NVIDIA Tesla T4 (`15.64 GB` VRAM; `$0` spend for live 629M `Stack-Large-Aligned` GPU receipt #8)
- **Python Environment:** Python `3.12.12` (`.venv/`), installed editable via `pip install -e ".[dev]"`
- **Key Library Versions:** `tabicl==2.2.1` (checkpoint `tabicl-regressor-v2-20260212.ckpt` on `device="cpu"`), `z3-solver` (`Z3 5.5.0`), `POT`, `catboost`, `scikit-learn`, `anndata`, `scipy`, `matplotlib`, `pytest`, `ruff`
- **Formal Proof Toolchain:** Lean `4.12.0` (`Lake 5.0.0`) + `Mathlib v4.12.0` pinned in `lean/lean-toolchain` and `lean/lake-manifest.json`

## 2. Public Biological Datasets & External Repositories

| Dataset / Repo | Local Path | Dimensions / Scope |
| :--- | :--- | :--- |
| **Arc Institute PIE Perturb-seq** | `data/arc_pie/` (`delta_p.npy`, `lfc_true.npy`, `meta.json`) | 4 cell lines (`HepG2` n=1,214, `Jurkat` n=1,394, `K562` n=1,255, `RPE1` n=1,394 cross-cell-line perturbations; 6,642 genes, fixed top-2,000 HVG evaluation panel) |
| **Kang 2018 PBMC IFN-beta** | `data/singlecell/kang_2018.h5ad` | 24,673 PBMCs, `CD4 T cells` -> 5 target immune cell types, 2,000 HVGs |
| **Haber 2017 Intestinal Pathogens** | `data/zscape/haber_2017_regions.h5ad` | 9,842 epithelial cells, `TA.Early` -> 4 target cell types x 3 pathogens = 12 transfers, 2,000 HVGs |
| **Smillie 2019 Human UC Atlas** | `data/zscape/tasccoda_smillie.h5ad` | 133 biopsies x 51 cell types across 30 subjects (`Locations=['Epi','LP']`, strict 5-fold subject-disjoint `GroupKFold`) |
| **Palla et al. 21 Raw Tables** | `external/tfm-perturbation/paper/tables/raw/` | OpenProblems HVG2k (`n=1,210`), HVG5k (`n=1,212`), geometry ablation, support-set ablation, CD4+ GW, zscape |
| **ArcInstitute/stack Source** | `external/arc-stack/` | Audited files: `src/stack/models/core/inference.py`, `src/stack/models/core/losses.py` |

---

## 3. Zero-Leakage Protocol & Adversarial Invariance Tests

CellSeam enforces zero test leakage by construction and verifies it with adversarial invariance tests in [`tests/test_cellseam.py`](https://github.com/Dicoangelo/cellseam/blob/HEAD/tests/test_cellseam.py):

1. **Scale 1 (`CellSeam-RN-OT`):** Control PCA, OT matching, Empirical Bayes SNR weights, control dispersion scales, and residual shifts use strictly `(src_ctrl, tgt_ctrl, src_pert)`. `tgt_pert_true` is never read prior to evaluation. Verified bit-for-bit by `test_zero_leakage_singlecell_rn_ot_invariant_to_tgt_pert_true`.
2. **OpenProblems LODO Router:** For each held-out donor `d_te`, cell-type priors and unanimous 2-donor sign consensus are fit strictly on the remaining 2 training donors. Verified by `test_zero_leakage_lodo_router_blind_to_holdout_donor`.
3. **Scales 2A, 2B & 3 (Arc PIE Perturb-seq):** Input reference PCA, `GramCalibratedDualConeBasis`, `select_mp_dopt`, OOF Pythagorean calibration, OOF hybrid convex weight `w*`, and `Lean Thm 16` magnitude-conditioned MP-EB shrinkage are fit strictly inside each CV training fold. Scale 3 shrinkage uses input features `X_te` only (zero peeking at `weak_mask` or `Y_te`). Verified by `test_zero_leakage_gram_dualcone_and_lean16_shrinkage`.
4. **Scale 4 (Smillie UC Simplex):** Split via strict 5-fold subject-disjoint `GroupKFold(groups=subjects)`. Inner OOF softmax temperature `tau*` and convex blend `theta*` are fit via inner subject-disjoint `GroupKFold` strictly inside `(X_tr, P_tr)`. Verified bit-for-bit by `test_zero_leakage_simplex_fold_invariant_to_p_te`.
5. **Evaluation Panel Disclosure:** Fixed top-2,000 HVG panels on Arc PIE, Kang 2018, and Haber 2017 define the shared gene evaluation universe applied identically across all baseline and CellSeam arms (never used as learned model weights).

---

## 4. Exact Reproduction Commands

Run all commands from the repository root (`<repo-root>`):

```bash
# Step 1: Tier-A Lean 4.12 build + Tier-B Z3 5.5.0 formal suite + seal
(cd lean && lake build)
.venv/bin/cellseam verify-formal --seal results/formal_verification_sealed.json

# Step 2: Palla 21-CSV + LODO Router audit & Arc Stack static invariant audit
.venv/bin/cellseam audit-palla --seal results/palla_audit_sealed.json
.venv/bin/cellseam audit-stack --seal results/stack_code_audit_sealed.json

# Step 3: Scale 1 Single-Cell Nullspace-OT benchmark (Kang 2018 + Haber 2017)
.venv/bin/cellseam bench-singlecell \
  --backends ridge,catboost,tabicl --n-pca 50 --seed 42 \
  --seal results/singlecell_benchmark_sealed.json

# Step 4: Scales 2A, 2B & 3 Arc PIE Perturb-seq (5-fold Ridge + CatBoost)
.venv/bin/cellseam bench-perturbseq \
  --cell-lines hepg2,jurkat,k562,rpe1 --backends ridge,catboost \
  --folds 5 --components 32 --seed 42 \
  --seal results/perturbseq_4celllines_rc_sealed.json

# Step 5: Scales 2A, 2B & 3 Arc PIE Perturb-seq (live TabICL v2 CPU)
.venv/bin/cellseam bench-perturbseq \
  --cell-lines hepg2,jurkat,k562,rpe1 --backends tabicl \
  --folds 2 --components 10 --seed 42 \
  --seal results/perturbseq_4celllines_tabicl_sealed.json

# Step 6: Scale 4 Smillie UC Compositional Simplex (5-fold subject-disjoint GroupKFold)
.venv/bin/cellseam bench-simplex \
  --backends ridge,catboost,tabicl --folds 5 --seed 42 \
  --seal results/simplex_benchmark_sealed.json

# Step 7: Full test suite (15 tests incl. Lean 4 #print axioms & zero-leakage) + Ruff lint
.venv/bin/pytest -v tests/
.venv/bin/ruff check cellseam/ tests/ paper/

# Step 8: Generate all 4 publication figures strictly from sealed JSON receipts
.venv/bin/python paper/generate_figures.py

# Step 9: Offline cryptographic verification of all 8 sealed receipts (100% VALID)
.venv/bin/cellseam verify-receipts results/*_sealed.json
```

---

## 5. Cryptographic Receipt Registry (RFC 8032 Ed25519 + RFC 6962 SHA-256 Merkle)

All 8 receipts share public key `56ecb73cf39be52978228d7ef4182d20758934c069dc97b3c5bf9ed1f48b9756` (`key_id: cellseam-ed25519-v1`) and verify offline with zero external crypto dependencies:

| Sealed File | Artifact Type | Leaves | Payload SHA-256 (prefix) | RFC 6962 Merkle Root (prefix) | Status |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `results/formal_verification_sealed.json` | `cellseam_formal_verification` | 6 | `9828279ebc4d0f07` | `e08121af09f244b4` | `VALID` |
| `results/stack_code_audit_sealed.json` | `cellseam_stack_code_audit` | 4 | `5e53b19b699b146f` | `6d46311828f6e5c3` | `VALID` |
| `results/palla_audit_sealed.json` | `cellseam_palla_audit` | 6 | `0d56000d487ed423` | `3be766cd97ba3e4e` | `VALID` |
| `results/singlecell_benchmark_sealed.json` | `cellseam_singlecell_benchmark` | 3 | `fd09ad7bdb60dce4` | `74b140a1173807c3` | `VALID` |
| `results/perturbseq_4celllines_rc_sealed.json` | `cellseam_perturbseq_benchmark` | 12 | `841b2fb3c3269ee7` | `8c62e207a7a6381a` | `VALID` |
| `results/perturbseq_4celllines_tabicl_sealed.json` | `cellseam_perturbseq_benchmark` | 12 | `75a6967ee27a247d` | `2459ec9ada5cdc09` | `VALID` |
| `results/simplex_benchmark_sealed.json` | `cellseam_simplex_benchmark` | 8 | `3e0e6628f0b21bbc` | `8a636afa9d5c9cc7` | `VALID` |
| `results/stack_large_gpu_sealed.json` | `cellseam_stack_large_gpu_benchmark` | 7 | `fef9f884adb12824` | `b2c8adf98f49ee1e` | `VALID` |
| `results/v2_breakthroughs_sealed.json` | `cellseam_v2_breakthroughs_benchmark` | 5 | `5d6036570c4bbb29` | `81f16ff20e98495a` | `VALID` |
| `results/v2_dual_pathway_gpu_sealed.json` | `cellseam_v2_dual_pathway_gpu_benchmark` | 6 | `fe35c96b893f6fd6` | `d587936bb1832afd` | `VALID` |

*Receipt Scope Note:* Each receipt proves tamper-evident byte commitment to the exact logged payload (`proves_byte_commitment_only: true`). Zero test leakage is enforced by code inspection and automated adversarial tests rather than by signature alone.

---

## 6. Live 629M `Arc Stack-Large-Aligned` GPU Reproduction (Free Colab T4 / L4 / A100)

To reproduce live 629M `arcinstitute/Stack-Large-Aligned` (`bc_large_aligned.ckpt`, pure PyTorch attention, 2.61 GB) with uniform random 256-cell prompting vs `CellSeam MP-DOpt` prompt curation alongside `CellSeam-RN-OT` on Kang 2018 PBMC, open [`notebooks/cellseam_stack_large_colab.ipynb`](https://github.com/Dicoangelo/cellseam/blob/HEAD/notebooks/cellseam_stack_large_colab.ipynb) in Google Colab on a **free T4 GPU (15.64 GB VRAM)**, L4, or A100 runtime. On a free T4, the notebook auto-selects `batch_size=2`, `num_steps=3`, and `512` query cells (completing live `Stack-Large-Aligned` generation in `26.9s`-`38.9s` per arm), seals `stack_large_gpu_sealed.json`, and replicates the Apple M1 Pro `TabICL v2` `CellSeam-RN-OT` 5-cell-type aggregate to 4 decimal places (`Pearson=0.8170`, `R2=0.6501`, `EDist-truth=2.65`, `eRank=1.005`).
