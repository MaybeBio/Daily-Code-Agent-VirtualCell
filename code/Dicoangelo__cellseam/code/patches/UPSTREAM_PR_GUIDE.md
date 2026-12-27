# Constructive Upstream PR Guide

CellSeam is designed to strengthen both upstream codebases rather than fork them.

## 1. PR for `ArcInstitute/stack` (`patches/arc_stack_seams_fix.patch`)

**Title:** `Fix negative quantile unmask_rate crash and re-masking livelock in get_incontext_prediction (mode='generate')`

**Summary:**
1. **`inference.py:699-703` (`STACK-SEAM-05`)**:
   - When `is_masked.sum() / len(is_masked) < mask_rate`, `unmask_rate` becomes strictly negative (proved in `CellSeam.stack_seam_05_unmask_rate_negative`, Lean Thm 19), raising `ValueError: Quantiles must be in the range [0, 1]` inside `np.quantile`.
   - Line 703 (`is_masked[new_test_logit > 0] = True`) can re-mask cells already finalized in prior steps, breaking monotone schedule convergence.
   - **Fix**: Guard `n_masked > 0`, clamp `unmask_rate = float(np.clip(raw_unmask_rate, 0.0, 1.0))` (Lean Thm 25), and enforce monotone unmasking `is_masked[cell_indices_to_keep] = False`.
2. **`inference.py:159` (`STACK-SEAM-01`)**:
   - `n_genes_to_mask = 0` unconditionally overrides `mask_rate` even for non-in-context masked prediction (`cell_ratio == 0`).
   - **Fix**: Honor `safe_mask_rate = clamp(mask_rate, 0, 1)` when `cell_ratio == 0`, preserving zero-masking behavior for in-context generation (`cell_ratio > 0`).

**Local verification against upstream clone:**
```bash
git -C external/arc-stack apply --check ../../patches/arc_stack_seams_fix.patch
```

## 2. Plugin PR for `royerlab/tfm-perturbation`

**Title:** `Add optional CellSeam geometric adapters: Range-Nullspace OT, Gram-Calibrated Dual-Cone NMF, MP-DOpt, and Aitchison CLR-Simplex`

**Drop-in modules (zero changes to existing baselines):**
- `cellseam/nullspace_transport.py`: `CellSeam-RN-OT` (lifts Kang 2018 TabICL v2 Pearson `0.373 -> 0.817`, `7.6x` lower E-distance; Haber 2017 `12/12` wins `p = 4.88e-4`; OpenProblems 28 transfers `5.6x` lower E-distance `p = 1.49e-8`).
- `cellseam/oblique_basis.py`: `GramCalibratedDualConeBasis` + OOF Pythagorean calibration (resolves Appendix G.2 NMF paradox on 4/4 Arc PIE cell lines, `p <= 1.6e-46`).
- `cellseam/spectral_curation.py`: `select_mp_dopt` + `predict_curation_regime` (resolves Appendix G.1 RPE1 FPS blowup & HepG2 degradation).
- `cellseam/simplex_transport.py`: Aitchison `CLR-Simplex` (eliminates `51.1%` Smillie UC negative proportion violations while beating both unconstrained and projected PCA `5/5` BH-FDR).
