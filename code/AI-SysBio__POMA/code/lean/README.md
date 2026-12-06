# Lean 4 Formalization of POMA

Machine-checked Lean 4 / Mathlib formalization of the mathematical foundations of **POMA** (*Probabilistic Output-Space Multimodal Alignment for Biological Foundation Models*, [`manuscript/main.tex`](https://github.com/AI-SysBio/POMA/blob/HEAD/manuscript/main.tex)).

- **Coverage:** All **6 theorems and 12 propositions** in the manuscript, decomposed into **89 paper theorems** plus **41 reusable Mathlib-expansion theorems** (**130/130 proved, zero `sorry`s**).
- **Axiom hygiene:** Zero custom axioms, zero `native_decide`, zero tautological placeholders. Every theorem depends only on Lean's three standard axioms (`propext`, `Classical.choice`, `Quot.sound`), audited by [`AxiomCheck.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/AxiomCheck.lean).
- **Toolchain:** Lean `v4.37.0-rc1` + Mathlib (`lean-toolchain`).

## Quick Build & Verification

```bash
cd lean
lake exe cache get          # fetch prebuilt Mathlib oleans (optional, recommended)
lake build                  # build all 130 theorems
lake env lean AxiomCheck.lean   # verify standard axioms only (no sorryAx)
```

---

## Architecture: Two Separate Layers

The formalization is intentionally split into two clean layers:

1. **General-Purpose Mathlib Expansion (`Poma/Mathlib/`, 41 theorems)** — Standalone probability, information-theory, matrix-analysis, and concentration results absent from Mathlib. Each module is self-contained, reusable across multiple manuscript proofs, and designed to be upstreamable to Mathlib.
2. **POMA Manuscript Proofs (`Poma/*.lean`, 89 theorems)** — Formal statements and proofs of all main-text and supplementary theorems/propositions, built directly on top of `Poma/Mathlib/` and `Poma/Basic.lean`.

```text
lean/
├── Poma.lean                      # Root library entry point
├── AxiomCheck.lean                # Machine-checked axiom audit
├── lakefile.toml                  # Lake build configuration
├── lean-toolchain                 # Lean v4.37.0-rc1
└── Poma/
    ├── Mathlib/                   # [Layer 1] Standalone Mathlib expansion (41 theorems)
    │   ├── Pinsker.lean           # Sharp scalar bound + Cauchy–Schwarz for Pinsker's inequality
    │   ├── ProductTV.lean         # Affinity form of TV & product-measure TV bound (no coupling)
    │   ├── PsdTrace.lean          # PSD cone self-duality, log-det & quadratic-form trace bounds
    │   ├── GaussianTail.lean      # Standard normal half-line moments & affine tail CDF identity
    │   ├── BlockQuadForm.lean     # Block matrix inverse & Schur quadratic-form decomposition
    │   ├── Hoeffding.lean         # Two-sided Hoeffding inequality on Measure.pi
    │   └── MatrixAux.lean         # Diagonal-inverse trace collapse for marginal-matched KL
    ├── Basic.lean                 # Shared definitions (covMatrix, factorCov, capacitance, gaussianKL, tv)
    ├── Jacobian.lean              # Coordinate invariance & bidirectional directional weighting
    ├── Woodbury.lean              # Low-rank Gaussian & Student-t Woodbury / Schur conditioning
    ├── BayesClosure.lean          # Last-layer Bayesian closure, cross-candidate cov & mixed TV
    ├── Decision.lean              # Correlation-sensitive feasibility, VOI, regret & local bounds
    ├── Sampling.lean              # Exact MH, pseudo-marginal, factor-augmented & fallback kernels
    └── Certificates.lean          # Epistasis recovery, score-sensitive error & post-selection bounds
```

---

## Part 1 — General-Purpose Mathlib Expansion (`Poma/Mathlib/`)

These seven modules implement general mathematical machinery that Mathlib currently lacks. None of them depend on POMA-specific modeling definitions, and each serves multiple theorems across the manuscript:

| Module | Key Declarations | Mathematical Content | Thms |
| :--- | :--- | :--- | :---: |
| [`Pinsker.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Mathlib/Pinsker.lean) | `three_mul_sq_sub_one_le`, `sq_integral_mul_le` | Elementary-calculus proof of the sharp scalar bound $3(t-1)^2 \le (t\log t - t + 1)(2t+4)$ + integral Cauchy–Schwarz powering Pinsker's inequality $\int \lvert q-p\rvert \le \sqrt{2\,\mathrm{KL}}$. | 8 |
| [`ProductTV.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Mathlib/ProductTV.lean) | `tv_eq_one_sub_integral_min`, `pi_withDensity`, `tv_pi_le` | Affinity form of total variation $1 - \lVert\mu-\nu\rVert_{\mathrm{TV}} = \int \min(1, \frac{d\mu}{d\nu})\,d\nu$ and the sharp product-measure bound $\lVert\mu^{\otimes n} - \nu^{\otimes n}\rVert_{\mathrm{TV}} \le 1 - (1 - \lVert\mu-\nu\rVert_{\mathrm{TV}})^n$ without constructing a coupling. | 5 |
| [`PsdTrace.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Mathlib/PsdTrace.lean) | `trace_mul_nonneg`, `log_det_le_trace_sub`, `trace_mul_le_of_quadForm_le`, `quadForm_inv_le` | Self-duality of the PSD cone ($\mathrm{tr}(AM)\ge 0$), $\log\det X \le \mathrm{tr}(X-I)$ via Hermitian eigenvalues, and quadratic-form trace domination replacing von Neumann's trace inequality. | 13 |
| [`GaussianTail.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Mathlib/GaussianTail.lean) | `integral_stdNormalPdf_eq_one`, `integral_Ioi_stdNormalPdf`, `integral_Ici_gaussian_shift` | Half-line moments of $\varphi$, normalization $\int \varphi = 1$, affine half-line substitution, and $\int_{y\ge a}\mathcal{N}(c,s^2) = \Phi((c-a)/s)$. | 9 |
| [`BlockQuadForm.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Mathlib/BlockQuadForm.lean) | `inv_fromBlocks_symm`, `quadForm_fromBlocks_schur` | Symmetric $2\times 2$ block inverse from `IsUnit` hypotheses alone and the exact Schur decomposition of a block quadratic form. | 3 |
| [`Hoeffding.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Mathlib/Hoeffding.lean) | `measureReal_abs_mean_sub_ge_le` | Two-sided Hoeffding concentration inequality for the empirical mean of i.i.d.\ $[a,b]$-valued variables on `Measure.pi`. | 1 |
| [`MatrixAux.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Mathlib/MatrixAux.lean) | `inv_diagonal_of_ne_zero`, `trace_inv_diagonal_mul` | Diagonal inverse and trace collapse for marginal-matched Gaussian KL divergences. | 2 |

---

## Part 2 — Main-Text Manuscript Theorems & Propositions

Every theoretical result referenced in Section 2 (*Probabilistic Output-Space Alignment*) of [`manuscript/main.tex`](https://github.com/AI-SysBio/POMA/blob/HEAD/manuscript/main.tex) is mapped directly below to its Lean 4 file and theorem declarations:

| Manuscript Result (LaTeX Label) | Core Statement | Lean File | Key Lean Theorem(s) |
| :--- | :--- | :--- | :--- |
| **Reference invariance & optimal directional weighting**<br>(`prop:poma-alpha-pmi`) | Coordinate/unit reparameterization Jacobians cancel identically in likelihood-ratio scores $s_\alpha$, and $\alpha^\star = \nu_Y^2/(\nu_X^2+\nu_Y^2)$ uniquely minimizes estimator variance. | [`Jacobian.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Jacobian.lean) | `log_pushDensity_sub`, `sAlpha_reparam_invariant`, `map_withDensity_eq_withDensity_push`, `alphaStar_strict_min`, `variance_convex_combination` |
| **Output-likelihood ratio cancellation**<br>(`prop:poma-likelihood-ratio`) | Reference density cancels in pairwise candidate comparisons under a shared anchor. | [`Jacobian.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Jacobian.lean) | `likelihood_ratio_reference_cancel` |
| **Exact sparse marginalization & Schur conditioning**<br>(`prop:app-woodbury-schur`) | Exact $\mathcal{O}(\lvert S\rvert r^2+r^3)$ Woodbury determinant/inverse/quadratic form and Schur conditional mean & covariance for `LowRankMVN`, with additive Mahalanobis decomposition. | [`Woodbury.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Woodbury.lean) | `det_factorCov`, `inv_factorCov`, `quadForm_factorCov`, `schurComplement_factorCov`, `schur_mean_factorCov`, `mahalanobis_schur_additive` |
| **Student-$t$ Woodbury & adaptive Schur conditioning**<br>(`prop:app-mvt-schur`) | Gamma-scale conjugacy and exact Mahalanobis factorization producing the adaptive $(\nu + \delta_B^2)/(\nu + \lvert B\rvert)$ scale inflation for `LowRankMVT`. | [`Woodbury.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Woodbury.lean) | `gamma_scale_conjugacy`, `mvt_mahalanobis_factorization` |
| **Structured joint posterior closure & truncation**<br>(`thm:joint-candidate-assay-closure`) | Last-layer Laplace covariance preserves low-rank + diagonal closure, induces cross-candidate covariance, yields exact sequential updates, and bounds spectral truncation KL. | [`BayesClosure.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/BayesClosure.lean) | `factored_posterior_cov`, `crossCandidate_covMatrix`, `sequential_update_shift`, `truncation_kl_bound` |
| **Adaptive mixed-likelihood TV bound**<br>(`prop:app-adaptive-mixed-tv`) | Observed-path tilt KL identity and Pinsker total-variation bound for adaptive mixed discrete–continuous likelihoods. | [`BayesClosure.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/BayesClosure.lean) | `klDensity_tilt_identity`, `bounded_integral_diff_le_tv`, `pinsker_density` |
| **Correlation-sensitive acquisition & ranking reversal**<br>(`thm:correlation-acquisition`) | Diagonal vs. correlated joint feasibility differs by at most $\sqrt{-\frac{1}{4}\log\det R}$, and strict monotonicity in $\rho$ produces genuine candidate ranking reversals. | [`Decision.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Decision.lean) | `gaussianKL_matched_diagonal`, `feasibility_diff_le`, `phi2_strictMonoOn_rho`, `phi2_tendsto_neg_one`, `ranking_reversal` |
| **Decision-specific VOI & replica covariance bound**<br>(`thm:v1-decision-voi`) | Brier reduction equals posterior variance, yielding computable upper bounds on decision-specific Value of Information for replica-covariance pruning. | [`Decision.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Decision.lean) | `brier_reduction_eq_variance`, `posPart_integral_bound`, `voi_bounds` |
| **Coherent MH, pseudo-marginal and collapsed factor-augmented sampling**<br>(`thm:mh-joint-invariance`) | Exact detailed balance and target invariance for local MH, kernel mixtures/compositions, unbiased pseudo-marginal MH, collapsed factor-augmented refresh, and unit-invariant pushforwards. | [`Sampling.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Sampling.lean) | `mh_flux_symm`, `mh_ratio_scale_invariant`, `isReversible_mixture`, `invariant_comp`, `pseudoMarginal_marginal`, `factorAugmented_refresh_balance`, `pushforward_event_prob_invariant` |

---

## Part 3 — Extended Supplementary Propositions & Theorems

| Manuscript Label | Topic | Lean File | Key Lean Theorem(s) |
| :--- | :--- | :--- | :--- |
| `prop:app-poma-reference-local-cancellation` | Reference-local density-ratio cancellation | [`Jacobian.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Jacobian.lean) | `reference_local_cancel` |
| `thm:mutation-and-info-gain` | Shared-posterior mutation scaling & Gaussian MI determinant identity | [`BayesClosure.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/BayesClosure.lean) | `epistemic_var_diff_le`, `gaussian_mi_det_identity`, `capacitance_union_add` |
| `thm:finite-sample-regret` | Model-relative and physical decision-regret envelope | [`Decision.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Decision.lean) | `argmax_regret_le_two_sup`, `finite_sample_regret_envelope` |
| `prop:app-v47-decision-local` | Decision-local post-selection regret & pairwise optimality bound | [`Decision.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Decision.lean) | `gaussian_posPart_integral`, `decision_local_regret_bound`, `union_optimality_bound` |
| `prop:app-v6-adaptive-fallback` | Exact invariance of pilot-gated structure-adaptive & fallback MH | [`Sampling.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Sampling.lean) | `isReversible_mixture`, `invariant_mixture`, `invariant_comp` |
| `prop:app-v43-landmark-epistasis` | Three-landmark epistasis recovery, exactness on doubles & Hoeffding audit | [`Certificates.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Certificates.lean) | `landmark_recovery`, `landmark_interaction`, `quadratic_exact_on_double`, `tv_le_chiSquare`, `proposal_audit_confidence` |
| `prop:poma-score-cert` | Score-sensitive $W_1$ & expected-max error of capped generation | [`Certificates.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Certificates.lean) | `w1_mixture`, `expectedMax_diff_le`, `capped_acceptance_lower_bound` |
| `thm:poma-postselect-cert` | Simultaneously audited finite-call post-selection TV certificate | [`Certificates.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Certificates.lean) | `capped_coupling_tv`, `chernoff_insufficient_accepts`, `postselect_tv_bound` |
| `prop:poma-adaptive-tilt` | Certified adaptive tilt & finite-time corrected MH mixing | [`Certificates.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Certificates.lean) | `tilt_jensen_bound`, `truncated_moment_bound`, `adaptive_tilt_mixing` |

---

## Scope, Normalization & Audit Notes

- **TV convention:** Mathlib's `MeasureTheory.tvDist` ranges over $[0,2]$ (e.g.\ `tvDist δ₀ δ₁ = 2`), whereas the manuscript uses the probabilists' $[0,1]$ convention. All statements route through `Poma.tv = tvDist / 2` in [`Basic.lean`](https://github.com/AI-SysBio/POMA/blob/HEAD/lean/Poma/Basic.lean).
- **Bivariate normal monotonicity scope:** `phi2_strictMonoOn_rho` and `phi2_tendsto_neg_one` are proved for $m \le 0$ (the exact regime used by `thm:correlation-acquisition` for ranking reversal, where the 1-D reduction `phi2_eq_integral` yields a pointwise positive derivative in $\rho$).
- **Gaussian disintegration:** The algebraic content of `prop:app-woodbury-schur` (Woodbury determinant/inverse, Schur mean/covariance, and additive Mahalanobis identity) is proved in full; the measure-theoretic Gaussian conditional disintegration is intentionally not stated vacuously since Mathlib lacks multivariate Gaussian `condDistrib`.
- **No tautologies:** Definitional claims (e.g.\ softmax preference definition in `prop:poma-likelihood-ratio`, tower-property replica definition in `thm:v1-decision-voi`) are omitted or explicitly flagged rather than dressed up as theorems.
