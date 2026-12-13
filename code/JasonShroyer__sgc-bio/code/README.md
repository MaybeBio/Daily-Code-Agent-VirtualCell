# sgc-bio: Formally Certified Hermite–Gaussian Cellular Sheaves for Single-Cell Perturbation Dynamics

[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)
[![CI](https://github.com/JasonShroyer/sgc-bio/actions/workflows/ci.yml/badge.svg)](https://github.com/JasonShroyer/sgc-bio/actions/workflows/ci.yml)
[![Lean 4: 16/16 Sorry-Free](https://img.shields.io/badge/Lean%204-16%2F16%20Sorry--Free-brightgreen.svg)](https://github.com/JasonShroyer/sgc-lean/tree/main/src/SGC/Bio)
[![Preprint: PDF](https://img.shields.io/badge/Preprint-PDF%20(9%20pp.)-b31b1b.svg)](paper/main.pdf)

A lightweight, post-hoc geometric wrapper (`CellGemma ⋉ sgc_sheaf`) that leaves frozen `google/cellgemma-e4b` weights untouched while repairing **combinatorial epistasis**, **single-cell distributional collapse**, **asymmetric-loss silent-apathy failures**, and **active wet-lab prioritization** — backed by **16 sorry-free Lean 4 theorems**.

---

## Key Results on Norman (2019) Combinatorial CRISPRa

Evaluated across all `111,445` cells, `17,169` shared protein-coding genes, and `236` perturbations under strict zero-leakage holdouts (`both_genes_seen = 33`, `one_gene_seen = 54`, `both_genes_unseen = 11`) and a frozen-hyperparameter 20-seed closed-loop active virtual lab:

| Pillar | Metric / Benchmark | Baseline | `CellGemma ⋉ sgc_sheaf` | Key Takeaway |
|---|---|---|---|---|
| **1. Epistasis & Splits** | `one_seen` All-17k / DE20 `r`<br>Top-15 Non-Additive Epistasis `r` | `CellGemma`: `0.531 / 0.796`<br>`linear_ridge`: `0.440` (`CG`: `0.316`) | **`0.774 / 0.864`**<br>**`0.487`** (`-58%` MSE vs `CG`) | Beats frozen `CellGemma`, additive, and linear ridge fusion; lifts `both_unseen` to `0.500 / 0.683` |
| **2. Single-Cell Distribution** | 1D Wasserstein/EMD (`both_seen` / `one_seen`)<br>Variance-Ratio Spearman $\rho$ | Scalar `CG`: `0.453 / 0.406`<br>Scalar `CG`: `0.062 / 0.044` | **`0.273 (-40%) / 0.315 (-24%)`**<br>**`0.578 (9.4×) / 0.558 (12.7×)`** | Recovers `LST1` variance & quantile profile (`-62%` / `-49%` EMD on held-out `CEBPB+CEBPA` & `KLF1+CEBPA`) |
| **3. Two-Sided $B_1$ Radar** | Zero-Label Failure AUROC (`bot-20%` / `r<0.35`)<br>Top-5 Named Silent Failures in Top-20% | One-sided OOD: `0.656 / 0.553`<br>`3 / 5` (`BCL2L11_BAK1` at `1.0th`) | **`0.684 / 0.622`**<br>**`4 / 5`** (`BCL2L11_BAK1` → **`92.9th`**) | Catches both OOD hallucinations (`MAP2K*`) and $\alpha=50$ silent-apathy collapses with zero test labels |
| **4. 20-Seed Active CEGIS** | 1D EMD / Var-Ratio $\rho$ / All-17k $r$ AULC<br>Screen Savings vs `cellgemma_magnitude` | `cellgemma_mag`: `0.288 / 0.409 / 0.763`<br>`random`: `0.274 / 0.416 / 0.785` | **`0.270 / 0.440 / 0.793`** (#1 all 4)<br>**`1.45×` EMD** (`p=1.0e-5`), **`1.41×` VR** | Naive magnitude prioritization underperforms random; sheaf uncertainty wins on VR $\rho$ vs random (`p=0.0049`) |
| **5. Lean 4 Certification** | `src/SGC/Bio/` (`Lean v4.25.2` / `Mathlib v4.25.2`) | — | **16 / 16 Sorry-Free Theorems** | Parseval $W_{2,M}^2$, monotone clamp+sort non-expansiveness, Cayley $O(K)$ gauge invariance, $B_1$ apathy bound |

<p align="center">
  <img src="https://github.com/JasonShroyer/sgc-bio/raw/HEAD/results/0226_pub/fig2_bimodal_recovery.png" alt="Single-cell distributional and quantile recovery" width="94%" /><br />
  <em><b>Figure 2.</b> K=8 Hermite–Gaussian fibers with Cayley orthogonal sheaf transport slash single-cell 1D EMD 24–40%, jump variance-ratio correlation 9.4–12.7× over scalar CellGemma, and track true LST1 single-cell quantile profiles Q(u) on held-out doubles.</em>
</p>

<p align="center">
  <img src="https://github.com/JasonShroyer/sgc-bio/raw/HEAD/results/0226_pub/fig4_active_cegis_20seed.png" alt="20-seed closed-loop Active CEGIS learning curves" width="94%" /><br />
  <em><b>Figure 4.</b> 20-seed closed-loop Active CEGIS Virtual Lab under frozen hyperparameters (shaded 95% bootstrap CIs). Prioritizing by foundation-model magnitude degrades single-cell EMD and genome-wide accuracy below random, while <code>sgc_active_cegis</code> leads all four metrics.</em>
</p>

---

## Quickstart & Offline Verification

### 1. Instant CPU Install & Unit Tests (`11/11`, < 3 seconds)

All 11 unit tests run purely offline on CPU with zero large data downloads, verifying zero split leakage, exact discrete Parseval–Wasserstein isometry (`atol < 1e-5`), Cayley orthogonality (`P^T P = I`), orthogonal pass-through isolation, two-sided `B1` elevation, and zero pool-label leakage in active selection.

```bash
git clone https://github.com/JasonShroyer/sgc-bio.git
cd sgc-bio

# Lightweight CPU install (Linux / macOS / Windows)
pip install -e .
pytest -q
```

Or with [`uv`](https://docs.astral.sh/uv/):

```bash
uv venv --python 3.12
uv pip install -e .
uv run pytest -q
```

### 2. Full Benchmark Reproduction (Optional GPU Pipeline)

- **Hardware requirements:** Caching frozen `google/cellgemma-e4b` (`bfloat16`) outputs across all 236 Norman perturbations requires a CUDA GPU with `>= 24 GB` VRAM (measured: `25.68 GB` peak VRAM, `8.37 s/pert` at `batch_size=12` on an RTX 5090). Once `results/0226a_norman_baseline/cellgemma_aprior_cache.npz` is cached, training `sgc_sheaf` runs in **< 25 seconds** on GPU (or a few minutes on CPU), and the 20-seed Active CEGIS sweep runs in ~40 minutes on an RTX 5090.
- **Install full CellGemma extras & run stages:**

```bash
pip install -e ".[cellgemma]"

# 1) Download NormanWeissman2019_filtered.h5ad (Zenodo 7041849) into data/ and cache frozen CellGemma outputs
sgc-bio-cache

# 2) Train & evaluate CellGemma x sgc_sheaf + 5 comparators across Axes 1-3
sgc-bio-sheaf

# 3) Run zero-anchor orthogonal pass-through, two-sided B1 audit, and 5-seed Active CEGIS
sgc-bio-cegis

# 4) Run frozen-hyperparameter 20-seed Active CEGIS power confirmation & export figures/LaTeX tables
sgc-bio-pub
```

Every script resolves paths relative to the repository root automatically (override via `SGC_BIO_ROOT=/path/to/sgc-bio`). Preprint sources compile directly from `paper/` via `pdflatex main && bibtex main && pdflatex main && pdflatex main`.

---

## Formal Lean 4 Certification (`SGC.Bio`)

All 16 finite-dimensional geometric invariants implemented in `src/sgc_bio/{sgc_sheaf.py, b1_radar.py}` are machine-checked without `sorry` or custom axioms (`[propext, Classical.choice, Quot.sound]` only) in [`JasonShroyer/sgc-lean`](https://github.com/JasonShroyer/sgc-lean/tree/main/src/SGC/Bio):

- **`HermiteWasserstein.lean`:** `discrete_wasserstein_parseval`, `mean_and_variance_mode_separation`, `clamp_nonexpansive`, `sort_rearrangement_nonexpansive`, `monotone_nonneg_projection_nonexpansive`.
- **`CayleySheaf.lean`:** `cayley_one_add_isUnit`, `cayley_orthogonal`, `cayley_preserves_norm`, `sheaf_coboundary_nonneg`, `sheaf_coboundary_zero_iff_flat`, `sheaf_coboundary_gauge_invariant`, `sheaf_laplacian_energy_descent`.
- **`SemidirectB1.lean`:** `orthogonal_projection_pythagorean`, `spectral_defect_ratio_mem_unit`, `zero_anchor_passthrough_orthogonal_shrinkage`, `twosided_b1_apathy_lower_bound`.
- **`Statement.lean` & `DEVIATIONS.md`:** One-command `#print axioms` verification and explicit documentation of formal boundaries (finite `M`-grid vs. continuous limit, exact $\mathbb{R}$ vs. `float32`/`bfloat16`, symmetric PSD vs. row-normalized sheaf Laplacian, and empirical SGD generalization).

---

## Limitations & v2 Roadmap

1. **Completely unseen pairs (`both_genes_unseen`) 1D EMD:** While the zero-anchor orthogonal pass-through lifts `both_unseen` All-17k `r` (`0.500` vs. `CellGemma` `0.471`), DE20 `r` (`0.683`), and Variance-Ratio $\rho$ (`+0.235` vs. `-0.067`), 1D EMD (`0.446`) still trails scalar `CellGemma` (`0.362`) when no single-gene anchor is present.
2. **Zero-inflation point mass & fixed HVG cutoff:** Smooth degree-7 Hermite polynomials round the piecewise dropout kink at $u = p_0$ (e.g., `27%` zeros on `LST1`), and genes nearly silent in control cells such as `CLC` (`98.05%` control zeros) fall outside the train-only top-2,000 active gene filter.
3. **v2 Roadmap:** Factor gene fibers into explicit **Hurdle–Hermite fibers** $(p_0, \mathrm{Hermite}_K \text{ on } X \mid X > 0)$ with a zero-anchor variance shrinkage gate, then test **cross-cell-line Cayley sheaf transport** on Replogle CRISPRi (`K562` $\leftrightarrow$ `RPE1`).

---

## Citation

```bibtex
@article{shroyer2026sgcbio,
  title   = {Formally Certified Hermite--Gaussian Cellular Sheaves for Single-Cell Perturbation Dynamics, Epistasis, and Active Experimental Design},
  author  = {Shroyer, Jason},
  year    = {2026},
  month   = dec,
  url     = {https://github.com/JasonShroyer/sgc-bio/blob/main/paper/main.pdf}
}
```

## License

Released under the [Apache-2.0 License](https://github.com/JasonShroyer/sgc-bio/blob/HEAD/LICENSE).
