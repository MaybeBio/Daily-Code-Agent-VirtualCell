

This page dissects the uncertainty-quantification layer of NullPerturbBench, implemented as `compute_uncertainty_and_meta()` inside Stage 5 (`code/05_diagnostics_and_consistency.py`). Whereas the preceding [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics) page covers *point estimates* — bias correlations, OLS residualization, cross-method Spearman ρ — this module attaches statistical rigor to those estimates through two complementary mechanisms: a **DerSimonian-Laird random-effects meta-analysis** that pools effect sizes across the Wu (GSE176078) and Pal (GSE161529) epithelial cohorts, and a **1,000-resample nonparametric bootstrap** that delivers 95% confidence intervals across three estimation domains (cross-cohort epithelial, LINCS L1000 ground truth, and cross-method virtual perturbation). Everything is computed purely from derived Stage 1–5 tables, making this a self-contained reproducibility checkpoint before [Publication Figure Generation](20-publication-figure-generation).

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L1-L14), [README.md](/README.md#L20)

## Architectural Position: A Terminal Aggregation Stage

Within Stage 5, uncertainty quantification runs last in the module's `__main__` orchestration — after `finish_stage1_purity()` and `run_inductive_bias_diagnostics()` — because it is a *consumer* of artifacts produced earlier in the same script. It re-reads `wu_epithelial_pseudobulk.csv` / `pal_epithelial_pseudobulk.csv` (Stage 1), the four LINCS APP tables (Stage 4), per-perturbation gene-shift tables (Stages 2–3), and — critically — the two diagnostics outputs `cross_method_raw_vs_resid.csv` and `del_HDAC2_bias_table.csv` written by the function immediately preceding it. This dependency chain is hard-coded in `__main__`, so reordering the calls would break the bias-domain bootstrap.

```mermaid
flowchart TB
    subgraph INPUTS["Derived upstream artifacts"]
        WU["wu_epithelial_pseudobulk.csv<br/>(Stage 1)"]
        PAL["pal_epithelial_pseudobulk.csv<br/>(Stage 1)"]
        L4["mcf7_crispr_53_app.csv<br/>mcf7_compounds_1760_app.csv<br/>mcf7_compounds_24h_app.csv<br/>(Stage 4)"]
        GF["gf_{pert}_gene_shifts.csv<br/>(Stage 2)"]
        ST["st_{pert}_gene_shifts.csv<br/>(Stage 3)"]
        DIA["cross_method_raw_vs_resid.csv<br/>del_HDAC2_bias_table.csv<br/>(Stage 5, prior step)"]
    end

    subgraph KERNELS["Statistical kernels"]
        HG["_hedges_g<br/>d → J·d + var_g"]
        DL["_meta_dl<br/>Q, τ², I², FE/RE pooling"]
        BD["_boot_diff<br/>vectorized B×n resampling"]
        BS["_boot_spearman<br/>per-resample rank loop"]
    end

    subgraph DOMAINS["Three estimation domains"]
        D1["① Cross-cohort meta<br/>Wu+Pal ER+ vs Normal / TNBC"]
        D2["② LINCS lift CIs<br/>CRISPR KOs + HDACi screens"]
        D3["③ Cross-method & bias CIs<br/>10 KOs + del_HDAC2 diagnostics"]
    end

    OUT1["uncertainty_meta_and_ci.csv"]
    OUT2["uncertainty_meta_summary.json"]
    S11["Supplementary Table S11<br/>S11_Meta_and_Bootstrap_CI"]

    WU --> HG
    PAL --> HG
    HG --> DL --> D1
    WU --> BD
    PAL --> BD
    BD --> D1
    L4 --> BD --> D2
    GF --> BS
    ST --> BS
    DIA --> BS --> D3

    D1 --> OUT1
    D2 --> OUT1
    D3 --> OUT1
    OUT1 --> S11
    DL --> OUT2
```

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L403-L407), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L904-L917)

## Kernel 1: Small-Sample-Corrected Effect Sizes

The meta-analysis input is not a raw mean difference but a **Hedges' g** standardized effect, computed per cohort by `_hedges_g(x1, x0)`. The function first derives Cohen's *d* by pooling group variances with the classic `(n₁−1)s₁² + (n₀−1)s₀² / (n₁+n₀−2)` denominator, then applies the small-sample bias correction `J = 1 − 3/(4·df − 1)` where `df = n₁ + n₀ − 2`. Because epithelial pseudobulk samples are tiny (e.g., Wu: n=9 ER+ vs n=10 Normal; Pal: similarly handfuls of donor-level pseudobulks), this correction is material rather than cosmetic. The function also returns the large-sample sampling variance `var_g = (n₁+n₀)/(n₁·n₀) + g²/(2(n₁+n₀))`, which becomes the inverse-variance weight in the downstream pooling step.

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L219-L229)

## Kernel 2: The DerSimonian-Laird Random-Effects Engine

`_meta_dl(effects, variances)` implements the full DerSimonian-Laird (DL) workflow in a single stateless call. The fixed-effect (FE) arm pools via inverse-variance weights `w = 1/v`, yielding `fe = Σ(w·y)/Σ(w)` with Wald CI `fe ± 1.96·√(1/Σw)`. Heterogeneity is quantified by **Cochran's Q** (`Q = Σw(y − fe)²`, χ² test at `df = k − 1`), then the between-study variance is estimated as `τ² = max(0, (Q − df)/C)` with the DL scaling constant `C = Σw − Σw²/Σw` — the `max(0, ·)` truncation being the standard non-negativity constraint. **I²** is reported as a percentage with the same truncation. The random-effects (RE) arm then re-weights with deflated weights `w_re = 1/(v + τ²)`, producing the headline pooled estimate `re_g`, its standard error, a normal-approximation 95% CI, and a two-sided z-test p-value returned as a flat dictionary of 12 keys.

| Return key group | Fields | Interpretation |
|---|---|---|
| Fixed-effect pooling | `fe_g`, `fe_ci_lo`, `fe_ci_hi` | Inverse-variance pooled g under a common-effect assumption |
| Random-effect pooling | `re_g`, `re_se`, `re_ci_lo`, `re_ci_hi` | Primary reported estimate; CI via ±1.96·SE normal approximation |
| RE significance | `z_re`, `p_re` | z-statistic and two-sided normal-tail p-value |
| Heterogeneity | `Q`, `p_Q`, `I2_pct`, `tau2` | Cochran's Q, its χ² p-value, I² percentage, truncated τ² |

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L232-L253)

> [!TIP]
> Note that with exactly k=2 cohorts, Q is evaluated at df = 1, so τ² and I² are nearly saturated statistics — the RE weights function here primarily as a conservative variance-inflation device rather than a genuinely estimable heterogeneity decomposition. The DL machinery is nonetheless kept intact so the pipeline generalizes if additional epithelial cohorts are appended.

## Kernel 3: Two Bootstrap Variants, One Percentile Contract

Two bootstrap kernels share an identical confidence-interval contract — the **percentile method** at the 2.5th and 97.5th percentiles of B=1,000 resample statistics — but differ in resampling topology and implementation strategy, reflecting the statistical structure of their estimands.

| Property | `_boot_diff(a, b, rng, B)` | `_boot_spearman(x, y, rng, B)` |
|---|---|---|
| Estimand | `mean(a) − mean(b)` (e.g., APP4 lift) | Spearman ρ between paired vectors |
| Resampling scheme | **Independent** index draws per group (`rng.integers` of shape `(B, n_a)` and `(B, n_b)` separately) | **Paired** index draws — one `(B, n)` index matrix applied jointly to x and y, preserving gene-level coupling |
| Implementation | Fully vectorized: fancy-indexing `a[ia].mean(axis=1) − b[ib].mean(axis=1)` computes all B statistics in one NumPy pass | Explicit Python loop over B iterations, since Spearman ranking must be recomputed per resample |
| CI construction | `np.percentile(diffs, [2.5, 97.5])` | `np.percentile(vals, [2.5, 97.5])` |
| Return | `(observed, lo, hi)` 3-tuple | `(observed, lo, hi)` 3-tuple |

The paired-resampling choice in `_boot_spearman` is statistically mandatory: x and y here are per-gene quantities (shift vs. displacement, shift vs. baseline expression), and shuffling them independently would destroy the gene-pairing the correlation measures. Group independence in `_boot_diff`, conversely, is correct because cohort/condition samples are exchangeable units.

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L256-L275)

## Domain ①: Cross-Cohort Epithelial Meta-Analysis (Wu + Pal)

The first block operationalizes the manuscript's central APP4 claim with formal meta-analytic machinery. Pseudobulk tables are loaded and filtered to `n_cells ≥ 20` for the Wu cohort, then reduced to three condition vectors per cohort — ER+ cancer epithelial, Normal epithelial, and TNBC — via the `APP4` aggregate column. Two comparisons are meta-analyzed: **ER+ vs Normal** (the activation signal) and **ER+ vs TNBC** (the subtype-specificity check), each pooling one Hedges' g from Wu and one from Pal through `_meta_dl`. Per-cohort mean differences for ER+ vs Normal additionally receive `_boot_diff` intervals on the raw log1p(CP10K) scale. All four rows are emitted into the tidy result frame with distinct `category` tags (`Epithelial_Bootstrap`, `Cross_Cohort_Meta`) and combined sample sizes recorded in `n_info` (e.g., `n={len(wu_er)+len(pal_er)} vs {len(wu_norm)+len(pal_norm)}`). Only the meta rows carry finite `p_value` and `heterogeneity_I2_pct`; bootstrap rows deliberately carry `np.nan` in both columns — an interval is reported, not a test.

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L285-L323)

## Domain ②: LINCS L1000 Lift Confidence Intervals

The second block transfers the same `_boot_diff` kernel to the empirical ground-truth side, quantifying uncertainty on four HDAC-selective "lift" contrasts derived from Stage 4 tables: CRISPR HDAC1/2/3 vs the other 50 KOs on both **APP4** and **PSMB8 (landmark)**; and HDACi vs Other compounds on APP4, both across all 1,760 timepoints (contrast sizes n=9 vs 1,742) and within the **24 h-matched** subset that the manuscript treats as primary (n=8 vs 1,715). Each is a single stratified resample of the L1000 signature lists, tagged `category="LINCS_Bootstrap"` with the metric labeled as "Mean MODZ diff". This is where the pharmacological evidence for antigen-presentation activation — validated against the CRISPR reference from [CRISPR & Compound Screen Matching](15-crispr-and-compound-screen-matching) — acquires its error bars.

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L325-L350)

## Domain ③: Cross-Method and Inductive-Bias Intervals

The third block closes the loop with the diagnostics layer. First, for each of the 10 virtual perturbations (`del_HDAC1` through `del_ESR1`), the shared-gene intersection of Geneformer-V2 `mean_shift` and scTenifoldKnk `displacement` tables is bootstrapped with `_boot_spearman`, attaching confidence intervals to the raw cross-method discordance ρ values tabulated in [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics). Second, the saved `del_HDAC2_bias_table.csv` — the per-gene residualization audit table written earlier in Stage 5 — is re-read and bootstrapped along three axes: Geneformer shift vs baseline mean expression (the expression-magnitude bias), scTenifoldKnk displacement vs GRN out-degree (the network-degree bias), and the two **OLS-residualized** residual vectors against each other (the bias-corrected concordance). These rows carry categories `Cross_Method_Bootstrap` and `Inductive_Bias_Bootstrap`, each with `n_info` recording the shared-gene count.

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L352-L376)

## Output Contract: Tidy CSV + Structured JSON

The function writes two artifacts into `results/stage5_diagnostics/`. The first, `uncertainty_meta_and_ci.csv`, is a flat tidy table of 21 rows (2 epithelial bootstrap + 2 cross-cohort meta + 4 LINCS + 10 cross-method + 3 inductive-bias) with a uniform 10-column schema: `category`, `comparison`, `n_info`, `metric`, `estimate`, `ci_95_low`, `ci_95_high`, `p_value`, `heterogeneity_I2_pct`. The second, `uncertainty_meta_summary.json`, wraps the same rows plus a reproducibility header (`{"seed": ..., "n_bootstrap": ...}`) and the two meta-analysis dictionaries with per-cohort decomposition — `wu_hedges_g`/`wu_var`, `pal_hedges_g`/`pal_var` alongside the pooled DL fields — so a reader can trace exactly how each pooled estimate was assembled from its two cohort-level inputs.

| Column | Semantics | Filled for |
|---|---|---|
| `category` | One of 5 domain tags | All rows |
| `estimate` / `ci_95_low` / `ci_95_high` | Point estimate and percentile/Wald interval bounds | All rows |
| `p_value` | DL z-test p (meta) or NaN (pure bootstrap intervals) | Meta rows only |
| `heterogeneity_I2_pct` | Truncated I² | Meta rows only |
| `n_info` | Human-readable group sizes (e.g., `n=3 vs 50`) | All rows |

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L378-L391)

## Reproducibility Contract: One RNG, Fixed Order

Randomness is funneled through a single generator: `rng = np.random.default_rng(seed)` with `seed=20261119` and `B=1000` as function defaults. Every subsequent `_boot_diff` / `_boot_spearman` call draws from this *same stream in sequence*, which makes the entire 21-row CI table bit-for-bit reproducible across runs of the full pipeline — but also means the output is sensitive to call order within `compute_uncertainty_and_meta`, not merely to the seed value itself. This positions the module as a concrete example of the stream-discipline principles formalized in [Seeded Determinism & Environment](19-seeded-determinism-and-environment).

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L278-L283)

> [!TIP]
> Because all bootstrap calls consume one shared `default_rng` stream, inserting a new estimation domain — or reordering the existing `rows.extend` blocks — silently shifts every downstream CI. When extending this function, either append new domains strictly at the end of the function body, or instantiate a fresh seeded sub-generator per domain, to preserve published-figure reproducibility.

## Downstream Integration: Supplementary Table S11

Stage 6 is the sole consumer of the uncertainty artifacts. `build_supp_tables()` reads `uncertainty_meta_and_ci.csv` and writes it verbatim as sheet **S11_Meta_and_Bootstrap_CI** of `Supplementary_Tables.xlsx`, completing the S1–S11 workbook that ships as Electronic Supplementary Material. The meta-analysis results additionally surface in the manuscript's statistical narrative through the structured JSON, while the interval-bearing cross-method rows give Figures 3 and 5 their uncertainty framing. For the full artifact map — file paths, schemas, and generation order — see [Output Artifact Reference](21-output-artifact-reference).

Sources: [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L903-L918), [README.md](/README.md#L28)

## Where to Go Next

Having covered the bias diagnostics and their uncertainty quantification, the natural reading progression continues into reproducibility mechanics: [Seeded Determinism & Environment](19-seeded-determinism-and-environment) formalizes the RNG discipline introduced above, [Publication Figure Generation](20-publication-figure-generation) shows how the diagnostics and CI tables become Figures 1–6, and [Output Artifact Reference](21-output-artifact-reference) indexes every `stage5_diagnostics` artifact consumed downstream. If you arrived here from the engine pages, [Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation) and [Empirical P-Value Calibration](13-empirical-p-value-calibration) provide the upstream point-estimate machinery that this page places error bars around.
