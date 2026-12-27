

This page documents the deconfounding layer of the Cohort & Multi-Omics Foundation: a family of ordinary least squares (OLS) regressions that test whether the inverse coupling between `ESR1` and antigen-presentation machinery (APP4/APP8 axis genes) in bulk TCGA-BRCA tumors survives adjustment for immune-content covariates — pan-leukocyte `PTPRC` expression and quanTIseq-inferred CD8 T-cell fraction. The implementation is split across two pipeline stages: a first-pass regression in Stage 1, and a canonical refinement (including an extended methylation variant) in Stage 5 that writes results back into the Stage 1 summary JSON. Understanding this dual-stage structure is essential before modifying either file.

## Motivation: Why Immune Purity Confounds the ESR1–APP Association

Bulk tumor RNA-seq measures a mixture of malignant epithelial cells and infiltrating immune cells. Because ER+ tumors typically have lower immune infiltration than basal-like tumors, a raw negative correlation between `ESR1` and MHC-I antigen-presentation genes could reflect differences in leukocyte content rather than a tumor-intrinsic regulatory relationship. The single-cell stages of this pipeline ([Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis)) resolve this at the cell level by physically excluding non-epithelial cells; the immune-purity regression is the bulk-cohort analogue, statistically partialling out immune signal instead of gating it away.

The regression therefore answers a specific architectural question: **does the ESR1 → APP4 inverse slope persist after removing two orthogonal proxies of immune content?** The two covariates were chosen for complementarity — `PTPRC` is an expression-based pan-leukocyte marker, while `qTIL10_T.cells.CD8` is a deconvolution-based T-cell estimate; agreement between the two reduces the risk that a single deconvolution artifact drives the result.

Sources: [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L289-L308), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L1-L14)

## Covariate Assembly: Data Sources and Column Engineering

The immune-content covariates are not derived tables of their own; they are joined onto the per-tumor expression frame at load time from three artifacts under `data/processed/`: `expr_tumor.parquet` (bulk tumor expression), `clin_cohort.csv` (PAM50/ER/stage/survival), and `immune_tcga.parquet` (quanTIseq output). The assembly pattern is identical in both stages — a deliberate redundancy so that Stage 5 can re-derive covariates without depending on Stage 1's in-memory state.

| Column | Source | Role in regression | Introduced at |
|---|---|---|---|
| `PTPRC` | `expr_tumor.parquet` | Pan-leukocyte expression proxy | Stage 1: L303–304 / Stage 5: L40 |
| `q_T_cells_CD8` (Stage 1) / `q_CD8` (Stage 5) | `immune_tcga.parquet` → `qTIL10_T.cells.CD8` | quanTIseq CD8 T-cell fraction | Stage 1: L305–308 / Stage 5: L41 |
| `CYT_score` | `immune_tcga.parquet` → `CYT` | Cytolytic activity; joined but **not used** in the regression | Stage 1: L305–308 |
| `is_luminal` | Derived from `PAM50 ∈ {Luminal A, Luminal B}` | Exposure indicator (methylation regression only) | Stage 5: L42 |

> [!TIP]
> The `CYT_score` column is joined in Stage 1 but never enters a design matrix — it is present for potential sensitivity analyses. Do not mistake its presence in `tcga_app_multiomics.csv` for regression usage; only `PTPRC` and the CD8 fraction appear in the covariate blocks.

Sources: [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L291-L308), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L37-L42)

## Regression Specification: Raw Spearman vs. Immune-Adjusted OLS

Each of the six targets — the `APP4` composite score (`HLA-A`, `B2M`, `TAP1`, `PSMB8` means) plus individual `HLA-A`, `B2M`, `TAP1`, `PSMB8`, `NLRC5` — receives two paired statistics: a **raw Spearman correlation** with `ESR1` (rank-robust, unadjusted) and an **OLS coefficient for `ESR1`** from the three-covariate model. The design matrix is built with `sm.add_constant` over `[ESR1, PTPRC, q_T_cells_CD8]`, so the reported quantity is the partial slope ∂(target)/∂(ESR1) holding immune content fixed. Rows with any missing value among exactly the modeled columns are dropped via a single `dropna()` before fitting — an all-or-nothing complete-case policy that keeps raw and adjusted statistics comparable on identical samples.

```mermaid
flowchart LR
    subgraph Inputs["data/processed/"]
        ET[expr_tumor.parquet]
        CL[clin_cohort.csv]
        IM[immune_tcga.parquet]
    end
    subgraph Frame["Per-tumor frame (join on TCGA sample ID)"]
        E["ESR1 + APP genes<br/>+ APP4 composite"]
        P["PTPRC"]
        Q["qTIL10_T.cells.CD8"]
    end
    ET --> E
    CL --> E
    IM --> Q
    ET --> P
    E --> SP["stats.spearmanr<br/>(raw rho, p)"]
    E --> OLS["OLS: target ~ ESR1 + PTPRC + q_CD8<br/>(beta_ESR1, p)"]
    P --> OLS
    Q --> OLS
    SP --> J["JSON: tcga_purity_adjusted_ESR1"]
    OLS --> J
```

The dual-reporting pattern (raw ρ alongside adjusted β) is the core inferential device: a claim of tumor-intrinsic inverse coupling requires the adjusted OLS slope to remain negative and significant while the raw Spearman may be inflated by immune mixture. Note the contrast in estimator choice — Spearman for the unadjusted baseline (robustness against non-linearity in the mixture), OLS for the adjusted estimate (needed to obtain a partialled linear slope and its parametric p-value).

Sources: [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L388-L400)

## Two-Stage Execution Architecture: First Pass and Canonical Refinement

The regressions exist in two deliberately non-identical copies. Stage 1 runs a guarded first pass (`if "PTPRC" ... and "q_T_cells_CD8" ...`) that emits beta and p-value only. Stage 5's `finish_stage1_purity()` — the **first function executed** in its main block, ahead of inductive-bias diagnostics — re-derives everything from the persisted Stage 1 CSV plus the raw parquets, and enriches the output with the OLS t-statistic. Crucially, Stage 5 then performs a JSON write-back: it loads `tcga_scanb_app_stats.json`, **overwrites** `tcga_purity_adjusted_ESR1` with the enriched records, and adds the new `tcga_purity_adjusted_methylation` key. This means the Stage 5 run mutates a Stage 1 artifact — the canonical downstream view of the purity-adjusted results is defined by Stage 5, not Stage 1.

```mermaid
sequenceDiagram
    participant S1 as Stage 1 (01_epithelial)
    participant J as tcga_scanb_app_stats.json
    participant S5 as Stage 5 (05_diagnostics)
    participant F6 as Stage 6 (06_figures)
    S1->>S1: guarded OLS (beta, p only)
    S1->>J: write tcga_purity_adjusted_ESR1
    S5->>J: load Stage 1 CSV + parquets, refit with t-statistic
    S5->>S5: methylation regression (is_luminal variant)
    S5->>J: overwrite ESR1 key, append methylation key
    F6->>J: read betas + t-values for Figure 1 Panel E
```

| Property | Stage 1 first pass | Stage 5 canonical refinement |
|---|---|---|
| Target genes | APP4, HLA-A, B2M, TAP1, PSMB8, NLRC5 | identical |
| Covariates | ESR1 + PTPRC + q_T_cells_CD8 | ESR1 + PTPRC + q_CD8 |
| Reported statistics | `spearman_raw`, `p_raw`, `ols_beta_ESR1_adj_immune`, `ols_p_ESR1_adj_immune` | same **+** `ols_t_ESR1_adj_immune` |
| Methylation variant | absent | `beta_luminal_adj_immune`, `p_luminal_adj_immune` |
| Failure mode if covariates missing | silently skipped (guarded block) | raises KeyError at `df_t["PTPRC"]` |
| Consumed downstream | superseded | Figure 1 Panel E |

> [!TIP]
> The guarded Stage 1 block means a corrupted `immune_tcga.parquet` would not fail Stage 1 — it would simply omit the key, and the failure would surface later as a `KeyError: 'tcga_purity_adjusted_ESR1'` in Stage 6's figure code. Stage 5's unguarded column access fails fast instead. When debugging, locate the breakage point by checking which stage raises first.

Sources: [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L389-L400), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L36-L76), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L403-L407)

## The Methylation Extension: Subtype Effect on 450K Beta Values

Stage 5 introduces a second regression family with a different estimand. Instead of asking whether `ESR1` tracks APP genes, it asks whether **promoter methylation beta values** (`meth_{g}` columns for `HLA-A`, `B2M`, `TAP1`, `PSMB8`, `NLRC5`, produced by the Stage 1 450K probe aggregation) differ between luminal (Luminal A/B) and non-luminal tumors — again adjusting for `PTPRC` and `q_CD8`. The exposure is the binary `is_luminal` indicator, and the sample is restricted to the three PAM50 classes `Luminal A, Luminal B, Basal-like` before `dropna()`. The reported coefficients are `beta_luminal_adj_immune` (partial difference in mean beta for luminal vs. basal-like, in beta units) and its p-value. This isolates a subtype-specific epigenetic signal (e.g., NLRC5 promoter methylation in luminal tumors) from the immune-content gradient that would otherwise correlate with both PAM50 class and methylation. The Stage 1 methylation pipeline that produces the per-gene beta columns consumed here — probe annotation regex mapping and streaming parse of the gzipped 450K matrix — is documented separately in [TCGA-SCAN-B Multi-Omics Validation](6-tcga-scan-b-multi-omics-validation).

Sources: [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L57-L69), [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L315-L364)

## Artifact Flow: JSON Schema and Publication Rendering

Both regression families converge on the single Stage 1 summary artifact, which becomes the sole interface to visualization. The relevant JSON schema after a full Stage 1 → Stage 5 run:

| JSON key | Contents | Producer (final) | Consumer |
|---|---|---|---|
| `tcga_purity_adjusted_ESR1[g]` | `spearman_raw`, `p_raw`, `ols_beta_ESR1_adj_immune`, `ols_t_ESR1_adj_immune`, `ols_p_ESR1_adj_immune` | Stage 5 `finish_stage1_purity()` | Figure 1 Panel E |
| `tcga_purity_adjusted_methylation[g]` | `beta_luminal_adj_immune`, `p_luminal_adj_immune` | Stage 5 `finish_stage1_purity()` | Annotation text in Panel E |

Figure 1 Panel E ("TCGA purity-adjusted ESR1 inverse coupling") renders horizontal bars of the adjusted ESR1 slopes for all six targets against a zero reference line, annotating each bar with its t-statistic, with the x-axis explicitly labeled "ESR1 OLS slope (adj. for PTPRC + CD8)". The methylation and SCAN-B context are injected as a static annotation box. Because the panel reads the JSON key directly (not the CSV), any change to the key names in Stage 5's write-back will break figure generation — the key strings form the de facto contract between Stages 1, 5, and 6.

Sources: [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L428-L446), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L71-L76), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L186-L207)

## Design Trade-offs: What This Approach Does and Does Not Guarantee

| Aspect | Strength | Limitation to keep in mind |
|---|---|---|
| Covariate redundancy (PTPRC + quanTIseq CD8) | Two independent immune proxies reduce single-deconvolution artifact risk | Neither captures macrophage/other compartments; `CYT_score` is joined but unused |
| Complete-case `dropna()` | Raw and adjusted stats share identical samples | Sample count is implicit (no `n` stored in the JSON record) |
| OLS on bulk log-expression | Yields interpretable partial slopes for Figure 1E | Residual confounding by purity itself (no direct tumor-purity estimate; immune proxies only) |
| Stage 5 write-back to Stage 1 JSON | Single canonical artifact downstream | Stage 1 standalone output is stale after Stage 5 runs; re-running Stage 1 alone reverts t-statistics |

The regressions adjust for immune **content**, not for tumor **purity** per se — the page title's "immune-purity" refers to the joint deconfounding of immune infiltration, which in bulk cohorts is the dominant purity-related confounder. For cell-level resolution of the same question — where immune cells are removed physically rather than statistically — continue to [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis); for how the derived per-gene methylation columns feeding the Stage 5 extension are constructed, see [TCGA-SCAN-B Multi-Omics Validation](6-tcga-scan-b-multi-omics-validation). The downstream OLS residualization applied to perturbation-engine outputs (a different design matrix with the same statsmodels idiom) is covered in [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics), and rendering of Figure 1 in [Publication Figure Generation](20-publication-figure-generation).
