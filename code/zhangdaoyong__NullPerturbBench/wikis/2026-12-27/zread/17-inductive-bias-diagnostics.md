

This page documents Stage 5's core routine — `run_inductive_bias_diagnostics()` — which audits whether the virtual perturbation outputs of **Geneformer-V2-104M** (Stage 2) and **scTenifoldKnk** (Stage 3) are driven by engine-specific systematic covariates rather than biology, and then measures cross-method agreement *after* removing those covariates. The headline question is stated in the repository's own thesis: the benchmark exists to characterize "opposing inductive biases in zero-shot virtual perturbation models," and this is the code that quantifies that characterization. The routine consumes only derived Stage 2–3 per-gene shift tables, raw Wu et al. counts (to rebuild the exact baseline), and the Stage 3 denoised GRN — no re-inference is performed.

Sources: [README.md](README.md#L5-L8), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L1-L14)

## Conceptual Architecture: Why Bias Auditing Precedes Cross-Method Comparison

The two engines ingest fundamentally different representations of the same ER+ epithelial cells, so each inherits a different trivial confounder. Geneformer's per-gene score `mean_shift` is the mean of `1 − cosine(h_WT[g], h_PT[g])` across cells at the penultimate hidden layer — a quantity that plausibly tracks how highly expressed (and thus how strongly tokenized) a gene is. scTenifoldKnk's per-gene score `displacement` is the Euclidean distance `‖Y_WT[g] − Y_KO[g]‖₂` in the jointly aligned manifold, and because the virtual knockout zeroes only the target's **outgoing row** of the GRN, hub genes with large out-degree are structurally disposed to large displacements. A raw Spearman correlation between the two engines' rankings therefore confounds "true biological convergence" with "shared response to covariates like expression magnitude." Stage 5 decomposes this: measure each engine's coupling to its natural confounder, regress it out, and only then compare.

```mermaid
flowchart LR
    subgraph Inputs["Shared inputs"]
        WU["Wu raw counts<br/>ER+ Cancer Epithelial"]
        GRN["Denoised directed GRN<br/>st_grn_denoised.npy"]
    end
    subgraph Cov["Bias covariates"]
        ME["mean_expr (log1p CP10K)"]
        DR["det_rate"]
        OD["GRN out-degree Σ&#124;W&#124;"]
    end
    subgraph Out["Engine outputs"]
        GF["gf mean_shift<br/>1 − cosine(h_WT, h_PT)"]
        ST["st displacement<br/>‖Y_WT − Y_KO‖₂"]
    end
    subgraph D5["Stage 5 diagnostics"]
        RAW["Raw Spearman sweep<br/>(5 confounder ρ + cross-ρ)"]
        RES["Two-covariate OLS"]
        RX["Residualized cross-ρ"]
        A4["APP4 residual percentiles"]
        GT["Residuals vs L1000 CRISPR &#124;z&#124;"]
    end
    WU --> ME
    WU --> DR
    GRN --> OD
    GF --> RAW
    ST --> RAW
    ME --> RAW
    DR --> RAW
    OD --> RAW
    GF --> RES
    ST --> RES
    ME --> RES
    DR --> RES
    OD --> RES
    RES --> RX --> GT
    RES --> A4
```

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L214-L238), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L12-L17), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L79-L132)

> [!TIP]
> The choice of **out-degree** (row sums of |W|) as the primary GRN degree covariate is not arbitrary — scTenifoldKnk's knockout operator is `W_KO[t_pos, :] = 0`, zeroing outgoing edges only. Using total degree as the primary covariate would mis-specify the hub confounder that the knockout operator can actually propagate; total degree is retained solely as a sensitivity check (`rho_ST_vs_totdeg`).

## Covariate Reconstruction from First Principles

Rather than trusting cached summaries, the routine re-derives the exact baseline the engines were calibrated against: all Wu et al. cells with `celltype_major == "Cancer Epithelial"` and `subtype == "ER+"` are selected from the raw sparse MTX, library-size normalized to counts-per-10K, `log1p`-transformed, and reduced to two per-gene statistics — `mean_expr` (mean of log1p CP10K) and `det_rate` (fraction of cells with nonzero count). This mirrors the normalization contract established in Stage 1, guaranteeing the diagnostics and the engines share an identical expression scale. Zero libraries are guarded with a `lib == 0 → 1.0` substitution before normalization.

On the network side, the routine loads `st_grn_denoised.npy` (with a defensive fallback to the undenoised `st_grn_sym.npy` if tensor denoising output is absent) together with `st_gene_names.npy`, then computes `out_deg` as row sums and `tot_deg` as row-plus-column sums of |W|, indexed by gene symbol.

| Covariate | Definition | Reconstructed from | Confounder diagnosed |
|---|---|---|---|
| `mean_expr` | Per-gene mean of log1p(CP10K) over ER+ malignant epithelial cells | Wu raw MTX re-read | Expression-magnitude coupling in both engines |
| `det_rate` | Per-gene fraction of cells with count > 0 | Wu raw MTX re-read | Dropout/token-rank sensitivity in Geneformer |
| `grn_abs_deg` (out-degree) | Σⱼ&#124;W[g,j]&#124; over the denoised directed GRN | Stage 3 CP-ALS tensor output | Hub-propagation bias in scTenifoldKnk |
| `grn_tot_deg` | out-degree + in-degree | Same matrix, column sums added | Sensitivity check only |

Sources: [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L80-L107), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L2-L11)

## The Raw Bias Sweep Across Ten Virtual Knockouts

For each of ten perturbation profiles — HDAC1/2/3 single knockouts, the two- and three-gene HDAC combinations, the IFN-axis KOs (JAK1, JAK2, JAK1_JAK2, STAT1), and ESR1 — the routine intersects the Geneformer and scTenifoldKnk per-gene tables with the covariate indices, then computes a six-statistic Spearman sweep per perturbation. This produces a *bias fingerprint* per KO: how strongly each engine's response magnitude is explained by its own structural confounder, plus the naive cross-method agreement before any correction.

| Metric | Computed as | Diagnostic meaning |
|---|---|---|
| `rho_GF_vs_expr` | Spearman(`mean_shift`, `mean_expr`) | Expression-magnitude dominance in Geneformer |
| `rho_GF_vs_det` | Spearman(`mean_shift`, `det_rate`) | Dropout/token-rank sensitivity in Geneformer |
| `rho_ST_vs_expr` | Spearman(`displacement`, `mean_expr`) | Expression coupling in scTenifoldKnk |
| `rho_ST_vs_deg` / `rho_ST_vs_totdeg` | Spearman(`displacement`, out/total degree) | GRN hub bias (primary + sensitivity) |
| `rho_cross_raw` | Spearman(Geneformer, scTenifoldKnk) | Naive agreement — confounded by the above |

The shared gene intersection (`gf.index ∩ st.index ∩ deg_s.index`) is computed per perturbation, so `n_shared` is recorded alongside every row — important because Geneformer scores only genes it can tokenize and detect in the cell pool, while scTenifoldKnk scores its fixed 2,000-gene GRN vertex set.

Sources: [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L109-L132), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L20-L24)

## Two-Covariate OLS Residualization

The correction itself is deliberately minimal and fully documented in-line, matching the manuscript's Materials & Methods: for each engine, the log-transformed response is regressed on two covariates via ordinary least squares, and the residuals become the bias-free signal.

| Engine | Response (log10 scale) | Design matrix (OLS) | Interpretation of residuals |
|---|---|---|---|
| Geneformer-V2 | `log10(mean_shift + 1e-8)` | `log10(mean_expr + 1e-4)` + `det_rate` (linear) | Shift magnitude not explained by expression/detection |
| scTenifoldKnk | `log10(displacement + 1e-9)` | `log10(out_degree + 1e-4)` + `log10(mean_expr + 1e-4)` | Displacement not explained by hub status/expression |

Two implementation details carry statistical weight. First, the **asymmetric epsilon offsets** place both responses and covariates strictly on the positive real line so `log10` is defined everywhere, while keeping near-zero shifts distinguishable — the response offsets (1e-8, 1e-9) are three orders of magnitude smaller than the covariate offsets (1e-4), preserving rank fidelity for small-effect genes. Second, the residualization is *per-perturbation*: the regression is re-fit on each KO's shared gene set, so a gene's residual is conditioned on that perturbation's own covariate-response geometry.

```mermaid
flowchart TD
    A["Load gf_/st_&lt;pert&gt;_gene_shifts.csv"] --> B["Intersect shared genes<br/>with covariate indices"]
    B --> C["Raw Spearman sweep<br/>(6 statistics)"]
    C --> D["GF: log10(shift+1e-8) ~<br/>log10(expr+1e-4) + det_rate"]
    C --> E["ST: log10(disp+1e-9) ~<br/>log10(outdeg+1e-4) + log10(expr+1e-4)"]
    D --> F["gf_resid"]
    E --> G["st_resid"]
    F --> H["Spearman(gf_resid, st_resid)<br/>= rho_cross_resid"]
    G --> H
    F --> I["Percent-rank residuals"]
    G --> I
    I --> J["APP4 mean residual percentile<br/>(HLA-A, B2M, TAP1, PSMB8)"]
    H --> K["cross_method_raw_vs_resid.csv"]
    J --> K
    B --> L["del_HDAC2 → per-gene bias table"]
    L --> K
```

The **residualized cross-method correlation** (`rho_cross_resid`) is the headline statistic of the entire benchmark: comparing it against `rho_cross_raw` quantifies exactly how much apparent inter-engine agreement was an artifact of shared covariate response versus genuine biological convergence. Because residuals are unbounded and can be negative, the routine immediately converts them to within-perturbation percent ranks (`rank(pct=True)`), then averages those percentiles over the four antigen-presentation genes (APP4: HLA-A, B2M, TAP1, PSMB8) per method — yielding `APP4_gf_resid_pct` and `APP4_st_resid_pct`, the bias-corrected counterpart to the raw APP4 percentiles reported by the engines themselves.

> [!TIP]
> Never "clean up" the epsilon constants in the regression specs without re-validating the full rho ordering. Because Spearman is rank-based, the *relative* offsets between response (1e-8/1e-9) and covariate (1e-4) scales — not their absolute values — determine which near-zero genes are pulled into the linear regime of the log transform, and this choice propagates directly into `rho_cross_resid` and every downstream bootstrap interval.

Sources: [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L134-L162)

## The del_HDAC2 Reference Table

HDAC2 is the focal knockout of the pharmacological thesis, so its full per-gene decomposition is persisted as a standalone artifact: for every shared gene, the table records both covariates (`mean_expr`, `det_rate`), both degree metrics (`grn_abs_deg`, `grn_tot_deg`), both raw engine scores (`gf_shift`, `st_disp`), and both OLS residuals (`gf_resid`, `st_resid`). This single CSV is the reproducible substrate for every bias figure and for the bootstrap intervals computed later — a reader can reconstruct any headline correlation from it without re-running either engine. Stage 6 later bootstraps three reference correlations from exactly these columns (GF vs expression, ST vs out-degree, and the residualized cross-method pair).

Sources: [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L164-L172)

## Ground-Truth Relevance of the Residualized Signal

Removing variance always inflates apparent "purity" — so the routine closes the loop by asking whether the residual signal still carries biological information. It loads the LINCS L1000 Phase II Level 5 GCTX matrix (`GSE70138_level5.gctx`) directly via `h5py`, filters signatures to MCF-7 CRISPR perturbations (`pert_type == "trt_xpr"`), maps landmark probe IDs to symbols through `gene_info.txt`, and averages all replicate signatures per target into a consensus z-score profile for HDAC1, HDAC2, and HDAC3. It then re-fits the same two OLS residualizations on each engine's intersection with this empirical profile and correlates the residuals against the empirical `|z|` magnitude.

This yields a per-target verdict — `gf_resid_vs_crispr_abs_rho` and `st_resid_vs_crispr_abs_rho` (with p-values) — embedded in `inductive_bias_summary.json`. A materially positive rho here demonstrates that bias removal did not sterilize the models: the covariate-free component of each engine's response still tracks how strongly the *real* CRISPR perturbation moved each gene in MCF-7 cells. This is the evidentiary bridge between the diagnostics stage and the cross-modal benchmark alignment performed in Stage 4.

Sources: [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L177-L216)

## Artifacts, Execution Order, and Pipeline Position

The diagnostics write three artifacts under `results/stage5_diagnostics/`, with granularities designed for different consumers — a machine-readable summary for the manuscript, a flat per-perturbation table for figure panels, and a per-gene deep-dive table for audit and bootstrapping.

| Artifact | Granularity | Contents |
|---|---|---|
| `inductive_bias_summary.json` | Per-perturbation + per-HDAC-target | Full raw/residual rho set, APP4 residual percentiles, `resid_vs_crispr` block |
| `cross_method_raw_vs_resid.csv` | 10 rows (one per KO) | All six raw Spearman statistics, `rho_cross_raw`/`rho_cross_resid` with p-values, APP4 pcts |
| `del_HDAC2_bias_table.csv` | Per shared gene | Covariates, both degree metrics, raw scores, residuals |

Execution is a single entry point: `python code/05_diagnostics_and_consistency.py`. Its `__main__` guard first validates the required Wu et al. input, then runs `finish_stage1_purity()` — which retrofits the TCGA immune-purity-adjusted ESR1/methylation regressions into the Stage 1 JSON (detailed coverage belongs to [Immune-Purity Adjusted Regressions](7-immune-purity-adjusted-regressions)) — before invoking `run_inductive_bias_diagnostics()`. Runtime dependencies are deliberately thin: `statsmodels` for OLS, `h5py` for the GCTX read, and `scipy`/`numpy`/`pandas` for everything else; no torch/transformers/GPU is needed at this stage.

Two downstream hand-offs complete the picture. The **uncertainty quantification** of these exact statistics — percentile bootstraps of the raw cross-method rho for all ten perturbations and of the three `del_HDAC2` reference correlations — is Section 3 of `compute_uncertainty_and_meta()` in the same file and is covered in [Meta-Analysis & Bootstrap Intervals](18-meta-analysis-and-bootstrap-intervals). And Stage 6 wires the entire `results/stage5_diagnostics/` directory into figure rendering, where the bias fingerprint becomes publication panels — see [Publication Figure Generation](20-publication-figure-generation). For the upstream provenance of the two engine outputs being diagnosed, see [In-Silico Deletion & Overexpression](9-in-silico-deletion-and-overexpression) and [Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation).
