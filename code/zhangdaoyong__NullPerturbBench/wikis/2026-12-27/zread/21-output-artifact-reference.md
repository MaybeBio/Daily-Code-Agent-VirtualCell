

This page is the canonical lookup for every file the NullPerturbBench pipeline writes to disk. Six sequential stages (code/01 → code/06) transform public cohort data into a layered artifact tree: per-stage derived results under `results/`, publication figures under `figures/`, and a consolidated supplementary workbook under `supplementary/`. Each artifact is documented here with its format, producing code path, content schema, and its role as an input to downstream stages.

Sources: [README.md](README.md#L23-L34), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L17-L33)

## Output Topology & Dependency Graph

Every stage script derives its output directory from the repository root and creates it idempotently with `os.makedirs(OUT, exist_ok=True)`, so a fresh clone produces the full tree without manual setup. The directory contract is strictly hierarchical: `results/stage1/` through `results/stage5_diagnostics/` hold intermediate and statistical artifacts, while Stage 6 writes only to `figures/` and `supplementary/`. Artifacts form a directed acyclic graph — each stage reads its predecessors' outputs, and Stage 6 is the sole terminal consumer.

```mermaid
flowchart TD
    subgraph S1["results/stage1/"]
        A1["wu_epithelial_pseudobulk.csv<br/>wu_epithelial_stats.json"]
        A2["pal_epithelial_pseudobulk.csv<br/>pal_epithelial_stats.json"]
        A3["tcga_app_multiomics.csv<br/>tcga_app_methylation.csv<br/>tcga_scanb_app_stats.json"]
    end
    subgraph S2["results/stage2_geneformer/"]
        B1["er_core_pool_cells.csv"]
        B2["gf_&lt;pert&gt;_gene_shifts.csv (×11)"]
        B3["gf_null_summary.csv<br/>gf_perturbation_summary.json"]
    end
    subgraph S3["results/stage3_sctenifold/"]
        C1["st_grn_denoised.npy<br/>st_gene_names.npy"]
        C2["st_&lt;pert&gt;_gene_shifts.csv (×10)"]
        C3["st_null_summary.csv<br/>st_perturbation_summary.json"]
    end
    subgraph S4["results/stage4_lincs/"]
        D1["4 ground-truth CSVs"]
        D2["cross_modal_benchmark_summary.json"]
    end
    subgraph S5["results/stage5_diagnostics/"]
        E1["3 diagnostics artifacts"]
        E2["uncertainty_meta_and_ci.csv<br/>uncertainty_meta_summary.json"]
    end
    subgraph S6["figures/ + supplementary/"]
        F1["Fig1–Fig6 (.png + .pdf)"]
        F2["Supplementary_Tables.xlsx (S1–S11)"]
    end
    S1 --> S2
    S1 --> S5
    S2 --> S3
    S2 --> S4
    S3 --> S4
    S2 --> S5
    S3 --> S5
    S4 --> S5
    S1 --> S6
    S4 --> S6
    S5 --> S6
```

Reading the graph left to right reproduces the execution order: Stage 1's cohort tables feed the virtual perturbation engines (Stages 2–3), whose gene-level outputs feed the LINCS cross-modal alignment (Stage 4), all of which converge into the statistical diagnostics layer (Stage 5) before the final rendering pass.

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L25-L27), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L33-L38), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L37-L41), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L26-L33), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L25-L31)

## Stage 1 — Cohort & Multi-Omics Foundation (`results/stage1/`)

Stage 1 emits seven artifacts spanning two independent scRNA-seq atlases and the bulk multi-omics validation cohort. The pseudobulk CSVs are patient-level aggregation tables (one row per patient × subtype × cell-type compartment, including an `n_cells` depth column), while the paired JSON files carry the statistical layer: Mann-Whitney comparisons, BH-FDR adjusted q-values, lineage-stratified sensitivity analyses, and Spearman correlations.

| Artifact | Format | Content Contract |
|---|---|---|
| `wu_epithelial_pseudobulk.csv` | CSV | Per-patient/target-gene pseudobulk means (Wu GSE176078) + `n_cells` |
| `wu_epithelial_stats.json` | JSON | Comparisons with raw p and FDR q per gene, subtype sensitivity, cell-level correlations |
| `pal_epithelial_pseudobulk.csv` | CSV | Per-sample pure-epithelial means (Pal GSE161529) + group labels |
| `pal_epithelial_stats.json` | JSON | Subtype comparisons + strict-luminal sensitivity block |
| `tcga_app_multiomics.csv` | CSV | Tumor-level expression, APP scores, PAM50, methylation & CNV columns |
| `tcga_app_methylation.csv` | CSV | Per-gene 450K methylation statistics (probe counts, beta means, correlations) |
| `tcga_scanb_app_stats.json` | JSON | TCGA subtype means, purity-adjusted regressions, CNV loss/gain, SCAN-B correlations |

The pseudobulk tables are written immediately after the `groupby(...).mean()` and cell-count merge, with the `n_cells >= 20` stability filter applied downstream at read time rather than at write time — Stage 6 re-applies the filter from the CSV itself. Note that `tcga_scanb_app_stats.json` has a special lifecycle: it is created in Stage 1 and later enriched in place by Stage 5 (see below).

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L5-L12), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L65-L68), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L137-L149), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L225-L226), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L277-L284), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L385-L386), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L428-L446)

## Stage 2 — Geneformer Virtual Perturbation (`results/stage2_geneformer/`)

Stage 2 produces four artifact families using the `gf_` prefix namespace. The patient-balanced cell manifest is written first as an audit record, then per-perturbation displacement tables (11 files: 7 deletions, 2 combinatorial deletions, 3 overexpression), the 115-row null summary, and a two-layer summary JSON.

| Artifact | Format | Content Contract |
|---|---|---|
| `er_core_pool_cells.csv` | CSV | 450-cell manifest: `barcode`, `mtx_idx`, `patient`, `n_umi`, `n_genes`, `seq_len` |
| `gf_<pert>_gene_shifts.csv` | CSV ×11 | Per-gene embedding displacement per perturbation; key column `mean_shift` |
| `gf_null_summary.csv` | CSV | 115 rank-matched nulls with `null_type`, `mean_v2_rank`, `app4_mean_shift`, cosine deltas |
| `gf_perturbation_summary.json` | JSON | Flat per-perturbation result keys + `_meta` spec block |

The JSON is deliberately dual-structured: `results` entries are serialized as flat top-level keys for downstream compatibility, with the full specification (model config, null rank bands, key-gene median ranks) nested under a single `_meta` key. Each perturbation record also embeds its own calibration metadata — `matched_null_type`, `n_nulls`, and `p_min_floor` — so every empirical p-value in the file is self-describing.

> [!TIP]
> The `mtx_idx` column in `er_core_pool_cells.csv` stores original count-matrix row indices, enabling exact cell-level re-extraction by later stages without re-running patient-balanced subsampling — treat this file as the reproducibility anchor for the perturbation pool.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L16-L20), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L340-L348), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L372-L393), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L565-L566), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L594-L621)

## Stage 3 — scTenifoldKnk Benchmark (`results/stage3_sctenifold/`)

Stage 3 mirrors the Stage 2 contract with the `st_` prefix, adding two binary NumPy artifacts unique to this engine: the denoised gene regulatory network and its gene ordering. The network artifact is the G×G directed adjacency matrix saved as `float32` after CP-ALS tensor denoising, and the paired name array establishes row/column ordering — both must be loaded together to interpret the matrix.

| Artifact | Format | Content Contract |
|---|---|---|
| `st_grn_denoised.npy` | NumPy binary | Denoised directed GRN (G×G, float32, max-normalized) |
| `st_gene_names.npy` | NumPy binary | Gene symbol ordering for GRN rows/columns |
| `st_<pert>_gene_shifts.csv` | CSV ×10 | Per-gene manifold displacement; key column `displacement` |
| `st_null_summary.csv` | CSV ×1000 | Rows of `pert`, `perm`, `app4_mean_disp`, `app4_mean_pct` |
| `st_perturbation_summary.json` | JSON | Per-KO statistics + `_meta` with `p_min_floor = 1/(1+1000)` |

The null summary is written in long format — one row per random out-degree-matched knockout iteration — which lets Stage 6 reconstruct the full null boxplot distributions rather than just summary moments. Like Stage 2, the JSON embeds cross-engine agreement metrics (`spearman_vs_geneformer`, `top100_jaccard_vs_geneformer`) computed inline against the Stage 2 gene-shift files whenever they exist on disk.

Sources: [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L20-L24), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L234-L237), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L358-L370), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L371-L380)

## Stage 4 — LINCS Empirical Ground Truth (`results/stage4_lincs/`)

Stage 4 flattens the LINCS L1000 GCTX datastore into four tidy CSV ground-truth tables plus one alignment JSON. The compound tables are ranked waterfalls (sorted descending by APP4 activation with explicit `rank_APP4` columns), while the CRISPR table covers all 53 MCF-7 knockouts with per-gene rank columns for both APP4 and landmark PSMB8.

| Artifact | Format | Content Contract |
|---|---|---|
| `mcf7_crispr_53_app.csv` | CSV | 53 CRISPR KOs × key genes + APP4/APP8 + rank columns |
| `mcf7_compounds_1760_app.csv` | CSV | Full compound screen with `drug_class`, `n_sigs`, `rank_APP4`, `pct_APP4` |
| `mcf7_compounds_24h_app.csv` | CSV | 24 h time-matched subset with `rank_APP4_24h` |
| `breast_celllines_hdaci_jaki_app.csv` | CSV | 7 breast cell lines × HDACi/JAKi/DNMTi/SERM mean responses |
| `cross_modal_benchmark_summary.json` | JSON | HDACi vs Other tests, 24 h-matched tests, 6 h/24 h kinetics, CRISPR vs 50-KO stats, paralog diagnostics, cross-modal Spearman alignments |

The alignment JSON is the pipeline's convergence record: it computes Geneformer and scTenifoldKnk agreement against empirical CRISPR signatures (absolute and signed ρ, top-100 recall) and key-compound genome-wide correlations, but it only includes an engine's block if that engine's gene-shift file exists — the `os.path.exists` guards make Stage 4 tolerant of partial upstream runs.

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L12-L17), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L83-L87), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L141-L148), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L156-L164), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L184-L193), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L255-L285)

## Stage 5 — Statistical Diagnostics & Uncertainty (`results/stage5_diagnostics/`)

Stage 5 emits five artifacts: the inductive-bias JSON (raw + OLS-residualized cross-method correlations per perturbation), the del_HDAC2 per-gene diagnostic table used as the bias reference frame, the ten-row raw-vs-residualized comparison table, and the paired meta-analysis/bootstrap outputs. The bias table carries every covariate used in residualization (`mean_expr`, `det_rate`, `grn_abs_deg`, plus both engines' raw and residualized scores), making the OLS adjustment fully reconstructible from the CSV alone.

| Artifact | Format | Content Contract |
|---|---|---|
| `inductive_bias_summary.json` | JSON | Per-perturbation bias ρ values + residualized scores vs empirical CRISPR \|z\| |
| `del_HDAC2_bias_table.csv` | CSV | Per-gene covariates, raw shifts, and OLS residuals for the HDAC2 reference case |
| `cross_method_raw_vs_resid.csv` | CSV | 10 rows: raw vs residualized cross-engine ρ + APP4 residual percentiles |
| `uncertainty_meta_and_ci.csv` | CSV | Hedges-g meta-analyses + bootstrap 95% CIs (cohort, LINCS, cross-method blocks) |
| `uncertainty_meta_summary.json` | JSON | Seed, bootstrap count, fixed/random-effects moments, full row set |

Stage 5 also performs the pipeline's only **cross-stage write-back**: `finish_stage1_purity()` re-opens `results/stage1/tcga_scanb_app_stats.json` and injects two new keys (`tcga_purity_adjusted_ESR1`, `tcga_purity_adjusted_methylation`) containing PTPRC/CD8-adjusted regressions. Stage 6's Figure 1 reads the enriched version, so the TCGA panel renders the immune-purity-adjusted statistics even though its docstring lists only the Stage 1 originals.

> [!TIP]
> The Stage 5 module docstring says `stage5_diagnostics/`, but the code writes to `results/stage5_diagnostics/` (line 30). When scripting against this tree, trust the `OUT` constant, not the docstring — the same docstring/code drift does not occur in Stages 1–4.

Sources: [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L8-L13), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L71-L76), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L164-L175), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L212), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L378-L391)

## Stage 6 — Publication Deliverables (`figures/` & `supplementary/`)

Stage 6 is the terminal consumer: it reads all five `results/` directories plus optional RT-qPCR images from `figures/qpcr/` and writes two deliverable families. Each of the six figures is rendered through a dedicated `make_figN()` function and saved twice — a 300-dpi PNG and a vector PDF twin (e.g., `Fig5_inductive_bias_and_benchmark.png/.pdf`, `Fig6_experimental_rtqpcr_validation.png/.pdf`). Figure 6 composites external qPCR images (`HLA-A.png`, `B2M.png`, `TAP1.png`, `PSMB8.png`) and degrades gracefully to placeholder text if those images are not bundled.

| Deliverable | Location | Contract |
|---|---|---|
| `Fig1`–`Fig6` (`*.png` + `*.pdf`) | `figures/` | Six 300-dpi raster + vector pairs rendered by `make_fig1()`–`make_fig6()` |
| `Supplementary_Tables.xlsx` | `supplementary/` | 11-sheet openpyxl workbook consolidating Stages 1–5 derived data |

The workbook's sheet map is a direct projection of the `results/` tree, giving reviewers one-file access to every claim in the manuscript:

| Sheet | Source Artifact | Transformation |
|---|---|---|
| `S1_Wu_Epithelial_Pseudobulk` | `stage1/wu_epithelial_pseudobulk.csv` | Verbatim |
| `S2_Pal_Epithelial_Pseudobulk` | `stage1/pal_epithelial_pseudobulk.csv` | Verbatim |
| `S3_TCGA_APP_Methylation` | `stage1/tcga_app_methylation.csv` | Index reset + `gene` column |
| `S4_Geneformer_Perturbations` | `stage2/gf_perturbation_summary.json` | Flattened per-perturbation records (excludes `_meta`) |
| `S5_Geneformer_115_Nulls` | `stage2/gf_null_summary.csv` | Verbatim |
| `S6_scTenifoldKnk_Benchmark` | `stage3/st_perturbation_summary.json` | Flattened records (excludes `_meta`) |
| `S7_LINCS_MCF7_53_CRISPR` | `stage4/mcf7_crispr_53_app.csv` | Verbatim |
| `S8_LINCS_MCF7_Top200_Drugs` | `stage4/mcf7_compounds_1760_app.csv` | **Truncated to top 200 by APP4** |
| `S9_Breast_Lines_HDACi_JAKi` | `stage4/breast_celllines_hdaci_jaki_app.csv` | Verbatim |
| `S10_Bias_Residualization` | `stage5/cross_method_raw_vs_resid.csv` | Verbatim |
| `S11_Meta_and_Bootstrap_CI` | `stage5/uncertainty_meta_and_ci.csv` | Verbatim |

Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L2-L4), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L85-L93), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L754-L757), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L769-L782), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L861-L864), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L867-L918), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L930-L939)

## Cross-Cutting Artifact Contracts

Three invariants hold across the entire tree. First, **self-describing calibration**: both engine summary JSONs record the empirical p-value floor `1/(1+n_nulls)` — `p_min_floor` per perturbation in Stage 2's records and in Stage 3's `_meta` — so any p-value can be interpreted against its resolution without consulting the code. Second, **fail-fast entry guards**: every script's `__main__` block calls `_require_path()` on a sentinel input and aborts with a `[DATA REQUIRED]` SystemExit that names the missing dataset and points to the README download instructions; Stage 6's sentinel is `results/stage1/wu_epithelial_pseudobulk.csv`, effectively certifying Stages 1–5 completion. Third, **namespace separation**: the `gf_`/`st_` prefixes make the two engines' gene-shift files structurally interchangeable (shared `gene` index column, engine-specific score column `mean_shift` vs `displacement`), which is exactly what Stages 4 and 5 exploit for cross-modal joins.

Rerunning the pipeline is order-dependent but restart-friendly: stages 01→06 must execute sequentially, yet each stage only reads predecessor files and overwrites its own outputs atomically per file. The single mutation of foreign state is Stage 5's write-back into the Stage 1 JSON — rerunning `05` re-inserts the purity-adjusted keys (idempotent), but rerunning Stage 1 alone will revert `tcga_scanb_app_stats.json` to its un-enriched form until Stage 5 is re-executed before Stage 6.

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L578-L582), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L371-L378), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L921-L931), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L71-L75)

## Related Pages & Reading Path

This reference completes the documentation catalog. To understand *how* these artifacts are produced, continue with the engine and statistics pages; to produce them yourself, start at Quick Start. Recommended follow-ups:

- [Publication Figure Generation](20-publication-figure-generation) — panel-level construction of the `figures/` deliverables documented above
- [Seeded Determinism & Environment](19-seeded-determinism-and-environment) — why the `results/` tree is bit-reproducible (SEED constants, `_meta` provenance blocks)
- [Meta-Analysis & Bootstrap Intervals](18-meta-analysis-and-bootstrap-intervals) — the statistical machinery behind `uncertainty_meta_and_ci.csv` and `S11`
- [Quick Start](2-quick-start) — end-to-end execution instructions that generate this entire artifact tree