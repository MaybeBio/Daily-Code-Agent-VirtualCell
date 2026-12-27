

This page documents the end-to-end computational architecture of NullPerturbBench: a six-script, file-mediated analysis pipeline that benchmarks two zero-shot virtual perturbation engines (Geneformer-V2-104M and scTenifoldKnk) against empirical CRISPR and chemical-screen ground truth. We verify every architectural claim against source code, covering each stage's input/output contract, the hidden dependency that couples the two perturbation engines, and the cross-cutting invariants (seeded determinism, null-calibration floors, defensive file interfaces) that make the pipeline reproducible.

## Architectural Overview: A File-Mediated DAG

The pipeline is a **strictly ordered directed acyclic graph (DAG)** of numbered scripts that communicate exclusively through serialized artifacts under `results/stageN_*/` directories — no in-memory or shared-state coupling exists between scripts. Execution order is fixed by convention (`01` → `06`), as documented in the reproduction instructions [README.md](README.md#L32-L47). Each script resolves paths relative to the repository root and creates its own output directory at import time, a pattern visible identically in all six files (e.g., [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L25-L27)).

The DAG has one structural subtlety that pure numbering would hide: Stage 3 depends on a Stage 2 artifact, and Stage 4 performs the first engine-vs-ground-truth join. Stage 5 is the **convergence node** — the only stage that reads all four upstream result directories — while Stage 6 is a **terminal sink** that only renders.

```mermaid
flowchart TD
    subgraph RAW["Raw Public Inputs (data/)"]
        WU["Wu GSE176078<br/>scRNA-seq"]
        PAL["Pal GSE161529"]
        TCGA["TCGA-BRCA / SCAN-B<br/>multi-omics"]
        CKPT["Geneformer-V2-104M<br/>~/.cache/geneformer"]
        L1K["LINCS L1000<br/>GSE70138 GCTX"]
    end

    S1["Stage 1 — Cohort & Multi-Omics Foundation<br/>results/stage1/"]
    S2["Stage 2 — Geneformer Engine<br/>results/stage2_geneformer/"]
    S3["Stage 3 — scTenifoldKnk Engine<br/>results/stage3_sctenifold/"]
    S4["Stage 4 — LINCS Ground Truth<br/>+ Cross-Modal Join<br/>results/stage4_lincs/"]
    S5["Stage 5 — Diagnostics & Meta-Analysis<br/>results/stage5_diagnostics/"]
    S6["Stage 6 — Figures 1–6 + Tables S1–S11<br/>figures/ + supplementary/"]

    WU --> S1
    PAL --> S1
    TCGA --> S1
    WU --> S2
    CKPT --> S2
    WU --> S3
    S2 -->|"er_core_pool_cells.csv"| S3
    L1K --> S4
    S2 -->|"gf_*_gene_shifts.csv"| S4
    S3 -->|"st_*_gene_shifts.csv"| S4
    S1 --> S5
    S2 --> S5
    S3 --> S5
    S4 --> S5
    S5 -.->|"write-back: purity-adjusted regressions"| S1
    S1 --> S6
    S2 --> S6
    S3 --> S6
    S4 --> S6
    S5 --> S6
```

Sources: [README.md](README.md#L32-L47), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L25-L27), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L33-L38), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L37-L41)

## Stage Interface Contracts

The table below is the complete verified I/O contract for each stage. Intermediate developers should treat the `results/stageN_*/` filenames as the pipeline's **stable internal API**: every downstream consumer references these exact filenames, so renaming any artifact breaks the chain silently.

| Stage | Script | Consumes | Produces (`results/…`) | Downstream consumers |
|---|---|---|---|---|
| 1 | `01_epithelial_app_multiomics.py` | Wu GSE176078, Pal GSE161529, TCGA/SCAN-B raw files | `stage1/`: 2 pseudobulk CSVs, 2 stats JSONs, `tcga_app_multiomics.csv`, `tcga_app_methylation.csv`, `tcga_scanb_app_stats.json` | Stage 5, Stage 6 |
| 2 | `02_geneformer_epithelial_perturb.py` | Wu raw counts + Geneformer-V2 checkpoint | `stage2_geneformer/`: `er_core_pool_cells.csv`, `gf_<pert>_gene_shifts.csv`, `gf_null_summary.csv`, `gf_perturbation_summary.json` | Stage 3, 4, 5, 6 |
| 3 | `03_sctenifold_epithelial_benchmark.py` | Wu raw counts **+ Stage 2's `er_core_pool_cells.csv`** | `stage3_sctenifold/`: `st_grn_denoised.npy`, `st_gene_names.npy`, `st_<pert>_gene_shifts.csv`, `st_null_summary.csv`, `st_perturbation_summary.json` | Stage 4, 5, 6 |
| 4 | `04_lincs_crispr_drug_groundtruth.py` | LINCS GSE70138 raw **+ Stage 2 & 3 gene-shift CSVs** | `stage4_lincs/`: 4 ground-truth CSVs, `cross_modal_benchmark_summary.json` | Stage 5, 6 |
| 5 | `05_diagnostics_and_consistency.py` | All four `stage1–4` dirs + raw Wu + raw LINCS re-reads | `stage5_diagnostics/`: `inductive_bias_summary.json`, `del_HDAC2_bias_table.csv`, `cross_method_raw_vs_resid.csv`, 2 uncertainty/meta files | Stage 6 |
| 6 | `06_make_figures_and_tables.py` | All five upstream dirs + `figures/qpcr/` | `figures/` (Fig 1–6, 300-dpi PNG/PDF), `supplementary/` (S1–S11) | — (terminal sink) |

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L1-L13), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L16-L21), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L20-L24), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L12-L17), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L8-L14), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L1-L4)

## Stage 1 — Cohort & Multi-Omics Foundation

Stage 1 constructs the tumor-intrinsic baseline that motivates the entire benchmark: it quantifies antigen-presentation (APP) gene suppression in epithelial compartments across two independent scRNA-seq atlases plus TCGA/SCAN-B bulk validation. It defines the target gene panel (HLA, B2M, TAP, PSMB, and luminal-lineage regulators) and two composite scores — `APP4` (HLA-A, B2M, TAP1, PSMB8) and `APP8` — that recur as the primary response metrics in every downstream stage [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L29-L36).

Statistically, it performs per-patient pseudobulk aggregation (grouping by patient × subtype × cell type), applies a **≥20-cells-per-compartment stability filter**, and runs Mann-Whitney U tests with Benjamini-Hochberg FDR correction for Normal-vs-ER+ and ER+-vs-TNBC comparisons [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L67-L99). This pseudobulk artifact feeds Stage 6's Figure 1 directly, while the stats JSON becomes the raw-effect input for Stage 5's meta-analysis. For deep detail on gating and pseudobulk mechanics, see [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis).

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L29-L36), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L67-L99)

## Stages 2–3 — Parallel Engines Coupled by a Shared Cell Pool

Stages 2 and 3 are the two **virtual perturbation engines** being benchmarked. They run sequentially in script order but are architecturally parallel: each implements an independent biological model of "what happens when you delete a gene," each produces per-gene displacement scores in identically named CSV files (`gf_<pert>_gene_shifts.csv` / `st_<pert>_gene_shifts.csv`), and each runs its own null-control calibration. Crucially, both engines score the **same ten perturbations** (HDAC1/2/3 singles and combos, JAK1, JAK1+JAK2, STAT1, ESR1) on comparable ER+ malignant cell populations, as shown in the perturbation manifests [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L372-L384) and [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L244-L255).

> [!TIP]
> **The load-bearing dependency**: Stage 3 explicitly reads Stage 2's `er_core_pool_cells.csv` (line 176) and guarantees all 450 Geneformer core cells are embedded inside its own 1,000-cell GRN sample. This is what makes the head-to-head benchmark valid — both engines act on a shared cell subset rather than merely similar cohorts. Delete `results/stage2_geneformer/er_core_pool_cells.csv` and Stage 3 fails at import of its main loop, not at comparison time.

The engines differ fundamentally in mechanism, which is precisely the benchmark's premise — opposing inductive biases:

| Dimension | Stage 2: Geneformer-V2-104M | Stage 3: scTenifoldKnk |
|---|---|---|
| Representation | Foundation-model token embeddings | Data-driven gene regulatory network (GRN) |
| Tokenization | Median-rescaled rank-value tokens, `<cls>`/`<eos>`, max_len 4096 [02#L60-L75](code/02_geneformer_epithelial_perturb.py#L60-L75) | 10 pcNets from 500-cell subsamples (nPC=3, top 5% edges) [03#L67-L87](code/03_sctenifold_epithelial_benchmark.py#L67-L87) |
| Denoising | Learned transformer weights (12 layers) | CP-ALS tensor decomposition, rank 5 [03#L90-L120](code/03_sctenifold_epithelial_benchmark.py#L90-L120) |
| KO operator | Token deletion / rank-1 overexpression insertion [02#L108-L134](code/02_geneformer_epithelial_perturb.py#LL108-L134) | Zero outgoing GRN row(s) only [03#L123-L129](code/03_sctenifold_epithelial_benchmark.py#L123-L129) |
| Per-gene score | Mean cosine displacement of remaining tokens (penultimate layer, `hidden_states[-2]`) | Manifold-alignment distance ‖Y_WT − Y_KO‖₂ via joint directed Laplacian [03#L123-L154](code/03_sctenifold_epithelial_benchmark.py#L123-L154) |
| Significance layer | 115 rank-matched empirical nulls | 100 out-degree-matched random KO nulls per perturbation |
| Cohort | 450-cell patient-balanced ER+ core pool | 1,000-cell ER+ sample ⊇ the 450 core cells |

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L1-L21), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L1-L25), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L175-L176)

Engine internals are covered in depth on [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization), [In-Silico Deletion & Overexpression](9-in-silico-deletion-and-overexpression), [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising), and [Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation).

## Stage 4 — Independent Ground-Truth Track and First Cross-Modal Join

Stage 4 has a **dual role** that its position in the numbering undersells. First, it builds the empirical ground truth entirely from raw LINCS L1000 data (`GSE70138_level5.gctx`, `gene_info`, `sig_info` under `data/raw/mr/`) — this track does not derive from Stages 2–3 at all, which is what makes it a genuine external validator [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L26-L33). It parses 53 MCF-7 CRISPR knockouts and 1,760 compounds (with a 24 h-matched subset), averaging landmark-gene z-scores per perturbation into APP4/APP8 response columns [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L61-L87).

Second, it performs the pipeline's **first cross-modal alignment**: for HDAC1/2/3 it loads each engine's gene-shift CSV, intersects gene symbols with the CRISPR profile, and computes Spearman ρ against |z|, signed ρ, and top-100 set recall [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L195-L226). The same alignment is repeated for signature drugs versus the combo-3 virtual KO [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L228-L253). All results land in `cross_modal_benchmark_summary.json` [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L255-L285). For ground-truth parsing mechanics, see [LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing) and [CRISPR & Compound Screen Matching](15-crispr-and-compound-screen-matching).

Sources: [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L26-L33), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L61-L87), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L195-L226), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L255-L285)

## Stage 5 — Convergence Node: Diagnostics, Residualization, Meta-Analysis

Stage 5 is where every thread of the DAG converges: it declares paths to all four upstream directories (`stage1`, `stage2_geneformer`, `stage3_sctenifold`, `stage4_lincs`) and additionally re-reads raw Wu counts and raw LINCS files to reconstruct baseline expression covariates [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L25-L31). Its three analytical layers are:

1. **Inductive-bias diagnostics**: correlates each engine's per-gene scores against its suspected confound (Geneformer shifts vs. mean expression & detection rate; scTenifold displacements vs. GRN degree), then applies **two-covariate OLS residualization in log space** and re-correlates the residuals — testing whether engine agreement survives bias removal [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L127-L145).
2. **Purity-adjusted validation**: appends PTPRC/CD8-T-cell-adjusted ESR1 and methylation regressions **back into Stage 1's JSON in place** [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L36-L76).
3. **Uncertainty quantification**: Hedges' g effect sizes [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L219-L229), DerSimonian-Laird random-effects meta-analysis across the Wu + Pal cohorts [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L232-L253), and 1,000-resample nonparametric bootstrap 95% CIs, all under the shared pipeline seed [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L278-L280).

> [!TIP]
> **Execution-order caveat**: Stage 5's `finish_stage1_purity()` mutates `results/stage1/tcga_scanb_app_stats.json` by adding keys and rewriting the file (lines 71–75). Re-running Stage 5 is idempotent (it overwrites the same keys), but re-running Stage 1 *after* Stage 5 silently erases the purity-adjusted block until Stage 5 runs again. When modifying the pipeline, always re-run `05` after `01`.

Sources: [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L25-L31), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L36-L76), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L127-L145), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L232-L280)

## Stage 6 — Terminal Rendering Sink

Stage 6 is a pure consumer: it reads from all five upstream directories plus the wet-lab `figures/qpcr/` images and writes only into `figures/` and `supplementary/`, never back into `results/` [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L16-L27). It forces the non-interactive `Agg` backend and pins a fixed 300-dpi publication style (DejaVu Sans, stripped spines) so output is byte-comparable across environments [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L9-L42). Because no statistics are computed here beyond reshaping, Figure 1's panel content is a direct visualization of Stage 1 artifacts loaded at the top of `make_fig1()` [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L61-L66). Figure/table specifics live on [Publication Figure Generation](20-publication-figure-generation) and the complete artifact inventory on [Output Artifact Reference](21-output-artifact-reference).

Sources: [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L9-L27), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L61-L66)

## Cross-Cutting Architectural Invariants

Three invariants hold across the entire DAG and should be preserved in any extension. First, **seeded determinism**: the constant `SEED = 20261119` appears verbatim in Stage 2 [02#L40](code/02_geneformer_epithelial_perturb.py#L40-L46), Stage 3 [03#L43](code/03_sctenifold_epithelial_benchmark.py#L43-L53), and is passed into Stage 5's bootstrap machinery [05#L278](code/05_diagnostics_and_consistency.py#L278-L280), so every stochastic operation (cell subsampling, null gene draws, CP-ALS initialization, bootstrap resampling) is exactly reproducible. Second, **calibration floors**: empirical null p-values use the add-one estimator `p = (1 + #(null ≥ observed)) / (1 + n_null)` with an explicit recorded `p_min_floor = 1/(1 + n_null)` — 115 Geneformer nulls yield a floor of 1/116 ≈ 0.0086, which is why the design invests in 40/25/25/25 nulls per perturbation type rather than claiming sub-floor significance [02#L568-L589](code/02_geneformer_epithelial_perturb.py#L568-L589). Third, **defensive interfaces**: Stage 4 wraps every engine-artifact access in `os.path.exists` guards [04#L204-L215](code/04_lincs_crispr_drug_groundtruth.py#L204-L215) and Stage 5 falls back to an alternate GRN filename [05#L99-L101](code/05_diagnostics_and_consistency.py#L99-L101), so partial reruns degrade to missing keys instead of crashing.

| Invariant | Where enforced | Failure mode if violated |
|---|---|---|
| `SEED = 20261119` everywhere | Stages 2, 3, 5 (`default_rng(SEED)`) | Non-reproducible nulls/bootstraps |
| Add-one empirical p-value + floor | Stage 2 null calibration | Anticonservative p-values below 1/(1+n_null) |
| Rank/out-degree matching of nulls | Stage 2 rank band ±350, det-rate bands [02#L446-L470](code/02_geneformer_epithelial_perturb.py#L446-L470); Stage 3 outgoing-degree matching | Nulls confounded by expression/degree, inflating engine significance |
| `er_core_pool_cells.csv` handoff | Stage 3 line 176 | Engines compared on different cell populations |
| Optional heavy deps (torch/transformers/geneformer) | Commented in [requirements.txt](requirements.txt#L11-L14) | Stage 2 import failure on CPU-only installs |

Sources: [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L446-L470), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L568-L589), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L43-L53), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L278-L280), [requirements.txt](requirements.txt#L11-L14)

The null-design rationale is expanded on [Rank-Matched Null Design](12-rank-matched-null-design) and [Empirical P-Value Calibration](13-empirical-p-value-calibration); determinism guarantees on [Seeded Determinism & Environment](19-seeded-determinism-and-environment).

## Reproducing the Pipeline

Reproduction is a linear sequence of six commands after cloning, installing pinned dependencies, and placing the five public dataset inputs under `data/` (plus the Geneformer-V2-104M checkpoint under `~/.cache/geneformer/`), exactly as specified in the README [README.md](README.md#L32-L47). The only order constraint beyond the numbering is the Stage 2 → Stage 3 cell-pool handoff described above; Stages 4 and beyond additionally tolerate missing engine artifacts but then emit partially empty alignment records rather than failing. Dataset acquisition paths are detailed on [Public Dataset Acquisition](3-public-dataset-acquisition), and environment/reproducibility guarantees on [Seeded Determinism & Environment](19-seeded-determinism-and-environment).

Sources: [README.md](README.md#L32-L47), [README.md](README.md#L49-L56)

## Where to Go Next

This page gave you the connective architecture; the catalog then descends into each subsystem in pipeline order. For the foundation layer, continue to [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis) and [TCGA-SCAN-B Multi-Omics Validation](6-tcga-scan-b-multi-omics-validation). For the engines, follow [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization) through [Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation). For the calibration machinery that distinguishes this benchmark, read [Rank-Matched Null Design](12-rank-matched-null-design) and [Empirical P-Value Calibration](13-empirical-p-value-calibration) before the ground-truth track at [LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing). Finally, the statistical guarantee layer is documented at [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics) and [Meta-Analysis & Bootstrap Intervals](18-meta-analysis-and-bootstrap-intervals).
