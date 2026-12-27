

This page gets you from a fresh clone of **NullPerturbBench** to fully reproduced benchmark results and publication figures. The repository executes as a **six-stage sequential pipeline**: cohort construction, two competing virtual perturbation engines (Geneformer-V2-104M and scTenifoldKnk), empirical ground-truth matching, statistical diagnostics, and figure generation. Every stage is a self-contained Python script that requires **no command-line arguments** — you place public datasets at fixed paths, run the scripts in numeric order, and the pipeline handles the rest. By the end of this page you will have run the complete workflow and know exactly which artifacts appear where.

## Before You Begin: The Architecture in One Diagram

The pipeline is a strict left-to-right dependency chain: each stage reads the outputs of earlier stages, so execution order is not optional. Two independent perturbation engines (Geneformer and scTenifoldKnk) operate on the same epithelial cell cohort, and their predictions converge in Stage 4 where they are scored against LINCS L1000 empirical perturbation data, before diagnostics and reporting close the loop.

```mermaid
flowchart LR
    subgraph INPUTS["Public Data Placement"]
        D1["Wu GSE176078\nscRNA-seq"]
        D2["Pal GSE161529\nscRNA-seq"]
        D3["TCGA-BRCA + SCAN-B\nmulti-omics"]
        D4["LINCS L1000\nGSE70138"]
        D5["Geneformer-V2-104M\ncheckpoint"]
    end

    subgraph S1["Stage 1"]
        A["Cohort & Multi-Omics\nFoundation"]
    end
    subgraph ENGINES["Stages 2-3: Virtual Perturbation"]
        B["Geneformer-V2-104M\n+ 115 rank-matched nulls"]
        C["scTenifoldKnk\n+ 100 nulls/KO"]
    end
    subgraph S4["Stage 4"]
        E["LINCS CRISPR & Drug\nGround Truth Match"]
    end
    subgraph S5["Stage 5"]
        F["Diagnostics &\nMeta-Analysis"]
    end
    subgraph S6["Stage 6"]
        G["Figures 1-6 +\nTables S1-S11"]
    end

    D1 --> A
    D2 --> A
    D3 --> A
    A --> B
    A --> C
    D5 --> B
    B --> E
    C --> E
    D4 --> E
    A --> F
    E --> F
    B --> F
    C --> F
    F --> G
    A --> G
```

Note that the repository ships **no pre-rendered images** — all figures are runtime artifacts produced by Stage 6, which forces matplotlib into a non-interactive `Agg` backend and writes 300-dpi PNG/PDF outputs. This guarantees the figures you generate are always derived from your own staged results, never stale assets.

Sources: [README.md](/README.md#L26-L41), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L2-L4), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L17-L40)

## Step 1: Clone and Install

Set up the environment with three commands. The core installation is **CPU-only friendly** — the default `requirements.txt` covers Stages 1 and 3–6 entirely.

```bash
git clone https://github.com/zhangdaoyong/NullPerturbBench.git
cd NullPerturbBench
pip install -r requirements.txt
```

The dependency split is deliberate and matters for planning your run:

| Dependency Tier | Packages | Stages Required | Notes |
|---|---|---|---|
| Core (installed by default) | numpy, pandas, scipy, statsmodels, scikit-learn, matplotlib, openpyxl, h5py, pyarrow, anndata | 1, 3, 4, 5, 6 | Pure CPU execution |
| Optional (commented out) | torch, transformers, geneformer | 2 only | GPU/MPS execution of Geneformer-V2-104M |

> [!TIP]
> **Stage 2 will fail on `import torch` if you skip this step** — the three heavy dependencies (`torch>=2.1.0`, `transformers>=4.44.0`, `geneformer`) are deliberately commented out in `requirements.txt` so lightweight users can reproduce Stages 1 and 3–6 without a GPU toolchain. Uncomment these three lines before running Stage 2, or install them separately.

Sources: [README.md](/README.md#L30-L33), [requirements.txt](/requirements.txt#L1-L14)

## Step 2: Place the Public Datasets

This is the most failure-prone step for first-time users. The scripts do **not** download anything themselves — they read from fixed relative paths under `data/` and a fixed checkpoint cache location, and they **fail fast** with an explicit error if inputs are missing. Acquire the five public inputs and place them exactly as follows:

| # | Dataset | Accession | Destination Path | Consumed By |
|---|---|---|---|---|
| 1 | Wu et al. (2021) Breast Cancer scRNA-seq (GRCh38) | GSE176078 | `data/processed/scrna_wu/Wu_etal_2021_BRCA_scRNASeq/` (`count_matrix_sparse.mtx`, `count_matrix_genes.tsv`, `count_matrix_barcodes.tsv`, `metadata.csv`) | Stages 1, 2, 3 |
| 2 | Pal et al. (2021) Human Breast scRNA Atlas (GRCh38) | GSE161529 | Count matrices + `GSE161529_features.tsv.gz` under `data/processed/` | Stage 1 |
| 3 | TCGA-BRCA multi-omics (UCSC Xena hg19 450k) + SCAN-B (GSE96058/GSE81538) | TCGA / GSE96058 / GSE81538 | `data/processed/` and `data/raw/` | Stages 1, 5 |
| 4 | LINCS L1000 Phase II Level 5 MODZ | GSE70138 | `data/raw/mr/` (`GSE70138_level5.gctx`, `gene_info.txt.gz`, `sig_info.txt.gz`) | Stage 4 |
| 5 | Geneformer-V2-104M checkpoint + token/gene dictionaries (`ctheodoris/Geneformer`) | HF hub | `~/.cache/geneformer/Geneformer-V2-104M` and `~/.cache/geneformer/` dictionaries | Stage 2 |

The checkpoint paths are **not** configurable via CLI — they are resolved with `os.path.expanduser("~/.cache/geneformer/...")` directly inside the Stage 2 source, so your home directory cache must match this layout.

> [!TIP]
> **Short on bandwidth?** The manuscript ships `Supplementary_Tables.xlsx` (Sheets S1–S11) as Electronic Supplementary Material containing the derived source data tables for Stages 1–5. You can inspect expected result shapes without downloading the terabyte-scale raw cohorts — but to *reproduce* the pipeline end-to-end you still need inputs 1–5 above.

Sources: [README.md](/README.md#L43-L59), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L36-L41), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L23-L30)

## Step 3: Run the Six Stages in Order

Execution is a plain sequential invocation of six scripts. Each script self-validates its inputs at startup through a `_require_path` guard, then runs to completion, printing progress markers to the console. **Run them strictly in numeric order** — later stages read `results/` directories created by earlier ones:

```bash
python code/01_epithelial_app_multiomics.py
python code/02_geneformer_epithelial_perturb.py
python code/03_sctenifold_epithelial_benchmark.py
python code/04_lincs_crispr_drug_groundtruth.py
python code/05_diagnostics_and_consistency.py
python code/06_make_figures_and_tables.py
```

The inter-stage data flow, verified directly in each script's path constants, looks like this:

```mermaid
flowchart TD
    A["code/01<br/>results/stage1/"] --> B["code/02<br/>results/stage2_geneformer/"]
    A --> C["code/03<br/>results/stage3_sctenifold/"]
    B --> C
    B --> D["code/04<br/>results/stage4_lincs/"]
    C --> D
    A --> E["code/05<br/>results/stage5_diagnostics/"]
    B --> E
    C --> E
    D --> E
    A --> F["code/06<br/>figures/ + supplementary/"]
    B --> F
    C --> F
    D --> F
    E --> F
    Q["figures/qpcr/<br/>RT-qPCR inputs"] --> F
```

Note the subtle ordering in Stage 3: it reads Stage 2's output directory (`results/stage2_geneformer`) for head-to-head benchmark alignment, so **Stage 2 must complete before Stage 3 even though the two engines are conceptually independent**. Stage 6 additionally expects RT-qPCR validation inputs under `figures/qpcr/`.

Sources: [README.md](/README.md#L34-L41), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L35-L41), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L26-L29), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L23-L29), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L17-L26)

## What Success Looks Like: Verification Checkpoints

Each stage prints a distinctive completion banner, so you can confirm progress at a glance in your terminal:

| Stage | Success Marker | Output Directory Created |
|---|---|---|
| 1 | `=== Stage 1 Complete ===` | `results/stage1/` |
| 2 | `=== Stage 2 (Geneformer-V2-104M) Complete in ...s ===` | `results/stage2_geneformer/` |
| 3 | `=== Stage 3 (scTenifoldKnk) Complete in ...s ===` | `results/stage3_sctenifold/` |
| 4 | (summary JSON written) | `results/stage4_lincs/` |
| 5 | (summary JSON written) | `results/stage5_diagnostics/` |
| 6 | `=== All Figures & Supplementary Tables Generated ===` | `figures/`, `supplementary/` |

If an input is missing, you will never get a cryptic stack trace. Every script raises a structured, self-diagnosing error before any computation begins:

```
[DATA REQUIRED] Expected raw input not found: <path>
  Dataset: <dataset hint>
  See README.md ('Pipeline Reproduction') for public accession download paths.
```

This fail-fast design means a missing dataset is caught **at script startup**, not 40 minutes into a forward pass — so if Stage 2 starts training, your data placement for that stage is already correct.

Sources: [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L449-L465), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L629-L639), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L388-L396), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L921-L940)

## Output Artifacts You Will Produce

Every stage writes versioned artifacts into its own directory under `results/`, with Stage 6 producing the final deliverables. The key files and their consumers:

| Stage | Directory | Key Artifacts | Purpose |
|---|---|---|---|
| 1 | `results/stage1/` | `wu_epithelial_pseudobulk.csv`, `pal_epithelial_pseudobulk.csv`, `tcga_app_multiomics.csv`, `tcga_scanb_app_stats.json` | Cohort baselines for all downstream stages |
| 2 | `results/stage2_geneformer/` | `er_core_pool_cells.csv`, `gf_<pert>_gene_shifts.csv`, `gf_null_summary.csv`, `gf_perturbation_summary.json` | Geneformer deletion/OE effect sizes + null calibration |
| 3 | `results/stage3_sctenifold/` | `st_grn_denoised.npy`, `st_gene_names.npy`, `st_<pert>_gene_shifts.csv`, `st_null_summary.csv`, `st_perturbation_summary.json` | scTenifoldKnk dRegulation results + null calibration |
| 4 | `results/stage4_lincs/` | `mcf7_crispr_53_app.csv`, `mcf7_compounds_1760_app.csv`, `mcf7_compounds_24h_app.csv`, `breast_celllines_hdaci_jaki_app.csv`, `cross_modal_benchmark_summary.json` | Empirical ground-truth benchmark scores |
| 5 | `results/stage5_diagnostics/` | `inductive_bias_summary.json`, `del_HDAC2_bias_table.csv`, `cross_method_raw_vs_resid.csv`, `uncertainty_meta_summary.json`, `uncertainty_meta_and_ci.csv` | Bias diagnostics + bootstrap 95% CIs |
| 6 | `figures/` + `supplementary/` | Figures 1–6 (300-dpi PNG/PDF), Excel workbook with Sheets S1–S11 | Manuscript deliverables |

Sources: [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L3-L12), [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L19-L23), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L19-L24), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L8-L13), [05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L8-L12), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L911-L924)

## Reproducibility Guarantees You Can Rely On

Two properties make reruns byte-comparable: **seeded determinism** and **fixed configuration constants**. Both perturbation engines hard-code `SEED = 20261119`, and all algorithmic hyperparameters are module-level constants rather than CLI flags — Stage 2 pins `MAX_LEN = 4096`, penultimate-layer embedding (`EMB_LAYER_IDX = -2`), and `BATCH_SIZE = 8`; Stage 3 pins `N_CELLS = 1000`, `N_GENES = 2000`, `N_PERM = 100` null permutations per knockout. There is deliberately no configuration surface to misconfigure: identical inputs plus identical library versions produce identical outputs. For the full rationale behind these choices, see [Seeded Determinism & Environment](19-seeded-determinism-and-environment).

Sources: [02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L43-L49), [03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L43-L53)

## Troubleshooting Quick Reference

The most common first-run failures, all of which are caught by the startup guards rather than mid-execution:

| Symptom | Root Cause | Fix |
|---|---|---|
| `[DATA REQUIRED] ... metadata.csv` on Stage 1 | Wu GSE176078 not placed at `data/processed/scrna_wu/...` | Download and match the exact directory/file layout in the table above |
| `ModuleNotFoundError: torch` on Stage 2 | Optional heavy deps not installed | Install `torch`, `transformers`, `geneformer` (uncomment in `requirements.txt`) |
| `[DATA REQUIRED] ... GSE70138_level5.gctx` on Stage 4 | LINCS L1000 files missing from `data/raw/mr/` | Place `.gctx`, `gene_info.txt.gz`, `sig_info.txt.gz` |
| `[DATA REQUIRED] ... wu_epithelial_pseudobulk.csv` on Stage 6 | Running Stage 6 before Stages 1–5 | Execute `code/01` through `code/05` first — the error message itself states this |
| Geneformer checkpoint path error on Stage 2 | Cache layout mismatch at `~/.cache/geneformer/` | Verify `Geneformer-V2-104M/` and dictionary `.pkl` files resolve via `os.path.expanduser` |

Sources: [01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L449-L456), [requirements.txt](/requirements.txt#L11-L14), [06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L921-L927)

## Where To Go Next

You have now reproduced the full pipeline. The recommended reading progression deepens your understanding in the order the pipeline itself executes:

1. **[Overview](1-overview)** — if you arrived here directly, the Overview frames the biological question (antigen-presentation pathway perturbation in ER+ breast cancer) that motivates every stage you just ran.
2. **[Public Dataset Acquisition](3-public-dataset-acquisition)** — detailed download instructions for each of the five inputs you placed in Step 2, including preprocessing expectations.
3. **[Six-Stage Pipeline Architecture](4-six-stage-pipeline-architecture)** — the architectural deep dive behind the diagram at the top of this page.
4. **[Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis)** — what Stage 1 actually computed inside `analyze_wu_epithelial()`.
5. **[Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization)** — how Stage 2 turns counts into ranked token sequences.
6. **[Output Artifact Reference](21-output-artifact-reference)** — a field-level reference for every CSV/JSON artifact listed in the tables above.
