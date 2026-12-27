

This page introduces **NullPerturbBench** — what problem it solves, how its code is organized, and how the six execution stages fit together. It is written for developers encountering the repository for the first time; every deeper topic (tokenization details, GRN construction, statistical calibration) is delegated to its dedicated page in the catalog.

## What Is NullPerturbBench?

NullPerturbBench is the reproducible source code accompanying a study that benchmarks **zero-shot virtual perturbation models** — computational methods that predict what happens to a cell's gene-expression program when you "delete" or "overexpress" a gene without ever running a wet-lab experiment. The repository's central question is whether two leading engines, **Geneformer-V2-104M** (a transformer foundation model) and **scTenifoldKnk** (a tensor-denoised gene-regulatory-network method), produce perturbation predictions that agree with **empirical ground truth** drawn from CRISPR knockout screens, timepoint-matched chemical screens, and orthogonal RT-qPCR validation in ER-positive breast cancer. Crucially, every prediction is scored against **rank-matched empirical nulls** — randomly selected control perturbations matched for gene rank and cardinality — so that a method's significance is measured against a calibrated background rather than an arbitrary threshold. The scientific framing is the pharmacological activation of antigen presentation (MHC-I APP genes such as *HLA-A*, *B2M*, *TAP1*, *PSMB8*) in ER+ breast cancer.

Sources: [README.md](/README.md#L1-L6), [code/02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L2-L21), [code/04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L1-L18)

## The Benchmark Design: Two Engines, One Ground Truth

The repository's conceptual architecture is a triangle: two competing perturbation engines are applied to the **same cell population** (patient-balanced ER+ malignant epithelial cells from the Wu et al. atlas), and both are scored against the **same empirical ground truth** (LINCS L1000 signatures in MCF-7 cells). This head-to-head design is what makes the comparison meaningful — differences in ranking quality can be attributed to the engines themselves, not to different input data or different evaluation targets.

```mermaid
flowchart LR
    subgraph ENGINES["Virtual Perturbation Engines"]
        GF["Geneformer-V2-104M<br/>(transformer foundation model)"]
        ST["scTenifoldKnk<br/>(tensor-denoised GRN)"]
    end
    CELL["ER+ malignant epithelial cells<br/>(Wu et al. GSE176078)"] --> GF
    CELL --> ST
    NULL["Rank-matched nulls<br/>(115 for Geneformer,<br/>100 per KO for scTenifold)"] -.-> GF
    NULL -.-> ST
    GF --> ALIGN["Cross-Modal Benchmark Alignment"]
    ST --> ALIGN
    GT["Empirical Ground Truth<br/>LINCS L1000 MCF-7<br/>53 CRISPR KOs + 1,760 drugs"] --> ALIGN
```

The table below summarizes the two engines as they are configured in this repository. Both share the same global random seed (`SEED = 20261119`) and the same exclusion rules for null gene selection, which keeps the comparison controlled.

| Dimension | Geneformer-V2-104M (Stage 2) | scTenifoldKnk (Stage 3) |
|---|---|---|
| Paradigm | Transformer foundation model, rank-value tokenization | Gene regulatory network + tensor denoising |
| Perturbation mechanism | Token removal (deletion) / rank-1 insertion (overexpression) | Zeroing the outgoing GRN row of the target gene |
| Output statistic | Embedding shifts from penultimate layer (L11 of 12) | dRegulation: Box-Cox/chi-square manifold displacement |
| Null design | 115 rank- and cardinality-matched nulls | 100 out-degree/target-size-matched nulls per KO |
| Combinatorial support | 2-gene and 3-gene combos, overexpression | Single and combinatorial knockouts |

Sources: [code/02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L11-L14), [code/02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L40-L57), [code/03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L7-L18), [code/03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L43-L64)

## The Six-Stage Pipeline Architecture

Execution is strictly **sequential**: each numbered script consumes the outputs of its predecessors and writes derived tables under its own `results/stageN/` directory. Stage 1 builds the biological cohort foundation, Stages 2–3 run the two engines on that cohort, Stage 4 imports external ground truth and aligns all methods, Stage 5 performs statistical diagnostics and uncertainty quantification, and Stage 6 renders the final figures and tables. There is no orchestration framework — you run the scripts in numerical order, which makes the data flow easy to trace.

```mermaid
flowchart TD
    DATA["Public datasets under data/<br/>(scRNA-seq, TCGA/SCAN-B, LINCS L1000)"]
    S1["Stage 1 — 01_epithelial_app_multiomics.py<br/>Epithelial gating, pseudobulk, TCGA/SCAN-B multi-omics"]
    S2["Stage 2 — 02_geneformer_epithelial_perturb.py<br/>Geneformer-V2-104M virtual perturbations + 115 nulls"]
    S3["Stage 3 — 03_sctenifold_epithelial_benchmark.py<br/>pcNet → CP-ALS → directed KO → dRegulation + 100 nulls/KO"]
    S4["Stage 4 — 04_lincs_crispr_drug_groundtruth.py<br/>LINCS L1000 CRISPR/drug ground truth + cross-modal alignment"]
    S5["Stage 5 — 05_diagnostics_and_consistency.py<br/>Inductive-bias diagnostics, OLS residualization, meta-analysis"]
    S6["Stage 6 — 06_make_figures_and_tables.py<br/>Figures 1–6 (300 dpi) + Supplementary Tables S1–S11"]
    DATA --> S1 --> S2
    DATA --> S3
    S2 --> S4
    S3 --> S4
    S1 --> S5
    S2 --> S5
    S3 --> S5
    S4 --> S5
    S5 --> S6
```

Note the dependency nuance visible in the diagram: Stage 3 reads Stage 2's output directory (`GF_DIR = results/stage2_geneformer`) because it benchmarks head-to-head against Geneformer, and Stage 4 reads **both** engine outputs to perform the cross-modal alignment.

| Stage | Script | Core responsibility | Primary outputs |
|---|---|---|---|
| 1 | `01_epithelial_app_multiomics.py` | Wu/Pal scRNA-seq epithelial analysis (BH-FDR), TCGA-BRCA/SCAN-B multi-omics | `results/stage1/` pseudobulk CSVs + stats JSONs |
| 2 | `02_geneformer_epithelial_perturb.py` | Geneformer deletions, combos, overexpression with rank-matched nulls | `results/stage2_geneformer/` gene shifts + summaries |
| 3 | `03_sctenifold_epithelial_benchmark.py` | scTenifoldKnk knockouts (pcNet, CP-ALS, manifold alignment, dRegulation) | `results/stage3_sctenifold/` gene shifts + denoised GRN |
| 4 | `04_lincs_crispr_drug_groundtruth.py` | LINCS L1000 MCF-7 CRISPR (53 KOs) + 1,760-compound and 24 h-matched screens | `results/stage4_lincs/` benchmark CSVs |
| 5 | `05_diagnostics_and_consistency.py` | Inductive-bias diagnostics, immune-purity OLS, meta/bootstrap CIs | `results/stage5_diagnostics/` diagnostic tables |
| 6 | `06_make_figures_and_tables.py` | Publication figures 1–6 and supplementary tables S1–S11 | `figures/`, `supplementary/` |

Sources: [README.md](/README.md#L8-L26), [code/01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L1-L13), [code/02_geneformer_epithelial_perturb.py](/code/02_geneformer_epithelial_perturb.py#L16-L21), [code/03_sctenifold_epithelial_benchmark.py](/code/03_sctenifold_epithelial_benchmark.py#L20-L41), [code/04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L12-L18), [code/05_diagnostics_and_consistency.py](/code/05_diagnostics_and_consistency.py#L8-L31), [code/06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L16-L27)

## Repository Layout at a Glance

The repository is deliberately flat: one `code/` directory with six numbered scripts, a `requirements.txt`, and a README. Data directories (`data/`) and output directories (`results/`, `figures/`, `supplementary/`) are **created at runtime** and are not committed — you populate `data/` from public sources and everything downstream is regenerated by the scripts.

```text
NullPerturbBench/
├── code/
│   ├── 01_epithelial_app_multiomics.py        # Stage 1 (466 lines)
│   ├── 02_geneformer_epithelial_perturb.py    # Stage 2 (639 lines)
│   ├── 03_sctenifold_epithelial_benchmark.py  # Stage 3 (396 lines)
│   ├── 04_lincs_crispr_drug_groundtruth.py    # Stage 4 (304 lines)
│   ├── 05_diagnostics_and_consistency.py      # Stage 5 (408 lines)
│   └── 06_make_figures_and_tables.py          # Stage 6 (940 lines)
├── requirements.txt
├── LICENSE                                    # MIT
└── README.md
```

> [!TIP]
> Each script resolves all paths relative to its own location via `ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))`, so the pipeline runs from any working directory without configuration files. This is also why output directories (`results/stageN/`) appear automatically on first run.

Sources: [README.md](/README.md#L8-L26), [code/01_epithelial_app_multiomics.py](/code/01_epithelial_app_multiomics.py#L25-L27), [code/06_make_figures_and_tables.py](/code/06_make_figures_and_tables.py#L24-L27)

## Data Inputs and Environment

The pipeline consumes five categories of public data, placed under `data/` (and Geneformer model weights under `~/.cache/geneformer/`) before execution. The core scientific Python stack is intentionally minimal; the deep-learning dependencies for Stage 2 are **optional and commented out** in `requirements.txt`, so the statistical stages (1, 3–6) run on a lightweight environment.

| Input | Source identifier | Used by | Location expected |
|---|---|---|---|
| Single-cell breast cancer atlas | Wu et al. 2021 (GSE176078) | Stages 1–3 | `data/processed/scrna_wu/...` |
| Human breast single-cell atlas | Pal et al. 2021 (GSE161529) | Stage 1 | `data/processed/` |
| TCGA-BRCA multi-omics + SCAN-B | UCSC Xena (GSE96058/GSE81538) | Stages 1, 5 | `data/processed/`, `data/raw/` |
| LINCS L1000 Phase II Level 5 MODZ | GSE70138 | Stages 4–5 | `data/raw/mr/` |
| Geneformer-V2-104M checkpoint + dictionaries | `ctheodoris/Geneformer` | Stage 2 | `~/.cache/geneformer/` |

| Environment layer | Packages | Purpose |
|---|---|---|
| Core (installed) | numpy, pandas, scipy, statsmodels, scikit-learn, matplotlib, openpyxl, h5py, pyarrow, anndata | Statistics, linear algebra, I/O, plotting |
| Optional (commented) | torch ≥ 2.1, transformers ≥ 4.44, geneformer | Stage 2 GPU/MPS inference only |

Sources: [README.md](/README.md#L28-L57), [requirements.txt](/requirements.txt#L1-L15)

## Your Reading Path Through the Documentation

This catalog is organized so that each Deep Dive page maps one-to-one onto a pipeline stage or methodological block. The recommended progression for a newcomer follows the same order as execution: understand the data foundation first, then each engine, then the calibration layer, and finally the reporting layer.

1. **[Quick Start](2-quick-start)** — get the environment running and execute the pipeline end-to-end.
2. **[Public Dataset Acquisition](3-public-dataset-acquisition)** — download and place all five public data inputs correctly.
3. **[Six-Stage Pipeline Architecture](4-six-stage-pipeline-architecture)** — the structural deep dive expanding this overview's diagram.
4. **[Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis)** and **[TCGA-SCAN-B Multi-Omics Validation](6-tcga-scan-b-multi-omics-validation)** — Stage 1 internals.
5. **[Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization)** and **[In-Silico Deletion & Overexpression](9-in-silico-deletion-and-overexpression)** — Stage 2 internals.
6. **[pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising)** and **[Manifold Alignment & dRegulation](11-manifold-alignment-and-dregulation)** — Stage 3 internals.
7. **[Rank-Matched Null Design](12-rank-matched-null-design)** and **[Empirical P-Value Calibration](13-empirical-p-value-calibration)** — the null-control methodology shared by both engines.
8. **[LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing)**, **[CRISPR & Compound Screen Matching](15-crispr-and-compound-screen-matching)**, and **[Cross-Modal Benchmark Alignment](16-cross-modal-benchmark-alignment)** — Stage 4 internals.
9. **[Inductive-Bias Diagnostics](17-inductive-bias-diagnostics)** and **[Meta-Analysis & Bootstrap Intervals](18-meta-analysis-and-bootstrap-intervals)** — Stage 5 internals.
10. **[Seeded Determinism & Environment](19-seeded-determinism-and-environment)**, **[Publication Figure Generation](20-publication-figure-generation)**, and **[Output Artifact Reference](21-output-artifact-reference)** — Stage 6 and reproducibility.
