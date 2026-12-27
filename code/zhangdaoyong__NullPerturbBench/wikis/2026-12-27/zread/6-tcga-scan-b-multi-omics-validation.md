

This page explains how `NullPerturbBench` extends the single-cell antigen-presentation-protocol (APP) suppression finding — established at the cell level in [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis) — into bulk-tissue, multi-omics populations. The entire validation arm is implemented as a single function, `analyze_tcga_scanb_multiomics()`, which runs as the third and final analysis of Stage 1. It tests whether the inverse ESR1↔APP coupling observed in pure epithelial cells replicates across ~1,070 TCGA-BRCA tumors with matched methylation and copy-number context, and across 3,409 SCAN-B samples from GSE96058, before the pipeline proceeds to the virtual perturbation engines described in [Geneformer Rank-Value Tokenization](8-geneformer-rank-value-tokenization) and [pcNet Construction & Tensor Denoising](10-pcnet-construction-and-tensor-denoising).

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L289-L448), [README.md](README.md#L55), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L79-L80)

## Position in Stage 1: The Third Independence Arm

Stage 1's `__main__` block executes the three cohort analyses in strict order — Wu single-cell, Pal single-cell, then TCGA/SCAN-B bulk — making the multi-omics arm the pipeline's population-scale replication checkpoint. The module docstring declares the three Stage 1 outputs, of which `tcga_app_multiomics.csv`, `tcga_app_methylation.csv`, and `tcga_scanb_app_stats.json` are all produced exclusively by this function. The scientific logic is a triangulation design: if APP suppression is real and biologically coupled to ER status, it should survive aggregation from cells to bulk tissue, appear in orthogonal regulatory modalities (promoter methylation, copy number), and replicate in a fully independent cohort. Figure 1's overview panel explicitly records this arm as "TCGA (n=1,070) & SCAN-B (n=3,409)" in the benchmark-design box.

```mermaid
flowchart TB
    subgraph IN["Harmonized inputs under data/"]
        direction LR
        I1["expr_tumor.parquet<br/>(TCGA RNA-seq)"]
        I2["expr_normal.parquet<br/>(normal breast)"]
        I3["clin_cohort.csv<br/>(PAM50/ER/stage/OS)"]
        I4["immune_tcga.parquet<br/>(quanTIseq CD8, CYT)"]
        I5["methyl450 probe annotation<br/>+ full beta matrix (.csv.gz)"]
        I6["GISTIC2 thresholded CNV (.csv.gz)"]
        I7["GSE96058 SCAN-B matrix (.csv.gz)"]
    end
    subgraph FN["analyze_tcga_scanb_multiomics()"]
        F1["Tumor feature assembly:<br/>APP4/APP8 + clinical + immune covariates"]
        F2["Methylation layer:<br/>streaming probe→gene mean beta"]
        F3["CNV layer:<br/>loss/gain frequency per PAM50 stratum"]
        F4["Purity-adjusted ESR1 OLS"]
        F5["SCAN-B replication:<br/>ESR1 Spearman correlations"]
    end
    subgraph OUT["results/stage1/"]
        O1["tcga_app_multiomics.csv"]
        O2["tcga_app_methylation.csv"]
        O3["tcga_scanb_app_stats.json"]
    end
    I1 --> F1
    I2 --> F1
    I3 --> F1
    I4 --> F1
    I5 --> F2
    I6 --> F3
    I7 --> F5
    F1 --> F4
    F2 --> O1
    F1 --> O1
    F3 --> O1
    F2 --> O2
    F1 --> O3
    F2 --> O3
    F3 --> O3
    F4 --> O3
    F5 --> O3
```

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L2-L13), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L460-L465), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L79-L80)

## Tumor Cohort Assembly: Four Harmonized Inputs

The function opens by loading four parquet/CSV artifacts and immediately enforces the shared 21-gene target vocabulary (`TARGET_GENES`, defined at module level) against the tumor expression columns, intersecting to whatever genes are present. Two composite APP scores are computed per sample by row-wise mean — **APP4** (HLA-A, B2M, TAP1, PSMB8) and **APP8** (the full MHC-I antigen-processing panel plus NLRC5-adjacent TAP2/PSMB9) — mirroring the composites used in the single-cell arms so that cross-modality effect sizes remain directly comparable. The tumor frame then receives a clinical join (PAM50, ER, PR, HER2, stage, overall survival) and, critically, immune-content covariates: pan-leukocyte `PTPRC` expression plus quanTIseq-derived CD8 T-cell fraction (`qTIL10_T.cells.CD8`) and cytolytic score (`CYT`). A parallel normal-breast frame provides the non-malignant APP4/APP8 reference point reported in the final summary.

| Input artifact | Modality | Analytic role in the validation arm |
|---|---|---|
| `data/processed/expr_tumor.parquet` | Bulk RNA-seq (TCGA tumor) | 21-gene target matrix + `PTPRC` covariate |
| `data/processed/expr_normal.parquet` | Bulk RNA-seq (TCGA normal) | Normal-tissue APP4/APP8 reference mean |
| `data/processed/clin_cohort.csv` | Clinical annotations | PAM50/ER/PR/HER2/stage/OS join keys |
| `data/processed/immune_tcga.parquet` | quanTIseq deconvolution | CD8 T-cell fraction + CYT for purity adjustment |
| `data/raw/TCGA_BRCA_methyl450_probe_annotation.csv` | Illumina 450k annotation | Regex probe→gene mapping |
| `data/raw/TCGA_BRCA_methyl450_full.csv.gz` | 450k beta matrix | Per-gene promoter methylation (streamed) |
| `data/raw/TCGA_BRCA_GISTIC_thresholded.csv.gz` | GISTIC2 thresholded calls | Loss/gain frequencies per gene × subtype |
| `data/raw/geo/GSE96058_gene_expression_transformed.csv.gz` | SCAN-B bulk RNA-seq | Independent ESR1–APP4 replication |

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L29-L35), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L291-L313), [README.md](README.md#L51-L59)

## Methylation Layer: Streaming Probe Extraction from the 450k Matrix

The methylation arm answers a mechanistic question the expression data cannot: *is APP suppression accompanied by epigenetic silencing of the target loci?* Probe selection is annotation-driven — the function scans the Illumina 450k probe-annotation CSV and maps probes to eight focus genes (`HLA-A`, `B2M`, `TAP1`, `PSMB8`, `NLRC5`, `ESR1`, `HDAC1`, `HDAC2`) via a regex that matches quoted gene symbols inside the annotation's `genes` column, accumulating a per-gene probe set. The full beta matrix is then read as a **streaming line filter**: the header supplies sample IDs, and each subsequent line is only materialized if its probe ID belongs to the target set; missing beta values are coerced to `NaN` on the fly. Per gene, probe betas are averaged across tumors, joined back into the tumor frame, and characterized by two statistics — a Spearman correlation of methylation versus its own gene's expression (the promoter-coupling check) and a Mann–Whitney U test of Luminal A/B versus Basal-like beta values (the subtype-contrast check).

> [!TIP]
> The streaming read is a deliberate memory pattern: the 450k matrix spans hundreds of thousands of probes across ~1,000 samples, but only ~n_probe target lines are ever parsed. When extending this code to additional loci, keep the pattern — build the `all_target_probes` set *before* opening the gzip stream, and never materialize the full matrix into a DataFrame.

```mermaid
flowchart TB
    A["Probe annotation CSV<br/>genes column"] -->|"regex '{gene}' match"| B["probe_map: gene → set(probe IDs)"]
    B --> C["all_target_probes (set union)"]
    D["TCGA_BRCA_methyl450_full.csv.gz"] -->|"gzip.open line-by-line"| E{"probe ID ∈ target set?"}
    E -->|"yes"| F["parse beta row<br/>('' / 'NA' → NaN)"]
    E -->|"no"| G["skip line (no allocation)"]
    F --> H["meth_df: samples × target probes"]
    H --> I["Per gene: mean beta across probes"]
    I --> J["Spearman β vs gene expression"]
    I --> K["Mann–Whitney Luminal A/B vs Basal-like β"]
    J --> L["meth_stats → tcga_app_methylation.csv"]
    K --> L
```

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L315-L324), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L326-L338), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L340-L364)

## GISTIC2 Copy-Number Layer: Structural Context for 6p21, 15q21, 16q13

Where methylation captures regulatory silencing, the copy-number layer captures structural loss as an alternative route to APP suppression. The function loads the thresholded GISTIC2 matrix and interrogates eight genes whose cytoband comment identifies the loci of interest: **6p21** (HLA-A, TAP1, PSMB8 — the classical MHC-I region), **15q21** (B2M), and **16q13** (NLRC5), plus the three HDAC genes. Thresholded GISTIC values (−1/0/+1) are written into the per-sample tumor frame as `cnv_<gene>` columns, and per-gene statistics aggregate the fraction of samples with loss (`vals < 0`) and gain (`vals > 0`) in three strata: all tumors, Luminal A/B, and Basal-like. These subtype-stratified frequencies are what later let Figure 1 annotate, for example, that 16q13 NLRC5 loss occurs in roughly two-thirds of luminal tumors versus about one-third of basal tumors — a focal structural event pattern that complements the methylation signal rather than duplicating it.

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L366-L383), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L201-L206)

## Purity-Adjusted ESR1 Association: The Stage 1 Seed of the Regression Family

Before touching SCAN-B, the function computes the raw Spearman correlation of ESR1 against each APP gene across tumors, then refits each relationship as an OLS regression adjusting for ESR1 + PTPRC + CD8 T-cell fraction — because bulk tumor expression conflates malignant cells with infiltrating leukocytes that naturally express HLA genes at high levels. This two-tier design (raw association + covariate-adjusted slope) is the *seed* of the regression family: Stage 5's `finish_stage1_purity()` re-reads `tcga_app_multiomics.csv`, recomputes these regressions with richer covariates and t-statistics, and additionally runs the methylation-side adjusted models. Because the full statistical treatment — including why PTPRC and quanTIseq CD8 are the correct confounders and how residualization interacts with the inductive-bias diagnostics — is the subject of its own page, we defer that analysis there. What matters at this architectural level is the contract: Stage 1 produces the sample-level multi-omics matrix; Stage 5 consumes it and writes adjustments back into the same Stage 1 JSON.

> [!TIP]
> Note the in-place mutation contract: `finish_stage1_purity()` loads `tcga_scanb_app_stats.json`, adds the `tcga_purity_adjusted_ESR1` and `tcga_purity_adjusted_methylation` keys, and rewrites the file. Running Stage 5 twice is idempotent (keys are overwritten, not appended), but re-running Stage 1 *after* Stage 5 resets the JSON to its unadjusted form — preserve stage ordering in any automation.

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L388-L400), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L36-L76), [Immune-Purity Adjusted Regressions](7-immune-purity-adjusted-regressions)

## SCAN-B Independent Replication (GSE96058)

The SCAN-B arm provides the cleanest replication test in the repository: a large, fully independent breast cancer cohort with no overlap in processing with TCGA. Two data paths exist here, and distinguishing them matters. The function first loads `results/validation_SCANB.csv` purely to inspect its column names (a diagnostic print), then builds the actual analysis frame by streaming the raw transformed expression matrix `GSE96058_gene_expression_transformed.csv.gz` — again with the line-filter pattern, retaining only the APP4 genes plus `NLRC5`, `STAT1`, `ESR1`, and `HDAC1–3`. Each retained gene row is parsed into a sample-indexed column, APP4 is recomposed, and Spearman correlations of ESR1 against APP4, HLA-A, B2M, TAP1, PSMB8, NLRC5, and HDAC2 are computed across all ~3,409 samples. These correlation coefficients and p-values land in the summary JSON under `scanb_esr1_correlations` and are rendered verbatim in Figure 1 Panel E's annotation box next to the TCGA purity-adjusted slopes, giving readers a same-figure view of both the covariate-adjusted TCGA estimate and the unadjusted-but-massive-N SCAN-B replication.

| Statistic | TCGA arm | SCAN-B arm |
|---|---|---|
| ESR1–APP relationship | Spearman raw + OLS β adjusted for PTPRC & CD8 | Spearman ρ only (no purity covariates) |
| Modalities examined | RNA-seq, 450k methylation, GISTIC2 CNV | RNA-seq only |
| Sample scale | n=1,070 tumors (Figure 1 annotation) | n=3,409 (Figure 1 annotation) |
| Summary key | `tcga_purity_adjusted_ESR1`, `tcga_methylation`, `tcga_cnv` | `scanb_n`, `scanb_esr1_correlations` |

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L402-L426), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L201-L206)

## Output Artifacts and Downstream Consumers

The function persists three artifacts that anchor the rest of the multi-omics validation chain. `tcga_app_multiomics.csv` is the sample-level integration matrix — target-gene expression, APP4/APP8, clinical labels, immune covariates, methylation columns, and CNV columns joined by TCGA sample barcode. `tcga_app_methylation.csv` holds the per-gene methylation statistics and is promoted directly into the manuscript's Supplementary Table S3. `tcga_scanb_app_stats.json` is the machine-readable results contract with a stable key schema consumed by figure code downstream.

| Summary JSON key | Contents | Producer lines |
|---|---|---|
| `tcga_n_tumor` / `tcga_n_normal` | Cohort sizes | L429–430 |
| `tcga_luminal_vs_basal_APP4` | LumA/LumB/Basal/Normal APP4 means + LumA-vs-Basal Mann–Whitney p | L431–438 |
| `tcga_purity_adjusted_ESR1` | Per-gene raw Spearman + immune-adjusted OLS β/p | L440 |
| `tcga_methylation` | Per-gene n_probes, subtype betas, meth↔expr ρ | L441 |
| `tcga_cnv` | Per-gene loss/gain frequencies by subtype | L442 |
| `scanb_n` / `scanb_esr1_correlations` | SCAN-B size and per-gene ESR1 ρ/p | L443–444 |

```mermaid
flowchart LR
    S1["Stage 1<br/>analyze_tcga_scanb_multiomics()"] -->|"tcga_app_multiomics.csv"| S5["Stage 5<br/>finish_stage1_purity()"]
    S1 -->|"tcga_scanb_app_stats.json"| S5
    S5 -->|"JSON augmented with<br/>purity-adjusted keys"| S6E["Stage 6<br/>make_fig1() → Panel E"]
    S1 -->|"tcga_app_methylation.csv"| S6S["Stage 6<br/>build_supp_tables() → Sheet S3"]
```

Figure 1 Panel E is the sole visualization consumer of the TCGA/SCAN-B arm: it reads `tcga_scanb_app_stats.json`, draws a horizontal bar chart of immune-adjusted ESR1 OLS slopes for APP4, HLA-A, B2M, TAP1, PSMB8, and NLRC5 annotated with t-statistics, and overlays the SCAN-B ρ, the NLRC5 16q13 CNV loss contrast, and the methylation adjustment p-values in a summary text box. The methylation statistics table flows separately into `Supplementary_Tables.xlsx` as sheet `S3_TCGA_APP_Methylation` via Stage 6's table builder. For the figure-rendering conventions applied across all panels, see [Publication Figure Generation](20-publication-figure-generation); for the complete artifact inventory including Stage 5's augmented keys, see [Output Artifact Reference](21-output-artifact-reference).

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L385-L386), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L428-L446), [05_diagnostics_and_consistency.py](code/05_diagnostics_and_consistency.py#L37-L75), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L186-L207), [06_make_figures_and_tables.py](code/06_make_figures_and_tables.py#L867-L909)

## Validation-Chain Summary and Reading Path

The TCGA-SCAN-B arm closes Stage 1 with a four-layer triangulation: bulk expression establishes the ER-associated APP4 gradient, 450k methylation supplies an epigenetic mechanism consistent with silencing, GISTIC2 copy number rules structural loss in or out per locus and subtype, and SCAN-B replicates the core correlation in a fully independent cohort. Every layer is deliberately stratified by PAM50 so that all comparisons inherit the same Luminal-versus-Basal axis that motivates the manuscript. Where the layer boundaries create interpretation risks — bulk purity confounding above all — the design routes those questions to dedicated regression machinery rather than leaving them implicit in this function.

| Layer | Question answered | Key statistic |
|---|---|---|
| Tumor/normal RNA-seq | Does APP4 track ER status at population scale? | LumA vs Basal Mann–Whitney p |
| 450k methylation | Is suppression epigenetically mediated? | β↔expression ρ; Luminal vs Basal β |
| GISTIC2 CNV | Is suppression structurally mediated? | Loss frequency per PAM50 stratum |
| Purity-adjusted OLS | Is the ESR1 coupling malignant-intrinsic? | OLS β adjusted for PTPRC + CD8 |
| SCAN-B replication | Does the correlation generalize? | Spearman ρ across n=3,409 |

Recommended continuation path: proceed to [Immune-Purity Adjusted Regressions](7-immune-purity-adjusted-regressions) for the full covariate-adjustment treatment seeded here, or return to [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis) to see how the single-cell composites feeding this validation were constructed. For the raw-data placement and accession details behind the eight input artifacts, consult [Public Dataset Acquisition](3-public-dataset-acquisition).
