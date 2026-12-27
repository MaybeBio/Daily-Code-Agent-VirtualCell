

This page is the complete map for obtaining every public dataset that NullPerturbBench consumes. The pipeline ships **no download scripts**: it expects you to fetch six public inputs from GEO, UCSC Xena, and the Hugging Face Hub yourself, then place them at exact paths under `data/` (and one cache directory) before running Stage 1. Every path, filename, and schema expectation documented below is verified directly against the source code, so if you follow this page, Stage 1 will find its inputs on the first run.

Sources: [README.md](README.md#L32-L47), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L452-L458)

## Acquisition Architecture: The Manual Path Contract

The repository treats dataset acquisition as a **contract between you and the scripts**, not an automated step. Each script hard-codes its expected input locations relative to the repository root, reads them with standard scientific Python libraries (`scipy.io.mmread`, `pandas`, `h5py`, `gzip`), and raises a clear error if a file is missing. This design means the repo itself stays tiny (no data files in version control) while remaining fully reproducible: anyone can rebuild the identical input tree from the accession numbers listed in the README.

The Mermaid diagram below shows the full topology — public sources on the left, the local directory tree in the middle, and the pipeline stages that consume each input on the right. Reading it left to right traces the complete download-and-placement flow:

```mermaid
flowchart LR
    subgraph SRC["Public Sources"]
        G1["GEO: GSE176078<br/>Wu et al. 2021"]
        G2["GEO: GSE161529<br/>Pal et al. 2021"]
        XN["UCSC Xena<br/>TCGA-BRCA"]
        G3["GEO: GSE96058<br/>SCAN-B"]
        G4["GEO: GSE70138<br/>LINCS L1000"]
        HF["HuggingFace:<br/>ctheodoris/Geneformer"]
    end
    subgraph LOC["Local Layout"]
        D1["data/processed/scrna_wu/<br/>Wu_etal_2021_BRCA_scRNASeq/"]
        D2["data/processed/scrna_bassez/<br/>+ data/raw/scrna/"]
        D3["data/processed/*.parquet<br/>clin_cohort.csv"]
        D4["data/raw/ TCGA 450k + GISTIC"]
        D5["data/raw/geo/GSE96058_...csv.gz"]
        D6["data/raw/mr/ GCTX + TSVs"]
        D7["~/.cache/geneformer/"]
    end
    subgraph PIPE["Consuming Stage"]
        S1["Stage 1 (multiomics)"]
        S2["Stage 2 (Geneformer)"]
        S3["Stage 3 (scTenifoldKnk)"]
        S4["Stage 4 (LINCS ground truth)"]
    end
    G1 --> D1
    G2 --> D2
    XN --> D3
    XN --> D4
    G3 --> D5
    G4 --> D6
    HF --> D7
    D1 --> S1
    D1 --> S2
    D1 --> S3
    D2 --> S1
    D3 --> S1
    D4 --> S1
    D5 --> S1
    D6 --> S4
    D7 --> S2
```

Notice the most efficient pattern in the diagram: the Wu et al. download feeds **three different stages**. You fetch it once and Stages 1, 2, and 3 all read from the same directory — a deliberate de-duplication that keeps the acquisition workload minimal.

Sources: [README.md](README.md#L13-L26), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L25-L27), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L34-L36), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L37-L40), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L26-L33)

> [!TIP]
> Because the repo never downloads data programmatically, your `data/` tree is the **single source of truth** for reproducibility. The repository ships no `data/` directory at all — you must create the folder structure yourself (e.g., `mkdir -p data/raw data/processed`) before placing anything.

## The Six Public Inputs at a Glance

The following table is your master checklist. Each row pairs a public accession with its source portal, the exact local destination the code expects, and the pipeline stage(s) that will consume it:

| # | Dataset | Accession | Source Portal | Destination Path | Consumed By |
|---|---------|-----------|---------------|------------------|-------------|
| 1 | Wu et al. 2021 Breast scRNA-seq Atlas (GRCh38) | GSE176078 | GEO | `data/processed/scrna_wu/Wu_etal_2021_BRCA_scRNASeq/` | Stages 1, 2, 3 |
| 2 | Pal et al. 2021 Human Breast Atlas (GRCh38) | GSE161529 | GEO | `data/processed/scrna_bassez/` + `data/raw/scrna/` | Stage 1 |
| 3 | TCGA-BRCA RNA-seq + 450k methylation + GISTIC2 CNV (hg19, GPL16304) | TCGA-BRCA | UCSC Xena | `data/processed/*.parquet`, `data/raw/TCGA_BRCA_*` | Stage 1 |
| 4 | SCAN-B expression matrix (GRCh38) | GSE96058 / GSE81538 | GEO | `data/raw/geo/GSE96058_gene_expression_transformed.csv.gz` | Stage 1 |
| 5 | LINCS L1000 Phase II Level 5 MODZ | GSE70138 | GEO | `data/raw/mr/` | Stage 4 |
| 6 | Geneformer-V2-104M checkpoint + 3 dictionaries | `ctheodoris/Geneformer` | Hugging Face | `~/.cache/geneformer/` | Stage 2 |

Sources: [README.md](README.md#L49-L55), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L40-L44), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L34-L36), [03_sctenifold_epithelial_benchmark.py](code/03_sctenifold_epithelial_benchmark.py#L38), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L27-L29)

## Target Directory Layout

Before downloading anything, create this directory skeleton at the repository root. Every path below is quoted verbatim from the code — filenames must match exactly, since no globbing or fuzzy matching is performed for most inputs:

```text
NullPerturbBench/
├── data/
│   ├── processed/
│   │   ├── scrna_wu/
│   │   │   └── Wu_etal_2021_BRCA_scRNASeq/
│   │   │       ├── count_matrix_sparse.mtx
│   │   │       ├── count_matrix_genes.tsv
│   │   │       ├── count_matrix_barcodes.tsv
│   │   │       └── metadata.csv
│   │   ├── scrna_bassez/
│   │   │   └── GSM*-*-matrix.mtx.gz          (per-sample matrices)
│   │   ├── expr_tumor.parquet
│   │   ├── expr_normal.parquet
│   │   ├── clin_cohort.csv
│   │   └── immune_tcga.parquet
│   └── raw/
│       ├── scrna/
│       │   └── GSE161529_features.tsv.gz
│       ├── TCGA_BRCA_methyl450_probe_annotation.csv
│       ├── TCGA_BRCA_methyl450_full.csv.gz
│       ├── TCGA_BRCA_GISTIC_thresholded.csv.gz
│       ├── geo/
│       │   └── GSE96058_gene_expression_transformed.csv.gz
│       └── mr/
│           ├── GSE70138_level5.gctx
│           ├── gene_info.txt.gz
│           └── sig_info.txt.gz
└── ~/.cache/geneformer/
    ├── Geneformer-V2-104M/                   (model weights)
    └── gf_dicts/geneformer/                  (3 .pkl dictionaries)
```

Note that the Geneformer inputs live **outside the repository**, in your home-directory cache (`~/.cache/geneformer/`), matching the Hugging Face convention — this is the only input not placed under `data/`.

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L40-L44), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L155-L157), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L291-L294), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L316-L329), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L367-L368), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L407), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L27-L29), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L34-L36), [README.md](README.md#L55)

## Step-by-Step: Downloading and Placing Each Dataset

### 1. Wu et al. 2021 Single-Cell Breast Cancer Atlas (GSE176078)

Visit the GEO accession page for **GSE176078**, download the processed supplementary files, and place the four files listed below into `data/processed/scrna_wu/Wu_etal_2021_BRCA_scRNASeq/`. The scripts read the sparse count matrix with `scipy.io.mmread`, so the `.mtx` must be the standard MatrixMarket format from the GEO supplement. Critically, `metadata.csv` must retain its original column names — Stage 1 filters cells using `celltype_major` (values `"Cancer Epithelial"` and `"Normal Epithelial"`), and joins on `orig.ident`, `subtype`, and `celltype_minor`.

Sources: [README.md](README.md#L51), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L40-L63), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L34)

### 2. Pal et al. 2021 Human Breast Single-Cell Atlas (GSE161529)

Download **GSE161529** from GEO and split it across two locations: the per-sample compressed matrix files (`*-matrix.mtx.gz`) go into `data/processed/scrna_bassez/`, while the feature annotation `GSE161529_features.tsv.gz` goes into `data/raw/scrna/`. **Filename convention is load-bearing**: Stage 1 parses group labels directly from filenames using the regex `^(N|B1|TN|HER2|ER)-(.+)$` — files prefixed `N` map to Normal, `ER` to ER+, `HER2` to HER2+, and `TN` to TNBC. Files containing `-LN` (lymph node metastases) or starting with `mER` (male ER) are skipped automatically, so keep the original GSM-prefixed names from GEO untouched.

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L155-L184), [README.md](README.md#L52)

### 3. TCGA-BRCA Multi-Omics (UCSC Xena)

This is the only multi-portal acquisition. From **UCSC Xena** (the TCGA-BRCA cohort, hg19-aligned Illumina 450k / GPL16304 track), obtain and place five artifacts. Four are harmonized tables in `data/processed/`: tumor and normal expression matrices as Parquet (`expr_tumor.parquet`, `expr_normal.parquet`), clinical annotations (`clin_cohort.csv`), and quanTIseq immune deconvolution (`immune_tcga.parquet`). Three raw files go in `data/raw/`: the 450k probe-to-gene annotation CSV, the full methylation beta matrix (`TCGA_BRCA_methyl450_full.csv.gz`, streamed line-by-line with `gzip`), and GISTIC2 thresholded copy-number calls (`TCGA_BRCA_GISTIC_thresholded.csv.gz`). Column expectations are strict: `clin_cohort.csv` must contain `PAM50`, `ER`, `PR`, `HER2`, `stage`, `OS`, `OS.time`; the immune table must expose `qTIL10_T.cells.CD8` and `CYT`; expression Parquets must use HGNC gene symbols as columns (validated against the pipeline's target gene panel).

Sources: [README.md](README.md#L53), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L291-L308), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L315-L338), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L366-L374)

### 4. SCAN-B Expression Matrix (GSE96058)

Download the transformed gene-expression matrix for **GSE96058** and place it as `data/raw/geo/GSE96058_gene_expression_transformed.csv.gz`. The file must be **gene-major**: each line begins with a gene symbol, followed by one comma-separated expression value per sample, with the sample IDs in the header row — the parser scans line-by-line and extracts only the APP-panel genes (`HLA-A`, `B2M`, `TAP1`, `PSMB8`, plus `NLRC5`, `STAT1`, `ESR1`, and HDACs). One additional dependency to be aware of: Stage 1 also reads `results/validation_SCANB.csv` for PAM50/ER metadata, which the code documents as having a patient/sample index aligned with GSE96058.

Sources: [README.md](README.md#L53), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L402-L426)

> [!TIP]
> The SCAN-B metadata file lives under `results/` — an output directory — even though it's an *input* to Stage 1. This is the one acquisition dependency that isn't under `data/`; create `results/` with `validation_SCANB.csv` present before running Stage 1, otherwise the run fails at line 403 even if all `data/` paths are correct.

### 5. LINCS L1000 Phase II Level 5 MODZ (GSE70138)

Fetch three files from the **GSE70138** GEO accession (the LINCS L1000 Phase II release) and place them in `data/raw/mr/`: the signature matrix `GSE70138_level5.gctx`, gene annotation `gene_info.txt.gz`, and signature annotation `sig_info.txt.gz`. The `.gctx` is HDF5-based — this is why `h5py` is a pinned dependency in `requirements.txt` — and the code reads its standard GCTx layout (`/0/META/ROW/id`, `/0/META/COL/id`, `/0/DATA/0/matrix`). From `gene_info.txt.gz`, the columns `pr_gene_id`, `pr_gene_symbol`, `pr_is_lm`, and `pr_is_bing` must be intact; from `sig_info.txt.gz`, Stage 4 filters on `cell_id`, `pert_type` (values `trt_xpr` for CRISPR, `trt_cp` for compounds), `pert_iname`, and `pert_itime`.

Sources: [README.md](README.md#L54), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L27-L29), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L51-L75), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L80-L98), [requirements.txt](requirements.txt#L8)

### 6. Geneformer-V2-104M Checkpoint and Dictionaries

Download the pre-trained model **`ctheodoris/Geneformer`** (`Geneformer-V2-104M`) from the Hugging Face Hub and place the model weights under `~/.cache/geneformer/Geneformer-V2-104M/`, and the three tokenizer dictionaries (`token_dictionary_gc104M.pkl`, `gene_name_id_dict_gc104M.pkl`, `gene_median_dictionary_gc104M.pkl`) under `~/.cache/geneformer/gf_dicts/geneformer/`. The code expands `~` via `os.path.expanduser`, so placement in your actual home cache directory works on macOS and Linux alike. Note that the deep-learning stack (`torch`, `transformers`, `geneformer`) is intentionally commented out in `requirements.txt` as an optional GPU/MPS extra for Stage 2 — install it only if you intend to run the Geneformer stage.

Sources: [README.md](README.md#L55), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L35-L36), [requirements.txt](requirements.txt#L11-L15)

## The Fail-Fast Path Contract

Stage 1 enforces acquisition completeness *before* any analysis begins. The `_require_path` helper checks for the sentinel file `data/processed/scrna_wu/Wu_etal_2021_BRCA_scRNASeq/metadata.csv` at module entry; if absent, the script exits with a `[DATA REQUIRED]` message naming the missing path, the affected datasets, and a pointer back to the README — instead of crashing mid-analysis with a cryptic `FileNotFoundError`. The verification loop below shows how a beginner should cycle through setup:

```mermaid
flowchart TD
    A["mkdir -p data/raw data/processed"] --> B["Download all 6 inputs<br/>per accession table"]
    B --> C["Place files at exact paths<br/>(verify filenames match)"]
    C --> D["python code/01_epithelial_app_multiomics.py"]
    D --> E{"_require_path check passes?"}
    E -->|Yes| F["Stage 1 runs: Wu → Pal → TCGA/SCAN-B"]
    E -->|No| G["SystemExit: [DATA REQUIRED]<br/>names missing path + dataset"]
    G --> H["Fix path / filename / directory"]
    H --> C
    F --> I["Proceed to Stage 2<br/>(needs ~/.cache/geneformer/)"]
```

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L452-L465)

## Consolidated File Manifest & Schema Expectations

Use this table as a final pre-flight audit — every row is a file the code opens by exact name, with the schema elements it depends on:

| File | Format | Schema Elements the Code Depends On | Read By |
|------|--------|--------------------------------------|---------|
| `count_matrix_sparse.mtx` / `count_matrix_genes.tsv` / `count_matrix_barcodes.tsv` | MatrixMarket + TSV | Gene-symbol rows aligned with barcode order | Stages 1–3 |
| `metadata.csv` | CSV | `celltype_major` (`Cancer Epithelial`/`Normal Epithelial`), `orig.ident`, `subtype`, `celltype_minor` | Stage 1 |
| `GSE161529_features.tsv.gz` | TSV.gz | `id`, `symbol`, `type` columns | Stage 1 |
| `GSM*-*-matrix.mtx.gz` | MatrixMarket.gz | Filename prefix `N-/ER-/HER2-/TN-` (group parsing) | Stage 1 |
| `expr_tumor.parquet` / `expr_normal.parquet` | Parquet | HGNC gene symbols as columns | Stages 1, 5 |
| `clin_cohort.csv` | CSV | `PAM50`, `ER`, `PR`, `HER2`, `stage`, `OS`, `OS.time` | Stage 1 |
| `immune_tcga.parquet` | Parquet | `qTIL10_T.cells.CD8`, `CYT` | Stages 1, 5 |
| `TCGA_BRCA_methyl450_probe_annotation.csv` | CSV | `probe`, `genes` (quoted gene list) | Stage 1 |
| `TCGA_BRCA_methyl450_full.csv.gz` | CSV.gz | Probe IDs in column 0; sample IDs in header | Stage 1 |
| `TCGA_BRCA_GISTIC_thresholded.csv.gz` | CSV.gz | Genes as rows (`index_col=0`), samples as columns | Stage 1 |
| `GSE96058_gene_expression_transformed.csv.gz` | CSV.gz | Gene-major rows; sample IDs in header | Stage 1 |
| `GSE70138_level5.gctx` | HDF5 (GCTx) | `/0/META/ROW/id`, `/0/META/COL/id`, `/0/DATA/0/matrix` | Stage 4 |
| `gene_info.txt.gz` | TSV.gz | `pr_gene_id`, `pr_gene_symbol`, `pr_is_lm`, `pr_is_bing` | Stage 4 |
| `sig_info.txt.gz` | TSV.gz | `sig_id`, `cell_id`, `pert_type`, `pert_iname`, `pert_itime` | Stage 4 |
| `Geneformer-V2-104M/` + 3 `.pkl` dictionaries | HF model + Pickle | `token_dictionary_gc104M.pkl`, `gene_name_id_dict_gc104M.pkl`, `gene_median_dictionary_gc104M.pkl` | Stage 2 |

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L40-L63), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L153-L184), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L291-L374), [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L402-L418), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L27-L75), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L34-L36)

## Troubleshooting Common Acquisition Failures

| Symptom | Root Cause | Fix |
|---------|-----------|-----|
| `SystemExit: [DATA REQUIRED] ... Wu et al. GSE176078` | `data/processed/scrna_wu/.../metadata.csv` missing | Create the full directory path and place the 4 Wu files |
| Pal cohort yields zero samples | Filenames renamed/lost GSM prefix; group regex `^(N\|B1\|TN\|HER2\|ER)-` no longer matches | Restore original GEO filenames |
| Pal cohort unexpectedly small | `-LN` (lymph node) or `mER` (male ER) files present — these are deliberately excluded | Expected behavior; keep them, they are skipped |
| `ImportError: h5py` when opening `.gctx` | h5py not installed | `pip install h5py>=3.9.0` per `requirements.txt` |
| Empty LINCS signature subsets | `sig_info.txt.gz` columns renamed or filtered version used | Use the full Phase II Level 5 release for GSE70138 |
| Stage 2 fails to find dictionaries | Dictionaries placed next to weights instead of `~/.cache/geneformer/gf_dicts/geneformer/` | Move the 3 `.pkl` files into the `gf_dicts/geneformer/` subdirectory |
| Parquet read error on `expr_tumor.parquet` | `pyarrow` missing | `pip install pyarrow>=13.0.0` per `requirements.txt` |

Sources: [01_epithelial_app_multiomics.py](code/01_epithelial_app_multiomics.py#L171-L184), [04_lincs_crispr_drug_groundtruth.py](code/04_lincs_crispr_drug_groundtruth.py#L21-L29), [02_geneformer_epithelial_perturb.py](code/02_geneformer_epithelial_perturb.py#L34-L36), [requirements.txt](requirements.txt#L1-L15)

## Alternative Route: Manuscript Supplementary Tables

If your goal is reproduction of the paper's reported results rather than full re-analysis from raw public data, the README notes that curated derived source tables covering Stages 1–5 are distributed with the manuscript as Electronic Supplementary Material (`Supplementary_Tables.xlsx`, sheets S1–S11). This can validate your acquired inputs against the authors' harmonized versions — for example, cross-checking your Xena-derived `expr_tumor.parquet` against sheet S1 before committing to a multi-hour Stage 1 run.

Sources: [README.md](README.md#L28)

## Where to Go Next

With the `data/` tree assembled and the fail-fast check passing, you are ready to execute the pipeline. Recommended progression from here:

- **Forward**: [Six-Stage Pipeline Architecture](4-six-stage-pipeline-architecture) explains what each `code/0X` script does end-to-end before you run them; then [Epithelial Gating & Pseudobulk Analysis](5-epithelial-gating-and-pseudobulk-analysis) dives into exactly how your newly acquired Wu and Pal datasets are processed in Stage 1.
- **Deep dives on specific acquisitions**: [TCGA-SCAN-B Multi-Omics Validation](6-tcga-scan-b-multi-omics-validation) covers the Xena/SCAN-B harmonization you just set up, and [LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing) explains how Stage 4 consumes the GCTx matrix.
- **Backward**: if you haven't yet set up the Python environment, return to [Quick Start](2-quick-start), or start from the [Overview](1-overview) for the project's motivation.
