# Seurat Integration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R)
- [CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md)

</details>



## Overview

This page documents CASSIA's integration with Seurat, the widely-used R package for single-cell RNA-seq analysis. CASSIA provides seamless interoperability with Seurat workflows in two key ways: (1) accepting Seurat `FindAllMarkers()` output directly as input, and (2) adding CASSIA annotation results back to Seurat objects via the `add_cassia_to_seurat()` function.

For information about the underlying R-Python bridge that enables this integration, see [R-Python Bridge Architecture](#5.1). For general batch processing workflows, see [Batch Processing](#7.2).

---

## Seurat Data Input Format

### FindAllMarkers Output

CASSIA natively accepts the output from Seurat's `FindAllMarkers()` function without requiring any preprocessing or format conversion. The expected format includes differential expression statistics:

| Column | Type | Description |
|--------|------|-------------|
| `p_val` | numeric | Unadjusted p-value |
| `avg_log2FC` | numeric | Average log2 fold change |
| `pct.1` | numeric | Percentage of cells expressing in cluster |
| `pct.2` | numeric | Percentage of cells expressing in other clusters |
| `p_val_adj` | numeric | Adjusted p-value |
| `cluster` | factor/character | Cluster identifier |
| `gene` | character | Gene symbol |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:34-42](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md:34-42]()

### Basic Usage Pattern

```r
# Run Seurat's marker detection
markers <- FindAllMarkers(seurat_obj)

# Use directly with CASSIA - no conversion needed
runCASSIA_batch(
    marker = markers,  # Pass FindAllMarkers output directly
    output_name = "my_annotation",
    model = "anthropic/claude-sonnet-4.5",
    tissue = "brain",
    species = "human",
    provider = "openrouter"
)
```

The R package automatically detects Seurat format and applies appropriate gene ranking based on `avg_log2FC`, `p_val_adj`, or other columns.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:69-71]()

---

## Seurat-to-CASSIA Data Flow

```mermaid
graph TB
    subgraph "Seurat Analysis"
        SO["Seurat Object<br/>seurat_obj"]
        FAM["FindAllMarkers()<br/>Differential Expression"]
        Markers["Marker Data Frame<br/>• cluster<br/>• gene<br/>• avg_log2FC<br/>• p_val_adj"]
    end
    
    subgraph "CASSIA R Package"
        Batch["runCASSIA_batch()<br/>R function"]
        Reticulate["reticulate Bridge"]
        PyFunc["py_cassia.runCASSIA_batch<br/>Python function"]
    end
    
    subgraph "CASSIA Python Core"
        Validate["validate_runCASSIA_batch_inputs<br/>Input validation"]
        Split["split_markers()<br/>Separate by cluster"]
        TopGenes["get_top_markers()<br/>Rank and filter"]
        Annotate["Multi-agent annotation<br/>Per cluster"]
    end
    
    subgraph "Output"
        Summary["*_summary.csv<br/>Annotation results"]
        Report["*_report.html<br/>Interactive report"]
        JSON["*_conversations.json<br/>Full history"]
    end
    
    SO --> FAM
    FAM --> Markers
    Markers --> Batch
    Batch --> Reticulate
    Reticulate --> PyFunc
    PyFunc --> Validate
    Validate --> Split
    Split --> TopGenes
    TopGenes --> Annotate
    Annotate --> Summary
    Annotate --> Report
    Annotate --> JSON
    
    style Markers fill:#f9f9f9
    style Summary fill:#f9f9f9
```

**Data Flow Description:**

1. **Seurat Preprocessing**: User runs standard Seurat workflow, culminating in `FindAllMarkers()` to identify differentially expressed genes per cluster
2. **R-Python Bridge**: `runCASSIA_batch()` receives the markers data frame and passes it through reticulate to the bundled Python package at `inst/python/CASSIA`
3. **Python Validation**: The Python core validates input format, splits markers by cluster, and ranks genes using the specified `ranking_method` (default: `avg_log2FC`)
4. **Annotation**: Each cluster is processed by the multi-agent framework in parallel (controlled by `max_workers`)
5. **Output Generation**: Results are written to CSV, HTML, and JSON formats

**Sources:** [CASSIA_R/R/annotator.R:1-50](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:88-116]()

---

## Adding CASSIA Results to Seurat Objects

### The add_cassia_to_seurat Function

The `add_cassia_to_seurat()` function maps CASSIA annotation results back to the original Seurat object, enabling downstream visualization and analysis within the Seurat ecosystem.

**Function Signature:**

```r
add_cassia_to_seurat(
    seurat_obj,              # Seurat object to modify
    cassia_results_path,     # Path to CASSIA *_summary.csv or *_scored.csv
    cluster_col = "seurat_clusters",  # Column in Seurat metadata with cluster IDs
    cassia_cluster_col = "Cluster"    # Column in CASSIA results with cluster IDs
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:158-164]()

### Columns Added to Seurat Metadata

The function enriches the Seurat object's `meta.data` slot with the following columns:

| Column Name | Source | Description |
|-------------|--------|-------------|
| `Cluster ID` | `Cluster` | Cluster identifier from CASSIA |
| `Predicted General Cell Type` | `Predicted General Cell Type` | Broad cell category |
| `Predicted Detailed Cell Type` | `Predicted Detailed Cell Type` | Specific cell type prediction |
| `Possible Mixed Cell Types` | `Possible Mixed Cell Types` | Flagged mixed populations |
| `Marker List` | `Marker List` | Genes used for annotation |
| `Iterations` | `Iterations` | Number of validation iterations |
| `Model` | `Model` | LLM model used |
| `Provider` | `Provider` | API provider used |
| `Tissue` | `Tissue` | Tissue context |
| `Species` | `Species` | Species context |

When using scored results (`*_scored.csv`), additional quality metrics are included:

| Column Name | Description |
|-------------|-------------|
| `Quality Score` | 0-100 score indicating annotation confidence |
| `Score Reasoning` | Explanation of quality assessment |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:166-172](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:97-108]()

---

## CASSIA-to-Seurat Integration Flow

```mermaid
graph TB
    subgraph "CASSIA Output Files"
        Summary["*_summary.csv<br/>Basic annotations"]
        Scored["*_scored.csv<br/>With quality scores"]
        Merged["*_merged.csv<br/>Hierarchical groupings"]
    end
    
    subgraph "add_cassia_to_seurat Function"
        ReadCSV["Read CASSIA results<br/>read.csv()"]
        Match["Match clusters<br/>cluster_col ↔ cassia_cluster_col"]
        MapCells["Map to individual cells<br/>seurat_obj[[cluster_col]]"]
        AddMeta["Add to metadata<br/>seurat_obj@meta.data"]
    end
    
    subgraph "Updated Seurat Object"
        Meta["Enhanced metadata with:<br/>• Cell type annotations<br/>• Quality scores<br/>• Marker lists<br/>• Analysis metadata"]
        Viz["Downstream visualization:<br/>• DimPlot() by cell type<br/>• FeaturePlot() validation<br/>• DoHeatmap() markers"]
    end
    
    Summary --> ReadCSV
    Scored --> ReadCSV
    Merged --> ReadCSV
    ReadCSV --> Match
    Match --> MapCells
    MapCells --> AddMeta
    AddMeta --> Meta
    Meta --> Viz
    
    style Summary fill:#f9f9f9
    style Meta fill:#f9f9f9
```

**Integration Process:**

1. **File Selection**: User specifies which CASSIA output to use (summary, scored, or merged)
2. **Cluster Matching**: Function matches cluster identifiers between CASSIA results and Seurat object using specified column names
3. **Cell-Level Mapping**: Annotations are propagated from cluster-level to individual cells based on their cluster assignment
4. **Metadata Update**: New columns are added to `seurat_obj@meta.data` without modifying counts or dimensionality reductions

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:153-173]()

---

## Complete Seurat-CASSIA Workflow

### End-to-End Example

```r
library(Seurat)
library(CASSIA)

# ============================================================
# Step 1: Standard Seurat preprocessing
# ============================================================
seurat_obj <- CreateSeuratObject(counts = raw_counts)
seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj)
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
seurat_obj <- RunUMAP(seurat_obj, dims = 1:30)

# ============================================================
# Step 2: Find cluster markers
# ============================================================
markers <- FindAllMarkers(
    seurat_obj,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
)

# ============================================================
# Step 3: Run CASSIA annotation (basic batch mode)
# ============================================================
runCASSIA_batch(
    marker = markers,
    output_name = "brain_annotation",
    tissue = "brain",
    species = "human",
    model = "anthropic/claude-sonnet-4.5",
    provider = "openrouter",
    max_workers = 4
)

# ============================================================
# Step 4: Add results back to Seurat object
# ============================================================
seurat_obj <- add_cassia_to_seurat(
    seurat_obj = seurat_obj,
    cassia_results_path = "brain_annotation_summary.csv",
    cluster_col = "seurat_clusters",
    cassia_cluster_col = "Cluster"
)

# ============================================================
# Step 5: Visualize annotated cell types
# ============================================================
DimPlot(seurat_obj, 
        group.by = "Predicted General Cell Type", 
        label = TRUE)

DimPlot(seurat_obj, 
        group.by = "Predicted Detailed Cell Type", 
        label = TRUE)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:12-22](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:158-164]()

---

## Pipeline Mode with Seurat

For a more comprehensive workflow that includes quality scoring and annotation refinement:

```r
# ============================================================
# Run complete pipeline (annotation + scoring + boost + merge)
# ============================================================
runCASSIA_pipeline(
    output_file_name = "brain_pipeline",
    tissue = "brain",
    species = "human",
    marker = markers,  # FindAllMarkers output
    max_workers = 6,
    score_threshold = 75,  # Clusters below 75 get boosted
    merge_annotations = TRUE
)

# ============================================================
# Add scored and merged results to Seurat
# ============================================================
seurat_obj <- add_cassia_to_seurat(
    seurat_obj = seurat_obj,
    cassia_results_path = "CASSIA_Pipeline_brain_human_*/03_csv_files/*_FINAL_RESULTS.csv",
    cluster_col = "seurat_clusters",
    cassia_cluster_col = "Cluster ID"
)

# Now seurat_obj@meta.data contains:
# - Quality scores for each cluster
# - Hierarchical cell type groupings (if merge_annotations = TRUE)
# - Detailed annotation history
```

**Pipeline Output Structure:**

```
CASSIA_Pipeline_brain_human_20240115_143022/
├── 01_annotation_report/
│   └── brain_pipeline_report.html
├── 02_annotation_boost/
│   └── cluster_3/  # Only for low-scoring clusters
│       └── brain_pipeline_cluster_3_boosted_report.html
└── 03_csv_files/
    ├── brain_pipeline_summary.csv        # Initial annotations
    ├── brain_pipeline_scored.csv         # With quality scores
    ├── brain_pipeline_merged.csv         # Hierarchical groupings
    └── brain_pipeline_FINAL_RESULTS.csv  # Combined results ← Use this
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:11-19](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:68-83](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:97-108]()

---

## Marker Gene Ranking from Seurat Data

### Ranking Methods

When CASSIA processes Seurat `FindAllMarkers()` output, it applies gene ranking and filtering using the `ranking_method` parameter:

| Method | Column Used | Sort Direction | Use Case |
|--------|-------------|----------------|----------|
| `avg_log2FC` | `avg_log2FC` | Descending (high → low) | **Default**. Prioritizes genes with largest fold changes |
| `p_val_adj` | `p_val_adj` | Ascending (low → high) | Prioritizes statistically significant genes |
| `pct_diff` | `pct.1 - pct.2` | Descending (high → low) | Prioritizes genes with largest expression frequency differences |
| `Score` | Custom `Score` | Depends on data | User-defined scoring metric |

**Default Filtering Thresholds:**

```r
# Applied before ranking
p_val_adj < 0.05
avg_log2FC > 0.25
pct.1 > 0.1  # Minimum 10% cells expressing in cluster
```

**Customizing Gene Selection:**

```r
runCASSIA_batch(
    marker = markers,
    ranking_method = "pct_diff",  # Use expression frequency differences
    n_genes = 100,                # Take top 100 genes per cluster
    ascending = NULL,             # Use method's default direction
    # ... other parameters
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:124-132](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:124-136]()

---

## Seurat Object Metadata Schema

### Before CASSIA

```r
head(seurat_obj@meta.data)
#   orig.ident nCount_RNA nFeature_RNA seurat_clusters
# 1     sample1       2500          850               0
# 2     sample1       3200         1100               1
# 3     sample1       1800          650               0
```

### After add_cassia_to_seurat

```r
head(seurat_obj@meta.data)
#   orig.ident nCount_RNA ... seurat_clusters Predicted.General.Cell.Type Predicted.Detailed.Cell.Type
# 1     sample1       2500 ...               0            T cells                  CD8+ T cells
# 2     sample1       3200 ...               1            Myeloid cells            Macrophages
# 3     sample1       1800 ...               0            T cells                  CD8+ T cells
#   
#   Marker.List                              Quality.Score
# 1 CD8A,CD8B,GZMK,CCL5,NKG7                92
# 2 CD68,CD14,LYZ,S100A8,S100A9             88
# 3 CD8A,CD8B,GZMK,CCL5,NKG7                92
```

Column naming uses periods (`.`) instead of spaces for compatibility with R data frame conventions.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:166-172]()

---

## Technical Implementation Details

### Cross-Language Data Transfer

```mermaid
graph LR
    subgraph "R Environment"
        RDF["R data.frame<br/>markers"]
        RFunc["runCASSIA_batch()<br/>R wrapper"]
        RetObj["reticulate object"]
    end
    
    subgraph "reticulate Bridge"
        Convert["pandas conversion<br/>r_to_py()"]
    end
    
    subgraph "Python Environment"
        PyDF["pandas.DataFrame<br/>inst/python/CASSIA"]
        PyFunc["py_cassia.runCASSIA_batch<br/>Python function"]
        PyOut["dict/DataFrame<br/>results"]
    end
    
    subgraph "Back to R"
        RResult["R list/data.frame<br/>py_to_r()"]
    end
    
    RDF --> RFunc
    RFunc --> RetObj
    RetObj --> Convert
    Convert --> PyDF
    PyDF --> PyFunc
    PyFunc --> PyOut
    PyOut --> RResult
    
    style Convert fill:#f9f9f9
```

**Data Type Mapping:**

| R Type | Python Type | Notes |
|--------|-------------|-------|
| `data.frame` | `pandas.DataFrame` | Automatic conversion via reticulate |
| `character` | `str` | Gene symbols, cluster IDs |
| `numeric` | `float` | Expression values, statistics |
| `integer` | `int` | Cluster numbers |
| `factor` | `str` | Converted to string |
| `list` | `dict` | Named lists become dictionaries |

The reticulate package handles type conversion automatically when calling Python functions from R. The R package bundles the Python code at [CASSIA_R/inst/python/CASSIA]() and imports it using `reticulate::import_from_path()` during package load.

**Sources:** [CASSIA_R/R/annotator.R:461-490]()

---

## Common Issues and Solutions

### Issue: Column Name Mismatch

**Problem:** `add_cassia_to_seurat()` fails with "cluster column not found"

**Solution:** Verify column names match between Seurat object and CASSIA results

```r
# Check Seurat cluster column
colnames(seurat_obj@meta.data)

# Check CASSIA results columns
cassia_results <- read.csv("brain_annotation_summary.csv")
colnames(cassia_results)

# Adjust parameters accordingly
seurat_obj <- add_cassia_to_seurat(
    seurat_obj = seurat_obj,
    cassia_results_path = "brain_annotation_summary.csv",
    cluster_col = "seurat_clusters",  # Your actual Seurat column name
    cassia_cluster_col = "Cluster"    # CASSIA's cluster column (usually "Cluster")
)
```

### Issue: Factor Levels in Cluster Column

**Problem:** Cluster matching fails due to type mismatch (factor vs. character vs. integer)

**Solution:** CASSIA automatically handles type conversion, but ensure cluster identifiers are consistent:

```r
# If Seurat uses numeric clusters but CASSIA expects strings
seurat_obj$seurat_clusters <- as.character(seurat_obj$seurat_clusters)
```

### Issue: Missing Genes in Marker List

**Problem:** Some clusters have very few marker genes after filtering

**Solution:** Adjust Seurat's `FindAllMarkers()` thresholds or CASSIA's filtering:

```r
# Less stringent marker detection
markers <- FindAllMarkers(
    seurat_obj,
    only.pos = TRUE,
    min.pct = 0.1,        # Lower from default 0.25
    logfc.threshold = 0.1  # Lower from default 0.25
)

# Or use more genes in CASSIA
runCASSIA_batch(
    marker = markers,
    n_genes = 100,  # Increase from default 50
    # ...
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:124-132]()

---

## Best Practices

### 1. Use FindAllMarkers Directly

Do not pre-process or filter the `FindAllMarkers()` output before passing to CASSIA. The package handles gene ranking and selection internally:

```r
# ✓ Recommended
markers <- FindAllMarkers(seurat_obj)
runCASSIA_batch(marker = markers, ...)

# ✗ Avoid unnecessary filtering
# markers_filtered <- markers %>% filter(p_val_adj < 0.01) %>% top_n(20)
# This removes information CASSIA could use
```

### 2. Specify Biological Context

Provide `tissue` and `species` parameters to improve annotation accuracy:

```r
runCASSIA_batch(
    marker = markers,
    tissue = "brain",      # Helps LLM focus on brain cell types
    species = "human",     # Resolves species-specific marker ambiguities
    additional_info = "Samples from prefrontal cortex, healthy donors"
)
```

### 3. Use Pipeline Mode for Production

For final analyses, use `runCASSIA_pipeline()` to get quality scores and refined annotations:

```r
# Development/exploration: fast batch mode
runCASSIA_batch(marker = markers, ...)

# Production: comprehensive pipeline
runCASSIA_pipeline(marker = markers, score_threshold = 75, ...)
```

### 4. Validate with Known Markers

After adding CASSIA results, validate predictions using known cell type markers:

```r
# Check predicted T cells express T cell markers
FeaturePlot(seurat_obj, 
            features = c("CD3D", "CD3E"), 
            group.by = "Predicted General Cell Type")

# Check predicted myeloid cells express myeloid markers
FeaturePlot(seurat_obj,
            features = c("CD68", "CD14"),
            group.by = "Predicted General Cell Type")
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:134-140]()

---

## Related Functions and Workflows

For related functionality:
- **R-Python environment setup**: See [R-Python Bridge Architecture](#5.1) for details on how the Python environment is configured
- **Batch processing parameters**: See [Batch Processing](#7.2) for complete parameter reference
- **Quality scoring**: See [Quality Scoring Agent](#8.3) for understanding annotation confidence metrics
- **Pipeline workflows**: See [Pipeline Mode (Fast Mode)](#7.3) for automated annotation, scoring, and boosting

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:1-173](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:1-119]()

---