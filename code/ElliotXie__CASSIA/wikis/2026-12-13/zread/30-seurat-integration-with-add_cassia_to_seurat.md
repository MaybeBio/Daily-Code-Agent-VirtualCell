

The `add_cassia_to_seurat` function provides seamless integration between CASSIA's AI-driven cell type annotations and Seurat objects, enabling you to leverage CASSIA's sophisticated annotation system within your existing single-cell RNA-seq analysis pipelines. This integration allows you to enrich your Seurat workflows with multi-level cell type predictions, confidence scores, and uncertainty quantification directly as metadata columns.

**Sources:** [utils.R](CASSIA_R/R/utils.R#L160-L571), [add_cassia_to_seurat.Rd](CASSIA_R/man/add_cassia_to_seurat.Rd#L1-L43)

## Integration Architecture

The integration works by reading CASSIA output CSV files and mapping cluster-level annotations to individual cells in your Seurat object. The function intelligently matches cluster identifiers between the two systems, handling naming variations through fuzzy matching while providing flexibility in which annotation levels you want to include.

```mermaid
flowchart TD
    A[Seurat Object] --> B[Extract Cluster IDs]
    C[CASSIA Results CSV] --> D[Read Annotations]
    B --> E[Cluster Matching]
    D --> E
    E --> F{Fuzzy Match Enabled?}
    F -->|Yes| G[Normalize & Match Names]
    F -->|No| H[Exact Match Only]
    G --> I[Create Mapping]
    H --> I
    I --> J[Map Annotations to Cells]
    J --> K[Add Metadata Columns]
    K --> L[Return Annotated Seurat Object]
    
    style A fill:#e3f2fd
    style C fill:#fff3e0
    style L fill:#e8f5e9
```

**Sources:** [utils.R](CASSIA_R/R/utils.R#L160-L571)

## Core Functionality

### Input Parameters

The function provides comprehensive control over how annotations are integrated:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `seurat_obj` | Seurat object | Required | Target Seurat object to enrich with annotations |
| `cassia_results_path` | character | Required | Path to CASSIA output CSV file |
| `cluster_col` | character | `"seurat_clusters"` | Column name in Seurat metadata containing cluster IDs |
| `cassia_cluster_col` | character | `"Cluster ID"` | Column name in CASSIA results containing cluster IDs |
| `prefix` | character | `"CASSIA_"` | Prefix for new metadata columns |
| `replace_existing` | logical | `FALSE` | Whether to replace existing cell_type annotations |
| `fuzzy_match` | logical | `TRUE` | Enable intelligent cluster name matching |
| `columns_to_include` | integer | `2` | `1` for merged groupings only, `2` for all metrics |

**Sources:** [add_cassia_to_seurat.Rd](CASSIA_R/man/add_cassia_to_seurat.Rd#L7-L26)

### Annotation Levels

Based on the `columns_to_include` parameter, you can control the granularity of annotations added to your Seurat object:

**columns_to_include = 1 (Merged Groupings Only):**
- `CASSIA_merged_grouping_1`: Primary merged cell type categories
- `CASSIA_merged_grouping_2`: Secondary merged categories (if available)
- `CASSIA_merged_grouping_3`: Tertiary merged categories (if available)

**columns_to_include = 2 (All Metrics - Default):**
- `CASSIA_general_celltype`: Broad cell type classification
- `CASSIA_sub_celltype`: Most likely detailed cell type
- `CASSIA_sub_celltype_1`: Most likely detailed cell type (explicit)
- `CASSIA_sub_celltype_2`: Second most likely detailed cell type
- `CASSIA_sub_celltype_3`: Third most likely detailed cell type
- `CASSIA_sub_celltype_all`: Complete comma-separated subtypes
- `CASSIA_mixed_celltype`: Potential mixed cell type annotations
- `CASSIA_score`: Confidence/consensus score
- `CASSIA_combined_celltype`: General :: Sub_celltype_1 format
- `CASSIA_merged_grouping_*`: Merged categories (if available)

**Sources:** [utils.R](CASSIA_R/R/utils.R#L263-L340)

## Intelligent Cluster Matching

The function implements a robust fuzzy matching algorithm to handle naming inconsistencies between CASSIA results and Seurat objects. This is particularly valuable when cluster names have slight variations due to different processing pipelines.

```mermaid
flowchart LR
    A[Seurat Clusters] --> B[Normalize Text]
    C[CASSIA Clusters] --> D[Normalize Text]
    B --> E[Exact Match]
    D --> E
    E --> F{All Matched?}
    F -->|Yes| G[Complete Mapping]
    F -->|No| H[Pattern Matching]
    H --> I[Identify Unmatched]
    I --> J[Find Partial Matches]
    J --> K[Create Fuzzy Mapping]
    K --> L[Report Mappings]
    L --> G
    
    style A fill:#e3f2fd
    style C fill:#fff3e0
    style L fill:#ffebee
```

The normalization process includes:
- Case conversion to lowercase
- Removal of punctuation characters
- Whitespace normalization
- Leading/trailing whitespace trimming

When fuzzy matching identifies mismatches, the function provides detailed feedback showing which clusters were mapped and warns about any unmatched clusters.

**Sources:** [utils.R](CASSIA_R/R/utils.R#L225-L285)

## Usage Examples

### Basic Integration

The simplest use case adds all available annotations to your Seurat object:

```r
library(CASSIA)
library(Seurat)

# Load your Seurat object
seurat_obj <- readRDS("your_seurat_object.rds")

# Integrate CASSIA annotations
seurat_annotated <- add_cassia_to_seurat(
  seurat_obj = seurat_obj,
  cassia_results_path = "CASSIA_batch_results_summary.csv"
)

# View new metadata columns
head(seurat_annotated@meta.data[, grepl("^CASSIA_", colnames(seurat_annotated@meta.data))])
```

**Sources:** [utils.R](CASSIA_R/R/utils.R#L160-L571)

### Minimalist Integration (Merged Groupings Only)

When you only need broad cell type categories:

```r
seurat_annotated <- add_cassia_to_seurat(
  seurat_obj = seurat_obj,
  cassia_results_path = "CASSIA_results.csv",
  columns_to_include = 1
)

# Only merged grouping columns will be added:
# CASSIA_merged_grouping_1
# CASSIA_merged_grouping_2
# CASSIA_merged_grouping_3
```

**Sources:** [utils.R](CASSIA_R/R/utils.R#L308-L325)

### Custom Configuration with Non-Standard Cluster Columns

When your Seurat object uses custom cluster column naming:

```r
seurat_annotated <- add_cassia_to_seurat(
  seurat_obj = seurat_obj,
  cassia_results_path = "CASSIA_results.csv",
  cluster_col = "custom_clusters",  # Your Seurat cluster column
  cassia_cluster_col = "Cluster_ID", # Your CASSIA cluster column
  prefix = "CASSIA_v2_",            # Custom prefix
  fuzzy_match = FALSE               # Require exact matches
)
```

**Sources:** [utils.R](CASSIA_R/R/utils.R#L193-L220)

### Replacing Existing Annotations

When you want CASSIA to override your current cell type annotations:

```r
seurat_annotated <- add_cassia_to_seurat(
  seurat_obj = seurat_obj,
  cassia_results_path = "CASSIA_results.csv",
  replace_existing = TRUE  # Replaces existing 'cell_type' column
)
```

**Sources:** [utils.R](CASSIA_R/R/utils.R#L398-L403)

## Complete Workflow Integration

This example demonstrates a typical workflow combining CASSIA batch annotation with Seurat visualization:

```r
# Step 1: Run CASSIA batch annotation
CASSIA::runCASSIA_batch(
  marker = seurat_obj@misc$findallmarkers,
  output_name = "my_annotation_results",
  model = "openai/gpt-4o-2024-11-20",
  provider = "openrouter",
  tissue = "large intestine",
  species = "human",
  max_workers = 6
)

# Step 2: Integrate with Seurat
seurat_annotated <- add_cassia_to_seurat(
  seurat_obj = seurat_obj,
  cassia_results_path = "my_annotation_results_summary.csv",
  columns_to_include = 2
)

# Step 3: Visualize CASSIA annotations
DimPlot(seurat_annotated, group.by = "CASSIA_combined_celltype", label = TRUE)
DimPlot(seurat_annotated, group.by = "CASSIA_general_celltype", label = TRUE)
DimPlot(seurat_annotated, group.by = "CASSIA_merged_grouping_1", label = TRUE)

# Step 4: Visualize confidence scores
FeaturePlot(seurat_annotated, features = "CASSIA_score", pt.size = 0.5)

# Step 5: Filter by confidence
high_conf_cells <- WhichCells(seurat_annotated, 
                              expression = CASSIA_score > 80)
DimPlot(seurat_annotated, cells = high_conf_cells, 
        group.by = "CASSIA_combined_celltype")
```

**Sources:** [CASSIA_tutorial_final.Rmd](CASSIA_example/CASSIA_tutorial_final.Rmd#L48-L70), [utils.R](CASSIA_R/R/utils.R#L160-L571)

## Advanced Features

### Subcelltype Hierarchies

The function intelligently parses comma-separated subcelltype predictions into separate columns, enabling multi-level analysis:

```r
# If CASSIA output contains: "CD4 T cell, Helper T cell, Th17 cell"
# The function creates:
# CASSIA_sub_celltype_all: "CD4 T cell, Helper T cell, Th17 cell"
# CASSIA_sub_celltype_1: "CD4 T cell" (most likely)
# CASSIA_sub_celltype_2: "Helper T cell" (less likely)
# CASSIA_sub_celltype_3: "Th17 cell" (least likely)

# Use different hierarchy levels for visualization
DimPlot(seurat_annotated, group.by = "CASSIA_sub_celltype_1", label = TRUE)
DimPlot(seurat_annotated, group.by = "CASSIA_sub_celltype_2", label = TRUE)
```

**Sources:** [utils.R](CASSIA_R/R/utils.R#L346-L391)

### Combined Cell Type Column

The function automatically creates a combined column that merges general and subcelltype predictions with a visible separator:

```r
# Format: "General Cell Type :: Sub Cell Type"
# Example: "T cell :: CD4 T cell"

# Access combined annotations
seurat_annotated$CASSIA_combined_celltype

# Use for visualization where both levels are important
DimPlot(seurat_annotated, group.by = "CASSIA_combined_celltype", 
        label = TRUE, repel = TRUE)
```

**Sources:** [utils.R](CASSIA_R/R/utils.R#L438-L455)

## Error Handling and Validation

The function includes comprehensive validation to ensure robust operation:

> [!TIP]
> The function automatically detects and attempts to resolve cluster column name mismatches. If the specified `cassia_cluster_col` is not found, it searches for common alternatives including "Cluster ID", "True Cell Type", "Cluster", "cluster_id", "ClusterID", and "Cluster_ID". This flexibility reduces the need for manual parameter adjustment in most cases.

**Sources:** [utils.R](CASSIA_R/R/utils.R#L193-L220)

### Common Issues and Solutions

| Issue | Cause | Solution |
|-------|-------|----------|
| "Cluster column not found" | Incorrect `cluster_col` parameter | Verify column exists: `colnames(seurat_obj@meta.data)` |
| "Could not find cluster column in CASSIA results" | Incorrect `cassia_cluster_col` parameter | Check CSV structure: `read.csv(path, nrows = 1)` |
| "Could not find matches for these Seurat clusters" | Cluster naming incompatibility | Use `fuzzy_match = TRUE` (default) or normalize names manually |
| "No merged grouping columns found" | CASSIA output doesn't contain merged groupings | Function falls back to `columns_to_include = 2` automatically |

**Sources:** [utils.R](CASSIA_R/R/utils.R#L193-L285), [utils.R](CASSIA_R/R/utils.R#L308-L325)

## Data Validation and Quality Checks

Before integration, the function performs several validation steps:

1. **Package Dependency Check**: Ensures Seurat package is installed
2. **File Existence Verification**: Confirms CASSIA results file exists at specified path
3. **Column Name Validation**: Checks that specified cluster columns exist in both objects
4. **Parameter Validation**: Validates `columns_to_include` parameter accepts only values 1 or 2
5. **Cluster Mapping Verification**: Reports unmatched clusters for manual review

**Sources:** [utils.R](CASSIA_R/R/utils.R#L177-L210)

## Best Practices

### Pre-Integration Preparation

Always verify your data structure before calling the function:

```r
# Check Seurat cluster column
head(seurat_obj@meta.data$seurat_clusters)
unique(seurat_obj@meta.data$seurat_clusters)

# Check CASSIA results structure
cassia_results <- read.csv("CASSIA_results_summary.csv", nrows = 5)
colnames(cassia_results)
head(cassia_results)
```

**Sources:** [utils.R](CASSIA_R/R/utils.R#L193-L220)

### Metadata Column Management

When integrating multiple CASSIA runs, use different prefixes to avoid column conflicts:

```r
# First integration
seurat_obj <- add_cassia_to_seurat(
  seurat_obj,
  cassia_results_path = "CASSIA_run1.csv",
  prefix = "CASSIA_run1_"
)

# Second integration (different model/provider)
seurat_obj <- add_cassia_to_seurat(
  seurat_obj,
  cassia_results_path = "CASSIA_run2.csv",
  prefix = "CASSIA_run2_"
)
```

**Sources:** [add_cassia_to_seurat.Rd](CASSIA_R/man/add_cassia_to_seurat.Rd#L23)

## Output Interpretation

### Understanding Metadata Columns

After integration, you'll find the following columns in your Seurat object's metadata:

**Classification Columns:**
- `CASSIA_general_celltype`: Broad cell type category (e.g., "T cell", "B cell")
- `CASSIA_sub_celltype`: Most likely detailed cell type (e.g., "CD4 T cell")
- `CASSIA_mixed_celltype`: Potential mixed cell populations (e.g., "T cell, NK cell")

**Confidence Columns:**
- `CASSIA_score`: Consensus confidence score (0-100 scale)

**Hierarchy Columns:**
- `CASSIA_merged_grouping_1/2/3`: Hierarchical merged categories
- `CASSIA_combined_celltype`: Combined general :: subcelltype format

**Alternative Predictions:**
- `CASSIA_sub_celltype_1/2/3`: Top three subcelltype predictions with decreasing likelihood

**Sources:** [utils.R](CASSIA_R/R/utils.R#L263-L455)

## Integration with Other CASSIA Features

The Seurat integration naturally complements other CASSIA capabilities:

**Uncertainty Quantification:**
```r
# Run uncertainty quantification first
CASSIA::runCASSIA_batch_n_times(
  n = 5,
  marker = markers,
  output_name = "uncertainty_results",
  # ... other parameters
)

# Then integrate similarity scores
seurat_obj <- add_cassia_to_seurat(
  seurat_obj,
  cassia_results_path = "uncertainty_results_similarity_summary.csv",
  prefix = "CASSIA_uncertainty_"
)
```

**Sources:** [CASSIA_tutorial_final.Rmd](CASSIA_example/CASSIA_tutorial_final.Rmd#L185-L207), [runCASSIA_batch_n_times.Rd](CASSIA_R/man/runCASSIA_batch_n_times.Rd)

## Next Steps

After integrating CASSIA annotations with your Seurat object, you may want to explore:

- **[runCASSIA_pipeline: End-to-End Automated Workflow](11-runcassia_pipeline-end-to-end-automated-workflow)** - For a complete automated annotation workflow
- **[Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics)** - To understand how CASSIA scores are calculated
- **[Uncertainty Quantification with n-Times Runs](17-uncertainty-quantification-with-n-times-runs)** - For robustness validation through repeated annotations
- **[HTML Report Generation and Customization](29-html-report-generation-and-customization)** - To generate detailed reports from your annotation results

**Sources:** [utils.R](CASSIA_R/R/utils.R#L160-L571)