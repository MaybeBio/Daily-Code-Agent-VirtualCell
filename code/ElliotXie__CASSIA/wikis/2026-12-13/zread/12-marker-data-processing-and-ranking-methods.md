

This page explains how CASSIA processes and ranks marker gene data from different single-cell analysis platforms. CASSIA provides flexible marker extraction, ranking, and formatting capabilities that support multiple differential expression result formats, enabling seamless integration with both Seurat (R) and Scanpy (Python) workflows.

## Supported Marker Data Formats

CASSIA automatically detects and processes three primary marker data formats, eliminating the need for manual data transformation.

```mermaid
flowchart LR
    A[Input Marker Data] --> B{Format Detection}
    B --> C[Seurat Format]
    B --> D[Scanpy Structured Array]
    B --> E[Scanpy DataFrame<br/>sc.get.rank_genes_groups_df]
    B --> F[Pre-processed<br/>Cell Type + Markers]
    
    C --> G[Apply Filters & Ranking]
    D --> G
    E --> G
    F --> H[Use Directly]
    
    G --> I[Output: Cluster + Markers]
    H --> I
    
    style G fill:#e1f5ff
    style I fill:#c8e6c9
```

### Format Detection Logic

CASSIA's `get_top_markers()` function uses intelligent format detection to determine the input structure [marker_utils.py](/CASSIA_python/CASSIA/core/marker_utils.py#L80-L110):

- **Scanpy DataFrame**: Detected when columns include `group`, `names`, `logfoldchanges`, `pvals`, `pvals_adj` (output from `sc.get.rank_genes_groups_df()`)
- **Seurat Format**: Detected when columns include `cluster` and `gene` 
- **Scanpy Structured Array**: Detected when data has a structured array with `dtype.names` containing cluster identifiers
- **Pre-processed Data**: Detected for DataFrames with exactly 2 columns or containing comma-separated marker lists [tools_function.py](/CASSIA_python/CASSIA/engine/tools_function.py#L630-L654)

> [!TIP]
> The format detection is automatic when `format_type=None`. However, you can explicitly specify `format_type='seurat'`, `format_type='scanpy'`, or `format_type='scanpy_df'` if you want to override auto-detection.

## Ranking Methods and Metrics

CASSIA provides four ranking methods to prioritize marker genes based on different statistical criteria. Each method has a default sort direction optimized for identifying the most biologically relevant markers.

| Ranking Method | Description | Default Direction | When to Use |
|----------------|-------------|------------------|-------------|
| `avg_log2FC` | Average log2 fold change | Descending (higher is better) | Primary ranking for identifying upregulated markers |
| `p_val_adj` | Adjusted p-value (FDR) | Ascending (lower is better) | When statistical significance is the priority |
| `pct_diff` | Difference in expression percentage (pct.1 - pct.2) | Descending (higher is better) | When specificity of expression matters most |
| `Score` | Scanpy gene scores or custom scores | Descending (higher is better) | When using Scanpy's ranking metric or custom scoring |

The default sort directions are defined in `_get_sort_direction()` [marker_utils.py](/CASSIA_python/CASSIA/core/marker_utils.py#L71-L82). You can override these defaults by setting `ascending=True` or `ascending=False` explicitly.

## Filtering Criteria and Quality Control

Before applying ranking methods, CASSIA applies consistent filtering thresholds across all formats to ensure high-quality marker selection.

### Standard Filtering Thresholds

CASSIA applies the following filters by default to all marker data formats [marker_utils.py](/CASSIA_python/CASSIA/core/marker_utils.py#L140-L147):

- **Adjusted p-value**: `p_val_adj < 0.05` (statistical significance)
- **Log2 fold change**: `avg_log2FC > 0.25` (minimum upregulation)
- **Expression percentage**: `pct.1 >= 0.1` (expressed in ≥10% of cluster cells) OR `pct.2 >= 0.1`

These thresholds ensure that markers pass basic quality controls before being ranked and submitted to the LLM for annotation.

### Handling Edge Cases

CASSIA includes robust error handling for common data quality issues:

- **Infinity values**: Replaces `inf` with the maximum finite value and `-inf` with the minimum finite value in `avg_log2FC` columns [marker_utils.py](/CASSIA_python/CASSIA/core/marker_utils.py#L133-L141)
- **NaN values**: Places NaN values at the end of sorted results with a warning message [marker_utils.py](/CASSIA_python/CASSIA/core/marker_utils.py#L323-L327)
- **Missing columns**: Provides helpful error messages suggesting alternative column names [marker_utils.py](/CASSIA_python/CASSIA/core/marker_utils.py#L33-L46)

## Scanpy Integration: PCT Calculation Enhancement

Scanpy's differential expression results do not include percentage-of-cells-expressing (`pct.1`, `pct.2`) values by default. CASSIA provides the `enhance_scanpy_markers()` function to calculate these values and make Scanpy data compatible with CASSIA's AnnotationBoost agent.

### How PCT Values are Calculated

The `_calculate_pct_expressing()` function computes two percentages [anndata_utils.py](/CASSIA_python/CASSIA/core/anndata_utils.py#L483-L549):

- **pct.1**: Fraction of cells **within** the cluster expressing the gene
- **pct.2**: Fraction of cells **outside** the cluster expressing the gene

These calculations support sparse matrices and use a configurable `min_expression` threshold (default: 0.0) to determine if a cell "expresses" a gene.

### Enhancing Scanpy Results

```python
import scanpy as sc
from CASSIA import enhance_scanpy_markers

# Standard Scanpy workflow
adata = sc.read_h5ad("pbmc3k.h5ad")
sc.tl.rank_genes_groups(adata, 'leiden', method='wilcoxon')

# Enhance with PCT values for CASSIA compatibility
markers_df = enhance_scanpy_markers(
    adata, 
    n_genes=50,          # Number of top genes per cluster
    min_expression=0.0,  # Expression threshold
    include_stats=True    # Include logFC, p-values, scores
)

# Output columns: cluster, gene, pct.1, pct.2, avg_log2FC, p_val_adj, scores
```

The enhanced output includes both PCT values and standard statistics, making it fully compatible with `runCASSIA_batch()` and the AnnotationBoost agent [anndata_utils.py](/CASSIA_python/CASSIA/core/anndata_utils.py#L550-L625).

## Using get_top_markers() for Marker Extraction

The `get_top_markers()` function is the core utility for extracting and ranking marker genes. It accepts data from multiple sources and returns a standardized format.

### Function Signature

```python
get_top_markers(
    df,                          # Input DataFrame or dictionary
    n_genes=10,                  # Number of top genes per cluster
    format_type=None,            # 'seurat', 'scanpy', 'scanpy_df', or None (auto-detect)
    ranking_method="avg_log2FC",  # Ranking method
    ascending=None               # Sort direction (None = use method default)
)
```

### Output Format

The function returns a DataFrame with two columns:

| Column | Description |
|--------|-------------|
| `cluster` | Cluster identifier (string) |
| `markers` | Comma-separated list of top marker genes, sorted by ranking method |

This format is the expected input for `runCASSIA_batch()`'s `marker` parameter.

### Example: Extracting Top 20 Markers by p-value

```python
from CASSIA.core.marker_utils import get_top_markers

# Extract top 20 markers by statistical significance
top_markers = get_top_markers(
    df=your_seurat_markers,
    n_genes=20,
    ranking_method="p_val_adj",  # Lower p-value is better
    ascending=True               # Sort ascending (lower p-values first)
)

# Output example:
#   cluster                          markers
# 0       0  CD3D,CD3E,CD8A,IL7R,LTB...
# 1       1  CD14,LYZ,S100A8,S100A9...
```

## Integration with runCASSIA_batch

The `runCASSIA_batch()` function seamlessly integrates marker processing into the annotation workflow through its `ranking_method` parameter [tools_function.py](/CASSIA_python/CASSIA/engine/tools_function.py#L508).

### Automatic Data Detection

`runCASSIA_batch()` automatically detects whether input data is pre-processed or needs extraction [tools_function.py](/CASSIA_python/CASSIA/engine/tools_function.py#L630-L654):

- **Pre-processed data**: Used directly if it has 2 columns or contains comma-separated marker lists
- **Raw differential expression results**: Automatically processed with `get_top_markers()` using specified parameters

### Example: Batch Processing with Custom Ranking

```python
from CASSIA import runCASSIA_batch

results = runCASSIA_batch(
    marker="path/to/differential_expression.csv",  # Raw DE results
    n_genes=30,
    ranking_method="pct_diff",  # Prioritize marker specificity
    ascending=None,             # Use default (descending)
    tissue="lung",
    species="human"
)
```

## Built-in Marker Datasets

CASSIA includes example marker datasets for testing and learning purposes. These can be loaded using the Python API or R interface.

### Python Interface

```python
from CASSIA.core.marker_utils import loadmarker, list_available_markers

# List available datasets
available = list_available_markers()
print(available)  # ['processed', 'unprocessed', 'subcluster_results']

# Load processed marker data
markers = loadmarker(marker_type="processed")
```

### R Interface

```r
# Load example data
markers <- loadExampleMarkers(processed = TRUE)

# List available built-in markers
available <- listAvailableMarkers()
print(available)

# Load specific marker type
custom_markers <- loadBuiltinMarkers("subcluster_results")
```

The built-in datasets include [data.R](/CASSIA_R/R/data.R#L7-L108):
- **processed**: Pre-processed marker data ready for annotation
- **unprocessed**: Raw differential expression results for testing extraction
- **subcluster_results**: Results from subclustering analysis

## Marker String Parsing

CASSIA's `split_markers()` function handles various separator formats when parsing marker strings [marker_utils.py](/CASSIA_python/CASSIA/core/marker_utils.py#L13-L31):

Supported separator patterns:
- Comma with space: `"CD3D, CD3E, CD8A"`
- Comma only: `"CD3D,CD3E,CD8A"`
- Space-separated: `"CD3D CD3E CD8A"`

This flexibility ensures compatibility with marker data exported from different tools.

## Advanced Features

### Gene ID Conversion

CASSIA can automatically convert Ensembl and Entrez gene IDs to gene symbols using the `mygene` package [tools_function.py](/CASSIA_python/CASSIA/engine/tools_function.py#L519):

```python
runCASSIA_batch(
    marker="markers.csv",
    auto_convert_ids=True,  # Convert ENSG/Entrez IDs to symbols
    species="human"
)
```

This conversion occurs after marker extraction and before LLM annotation, ensuring the LLM receives recognizable gene symbols.

### PCT Diff Ranking for Scanpy Data

When using `pct_diff` ranking with Scanpy data that lacks PCT columns, CASSIA automatically falls back to `avg_log2FC` with a warning [marker_utils.py](/CASSIA_python/CASSIA/core/marker_utils.py#L160-L163). This ensures graceful degradation when required statistics are unavailable.

## Next Steps

For practical applications of marker processing:

- **Batch Annotation**: Learn how `runCASSIA_batch()` uses these marker processing features in [runCASSIA_batch: Parallel Cluster Annotation](10-runcassia_batch-parallel-cluster-annotation)
- **Deep Analysis**: Explore how AnnotationBoost uses pct.1/pct.2 values for iterative refinement in [AnnotationBoost: Iterative Deep Analysis](19-annotationboost-iterative-deep-analysis)
- **Scanpy Integration**: See complete Scanpy workflows in [Seurat Integration with add_cassia_to_seurat](30-seurat-integration-with-add_cassia_to_seurat) for R/Scanpy equivalence

For marker data quality assessment, refer to [Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics) to understand how marker quality impacts annotation confidence.