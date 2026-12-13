# Data Formats

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/R/data.R](CASSIA_R/R/data.R)
- [CASSIA_R/R/model_settings.R](CASSIA_R/R/model_settings.R)
- [CASSIA_R/inst/python/CASSIA/__init__.py](CASSIA_R/inst/python/CASSIA/__init__.py)
- [CASSIA_python/CASSIA.egg-info/PKG-INFO](CASSIA_python/CASSIA.egg-info/PKG-INFO)
- [CASSIA_python/CASSIA.egg-info/SOURCES.txt](CASSIA_python/CASSIA.egg-info/SOURCES.txt)
- [CASSIA_python/CASSIA.egg-info/requires.txt](CASSIA_python/CASSIA.egg-info/requires.txt)
- [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py)
- [CASSIA_python/setup.py](CASSIA_python/setup.py)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md)

</details>



This document provides a comprehensive guide to the data formats CASSIA accepts as input and produces as output. Understanding these formats is essential for preparing your marker gene data and interpreting analysis results.

For detailed information on specific aspects:
- For column requirements and format specifications, see [Input Data Formats](#10.1)
- For Ensembl/Entrez ID conversion details, see [Gene ID Conversion](#10.2)
- For complete output file specifications, see [Output Files](#10.3)

## Overview

CASSIA operates as a data transformation pipeline, accepting marker gene data in multiple formats and producing structured annotation results with supporting artifacts. The system automatically detects input formats, performs necessary conversions, and generates standardized outputs regardless of the input source.

```mermaid
graph LR
    subgraph "Input Formats"
        Seurat["Seurat FindAllMarkers<br/>p_val, avg_log2FC, pct.1, pct.2"]
        Scanpy["Scanpy rank_genes_groups<br/>group, names, scores, pvals"]
        Simple["Simplified Format<br/>cluster, marker_genes"]
    end
    
    subgraph "Data Processing"
        Load["loadmarker()<br/>list_available_markers()"]
        Convert["convert_dataframe_gene_ids()<br/>auto_convert_ids"]
        Filter["Filter & Rank<br/>ranking_method<br/>n_genes"]
        Validate["validate_marker_dataframe()"]
    end
    
    subgraph "Output Formats"
        Summary["*_summary.csv<br/>Annotations + Metadata"]
        Convo["*_conversations.json<br/>Complete LLM History"]
        Report["*_report.html<br/>Interactive Visualization"]
        Scored["*_scored.csv<br/>Quality Scores"]
        Merged["*_merged.csv<br/>Hierarchical Groups"]
    end
    
    Seurat --> Load
    Scanpy --> Load
    Simple --> Load
    
    Load --> Convert
    Convert --> Filter
    Filter --> Validate
    
    Validate --> Summary
    Validate --> Convo
    Validate --> Report
    Summary --> Scored
    Scored --> Merged
```

**Sources:** [CASSIA_python/CASSIA/core/marker_utils.py](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:26-64]()

## Input Format Support

CASSIA accepts three primary input formats, each designed for different single-cell analysis workflows. The system automatically detects the format based on column names and structure.

### Format Comparison Table

| Format | Source | Recommended For | Key Columns | Auto-Detection Column |
|--------|--------|-----------------|-------------|----------------------|
| **Seurat** | `FindAllMarkers()` | R/Seurat workflows | `p_val`, `avg_log2FC`, `pct.1`, `pct.2`, `p_val_adj`, `cluster`, `gene` | `avg_log2FC` |
| **Scanpy** | `rank_genes_groups()` | Python/Scanpy workflows | `group`, `names`, `scores`, `pvals`, `pvals_adj`, `logfoldchanges` | `logfoldchanges` |
| **Simplified** | Custom | Pre-processed markers | `cluster`, `marker_genes` | `marker_genes` |

### Input Format Detection Diagram

```mermaid
flowchart TD
    Input["Input DataFrame"]
    
    Input --> CheckSimple{"Has 'marker_genes'<br/>column?"}
    CheckSimple -->|Yes| Simplified["Simplified Format<br/>Split comma-separated genes"]
    CheckSimple -->|No| CheckScanpy{"Has 'logfoldchanges'<br/>or 'group' column?"}
    
    CheckScanpy -->|Yes| Scanpy["Scanpy Format<br/>Rename: group→cluster<br/>names→gene"]
    CheckScanpy -->|No| CheckSeurat{"Has 'avg_log2FC'<br/>or 'cluster' column?"}
    
    CheckSeurat -->|Yes| Seurat["Seurat Format<br/>Use as-is"]
    CheckSeurat -->|No| Error["Error: Unrecognized format"]
    
    Simplified --> GeneID["Gene ID Conversion<br/>convert_dataframe_gene_ids()"]
    Scanpy --> GeneID
    Seurat --> GeneID
    
    GeneID --> Rank["Ranking & Filtering<br/>ranking_method parameter<br/>n_genes parameter"]
    
    Rank --> Validated["Validated Marker Data<br/>Ready for analysis"]
```

**Sources:** [CASSIA_python/CASSIA/core/marker_utils.py](), [CASSIA_python/CASSIA/core/validation.py:validate_marker_dataframe]()

## Gene Identifier Handling

CASSIA automatically handles gene identifier conversion, supporting Ensembl IDs, Entrez IDs, and gene symbols. The conversion system uses the `mygene` library to map non-standard identifiers to human-readable gene symbols.

### Supported Identifier Types

| Type | Example | Auto-Converted | Requires `mygene` |
|------|---------|----------------|-------------------|
| **Gene Symbol** | `CD79A`, `MS4A1` | No (native format) | No |
| **Ensembl ID** | `ENSG00000105369` | Yes | Yes |
| **Entrez ID** | `974`, `931` | Yes | Yes |

The `auto_convert_ids` parameter (default: `True`) controls whether automatic conversion is performed. When enabled, CASSIA detects non-symbol identifiers and converts them transparently.

**Sources:** [CASSIA_python/CASSIA/core/gene_id_converter.py:1-103](), [CASSIA_python/CASSIA/__init__.py:99-103]()

## Output File Structure

CASSIA generates a standardized set of output files organized by analysis workflow. The core outputs include summary tables, conversation logs, and interactive reports.

### Core Output Files Diagram

```mermaid
graph TB
    subgraph "Analysis Workflows"
        Single["runCASSIA<br/>Single cluster"]
        Batch["runCASSIA_batch<br/>Multiple clusters"]
        Pipeline["runCASSIA_pipeline<br/>Full workflow"]
    end
    
    subgraph "Primary Outputs"
        Summary["*_summary.csv<br/>Main Results Table"]
        Conversations["*_conversations.json<br/>LLM Dialogue Log"]
        Report["*_report.html<br/>Interactive Report"]
    end
    
    subgraph "Pipeline Outputs"
        Scored["*_scored.csv<br/>Quality Scores (0-100)"]
        Merged["*_merged.csv<br/>Hierarchical Categories"]
        Final["*_FINAL_RESULTS.csv<br/>Combined Results"]
    end
    
    subgraph "Optional Agent Outputs"
        Boost["*_boosted_report.html<br/>Annotation Boost Results"]
        UQ["*_uq_report.html<br/>Uncertainty Quantification"]
        Subcluster["*_subcluster_report.html<br/>Sub-population Analysis"]
    end
    
    Single --> Summary
    Single --> Conversations
    Single --> Report
    
    Batch --> Summary
    Batch --> Conversations
    Batch --> Report
    
    Pipeline --> Summary
    Pipeline --> Conversations
    Pipeline --> Report
    Pipeline --> Scored
    Pipeline --> Merged
    Pipeline --> Final
    
    Summary -.optional.-> Boost
    Summary -.optional.-> UQ
    Summary -.optional.-> Subcluster
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:148-156](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:64-96]()

## Column Name Mapping

CASSIA performs automatic column name detection and mapping to handle variations across different analysis tools. The following table shows the internal standardization:

| Standard Name | Seurat Column | Scanpy Column | Simplified Column | Purpose |
|---------------|---------------|---------------|-------------------|---------|
| `cluster` | `cluster` | `group` | `cluster` | Cluster identifier |
| `gene` | `gene` | `names` | Extracted from `marker_genes` | Gene symbol |
| `avg_log2FC` | `avg_log2FC` | `logfoldchanges` | N/A | Log2 fold change |
| `p_val_adj` | `p_val_adj` | `pvals_adj` | N/A | Adjusted p-value |
| `pct.1` | `pct.1` | N/A | N/A | Expression % in cluster |
| `pct.2` | `pct.2` | N/A | N/A | Expression % in other clusters |

The mapping is performed by functions in `marker_utils.py` and validated by `validate_marker_dataframe()`.

**Sources:** [CASSIA_python/CASSIA/core/marker_utils.py](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:28-64]()

## Data Loading Functions

### Built-in Example Data

CASSIA provides built-in example datasets for testing and learning:

```python
# Python
import CASSIA

# Load example markers (unprocessed format)
markers = CASSIA.loadmarker(marker_type="unprocessed")

# Load processed markers
markers = CASSIA.loadmarker(marker_type="processed")

# List available datasets
datasets = CASSIA.list_available_markers()
```

```R
# R
library(CASSIA)

# Load example markers
markers <- loadExampleMarkers(processed = FALSE)

# Load built-in markers
markers <- loadBuiltinMarkers(marker_type = "unprocessed")

# List available markers
available <- listAvailableMarkers()
```

**Sources:** [CASSIA_python/CASSIA/core/marker_utils.py:42](), [CASSIA_R/R/data.R:1-107](), [CASSIA_python/CASSIA/__init__.py:42]()

## Ranking and Filtering

Marker genes are ranked and filtered before being passed to the annotation agents. The `ranking_method` parameter controls the ranking strategy:

| Method | Column Used | Sort Order | Use Case |
|--------|-------------|------------|----------|
| `avg_log2FC` | `avg_log2FC` | Descending | Default, emphasizes magnitude |
| `p_val_adj` | `p_val_adj` | Ascending | Emphasizes statistical significance |
| `pct_diff` | `pct.1 - pct.2` | Descending | Emphasizes specificity |
| `Score` | `Score` (custom) | Descending | Custom ranking metric |

Default filtering criteria:
- Adjusted p-value < 0.05
- avg_log2FC > 0.25
- Minimum percentage expression > 0.1

The `n_genes` parameter (default: 50) specifies how many top-ranked genes per cluster are retained.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:124-136]()

## Summary CSV Structure

The primary output file (`*_summary.csv`) contains the following columns:

| Column | Type | Description |
|--------|------|-------------|
| `Cluster` | String/Integer | Cluster identifier |
| `Predicted General Cell Type` | String | Broad cell type category |
| `Predicted Detailed Cell Type` | String | Specific cell type prediction |
| `Possible Mixed Cell Types` | String | Indication of potential heterogeneity |
| `Marker List` | String | Comma-separated marker genes used |
| `Iterations` | Integer | Number of refinement iterations |
| `Model` | String | LLM model used for annotation |
| `Provider` | String | API provider (openai, anthropic, openrouter) |
| `Tissue` | String | Tissue context provided |
| `Species` | String | Species context provided |

When using `runCASSIA_score_batch()`, an additional `Quality Score` column (0-100) is added.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:148-156]()

## Conversation JSON Format

The `*_conversations.json` file stores the complete LLM conversation history for each cluster. This enables debugging, reproducibility, and understanding of the annotation reasoning process.

```mermaid
graph TD
    ConvoFile["*_conversations.json"]
    
    ConvoFile --> ClusterArray["Array of cluster objects"]
    
    ClusterArray --> ClusterObj["Cluster Object"]
    
    ClusterObj --> ClusterID["cluster: identifier"]
    ClusterObj --> Markers["markers: gene list"]
    ClusterObj --> Messages["messages: conversation array"]
    
    Messages --> Msg1["Message 1<br/>role: 'system'<br/>content: system prompt"]
    Messages --> Msg2["Message 2<br/>role: 'user'<br/>content: marker data"]
    Messages --> Msg3["Message 3<br/>role: 'assistant'<br/>content: annotation"]
    Messages --> Msg4["Message N<br/>role: 'user/assistant'<br/>content: validation/refinement"]
    
    ClusterObj --> Result["result: final annotation"]
    ClusterObj --> Metadata["metadata: model, provider, tissue, species"]
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:148-156]()

## Integration with Analysis Objects

### Seurat Integration (R)

The `add_cassia_to_seurat()` function integrates CASSIA results back into Seurat objects:

```R
seurat_obj <- add_cassia_to_seurat(
    seurat_obj = seurat_obj,
    cassia_results_path = "my_annotation_summary.csv",
    cluster_col = "seurat_clusters",
    cassia_cluster_col = "Cluster"
)
```

This adds columns: `Cluster ID`, `Predicted General Cell Type`, `Predicted Detailed Cell Type`, `Possible Mixed Cell Types`, `Marker List`, and metadata columns.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:153-173]()

### AnnData Integration (Python)

The `add_cassia_to_anndata()` function integrates results into Scanpy AnnData objects:

```python
adata = CASSIA.add_cassia_to_anndata(
    adata=adata,
    cassia_results_path="my_annotation_summary.csv",
    cluster_col="leiden",
    cassia_cluster_col="Cluster"
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:284-289](), [CASSIA_python/CASSIA/core/anndata_utils.py]()

## Data Validation

CASSIA performs comprehensive validation on input data through `validate_marker_dataframe()`:

```mermaid
flowchart TD
    Input["Input DataFrame"]
    
    Input --> CheckType{"DataFrame or<br/>file path?"}
    CheckType -->|Path| Load["Load from CSV"]
    CheckType -->|DataFrame| Direct["Use directly"]
    
    Load --> Validate
    Direct --> Validate
    
    Validate["validate_marker_dataframe()"]
    
    Validate --> Check1["Check required columns present"]
    Validate --> Check2["Check data types correct"]
    Validate --> Check3["Check for empty values"]
    Validate --> Check4["Check numeric ranges valid"]
    
    Check1 --> Err1["MarkerValidationError:<br/>Missing required columns"]
    Check2 --> Err2["MarkerValidationError:<br/>Invalid data types"]
    Check3 --> Err3["MarkerValidationError:<br/>Empty or null values"]
    Check4 --> Err4["MarkerValidationError:<br/>Out of range values"]
    
    Check1 --> Pass["Validation Passed"]
    Check2 --> Pass
    Check3 --> Pass
    Check4 --> Pass
    
    Pass --> Processed["Validated & Normalized<br/>DataFrame"]
```

**Sources:** [CASSIA_python/CASSIA/core/validation.py:validate_marker_dataframe](), [CASSIA_python/CASSIA/core/exceptions.py:69-78]()

## File Naming Conventions

CASSIA uses consistent naming conventions across all output files:

| Pattern | Example | Description |
|---------|---------|-------------|
| `{output_name}_summary.csv` | `pbmc_summary.csv` | Main annotation results |
| `{output_name}_conversations.json` | `pbmc_conversations.json` | Conversation history |
| `{output_name}_report.html` | `pbmc_report.html` | Interactive report |
| `{output_name}_scored.csv` | `pbmc_scored.csv` | Results with quality scores |
| `{output_name}_merged.csv` | `pbmc_merged.csv` | Merged hierarchical annotations |
| `{output_name}_FINAL_RESULTS.csv` | `pbmc_FINAL_RESULTS.csv` | Combined final output (pipeline) |
| `{output_name}_{cluster}_boosted_report.html` | `pbmc_0_boosted_report.html` | Annotation boost for specific cluster |

Pipeline mode creates an organized folder structure:
```
CASSIA_Pipeline_{tissue}_{species}_{timestamp}/
├── 01_annotation_report/
├── 02_annotation_boost/
└── 03_csv_files/
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:64-96]()

## Data Type Requirements

| Column | Python Type | R Type | Constraints |
|--------|-------------|--------|-------------|
| `cluster` | `str` or `int` | `character` or `integer` | Must be unique identifier |
| `gene` | `str` | `character` | Gene symbol or ID |
| `avg_log2FC` | `float` | `numeric` | Typically > 0.25 |
| `p_val` | `float` | `numeric` | Range: [0, 1] |
| `p_val_adj` | `float` | `numeric` | Range: [0, 1] |
| `pct.1` | `float` | `numeric` | Range: [0, 1] |
| `pct.2` | `float` | `numeric` | Range: [0, 1] |
| `marker_genes` | `str` | `character` | Comma-separated list |

**Sources:** [CASSIA_python/CASSIA/core/validation.py](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:28-64]()

---