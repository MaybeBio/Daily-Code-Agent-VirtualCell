# Input Data Formats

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
- [Test/156_input_validation/test_ensembl_markers.csv](Test/156_input_validation/test_ensembl_markers.csv)
- [Test/156_input_validation/test_entrez_markers.csv](Test/156_input_validation/test_entrez_markers.csv)
- [Test/156_input_validation/test_symbol_markers.csv](Test/156_input_validation/test_symbol_markers.csv)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md)
- [docs/cassia_javascript/cassia-web/app/layout.tsx](docs/cassia_javascript/cassia-web/app/layout.tsx)
- [docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts](docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts)

</details>



## Purpose and Scope

This document details the three input data formats that CASSIA accepts for cell type annotation: **Seurat FindAllMarkers output**, **Scanpy rank_genes_groups output**, and **simplified two-column format**. Each format has specific column requirements and naming conventions that CASSIA uses to automatically detect and process marker gene data.

For information about automatic gene ID conversion (Ensembl/Entrez to symbols), see [Gene ID Conversion](#10.2). For details on output file formats, see [Output Files](#10.3).

---

## Supported Input Formats Overview

CASSIA's input system is designed to work seamlessly with standard single-cell RNA-seq analysis workflows. The system automatically detects the input format based on column names and applies appropriate preprocessing.

### Input Format Detection Flow

```mermaid
flowchart TD
    Input["DataFrame or CSV file path"] --> LoadData["Load data into pandas DataFrame"]
    LoadData --> DetectFormat{"Detect format by<br/>column names"}
    
    DetectFormat -->|"Has 'gene' + 'cluster'<br/>+ DE stats columns"| Seurat["Seurat FindAllMarkers Format"]
    DetectFormat -->|"Has 'names' + 'group'<br/>+ 'scores' columns"| Scanpy["Scanpy rank_genes_groups Format"]
    DetectFormat -->|"Has 'cluster' +<br/>'marker_genes' columns"| Simplified["Simplified Two-Column Format"]
    
    Seurat --> ValidateGenes["Validate gene column"]
    Scanpy --> ValidateGenes
    Simplified --> ValidateGenes
    
    ValidateGenes --> CheckIDs{"Gene ID type?"}
    
    CheckIDs -->|"Gene symbols"| Ready["Ready for processing"]
    CheckIDs -->|"Ensembl IDs<br/>(ENSG...)"| Convert["Auto-convert if<br/>auto_convert_ids=True"]
    CheckIDs -->|"Entrez IDs<br/>(numeric)"| Convert
    
    Convert --> Ready
    
    Ready --> Filter["Apply filtering criteria:<br/>• p_val_adj < 0.05<br/>• avg_log2FC > 0.25<br/>• pct.1 > 0.1"]
    Filter --> Rank["Rank by specified method:<br/>• avg_log2FC (default)<br/>• p_val_adj<br/>• pct_diff<br/>• Score"]
    Rank --> Select["Select top N genes<br/>per cluster"]
    Select --> Output["Processed marker data"]
```

**Sources:** [CASSIA_python/CASSIA/core/marker_utils.py](), [CASSIA_python/CASSIA/core/validation.py](), [CASSIA_python/CASSIA/core/gene_id_converter.py](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:28-65]()

---

## Format 1: Seurat FindAllMarkers Output

The **Seurat format** is the standard output from the `FindAllMarkers()` function in the Seurat R package. This is the recommended format for R users and is commonly used in the single-cell community.

### Column Specifications

| Column Name | Type | Required | Description |
|------------|------|----------|-------------|
| `gene` | string | **Yes** | Gene symbol, Ensembl ID, or Entrez ID |
| `cluster` | string/int | **Yes** | Cluster identifier (can be numeric or string) |
| `p_val` | float | **Yes** | Raw p-value from differential expression test |
| `avg_log2FC` | float | **Yes** | Average log2 fold-change (positive values indicate upregulation) |
| `pct.1` | float | **Yes** | Percentage of cells expressing gene in cluster |
| `pct.2` | float | **Yes** | Percentage of cells expressing gene in other clusters |
| `p_val_adj` | float | **Yes** | Adjusted p-value (Bonferroni or similar correction) |

### Example Data

```csv
p_val,avg_log2FC,pct.1,pct.2,p_val_adj,cluster,gene
0,3.02,0.973,0.152,0,0,CD79A
0,2.74,0.938,0.125,0,0,MS4A1
0,2.54,0.935,0.138,0,0,CD79B
0,1.89,0.812,0.089,0,1,IL7R
0,1.76,0.756,0.112,0,1,CCR7
```

### Format Detection Logic

The system identifies Seurat format by checking for the presence of:
- Required columns: `gene`, `cluster`
- At least one differential expression statistic column: `p_val`, `avg_log2FC`, `pct.1`, `pct.2`, or `p_val_adj`

### Column Aliases

CASSIA recognizes common variations in column naming:

| Standard Name | Accepted Aliases |
|--------------|------------------|
| `cluster` | `celltype`, `cell_type`, `group` |
| `gene` | `genes`, `gene_name`, `feature` |
| `p_val_adj` | `p.adjust`, `padj`, `adj_p_val` |

**Sources:** [CASSIA_python/CASSIA/core/marker_utils.py:42-100](), [CASSIA_python/CASSIA/core/validation.py:150-200](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:32-42](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:32-42]()

---

## Format 2: Scanpy rank_genes_groups Output

The **Scanpy format** is the output from `sc.tl.rank_genes_groups()` in the Scanpy Python package, typically exported using `sc.get.rank_genes_groups_df()`. This is the recommended format for Python users working with AnnData objects.

### Column Specifications

| Column Name | Type | Required | Description |
|------------|------|----------|-------------|
| `names` | string | **Yes** | Gene symbol, Ensembl ID, or Entrez ID |
| `group` | string/int | **Yes** | Cluster/group identifier |
| `scores` | float | **Yes** | Statistical score from ranking test |
| `pvals` | float | Yes | Raw p-values |
| `pvals_adj` | float | Yes | Adjusted p-values |
| `logfoldchanges` | float | Yes | Log fold-changes |

### Example Data

```csv
group,names,scores,pvals,pvals_adj,logfoldchanges
0,CD79A,28.53,0,0,3.02
0,MS4A1,25.41,0,0,2.74
0,CD79B,24.89,0,0,2.54
1,IL7R,22.15,0,0,1.89
1,CCR7,20.87,0,0,1.76
```

### Format Detection Logic

The system identifies Scanpy format by checking for:
- Required columns: `names`, `group`
- At least one of: `scores`, `pvals`, `logfoldchanges`

### Internal Column Mapping

When Scanpy format is detected, CASSIA internally maps columns to the standard Seurat-like schema:

```mermaid
flowchart LR
    subgraph Scanpy["Scanpy Format"]
        names["names"]
        group["group"]
        scores["scores"]
        pvals["pvals"]
        pvals_adj["pvals_adj"]
        logfoldchanges["logfoldchanges"]
    end
    
    subgraph Internal["Internal Processing Schema"]
        gene["gene"]
        cluster["cluster"]
        Score["Score"]
        p_val["p_val"]
        p_val_adj["p_val_adj"]
        avg_log2FC["avg_log2FC"]
    end
    
    names --> gene
    group --> cluster
    scores --> Score
    pvals --> p_val
    pvals_adj --> p_val_adj
    logfoldchanges --> avg_log2FC
```

**Sources:** [CASSIA_python/CASSIA/core/marker_utils.py:100-150](), [CASSIA_python/CASSIA/core/anndata_utils.py:1-50](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:44-54](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md:44-54]()

---

## Format 3: Simplified Two-Column Format

The **simplified format** is a minimal format that only requires cluster identifiers and a comma-separated list of marker genes. This format is useful when you already have curated marker gene lists or want to bypass differential expression statistics.

### Column Specifications

| Column Name | Type | Required | Description |
|------------|------|----------|-------------|
| `cluster` | string/int | **Yes** | Cluster identifier |
| `marker_genes` | string | **Yes** | Comma-separated list of gene symbols |

### Example Data

```csv
cluster,marker_genes
0,CD79A,MS4A1,CD79B,HLA-DRA,TCL1A
1,IL7R,CCR7,LEF1,TCF7,FHIT,MAL
2,CD8A,CD8B,GZMK,CCL5,NKG7
```

### Format Detection Logic

The system identifies simplified format by checking for:
- Exactly two columns (or a few more)
- Column names containing `cluster` and `marker` (or similar variants)
- String values in the marker column containing commas

### Internal Expansion

When simplified format is detected, CASSIA expands the comma-separated genes into individual rows:

```mermaid
flowchart LR
    subgraph Input["Input: Simplified Format"]
        row1["cluster=0<br/>markers='CD79A,MS4A1,CD79B'"]
    end
    
    subgraph Expansion["Expansion Process"]
        split["Split on comma"]
    end
    
    subgraph Output["Output: Expanded Format"]
        r1["cluster=0, gene='CD79A'"]
        r2["cluster=0, gene='MS4A1'"]
        r3["cluster=0, gene='CD79B'"]
    end
    
    row1 --> split
    split --> r1
    split --> r2
    split --> r3
```

**Sources:** [CASSIA_python/CASSIA/core/marker_utils.py:150-200](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:56-64](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:56-64]()

---

## Gene Identifier Types

CASSIA supports three types of gene identifiers and can automatically convert between them when the `mygene` package is available.

### Supported Gene ID Types

| ID Type | Format | Example | Detection Pattern |
|---------|--------|---------|-------------------|
| **Gene Symbol** | Human-readable name | `CD79A`, `MS4A1`, `IL7R` | Alphabetic characters, may contain numbers |
| **Ensembl ID** | ENSG prefix + numeric | `ENSG00000167286` | Starts with `ENSG` followed by digits |
| **Entrez ID** | Numeric only | `930`, `931`, `973` | Pure numeric values |

### Gene ID Detection and Conversion

```mermaid
flowchart TD
    Start["Gene column loaded"] --> Sample["Sample first 10 genes"]
    Sample --> CheckSymbol{"Match gene symbol<br/>pattern?"}
    
    CheckSymbol -->|"Yes: alphabetic with<br/>optional numbers"| IsSymbol["Gene symbols detected<br/>No conversion needed"]
    CheckSymbol -->|"No"| CheckEnsembl{"Match ENSG pattern?"}
    
    CheckEnsembl -->|"Yes: starts with ENSG"| IsEnsembl["Ensembl IDs detected"]
    CheckEnsembl -->|"No"| CheckEntrez{"All numeric?"}
    
    CheckEntrez -->|"Yes"| IsEntrez["Entrez IDs detected"]
    CheckEntrez -->|"No"| Mixed["Mixed or unknown format<br/>Warn user"]
    
    IsEnsembl --> AutoConvert{"auto_convert_ids<br/>parameter?"}
    IsEntrez --> AutoConvert
    
    AutoConvert -->|"True (default)"| CheckMygene{"mygene package<br/>available?"}
    AutoConvert -->|"False"| SkipConversion["Skip conversion<br/>Use as-is"]
    
    CheckMygene -->|"Yes"| ConvertToSymbol["convert_gene_ids()<br/>Query mygene API"]
    CheckMygene -->|"No"| WarnMygene["Warn: Install mygene<br/>for auto-conversion"]
    
    ConvertToSymbol --> IsSymbol
    WarnMygene --> SkipConversion
    
    IsSymbol --> Ready["Gene symbols ready"]
    SkipConversion --> Ready
```

**Sources:** [CASSIA_python/CASSIA/core/gene_id_converter.py:1-150](), [Test/156_input_validation/test_ensembl_markers.csv:1-27](), [Test/156_input_validation/test_entrez_markers.csv:1-27](), [Test/156_input_validation/test_symbol_markers.csv:1-27]()

---

## Column Detection and Parameter Overrides

CASSIA automatically detects column names using a flexible matching system, but users can override the detection with explicit parameters.

### Automatic Column Detection Hierarchy

```mermaid
flowchart TD
    Start["DataFrame loaded"] --> DetectCluster["Detect cluster column"]
    
    DetectCluster --> CheckParam1{"celltype_column<br/>parameter set?"}
    CheckParam1 -->|"Yes"| UseParam1["Use specified<br/>column name"]
    CheckParam1 -->|"No"| SearchCluster["Search for:<br/>'cluster', 'celltype',<br/>'cell_type', 'group'"]
    
    UseParam1 --> DetectGene["Detect gene column"]
    SearchCluster --> DetectGene
    
    DetectGene --> CheckParam2{"gene_column_name<br/>parameter set?"}
    CheckParam2 -->|"Yes"| UseParam2["Use specified<br/>column name"]
    CheckParam2 -->|"No"| SearchGene["Search for:<br/>'gene', 'genes',<br/>'names', 'feature'"]
    
    UseParam2 --> ValidateColumns["Validate required<br/>columns present"]
    SearchGene --> ValidateColumns
    
    ValidateColumns --> Success{"All required<br/>columns found?"}
    Success -->|"Yes"| Ready["Columns mapped"]
    Success -->|"No"| Error["Raise MarkerValidationError"]
```

### Parameter-Based Column Override

Users can explicitly specify column names in any CASSIA function:

| Parameter | Purpose | Example |
|-----------|---------|---------|
| `celltype_column` | Override cluster column detection | `celltype_column="cell_id"` |
| `gene_column_name` | Override gene column detection | `gene_column_name="feature_name"` |

**Example usage:**

```python
CASSIA.runCASSIA_batch(
    marker=my_data,
    celltype_column="cell_id",      # Custom cluster column
    gene_column_name="feature_name", # Custom gene column
    ...
)
```

**Sources:** [CASSIA_python/CASSIA/core/validation.py:150-250](), [CASSIA_python/CASSIA/engine/tools_function.py:1-100](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:110-119]()

---

## Data Validation and Filtering Criteria

CASSIA applies automatic validation and filtering to ensure high-quality marker gene selection.

### Validation Pipeline

```mermaid
flowchart TD
    Input["Raw marker data"] --> CheckFormat["validate_marker_dataframe()<br/>Check format compliance"]
    
    CheckFormat --> CheckRequired{"Required columns<br/>present?"}
    CheckRequired -->|"No"| ErrorFormat["Raise MarkerValidationError:<br/>'Missing required columns'"]
    CheckRequired -->|"Yes"| CheckEmpty{"DataFrame<br/>not empty?"}
    
    CheckEmpty -->|"No"| ErrorEmpty["Raise MarkerValidationError:<br/>'Empty marker data'"]
    CheckEmpty -->|"Yes"| CheckGenes{"Gene column<br/>valid?"}
    
    CheckGenes -->|"No"| ErrorGenes["Raise MarkerValidationError:<br/>'Invalid gene identifiers'"]
    CheckGenes -->|"Yes"| ApplyFilters["Apply filtering criteria"]
    
    ApplyFilters --> Filter1["Filter 1:<br/>p_val_adj < 0.05<br/>(if column exists)"]
    Filter1 --> Filter2["Filter 2:<br/>avg_log2FC > 0.25<br/>(if column exists)"]
    Filter2 --> Filter3["Filter 3:<br/>pct.1 > 0.1<br/>(if column exists)"]
    Filter3 --> Filter4["Filter 4:<br/>Remove NA/null values"]
    
    Filter4 --> CheckMinGenes{"Each cluster has<br/>≥ 1 gene?"}
    CheckMinGenes -->|"No"| WarnLowGenes["Warning: Some clusters<br/>have no markers"]
    CheckMinGenes -->|"Yes"| Validated["Validated marker data"]
    WarnLowGenes --> Validated
```

### Filtering Thresholds

| Criterion | Threshold | Purpose | Applied When |
|-----------|-----------|---------|--------------|
| Adjusted p-value | `< 0.05` | Statistical significance | `p_val_adj` column present |
| Log2 fold-change | `> 0.25` | Meaningful expression difference | `avg_log2FC` column present |
| Percentage in cluster | `> 0.1` (10%) | Sufficient expression frequency | `pct.1` column present |
| Minimum genes per cluster | `≥ 1` | Cluster has markers | Always |

### Gene Ranking and Selection

After validation and filtering, genes are ranked using the specified method:

| Ranking Method | Column Used | Sort Direction | Description |
|----------------|-------------|----------------|-------------|
| `avg_log2FC` | `avg_log2FC` | Descending | Largest fold-change first (default) |
| `p_val_adj` | `p_val_adj` | Ascending | Most significant first |
| `pct_diff` | `pct.1 - pct.2` | Descending | Largest expression difference |
| `Score` | `scores` | Descending | Highest statistical score (Scanpy) |

The top N genes (default: 50) per cluster are selected after ranking.

**Sources:** [CASSIA_python/CASSIA/core/validation.py:1-100](), [CASSIA_python/CASSIA/core/marker_utils.py:200-300](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:124-136]()

---

## Loading Example Data

CASSIA provides built-in example datasets for testing and learning.

### Python: Loading Example Markers

```python
import CASSIA

# Load unprocessed marker data (Seurat-like format)
markers = CASSIA.loadmarker(marker_type="unprocessed")

# Load processed marker data
markers = CASSIA.loadmarker(marker_type="processed")

# Load subcluster results
subcluster_data = CASSIA.loadmarker(marker_type="subcluster_results")

# List all available marker types
available = CASSIA.list_available_markers()
print(available)
```

### R: Loading Example Markers

```r
# Load unprocessed markers (default)
markers <- loadExampleMarkers(processed = FALSE)

# Load processed markers
markers <- loadExampleMarkers(processed = TRUE)

# Load subcluster results
subcluster_data <- loadExampleMarkers_subcluster()

# Load built-in markers using Python backend
markers <- loadBuiltinMarkers(marker_type = "processed")

# List available marker sets
available <- listAvailableMarkers()
print(available)
```

### Example Data Structure

The built-in example datasets demonstrate proper formatting:

| Dataset Type | Format | Use Case |
|-------------|--------|----------|
| `unprocessed` | Seurat FindAllMarkers | Standard batch processing example |
| `processed` | Pre-filtered markers | Quick testing without filtering |
| `subcluster_results` | Sub-population data | Testing subclustering workflows |

**Sources:** [CASSIA_python/CASSIA/core/marker_utils.py:1-50](), [CASSIA_R/R/data.R:1-108](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:66-88](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:66-84]()

---

## Input Data Loading from Files

CASSIA accepts both pandas DataFrames (Python) or data.frames (R) and file paths as input.

### File Path Support

```mermaid
flowchart LR
    subgraph Input["Input Types"]
        DF["pandas DataFrame<br/>(Python)"]
        DFR["data.frame<br/>(R)"]
        CSV["CSV file path"]
        TSV["TSV file path"]
        Excel["Excel file path"]
    end
    
    subgraph Processing["Internal Processing"]
        LoadFile["Load file using<br/>pd.read_csv() or<br/>pd.read_excel()"]
        ValidateDF["validate_marker_dataframe()"]
    end
    
    subgraph Output["Standardized Format"]
        StandardDF["Validated DataFrame<br/>with detected columns"]
    end
    
    DF --> ValidateDF
    DFR --> ValidateDF
    CSV --> LoadFile
    TSV --> LoadFile
    Excel --> LoadFile
    
    LoadFile --> ValidateDF
    ValidateDF --> StandardDF
```

### Supported File Formats

| Format | Extension | Loading Method |
|--------|-----------|----------------|
| CSV | `.csv` | `pandas.read_csv()` |
| TSV | `.tsv`, `.txt` | `pandas.read_csv(sep='\t')` |
| Excel | `.xlsx`, `.xls` | `pandas.read_excel()` |

### Example: Loading from Files

**Python:**
```python
# From DataFrame
import pandas as pd
markers = pd.read_csv("markers.csv")
CASSIA.runCASSIA_batch(marker=markers, ...)

# Direct file path
CASSIA.runCASSIA_batch(marker="markers.csv", ...)
```

**R:**
```r
# From data.frame
markers <- read.csv("markers.csv")
runCASSIA_batch(marker = markers, ...)

# Direct file path
runCASSIA_batch(marker = "markers.csv", ...)
```

**Sources:** [CASSIA_python/CASSIA/engine/tools_function.py:50-150](), [CASSIA_python/CASSIA/core/validation.py:150-200](), [CASSIA_R/R/data.R:66-86]()

---

## Summary: Format Comparison Table

| Feature | Seurat Format | Scanpy Format | Simplified Format |
|---------|--------------|---------------|-------------------|
| **Primary Use Case** | R/Seurat users | Python/Scanpy users | Pre-curated gene lists |
| **Required Columns** | `gene`, `cluster`, DE stats | `names`, `group`, `scores` | `cluster`, `marker_genes` |
| **Statistical Info** | Full (p-values, fold-changes, percentages) | Full (scores, p-values, fold-changes) | None |
| **Gene Ranking** | By p-value or fold-change | By scores or fold-change | User-defined order |
| **Auto-filtering** | Yes (p-val, FC, pct) | Yes (p-val, FC) | No (uses as-is) |
| **Typical Source** | `FindAllMarkers(seurat_obj)` | `sc.get.rank_genes_groups_df(adata)` | Manual curation or exports |
| **Column Detection** | Flexible with aliases | Standard Scanpy names | Simple two-column match |
| **Best For** | Standard Seurat workflows | Standard Scanpy workflows | Quick testing or custom lists |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:28-88](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:28-84](), [CASSIA_python/CASSIA/core/marker_utils.py:1-300]()

---