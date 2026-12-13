# Example Datasets

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/R/data.R](CASSIA_R/R/data.R)
- [CASSIA_R/R/model_settings.R](CASSIA_R/R/model_settings.R)
- [CASSIA_R/inst/python/CASSIA/__init__.py](CASSIA_R/inst/python/CASSIA/__init__.py)
- [CASSIA_python/CASSIA.egg-info/PKG-INFO](CASSIA_python/CASSIA.egg-info/PKG-INFO)
- [CASSIA_python/CASSIA.egg-info/SOURCES.txt](CASSIA_python/CASSIA.egg-info/SOURCES.txt)
- [CASSIA_python/CASSIA.egg-info/requires.txt](CASSIA_python/CASSIA.egg-info/requires.txt)
- [CASSIA_python/CASSIA/CASSIA_python_tutorial.py](CASSIA_python/CASSIA/CASSIA_python_tutorial.py)
- [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py)
- [CASSIA_python/setup.py](CASSIA_python/setup.py)

</details>



This page documents the built-in example datasets included with CASSIA for testing and learning. These datasets provide ready-to-use marker gene data for exploring CASSIA's functionality without requiring your own single-cell RNA-seq analysis results.

For information about input data formats that CASSIA accepts, see [Input Data Formats](#10.1). For a walkthrough of using these datasets in practice, see [Tutorial Script](#13.2).

---

## Overview

CASSIA includes three example datasets derived from human large intestine tissue, containing marker genes for six distinct cell populations. These datasets demonstrate different stages of marker processing and serve different tutorial purposes.

| Dataset Name | Format | Use Case | Cell Clusters |
|-------------|--------|----------|---------------|
| `processed` | Preprocessed markers | Quick testing with clean data | 6 intestinal cell types |
| `unprocessed` | Raw FindAllMarkers output | Testing full pipeline with filtering | Same 6 cell types |
| `subcluster_results` | Subcluster markers | Testing subclustering agent | CD8 T cell sub-populations |

**Cell Types in Main Datasets:**
1. monocyte
2. plasma cells
3. cd8-positive, alpha-beta t cell
4. transit amplifying cell of large intestine
5. intestinal enteroendocrine cell
6. intestinal crypt stem cell

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:6-17]()

---

## Python API for Loading Datasets

### Core Loading Functions

```mermaid
graph LR
    User["User Code"]
    
    loadmarker["loadmarker()"]
    list_available["list_available_markers()"]
    
    DataDir["CASSIA/data/*.csv"]
    
    processed["processed.csv"]
    unprocessed["unprocessed.csv"]
    subcluster["subcluster_results.csv"]
    
    User --> loadmarker
    User --> list_available
    
    loadmarker --> DataDir
    list_available --> DataDir
    
    DataDir --> processed
    DataDir --> unprocessed
    DataDir --> subcluster
```

**Diagram: Python Dataset Loading Architecture**

Sources: [CASSIA_python/CASSIA/__init__.py:42](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:80-108]()

### loadmarker() Function

The primary function for loading built-in datasets in Python is `loadmarker()`, exported from `core.marker_utils`.

**Function Signature:**
```python
loadmarker(marker_type: str) -> pd.DataFrame
```

**Parameters:**
| Parameter | Type | Options | Description |
|-----------|------|---------|-------------|
| `marker_type` | str | `"processed"`, `"unprocessed"`, `"subcluster_results"` | Which dataset to load |

**Example Usage:**
```python
from CASSIA import loadmarker

# Load preprocessed markers
processed_markers = loadmarker("processed")

# Load raw unprocessed markers
unprocessed_markers = loadmarker("unprocessed")

# Load subcluster results
subcluster_data = loadmarker("subcluster_results")
```

Sources: [CASSIA_python/CASSIA/__init__.py:42](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:80-108]()

### list_available_markers() Function

Lists all available built-in marker datasets.

**Function Signature:**
```python
list_available_markers() -> list[str]
```

**Returns:** List of available marker file names (without `.csv` extension)

**Example Usage:**
```python
from CASSIA import list_available_markers

# Get list of available datasets
available = list_available_markers()
print(available)
# Output: ['processed', 'unprocessed', 'subcluster_results']
```

Sources: [CASSIA_python/CASSIA/__init__.py:42](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:111-113]()

---

## R API for Loading Datasets

### R Loading Functions

```mermaid
graph TB
    RUser["R User Code"]
    
    subgraph "R Package Functions"
        loadExample["loadExampleMarkers()"]
        loadSubcluster["loadExampleMarkers_subcluster()"]
        loadBuiltin["loadBuiltinMarkers()"]
        listAvail["listAvailableMarkers()"]
    end
    
    subgraph "Data Sources"
        InstExtdata["inst/extdata/"]
        PythonData["Python CASSIA/data/"]
    end
    
    Files["processed.csv<br/>unprocessed.RDS<br/>subcluster_results.csv"]
    
    RUser --> loadExample
    RUser --> loadSubcluster
    RUser --> loadBuiltin
    RUser --> listAvail
    
    loadExample --> InstExtdata
    loadSubcluster --> InstExtdata
    loadBuiltin --> PythonData
    listAvail --> PythonData
    
    InstExtdata --> Files
    PythonData --> Files
```

**Diagram: R Dataset Loading Architecture**

Sources: [CASSIA_R/R/data.R:1-108]()

### loadExampleMarkers()

Loads example marker data from R package's `inst/extdata/` directory.

**Function Signature:**
```r
loadExampleMarkers(processed = FALSE)
```

**Parameters:**
| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `processed` | logical | `FALSE` | If `TRUE`, loads preprocessed CSV data; if `FALSE`, loads raw RDS data |

**Example Usage:**
```r
# Load unprocessed markers (default)
markers <- loadExampleMarkers()
head(markers)

# Load processed markers
processed_markers <- loadExampleMarkers(processed = TRUE)
head(processed_markers)
```

Sources: [CASSIA_R/R/data.R:1-31]()

### loadExampleMarkers_subcluster()

Loads example subcluster results data.

**Function Signature:**
```r
loadExampleMarkers_subcluster()
```

**Returns:** Data frame containing subcluster marker results

**Example Usage:**
```r
# Load subcluster data
subcluster_data <- loadExampleMarkers_subcluster()
head(subcluster_data)
```

Sources: [CASSIA_R/R/data.R:34-53]()

### loadBuiltinMarkers()

Loads built-in marker files from the Python CASSIA package via reticulate.

**Function Signature:**
```r
loadBuiltinMarkers(marker_type = "processed")
```

**Parameters:**
| Parameter | Type | Options | Description |
|-----------|------|---------|-------------|
| `marker_type` | character | `"processed"`, `"unprocessed"`, `"subcluster_results"` | Type of markers to load |

**Example Usage:**
```r
# Load processed markers
markers <- loadBuiltinMarkers()
head(markers)

# Load unprocessed markers
raw_markers <- loadBuiltinMarkers("unprocessed")

# Load subcluster results
subcluster_results <- loadBuiltinMarkers("subcluster_results")
head(subcluster_results)
```

**Implementation Note:** This function calls the Python `loadmarker()` function internally via reticulate, ensuring consistency between R and Python interfaces.

Sources: [CASSIA_R/R/data.R:55-86]()

### listAvailableMarkers()

Lists all available built-in marker sets.

**Function Signature:**
```r
listAvailableMarkers()
```

**Returns:** Character vector containing names of available marker files

**Example Usage:**
```r
# List available marker datasets
available_markers <- listAvailableMarkers()
print(available_markers)
# Output: "processed" "unprocessed" "subcluster_results"
```

Sources: [CASSIA_R/R/data.R:88-107]()

---

## Dataset Formats and Contents

### processed.csv

**Purpose:** Pre-filtered, clean marker gene data ready for immediate analysis.

**Characteristics:**
- Already filtered for significant markers
- Gene symbols are clean and standardized
- Ready to use with `runCASSIA_batch()` or `runCASSIA_pipeline()`
- Contains 6 cluster annotations

**Column Schema:**
| Column | Type | Description |
|--------|------|-------------|
| `gene` | string | Gene symbol |
| `cluster` | string | Cluster identifier (cell type name) |
| `avg_log2FC` | float | Average log2 fold change |
| `pct.1` | float | Percentage of cells expressing in cluster |
| `pct.2` | float | Percentage of cells expressing in other clusters |
| `p_val` | float | P-value |
| `p_val_adj` | float | Adjusted p-value |

**Example Loading and Usage:**
```python
from CASSIA import loadmarker, runCASSIA_batch

# Load preprocessed data
processed = loadmarker("processed")

# Direct use in batch analysis
runCASSIA_batch(
    marker=processed,
    output_name="quick_test",
    tissue="large intestine",
    species="human",
    model="google/gemini-2.5-flash",
    provider="openrouter"
)
```

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:83](), [CASSIA.egg-info/SOURCES.txt:46]()

### unprocessed.csv

**Purpose:** Raw marker gene output from `FindAllMarkers()` demonstrating real-world data with potential quality issues.

**Characteristics:**
- Contains all genes from differential expression analysis
- May include low-significance markers
- May contain gene ID format issues (e.g., Ensembl IDs)
- Ideal for testing CASSIA's preprocessing and filtering capabilities
- Tests automatic gene ID conversion via `auto_convert_ids` parameter

**Column Schema:**
Same as `processed.csv`, but may include:
- More genes per cluster (unfiltered)
- Lower quality markers with high p-values
- Mixed gene ID formats requiring conversion

**Example Usage with Auto-Conversion:**
```python
from CASSIA import loadmarker, runCASSIA_pipeline

# Load unprocessed data
unprocessed = loadmarker("unprocessed")

# Pipeline automatically filters and converts gene IDs
runCASSIA_pipeline(
    output_file_name="unprocessed_analysis",
    tissue="large intestine",
    species="human",
    marker_path=unprocessed,
    max_workers=6,
    annotation_model="openai/gpt-4o",
    annotation_provider="openrouter",
    auto_convert_ids=True  # Converts Ensembl/Entrez to symbols
)
```

**Column Compatibility Handling:**

The tutorial script includes logic to handle potential column name variations:

```python
# Handle alternative column names
if 'avg_log2FC' not in df.columns:
    for alt_col in ['logFC', 'log2FC', 'Log2_fold_change', 'log2FoldChange']:
        if alt_col in df.columns:
            df['avg_log2FC'] = df[alt_col]
            break
```

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:84](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:92-106](), [CASSIA.egg-info/SOURCES.txt:48]()

### subcluster_results.csv

**Purpose:** Demonstrates subclustering analysis within a major cell type population.

**Characteristics:**
- Contains marker genes for sub-populations within CD8 T cells
- Used to test `runCASSIA_subclusters()` and related functions
- Shows hierarchical annotation workflow
- Smaller dataset focused on one major cluster

**Use Case:** Testing the subclustering agent to identify distinct sub-populations within a broad cell type category.

**Example Usage:**
```python
from CASSIA import loadmarker, runCASSIA_subclusters

# Load subcluster data
subcluster_data = loadmarker("subcluster_results")

# Analyze sub-populations
runCASSIA_subclusters(
    marker=subcluster_data,
    major_cluster_info="cd8 t cell",
    output_name="cd8_subpopulations",
    model="anthropic/claude-3.5-sonnet",
    provider="openrouter"
)
```

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:85](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:732-745](), [CASSIA.egg-info/SOURCES.txt:47]()

---

## Dataset Loading Workflow

```mermaid
flowchart TD
    Start["User wants example data"]
    
    Decision{"Which<br/>interface?"}
    
    subgraph "Python Path"
        PyList["list_available_markers()"]
        PyLoad["loadmarker(marker_type)"]
        PyData["pd.DataFrame"]
    end
    
    subgraph "R Path"
        RList["listAvailableMarkers()"]
        RLoadExample["loadExampleMarkers()"]
        RLoadBuiltin["loadBuiltinMarkers()"]
        RData["data.frame"]
    end
    
    subgraph "Data Sources"
        PkgData["CASSIA/data/<br/>• processed.csv<br/>• unprocessed.csv<br/>• subcluster_results.csv"]
        InstData["inst/extdata/<br/>• processed.csv<br/>• unprocessed.RDS<br/>• subcluster_results.csv"]
    end
    
    Analysis["CASSIA Analysis Functions<br/>• runCASSIA_batch()<br/>• runCASSIA_pipeline()<br/>• runCASSIA_subclusters()"]
    
    Start --> Decision
    
    Decision -->|"Python"| PyList
    Decision -->|"R"| RList
    
    PyList --> PyLoad
    RList --> RLoadExample
    RList --> RLoadBuiltin
    
    PyLoad --> PkgData
    RLoadExample --> InstData
    RLoadBuiltin --> PkgData
    
    PkgData --> PyData
    InstData --> RData
    PkgData --> RData
    
    PyData --> Analysis
    RData --> Analysis
```

**Diagram: Complete Dataset Loading Workflow Across Languages**

Sources: [CASSIA_python/CASSIA/__init__.py:42](), [CASSIA_R/R/data.R:1-107]()

---

## File System Organization

### Python Package Structure

```
CASSIA_python/
└── CASSIA/
    └── data/
        ├── __init__.py
        ├── processed.csv
        ├── unprocessed.csv
        └── subcluster_results.csv
```

The `setup.py` configuration ensures these files are included in the package distribution:

```python
package_data={
    'CASSIA': ['data/*.csv'],
},
include_package_data=True,
```

Sources: [CASSIA_python/setup.py:7-10](), [CASSIA.egg-info/SOURCES.txt:45-48]()

### R Package Structure

```
CASSIA_R/
├── inst/
│   ├── extdata/
│   │   ├── processed.csv
│   │   ├── unprocessed.RDS
│   │   └── subcluster_results.csv
│   └── python/
│       └── CASSIA/
│           └── data/
│               ├── processed.csv
│               ├── unprocessed.csv
│               └── subcluster_results.csv
└── R/
    └── data.R
```

The R package maintains two copies:
1. **`inst/extdata/`**: R-specific formats for `loadExampleMarkers()`
2. **`inst/python/CASSIA/data/`**: Python formats for `loadBuiltinMarkers()`

Sources: [CASSIA_R/R/data.R:14-17](), [CASSIA_R/R/data.R:75-79]()

---

## Practical Usage Examples

### Testing Complete Pipeline

```python
from CASSIA import loadmarker, runCASSIA_pipeline

# Load unprocessed data to test full pipeline
markers = loadmarker("unprocessed")

# Run complete pipeline with all stages
runCASSIA_pipeline(
    output_file_name="pipeline_test",
    tissue="large intestine",
    species="human",
    marker_path=markers,
    max_workers=6,
    annotation_model="google/gemini-2.5-flash",
    annotation_provider="openrouter",
    score_threshold=75,
    merge_annotations=True
)
```

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:154-185]()

### Testing Subclustering Agent

```r
# Load subcluster data
subcluster_data <- loadExampleMarkers_subcluster()

# Analyze CD8 T cell sub-populations
runCASSIA_subclusters(
  marker = subcluster_data,
  major_cluster_info = "cd8 t cell",
  output_name = "cd8_analysis",
  model = "anthropic/claude-3.5-sonnet",
  provider = "openrouter"
)
```

Sources: [CASSIA_R/R/data.R:34-53](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:732-745]()

### Quick Batch Analysis Test

```python
from CASSIA import loadmarker, runCASSIA_batch

# Use processed data for immediate testing
processed = loadmarker("processed")

# Quick batch analysis
runCASSIA_batch(
    marker=processed,
    output_name="quick_test",
    model="google/gemini-2.5-flash",
    tissue="large intestine",
    species="human",
    max_workers=6,
    provider="openrouter"
)
```

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:188-207]()

---

## Dataset Characteristics Summary

| Feature | processed | unprocessed | subcluster_results |
|---------|-----------|-------------|-------------------|
| **Number of Clusters** | 6 | 6 | Variable (subclusters) |
| **Tissue** | Large intestine | Large intestine | CD8 T cells |
| **Species** | Human | Human | Human |
| **Preprocessing** | ✓ Filtered | ✗ Raw | ✓ Filtered |
| **Gene ID Format** | Clean symbols | Mixed formats | Clean symbols |
| **Use with** | Quick testing | Full pipeline | Subclustering agent |
| **Tests** | Core annotation | Preprocessing + filtering | Hierarchical analysis |
| **Average genes/cluster** | ~50 top markers | ~200+ unfiltered | Varies |

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:6-17](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:80-108]()

---

## Data Loading Function Mapping

```mermaid
graph TB
    subgraph "Python API"
        Ploadmarker["loadmarker(marker_type)"]
        Plist["list_available_markers()"]
    end
    
    subgraph "R API"
        RloadExample["loadExampleMarkers(processed)"]
        RloadBuiltin["loadBuiltinMarkers(marker_type)"]
        RloadSub["loadExampleMarkers_subcluster()"]
        Rlist["listAvailableMarkers()"]
    end
    
    subgraph "Python Core Module"
        MarkerUtils["core.marker_utils"]
        loadmarkerFunc["loadmarker()"]
        listFunc["list_available_markers()"]
    end
    
    subgraph "Data Files"
        CSV1["processed.csv"]
        CSV2["unprocessed.csv"]
        CSV3["subcluster_results.csv"]
    end
    
    Ploadmarker --> MarkerUtils
    Plist --> MarkerUtils
    
    RloadBuiltin --> Ploadmarker
    Rlist --> Plist
    
    MarkerUtils --> loadmarkerFunc
    MarkerUtils --> listFunc
    
    loadmarkerFunc --> CSV1
    loadmarkerFunc --> CSV2
    loadmarkerFunc --> CSV3
    
    RloadExample --> CSV1
    RloadExample --> CSV2
    RloadSub --> CSV3
```

**Diagram: Function Call Hierarchy for Dataset Loading**

Sources: [CASSIA_python/CASSIA/__init__.py:42](), [CASSIA_R/R/data.R:1-107]()

---

## Integration with Tutorial Script

The `CASSIA_python_tutorial.py` demonstrates comprehensive usage of all example datasets:

**Key Functions:**
- [`load_marker_data()`]() - Loads all three datasets with column compatibility handling
- [`list_available_markers()`]() - Discovers available datasets
- Various test functions using different datasets for different agents

**Loading Logic:**
```python
def load_marker_data():
    """Load marker data from the CASSIA data directory"""
    processed_markers = pd.read_csv(os.path.join(script_dir, "data", "processed.csv"))
    unprocessed_markers = pd.read_csv(os.path.join(script_dir, "data", "unprocessed.csv"))
    subcluster_results = pd.read_csv(os.path.join(script_dir, "data", "subcluster_results.csv"))
    
    # Remove redundant columns
    for df in [processed_markers, unprocessed_markers, subcluster_results]:
        if 'Unnamed: 0' in df.columns:
            df.drop(columns=['Unnamed: 0'], inplace=True)
    
    return processed_markers, unprocessed_markers, subcluster_results
```

Sources: [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:80-108]()

---

## Best Practices

### Choosing the Right Dataset

1. **Use `processed` when:**
   - Learning CASSIA basics
   - Testing new model configurations
   - Quick functionality verification
   - Demonstrating results to others

2. **Use `unprocessed` when:**
   - Testing preprocessing capabilities
   - Validating gene ID conversion
   - Simulating real-world data scenarios
   - Testing full pipeline with filtering

3. **Use `subcluster_results` when:**
   - Testing subclustering agent
   - Demonstrating hierarchical annotation
   - Working with uncertainty quantification on subclusters
   - Validating sub-population detection

### Loading Patterns

**Python - Direct Import:**
```python
from CASSIA import loadmarker
data = loadmarker("processed")
```

**R - Via Python Backend:**
```r
# Uses Python CASSIA underneath
data <- loadBuiltinMarkers("processed")
```

**R - Native R Files:**
```r
# Loads from inst/extdata/
data <- loadExampleMarkers(processed = TRUE)
```

Sources: [CASSIA_python/CASSIA/__init__.py:42](), [CASSIA_R/R/data.R:74-86]()

---