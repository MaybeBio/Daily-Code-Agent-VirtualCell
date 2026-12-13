# R Package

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



## Purpose and Scope

This document describes the CASSIA R package, which provides R users with access to CASSIA's cell type annotation capabilities through a native R interface. The R package wraps the Python core using the `reticulate` package, allowing seamless integration with R workflows and Seurat objects.

For details on the R-Python bridge mechanism and environment setup, see [R-Python Bridge Architecture](#5.1). For Seurat-specific integration features, see [Seurat Integration](#5.2). For the underlying Python functionality, see [Python Package](#4).

---

## Package Architecture

The CASSIA R package is structured as a thin wrapper layer that bridges R and Python through `reticulate`. The actual analysis logic resides in bundled Python code located in `inst/python/`.

### High-Level Structure

```mermaid
graph TB
    subgraph "R User Space"
        RUser["R User"]
        RFunctions["R Functions<br/>runCASSIA_batch()<br/>runCASSIA_pipeline()<br/>setLLMApiKey()"]
        SeuratObj["Seurat Objects<br/>FindAllMarkers output"]
    end
    
    subgraph "R Package Layer"
        Reticulate["reticulate Bridge<br/>py_cassia object"]
        EnvSetup["Environment Setup<br/>setup_cassia_env()<br/>check_python_available()"]
        ErrorHandling["Error Handling<br/>.require_python()<br/>.show_setup_error()"]
    end
    
    subgraph "Bundled Python Code"
        InstPython["inst/python/CASSIA/<br/>Complete Python package"]
        PyFunctions["tools_function.py<br/>main_function_code.py<br/>annotation_boost.py"]
        Agents["agents/<br/>Multi-agent framework"]
    end
    
    subgraph "Python Environment"
        VirtualEnv["virtualenv OR conda<br/>cassia_env"]
        PythonPackages["Dependencies<br/>openai, pandas, numpy<br/>anthropic, mygene"]
    end
    
    RUser --> RFunctions
    RUser --> SeuratObj
    SeuratObj --> RFunctions
    RFunctions --> Reticulate
    RFunctions --> ErrorHandling
    Reticulate --> EnvSetup
    EnvSetup --> VirtualEnv
    Reticulate --> InstPython
    InstPython --> PyFunctions
    InstPython --> Agents
    VirtualEnv --> PythonPackages
    PyFunctions --> PythonPackages
```

**Sources:** [CASSIA_R/R/annotator.R:1-530]()

### Key Design Decisions

| Decision | Rationale | Implementation |
|----------|-----------|----------------|
| Bundle Python code in `inst/python/` | Ensures version compatibility and eliminates separate Python installation | [CASSIA_R/R/annotator.R:465]() |
| Try virtualenv first, fallback to conda | virtualenv is simpler and more reliable | [CASSIA_R/R/annotator.R:1025-1041]() |
| Detailed platform-specific error messages | Improves user experience during setup | [CASSIA_R/R/annotator.R:162-314]() |
| Load-time environment setup | Automatic configuration on `library(CASSIA)` | [CASSIA_R/R/annotator.R:387-490]() |

---

## Installation

### Prerequisites

The R package requires:
- **R version**: 3.6 or higher
- **Python**: 3.8 or higher (automatically detected or installed)
- **System requirements**: 
  - Windows: Python with "Add to PATH" enabled
  - macOS: Python from Homebrew or official installer
  - Linux: `python3-venv` package

### Installation Steps

```r
# Install from GitHub
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}
devtools::install_github("ElliotXie/CASSIA/CASSIA_R")

# Load the package (triggers automatic environment setup)
library(CASSIA)
```

On first load, the package automatically:
1. Detects available Python installation
2. Creates isolated environment (`cassia_env`)
3. Installs required Python packages
4. Imports bundled Python CASSIA code

**Sources:** [CASSIA_R/R/annotator.R:387-529](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:68-84]()

---

## Environment Setup Flow

The environment setup process uses a sophisticated decision tree to ensure successful configuration across platforms:

```mermaid
graph TD
    Start["library(CASSIA)"] --> CRANCheck{".is_cran_check()?"}
    CRANCheck -->|Yes| Skip["Skip setup<br/>(CRAN policy)"]
    CRANCheck -->|No| PyCheck["check_python_available()"]
    
    PyCheck --> PyAvail{Python found?}
    PyAvail -->|No| ShowError1[".show_python_not_found_message()"]
    PyAvail -->|Yes| VerCheck["check_python_version()"]
    
    VerCheck --> VerOK{">= 3.8?"}
    VerOK -->|No| ShowError2[".show_python_version_message()"]
    VerOK -->|Yes| EnvCheck["check_env_exists(cassia_env)"]
    
    EnvCheck --> EnvExists{"Environment<br/>exists?"}
    EnvExists -->|Yes| UseEnv["use_virtualenv() OR<br/>use_condaenv()"]
    EnvExists -->|No| CheckManagers["check_env_managers_available()"]
    
    CheckManagers --> ManagerAvail{"virtualenv OR<br/>conda available?"}
    ManagerAvail -->|No| ShowError3[".show_no_env_manager_message()"]
    ManagerAvail -->|Yes| CreateEnv["setup_cassia_env()"]
    
    CreateEnv --> TryVirtualenv["try_virtualenv_setup()"]
    TryVirtualenv --> VirtSuccess{Success?}
    VirtSuccess -->|Yes| ImportPy
    VirtSuccess -->|No| TryConda["try_conda_setup()"]
    
    TryConda --> CondaSuccess{Success?}
    CondaSuccess -->|Yes| ImportPy
    CondaSuccess -->|No| ShowError4[".show_setup_failed_message()"]
    
    UseEnv --> ImportPy["import_from_path('CASSIA',<br/>inst/python)"]
    ImportPy --> Success["py_cassia object ready<br/>Package loaded"]
    
    ShowError1 --> End["Package loads but<br/>functions fail with<br/>.require_python()"]
    ShowError2 --> End
    ShowError3 --> End
    ShowError4 --> End
```

**Sources:** [CASSIA_R/R/annotator.R:387-490](), [CASSIA_R/R/annotator.R:990-1057]()

### Environment Setup Functions

The following internal functions manage environment setup:

| Function | Purpose | Location |
|----------|---------|----------|
| `.check_python_available()` | Detect Python in PATH without initializing reticulate | [CASSIA_R/R/annotator.R:23-68]() |
| `.check_python_version()` | Verify Python >= 3.8 | [CASSIA_R/R/annotator.R:71-91]() |
| `.detect_python_version()` | Find best available Python version | [CASSIA_R/R/annotator.R:94-140]() |
| `.check_env_managers_available()` | Check for virtualenv and conda | [CASSIA_R/R/annotator.R:143-159]() |
| `.try_virtualenv_setup()` | Create/use virtualenv environment | [CASSIA_R/R/annotator.R:899-927]() |
| `.try_conda_setup()` | Create/use conda environment | [CASSIA_R/R/annotator.R:930-957]() |
| `setup_cassia_env()` | User-callable setup function | [CASSIA_R/R/annotator.R:1004-1057]() |

---

## Core Functions

The R package exposes the following primary functions through the `reticulate` bridge:

### Analysis Functions

```mermaid
graph LR
    subgraph "Single Cluster"
        runCASSIA["runCASSIA()<br/>Individual cluster analysis"]
    end
    
    subgraph "Batch Processing"
        runCASSIA_batch["runCASSIA_batch()<br/>Parallel multi-cluster"]
        loadExampleMarkers["loadExampleMarkers()<br/>Test data"]
    end
    
    subgraph "Pipeline Mode"
        runCASSIA_pipeline["runCASSIA_pipeline()<br/>Annotation + Score + Boost"]
    end
    
    subgraph "Optional Agents"
        runCASSIA_n_times["runCASSIA_n_times()<br/>Uncertainty quantification"]
        runCASSIA_subclusters["runCASSIA_subclusters()<br/>Sub-population analysis"]
        merge_annotations["merge_annotations()<br/>Hierarchical grouping"]
    end
    
    subgraph "Configuration"
        setLLMApiKey["setLLMApiKey()<br/>Set provider API keys"]
        setup_cassia_env["setup_cassia_env()<br/>Manual environment setup"]
    end
    
    subgraph "Seurat Integration"
        add_cassia_to_seurat["add_cassia_to_seurat()<br/>Add results to Seurat object"]
    end
    
    runCASSIA_batch --> runCASSIA_pipeline
    loadExampleMarkers --> runCASSIA_batch
    setLLMApiKey --> runCASSIA_batch
    runCASSIA_pipeline --> add_cassia_to_seurat
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:13-22](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:11-19]()

### Function Signatures

All R functions are thin wrappers that call the corresponding Python functions via `py_cassia`:

```r
# All parameters are passed through reticulate to Python
runCASSIA_batch(
  marker,                    # DataFrame or CSV path
  output_name,               # Base name for outputs
  model = "anthropic/claude-sonnet-4.5",
  temperature = 0,
  tissue = "brain",
  species = "human",
  provider = "openrouter",
  max_workers = 4,
  # ... additional parameters
)
```

The wrapper performs:
1. **Pre-call validation**: `.require_python()` checks environment ready
2. **Parameter conversion**: R data types → Python equivalents via reticulate
3. **Python invocation**: `py_cassia$runCASSIA_batch(...)`
4. **Result conversion**: Python results → R data structures

**Sources:** [CASSIA_R/R/annotator.R:785-896]()

---

## Quick Start Example

### Basic Workflow

```r
# 1. Load package (auto-setup on first use)
library(CASSIA)

# 2. Set API key
setLLMApiKey(api_key = "your-api-key", provider = "openrouter")

# 3. Prepare marker data from Seurat
library(Seurat)
markers <- FindAllMarkers(seurat_obj, only.pos = TRUE)

# 4. Run batch annotation
runCASSIA_batch(
  marker = markers,
  output_name = "brain_annotation",
  model = "anthropic/claude-sonnet-4.5",
  tissue = "brain",
  species = "human",
  provider = "openrouter",
  max_workers = 4
)

# 5. Add results back to Seurat object
seurat_obj <- add_cassia_to_seurat(
  seurat_obj = seurat_obj,
  cassia_results_path = "brain_annotation_summary.csv",
  cluster_col = "seurat_clusters",
  cassia_cluster_col = "Cluster"
)
```

### Pipeline Mode (Recommended)

```r
# One-line complete analysis with quality control
runCASSIA_pipeline(
  output_file_name = "my_analysis",
  tissue = "brain",
  species = "human",
  marker = markers,
  max_workers = 4,
  score_threshold = 75,        # Triggers boost for low scores
  merge_annotations = TRUE     # Creates hierarchical groupings
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:13-173](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:11-119]()

---

## Input Data Formats

The R package natively supports Seurat's `FindAllMarkers` output:

| Format | Description | Recommended For |
|--------|-------------|-----------------|
| **Seurat** (recommended) | Direct output from `FindAllMarkers()` | R users with Seurat objects |
| **Scanpy** | CSV export from `sc.get.rank_genes_groups_df()` | Cross-platform compatibility |
| **Simplified** | Two-column: cluster, marker_genes | Custom workflows |

### Seurat Format (Native)

```r
# Direct Seurat workflow
markers <- FindAllMarkers(seurat_obj, only.pos = TRUE)
# Markers are already in correct format:
# p_val, avg_log2FC, pct.1, pct.2, p_val_adj, cluster, gene
```

### Required Columns

| Column | Seurat Name | Scanpy Name | Simplified |
|--------|-------------|-------------|------------|
| Cluster ID | `cluster` | `group` | `cluster` |
| Gene symbol | `gene` | `names` | `marker_genes` |
| Fold change | `avg_log2FC` | `logfoldchanges` | (optional) |
| P-value | `p_val_adj` | `pvals_adj` | (optional) |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:28-84]()

---

## API Key Configuration

### Setting Keys in R

```r
# Method 1: Function call (recommended)
setLLMApiKey(api_key = "sk-...", provider = "openrouter")

# Method 2: Environment variable (persistent across sessions)
Sys.setenv(OPENROUTER_API_KEY = "sk-...")

# Method 3: For custom providers (local/self-hosted)
setLLMApiKey(
  api_key = "custom-key",
  provider = "http://localhost:8000/v1"  # Custom base URL
)
```

### Provider-Specific Keys

| Provider | Environment Variable | Function Call |
|----------|---------------------|---------------|
| OpenRouter | `OPENROUTER_API_KEY` | `setLLMApiKey(..., provider = "openrouter")` |
| OpenAI | `OPENAI_API_KEY` | `setLLMApiKey(..., provider = "openai")` |
| Anthropic | `ANTHROPIC_API_KEY` | `setLLMApiKey(..., provider = "anthropic")` |
| Custom | `CUSTOMIZED_API_KEY` | `setLLMApiKey(..., provider = "http://...")` |

Keys are stored in environment variables and persist for the R session. For permanent configuration, add to `.Renviron`:

```r
# Edit .Renviron
usethis::edit_r_environ()

# Add line:
# OPENROUTER_API_KEY=sk-or-v1-...
```

**Sources:** [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc:25-60]()

---

## Error Handling and Recovery

### The `.require_python()` Guard

Every user-facing R function calls `.require_python()` before execution, which provides detailed diagnostics if the Python environment is not ready:

```mermaid
graph TD
    FunctionCall["User calls R function"] --> RequirePython[".require_python()"]
    RequirePython --> PyCheck{py_cassia NULL?}
    
    PyCheck -->|No| Success["Function proceeds"]
    PyCheck -->|Yes| Diagnose["Diagnose issue"]
    
    Diagnose --> CheckPy["check_python_available()"]
    CheckPy --> PyFound{Python found?}
    
    PyFound -->|No| Error1["Stop with:<br/>- Download instructions<br/>- Platform-specific steps<br/>- Installation checklist"]
    
    PyFound -->|Yes| CheckVer["check_python_version()"]
    CheckVer --> VerOK{">= 3.8?"}
    
    VerOK -->|No| Error2["Stop with:<br/>- Current version shown<br/>- Upgrade instructions<br/>- Platform-specific commands"]
    
    VerOK -->|Yes| Error3["Stop with:<br/>- Run setup_cassia_env()<br/>- Set API key reminder<br/>- Example function call"]
```

### Platform-Specific Error Messages

The error system provides tailored instructions for each platform:

**Windows Example:**
```
===============================================================================
  CASSIA Error: Python Not Installed
===============================================================================

QUICK FIX:

  1. Download Python 3.10+ from: https://www.python.org/downloads/
     IMPORTANT: Check 'Add Python to PATH' during installation!
  
  2. Restart RStudio completely
  
  3. Run these commands:
     library(CASSIA)
     setup_cassia_env()
     setLLMApiKey('your-api-key', provider = 'openrouter')

===============================================================================
```

**Sources:** [CASSIA_R/R/annotator.R:785-896](), [CASSIA_R/R/annotator.R:531-779]()

### Error Message Templates

| Error Type | Triggers When | User Action |
|------------|---------------|-------------|
| `python_not_found` | No Python in PATH | Install Python, ensure PATH configured |
| `python_version` | Python < 3.8 | Upgrade Python |
| `no_env_manager` | Neither virtualenv nor conda available | Install virtualenv: `pip install virtualenv` |
| `setup_failed` | Environment creation fails | Check permissions, internet, disk space |
| `package_install_failed` | Python package installation fails | Check internet, firewall, proxy settings |

**Sources:** [CASSIA_R/R/annotator.R:162-314]()

---

## Manual Environment Setup

For advanced users or troubleshooting:

```r
# Manual setup with custom parameters
setup_cassia_env(
  conda_env = "my_custom_env",     # Custom environment name
  python_version = "3.10",         # Specific Python version
  method = "virtualenv",           # Force method ("auto", "virtualenv", "conda")
  pip_packages = c(                # Custom package list
    "openai",
    "pandas",
    "numpy",
    "anthropic",
    "requests",
    "matplotlib",
    "seaborn",
    "mygene"
  )
)

# Check current environment
getOption("CASSIA.env_name")      # Environment name
getOption("CASSIA.env_method")    # Method used (virtualenv/conda)
```

### Environment Detection Logic

The `setup_cassia_env()` function implements a fallback strategy:

1. **Check existing environments**: Look for `cassia_env` in both virtualenv list and conda list
2. **Prefer virtualenv**: If neither exists, try creating virtualenv first
3. **Fallback to conda**: If virtualenv fails, attempt conda creation
4. **Store metadata**: Save environment name and method in R options

**Sources:** [CASSIA_R/R/annotator.R:1004-1057](), [CASSIA_R/R/annotator.R:974-988]()

---

## Output Files and Integration

### Generated Files

```
brain_annotation_summary.csv          # Main results (for add_cassia_to_seurat)
brain_annotation_conversations.json   # Full LLM conversations
brain_annotation_report.html          # Interactive report
```

### Pipeline Mode Output Structure

```
CASSIA_Pipeline_brain_human_20240115_143022/
├── 01_annotation_report/
│   └── brain_annotation_report.html
├── 02_annotation_boost/
│   └── {cluster_folders}/
└── 03_csv_files/
    ├── brain_annotation_summary.csv      # Initial annotations
    ├── brain_annotation_scored.csv       # With quality scores
    ├── brain_annotation_merged.csv       # Hierarchical groups
    └── brain_annotation_FINAL_RESULTS.csv  # Combined output
```

### Adding Results to Seurat

```r
# Add CASSIA annotations as metadata columns
seurat_obj <- add_cassia_to_seurat(
  seurat_obj = seurat_obj,
  cassia_results_path = "brain_annotation_summary.csv",
  cluster_col = "seurat_clusters",      # Seurat metadata column
  cassia_cluster_col = "Cluster"        # CASSIA results column
)

# New columns added:
# - Cluster ID
# - Predicted General Cell Type
# - Predicted Detailed Cell Type
# - Possible Mixed Cell Types
# - Marker List
# - Iterations, Model, Provider, Tissue, Species
```

See [Seurat Integration](#5.2) for detailed workflows.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:153-173](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:97-108]()

---

## Troubleshooting Guide

### Common Issues

| Issue | Symptom | Solution |
|-------|---------|----------|
| **Python not found** | Package loads but functions fail | Install Python 3.8+, add to PATH, restart R |
| **Environment creation fails** | Error during `library(CASSIA)` | Run `setup_cassia_env()` manually, check disk space |
| **Permission denied** | Cannot write to virtualenv directory | Run R/RStudio as administrator (Windows) once |
| **Package installation fails** | Timeout or connection errors | Check internet, configure proxy if behind firewall |
| **Import errors** | `py_cassia` is NULL | Restart R session, reload package |
| **API errors** | 401/authentication failures | Verify API key with `Sys.getenv("OPENROUTER_API_KEY")` |

### Diagnostic Commands

```r
# Check Python availability (without initializing)
CASSIA:::.check_python_available()

# Check Python version
CASSIA:::.check_python_version()

# Check environment managers
CASSIA:::.check_env_managers_available()

# View current configuration
getOption("CASSIA.env_name")
getOption("CASSIA.env_method")

# Force environment recreation
setup_cassia_env(method = "virtualenv")
```

### Manual Recovery Steps

```r
# 1. Remove problematic environment
reticulate::virtualenv_remove("cassia_env")  # OR
reticulate::conda_remove("cassia_env")

# 2. Restart R session
.rs.restartR()

# 3. Reload and recreate
library(CASSIA)
setup_cassia_env()
```

**Sources:** [CASSIA_R/R/annotator.R:785-896]()

---

## Performance Considerations

### Parallelization

The `max_workers` parameter controls parallel execution:

```r
# Optimal: ~75% of CPU cores
max_workers <- parallel::detectCores() * 0.75

runCASSIA_batch(
  marker = markers,
  max_workers = max_workers,
  # ...
)
```

### Memory Management

Large datasets may require adjustment:

```r
# Process in batches for large cluster counts
n_clusters <- length(unique(markers$cluster))
if (n_clusters > 100) {
  # Reduce parallel workers to conserve memory
  max_workers <- 2
}
```

### Disk Space

- **Environment**: ~500MB for Python packages
- **Cache**: LLM responses cached in memory during run
- **Outputs**: ~1MB per cluster (HTML reports larger)

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:103-120]()

---

## Comparison with Python Package

| Feature | R Package | Python Package |
|---------|-----------|----------------|
| **Installation** | `devtools::install_github()` | `pip install CASSIA` |
| **Environment Setup** | Automatic on first load | Manual Python env |
| **Primary Input** | Seurat `FindAllMarkers` | Scanpy `rank_genes_groups_df` |
| **Integration** | `add_cassia_to_seurat()` | Manual `AnnData` update |
| **Function Names** | Same (via reticulate) | Same |
| **Performance** | Identical (calls Python core) | Native |
| **Dependencies** | R + Python + packages | Python + packages |
| **Platform Support** | Windows/macOS/Linux | Windows/macOS/Linux |

Both packages use the same Python core located in `inst/python/` (R) or installed via pip (Python), ensuring identical results.

**Sources:** [CASSIA_R/R/annotator.R:465]()

---

## Next Steps

- **For R-Python bridge details**: See [R-Python Bridge Architecture](#5.1)
- **For Seurat workflows**: See [Seurat Integration](#5.2)
- **For batch processing guide**: See [Batch Processing](#7.2)
- **For pipeline mode**: See [Pipeline Mode (Fast Mode)](#7.3)
- **For Python comparison**: See [Python Package](#4)

---