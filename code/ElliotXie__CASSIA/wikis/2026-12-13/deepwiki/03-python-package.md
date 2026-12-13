# Python Package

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

This page documents the CASSIA Python package: installation, basic usage patterns, and the top-level package interface. The Python package provides direct programmatic access to CASSIA's multi-agent cell type annotation framework and is the foundation for both the R package and web application.

For detailed information about the internal module organization, see [Python Package Structure](#4.1). For comprehensive API documentation of all functions and their parameters, see [Python API Reference](#4.2).

---

## Installation

### Requirements

The CASSIA Python package requires Python 3.8 or higher and automatically installs the following dependencies:

| Dependency | Version | Purpose |
|------------|---------|---------|
| `numpy` | ≥1.21.0 | Numerical operations |
| `pandas` | ≥1.3.0 | Data manipulation |
| `openai` | ≥1.0.0 | OpenAI API client |
| `anthropic` | ≥0.3.0 | Anthropic API client |
| `requests` | ≥2.25.0 | HTTP requests for API calls |
| `matplotlib` | ≥3.3.0 | Visualization in reports |
| `seaborn` | ≥0.11.0 | Statistical visualizations |
| `mygene` | ≥3.2.0 | Gene ID conversion |

### Installation via pip

```bash
pip install CASSIA
```

This installs the core CASSIA framework with all required dependencies. The current stable version is `0.3.18`.

**Sources:** [CASSIA_python/setup.py:1-42](), [CASSIA_python/CASSIA.egg-info/PKG-INFO:1-37](), [CASSIA_python/CASSIA.egg-info/requires.txt:1-9]()

---

## Package Entry Point

The CASSIA package uses a centralized `__init__.py` that exports all public functions through a backward compatibility layer. This design allows users to import any function directly from the `CASSIA` namespace without needing to know the internal module structure.

### Backward Compatibility Architecture

```mermaid
graph TB
    User["User Code:<br/>import CASSIA"]
    Init["CASSIA.__init__.py<br/>Backward Compatibility Layer"]
    
    subgraph "Core Modules"
        Engine["engine/<br/>tools_function.py<br/>main_function_code.py"]
        Core["core/<br/>marker_utils.py<br/>llm_utils.py<br/>validation.py<br/>model_settings.py"]
        Eval["evaluation/<br/>scoring.py<br/>cell_type_comparison.py"]
    end
    
    subgraph "Optional Agents"
        Pipeline["pipeline/pipeline.py"]
        Boost["agents/annotation_boost/"]
        Merge["agents/merging/"]
        UQ["agents/uncertainty/"]
        Subcluster["agents/subclustering/"]
        Reference["agents/reference_agent/"]
    end
    
    subgraph "Module Tracking"
        Avail["_module_availability dict"]
        Errors["_import_errors dict"]
        Diag["get_available_modules()<br/>check_module_available()"]
    end
    
    User --> Init
    Init --> Engine
    Init --> Core
    Init --> Eval
    Init -.optional.-> Pipeline
    Init -.optional.-> Boost
    Init -.optional.-> Merge
    Init -.optional.-> UQ
    Init -.optional.-> Subcluster
    Init -.optional.-> Reference
    
    Init --> Avail
    Init --> Errors
    Avail --> Diag
    Errors --> Diag
```

**Diagram: CASSIA Package Import Architecture**

The `__init__.py` file serves as a single entry point that:
1. Imports functions from reorganized internal modules
2. Re-exports them at the package level for backward compatibility
3. Tracks which optional modules loaded successfully
4. Provides diagnostic functions to check module availability

**Sources:** [CASSIA_python/CASSIA/__init__.py:1-347]()

---

## Core Function Groups

The package organizes its functionality into several functional groups, all accessible directly from the `CASSIA` namespace:

### Analysis Functions

```mermaid
graph LR
    subgraph "Single Cluster Analysis"
        runCASSIA["runCASSIA()<br/>Individual cluster annotation"]
        runCASSIA_with_reference["runCASSIA_with_reference()<br/>With literature retrieval"]
    end
    
    subgraph "Batch Processing"
        runCASSIA_batch["runCASSIA_batch()<br/>Parallel multi-cluster"]
        runCASSIA_batch_with_reference["runCASSIA_batch_with_reference()<br/>Batch with references"]
    end
    
    subgraph "Pipeline Mode"
        runCASSIA_pipeline["runCASSIA_pipeline()<br/>Complete workflow:<br/>annotation + score + boost + merge"]
    end
    
    subgraph "Optional Agents"
        runCASSIA_score_batch["runCASSIA_score_batch()<br/>Quality scoring"]
        runCASSIA_annotationboost["runCASSIA_annotationboost()<br/>Iterative refinement"]
        merge_annotations["merge_annotations()<br/>Hierarchical grouping"]
        runCASSIA_n_times["runCASSIA_n_times()<br/>Uncertainty quantification"]
        runCASSIA_subclusters["runCASSIA_subclusters()<br/>Sub-population analysis"]
    end
    
    User["import CASSIA<br/>CASSIA.{function_name}"]
    
    User --> runCASSIA
    User --> runCASSIA_batch
    User --> runCASSIA_pipeline
    User --> runCASSIA_score_batch
    User --> runCASSIA_annotationboost
```

**Diagram: Core Analysis Functions Exported by CASSIA Package**

**Sources:** [CASSIA_python/CASSIA/__init__.py:25-34](), [CASSIA_python/CASSIA/__init__.py:164-224]()

### Configuration and Utility Functions

| Category | Functions | Source Location |
|----------|-----------|-----------------|
| **API Key Management** | `set_api_key()`, `set_openai_api_key()`, `set_anthropic_api_key()`, `set_openrouter_api_key()` | [CASSIA_python/CASSIA/__init__.py:25-34]() |
| **Marker Utilities** | `loadmarker()`, `list_available_markers()`, `split_markers()`, `get_top_markers()` | [CASSIA_python/CASSIA/__init__.py:42]() |
| **Model Settings** | `ModelSettings`, `resolve_model_name()`, `get_recommended_model()`, `print_available_models()` | [CASSIA_python/CASSIA/__init__.py:57-64]() |
| **Validation** | `validate_marker_list()`, `validate_temperature()`, `validate_runCASSIA_inputs()` | [CASSIA_python/CASSIA/__init__.py:83-94]() |
| **Gene ID Conversion** | `convert_gene_ids()`, `convert_dataframe_gene_ids()`, `is_mygene_available()` | [CASSIA_python/CASSIA/__init__.py:99-103]() |

**Sources:** [CASSIA_python/CASSIA/__init__.py:40-104]()

---

## Basic Usage Patterns

### Pattern 1: Import and Configure

```python
import CASSIA

# Set API key (choose one provider)
CASSIA.set_openrouter_api_key("your-api-key")
# or
CASSIA.set_openai_api_key("your-api-key")
# or
CASSIA.set_anthropic_api_key("your-api-key")

# Load example markers
markers = CASSIA.loadmarker("unprocessed")
```

### Pattern 2: Batch Analysis Workflow

```python
import CASSIA

# Run batch annotation
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="my_analysis",
    model="anthropic/claude-sonnet-4.5",
    tissue="brain",
    species="human",
    provider="openrouter",
    max_workers=4
)

# Output files:
# - my_analysis_summary.csv
# - my_analysis_conversations.json
# - my_analysis_report.html
```

### Pattern 3: Complete Pipeline

```python
import CASSIA

# Run complete pipeline (annotation + scoring + boost + merge)
CASSIA.runCASSIA_pipeline(
    output_file_name="pipeline_results",
    tissue="brain",
    species="human",
    marker=markers,
    max_workers=4,
    score_threshold=75,
    merge_annotations=True
)

# Creates timestamped folder:
# CASSIA_Pipeline_brain_human_{timestamp}/
#   ├── 01_annotation_report/
#   ├── 02_annotation_boost/
#   └── 03_csv_files/
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1-185](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:13-22](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:11-18]()

---

## Module Availability System

CASSIA implements a module tracking system to handle optional dependencies gracefully. Some advanced features may fail to import if dependencies are missing, but core functionality remains available.

### Module Availability Tracking

```mermaid
graph TB
    Import["Package Import Time"]
    
    subgraph "Import Attempts"
        CoreTry["Try import core modules<br/>Always succeed"]
        OptTry["Try import optional modules<br/>pipeline, agents, reports, etc."]
    end
    
    subgraph "Tracking Dictionaries"
        AvailDict["_module_availability<br/>{'{'}module: bool{'}'}"]
        ErrorDict["_import_errors<br/>{'{'}module: error_msg{'}'}"]
    end
    
    subgraph "User Diagnostic Functions"
        GetAvail["get_available_modules()<br/>Returns availability dict"]
        GetErrors["get_import_errors()<br/>Returns error messages"]
        CheckMod["check_module_available(name)<br/>Returns bool for specific module"]
    end
    
    Import --> CoreTry
    Import --> OptTry
    
    CoreTry --> AvailDict
    OptTry --> AvailDict
    OptTry -.import failed.-> ErrorDict
    
    AvailDict --> GetAvail
    AvailDict --> CheckMod
    ErrorDict --> GetErrors
```

**Diagram: Module Availability Tracking System**

### Using Module Diagnostics

```python
import CASSIA

# Check all available modules
modules = CASSIA.get_available_modules()
print(modules)
# {'pipeline': True, 'annotation_boost': True, 'reports': True, ...}

# Check specific module
if CASSIA.check_module_available('pipeline'):
    CASSIA.runCASSIA_pipeline(...)
else:
    print("Pipeline module not available")
    # Fall back to manual workflow

# Get error details for failed imports
errors = CASSIA.get_import_errors()
for module, error in errors.items():
    print(f"{module}: {error}")
```

**Tracked Optional Modules:**

| Module | Exports | Use Case |
|--------|---------|----------|
| `pipeline` | `runCASSIA_pipeline()` | Complete automated workflow |
| `annotation_boost` | `runCASSIA_annotationboost()` | Iterative refinement agent |
| `merging` | `merge_annotations()`, `merge_annotations_all()` | Hierarchical cell type grouping |
| `uncertainty` | `runCASSIA_n_times()`, `runCASSIA_batch_n_times()` | Consensus-based uncertainty quantification |
| `subclustering` | `runCASSIA_subclusters()`, `runCASSIA_n_subcluster()` | Sub-population analysis |
| `reference_agent` | `ReferenceAgent`, `get_reference_content()` | Literature retrieval (RAG) |
| `reports` | `generate_html_report()`, `generate_analysis_html_report()` | HTML report generation |
| `comparison` | `symphonyCompare()`, `SymphonyCompare` | Multi-model comparison |
| `anndata` | `add_cassia_to_anndata()`, `enhance_scanpy_markers()` | Scanpy/AnnData integration |

**Sources:** [CASSIA_python/CASSIA/__init__.py:18-20](), [CASSIA_python/CASSIA/__init__.py:122-290](), [CASSIA_python/CASSIA/__init__.py:296-344]()

---

## Exception Hierarchy

CASSIA defines a custom exception hierarchy for precise error handling:

```mermaid
graph TB
    Base["CASSIAValidationError<br/>(base exception)"]
    
    Base --> Marker["MarkerValidationError<br/>Invalid marker data"]
    Base --> Temp["TemperatureValidationError<br/>Invalid temperature value"]
    Base --> Provider["ProviderValidationError<br/>Invalid provider"]
    Base --> Model["ModelValidationError<br/>Invalid model name"]
    Base --> Tissue["TissueSpeciesValidationError<br/>Invalid tissue/species"]
    Base --> Batch["BatchParameterValidationError<br/>Invalid batch parameters"]
    Base --> API["APIValidationError<br/>API key or authentication issues"]
    
    Legacy["CASSIAError<br/>(backward compat alias)"]
    Legacy -.alias of.-> Base
```

**Diagram: CASSIA Exception Class Hierarchy**

### Exception Usage Example

```python
import CASSIA
from CASSIA import (
    MarkerValidationError,
    TemperatureValidationError,
    APIValidationError
)

try:
    CASSIA.runCASSIA_batch(
        marker=invalid_markers,
        temperature=1.5,  # Invalid
        model="unknown-model",
        tissue="brain",
        species="human"
    )
except MarkerValidationError as e:
    print(f"Marker data error: {e}")
except TemperatureValidationError as e:
    print(f"Temperature out of range: {e}")
except APIValidationError as e:
    print(f"API authentication failed: {e}")
except CASSIA.CASSIAValidationError as e:
    print(f"General validation error: {e}")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:69-81]()

---

## Function Import Patterns

### Natural Language to Code Entity Mapping

The following diagram maps common analysis tasks to specific function calls:

```mermaid
graph TB
    subgraph "Task: Annotate Single Cluster"
        T1["I want to annotate<br/>one cluster"]
        T1 --> F1["CASSIA.runCASSIA()"]
    end
    
    subgraph "Task: Annotate All Clusters"
        T2["I want to annotate<br/>all clusters in parallel"]
        T2 --> F2["CASSIA.runCASSIA_batch()"]
    end
    
    subgraph "Task: Complete Pipeline"
        T3["I want annotation +<br/>scoring + refinement"]
        T3 --> F3["CASSIA.runCASSIA_pipeline()"]
    end
    
    subgraph "Task: Assess Quality"
        T4["I want to evaluate<br/>annotation quality"]
        T4 --> F4["CASSIA.runCASSIA_score_batch()"]
    end
    
    subgraph "Task: Improve Low Scores"
        T5["I want to refine<br/>low-scoring annotations"]
        T5 --> F5["CASSIA.runCASSIA_annotationboost()"]
    end
    
    subgraph "Task: Group Cell Types"
        T6["I want to merge detailed<br/>types into broader categories"]
        T6 --> F6["CASSIA.merge_annotations()"]
    end
    
    subgraph "Task: Check Consistency"
        T7["I want to run multiple<br/>times for consistency"]
        T7 --> F7["CASSIA.runCASSIA_n_times()"]
    end
    
    subgraph "Task: Analyze Sub-populations"
        T8["I want to analyze<br/>subclusters within a cluster"]
        T8 --> F8["CASSIA.runCASSIA_subclusters()"]
    end
```

**Diagram: Mapping Analysis Tasks to CASSIA Functions**

**Sources:** [CASSIA_python/CASSIA/__init__.py:25-245](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:1-156]()

---

## Data Flow: From Import to Results

```mermaid
flowchart LR
    subgraph "User Code"
        Import["import CASSIA"]
        LoadData["markers = CASSIA.loadmarker()"]
        SetKey["CASSIA.set_api_key()"]
        RunAnalysis["CASSIA.runCASSIA_batch()"]
    end
    
    subgraph "__init__.py Exports"
        ExportLoad["loadmarker<br/>from core.marker_utils"]
        ExportKey["set_api_key<br/>from engine.tools_function"]
        ExportBatch["runCASSIA_batch<br/>from engine.tools_function"]
    end
    
    subgraph "Internal Modules"
        MarkerUtils["core/marker_utils.py<br/>Load built-in datasets"]
        ToolsFunc["engine/tools_function.py<br/>Batch processing logic"]
        MainFunc["engine/main_function_code.py<br/>Core annotation logic"]
        LLMUtils["core/llm_utils.py<br/>LLM API calls"]
    end
    
    subgraph "Outputs"
        CSV["*_summary.csv"]
        JSON["*_conversations.json"]
        HTML["*_report.html"]
    end
    
    Import --> ExportLoad
    Import --> ExportKey
    Import --> ExportBatch
    
    LoadData --> ExportLoad
    ExportLoad --> MarkerUtils
    
    SetKey --> ExportKey
    ExportKey --> ToolsFunc
    
    RunAnalysis --> ExportBatch
    ExportBatch --> ToolsFunc
    ToolsFunc --> MainFunc
    MainFunc --> LLMUtils
    
    ToolsFunc --> CSV
    ToolsFunc --> JSON
    ToolsFunc --> HTML
```

**Diagram: Data Flow from User Import to Output Files**

**Sources:** [CASSIA_python/CASSIA/__init__.py:25-42](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:81-152]()

---

## Version and Metadata

The package version and metadata are defined in multiple locations for consistency:

| File | Purpose | Version Definition |
|------|---------|-------------------|
| `setup.py` | Installation configuration | `version="0.3.18"` at [CASSIA_python/setup.py:5]() |
| `__init__.py` | Runtime version | `__version__ = "0.3.18"` at [CASSIA_python/CASSIA/__init__.py:4]() |
| `PKG-INFO` | Package metadata | `Version: 0.3.18` at [CASSIA_python/CASSIA.egg-info/PKG-INFO:3]() |

### Checking Package Version

```python
import CASSIA

print(CASSIA.__version__)
# Output: 0.3.18
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:4](), [CASSIA_python/setup.py:5](), [CASSIA_python/CASSIA.egg-info/PKG-INFO:3]()

---

## Next Steps

- For detailed information about internal module organization and code structure, see [Python Package Structure](#4.1)
- For comprehensive API documentation with parameter descriptions and examples, see [Python API Reference](#4.2)
- For analysis workflow examples, see [Analysis Workflows](#7)
- For integration with Scanpy/AnnData objects, see [Data Formats](#10.1)

---