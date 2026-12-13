# Python Package Structure

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/R/data.R](CASSIA_R/R/data.R)
- [CASSIA_R/R/model_settings.R](CASSIA_R/R/model_settings.R)
- [CASSIA_R/inst/python/CASSIA/__init__.py](CASSIA_R/inst/python/CASSIA/__init__.py)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_python/CASSIA.egg-info/PKG-INFO](CASSIA_python/CASSIA.egg-info/PKG-INFO)
- [CASSIA_python/CASSIA.egg-info/SOURCES.txt](CASSIA_python/CASSIA.egg-info/SOURCES.txt)
- [CASSIA_python/CASSIA.egg-info/requires.txt](CASSIA_python/CASSIA.egg-info/requires.txt)
- [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)
- [CASSIA_python/setup.py](CASSIA_python/setup.py)

</details>



## Purpose and Scope

This document describes the internal organization of the CASSIA Python package, detailing its module structure, import patterns, and architectural decisions. It covers the directory layout, the role of each submodule, how the public API is constructed, and patterns for handling circular dependencies.

For information about using the Python API, see [Python API Reference](#4.2). For details about R package integration, see [R-Python Bridge Architecture](#5.1).

---

## Package Entry Point and Public API

The CASSIA package uses a centralized re-export pattern in [CASSIA_python/CASSIA/__init__.py:1-347]() to provide a flat, backward-compatible API while maintaining internal modularity. The `__init__.py` file serves three purposes:

1. **Backward Compatibility Layer**: Re-exports all public functions from reorganized submodules so existing code continues to work
2. **Selective Importing**: Uses try-except blocks to handle optional dependencies gracefully
3. **Module Availability Tracking**: Maintains `_module_availability` and `_import_errors` dictionaries for diagnostics

### Public API Construction Pattern

```mermaid
graph TD
    Init["__init__.py<br/>Package Entry Point"]
    
    subgraph "Core Exports (Always Available)"
        CoreFuncs["engine.tools_function<br/>runCASSIA, runCASSIA_batch"]
        MainCode["engine.main_function_code<br/>Analysis internals"]
        MarkerUtils["core.marker_utils<br/>loadmarker, split_markers"]
        LLMUtils["core.llm_utils<br/>call_llm"]
        ModelSettings["core.model_settings<br/>ModelSettings, resolve_model_name"]
        Validation["core.validation<br/>validate_* functions"]
        Exceptions["core.exceptions<br/>CASSIAValidationError, etc."]
        GeneID["core.gene_id_converter<br/>convert_gene_ids"]
        Scoring["evaluation.scoring<br/>runCASSIA_score_batch"]
    end
    
    subgraph "Optional Exports (Graceful Degradation)"
        Reports["reports.generate_reports<br/>generate_html_report"]
        Pipeline["pipeline.pipeline<br/>runCASSIA_pipeline"]
        AnnotBoost["agents.annotation_boost<br/>runCASSIA_annotationboost"]
        Merging["agents.merging<br/>merge_annotations"]
        Uncertainty["agents.uncertainty<br/>runCASSIA_n_times"]
        Subcluster["agents.subclustering<br/>runCASSIA_subclusters"]
        RefAgent["agents.reference_agent<br/>ReferenceAgent"]
        Comparison["comparison<br/>symphonyCompare"]
        AnnData["core.anndata_utils<br/>add_cassia_to_anndata"]
    end
    
    Init --> CoreFuncs
    Init --> MainCode
    Init --> MarkerUtils
    Init --> LLMUtils
    Init --> ModelSettings
    Init --> Validation
    Init --> Exceptions
    Init --> GeneID
    Init --> Scoring
    
    Init -.optional.-> Reports
    Init -.optional.-> Pipeline
    Init -.optional.-> AnnotBoost
    Init -.optional.-> Merging
    Init -.optional.-> Uncertainty
    Init -.optional.-> Subcluster
    Init -.optional.-> RefAgent
    Init -.optional.-> Comparison
    Init -.optional.-> AnnData
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:1-347]()

### Module Availability Tracking

The package tracks which optional modules loaded successfully using three helper functions:

| Function | Purpose | Returns |
|----------|---------|---------|
| `get_available_modules()` | Get dictionary of module availability | `dict[str, bool]` |
| `get_import_errors()` | Get error messages for failed imports | `dict[str, str]` |
| `check_module_available(module_name)` | Check specific module availability | `bool` |

**Example:**
```python
from CASSIA import check_module_available

if check_module_available('pipeline'):
    from CASSIA import runCASSIA_pipeline
else:
    print("Pipeline module not available")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:296-344]()

---

## Directory Structure and Module Hierarchy

The package follows a layered architecture with clear separation of concerns:

```mermaid
graph TB
    subgraph "CASSIA Package Root"
        Init["__init__.py<br/>Public API"]
        Setup["setup.py<br/>Package Metadata"]
        Data["data/<br/>CSV examples"]
    end
    
    subgraph "Engine Layer (Core Analysis)"
        Tools["engine/tools_function.py<br/>runCASSIA, runCASSIA_batch"]
        Main["engine/main_function_code.py<br/>LLM calling logic"]
    end
    
    subgraph "Core Layer (Utilities)"
        LLM["core/llm_utils.py<br/>call_llm unified interface"]
        Models["core/model_settings.py<br/>ModelSettings class"]
        Valid["core/validation.py<br/>Input validation"]
        Except["core/exceptions.py<br/>Custom exceptions"]
        Marker["core/marker_utils.py<br/>Marker processing"]
        GeneConv["core/gene_id_converter.py<br/>Gene ID conversion"]
        APIVal["core/api_validation.py<br/>API key validation"]
        Progress["core/progress_tracker.py<br/>BatchProgressTracker"]
        Utils["core/utils.py<br/>Utility functions"]
        Log["core/logging_config.py<br/>Logger configuration"]
        AnnData["core/anndata_utils.py<br/>Scanpy integration"]
    end
    
    subgraph "Agents Layer (Specialized Analysis)"
        Boost["agents/annotation_boost/<br/>annotation_boost.py"]
        Merge["agents/merging/<br/>merging_annotation.py"]
        Uncertain["agents/uncertainty/<br/>Uncertainty_quantification.py"]
        Sub["agents/subclustering/<br/>subclustering.py"]
        Ref["agents/reference_agent/<br/>reference_agent.py"]
    end
    
    subgraph "Evaluation Layer"
        Score["evaluation/scoring.py<br/>Quality scoring"]
        Compare["evaluation/cell_type_comparison.py<br/>compareCelltypes"]
    end
    
    subgraph "Pipeline Layer"
        Pipe["pipeline/pipeline.py<br/>runCASSIA_pipeline"]
    end
    
    subgraph "Reports Layer"
        RepGen["reports/generate_reports.py<br/>HTML generation"]
        RepBatch["reports/generate_batch_report.py<br/>Batch reports"]
        RepUQ["reports/generate_report_uncertainty.py<br/>UQ reports"]
    end
    
    subgraph "Optional Modules"
        Comp["comparison/symphony_compare.py<br/>Multi-model comparison"]
        Hyp["hypothesis/hypothesis_generation.py<br/>Hypothesis testing"]
        Img["imaging/llm_image.py<br/>Image analysis"]
    end
    
    Init --> Tools
    Init --> Main
    Init --> LLM
    Init --> Models
    
    Tools --> Main
    Tools --> LLM
    Tools --> Models
    Tools --> Valid
    Tools --> Marker
    
    Main --> LLM
    
    Boost --> LLM
    Boost --> Models
    Merge --> LLM
    Uncertain --> Tools
    Sub --> LLM
    
    Pipe --> Tools
    Pipe --> Score
    Pipe --> Boost
    Pipe --> Merge
    
    Score --> Tools
```

**Sources:** [CASSIA_python/CASSIA.egg-info/SOURCES.txt:1-67](), [CASSIA_python/CASSIA/__init__.py:1-347]()

---

## Core Module Detailed Structure

### Engine Module (`engine/`)

The engine module contains the primary analysis orchestration logic:

| File | Key Classes/Functions | Purpose |
|------|----------------------|---------|
| `tools_function.py` | `runCASSIA()`, `runCASSIA_batch()`, `runCASSIA_with_reference()`, `set_api_key()` | High-level API functions that users call directly |
| `main_function_code.py` | `run_cell_type_analysis()`, `run_cell_type_analysis_claude()`, `run_cell_type_analysis_openrouter()`, `run_cell_type_analysis_custom()` | Provider-specific LLM calling implementations |

**Key Pattern**: The engine uses a delegation pattern where `tools_function.py` provides the user-facing API and delegates to `main_function_code.py` for actual LLM interactions.

**Sources:** [CASSIA_python/CASSIA/engine/tools_function.py:1-50]()

### Core Module (`core/`)

The core module provides shared utilities used throughout the package:

```mermaid
graph LR
    subgraph "Core Infrastructure"
        LLMUtils["llm_utils.py<br/>call_llm()"]
        ModelSet["model_settings.py<br/>ModelSettings"]
        Valid["validation.py<br/>validate_*()"]
        Except["exceptions.py<br/>CASSIAValidationError"]
    end
    
    subgraph "Data Processing"
        Marker["marker_utils.py<br/>loadmarker()<br/>split_markers()<br/>get_top_markers()"]
        GeneID["gene_id_converter.py<br/>convert_gene_ids()<br/>convert_dataframe_gene_ids()"]
    end
    
    subgraph "Integration"
        AnnData["anndata_utils.py<br/>add_cassia_to_anndata()"]
        APIVal["api_validation.py<br/>validate_api_keys()"]
    end
    
    subgraph "Utilities"
        Progress["progress_tracker.py<br/>BatchProgressTracker"]
        Utils["utils.py<br/>safe_get()<br/>natural_sort_key()"]
        Log["logging_config.py<br/>get_logger()"]
    end
    
    LLMUtils --> ModelSet
    Valid --> Except
    Marker --> GeneID
```

#### LLM Utilities (`core/llm_utils.py`)

Provides a unified `call_llm()` function that abstracts over different LLM providers:

- **Supported Providers**: OpenAI, Anthropic, OpenRouter, custom OpenAI-compatible endpoints
- **Reasoning Support**: Handles extended thinking modes for compatible models
- **Retry Logic**: Built-in exponential backoff for transient failures

**Sources:** [CASSIA_python/CASSIA/__init__.py:46-47]()

#### Model Settings (`core/model_settings.py`)

The `ModelSettings` class manages model configuration and resolution:

```mermaid
classDiagram
    class ModelSettings {
        +config_path: Path
        +settings: Dict
        +resolve_model_name(model_name, provider) Tuple[str, str]
        +get_available_tiers() list
        +get_available_aliases(provider) Dict
        +get_agent_default(agent, provider) Dict
        +get_pipeline_defaults(provider) Dict
    }
    
    class TierShortcuts {
        best
        balanced
        fast
        recommended
    }
    
    class Aliases {
        gpt → gpt-5.1
        claude → claude-sonnet-4.5
        gemini → gemini-2.5-flash
        sonnet → claude-3.5-sonnet
    }
    
    ModelSettings --> TierShortcuts
    ModelSettings --> Aliases
```

**Resolution Priority:**
1. Tier shortcuts (best/balanced/fast/recommended)
2. Provider-specific aliases (gpt, claude, gemini)
3. Global aliases (sonnet, opus, haiku)
4. Pass-through (exact model name)

**Sources:** [CASSIA_python/CASSIA/core/model_settings.py:1-400]()

#### Validation System (`core/validation.py` + `core/exceptions.py`)

Implements fail-fast input validation with custom exception hierarchy:

```mermaid
graph TD
    Base["CASSIAValidationError<br/>Base Exception"]
    
    Base --> Marker["MarkerValidationError"]
    Base --> Temp["TemperatureValidationError"]
    Base --> Prov["ProviderValidationError"]
    Base --> Model["ModelValidationError"]
    Base --> Tissue["TissueSpeciesValidationError"]
    Base --> Batch["BatchParameterValidationError"]
    Base --> API["APIValidationError"]
```

**Validation Functions:**
- `validate_runCASSIA_inputs()` - Single cluster analysis
- `validate_runCASSIA_batch_inputs()` - Batch analysis
- `validate_runCASSIA_with_reference_inputs()` - Reference-enhanced analysis
- `validate_runCASSIA_uncertainty_inputs()` - Uncertainty quantification

**Sources:** [CASSIA_python/CASSIA/__init__.py:69-94]()

#### Marker Utilities (`core/marker_utils.py`)

Handles marker gene data loading and processing:

| Function | Purpose |
|----------|---------|
| `loadmarker(marker_type)` | Load built-in example datasets |
| `list_available_markers()` | List available example files |
| `split_markers(marker, n_clusters)` | Split single DataFrame into per-cluster lists |
| `get_top_markers(marker, n_genes)` | Extract top N markers by ranking |

**Sources:** [CASSIA_python/CASSIA/__init__.py:42](), [CASSIA_python/CASSIA/engine/tools_function.py:138-143]()

---

## Agent Module Architecture

The agents implement specialized analysis capabilities, each following a similar structural pattern:

```mermaid
graph TB
    subgraph "Agent Structure Pattern"
        Entry["Public Entry Function<br/>runCASSIA_*()"]
        Prompt["Prompt Constructor<br/>construct_prompt_*()"]
        LLMCall["LLM Caller<br/>agent_specific_call()"]
        Parse["Response Parser<br/>extract_*_results()"]
        Output["Result Writer<br/>write_results_*()"]
    end
    
    Entry --> Prompt
    Prompt --> LLMCall
    LLMCall --> Parse
    Parse --> Output
    
    subgraph "Shared Dependencies"
        LLMUtils["core.llm_utils.call_llm()"]
        ModelDef["core.model_settings.get_agent_default()"]
    end
    
    LLMCall --> LLMUtils
    Entry --> ModelDef
```

### Annotation Boost Agent (`agents/annotation_boost/`)

Implements iterative refinement with gene checking:

**Key Functions:**
- `runCASSIA_annotationboost()` - Main entry point for boost analysis
- `summarize_conversation_history()` - Compresses prior annotation for context
- `prompt_hypothesis_generator()` - Breadth-first search strategy
- `prompt_hypothesis_generator_depth_first()` - Depth-first search strategy
- `iterative_marker_analysis()` - Core iteration loop with `<check_genes>` tag parsing
- `get_marker_info()` - Fetches gene expression data on-demand

**Iteration Pattern:**
1. Generate hypothesis from current evidence
2. Request additional genes using `<check_genes>TAG</check_genes>`
3. Parse requested genes from LLM response
4. Fetch gene expression data
5. Provide data back to LLM
6. Continue until "FINAL ANNOTATION COMPLETED"

**Sources:** [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:1-700]()

### Uncertainty Quantification Agent (`agents/uncertainty/`)

Runs multiple parallel analyses to assess annotation robustness:

**Key Functions:**
- `runCASSIA_n_times()` - Run N single-cluster analyses in parallel
- `runCASSIA_batch_n_times()` - Run N batch analyses in parallel
- `runCASSIA_similarity_score_batch()` - Compute consensus scores
- `parse_results_to_dict()` - Extract cell types with regex patterns

**Lazy Import Pattern:**
```python
def _get_runCASSIA():
    """Lazy import to avoid circular dependencies."""
    try:
        from CASSIA.engine.tools_function import runCASSIA
        return runCASSIA
    except ImportError:
        # Try alternative import paths
```

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:1-100]()

### Subclustering Agent (`agents/subclustering/`)

Analyzes sub-populations within major clusters:

**Key Functions:**
- `runCASSIA_subclusters()` - Single subclustering run
- `runCASSIA_n_subcluster()` - Multiple parallel subclustering runs with ThreadPoolExecutor
- `annotate_subclusters()` - Core annotation logic
- `extract_subcluster_results_with_llm()` - XML-based response parsing

**XML Response Format:**
```xml
<cluster id="1">
  <celltype1>first cell type</celltype1>
  <celltype2>second cell type</celltype2>
  <reason>explanation</reason>
</cluster>
```

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:1-300]()

### Merging Agent (`agents/merging/`)

Hierarchically groups similar cell types at multiple granularity levels:

**Granularity Levels:**
- `broad` - General categories (e.g., "T cells", "Myeloid cells")
- `detailed` - Intermediate groups (e.g., "CD4+ T cells", "CD8+ T cells")
- `very_detailed` - Specific types (e.g., "Naive CD4+ T cells", "Memory CD8+ T cells")

**Key Functions:**
- `merge_annotations()` - Merge specific clusters at one level
- `merge_annotations_all()` - Merge all clusters at one level

**Sources:** [CASSIA_python/CASSIA/__init__.py:189-191]()

### Reference Agent (`agents/reference_agent/`)

Intelligently retrieves literature references for complex cases:

**Components:**
- `reference_agent.py` - Main `ReferenceAgent` class
- `complexity_scorer.py` - Assesses marker complexity to decide if references needed
- `reference_selector.py` - Selects relevant references
- `section_extractor.py` - Extracts pertinent sections from literature

**Workflow:**
1. `assess_complexity_step1()` - Score marker complexity (0-100)
2. Compare to threshold (default: 40)
3. If complex: `select_references_step2()` - Retrieve literature
4. `format_reference_for_prompt()` - Inject into annotation prompt

**Sources:** [CASSIA_python/CASSIA/__init__.py:229-244]()

---

## Circular Dependency Prevention

The package uses several patterns to prevent circular imports:

### 1. Lazy Import Functions

Agents avoid circular dependencies by deferring imports until needed:

```mermaid
graph LR
    Agent["Agent Module"] --> LazyFunc["_get_runCASSIA()"]
    LazyFunc --> ImportTime["Import at call time"]
    ImportTime --> EngineFunc["engine.tools_function.runCASSIA"]
```

**Example from Uncertainty Quantification:**
```python
def _get_runCASSIA():
    """Lazy import of runCASSIA to avoid circular imports."""
    try:
        from CASSIA.engine.tools_function import runCASSIA
        return runCASSIA
    except ImportError:
        # Fallback import paths
```

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:22-33]()

### 2. Try-Except Import Chains

Modules attempt multiple import paths in priority order:

```python
try:
    from CASSIA.core.llm_utils import call_llm  # Installed package
except ImportError:
    try:
        from ...core.llm_utils import call_llm  # Relative import
    except ImportError:
        from llm_utils import call_llm  # Direct import (dev mode)
```

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:12-18]()

### 3. Conditional Imports at Package Level

`__init__.py` uses try-except for optional modules, storing availability:

```python
try:
    from .pipeline.pipeline import runCASSIA_pipeline
    _module_availability['pipeline'] = True
except ImportError as e:
    _module_availability['pipeline'] = False
    _import_errors['pipeline'] = str(e)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:164-169]()

---

## Supporting Modules

### Pipeline Module (`pipeline/pipeline.py`)

Implements the unified "fast mode" workflow:

**Stages in `runCASSIA_pipeline()`:**
1. **Annotation Stage**: Batch analysis via `runCASSIA_batch()`
2. **Scoring Stage**: Quality assessment via `runCASSIA_score_batch()`
3. **Boost Stage**: Iterative refinement for low-scoring clusters via `runCASSIA_annotationboost()`
4. **Merge Stage**: Hierarchical grouping via `merge_annotations_all()`

Each stage uses agent-specific default models from `ModelSettings.get_pipeline_defaults()`.

**Sources:** [CASSIA_python/CASSIA/__init__.py:164-169]()

### Evaluation Module (`evaluation/`)

Provides quality assessment and comparison tools:

| File | Key Functions | Purpose |
|------|---------------|---------|
| `scoring.py` | `runCASSIA_score_batch()`, `extract_score_and_reasoning()` | Assign 0-100 quality scores |
| `cell_type_comparison.py` | `compareCelltypes()` | Compare annotations across methods |

**Scoring System:**
- 90-100: High confidence
- 76-89: Good confidence
- <75: Needs boost

**Sources:** [CASSIA_python/CASSIA/__init__.py:108-117]()

### Reports Module (`reports/`)

Generates HTML, CSV, and JSON outputs:

| File | Key Functions | Output Format |
|------|---------------|---------------|
| `generate_reports.py` | `generate_analysis_html_report()`, `generate_html_report()` | Interactive HTML with conversation history |
| `generate_batch_report.py` | `generate_batch_html_report_from_data()` | Batch summary HTML |
| `generate_report_uncertainty.py` | `generate_uq_html_report()` | Uncertainty quantification visualizations |

**HTML Report Features:**
- Cluster navigation
- Conversation history tooltips
- Quality score displays
- Marker validation details

**Sources:** [CASSIA_python/CASSIA/__init__.py:132-159]()

---

## Dependency Management

### Required Dependencies

From [CASSIA_python/setup.py:11-20]():

```python
install_requires=[
    "numpy>=1.21.0",
    "pandas>=1.3.0",
    "openai>=1.0.0",
    "anthropic>=0.3.0",
    "requests>=2.25.0",
    "matplotlib>=3.3.0",
    "seaborn>=0.11.0",
    "mygene>=3.2.0",
]
```

### Optional Dependencies

| Module | Requirement | Purpose |
|--------|-------------|---------|
| `anndata_utils.py` | `scanpy` | Scanpy/AnnData integration |
| `reference_agent/` | `CASSIA_rag` package | Literature retrieval (RAG) |
| `comparison/` | Additional models | Multi-model comparison |
| `imaging/` | Vision-capable LLMs | Image analysis |

**Sources:** [CASSIA_python/setup.py:1-42](), [CASSIA_python/CASSIA/__init__.py:284-289]()

---

## Module Import Map

This diagram shows the actual import dependencies between modules:

```mermaid
graph TD
    subgraph "__init__.py Public Exports"
        Init["__init__.py"]
    end
    
    subgraph "Engine (Core Analysis)"
        ToolsFunc["engine.tools_function"]
        MainFunc["engine.main_function_code"]
    end
    
    subgraph "Core (Infrastructure)"
        LLMUtils["core.llm_utils"]
        ModelSet["core.model_settings"]
        Valid["core.validation"]
        Marker["core.marker_utils"]
        GeneID["core.gene_id_converter"]
        APIVal["core.api_validation"]
        Progress["core.progress_tracker"]
    end
    
    subgraph "Agents"
        BoostAgent["agents.annotation_boost"]
        MergeAgent["agents.merging"]
        UncertAgent["agents.uncertainty"]
        SubAgent["agents.subclustering"]
        RefAgent["agents.reference_agent"]
    end
    
    subgraph "Evaluation"
        Scoring["evaluation.scoring"]
    end
    
    subgraph "Pipeline"
        Pipe["pipeline.pipeline"]
    end
    
    Init --> ToolsFunc
    Init --> MainFunc
    Init --> LLMUtils
    Init --> ModelSet
    Init --> Valid
    Init --> Marker
    Init --> Scoring
    Init --> Pipe
    Init --> BoostAgent
    Init --> MergeAgent
    Init --> UncertAgent
    Init --> SubAgent
    Init --> RefAgent
    
    ToolsFunc --> MainFunc
    ToolsFunc --> LLMUtils
    ToolsFunc --> ModelSet
    ToolsFunc --> Valid
    ToolsFunc --> Marker
    ToolsFunc --> GeneID
    ToolsFunc --> APIVal
    ToolsFunc --> Progress
    ToolsFunc --> MergeAgent
    ToolsFunc --> RefAgent
    
    MainFunc --> LLMUtils
    
    BoostAgent --> LLMUtils
    BoostAgent --> ModelSet
    BoostAgent --> GeneID
    
    MergeAgent --> LLMUtils
    MergeAgent --> ModelSet
    
    UncertAgent -.lazy import.-> ToolsFunc
    UncertAgent --> LLMUtils
    UncertAgent --> ModelSet
    
    SubAgent --> LLMUtils
    SubAgent --> ModelSet
    SubAgent -.lazy import.-> Marker
    
    RefAgent --> LLMUtils
    
    Scoring --> ToolsFunc
    
    Pipe --> ToolsFunc
    Pipe --> Scoring
    Pipe --> BoostAgent
    Pipe --> MergeAgent
    Pipe --> ModelSet
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:1-347](), [CASSIA_python/CASSIA/engine/tools_function.py:1-50](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:1-100]()

---

## R Package Integration Points

The R package bundles the complete Python package in [CASSIA_R/inst/python/CASSIA/]() with identical structure:

```mermaid
graph LR
    RFunc["R Function<br/>runCASSIA_batch()"]
    Retic["reticulate Bridge"]
    PyModule["inst/python/CASSIA/<br/>Python Package"]
    PyFunc["python: runCASSIA_batch()"]
    
    RFunc --> Retic
    Retic --> PyModule
    PyModule --> PyFunc
```

The bundled Python code is structurally identical to the standalone Python package, ensuring consistent behavior across interfaces.

**Sources:** [CASSIA_R/inst/python/CASSIA/__init__.py:1-347](), [CASSIA_R/NAMESPACE:1-59]()

---