# Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.claude/settings.local.json](.claude/settings.local.json)
- [CASSIA_R/R/data.R](CASSIA_R/R/data.R)
- [CASSIA_R/R/model_settings.R](CASSIA_R/R/model_settings.R)
- [CASSIA_R/inst/python/CASSIA/__init__.py](CASSIA_R/inst/python/CASSIA/__init__.py)
- [CASSIA_python/CASSIA.egg-info/PKG-INFO](CASSIA_python/CASSIA.egg-info/PKG-INFO)
- [CASSIA_python/CASSIA.egg-info/SOURCES.txt](CASSIA_python/CASSIA.egg-info/SOURCES.txt)
- [CASSIA_python/CASSIA.egg-info/requires.txt](CASSIA_python/CASSIA.egg-info/requires.txt)
- [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py)
- [CASSIA_python/README.md](CASSIA_python/README.md)
- [CASSIA_python/logo.png](CASSIA_python/logo.png)
- [CASSIA_python/logo2.png](CASSIA_python/logo2.png)
- [CASSIA_python/setup.py](CASSIA_python/setup.py)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg)
- [docs/README.md](docs/README.md)
- [docs/README_CN.md](docs/README_CN.md)
- [docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx](docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx)
- [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts](docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts)
- [docs/finallogo.png](docs/finallogo.png)

</details>



## Purpose and Scope

This document provides a high-level overview of the CASSIA (Collaborative Agent System for Single-cell Interpretable Annotation) codebase architecture. It describes what CASSIA is, the problem it solves, and how the system is organized across three deployment modes: Python package, R package, and web application.

For installation instructions, see [Installation and Setup](#2). For conceptual explanations of cell type annotation and the multi-agent approach, see [Core Concepts](#3). For detailed API references, see [Python API Reference](#4.2) or the R package documentation in [R Package](#5).

**Sources:** [docs/README.md:1-181](), [docs/README_CN.md:1-173](), [CASSIA_python/README.md:1-66]()

## What is CASSIA?

CASSIA is a tool for automated single-cell RNA-seq cell type annotation using Large Language Models (LLMs) in a multi-agent framework. It processes marker gene data from tools like Seurat's `FindAllMarkers` or Scanpy's `rank_genes_groups` and produces cell type annotations with quality scores and detailed reasoning.

The system is **reference-free** (does not require labeled reference datasets) and **interpretable** (provides reasoning for each annotation). CASSIA supports multiple LLM providers (OpenAI, Anthropic, OpenRouter, custom providers, and local LLMs) and multiple species.

**Key capabilities:**
- Cell type annotation with reasoning and validation
- Quality scoring (0-100 scale) for annotation reliability
- Optional refinement agents for low-quality annotations
- Uncertainty quantification through multiple iterations
- Subclustering analysis for heterogeneous populations
- Hierarchical merging of annotations

**Sources:** [docs/README.md:9-17](), [CASSIA_python/CASSIA.egg-info/PKG-INFO:38-52]()

## Three Deployment Modes

CASSIA provides three interfaces to the same core analysis engine:

| Mode | Interface | Primary Users | Key Features |
|------|-----------|---------------|--------------|
| **Python Package** | `pip install CASSIA` | Python/Scanpy users | Direct API access, full programmatic control |
| **R Package** | `devtools::install_github()` | R/Seurat users | Seamless Seurat integration, R-native interface |
| **Web Application** | https://cassia.bio | All users | No installation, interactive UI, limited to core features |

All three modes share the same Python core implementation located in the `CASSIA/engine/` and `CASSIA/agents/` directories. The R package uses `reticulate` to call the Python code, and the web application dynamically imports Python functions on the server side.

**Sources:** [docs/README.md:12-14](), [CASSIA_python/__init__.py:1-347](), [CASSIA_R/inst/python/CASSIA/__init__.py:1-347]()

## Package Structure

```mermaid
graph TB
    subgraph "Python Package (pip install CASSIA)"
        PyInit["__init__.py<br/>Exports all public APIs"]
        PyEngine["engine/<br/>tools_function.py<br/>main_function_code.py"]
        PyCore["core/<br/>llm_utils.py<br/>model_settings.py<br/>validation.py"]
        PyAgents["agents/<br/>annotation_boost/<br/>merging/<br/>uncertainty/<br/>subclustering/"]
        PyEval["evaluation/<br/>scoring.py<br/>cell_type_comparison.py"]
        PyReports["reports/<br/>generate_reports.py<br/>generate_batch_report.py"]
    end
    
    subgraph "R Package (CASSIA_R)"
        RWrapper["R/*.R<br/>Wrapper functions"]
        RData["inst/extdata/<br/>Example datasets"]
        RBundled["inst/python/CASSIA/<br/>Bundled Python package"]
    end
    
    subgraph "Web Application (docs/cassia_javascript)"
        WebPages["app/[locale]/page.tsx<br/>Next.js pages"]
        WebComponents["components/<br/>React components"]
        WebStores["lib/stores/<br/>Zustand state management"]
        WebAPI["API routes<br/>Server-side logic"]
    end
    
    PyInit --> PyEngine
    PyInit --> PyCore
    PyInit --> PyAgents
    PyInit --> PyEval
    PyInit --> PyReports
    
    RWrapper --> RBundled
    RBundled -.identical to.-> PyInit
    
    WebAPI -.imports.-> PyEngine
    WebPages --> WebComponents
    WebComponents --> WebStores
```

**Diagram: CASSIA Package Organization**

The Python package is the canonical implementation. The R package bundles an identical copy of the Python code in `inst/python/CASSIA/` and provides R wrapper functions that call Python via `reticulate`. The web application imports Python functions server-side through Next.js API routes.

**Sources:** [CASSIA_python/__init__.py:1-347](), [CASSIA_R/inst/python/CASSIA/__init__.py:1-347](), [CASSIA_python/CASSIA.egg-info/SOURCES.txt:1-67]()

## Core Analysis Functions

```mermaid
graph LR
    Input["Marker Gene Data<br/>(CSV/DataFrame)"]
    
    subgraph "Entry Points"
        runCASSIA["runCASSIA()<br/>Single cluster"]
        runCASSIA_batch["runCASSIA_batch()<br/>Multiple clusters<br/>parallel"]
        runCASSIA_pipeline["runCASSIA_pipeline()<br/>Full pipeline with<br/>scoring + boost"]
    end
    
    subgraph "Core Engine"
        AnnotAgent["annotation_agent<br/>in main_function_code.py"]
        Validator["validator_v0/v1<br/>Consistency checking"]
        Formatter["Formatting<br/>JSON extraction"]
    end
    
    subgraph "Optional Agents"
        Scorer["runCASSIA_score_batch<br/>Quality scoring"]
        Booster["runCASSIA_annotationboost<br/>Iterative refinement"]
        UQ["runCASSIA_n_times<br/>Uncertainty quantification"]
        SC["runCASSIA_subclusters<br/>Sub-population analysis"]
        Merge["merge_annotations<br/>Hierarchical grouping"]
    end
    
    Output["Results + Reports<br/>CSV, HTML, JSON"]
    
    Input --> runCASSIA
    Input --> runCASSIA_batch
    Input --> runCASSIA_pipeline
    
    runCASSIA --> AnnotAgent
    runCASSIA_batch --> AnnotAgent
    runCASSIA_pipeline --> AnnotAgent
    
    AnnotAgent --> Validator
    Validator --> Formatter
    
    Formatter --> Output
    Formatter --> Scorer
    Scorer --> Booster
    Booster --> Merge
    
    runCASSIA --> UQ
    runCASSIA --> SC
```

**Diagram: Core Analysis Functions and Data Flow**

The main entry points are `runCASSIA` (single cluster), `runCASSIA_batch` (parallel batch), and `runCASSIA_pipeline` (integrated workflow). All routes go through the annotation agent, validator, and formatter. The pipeline mode adds automatic quality scoring and optional annotation boost for low-quality results.

**Sources:** [CASSIA_python/__init__.py:24-37](), [CASSIA_python/engine/tools_function.py](), [CASSIA_python/engine/main_function_code.py]()

## Multi-Agent Architecture

```mermaid
graph TB
    subgraph "Core Pipeline (Always Executed)"
        Ann["Annotation Agent<br/>main_function_code.annotation_agent<br/>Prompt construction + LLM call"]
        Val["Validation Agent<br/>main_function_code.validator_v0/v1<br/>Consistency checking"]
        Form["Formatting Agent<br/>main_function_code.py<br/>JSON extraction"]
    end
    
    subgraph "Quality Assessment (Pipeline Mode)"
        Score["Scoring Agent<br/>evaluation/scoring.py<br/>runCASSIA_score_batch<br/>0-100 quality score"]
        Threshold{Score >= threshold?}
    end
    
    subgraph "Refinement (Conditional)"
        Boost["Annotation Boost Agent<br/>agents/annotation_boost/<br/>runCASSIA_annotationboost<br/>Iterative gene checking"]
    end
    
    subgraph "Optional Agents (Independent)"
        UQ["Uncertainty Quantification<br/>agents/uncertainty/<br/>runCASSIA_n_times<br/>Multiple iterations + consensus"]
        SC["Subclustering<br/>agents/subclustering/<br/>runCASSIA_subclusters<br/>Sub-population analysis"]
        Merge["Merging Agent<br/>agents/merging/<br/>merge_annotations<br/>Hierarchical grouping"]
        Ref["Reference Agent<br/>agents/reference_agent/<br/>RAG-based retrieval"]
    end
    
    Ann --> Val
    Val --> Form
    Form --> Score
    Score --> Threshold
    Threshold -->|No| Boost
    Threshold -->|Yes| Output[Final Results]
    Boost --> Output
    
    Form -.optional.-> UQ
    Form -.optional.-> SC
    Output -.optional.-> Merge
    Ann -.optional.-> Ref
```

**Diagram: Multi-Agent Framework Architecture**

The core pipeline (annotation → validation → formatting) is always executed. In pipeline mode, quality scoring determines whether annotation boost is needed. Optional agents (uncertainty quantification, subclustering, merging, reference) can be invoked independently or as part of larger workflows.

**Sources:** [CASSIA_python/__init__.py:108-244](), [CASSIA_python/agents/]()

## LLM Integration System

```mermaid
graph LR
    subgraph "Configuration Layer"
        ModelSettings["core/model_settings.py<br/>ModelSettings class<br/>resolve_model_name()<br/>get_recommended_model()"]
        JSON["model_settings.json<br/>Centralized config<br/>Aliases + tiers"]
        EnvVars["Environment Variables<br/>OPENAI_API_KEY<br/>ANTHROPIC_API_KEY<br/>OPENROUTER_API_KEY"]
    end
    
    subgraph "Call Layer"
        CallLLM["core/llm_utils.py<br/>call_llm()<br/>Unified interface"]
        APIValidation["core/api_validation.py<br/>validate_api_keys()<br/>Cache validation results"]
    end
    
    subgraph "Provider Routing"
        OpenRouter["OpenRouter API<br/>Multi-model gateway<br/>Most models"]
        OpenAI["OpenAI API<br/>gpt-* models"]
        Anthropic["Anthropic API<br/>claude-* models"]
        Custom["Custom Base URL<br/>DeepSeek, Qwen, etc."]
        Local["Local Endpoints<br/>Ollama, LM Studio"]
    end
    
    ModelSettings --> JSON
    ModelSettings --> CallLLM
    EnvVars --> APIValidation
    APIValidation --> CallLLM
    
    CallLLM --> OpenRouter
    CallLLM --> OpenAI
    CallLLM --> Anthropic
    CallLLM --> Custom
    CallLLM --> Local
```

**Diagram: LLM Integration Architecture**

The `ModelSettings` class in `core/model_settings.py` provides model resolution (aliases → actual model names) and recommendations. The `call_llm()` function in `core/llm_utils.py` routes requests to the appropriate provider. API key validation is cached to minimize redundant checks.

**Sources:** [CASSIA_python/__init__.py:56-64](), [CASSIA_python/core/model_settings.py](), [CASSIA_python/core/llm_utils.py](), [CASSIA_python/core/api_validation.py]()

## Cross-Platform Integration

```mermaid
graph TB
    subgraph "R Package Layer"
        RFunc["R/tools_function.R<br/>runCASSIA_batch()<br/>runCASSIA_pipeline()"]
        REnv["R/setup.R<br/>setup_cassia_env()<br/>check_python_available()"]
        Reticulate["reticulate::import_from_path<br/>Loads inst/python/CASSIA"]
    end
    
    subgraph "Bundled Python Code"
        PyBundled["inst/python/CASSIA/__init__.py<br/>Identical to pip package"]
        PyEngine["inst/python/CASSIA/engine/<br/>tools_function.py<br/>main_function_code.py"]
        PyAgents["inst/python/CASSIA/agents/<br/>All agent implementations"]
    end
    
    subgraph "Web Application Layer"
        WebFrontend["Next.js Frontend<br/>React Components<br/>Zustand Stores"]
        WebBackend["API Routes<br/>Server-side Python imports"]
        WebStores["lib/stores/<br/>api-key-store-simple.ts<br/>analysis-store.ts"]
    end
    
    subgraph "Shared Python Core"
        CoreEngine["engine/<br/>tools_function.py<br/>main_function_code.py"]
        CoreAgents["agents/<br/>All implementations"]
    end
    
    RFunc --> REnv
    REnv --> Reticulate
    Reticulate --> PyBundled
    PyBundled --> PyEngine
    PyBundled --> PyAgents
    
    PyEngine -.identical to.-> CoreEngine
    PyAgents -.identical to.-> CoreAgents
    
    WebFrontend --> WebStores
    WebFrontend --> WebBackend
    WebBackend -.dynamic import.-> CoreEngine
    WebBackend -.dynamic import.-> CoreAgents
```

**Diagram: Cross-Platform Integration Architecture**

The R package bundles a complete copy of the Python package in `inst/python/CASSIA/` and uses `reticulate` to call it. The web application imports Python functions server-side through Next.js API routes. Both R and web interfaces converge on the same Python core, ensuring identical analysis results.

**Sources:** [CASSIA_R/inst/python/CASSIA/__init__.py:1-347](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-455]()

## Data Flow Through the System

```mermaid
graph TD
    Input["Input: Marker Gene Data"]
    Format{Data Format?}
    
    Format -->|Seurat| Seurat["FindAllMarkers output<br/>cluster, gene, avg_log2FC, p_val"]
    Format -->|Scanpy| Scanpy["rank_genes_groups output<br/>names, scores, pvals"]
    Format -->|Simplified| Simple["Two-column CSV<br/>cluster, gene"]
    
    Seurat --> Preprocess["Preprocessing<br/>marker_utils.py<br/>Gene ID conversion<br/>Filtering + ranking"]
    Scanpy --> Preprocess
    Simple --> Preprocess
    
    Preprocess --> Validate["Input Validation<br/>core/validation.py<br/>validate_marker_dataframe()"]
    
    Validate --> Analysis["Core Analysis<br/>Annotation + Validation + Formatting"]
    
    Analysis --> Results["Results Dictionary<br/>cluster_id, cell_type,<br/>reasoning, confidence,<br/>conversation_history"]
    
    Results --> Reports["Report Generation<br/>reports/generate_reports.py<br/>reports/generate_batch_report.py"]
    
    Reports --> HTMLOut["HTML Reports<br/>Interactive, tooltips"]
    Reports --> CSVOut["CSV Summary<br/>_summary.csv"]
    Reports --> JSONOut["JSON Conversations<br/>_conversations.json"]
```

**Diagram: Data Flow from Input to Output**

Marker data can come in three formats (Seurat, Scanpy, simplified). After preprocessing and validation, it flows through the core analysis pipeline. Results are generated as dictionaries and then converted to multiple output formats (HTML, CSV, JSON).

**Sources:** [CASSIA_python/core/marker_utils.py](), [CASSIA_python/core/validation.py](), [CASSIA_python/reports/generate_reports.py](), [CASSIA_python/reports/generate_batch_report.py]()

## Configuration and Settings

CASSIA configuration is managed through multiple layers:

| Configuration Type | Location | Purpose |
|-------------------|----------|---------|
| **Model Settings** | `core/model_settings.py`, `model_settings.json` | Model aliases, tier shortcuts, per-agent defaults |
| **API Keys** | Environment variables, `set_api_key()` functions | LLM provider authentication |
| **Analysis Parameters** | Function arguments | Temperature, max_workers, validator_involvement, etc. |
| **Web UI State** | `lib/stores/*.ts` (Zustand stores) | Persistent UI configuration |

The `ModelSettings` class provides centralized model configuration with fuzzy alias support. For example, "gpt4", "gpt", and "chatgpt" all resolve to the current recommended GPT model. See [Model Settings System](#9.2) for details.

**Sources:** [CASSIA_python/__init__.py:56-64](), [CASSIA_R/R/model_settings.R:1-345](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-455]()

## Example Datasets

CASSIA includes built-in example datasets for testing:

```python
# Python
from CASSIA import loadmarker, list_available_markers

markers_processed = loadmarker("processed")
markers_unprocessed = loadmarker("unprocessed")
available = list_available_markers()  # ['processed', 'unprocessed', 'subcluster_results']
```

```r
# R
library(CASSIA)

markers_processed <- loadExampleMarkers(processed = TRUE)
markers_unprocessed <- loadExampleMarkers(processed = FALSE)
subcluster_data <- loadExampleMarkers_subcluster()
```

The datasets are stored in `CASSIA/data/*.csv` (Python) and `CASSIA_R/inst/extdata/*.csv` (R). These represent PBMC marker genes from immune cell types, suitable for testing core functionality.

**Sources:** [CASSIA_python/__init__.py:42](), [CASSIA_python/core/marker_utils.py](), [CASSIA_R/R/data.R:1-108]()

## Web Application Architecture

```mermaid
graph TB
    subgraph "Client Side (Next.js + React)"
        Pages["app/[locale]/page.tsx<br/>Homepage, Pipeline, Batch pages"]
        Components["components/<br/>ApiKeyInput.tsx<br/>AgentModelSelector.tsx<br/>ProgressTracker.tsx<br/>FileUpload.tsx"]
        Stores["lib/stores/<br/>useApiKeyStore<br/>useConfigStore<br/>useAnalysisStore<br/>useAuthStore"]
    end
    
    subgraph "Server Side (Next.js API Routes)"
        APIRoutes["API Routes<br/>Dynamic Python imports<br/>Process requests"]
    end
    
    subgraph "External Services"
        Supabase["Supabase<br/>Authentication<br/>API key storage"]
        Analytics["Vercel Analytics<br/>Performance monitoring"]
    end
    
    subgraph "Python Core (Imported Server-Side)"
        PyCore["CASSIA Python Package<br/>Same as pip install"]
    end
    
    Pages --> Components
    Components --> Stores
    Pages --> APIRoutes
    
    Stores --> Supabase
    Pages --> Analytics
    
    APIRoutes -.dynamic import.-> PyCore
```

**Diagram: Web Application Architecture**

The web application uses Next.js with React for the frontend and Zustand for state management. API routes on the server side dynamically import Python functions to perform analysis. User authentication and API key storage are handled by Supabase.

**Sources:** [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-455](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx:1-82](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx:1-287]()

## Documentation Structure

```mermaid
graph LR
    subgraph "Documentation Types"
        README["README Files<br/>docs/README.md<br/>Quick start + installation"]
        Docs["Documentation Site<br/>docs.cassia.bio<br/>Complete guides"]
        Vignettes["Vignettes<br/>End-to-end tutorials"]
        API["API Reference<br/>Function signatures"]
    end
    
    subgraph "Documentation Features"
        ProgSwitch["Programming Language Switcher<br/>Python ↔ R sync"]
        LocaleSwitch["Locale Switcher<br/>English ↔ Chinese"]
        Search["Full-text Search<br/>Across all docs"]
        Comments["Comment System<br/>User feedback"]
    end
    
    README --> Docs
    Docs --> API
    Docs --> Vignettes
    
    Docs --> ProgSwitch
    Docs --> LocaleSwitch
    Docs --> Search
    Docs --> Comments
```

**Diagram: Documentation Infrastructure**

Documentation is available in multiple formats and languages. The documentation site at docs.cassia.bio provides synchronized Python/R documentation with language switching, full-text search, and a comment system for user feedback.

**Sources:** [docs/README.md:1-181](), [docs/README_CN.md:1-173](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx:1-287]()

## Version and Compatibility

Current version: **0.3.18** (as of the codebase snapshot)

**Python Requirements:**
- Python >= 3.8
- Dependencies: numpy, pandas, openai, anthropic, requests, matplotlib, seaborn, mygene

**R Requirements:**
- R >= 4.0
- Dependencies: devtools, reticulate

**Web Application:**
- Modern browser with JavaScript enabled
- No local installation required

**Sources:** [CASSIA_python/setup.py:1-42](), [CASSIA_python/CASSIA.egg-info/PKG-INFO:1-103](), [CASSIA_python/__init__.py:4]()

## Key File Paths

| Component | File Path | Description |
|-----------|-----------|-------------|
| **Python Entry Point** | `CASSIA_python/CASSIA/__init__.py` | All public API exports |
| **Core Engine** | `CASSIA_python/CASSIA/engine/tools_function.py` | Main analysis functions |
| **Annotation Logic** | `CASSIA_python/CASSIA/engine/main_function_code.py` | Agent implementations |
| **LLM Interface** | `CASSIA_python/CASSIA/core/llm_utils.py` | Unified LLM call interface |
| **Model Config** | `CASSIA_python/CASSIA/core/model_settings.py` | Model resolution and defaults |
| **Scoring** | `CASSIA_python/CASSIA/evaluation/scoring.py` | Quality scoring implementation |
| **Reports** | `CASSIA_python/CASSIA/reports/generate_reports.py` | HTML report generation |
| **R Wrappers** | `CASSIA_R/R/*.R` | R function definitions |
| **Bundled Python** | `CASSIA_R/inst/python/CASSIA/` | Python package copy for R |
| **Web Stores** | `docs/cassia_javascript/cassia-web/lib/stores/` | State management |

**Sources:** [CASSIA_python/__init__.py:1-347](), [CASSIA_python/CASSIA.egg-info/SOURCES.txt:1-67]()

## Next Steps

- **To install CASSIA:** See [Installation and Setup](#2)
- **To understand core concepts:** See [Core Concepts](#3)
- **To use the Python package:** See [Python Package](#4)
- **To use the R package:** See [R Package](#5)
- **To use the web application:** See [Web Application](#6)
- **To learn about specific agents:** See [Multi-Agent Framework](#8)
- **To configure LLM providers:** See [LLM Integration](#9)

---