# Single Cluster Analysis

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
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/single-cluster-analysis.md)

</details>



This document describes the `runCASSIA` function, which analyzes a single cluster of marker genes to predict cell type identity. This is the fundamental building block of CASSIA's annotation system.

**Scope:** This page covers single-cluster analysis only. For analyzing multiple clusters simultaneously, see [Batch Processing](#7.2). For automated workflows with quality scoring and refinement, see [Pipeline Mode](#7.3).

---

## Purpose and Use Cases

The `runCASSIA` function is designed for scenarios where you have:
- A single cluster to annotate
- Custom workflows requiring fine-grained control over each cluster
- Need for direct access to conversation history and structured output
- Integration into larger custom pipelines

Most users should use [Batch Processing](#7.2) for multiple clusters or [Pipeline Mode](#7.3) for automatic quality assessment and refinement.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:1-71](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md:1-96]()

---

## Function Location and Exports

The `runCASSIA` function is exported at the package level in both Python and R:

| Language | Export Location | Implementation |
|----------|----------------|----------------|
| Python | `CASSIA.runCASSIA` | [CASSIA_python/CASSIA/__init__.py:26]() |
| R | `CASSIA::runCASSIA` | [CASSIA_R/inst/python/CASSIA/__init__.py:26]() |

The function is imported from `CASSIA.engine.tools_function` module, which contains the wrapper logic, and delegates to core analysis functions in `CASSIA.engine.main_function_code`.

**Sources:** [CASSIA_python/CASSIA/__init__.py:25-34](), [CASSIA_R/inst/python/CASSIA/__init__.py:25-34]()

---

## Analysis Workflow

```mermaid
flowchart TD
    Input["Input: marker_list<br/>tissue, species, model"]
    
    Validate["Input Validation<br/>validate_runCASSIA_inputs()"]
    
    GeneConvert["Gene ID Conversion<br/>(if auto_convert_ids=True)"]
    
    AnnotationAgent["Annotation Agent<br/>prompt_creator_celltype()"]
    
    LLMCall["LLM API Call<br/>call_llm()"]
    
    ValidationAgent["Validation Agent<br/>validator_v0 or validator_v1"]
    
    CheckValid{"Validation<br/>Passed?"}
    
    Refine["Refine Annotation<br/>Re-prompt with feedback"]
    
    FormattingAgent["Formatting Agent<br/>formatter_function()"]
    
    StructuredOutput["Structured Output<br/>main_cell_type<br/>sub_cell_types<br/>reasoning"]
    
    ConversationHistory["Conversation History<br/>Complete LLM dialogue"]
    
    Return["Return Tuple:<br/>(result, history, _)"]
    
    Input --> Validate
    Validate --> GeneConvert
    GeneConvert --> AnnotationAgent
    AnnotationAgent --> LLMCall
    LLMCall --> ValidationAgent
    ValidationAgent --> CheckValid
    CheckValid -->|No| Refine
    Refine --> LLMCall
    CheckValid -->|Yes| FormattingAgent
    FormattingAgent --> StructuredOutput
    FormattingAgent --> ConversationHistory
    StructuredOutput --> Return
    ConversationHistory --> Return
```

**Workflow Description:**

1. **Input Validation**: Checks marker list, tissue, species, and model parameters via `validate_runCASSIA_inputs()`
2. **Gene ID Conversion**: Optionally converts Ensembl/Entrez IDs to gene symbols using `mygene` integration
3. **Annotation Agent**: Constructs prompt with marker genes, tissue context, and species information
4. **LLM Call**: Sends prompt to configured LLM provider (OpenAI, Anthropic, OpenRouter, or custom)
5. **Validation Agent**: Checks annotation consistency using either `validator_v0` (strict) or `validator_v1` (moderate)
6. **Refinement Loop**: If validation fails, provides feedback to LLM for re-annotation
7. **Formatting Agent**: Extracts and structures the validated annotation into standard format
8. **Output**: Returns structured result dictionary and complete conversation history

**Sources:** [CASSIA_python/CASSIA/engine/tools_function.py](), [CASSIA_python/CASSIA/core/validation.py:91-93]()

---

## Function Signature

### Python

```python
def runCASSIA(
    model: str,
    temperature: float,
    marker_list: list,
    tissue: str,
    species: str,
    additional_info: str = None,
    provider: str = "openrouter",
    validator_involvement: str = "v1",
    base_url: str = None,
    max_tokens: int = 16000,
    conversation_history: list = None,
    auto_convert_ids: bool = True,
    reasoning: Union[str, dict] = None
) -> tuple
```

### R

```r
runCASSIA(
  marker_list,
  model,
  tissue,
  species,
  temperature = 0,
  additional_info = NULL,
  provider = "openrouter",
  validator_involvement = "v1",
  base_url = NULL,
  max_tokens = 16000L,
  conversation_history = NULL,
  auto_convert_ids = TRUE,
  reasoning = NULL
)
```

**Sources:** [CASSIA_python/CASSIA/engine/tools_function.py](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:14-45]()

---

## Parameters

### Required Parameters

| Parameter | Type | Description |
|-----------|------|-------------|
| `model` | `str` | LLM model identifier. Can be tier shortcut (`"best"`, `"balanced"`, `"fast"`), alias (`"gpt"`, `"claude"`, `"gemini"`), or full model name (`"anthropic/claude-sonnet-4.5"`). See [Model Settings System](#9.2) for details. |
| `temperature` | `float` | Controls output randomness. Range: 0.0 (deterministic) to 1.0 (creative). Recommended: 0 for reproducible annotations. |
| `marker_list` | `list/vector` | Marker gene names for the cluster. Gene symbols (e.g., `["CD3D", "CD3E"]`) or IDs (converted if `auto_convert_ids=True`). |
| `tissue` | `str` | Tissue of origin (e.g., `"blood"`, `"brain"`, `"lung"`). Provides biological context to the LLM. |
| `species` | `str` | Species name (e.g., `"human"`, `"mouse"`, `"zebrafish"`). |
| `provider` | `str` | API provider: `"openrouter"`, `"openai"`, `"anthropic"`, or custom base URL. See [Provider Configuration](#9.1). |

### Optional Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `additional_info` | `str` | `None` | Extra experimental context (e.g., `"Tumor microenvironment, immunosuppressed"`). Appended to annotation prompt. |
| `validator_involvement` | `str` | `"v1"` | Validation strictness: `"v1"` (moderate, faster) or `"v0"` (strict, more refinement iterations). See [Validation Agent](#8.2). |
| `base_url` | `str` | `None` | Custom API endpoint for local LLMs or alternative providers (e.g., Ollama: `"http://localhost:11434/v1"`). |
| `max_tokens` | `int` | `16000` | Maximum tokens for LLM response. Adjust for longer annotations or reasoning chains. |
| `conversation_history` | `list` | `None` | Pre-existing conversation to continue. Used internally by boost agents. |
| `auto_convert_ids` | `bool` | `True` | Automatically convert Ensembl/Entrez IDs to gene symbols using `mygene`. See [Gene ID Conversion](#10.2). |
| `reasoning` | `str/dict` | `None` | Reasoning effort for GPT-5 models via OpenRouter: `"low"`, `"medium"`, `"high"`. Python also accepts `{"effort": "high"}` dict format. See [Reasoning Parameter](#9.4). |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:47-58](), [CASSIA_python/CASSIA/core/validation.py:91-93]()

---

## Input Format

### Marker Gene List

The `marker_list` parameter accepts a list/vector of gene identifiers:

**Valid formats:**
- Gene symbols: `["CD3D", "CD3E", "CD2", "TRAC"]`
- Ensembl IDs: `["ENSG00000167286", "ENSG00000198851"]` (converted if `auto_convert_ids=True`)
- Entrez IDs: `["916", "917"]` (converted if `auto_convert_ids=True`)

**Best practices:**
- Use 5-50 marker genes per cluster (top differentially expressed)
- Ensure genes are relevant to the tissue/species context
- For preprocessed data, use gene symbols to avoid conversion overhead

**Gene ID conversion** is handled by [CASSIA/core/gene_id_converter.py]() using the `mygene` package. See [Gene ID Conversion](#10.2) for details.

**Sources:** [CASSIA_python/CASSIA/core/gene_id_converter.py:99-103](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md:32-42]()

---

## Output Structure

### Return Value

The function returns a **tuple** in Python or **list** in R with three elements:

```python
(result, conversation_history, _)
```

| Index | Name | Type | Description |
|-------|------|------|-------------|
| 0 | `result` | `dict` | Structured annotation output |
| 1 | `conversation_history` | `list` | Complete LLM conversation log |
| 2 | `_` | Various | Reserved (implementation-specific) |

### Structured Result Dictionary

```python
{
    "main_cell_type": str,           # Primary cell type prediction
    "sub_cell_types": list,          # List of possible subtypes/states
    "reasoning": str,                # Detailed reasoning for prediction
    "confidence": str,               # Confidence level (if available)
    "marker_validation": dict        # Marker expression pattern analysis
}
```

**Field descriptions:**

| Field | Description | Example |
|-------|-------------|---------|
| `main_cell_type` | Primary cell type identity | `"CD4+ T cells"` |
| `sub_cell_types` | Potential subtypes or activation states | `["Naive CD4+ T cells", "Memory CD4+ T cells"]` |
| `reasoning` | LLM's biological reasoning linking markers to cell type | `"Strong expression of CD3D, CD3E, CD2 indicates T cell lineage..."` |
| `marker_validation` | Analysis of which markers support the prediction | `{"supporting": ["CD3D", "CD4"], "conflicting": []}` |

### Conversation History

The `conversation_history` list contains the complete dialogue with the LLM:

```python
[
    {"role": "user", "content": "...initial prompt..."},
    {"role": "assistant", "content": "...annotation response..."},
    {"role": "user", "content": "...validation feedback..."},  # If refinement occurred
    {"role": "assistant", "content": "...refined annotation..."}
]
```

This history is essential for:
- Debugging annotation decisions
- Understanding validation failures
- Feeding into downstream agents (e.g., [Annotation Boost Agent](#8.4))
- Generating detailed reports (see [HTML Reports](#11.1))

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:61-69](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md:87-94]()

---

## Usage Examples

### Python Example

```python
import CASSIA

# Define parameters
marker_list = ["CD3D", "CD3E", "CD2", "TRAC", "IL7R", "CD4"]
tissue = "blood"
species = "human"
model = "anthropic/claude-sonnet-4.5"
provider = "openrouter"

# Run single cluster analysis
result, conversation_history, _ = CASSIA.runCASSIA(
    model=model,
    temperature=0,
    marker_list=marker_list,
    tissue=tissue,
    species=species,
    additional_info="PBMC sample from healthy donor",
    provider=provider,
    validator_involvement="v1"
)

# Access results
print(f"Cell Type: {result['main_cell_type']}")
print(f"Subtypes: {result['sub_cell_types']}")
print(f"Reasoning: {result['reasoning']}")

# Review conversation for transparency
print(f"\nConversation turns: {len(conversation_history)}")
```

### R Example

```r
library(CASSIA)

# Define parameters
marker_list <- c("CD3D", "CD3E", "CD2", "TRAC", "IL7R", "CD4")
tissue <- "blood"
species <- "human"
model <- "anthropic/claude-sonnet-4.5"
provider <- "openrouter"

# Run single cluster analysis
result <- runCASSIA(
  marker_list = marker_list,
  model = model,
  tissue = tissue,
  species = species,
  temperature = 0,
  additional_info = "PBMC sample from healthy donor",
  provider = provider,
  validator_involvement = "v1"
)

# Access results
print(result$structured_output$main_cell_type)
print(result$structured_output$sub_cell_types)
print(result$structured_output$reasoning)

# Review conversation
print(paste("Conversation turns:", length(result$conversation_history)))
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:12-45](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md:13-26]()

---

## Integration with Other Analysis Modes

```mermaid
flowchart LR
    subgraph "Single Cluster"
        Single["runCASSIA<br/>Single cluster annotation"]
    end
    
    subgraph "Batch Processing"
        Batch["runCASSIA_batch<br/>Parallel multi-cluster"]
        ThreadPool["ThreadPoolExecutor<br/>max_workers threads"]
    end
    
    subgraph "Pipeline Mode"
        Pipeline["runCASSIA_pipeline<br/>Full workflow"]
        Score["Quality Scoring"]
        Boost["Annotation Boost"]
        Merge["Merging Agent"]
    end
    
    subgraph "Optional Agents"
        UQ["Uncertainty<br/>Quantification"]
        Subcluster["Subclustering<br/>Analysis"]
        Reference["Reference<br/>RAG Agent"]
    end
    
    Single -->|"Called by"| Batch
    Single -->|"Called by"| Pipeline
    Single -->|"Input to"| Score
    Single -->|"Input to"| UQ
    Single -->|"Input to"| Subcluster
    Single -->|"Enhanced by"| Reference
    
    Batch --> ThreadPool
    ThreadPool -->|"Executes"| Single
    
    Pipeline --> Batch
    Batch --> Score
    Score -->|"Low score"| Boost
    Boost --> Merge
    
    Single -.->|"Can use"| Reference
```

**Relationship to other modes:**

| Mode | Relationship | Description |
|------|--------------|-------------|
| [Batch Processing](#7.2) | Wrapper | `runCASSIA_batch` calls `runCASSIA` in parallel threads via `ThreadPoolExecutor` |
| [Pipeline Mode](#7.3) | Orchestrator | `runCASSIA_pipeline` uses batch mode internally, adds scoring and boost |
| [Quality Scoring](#8.3) | Consumer | `runCASSIA_score_batch` analyzes conversation histories from single-cluster runs |
| [Annotation Boost](#8.4) | Refinement | `runCASSIA_annotationboost` extends conversation history from initial `runCASSIA` call |
| [Uncertainty Quantification](#8.5) | Multiple runs | `runCASSIA_n_times` executes `runCASSIA` multiple times for consensus |
| [Subclustering](#8.6) | Sub-population | `runCASSIA_subclusters` calls `runCASSIA` on sub-divided marker sets |

**Sources:** [CASSIA_python/CASSIA/__init__.py:25-43](), [CASSIA_python/CASSIA/engine/tools_function.py:26-28]()

---

## Technical Implementation Details

### Core Function Chain

```mermaid
flowchart TD
    Entry["runCASSIA()<br/>tools_function.py"]
    
    ValidateInputs["validate_runCASSIA_inputs()<br/>validation.py"]
    
    ConvertIDs["convert_gene_ids()<br/>gene_id_converter.py"]
    
    PromptCreator["prompt_creator_celltype()<br/>main_function_code.py"]
    
    CallLLM["call_llm()<br/>llm_utils.py"]
    
    Validator["validator_v0/v1()<br/>main_function_code.py"]
    
    Formatter["formatter_function()<br/>main_function_code.py"]
    
    Return["Return tuple"]
    
    Entry --> ValidateInputs
    ValidateInputs --> ConvertIDs
    ConvertIDs --> PromptCreator
    PromptCreator --> CallLLM
    CallLLM --> Validator
    Validator --> Formatter
    Formatter --> Return
```

**Implementation modules:**

| Module | Responsibility | Key Functions |
|--------|----------------|---------------|
| `engine.tools_function` | API wrapper, parameter handling | `runCASSIA()` [CASSIA_python/CASSIA/engine/tools_function.py]() |
| `engine.main_function_code` | Core annotation logic | `prompt_creator_celltype()`, `validator_v0()`, `validator_v1()`, `formatter_function()` [CASSIA_python/CASSIA/engine/main_function_code.py]() |
| `core.validation` | Input validation | `validate_runCASSIA_inputs()` [CASSIA_python/CASSIA/core/validation.py:91-93]() |
| `core.llm_utils` | LLM API communication | `call_llm()` [CASSIA_python/CASSIA/core/llm_utils.py:47]() |
| `core.gene_id_converter` | Gene ID conversion | `convert_gene_ids()` [CASSIA_python/CASSIA/core/gene_id_converter.py:99-103]() |
| `core.model_settings` | Model resolution | `resolve_model_name()` [CASSIA_python/CASSIA/core/model_settings.py:57-63]() |

### Validation Levels

The `validator_involvement` parameter controls the strictness of validation:

| Level | Behavior | Use Case |
|-------|----------|----------|
| `"v1"` | **Moderate validation** (default). Allows minor inconsistencies. Faster, fewer refinement iterations. | Standard annotations, well-defined cell types |
| `"v0"` | **Strict validation**. Requires perfect consistency between markers and prediction. More refinement rounds. | Ambiguous clusters, novel cell types, high-stakes annotations |

**Validation checks:**
1. **Marker-annotation consistency**: Do the predicted cell types express the provided markers?
2. **Biological plausibility**: Is the cell type consistent with tissue/species context?
3. **Reasoning quality**: Does the LLM provide sufficient justification?

If validation fails, the system provides structured feedback to the LLM and requests a refined annotation. See [Validation Agent](#8.2) for details.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:56](), [CASSIA_python/CASSIA/core/validation.py]()

---

## Error Handling

### Common Validation Errors

| Error Type | Exception Class | Cause | Resolution |
|------------|-----------------|-------|------------|
| Empty marker list | `MarkerValidationError` | `marker_list` is empty or None | Provide valid marker genes |
| Invalid tissue | `TissueSpeciesValidationError` | Tissue name is empty or None | Specify tissue of origin |
| Invalid model | `ModelValidationError` | Model name not recognized | Use `resolve_model_name()` or see [Model Settings](#9.2) |
| API authentication | `APIValidationError` | Missing or invalid API key | Set key via `set_api_key()` or environment variable |
| Temperature out of range | `TemperatureValidationError` | Temperature < 0 or > 1 | Use 0.0-1.0 range |

All validation errors inherit from `CASSIAValidationError` base class defined in [CASSIA/core/exceptions.py:69-78]().

### API Retry Logic

LLM API calls include automatic retry with exponential backoff:
- **Initial retry**: 2 seconds
- **Max retries**: 3 attempts
- **Backoff multiplier**: 2x per retry
- **Errors triggering retry**: Rate limits, network timeouts, server errors

See [Error Handling and Retry Logic](#14.2) for advanced configuration.

**Sources:** [CASSIA_python/CASSIA/core/exceptions.py:69-78](), [CASSIA_python/CASSIA/core/api_validation.py:51-53]()

---

## Performance Considerations

### Single vs. Batch Mode

| Aspect | Single Cluster | Batch Mode |
|--------|----------------|------------|
| **Overhead** | Full API call per invocation | Amortized across parallel threads |
| **Use case** | One cluster, custom workflows | Multiple clusters (recommended) |
| **Parallelism** | None (sequential if called in loop) | Automatic via `ThreadPoolExecutor` |
| **Progress tracking** | Not built-in | `BatchProgressTracker` shows real-time status |
| **Cost** | Equal per-cluster cost | Same total cost, faster completion |

**Recommendation**: For >1 cluster, always use [Batch Processing](#7.2) with `runCASSIA_batch()` for parallel execution.

### API Call Costs

Approximate token usage per `runCASSIA` call:

| Component | Tokens |
|-----------|--------|
| Prompt (20 markers, context) | 500-800 |
| Response (annotation + reasoning) | 200-500 |
| Validation round (if needed) | +300-600 |
| **Total per cluster** | **700-1900 tokens** |

Costs scale linearly with number of markers and validation rounds. Use `temperature=0` to minimize non-deterministic validation failures.

**Sources:** [CASSIA_python/CASSIA/core/progress_tracker.py:279](), [CASSIA_python/CASSIA/engine/tools_function.py]()

---

## Comparison with Batch and Pipeline Modes

### Feature Matrix

| Feature | Single Cluster | Batch Processing | Pipeline Mode |
|---------|----------------|------------------|---------------|
| **Function** | `runCASSIA` | `runCASSIA_batch` | `runCASSIA_pipeline` |
| **Input** | Single marker list | DataFrame/CSV with multiple clusters | Same as batch |
| **Parallelism** | No | Yes (configurable `max_workers`) | Yes |
| **Quality scoring** | Not included | Optional (separate call to `runCASSIA_score_batch`) | Automatic |
| **Annotation boost** | Not included | Optional (separate call) | Automatic for low scores |
| **Merging** | Not applicable | Optional (separate call to `merge_annotations`) | Optional |
| **HTML report** | Not generated | Optional | Automatic |
| **Progress tracking** | No | Yes (`BatchProgressTracker`) | Yes |
| **Use case** | Single cluster, custom integration | Standard multi-cluster analysis | Fast mode, automated refinement |

### When to Use Each Mode

**Use `runCASSIA` when:**
- Annotating exactly one cluster
- Building custom analysis pipelines
- Need direct access to conversation history
- Implementing custom validation or refinement logic
- Integrating CASSIA into existing workflows

**Use `runCASSIA_batch` when:**
- Annotating 2+ clusters simultaneously
- Want parallel processing for speed
- Need batch CSV/HTML reports
- Standard annotation workflow without automatic refinement

**Use `runCASSIA_pipeline` when:**
- Want automatic quality assessment
- Need automatic annotation boost for low-quality predictions
- Prefer single-function "fast mode" workflow
- Want hierarchical merging of annotations

See [Analysis Workflows](#7) overview for detailed comparison.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:1-7](), [CASSIA_python/CASSIA/__init__.py:25-34]()

---

## Related Functions and Utilities

### Data Loading Functions

| Function | Purpose | Source |
|----------|---------|--------|
| `loadmarker()` | Load built-in example marker datasets | [CASSIA/core/marker_utils.py:42]() |
| `list_available_markers()` | List available built-in datasets | [CASSIA/core/marker_utils.py:42]() |
| `loadExampleMarkers()` (R) | Load example data in R environment | [CASSIA_R/R/data.R:1-31]() |

### Helper Functions

| Function | Purpose | Source |
|----------|---------|--------|
| `split_markers()` | Split marker DataFrame by cluster | [CASSIA/core/marker_utils.py:42]() |
| `get_top_markers()` | Extract top N markers per cluster | [CASSIA/core/marker_utils.py:42]() |
| `convert_gene_ids()` | Convert Ensembl/Entrez to symbols | [CASSIA/core/gene_id_converter.py:99-101]() |
| `validate_marker_list()` | Validate marker list format | [CASSIA/core/validation.py:83-89]() |

### Configuration Functions

| Function | Purpose | Source |
|----------|---------|--------|
| `set_api_key()` | Set default API key for all providers | [CASSIA/engine/tools_function.py:30]() |
| `resolve_model_name()` | Resolve model alias to full name | [CASSIA/core/model_settings.py:57-63]() |
| `get_recommended_model()` | Get recommended model for use case | [CASSIA/core/model_settings.py:60]() |

**Sources:** [CASSIA_python/CASSIA/__init__.py:40-42](), [CASSIA_python/CASSIA/core/marker_utils.py:42](), [CASSIA_R/R/data.R:55-86]()

---

## Summary

The `runCASSIA` function provides the foundational single-cluster annotation capability of CASSIA. It orchestrates a multi-agent workflow (Annotation → Validation → Formatting) to produce interpretable, evidence-based cell type predictions. While suitable for single-cluster use cases, most users benefit from the parallel execution of [Batch Processing](#7.2) or the automated refinement of [Pipeline Mode](#7.3). The function's structured output and conversation history enable transparency, debugging, and integration with downstream analysis agents.

**Sources:** [CASSIA_python/CASSIA/__init__.py:25-37](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:1-71](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md:1-96]()

---