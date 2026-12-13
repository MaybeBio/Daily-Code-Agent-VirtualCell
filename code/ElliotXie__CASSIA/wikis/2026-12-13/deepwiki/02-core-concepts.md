# Core Concepts

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)
- [CASSIA_python/README.md](CASSIA_python/README.md)
- [CASSIA_python/logo.png](CASSIA_python/logo.png)
- [CASSIA_python/logo2.png](CASSIA_python/logo2.png)

</details>



This page explains the fundamental architectural and operational concepts that underpin CASSIA's cell type annotation system. It covers the multi-agent framework design, the annotation problem CASSIA solves, how agents collaborate, and the configuration philosophy that enables flexible model and parameter selection.

For specific usage instructions, see the workflow documentation in sections [7](#7), [7.1](#7.1), [7.2](#7.2), and [7.3](#7.3). For detailed agent descriptions, see section [8](#8) and its subsections.

## The Cell Type Annotation Problem

CASSIA addresses a core challenge in single-cell RNA-seq analysis: given a set of marker genes that are differentially expressed in a cluster of cells, what cell type does that cluster represent?

### Input: Marker Genes

The system accepts marker gene data in three formats:

| Format | Source | Key Columns |
|--------|--------|-------------|
| Seurat | `FindAllMarkers()` output | `cluster`, `gene`, `p_val_adj`, `avg_log2FC` |
| Scanpy | `rank_genes_groups()` output | `names`, `scores`, `pvals_adj`, `logfoldchanges` |
| Simplified | Pre-processed CSV | `cluster`, `markers` (comma-separated) |

The `get_top_markers` function [CASSIA_python/CASSIA/core/marker_utils.py:21-143]() processes raw marker data to extract the most significant genes, ranking them by statistical measures (p-value, fold change, or combined scores).

### Output: Structured Annotation

Each annotation produces a structured result containing:
- **Main cell type**: General cell category (e.g., "T cell")
- **Sub cell type**: Specific subtype (e.g., "CD8+ effector memory T cell")
- **Key markers**: Supporting genes for the annotation
- **Reasoning**: Detailed explanation of the annotation logic
- **Confidence level**: High, medium, or low

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-420]()

## Multi-Agent Architecture

CASSIA implements a modular multi-agent framework where specialized agents perform distinct tasks in the annotation pipeline. Each agent is an LLM-powered function with specific prompts and responsibilities.

```mermaid
graph TB
    subgraph "Core Pipeline Agents"
        AA["Annotation Agent<br/>(annotation_agent)"]
        VA["Validation Agent<br/>(validator_v0/validator_v1)"]
        FA["Formatting Agent<br/>(formatting_agent)"]
    end
    
    subgraph "Quality Assurance Agents"
        QSA["Quality Scoring Agent<br/>(runCASSIA_score_batch)"]
        ABA["Annotation Boost Agent<br/>(runCASSIA_annotationboost)"]
    end
    
    subgraph "Optional Enhancement Agents"
        UQA["Uncertainty Quantification<br/>(runCASSIA_n_times)"]
        SCA["Subclustering Agent<br/>(runCASSIA_subclusters)"]
        MA["Merging Agent<br/>(merge_annotations)"]
        RA["Reference Agent<br/>(ReferenceAgent)"]
    end
    
    Input["Marker Gene Data"] --> AA
    AA --> VA
    VA --> FA
    FA --> Output1["Basic Annotation"]
    
    Output1 --> QSA
    QSA --> Decision{"Score >= Threshold?"}
    Decision -->|No| ABA
    Decision -->|Yes| Output2["High Quality Annotation"]
    ABA --> Output2
    
    Input --> UQA
    Input --> SCA
    Output2 --> MA
    
    AA -.optional.-> RA
    
    style AA fill:#e1f5ff
    style QSA fill:#fff4e1
    style ABA fill:#ffe1e1
```

**Agent Execution Model**: Each agent is a Python function that constructs a specialized prompt, calls an LLM via `call_llm` [CASSIA_python/CASSIA/core/llm_utils.py:1-100](), and parses the structured response. Agents are stateless but maintain conversation history through the pipeline.

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1-50](), [CASSIA_python/CASSIA/agents/]()

### Core Agent Roles

#### Annotation Agent
The primary agent that generates initial cell type hypotheses from marker genes.

**Key Functions**:
- `annotation_agent` [CASSIA_python/CASSIA/engine/main_function_code.py:1-100]()
- Constructs prompts with tissue and species context
- Uses marker gene expression patterns to propose cell types
- Temperature: 0 (deterministic by default)

#### Validation Agent
Enforces consistency between predicted cell type and marker gene evidence.

**Two Strictness Levels**:
- `validator_v0`: High involvement - strict validation with iterative refinement [CASSIA_python/CASSIA/engine/main_function_code.py:200-300]()
- `validator_v1`: Moderate involvement - flexible validation for faster processing [CASSIA_python/CASSIA/engine/main_function_code.py:300-400]()

**Validation Logic**: Checks if proposed markers actually support the annotated cell type, triggers re-annotation if inconsistencies detected.

#### Formatting Agent
Extracts structured JSON output from conversational LLM responses.

**Output Schema**:
```json
{
  "main_cell_type": "string",
  "sub_cell_types": ["string"],
  "key_markers": ["string"],
  "reason": "string"
}
```

Handles XML tags, markdown code blocks, and plain JSON in responses.

Sources: [CASSIA_python/CASSIA/engine/main_function_code.py:1-500]()

### Quality Assurance Agents

#### Quality Scoring Agent
Evaluates annotation quality on a 0-100 scale based on reasoning depth, marker support, and biological plausibility.

**Function**: `runCASSIA_score_batch` [CASSIA_python/CASSIA/engine/tools_function.py:1500-1700]()

**Score Interpretation**:
| Range | Quality | Action |
|-------|---------|--------|
| 90-100 | Excellent | Accept |
| 76-89 | Good | Accept or optionally boost |
| <75 | Needs refinement | Trigger annotation boost |

#### Annotation Boost Agent
Performs iterative hypothesis-driven refinement for low-quality annotations.

**Function**: `runCASSIA_annotationboost` [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:1-100]()

**Two Search Strategies**:
- **Breadth-first** (`prompt_hypothesis_generator`): Tests multiple hypotheses simultaneously [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:242-339]()
- **Depth-first** (`prompt_hypothesis_generator_depth_first`): Deeply investigates one hypothesis before pivoting [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:139-239]()

**Gene Checking Loop**: Uses `<check_genes>GENE1,GENE2</check_genes>` XML tags to request additional marker information iteratively until reaching "FINAL ANNOTATION COMPLETED" signal.

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:1-600]()

### Optional Enhancement Agents

#### Uncertainty Quantification Agent
Runs multiple annotation iterations with temperature sampling to assess robustness.

**Functions**:
- `runCASSIA_n_times`: Multiple runs on single cluster [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:232-290]()
- `runCASSIA_batch_n_times`: Multiple batch runs [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:76-198]()

**Consensus Calculation**: Compares cell type predictions across iterations to compute agreement scores.

#### Subclustering Agent
Annotates sub-populations within a major cluster.

**Function**: `runCASSIA_subclusters` [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:258-307]()

**Output Format**: XML-tagged results with `<cluster id="N"><celltype1>...</celltype1><celltype2>...</celltype2><reason>...</reason></cluster>` structure.

#### Merging Agent
Groups related cell types into hierarchical categories.

**Functions**:
- `merge_annotations`: Single-level merge [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:1-100]()
- `merge_annotations_all`: Three-level hierarchy (broad/detailed/very_detailed) [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:100-200]()

#### Reference Agent (RAG)
Optionally retrieves scientific literature to enhance complex annotations.

**Class**: `ReferenceAgent` [CASSIA_python/CASSIA/agents/reference_agent.py:1-100]()

**Trigger Logic**: Activated when marker complexity exceeds threshold (default: 40/100) or cell types are rare/ambiguous.

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:1-300](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:1-200](), [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:1-200]()

## Agent Collaboration Flow

```mermaid
stateDiagram-v2
    [*] --> PreprocessMarkers: Input marker data
    
    PreprocessMarkers --> AnnotationAgent: get_top_markers()
    
    state AnnotationAgent {
        [*] --> ConstructPrompt
        ConstructPrompt --> CallLLM: tissue + species context
        CallLLM --> [*]: Cell type hypothesis
    }
    
    AnnotationAgent --> ValidationAgent
    
    state ValidationAgent {
        [*] --> CheckConsistency
        CheckConsistency --> v0_strict: validator_involvement="v0"
        CheckConsistency --> v1_moderate: validator_involvement="v1"
        v0_strict --> RefineLoop: Inconsistent
        v1_moderate --> RefineLoop: Inconsistent
        RefineLoop --> CheckConsistency
        v0_strict --> [*]: Consistent
        v1_moderate --> [*]: Consistent
    }
    
    ValidationAgent --> FormattingAgent
    
    state FormattingAgent {
        [*] --> ExtractJSON
        ExtractJSON --> ParseStructure
        ParseStructure --> [*]: Structured result
    }
    
    FormattingAgent --> PipelineDecision: Pipeline mode?
    
    PipelineDecision --> QualityScoring: Yes
    PipelineDecision --> [*]: No (basic mode)
    
    state QualityScoring {
        [*] --> EvaluateReasoning
        EvaluateReasoning --> AssignScore: 0-100 scale
        AssignScore --> [*]: score + reasoning
    }
    
    QualityScoring --> ScoreGate
    
    state ScoreGate <<choice>>
    ScoreGate --> AnnotationBoost: score < threshold
    ScoreGate --> FinalOutput: score >= threshold
    
    state AnnotationBoost {
        [*] --> SummarizeHistory: summarize_conversation_history()
        SummarizeHistory --> GenerateHypothesis
        GenerateHypothesis --> RequestGenes: <check_genes>...</check_genes>
        RequestGenes --> FetchFromMarkers: get_marker_info()
        FetchFromMarkers --> AnalyzeResults
        AnalyzeResults --> GenerateHypothesis: Continue refinement
        AnalyzeResults --> [*]: FINAL ANNOTATION COMPLETED
    }
    
    AnnotationBoost --> FinalOutput
    FinalOutput --> [*]
```

**Conversation History**: Each agent receives the full dialogue from previous agents, allowing downstream agents to build on earlier reasoning. History is stored as a list of `(role, message)` tuples.

**Error Handling**: Failed API calls trigger exponential backoff retry logic [CASSIA_python/CASSIA/core/llm_utils.py:50-100](). Authentication errors fail fast with actionable error messages via `get_logger` [CASSIA_python/CASSIA/core/logging_config.py:1-50]().

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:217-256](), [CASSIA_python/CASSIA/engine/main_function_code.py:1-500]()

## Model Configuration System

CASSIA provides a flexible configuration layer that abstracts over multiple LLM providers and allows per-agent model customization.

### Model Resolution Hierarchy

```mermaid
graph TD
    UserInput["User specifies model name"] --> TierCheck{"Is tier shortcut?"}
    
    TierCheck -->|Yes| TierMap["Tier Mapping<br/>best/balanced/fast/recommended"]
    TierCheck -->|No| AliasCheck{"Is alias?"}
    
    TierMap --> ResolvedModel["Resolved Model Name"]
    
    AliasCheck -->|Yes| ProviderAlias["Provider-Specific Aliases<br/>gpt → gpt-5.1<br/>claude → claude-sonnet-4-5"]
    AliasCheck -->|No| GlobalAlias{"Global alias?"}
    
    ProviderAlias --> ResolvedModel
    
    GlobalAlias -->|Yes| GlobalMap["Global Aliases<br/>sonnet/opus/haiku"]
    GlobalAlias -->|No| Passthrough["Pass-through<br/>(exact model name)"]
    
    GlobalMap --> ResolvedModel
    Passthrough --> ResolvedModel
    
    ResolvedModel --> AgentDefault{"Agent-specific default?"}
    
    AgentDefault -->|Yes| ApplyDefaults["Apply agent defaults<br/>model + temperature"]
    AgentDefault -->|No| UseResolved["Use resolved model"]
    
    ApplyDefaults --> FinalConfig["Final Configuration"]
    UseResolved --> FinalConfig
    
    style TierMap fill:#e1f5ff
    style ProviderAlias fill:#fff4e1
    style ApplyDefaults fill:#ffe1e1
```

### Configuration Classes and Functions

**`ModelSettings` Class** [CASSIA_python/CASSIA/core/model_settings.py:39-279]()

Core methods:
- `resolve_model_name(model, provider)`: Resolves tier shortcuts and aliases to actual model names
- `get_agent_default(agent_name, provider)`: Returns default model and temperature for specific agent
- `get_pipeline_defaults(provider)`: Returns model configuration for all pipeline stages

**Configuration File**: `model_settings.json` [CASSIA_python/CASSIA/core/data/model_settings.json:1-200]()

Structure:
```json
{
  "providers": {
    "openai": {"best": "gpt-5.1", "balanced": "gpt-4o", ...},
    "anthropic": {"best": "claude-opus-4-5", ...},
    "openrouter": {"best": "anthropic/claude-sonnet-4.5", ...}
  },
  "agent_defaults": {
    "openrouter": {
      "annotation": {"model": "openai/gpt-5.1", "temperature": 0},
      "scoring": {"model": "openai/gpt-5.1", "temperature": 0.3},
      ...
    }
  },
  "aliases": {...}
}
```

### Per-Agent Defaults

Each agent has optimized default settings:

| Agent | Default Model (OpenRouter) | Temperature | Rationale |
|-------|---------------------------|-------------|-----------|
| Annotation | `openai/gpt-5.1` | 0 | Deterministic for consistency |
| Scoring | `openai/gpt-5.1` | 0.3 | Slightly stochastic for nuanced evaluation |
| Merging | `google/gemini-2.5-flash` | 0 | Fast model sufficient for grouping |
| Annotation Boost | `anthropic/claude-sonnet-4.5` | 0 | High reasoning capability needed |
| Subclustering | `anthropic/claude-sonnet-4.5` | 0 | Deterministic sub-type identification |
| Uncertainty | `openai/gpt-5.1` | 0.3 | Variability desired for robustness |

**Override Mechanism**: User-specified parameters always take precedence over defaults. If `model` or `temperature` is `None`, the system applies agent defaults via `get_agent_default` [CASSIA_python/CASSIA/core/model_settings.py:337-396]().

Sources: [CASSIA_python/CASSIA/core/model_settings.py:1-500]()

## Entry Point Functions

CASSIA exposes three primary entry points that correspond to different analysis modes:

### `runCASSIA` - Single Cluster Analysis

**Function**: [CASSIA_python/CASSIA/engine/tools_function.py:258-420]()

**Signature**:
```python
runCASSIA(
    model=None,
    temperature=None,
    marker_list=None,
    tissue="lung",
    species="human",
    additional_info=None,
    provider="openrouter",
    validator_involvement="v1",
    reasoning=None,
    use_reference=False,
    ...
)
```

**Returns**: `(analysis_result, conversation_history, reference_info)` tuple

**Use Case**: Annotate a single cluster with full conversation history for debugging or detailed analysis.

### `runCASSIA_batch` - Parallel Batch Processing

**Function**: [CASSIA_python/CASSIA/engine/tools_function.py:800-1000]()

**Key Features**:
- `ThreadPoolExecutor` for parallel execution [CASSIA_python/CASSIA/engine/tools_function.py:900-950]()
- `BatchProgressTracker` for real-time progress updates [CASSIA_python/CASSIA/core/progress_tracker.py:1-100]()
- Automatic HTML report generation

**Input**: DataFrame with `cluster` and `markers` columns, or direct CSV file path

**Output**: CSV summary + JSON conversation logs + HTML report

### `runCASSIA_pipeline` - Fast Mode with Quality Control

**Function**: [CASSIA_python/CASSIA/engine/tools_function.py:2000-2400]()

**Four-Stage Pipeline**:
1. **Batch Annotation**: Parallel initial annotations
2. **Quality Scoring**: Evaluate all annotations (0-100 scale)
3. **Conditional Boost**: Refine annotations below `score_threshold`
4. **Hierarchical Merging** (optional): Group related cell types

**Configuration Parameters**:
- `score_threshold`: Quality cutoff for boost (default: 75)
- `annotation_model`, `score_model`, `annotationboost_model`, `merge_model`: Per-stage model selection
- `merge_annotations`: Boolean to enable/disable merging

**Output**: `*_FINAL_RESULTS.csv` with merged annotations if enabled

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-2500]()

## Validation and Error Handling

### Input Validation

**Fail-Fast Validation**: All entry points call validation functions before processing:
- `validate_runCASSIA_inputs` [CASSIA_python/CASSIA/core/validation.py:1-100]()
- `validate_runCASSIA_batch_inputs` [CASSIA_python/CASSIA/core/validation.py:100-200]()

**Validation Checks**:
- Model name non-empty
- Temperature in valid range (0-1 for most providers)
- Marker list not empty
- Tissue/species provided
- Provider is valid or valid HTTP base URL

**Exception Type**: `CASSIAValidationError` [CASSIA_python/CASSIA/core/exceptions.py:1-50]() with actionable error messages

### API Key Validation

**Function**: `_validate_single_provider` [CASSIA_python/CASSIA/core/api_validation.py:1-100]()

**Provider-Specific Checks**:
- OpenAI: `OPENAI_API_KEY` must be set
- Anthropic: `ANTHROPIC_API_KEY` must be set
- OpenRouter: `OPENROUTER_API_KEY` must be set
- Custom HTTP providers: `CUSTOMIZED_API_KEY` or localhost exemption

**Error Messages**: Include instructions for setting API keys via `set_api_key(key, provider)` [CASSIA_python/CASSIA/engine/tools_function.py:184-204]()

### Retry Logic with Exponential Backoff

**Implementation**: [CASSIA_python/CASSIA/core/llm_utils.py:50-150]()

**Strategy**:
- Initial retry delay: 1 second
- Exponential backoff: delay *= 2 on each retry
- Max retries: configurable (default: 3)
- Exceptions triggering retry: Rate limit, temporary network errors

**Fast-Fail Cases**: Authentication errors, invalid model names

Sources: [CASSIA_python/CASSIA/core/validation.py:1-300](), [CASSIA_python/CASSIA/core/api_validation.py:1-150](), [CASSIA_python/CASSIA/core/llm_utils.py:1-200]()

## Reasoning Parameter (Extended Thinking)

CASSIA supports extended reasoning for compatible models (OpenAI GPT-5 series, Anthropic Claude Opus 4.5).

### Reasoning Configuration

**Parameter Format**:
```python
# Simple string format
reasoning="high"  # or "medium", "low"

# Dict format (advanced)
reasoning={"effort": "high"}
```

**Normalization**: `_normalize_reasoning` [CASSIA_python/CASSIA/engine/tools_function.py:154-171]() converts string to dict internally.

### How Reasoning Works

**Implementation**: Passed to `call_llm` function [CASSIA_python/CASSIA/core/llm_utils.py:1-100]() which includes reasoning tokens in API request.

**Effect**:
- `"high"`: Model spends more tokens "thinking" before responding, improving complex reasoning
- `"medium"`: Balanced reasoning time
- `"low"`: Minimal thinking tokens, faster but potentially less thorough

**Model Support**:
- OpenAI: `gpt-5.1`, `gpt-5-mini` (via `reasoning_effort` parameter)
- Anthropic: `claude-opus-4-5` (via extended thinking parameter)
- OpenRouter: Works with compatible models when provider supports it

**Use Cases**:
- Complex cell types with ambiguous markers → `reasoning="high"`
- Rare or non-canonical cell types → `reasoning="high"`
- Standard well-characterized cells → `reasoning="low"` or `None`

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:154-171](), [CASSIA_python/CASSIA/core/llm_utils.py:1-100]()

## Parallelization and Performance

### Thread-Based Parallelism

**Batch Processing**: Uses `ThreadPoolExecutor` [CASSIA_python/CASSIA/engine/tools_function.py:900-1000]()

**Parameter**: `max_workers` controls parallel thread count
- Default: 5-10 depending on function
- Recommendation: Set to number of clusters for optimal performance
- Constraint: Limited by API rate limits

### Progress Tracking

**Class**: `BatchProgressTracker` [CASSIA_python/CASSIA/core/progress_tracker.py:1-100]()

**Features**:
- Thread-safe progress updates with locks
- Real-time percentage and ETA calculation
- Cluster-level status tracking
- Clean terminal output without flashing

**Output Format**:
```
[Batch Progress] [████████████░░░░] 67% | Active: Cluster_3, Cluster_7
```

### Performance Optimization Patterns

**Gene ID Conversion**: Automatic conversion of Ensembl/Entrez IDs to gene symbols using `mygene` [CASSIA_python/CASSIA/core/gene_id_converter.py:1-200]()

**Top Marker Selection**: `get_top_markers` efficiently ranks genes by p-value, fold change, or combined score [CASSIA_python/CASSIA/core/marker_utils.py:21-143]()

**History Summarization**: `summarize_conversation_history` [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:27-94]() compresses long conversation histories to reduce token usage in annotation boost.

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:800-1000](), [CASSIA_python/CASSIA/core/progress_tracker.py:1-100]()

---