# Multi-Agent Framework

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



## Purpose and Scope

This document describes CASSIA's multi-agent LLM architecture for cell type annotation. It covers the design philosophy, agent roles, communication patterns, and execution flows. For details on individual agent implementations, see:
- Annotation workflow: [7.1](#7.1) Single Cluster Analysis
- Batch processing: [7.2](#7.2) Batch Processing  
- Pipeline mode: [7.3](#7.3) Pipeline Mode (Fast Mode)
- Specific agents: [8.1](#8.1) through [8.8](#8.8)

The multi-agent framework decomposes cell type annotation into specialized tasks, each handled by a dedicated agent with optimized prompts and model configurations. Agents collaborate through a structured conversation flow, enabling iterative refinement, quality assessment, and uncertainty quantification.

## Architecture Overview

CASSIA implements a modular multi-agent system where each agent specializes in a distinct aspect of cell type annotation. The framework supports both linear pipelines (annotation → validation → formatting) and optional enhancement agents (scoring, boost, merging, uncertainty quantification).

### Agent Categories

**Core Pipeline Agents** (always executed):
- **Annotation Agent**: Generates initial cell type predictions from marker genes
- **Validation Agent**: Checks consistency between predictions and markers
- **Formatting Agent**: Structures output into standardized JSON format

**Enhancement Agents** (optional):
- **Quality Scoring Agent**: Evaluates annotation confidence (0-100 scale)
- **Annotation Boost Agent**: Iteratively refines low-confidence annotations
- **Merging Agent**: Groups clusters into hierarchical categories
- **Subclustering Agent**: Analyzes sub-populations within major clusters
- **Uncertainty Quantification Agent**: Runs multiple iterations for consensus
- **Reference/RAG Agent**: Retrieves literature for complex cases

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-362](), [CASSIA_python/README.md:1-66]()

### Agent Execution Model

```mermaid
graph TB
    subgraph "Entry Points"
        runCASSIA["runCASSIA()<br/>(single cluster)"]
        runCASSIA_batch["runCASSIA_batch()<br/>(parallel clusters)"]
        runCASSIA_pipeline["runCASSIA_pipeline()<br/>(full workflow)"]
    end
    
    subgraph "Core Pipeline"
        _run_core_analysis["_run_core_analysis()"]
        AnnotationAgent["Annotation Agent<br/>run_cell_type_analysis*()"]
        ValidationAgent["Validation Agent<br/>validator_v0/v1"]
        FormattingAgent["Formatting Agent<br/>extract_json_from_reply()"]
    end
    
    subgraph "Optional Enhancement"
        QualityScoring["runCASSIA_score_batch()<br/>Quality Scoring Agent"]
        AnnotationBoost["runCASSIA_annotationboost()<br/>Annotation Boost Agent"]
        Merging["merge_annotations()<br/>Merging Agent"]
        Subclustering["runCASSIA_subclusters()<br/>Subclustering Agent"]
        UncertaintyQuant["runCASSIA_n_times()<br/>Uncertainty Agent"]
    end
    
    subgraph "LLM Integration"
        call_llm["call_llm()<br/>(unified LLM interface)"]
        ModelSettings["ModelSettings.get_agent_default()<br/>(per-agent config)"]
    end
    
    runCASSIA --> _run_core_analysis
    runCASSIA_batch --> _run_core_analysis
    runCASSIA_pipeline --> _run_core_analysis
    
    _run_core_analysis --> AnnotationAgent
    AnnotationAgent --> ValidationAgent
    ValidationAgent --> FormattingAgent
    
    runCASSIA_pipeline --> QualityScoring
    QualityScoring --> AnnotationBoost
    AnnotationBoost --> Merging
    
    runCASSIA_batch -.independent.-> Subclustering
    runCASSIA_batch -.independent.-> UncertaintyQuant
    
    AnnotationAgent --> call_llm
    ValidationAgent --> call_llm
    QualityScoring --> call_llm
    AnnotationBoost --> call_llm
    Merging --> call_llm
    
    call_llm --> ModelSettings
```

**Diagram: Multi-Agent Execution Flow with Code Entities**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:217-256](), [CASSIA_python/CASSIA/engine/tools_function.py:258-448]()

## Core Agent Pipeline

The core pipeline consists of three agents that execute sequentially for every annotation request. This pipeline is wrapped by the `_run_core_analysis()` function, which routes to provider-specific implementations.

### Annotation Agent

The Annotation Agent generates initial cell type predictions by analyzing marker gene expression patterns. It constructs prompts that include tissue/species context and marker genes ranked by significance.

**Implementation Functions**:
| Provider | Function | Location |
|----------|----------|----------|
| OpenAI | `run_cell_type_analysis()` | [CASSIA_python/CASSIA/engine/main_function_code.py]() |
| Anthropic | `run_cell_type_analysis_claude()` | [CASSIA_python/CASSIA/engine/main_function_code.py]() |
| OpenRouter | `run_cell_type_analysis_openrouter()` | [CASSIA_python/CASSIA/engine/main_function_code.py]() |
| Custom | `run_cell_type_analysis_custom()` | [CASSIA_python/CASSIA/engine/main_function_code.py]() |

**Default Configuration**:
```python
get_agent_default("annotation", provider)
# Returns: {"model": "openai/gpt-5.1", "temperature": 0}  # for OpenRouter
# Returns: {"model": "gpt-5.1", "temperature": 0}          # for OpenAI
# Returns: {"model": "claude-sonnet-4-5", "temperature": 0} # for Anthropic
```

The annotation agent constructs prompts using tissue and species context:

```python
prompt = f"""You are an expert biologist specializing in cell type annotation...
Tissue: {tissue}
Species: {species}
Markers: {marker_list}
{additional_info}"""
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:217-256](), [CASSIA_python/CASSIA/core/model_settings.py:337-368]()

### Validation Agent

The Validation Agent checks consistency between the annotation agent's predictions and the provided marker genes. CASSIA implements two validation modes controlled by the `validator_involvement` parameter:

**Validation Modes**:

| Mode | Description | Use Case |
|------|-------------|----------|
| `v1` (moderate) | Checks for major inconsistencies | Standard annotation (default) |
| `v0` (strict) | Rigorous validation with multiple refinement rounds | High-stakes annotation requiring maximum accuracy |

**Validation Logic**:
```python
if validator_involvement == "v1":
    # Moderate validation: check major inconsistencies
    validation_result = validator_v1(annotation, markers)
elif validator_involvement == "v0":
    # Strict validation: multiple refinement rounds
    validation_result = validator_v0(annotation, markers)
```

The validator can trigger refinement loops where the annotation agent revises its predictions based on validation feedback:

```mermaid
stateDiagram-v2
    [*] --> AnnotationAgent
    AnnotationAgent --> ValidationAgent
    ValidationAgent --> CheckConsistency
    CheckConsistency --> Pass: Consistent
    CheckConsistency --> Refine: Inconsistent
    Refine --> AnnotationAgent: Revision request
    Pass --> FormattingAgent
    FormattingAgent --> [*]
```

**Diagram: Validation Agent Refinement Loop**

Sources: [CASSIA_python/CASSIA/engine/main_function_code.py](), [CASSIA_python/CASSIA/engine/tools_function.py:258-362]()

### Formatting Agent

The Formatting Agent extracts structured output from the conversation history and converts it to a standardized JSON format. It ensures all annotations have consistent fields regardless of the underlying LLM's response format.

**Output Structure**:
```python
{
    "main_cell_type": str,      # General cell type
    "sub_cell_type": str,       # Specific subtype (if applicable)
    "key_markers": List[str],   # Supporting markers
    "reason": str               # Reasoning/explanation
}
```

**Implementation**:
```python
def extract_json_from_reply(full_conversation):
    """Extract structured output from conversation history"""
    # Parse JSON from various formats (XML tags, code blocks, etc.)
    # Fallback to LLM-based extraction if parsing fails
    return structured_output
```

The formatting agent handles multiple response formats from different LLM providers:
- XML tags: `<json>...</json>`
- Markdown code blocks: ` ```json ... ``` `
- Direct JSON objects

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:207-214](), [CASSIA_python/CASSIA/engine/main_function_code.py]()

## Optional Enhancement Agents

Enhancement agents extend the core pipeline with additional capabilities. These agents can be invoked independently or integrated into larger workflows.

### Quality Scoring Agent

The Quality Scoring Agent evaluates annotation confidence on a 0-100 scale by analyzing the reasoning quality, marker support, and alternative hypotheses.

**Function**: `runCASSIA_score_batch()`

**Scoring Criteria**:
- Reasoning clarity and logic (40 points)
- Marker gene support strength (30 points)
- Consideration of alternatives (20 points)
- Biological plausibility (10 points)

**Score Interpretation**:
| Score Range | Quality | Recommended Action |
|-------------|---------|-------------------|
| 90-100 | Excellent | Accept annotation |
| 75-89 | Good | Accept with minor review |
| 60-74 | Acceptable | Review carefully |
| < 60 | Poor | Consider annotation boost or manual review |

```python
# Example usage
runCASSIA_score_batch(
    marker=marker_df,
    input_file="annotations_summary.csv",
    model="gpt-5.1",              # Defaults from get_agent_default("scoring", provider)
    temperature=0.3,
    provider="openrouter"
)
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py](), [CASSIA_python/CASSIA/core/model_settings.py:337-368]()

### Annotation Boost Agent

The Annotation Boost Agent implements iterative refinement for low-confidence annotations. It uses a hypothesis-driven approach with gene expression checking to progressively narrow down cell type possibilities.

**Function**: `runCASSIA_annotationboost()`

**Search Strategies**:

| Strategy | Prompt Generator | Behavior |
|----------|-----------------|----------|
| Breadth-first (default) | `prompt_hypothesis_generator()` | Tests up to 3 hypotheses per iteration |
| Depth-first | `prompt_hypothesis_generator_depth_first()` | Tests 1 hypothesis deeply before pivoting |

**Iteration Flow**:

```mermaid
stateDiagram-v2
    [*] --> SummarizeHistory
    SummarizeHistory --> GenerateHypothesis
    GenerateHypothesis --> RequestGenes: <check_genes>
    RequestGenes --> FetchExpression: get_marker_info()
    FetchExpression --> AnalyzeResults
    AnalyzeResults --> Confirmed: Hypothesis supported
    AnalyzeResults --> Refuted: Hypothesis rejected
    AnalyzeResults --> Inconclusive: Ambiguous results
    Confirmed --> GoDeeper: Subtype classification
    Refuted --> GenerateHypothesis: Try alternative
    Inconclusive --> RequestGenes: More targeted genes
    GoDeeper --> CheckCompletion
    CheckCompletion --> FinalAnnotation: >= 2 rounds complete
    CheckCompletion --> RequestGenes: Continue refinement
    FinalAnnotation --> [*]
```

**Diagram: Annotation Boost Iterative Refinement**

**Gene Checking Mechanism**:
The boost agent uses XML tags to request additional gene expression data:
```xml
<check_genes>CD3D,CD3E,CD4,CD8A,FOXP3</check_genes>
```

The `get_marker_info()` function [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:473-702]() retrieves expression values for requested genes from the marker dataset.

**Conversation History Summarization**:
For efficiency, the boost agent summarizes previous annotation attempts using `summarize_conversation_history()` [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:27-94]():

```python
summary = summarize_conversation_history(
    full_history=conversation_text,
    provider=provider,
    model=model,
    temperature=temperature
)
# Compresses long histories from e.g., 5000 to 500 characters
```

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:1-25](), [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:96-239](), [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:473-702]()

### Subclustering Agent

The Subclustering Agent analyzes sub-populations within a major cluster type. It takes marker data for subclusters and identifies the most likely top-2 cell types for each subcluster.

**Functions**:
- `runCASSIA_subclusters()` - Single subclustering analysis
- `runCASSIA_n_subcluster()` - Multiple runs with consensus

**Workflow**:

```mermaid
graph LR
    Input["Subcluster Markers<br/>DataFrame"]
    ConstructPrompt["construct_prompt_from_csv_subcluster()<br/>(major_cluster_info context)"]
    AnnotateSubclusters["subcluster_agent_annotate_subcluster()<br/>(LLM call)"]
    ExtractResults["extract_subcluster_results_with_llm()<br/>(XML parsing)"]
    WriteCSV["write_results_to_csv()<br/>(structured output)"]
    
    Input --> ConstructPrompt
    ConstructPrompt --> AnnotateSubclusters
    AnnotateSubclusters --> ExtractResults
    ExtractResults --> WriteCSV
```

**Diagram: Subclustering Agent Pipeline**

**Prompt Structure**:
```python
prompt = f"""You are an expert biologist...
You will be given sets of highly expressed markers for some subclusters from the {major_cluster_info} cluster,
identify what is the most likely top2 cell type each marker set implies.

For each output, provide:
1. Key marker:
2. Explanation:
3. Most likely top2 cell types:

Remember these subclusters are from a {major_cluster_info} big cluster.
"""
```

**Output Format**:
The agent expects XML-structured results:
```xml
<cluster id="1">
<celltype1>CD8+ memory T cells</celltype1>
<celltype2>Tissue-resident memory CD8+ T cells</celltype2>
<reason>IL7R, CD8A, and CD8B suggest CD8+ T cell identity...</reason>
</cluster>
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:71-103](), [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:258-307](), [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:164-194]()

### Uncertainty Quantification Agent

The Uncertainty Quantification Agent runs multiple independent annotation iterations (n-times) and calculates consensus scores to quantify annotation reliability.

**Functions**:
- `runCASSIA_n_times()` - Single cluster, multiple iterations
- `runCASSIA_batch_n_times()` - Multiple clusters, multiple iterations per cluster

**Execution Pattern**:
```python
def runCASSIA_n_times(n, tissue, species, additional_info, temperature, 
                      marker_list, model, max_workers=10, provider="openrouter"):
    """Run n parallel analyses and return dict of results"""
    
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(run_single_analysis, (i, ...)) : i 
                   for i in range(n)}
        
        for future in as_completed(futures):
            index = futures[future]
            result = future.result()
            results[index] = result
    
    return results  # Dict mapping iteration number to (main_type, sub_type, reason)
```

**Consensus Calculation**:
After collecting n results, the system calls an LLM to analyze variability:

```python
consensus_prompt = f"""Analyze these {n} independent annotations:
{format_results_for_consensus(results)}

Calculate consensus score (0-100) based on:
- Agreement between iterations
- Consistency of reasoning
- Marker support strength

Output JSON:
{{
    "final_results": [general_type, specific_subtype],
    "possible_mixed_celltypes": [...],
    "consensus_score": 0-100
}}
"""
```

The consensus score indicates annotation robustness:
- **80-100**: Strong consensus across iterations
- **60-79**: Moderate agreement with some variation
- **< 60**: High variability, suggests mixed population or ambiguous markers

Sources: [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:76-198](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:232-290](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:419-502]()

### Merging Agent

The Merging Agent groups clusters into hierarchical categories at different granularity levels. This is useful for creating high-level summaries or organizing many clusters.

**Function**: `merge_annotations()` and `merge_annotations_all()`

**Granularity Levels**:
| Level | Description | Example |
|-------|-------------|---------|
| `broad` | General categories | "T cells", "Myeloid cells", "Epithelial cells" |
| `detailed` | Intermediate grouping | "CD4+ T cells", "CD8+ T cells", "NK cells" |
| `very_detailed` | Specific subtypes | "Regulatory T cells", "Memory CD4+ T cells" |

**Merging Workflow**:

```mermaid
graph TB
    Input["CSV with annotations<br/>(main_cell_type, sub_cell_type)"]
    LoadData["Load annotations"]
    ConstructPrompt["Construct merging prompt<br/>(granularity level)"]
    CallLLM["call_llm()<br/>(Merging Agent)"]
    ParseGroups["Parse hierarchical groups"]
    AssignLabels["Assign merged labels<br/>to clusters"]
    OutputCSV["Write *_merged.csv"]
    
    Input --> LoadData
    LoadData --> ConstructPrompt
    ConstructPrompt --> CallLLM
    CallLLM --> ParseGroups
    ParseGroups --> AssignLabels
    AssignLabels --> OutputCSV
```

**Diagram: Merging Agent Workflow**

**Example Usage**:
```python
# Merge at broad level
merge_annotations(
    input_file="annotations_summary.csv",
    output_file="broad_categories.csv",
    granularity="broad",
    model="gpt-4o",
    provider="openrouter"
)

# Merge at detailed level
merge_annotations(
    input_file="annotations_summary.csv",
    output_file="detailed_groups.csv",
    granularity="detailed",
    model="gpt-4o",
    provider="openrouter"
)
```

Sources: [CASSIA_python/CASSIA/agents/merging/merging_annotation.py](), [CASSIA_R/NAMESPACE:1-59]()

## Agent Configuration System

Each agent has configurable model and temperature settings managed through the `ModelSettings` class. This allows fine-tuned control over agent behavior and cost optimization.

### Agent Defaults

The `get_agent_default()` function [CASSIA_python/CASSIA/core/model_settings.py:337-368]() returns per-agent configuration:

```python
def get_agent_default(agent_name: str, provider: str) -> Dict[str, any]:
    """
    Get default model and temperature for a specific agent.
    
    Args:
        agent_name: 'annotation', 'scoring', 'merging', 'subclustering',
                   'subclustering_n', 'annotation_boost', 'uncertainty'
        provider: 'openai', 'anthropic', 'openrouter'
    
    Returns:
        {'model': str, 'temperature': float}
    """
```

**Agent Configuration Table**:

| Agent | OpenRouter Default | Temperature | Rationale |
|-------|-------------------|-------------|-----------|
| annotation | `openai/gpt-5.1` | 0.0 | Deterministic, high-quality reasoning |
| scoring | `openai/gpt-5.1` | 0.3 | Slightly varied scoring perspectives |
| annotation_boost | `anthropic/claude-sonnet-4.5` | 0.0 | Deep reasoning for refinement |
| merging | `google/gemini-2.5-flash` | 0.0 | Fast, deterministic grouping |
| subclustering | `openai/gpt-5.1` | 0.0 | High-quality subtype identification |
| subclustering_n | `openai/gpt-5.1` | 0.3 | Variability for consensus |
| uncertainty | `openai/gpt-5.1` | 0.3 | Varied iterations for robustness |

### Model Selection Strategies

CASSIA supports multiple model selection approaches:

**1. Explicit Model Names**:
```python
runCASSIA(model="gpt-5.1", provider="openai")
runCASSIA(model="claude-sonnet-4-5", provider="anthropic")
```

**2. Tier Shortcuts**:
```python
runCASSIA(model="best", provider="openrouter")      # -> anthropic/claude-sonnet-4.5
runCASSIA(model="balanced", provider="openai")      # -> gpt-4o
runCASSIA(model="fast", provider="openrouter")      # -> google/gemini-2.5-flash
```

**3. Fuzzy Aliases**:
```python
runCASSIA(model="gpt", provider="openai")           # -> gpt-5.1
runCASSIA(model="claude", provider="anthropic")     # -> claude-sonnet-4-5
runCASSIA(model="gemini", provider="openrouter")    # -> google/gemini-2.5-flash
```

**4. Agent Defaults (Recommended)**:
```python
# Let each agent use its optimized default
runCASSIA(model=None, temperature=None, provider="openrouter")
# Internally calls: get_agent_default("annotation", "openrouter")
```

Sources: [CASSIA_python/CASSIA/core/model_settings.py:166-236](), [CASSIA_python/CASSIA/core/model_settings.py:337-440]()

### Temperature Configuration

Temperature controls output randomness:

| Temperature | Behavior | Use Case |
|-------------|----------|----------|
| 0.0 | Deterministic | Annotation, merging (reproducibility) |
| 0.1-0.3 | Low variability | Scoring, uncertainty quantification |
| 0.5-0.7 | Moderate variability | Creative tasks (rarely used) |
| 0.8-1.0 | High variability | Not recommended for annotation |

Temperature can be overridden per function call:
```python
runCASSIA(model="gpt-5.1", temperature=0.5, provider="openai")
```

Sources: [CASSIA_python/CASSIA/core/model_settings.py:337-440]()

## Agent Communication Patterns

Agents communicate through structured conversation histories and intermediate data formats. Understanding these patterns is crucial for extending or debugging the framework.

### Conversation History Format

The core pipeline maintains a conversation history as a list of (role, message) tuples:

```python
conversation_history = [
    ("user", "Annotate these markers: GENE1, GENE2..."),
    ("assistant", "Based on the markers, this appears to be..."),
    ("user", "Validate: does GENE1 expression support this?"),
    ("assistant", "Yes, GENE1 is consistent because...")
]
```

This history flows through:
1. **Annotation Agent** → Initial prediction
2. **Validation Agent** → Consistency check (may append refinement rounds)
3. **Formatting Agent** → Extracts structured output from full history

### Inter-Agent Data Flow

```mermaid
graph TB
    subgraph "Core Pipeline"
        A1[Annotation Agent] -->|conversation_history| V1[Validation Agent]
        V1 -->|updated_history| F1[Formatting Agent]
        F1 -->|structured_output| Result1[JSON Result]
    end
    
    subgraph "Pipeline Mode"
        Result1 -->|CSV row| S1[Scoring Agent]
        S1 -->|score < threshold| B1[Annotation Boost]
        B1 -->|refined_annotation| S2[Re-score]
        S2 -->|all_annotations| M1[Merging Agent]
    end
    
    subgraph "Uncertainty Quantification"
        Result1 -->|iteration_1| UQ1[Collect Results]
        A1 -->|iteration_2...n| UQ1
        UQ1 -->|all_results| Consensus[Calculate Consensus]
    end
    
    Result1 -.CSV file.-> S1
```

**Diagram: Inter-Agent Data Flow**

### Agent Invocation Patterns

**Sequential Invocation** (Core Pipeline):
```python
# tools_function.py:_run_core_analysis()
result, history = run_cell_type_analysis(...)  # Annotation + Validation
structured = extract_json_from_reply(history)   # Formatting
return structured, history
```

**Conditional Invocation** (Pipeline Mode):
```python
# tools_function.py:runCASSIA_pipeline()
annotations = runCASSIA_batch(...)              # Core pipeline for all clusters
scores = runCASSIA_score_batch(...)             # Score all annotations

# Conditionally boost low-scoring clusters
for cluster_id, score in scores.items():
    if score < score_threshold:
        boosted = runCASSIA_annotationboost(cluster_id, ...)
        annotations[cluster_id] = boosted

# Merge if requested
if merge_annotations:
    merged = merge_annotations_all(annotations, ...)
```

**Parallel Invocation** (Uncertainty Quantification):
```python
# Uncertainty_quantification.py:runCASSIA_n_times()
with ThreadPoolExecutor(max_workers=max_workers) as executor:
    futures = {executor.submit(runCASSIA, ...): i for i in range(n)}
    results = {i: future.result() for i, future in futures.items()}

# Aggregate results
consensus = calculate_consensus(results)
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:217-256](), [CASSIA_python/CASSIA/engine/tools_function.py:258-448](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:232-290]()

## Execution Modes and Integration

The multi-agent framework supports three primary execution modes, each optimizing for different use cases.

### Single Cluster Mode

**Function**: `runCASSIA()`

Executes the core pipeline (Annotation → Validation → Formatting) for a single cluster:

```python
result, history, reference_info = runCASSIA(
    model="gpt-5.1",
    temperature=0,
    marker_list=["CD3D", "CD3E", "CD4", "IL7R"],
    tissue="lung",
    species="human",
    provider="openrouter",
    validator_involvement="v1"
)

# result structure:
# {
#     "main_cell_type": "T cell",
#     "sub_cell_type": "CD4+ T cell",
#     "key_markers": ["CD3D", "CD3E", "CD4"],
#     "reason": "Expression of CD3 complex and CD4..."
# }
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:258-362]()

### Batch Processing Mode

**Function**: `runCASSIA_batch()`

Parallelizes annotation across multiple clusters using `ThreadPoolExecutor`:

```python
runCASSIA_batch(
    marker=marker_dataframe,          # DataFrame with cluster_id and markers
    output_name="batch_results.json",
    model="gpt-5.1",
    temperature=0,
    tissue="lung",
    species="human",
    max_workers=10,                   # Parallel workers
    provider="openrouter"
)
```

**Parallel Execution Architecture**:

```mermaid
graph TB
    subgraph "Main Thread"
        LoadData[Load marker DataFrame]
        CreateExecutor[ThreadPoolExecutor<br/>max_workers=10]
        CollectResults[Collect Results]
        WriteOutput[Write JSON/CSV]
    end
    
    subgraph "Worker Threads"
        W1[Worker 1<br/>Cluster 0]
        W2[Worker 2<br/>Cluster 1]
        W3[Worker 3<br/>Cluster 2]
        WN[Worker N<br/>Cluster N]
    end
    
    subgraph "Progress Tracking"
        Tracker[BatchProgressTracker<br/>thread-safe updates]
    end
    
    LoadData --> CreateExecutor
    CreateExecutor --> W1
    CreateExecutor --> W2
    CreateExecutor --> W3
    CreateExecutor --> WN
    
    W1 --> Tracker
    W2 --> Tracker
    W3 --> Tracker
    WN --> Tracker
    
    Tracker --> CollectResults
    CollectResults --> WriteOutput
```

**Diagram: Batch Processing Parallel Execution**

**Progress Tracking**:
```python
class BatchProgressTracker:
    """Thread-safe progress tracking for batch operations"""
    def __init__(self, total):
        self._lock = threading.Lock()
        self._completed = 0
        self._total = total
    
    def update(self, cluster_id):
        with self._lock:
            self._completed += 1
            self._print_progress()
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py](), [CASSIA_python/CASSIA/core/progress_tracker.py]()

### Pipeline Mode (Fast Mode)

**Function**: `runCASSIA_pipeline()`

Integrates batch annotation, quality scoring, conditional boost, and optional merging in a single workflow:

```python
runCASSIA_pipeline(
    output_file_name="pipeline_results",
    tissue="lung",
    species="human",
    marker=marker_dataframe,
    max_workers=6,
    
    # Annotation stage
    annotation_model="openai/gpt-4o",
    annotation_provider="openrouter",
    
    # Scoring stage
    score_model="anthropic/claude-3.5-sonnet",
    score_provider="openrouter",
    score_threshold=75,                    # Boost if score < 75
    
    # Boost stage (conditional)
    annotationboost_model="anthropic/claude-3.5-sonnet",
    annotationboost_provider="openrouter",
    
    # Merging stage (optional)
    merge_annotations=True,
    merge_granularity="detailed"
)
```

**Pipeline Flow**:

```mermaid
stateDiagram-v2
    [*] --> BatchAnnotation
    BatchAnnotation --> QualityScoring
    QualityScoring --> ScoreCheck
    
    state ScoreCheck <<choice>>
    ScoreCheck --> HighQuality: score >= threshold
    ScoreCheck --> LowQuality: score < threshold
    
    LowQuality --> AnnotationBoost
    AnnotationBoost --> HighQuality
    
    HighQuality --> MergeCheck
    
    state MergeCheck <<choice>>
    MergeCheck --> Merging: merge_annotations=True
    MergeCheck --> FinalOutput: merge_annotations=False
    
    Merging --> FinalOutput
    FinalOutput --> [*]
```

**Diagram: Pipeline Mode Decision Flow**

**Output Files**:
- `{output_file_name}_summary.csv` - All annotations
- `{output_file_name}_conversations.json` - Full conversation histories
- `{output_file_name}_scored.csv` - Scores for each cluster
- `{output_file_name}_merged.csv` - Hierarchical groupings (if merging enabled)
- `{output_file_name}_FINAL_RESULTS.csv` - Consolidated results
- `{output_file_name}_report.html` - Interactive HTML report

Sources: [CASSIA_python/CASSIA/engine/tools_function.py]()

## Error Handling and Retry Logic

The multi-agent framework implements robust error handling with provider-specific retry strategies.

### Authentication Error Tracking

```python
# Global authentication error tracker (thread-safe)
_auth_error_tracker = {
    'has_auth_error': False,
    'error_message': None,
    'lock': threading.Lock()
}

def _set_auth_error(error_msg):
    with _auth_error_tracker['lock']:
        _auth_error_tracker['has_auth_error'] = True
        _auth_error_tracker['error_message'] = error_msg

def _has_auth_error():
    with _auth_error_tracker['lock']:
        return _auth_error_tracker['has_auth_error']
```

When an authentication error is detected in any worker thread during batch processing, all remaining tasks fail fast to avoid unnecessary API calls.

### Retry Mechanism

```python
def _run_with_retry(func, max_retries=3, *args, **kwargs):
    """Retry with exponential backoff"""
    for attempt in range(max_retries):
        try:
            return func(*args, **kwargs)
        except AuthenticationError as e:
            _set_auth_error(str(e))
            raise  # Fail fast on auth errors
        except RateLimitError as e:
            if attempt < max_retries - 1:
                wait_time = 2 ** attempt
                time.sleep(wait_time)
                continue
            raise
        except Exception as e:
            if attempt < max_retries - 1:
                continue
            raise
```

### Partial Failure Handling

In batch and uncertainty quantification modes, the framework distinguishes between total failure (all iterations failed) and partial failure (some succeeded):

```python
# Partial failure warning (some iterations succeeded)
if failed_iterations:
    print(f"Warning: {len(failed_iterations)} of {n} iterations failed:")
    for iter_num, err in failed_iterations[:5]:
        print(f"  - Iteration {iter_num}: {err[:80]}...")

# Total failure (all iterations failed)
if len(result_files) == 0 and len(failed_iterations) > 0:
    raise RuntimeError(
        f"SUBCLUSTERING BATCH FAILED - All {n} iterations failed\n"
        f"Sample error: {error_sample}\n"
    )
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:415-438](), [CASSIA_python/CASSIA/engine/tools_function.py]()

## Extending the Framework

The multi-agent architecture is designed for extensibility. New agents can be added following the existing patterns.

### Adding a New Agent

**1. Create Agent Module**:
```python
# CASSIA/agents/my_agent/my_agent.py

from CASSIA.core.llm_utils import call_llm
from CASSIA.core.model_settings import get_agent_default

def my_agent_function(input_data, model=None, temperature=None, provider="openrouter"):
    """New agent implementation"""
    
    # Apply agent defaults
    if model is None or temperature is None:
        defaults = get_agent_default("my_agent", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]
    
    # Construct prompt
    prompt = f"""You are a specialized agent for...
    {input_data}
    """
    
    # Call LLM
    result = call_llm(
        prompt=prompt,
        provider=provider,
        model=model,
        temperature=temperature
    )
    
    return result
```

**2. Add Agent Defaults to Configuration**:

Edit `CASSIA/core/data/model_settings.json`:
```json
{
  "agent_defaults": {
    "openrouter": {
      "my_agent": {
        "model": "openai/gpt-4o",
        "temperature": 0.3
      }
    }
  }
}
```

**3. Integrate with Existing Functions**:
```python
# In tools_function.py or separate module
def runCASSIA_with_my_agent(marker, output_name, ...):
    # Run core pipeline
    result = runCASSIA_batch(marker, ...)
    
    # Apply new agent
    enhanced_result = my_agent_function(result, ...)
    
    return enhanced_result
```

### Custom LLM Integration

CASSIA supports custom OpenAI-compatible endpoints through the `provider` parameter:

```python
# Local LLM (Ollama)
runCASSIA(
    model="llama3.2:90b",
    provider="http://localhost:11434/v1",
    marker_list=[...]
)

# Custom cloud endpoint
set_api_key("your-api-key", provider="https://api.custom-llm.com/v1")
runCASSIA(
    model="custom-model",
    provider="https://api.custom-llm.com/v1",
    marker_list=[...]
)
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:184-204](), [CASSIA_python/CASSIA/engine/tools_function.py:217-256]()

## Performance Optimization

### Parallelization Strategy

**Cluster-Level Parallelization**:
```python
# Optimal: max_workers = number of clusters (up to system CPU count)
runCASSIA_batch(
    marker=marker_df,
    max_workers=min(len(clusters), os.cpu_count())
)
```

**Iteration-Level Parallelization** (Uncertainty Quantification):
```python
# Run 10 iterations in parallel
runCASSIA_n_times(
    n=10,
    max_workers=10,
    marker_list=[...]
)
```

**Nested Parallelization** (Batch + Uncertainty):
```python
# Outer: 5 concurrent batches
# Inner: 10 workers per batch
runCASSIA_batch_n_times(
    n=5,
    batch_max_workers=5,
    max_workers=10,
    marker=marker_df
)
```

### Model Selection for Speed/Cost

| Use Case | Recommended Model | Rationale |
|----------|------------------|-----------|
| High-quality annotation | `gpt-5.1`, `claude-sonnet-4.5` | Best reasoning capability |
| Fast batch processing | `gemini-2.5-flash`, `gpt-4o-mini` | High throughput, lower cost |
| Cost-sensitive | `gemini-2.5-flash` | Lowest cost per token |
| Iterative refinement | `claude-sonnet-4.5` | Deep reasoning for boost |
| Scoring | `gpt-5.1` | Consistent evaluation |

### Caching and Reuse

**Conversation History Reuse**:
For iterative refinement, conversation history is preserved and reused:
```python
# Boost agent reuses previous annotation attempts
summary = summarize_conversation_history(full_history)
boost_prompt = f"""Previous analysis:
{summary}

Now let's investigate deeper...
"""
```

**Marker Processing Cache**:
Marker dataframes are processed once and reused:
```python
# Process once
marker_processed = get_top_markers(marker_raw, n_genes=50)

# Reuse for multiple analyses
for i in range(n):
    result = runCASSIA(marker_list=marker_processed[i])
```

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:27-94](), [CASSIA_python/CASSIA/core/marker_utils.py]()

---