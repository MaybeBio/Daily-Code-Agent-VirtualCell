# Uncertainty Quantification

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_python/CASSIA/CASSIA_python_tutorial.py](CASSIA_python/CASSIA/CASSIA_python_tutorial.py)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)

</details>



## Purpose and Scope

Uncertainty Quantification in CASSIA assesses the robustness and reliability of cell type annotations by running multiple independent analyses and measuring consensus. This page documents the functions `runCASSIA_n_times` and `runCASSIA_batch_n_times`, which execute parallel iterations of cell type annotation and compute consensus scores to quantify prediction confidence.

**Related pages:**
- For single cluster annotation without uncertainty assessment, see [Single Cluster Analysis](#7.1)
- For batch processing without uncertainty assessment, see [Batch Processing](#7.2)
- For quality scoring of annotations, see [Quality Scoring Agent](#8.3)

**When to use Uncertainty Quantification:**
- When annotation confidence is critical for downstream analysis
- When marker profiles are ambiguous or contain mixed signals
- When validating annotation stability across different model temperatures
- When preparing publication-quality annotations requiring robustness metrics

---

## Core Functions Overview

CASSIA provides three main functions for uncertainty quantification, operating at different scales:

| Function | Scope | Returns | Primary Use Case |
|----------|-------|---------|------------------|
| `runCASSIA_n_times` | Single cluster | Dictionary of iteration results | Detailed analysis of one cluster |
| `runCASSIA_batch_n_times` | Multiple clusters | None (saves to files) | Large-scale robustness testing |
| `runCASSIA_n_times_similarity_score` | Single cluster with consensus | Consensus metrics + similarity score | Quantitative confidence assessment |

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:76-291]()

---

## Conceptual Overview

### Multiple Iterations Strategy

Uncertainty quantification runs the same annotation task N times with controlled variability (typically `temperature=0.3`) to assess prediction stability. Each iteration:

1. Uses identical input markers and context
2. Employs slight temperature variation to introduce sampling diversity
3. Runs independently in parallel for efficiency
4. Produces a complete annotation result (main type + subtype)

The distribution of results across iterations reveals annotation confidence:
- **High consensus** (>90% agreement) → Robust, unambiguous annotation
- **Moderate consensus** (70-89% agreement) → Reasonable confidence, minor variations
- **Low consensus** (<70% agreement) → Uncertain annotation, further investigation needed

### Parallelization Architecture

All uncertainty functions leverage Python's `ThreadPoolExecutor` for concurrent execution:

```mermaid
graph TB
    Input["Input: Marker Data + N Iterations"]
    Scheduler["ThreadPoolExecutor<br/>(max_workers)"]
    
    Worker1["Worker 1<br/>Iteration 1"]
    Worker2["Worker 2<br/>Iteration 2"]
    Worker3["Worker 3<br/>Iteration 3"]
    WorkerN["Worker N<br/>Iteration N"]
    
    Collector["Result Collector<br/>as_completed()"]
    
    Output["Output:<br/>All Results + Stats"]
    
    Input --> Scheduler
    Scheduler --> Worker1
    Scheduler --> Worker2
    Scheduler --> Worker3
    Scheduler --> WorkerN
    
    Worker1 --> Collector
    Worker2 --> Collector
    Worker3 --> Collector
    WorkerN --> Collector
    
    Collector --> Output
```

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:182-198, 270-290]()

---

## Function Specifications

### runCASSIA_batch_n_times

Executes batch uncertainty quantification across multiple clusters.

**Signature:**
```python
runCASSIA_batch_n_times(
    n: int,
    marker: DataFrame | str,
    output_name: str = "cell_type_analysis_results",
    model: str = None,
    temperature: float = None,
    tissue: str = "lung",
    species: str = "human",
    max_workers: int = 10,
    batch_max_workers: int = 5,
    provider: str = "openrouter",
    validator_involvement: str = "v1"
)
```

**Key Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `n` | int | Required | Number of iterations to run |
| `marker` | DataFrame/str | Required | Marker data or path to CSV |
| `output_name` | str | "cell_type_analysis_results" | Base name for output files |
| `model` | str | None | Model name (defaults to agent default) |
| `temperature` | float | None | Temperature (defaults to 0.3 for uncertainty) |
| `max_workers` | int | 10 | Workers per batch iteration |
| `batch_max_workers` | int | 5 | Concurrent batch runs |

**Default Model Selection:**

The function automatically selects appropriate defaults using the uncertainty agent configuration:

[CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:102-109]()

For `provider="openrouter"`, defaults are:
- `model`: "openai/gpt-5.1"  
- `temperature`: 0.3

**Output Files:**

Each iteration produces a complete batch analysis output:
- `{output_name}_1.json` - First iteration results
- `{output_name}_2.json` - Second iteration results
- `{output_name}_N.json` - Nth iteration results

Each file contains the full conversation history and annotations for all clusters in that iteration.

**Execution Flow:**

```mermaid
sequenceDiagram
    participant User
    participant Function as runCASSIA_batch_n_times
    participant Executor as ThreadPoolExecutor
    participant Batch as runCASSIA_batch
    participant Progress as BatchProgressTracker
    
    User->>Function: Call with n=5, marker data
    Function->>Function: Apply agent defaults
    Function->>Function: Validate inputs
    Function->>Executor: Create executor(batch_max_workers=5)
    
    loop For each iteration i in range(n)
        Executor->>Batch: Submit runCASSIA_batch(iteration i)
        Batch->>Progress: Update progress
        Batch-->>Executor: Return results
    end
    
    Executor->>Function: All futures completed
    Function->>User: Return None (results in files)
```

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:76-198]()

---

### runCASSIA_n_times

Executes uncertainty quantification for a single cluster.

**Signature:**
```python
runCASSIA_n_times(
    n: int,
    tissue: str,
    species: str,
    additional_info: str,
    temperature: float,
    marker_list: list,
    model: str,
    max_workers: int = 10,
    provider: str = "openrouter",
    validator_involvement: str = "v1"
)
```

**Key Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `n` | int | Number of parallel analyses to run |
| `marker_list` | list | List of marker genes for the cluster |
| `temperature` | float | Temperature for sampling (recommend 0.3) |
| `max_workers` | int | Maximum parallel workers |

**Returns:**

Dictionary mapping iteration index to results:
```python
{
    0: (main_cell_type, sub_cell_type, full_history),
    1: (main_cell_type, sub_cell_type, full_history),
    ...
    n-1: (main_cell_type, sub_cell_type, full_history)
}
```

**Internal Helper:**

The function uses `run_single_analysis` to execute each iteration:

[CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:204-227]()

Each worker:
1. Calls `runCASSIA` with identical parameters
2. Captures timing information
3. Returns results or None on error
4. Prints progress to console

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:232-290]()

---

### runCASSIA_n_times_similarity_score

Executes uncertainty quantification with LLM-based consensus scoring.

**Purpose:** Runs multiple iterations and uses an LLM to compare results, calculate similarity scores, and determine consensus cell types.

**Signature:**
```python
runCASSIA_n_times_similarity_score(
    tissue: str,
    species: str,
    additional_info: str,
    temperature: float,
    marker_list: list,
    model: str,
    n: int = 5,
    max_workers: int = 10,
    provider: str = "openrouter",
    main_weight: float = 0.5,
    sub_weight: float = 0.5
)
```

**Key Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `n` | int | 5 | Number of iterations |
| `main_weight` | float | 0.5 | Weight for main cell type in similarity |
| `sub_weight` | float | 0.5 | Weight for sub cell type in similarity |

**Returns Dictionary:**

```python
{
    "general_celltype_llm": str,        # Consensus main type
    "sub_celltype_llm": str,            # Consensus subtype
    "Possible_mixed_celltypes_llm": list,  # Potential mixed populations
    "similarity_score": float,          # 0-100 consensus score
    "consensus_types": list,            # Most frequent types
    "all_iterations": dict              # Complete iteration results
}
```

**Consensus Scoring Process:**

```mermaid
graph TD
    Start["N Iterations Complete"]
    Collect["Collect All Results"]
    Format["Format as Numbered List"]
    
    LLMPrompt["LLM Prompt:<br/>Compare and Score Similarity"]
    
    Extract["Extract Cell Types"]
    Calculate["Calculate Consensus"]
    
    Output["Return:<br/>- Consensus types<br/>- Similarity score<br/>- Mixed population info"]
    
    Start --> Collect
    Collect --> Format
    Format --> LLMPrompt
    LLMPrompt --> Extract
    Extract --> Calculate
    Calculate --> Output
    
    style LLMPrompt fill:#e1f5ff
```

**LLM Comparison Prompt Structure:**

The function constructs a prompt asking the LLM to:
1. Compare N annotation results
2. Assess similarity/consistency
3. Identify consensus cell types
4. Detect potential mixed populations
5. Assign a similarity score (0-100)

The LLM response is parsed to extract:
- `general_celltype_llm`: Most likely main cell type
- `sub_celltype_llm`: Most likely subtype
- `Possible_mixed_celltypes_llm`: Alternative interpretations
- `similarity_score`: Quantitative consensus metric

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:419-900]()

---

## Consensus Scoring Mechanism

### Result Parsing

After collecting N iterations, results are parsed using robust pattern matching to handle different LLM output formats:

**Pattern Matching Strategy:**

[CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:298-415]()

The `parse_results_to_dict` function tries multiple regex patterns in order:
1. Strict format: `result1:(cell_type, subtype)`
2. Case insensitive: `Result 1: (cell_type, subtype)`
3. Numbered format: `1. (cell_type, subtype)`
4. Flexible format: Any number followed by parentheses
5. Fallback: Sequential numbering of found pairs

### LLM-Based Comparison

The system uses a specialized LLM call to analyze all iteration results:

```mermaid
graph LR
    Results["N Iteration Results"]
    Prompt["Comparison Prompt"]
    LLM["LLM Analysis"]
    Parse["Parse Response"]
    
    Freq["Frequency Analysis"]
    Score["Similarity Score"]
    Consensus["Consensus Output"]
    
    Results --> Prompt
    Prompt --> LLM
    LLM --> Parse
    
    Parse --> Freq
    Parse --> Score
    
    Freq --> Consensus
    Score --> Consensus
```

**The LLM evaluates:**
- **Consistency:** How similar are the main cell types?
- **Confidence:** Are there clear patterns or significant variation?
- **Mixed signals:** Do results suggest multiple cell populations?
- **Biological plausibility:** Are variations biologically meaningful?

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:419-900]()

---

## Similarity Score Interpretation

The similarity score (0-100) quantifies annotation robustness:

| Score Range | Interpretation | Recommended Action |
|-------------|----------------|--------------------|
| 90-100 | Very high consensus | Accept annotation with high confidence |
| 75-89 | Good consensus | Accept annotation, note minor variations |
| 60-74 | Moderate consensus | Review for mixed populations or marker ambiguity |
| 40-59 | Low consensus | Consider annotation boost or additional markers |
| 0-39 | Very low consensus | Likely mixed population or poor marker quality |

**Factors affecting similarity scores:**
- Marker specificity (specific markers → higher scores)
- Population purity (mixed populations → lower scores)
- Model temperature (higher temperature → more variation)
- Annotation complexity (rare cell types → lower scores)

---

## Batch Similarity Scoring

### runCASSIA_similarity_score_batch

Calculates consensus scores across multiple clusters from iteration files.

**Purpose:** Given N iteration files from `runCASSIA_batch_n_times`, compute similarity scores for each cluster.

**Signature:**
```python
runCASSIA_similarity_score_batch(
    marker: DataFrame | str,
    file_pattern: str,
    output_name: str,
    max_workers: int = 10,
    model: str = None,
    provider: str = "openrouter",
    main_weight: float = 0.5,
    sub_weight: float = 0.5
)
```

**Workflow:**

```mermaid
graph TB
    Files["Input: N Iteration Files<br/>(file_pattern)"]
    Load["Load All CSV Files"]
    Group["Group by Cluster"]
    
    subgraph "Per Cluster Processing"
        Extract["Extract N Results"]
        Compare["LLM Comparison"]
        Score["Calculate Score"]
    end
    
    Aggregate["Aggregate All Scores"]
    Output["Output:<br/>- _similarity.csv<br/>- _FINAL_RESULTS.csv"]
    
    Files --> Load
    Load --> Group
    Group --> Extract
    Extract --> Compare
    Compare --> Score
    Score --> Aggregate
    Aggregate --> Output
```

**Output Files:**

1. **`{output_name}_similarity.csv`**: Detailed similarity analysis per cluster
   - Columns: cluster, general_celltype, sub_celltype, similarity_score, possible_mixed
   
2. **`{output_name}_FINAL_RESULTS.csv`**: Consensus annotations
   - Includes consensus cell types and confidence scores
   - Suitable for downstream analysis

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:900+]()

---

## Practical Usage Examples

### Example 1: Single Cluster Uncertainty

```python
import CASSIA

# Run 5 iterations for a specific cluster
results = CASSIA.runCASSIA_n_times(
    n=5,
    tissue="lung",
    species="human",
    marker_list=["CD4", "IL7R", "CCR7", "LTB"],
    model="openai/gpt-5.1",
    temperature=0.3,
    max_workers=5,
    provider="openrouter"
)

# Results contain 5 independent annotations
for i, (main, sub, history) in results.items():
    print(f"Iteration {i+1}: {main} / {sub}")
```

### Example 2: Batch Uncertainty with Files

```python
# Run 4 iterations of batch analysis
CASSIA.runCASSIA_batch_n_times(
    n=4,
    marker="markers.csv",
    output_name="uncertainty_analysis",
    tissue="brain",
    species="mouse",
    max_workers=6,
    batch_max_workers=2,  # Run 2 batches in parallel
    provider="openrouter"
)

# This produces:
# - uncertainty_analysis_1.json
# - uncertainty_analysis_2.json
# - uncertainty_analysis_3.json
# - uncertainty_analysis_4.json
```

### Example 3: Consensus Scoring

```python
# Run uncertainty analysis with consensus scoring
result = CASSIA.runCASSIA_n_times_similarity_score(
    tissue="heart",
    species="human",
    marker_list=["TNNT2", "MYH6", "NPPA"],
    model="openai/gpt-5.1",
    temperature=0.3,
    n=5,
    main_weight=0.5,
    sub_weight=0.5,
    provider="openrouter"
)

print(f"Consensus: {result['general_celltype_llm']}")
print(f"Subtype: {result['sub_celltype_llm']}")
print(f"Similarity: {result['similarity_score']}/100")
if result['Possible_mixed_celltypes_llm']:
    print(f"Mixed populations: {result['Possible_mixed_celltypes_llm']}")
```

---

## Progress Tracking

### Thread-Safe Progress Display

Both batch and single-cluster uncertainty functions implement thread-safe progress tracking:

[CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:123-136]()

**Progress Bar Format:**
```
[UQ Progress] [████████████░░░░░░░░░░░░░░░░░░] 3/5 batches (60%) | Active: Batch 4, Batch 5
```

**Components:**
- Visual progress bar (filled/empty blocks)
- Numerical progress (completed/total)
- Percentage completion
- Active batch indicators

This provides real-time feedback during long-running parallel operations without cluttering output.

---

## Error Handling

### Validation

Input validation occurs before any processing begins:

[CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:110-122]()

The `validate_runCASSIA_uncertainty_inputs` function checks:
- `n` > 0 (at least one iteration required)
- `marker_list` is not empty (for single cluster mode)
- Valid parameter types and ranges

### Partial Failure Handling

If some iterations fail but others succeed:
- Successful iterations are retained
- Failed iterations are logged with error messages
- Analysis continues with available results
- Warning indicates partial failure

**Example output:**
```
Warning: 1 of 5 iterations failed:
  - Iteration 3: API rate limit exceeded
Continuing with 4 successful iterations...
```

### Complete Failure

If ALL iterations fail, the function raises a RuntimeError with diagnostic information:

[CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:429-438]()

---

## Configuration and Defaults

### Agent Defaults

Uncertainty quantification uses specific defaults optimized for variability assessment:

[CASSIA_python/CASSIA/core/model_settings.py:379]()

**Default Configuration per Provider:**

| Provider | Default Model | Default Temperature | Rationale |
|----------|--------------|---------------------|-----------|
| openrouter | openai/gpt-5.1 | 0.3 | High capability, controlled variability |
| openai | gpt-5.1 | 0.3 | Latest model with reasoning |
| anthropic | claude-sonnet-4-5 | 0.3 | Balanced speed and quality |

**Temperature of 0.3** is specifically chosen to:
- Introduce sufficient sampling variation
- Maintain annotation quality
- Avoid excessive randomness
- Enable meaningful consensus detection

### Customizing Defaults

Override defaults by explicitly passing parameters:

```python
# Use custom model and temperature
CASSIA.runCASSIA_batch_n_times(
    n=3,
    marker=data,
    model="anthropic/claude-opus-4.5",  # Override default
    temperature=0.5,  # Higher variability
    provider="openrouter"
)
```

---

## Performance Considerations

### Parallel Execution Tuning

**Workers Per Batch (`max_workers`):**
- Default: 10
- Recommendation: Set equal to number of clusters for optimal throughput
- Trade-off: Higher values increase memory usage and API rate limit pressure

**Concurrent Batches (`batch_max_workers`):**
- Default: 5
- Recommendation: 2-3 for API rate limit safety
- Trade-off: Higher values may trigger rate limiting

**Example configuration for 20 clusters, 5 iterations:**
```python
runCASSIA_batch_n_times(
    n=5,
    marker=data,
    max_workers=20,        # One worker per cluster
    batch_max_workers=2,   # Conservative to avoid rate limits
    provider="openrouter"
)
```

### Execution Time Estimates

Approximate time for single-cluster uncertainty analysis:

| Iterations | Time per Iteration | Total Time | Workers |
|------------|-------------------|------------|---------|
| 3 | 20-30 sec | 1-1.5 min | 3 parallel |
| 5 | 20-30 sec | 1.5-2 min | 5 parallel |
| 10 | 20-30 sec | 2-3 min | 10 parallel |

Batch uncertainty scales linearly with number of clusters.

---

## Integration with Pipeline

Uncertainty quantification can be integrated into the full CASSIA pipeline:

```mermaid
graph LR
    Batch["runCASSIA_batch<br/>(Initial annotations)"]
    Score["runCASSIA_score_batch<br/>(Quality scores)"]
    
    Decision{"Low scores<br/>detected?"}
    
    Boost["runCASSIA_annotationboost<br/>(Improve quality)"]
    Uncertainty["runCASSIA_batch_n_times<br/>(Assess robustness)"]
    Similarity["runCASSIA_similarity_score_batch<br/>(Consensus scores)"]
    
    Final["Final Results:<br/>- Annotations<br/>- Quality scores<br/>- Consensus scores"]
    
    Batch --> Score
    Score --> Decision
    Decision -->|Yes| Boost
    Decision -->|No| Uncertainty
    Boost --> Uncertainty
    Uncertainty --> Similarity
    Similarity --> Final
```

**Use case:** After annotation boost improves low-scoring clusters, run uncertainty quantification to verify the improvements are stable and not artificially inflated.

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:320-367]()

---

## Summary

Uncertainty Quantification in CASSIA provides:

1. **Multiple parallel iterations** for robustness testing
2. **LLM-based consensus scoring** for quantitative confidence
3. **Thread-safe execution** for efficient processing
4. **Flexible configuration** for different analysis scales
5. **Interpretable similarity scores** for decision-making

**Key functions:**
- `runCASSIA_n_times`: Single cluster, N iterations
- `runCASSIA_batch_n_times`: Multiple clusters, N iterations
- `runCASSIA_n_times_similarity_score`: Single cluster with consensus
- `runCASSIA_similarity_score_batch`: Batch consensus calculation

**When to use uncertainty quantification:**
- Publication-quality annotations requiring confidence metrics
- Ambiguous marker profiles needing validation
- Mixed populations requiring careful assessment
- Critical downstream analyses where errors are costly

**Sources:** [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:1-900](), [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:320-536]()

---