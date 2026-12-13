# Batch Processing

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

This document describes CASSIA's batch processing functionality, which enables parallel annotation of multiple cell clusters in a single execution. Batch processing is implemented through the `runCASSIA_batch` function, which orchestrates concurrent analysis of all clusters in a dataset using Python's ThreadPoolExecutor.

For analyzing individual clusters, see [Single Cluster Analysis](#7.1). For the integrated pipeline mode that combines batch processing with quality scoring and annotation boost, see [Pipeline Mode (Fast Mode)](#7.3).

---

## Overview

Batch processing is CASSIA's primary workflow for annotating complete single-cell RNA-seq datasets. Instead of annotating clusters one at a time, `runCASSIA_batch` processes multiple clusters in parallel, significantly reducing total analysis time. Each cluster is independently annotated by the Annotation Agent, validated, and formatted before results are aggregated into summary files and an interactive HTML report.

**Key Characteristics:**
- Parallel processing of multiple clusters using ThreadPoolExecutor
- Independent annotation pipeline for each cluster (Annotation → Validation → Formatting)
- Thread-safe progress tracking with BatchProgressTracker
- Automatic retry logic for failed API calls
- Consolidated output files with per-cluster results

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1-100](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:1-156]()

---

## Input Data Formats

### Supported Formats

`runCASSIA_batch` accepts marker gene data in three standardized formats, automatically detecting and processing each:

| Format | Primary Use | Key Columns Required |
|--------|-------------|---------------------|
| **Seurat FindAllMarkers** | R/Seurat workflows | `p_val`, `avg_log2FC`, `pct.1`, `pct.2`, `p_val_adj`, `cluster`, `gene` |
| **Scanpy rank_genes_groups** | Python/Scanpy workflows | `group`, `names`, `scores`, `pvals`, `pvals_adj`, `logfoldchanges` |
| **Simplified Two-Column** | Pre-processed data | `cluster`, `marker_genes` (comma-separated) |

### Data Loading and Preprocessing

```mermaid
graph TD
    Input["Input Data<br/>(DataFrame or CSV path)"]
    LoadData["Load Data<br/>pd.read_csv() or validate DataFrame"]
    DetectFormat["Detect Format<br/>Column inspection"]
    
    subgraph "Format-Specific Processing"
        Seurat["Seurat Format<br/>7 columns with stats"]
        Scanpy["Scanpy Format<br/>6 columns with group"]
        Simple["Simplified Format<br/>2 columns"]
    end
    
    ConvertIDs["convert_dataframe_gene_ids()<br/>Ensembl/Entrez → Symbols"]
    GetTopMarkers["get_top_markers()<br/>Filter & rank by method"]
    SplitMarkers["split_markers()<br/>Group by cluster"]
    
    Output["Cluster-Marker Mapping<br/>Dict[cluster_id, marker_list]"]
    
    Input --> LoadData
    LoadData --> DetectFormat
    DetectFormat --> Seurat
    DetectFormat --> Scanpy
    DetectFormat --> Simple
    
    Seurat --> ConvertIDs
    Scanpy --> ConvertIDs
    Simple --> ConvertIDs
    
    ConvertIDs --> GetTopMarkers
    GetTopMarkers --> SplitMarkers
    SplitMarkers --> Output
```

**Marker Gene Selection Process:**

1. **Gene ID Conversion**: Automatically converts Ensembl IDs or Entrez IDs to gene symbols using mygene
2. **Ranking**: Orders genes by the specified `ranking_method` (default: `avg_log2FC`)
3. **Filtering**: Applies thresholds (p_val_adj < 0.05, avg_log2FC > 0.25, min pct > 0.1)
4. **Top N Selection**: Selects top `n_genes` markers per cluster (default: 50)
5. **Cluster Grouping**: Splits markers into per-cluster lists for parallel processing

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:800-950](), [CASSIA_python/CASSIA/core/marker_utils.py:1-300](), [CASSIA_python/CASSIA/core/gene_id_converter.py:1-200]()

---

## Function Signature and Parameters

### Core Function

```python
runCASSIA_batch(
    marker,                    # Required
    output_name,              # Required
    model,                    # Required
    tissue,                   # Required
    species,                  # Required
    provider="openrouter",    # Required
    # Optional parameters...
)
```

### Parameter Reference

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| **Required** ||||
| `marker` | DataFrame or str | - | Marker data or path to CSV file |
| `output_name` | str | - | Base name for output files (no extension) |
| `model` | str | - | LLM model identifier (e.g., `"anthropic/claude-sonnet-4.5"`) |
| `tissue` | str | - | Tissue context (e.g., `"brain"`, `"lung"`) |
| `species` | str | - | Species context (e.g., `"human"`, `"mouse"`) |
| `provider` | str | `"openrouter"` | API provider or custom base URL |
| **Parallel Processing** ||||
| `max_workers` | int | `4` | Number of concurrent threads (recommend 75% of CPU cores) |
| **Marker Selection** ||||
| `n_genes` | int | `50` | Top N marker genes per cluster |
| `ranking_method` | str | `"avg_log2FC"` | Ranking method: `"avg_log2FC"`, `"p_val_adj"`, `"pct_diff"`, `"Score"` |
| `ascending` | bool or None | `None` | Sort direction (auto-determined if None) |
| `celltype_column` | str or None | `None` | Custom cluster ID column name |
| `gene_column_name` | str or None | `None` | Custom gene symbol column name |
| **LLM Configuration** ||||
| `temperature` | float | `0` | Sampling temperature (0=deterministic, 1=creative) |
| `validator_involvement` | str | `"v1"` | Validation strictness: `"v1"` (moderate), `"v0"` (strict) |
| `reasoning` | str or None | `None` | Reasoning effort for GPT-5 models: `"low"`, `"medium"`, `"high"` |
| **Analysis Context** ||||
| `additional_info` | str or None | `None` | Optional experimental context |
| **Error Handling** ||||
| `max_retries` | int | `1` | Maximum API retry attempts per cluster |
| **Output Control** ||||
| `verbose` | bool | `True` | Enable progress tracking display |

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1000-1200](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:93-120]()

---

## Parallel Execution Architecture

### ThreadPoolExecutor Design

```mermaid
graph TB
    subgraph "Main Thread"
        MainFunc["runCASSIA_batch()"]
        ValidateInputs["validate_runCASSIA_batch_inputs()<br/>Fail-fast validation"]
        PrepareData["Prepare Data<br/>split_markers() → cluster_dict"]
        CreateExecutor["ThreadPoolExecutor<br/>max_workers threads"]
        TrackProgress["BatchProgressTracker<br/>Thread-safe progress"]
        AggregateResults["Aggregate Results<br/>Collect futures"]
        GenerateOutputs["Generate Outputs<br/>CSV + JSON + HTML"]
    end
    
    subgraph "Worker Threads (Parallel)"
        Worker1["Worker Thread 1<br/>process_cluster(cluster_0)"]
        Worker2["Worker Thread 2<br/>process_cluster(cluster_1)"]
        Worker3["Worker Thread 3<br/>process_cluster(cluster_2)"]
        WorkerN["Worker Thread N<br/>process_cluster(cluster_N)"]
    end
    
    subgraph "Per-Cluster Pipeline"
        AnnotationAgent["Annotation Agent<br/>runCASSIA()"]
        ValidationAgent["Validation Agent<br/>validator_v0/v1"]
        FormattingAgent["Formatting Agent<br/>Extract structured result"]
        RetryLogic["Retry Logic<br/>max_retries attempts"]
    end
    
    MainFunc --> ValidateInputs
    ValidateInputs --> PrepareData
    PrepareData --> CreateExecutor
    CreateExecutor --> Worker1
    CreateExecutor --> Worker2
    CreateExecutor --> Worker3
    CreateExecutor --> WorkerN
    
    Worker1 --> AnnotationAgent
    Worker2 --> AnnotationAgent
    Worker3 --> AnnotationAgent
    WorkerN --> AnnotationAgent
    
    AnnotationAgent --> ValidationAgent
    ValidationAgent --> FormattingAgent
    FormattingAgent --> RetryLogic
    
    Worker1 -.update.-> TrackProgress
    Worker2 -.update.-> TrackProgress
    Worker3 -.update.-> TrackProgress
    WorkerN -.update.-> TrackProgress
    
    RetryLogic -.return result.-> AggregateResults
    AggregateResults --> GenerateOutputs
```

**Execution Flow:**

1. **Input Validation**: `validate_runCASSIA_batch_inputs()` checks all parameters before processing starts (fail-fast)
2. **Data Preparation**: `split_markers()` creates a dictionary mapping cluster IDs to marker gene lists
3. **Thread Pool Creation**: `ThreadPoolExecutor` with `max_workers` threads is initialized
4. **Task Submission**: Each cluster is submitted as a `process_cluster()` task to the executor
5. **Parallel Processing**: Worker threads independently process clusters through the annotation pipeline
6. **Progress Tracking**: `BatchProgressTracker` provides thread-safe progress updates
7. **Result Collection**: Main thread collects results via `as_completed()` iterator
8. **Output Generation**: Aggregated results are written to CSV, JSON, and HTML files

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1200-1500](), [CASSIA_python/CASSIA/core/progress_tracker.py:1-200]()

---

## Progress Tracking System

### BatchProgressTracker Implementation

```mermaid
stateDiagram-v2
    [*] --> Initialized: Create tracker
    
    Initialized --> Submitted: submit_task(cluster_id)
    Submitted --> Running: start_task(cluster_id)
    Running --> Completed: complete_task(cluster_id)
    Running --> Retrying: retry_task(cluster_id)
    Retrying --> Running: Retry attempt
    Running --> Failed: fail_task(cluster_id, error)
    
    Completed --> [*]: All clusters done
    Failed --> [*]: Track failures
    
    note right of Running
        Thread-safe updates
        with threading.Lock()
    end note
    
    note right of Completed
        Update success counter
        Display progress bar
    end note
```

**Thread-Safety Mechanisms:**

The `BatchProgressTracker` class ensures thread-safe progress updates using Python's `threading.Lock`:

```python
class BatchProgressTracker:
    def __init__(self, total_tasks):
        self._lock = threading.Lock()  # Thread-safety
        self.total_tasks = total_tasks
        self.completed = 0
        self.failed = 0
        self.active_tasks = set()
        self.status = {}  # cluster_id -> status
```

**Progress Display:**

```
[Batch Progress] [████████████████░░░░░░] 16/24 clusters (67%) | Active: cluster_3, cluster_7
```

Components:
- **Progress Bar**: Visual indicator (30 characters wide)
- **Counters**: Completed/Total clusters and percentage
- **Active Tasks**: Currently processing cluster IDs
- **Real-time Updates**: Terminal output updates in-place (carriage return `\r`)

Sources: [CASSIA_python/CASSIA/core/progress_tracker.py:1-200](), [CASSIA_python/CASSIA/engine/tools_function.py:1300-1400]()

---

## Per-Cluster Processing Pipeline

### Single Cluster Execution

```mermaid
sequenceDiagram
    participant Executor as ThreadPoolExecutor
    participant Worker as Worker Thread
    participant Core as runCASSIA()
    participant LLM as LLM Provider
    participant Validator as Validator
    participant Tracker as BatchProgressTracker
    
    Executor->>Worker: Submit process_cluster(cluster_id)
    Worker->>Tracker: start_task(cluster_id)
    Worker->>Core: runCASSIA(marker_list, tissue, species)
    
    Core->>Core: construct_prompt_from_csv()
    Core->>LLM: call_llm(prompt, model, temperature)
    LLM-->>Core: Raw LLM response
    
    Core->>Validator: validator_v1() or validator_v0()
    
    alt Validation Passes
        Validator-->>Core: Validated response
        Core->>Core: formatting_agent_parse_response()
        Core-->>Worker: (general_type, sub_type, history)
    else Validation Fails
        Validator->>LLM: Request refinement
        LLM-->>Validator: Refined response
        Validator-->>Core: Validated response (after iterations)
    end
    
    Worker->>Tracker: complete_task(cluster_id)
    Worker-->>Executor: Return result tuple
```

**Error Handling and Retry Logic:**

```mermaid
graph TD
    Start["Process Cluster"]
    CallAPI["call_llm()<br/>API request"]
    CheckError{"API Error?"}
    CheckAuth{"Authentication<br/>Error?"}
    CheckRetries{"Retries<br/>< max_retries?"}
    
    Backoff["Exponential Backoff<br/>sleep(2^attempt)"]
    Retry["Retry Attempt"]
    Success["Return Result"]
    FailAuth["fail_task()<br/>Stop immediately"]
    FailMax["fail_task()<br/>Max retries exceeded"]
    
    Start --> CallAPI
    CallAPI --> CheckError
    CheckError -->|No Error| Success
    CheckError -->|Error| CheckAuth
    
    CheckAuth -->|Auth Error| FailAuth
    CheckAuth -->|Other Error| CheckRetries
    
    CheckRetries -->|Yes| Backoff
    Backoff --> Retry
    Retry --> CallAPI
    
    CheckRetries -->|No| FailMax
```

**Retry Strategy:**
1. **Authentication Errors**: Fail immediately, no retries (indicates invalid API key)
2. **Rate Limits / Transient Errors**: Retry with exponential backoff (2^attempt seconds)
3. **Max Retries**: Default 1 retry, configurable via `max_retries` parameter

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:400-800](), [CASSIA_python/CASSIA/core/llm_utils.py:1-300]()

---

## Output Files and Formats

### Generated Files

```mermaid
graph LR
    BatchFunc["runCASSIA_batch()"]
    
    subgraph "Output Files"
        Summary["{output_name}_summary.csv<br/>Annotation results"]
        Conversations["{output_name}_conversations.json<br/>Full conversation history"]
        Report["{output_name}_report.html<br/>Interactive HTML report"]
    end
    
    subgraph "Summary CSV Columns"
        Col1["Cluster"]
        Col2["Predicted General Cell Type"]
        Col3["Predicted Detailed Cell Type"]
        Col4["Possible Mixed Cell Types"]
        Col5["Marker List"]
        Col6["Iterations"]
        Col7["Model / Provider / Tissue / Species"]
    end
    
    subgraph "Conversations JSON Structure"
        JSON1["cluster_id → history array"]
        JSON2["Each entry: role + content"]
        JSON3["Complete conversation logs"]
    end
    
    BatchFunc --> Summary
    BatchFunc --> Conversations
    BatchFunc --> Report
    
    Summary --> Col1
    Summary --> Col2
    Summary --> Col3
    Summary --> Col4
    Summary --> Col5
    Summary --> Col6
    Summary --> Col7
    
    Conversations --> JSON1
    Conversations --> JSON2
    Conversations --> JSON3
```

### Summary CSV Structure

**Standard Columns:**

| Column | Type | Description |
|--------|------|-------------|
| `Cluster` | str | Cluster identifier from input data |
| `Predicted General Cell Type` | str | Broad cell type category |
| `Predicted Detailed Cell Type` | str | Specific cell subtype |
| `Possible Mixed Cell Types` | str | Alternative cell type hypotheses (if any) |
| `Marker List` | str | Comma-separated marker genes used |
| `Iterations` | int | Number of validation iterations required |
| `Model` | str | LLM model used for annotation |
| `Provider` | str | API provider used |
| `Tissue` | str | Tissue context provided |
| `Species` | str | Species context provided |

**Natural Sort Order:** Clusters are sorted using natural ordering (e.g., cluster_1, cluster_2, ..., cluster_10) via `natural_sort_key()` function.

### Conversations JSON Structure

```json
{
  "cluster_0": [
    {
      "role": "user",
      "content": "You are an expert biologist... [prompt]"
    },
    {
      "role": "assistant",
      "content": "Based on the markers CD79A, MS4A1... [response]"
    }
  ],
  "cluster_1": [
    {
      "role": "user",
      "content": "..."
    }
  ]
}
```

### HTML Report Features

The interactive HTML report includes:
- **Cluster Navigation**: Sortable table with clickable cluster IDs
- **Conversation History**: Expandable tooltips showing full reasoning
- **Metadata Display**: Model, provider, timestamp information
- **Export Options**: Print-friendly formatting

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1500-1700](), [CASSIA_python/CASSIA/core/utils.py:100-200](), [CASSIA_python/CASSIA/reports/generate_batch_report.py:1-500]()

---

## Integration with R Package

### R Function Wrapper

The CASSIA R package provides `runCASSIA_batch()` which wraps the Python implementation via reticulate:

```mermaid
graph TB
    RUser["R User Code"]
    RFunc["runCASSIA_batch()<br/>(R function)"]
    Reticulate["reticulate::py_call()"]
    PyFunc["py_cassia$runCASSIA_batch<br/>(Python function)"]
    
    subgraph "Data Conversion"
        RtoDF["R data.frame → Pandas DataFrame"]
        DFtoR["Pandas DataFrame → R data.frame"]
    end
    
    RUser --> RFunc
    RFunc --> RtoDF
    RtoDF --> Reticulate
    Reticulate --> PyFunc
    PyFunc --> DFtoR
    DFtoR --> RFunc
    RFunc --> RUser
```

**Key Differences in R Interface:**
- Parameters use R naming conventions (`NULL` instead of `None`)
- Data frames automatically converted between R and Python
- Results can be added to Seurat objects via `add_cassia_to_seurat()`

Example R usage:
```r
markers <- FindAllMarkers(seurat_obj)
runCASSIA_batch(
  marker = markers,
  output_name = "my_annotation",
  model = "anthropic/claude-sonnet-4.5",
  tissue = "brain",
  species = "human",
  provider = "openrouter"
)
```

Sources: [CASSIA_R/inst/python/CASSIA/engine/tools_function.py:1-100](), [CASSIA_R/NAMESPACE:1-59](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:1-173]()

---

## Performance Considerations

### Optimal Worker Count

**Recommendation:** Set `max_workers` to approximately 75% of CPU cores to balance:
- **Parallel Throughput**: More workers = faster completion for large datasets
- **API Rate Limits**: Too many concurrent requests may trigger rate limiting
- **Memory Usage**: Each worker maintains conversation history in memory

```python
import multiprocessing
optimal_workers = max(1, int(multiprocessing.cpu_count() * 0.75))
```

### API Cost Management

**Cost Estimation:**
- Each cluster requires 1-5 API calls (depending on validation iterations)
- Cost varies by model tier:
  - `fast` tier (e.g., `google/gemini-2.5-flash`): ~$0.0001 per cluster
  - `balanced` tier (e.g., `anthropic/claude-sonnet-4.5`): ~$0.001 per cluster
  - `best` tier (e.g., `openai/gpt-5.1`): ~$0.01 per cluster

**Optimization Strategies:**
1. Use `validator_involvement="v1"` (moderate validation) instead of `"v0"` to reduce iterations
2. Set `temperature=0` for reproducible, deterministic results (no sampling overhead)
3. Adjust `n_genes` to balance annotation quality vs. prompt token count

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:100-200](), [CASSIA_python/CASSIA/core/model_settings.py:1-100]()

---

## Error Handling Patterns

### Common Failure Scenarios

| Error Type | Cause | Resolution |
|------------|-------|------------|
| **Authentication Error** | Invalid API key | Fails immediately, no retries. Check API key via `validate_api_keys()` |
| **Rate Limit Error** | Too many concurrent requests | Automatic retry with exponential backoff |
| **Validation Failure** | LLM response format issues | Automatic refinement loop (up to 5 iterations) |
| **Empty Marker List** | No genes pass filtering criteria | Logged as warning, cluster skipped |
| **Model Not Found** | Invalid model identifier | Fails at validation phase with detailed error message |

### Batch-Level Error Handling

```python
try:
    runCASSIA_batch(
        marker=markers,
        output_name="results",
        model="anthropic/claude-sonnet-4.5",
        tissue="brain",
        species="human",
        provider="openrouter"
    )
except CASSIAValidationError as e:
    # Parameter validation failed before processing started
    print(f"Configuration error: {e}")
except Exception as e:
    # Runtime error during processing
    print(f"Processing error: {e}")
```

**Partial Success Handling:**
- Batch processing continues even if individual clusters fail
- Failed clusters are logged with error messages
- Summary CSV includes only successfully annotated clusters
- Conversation JSON contains entries for both successful and failed attempts

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:1400-1600](), [CASSIA_python/CASSIA/core/exceptions.py:1-200](), [CASSIA_python/CASSIA/core/validation.py:200-400]()

---

## Usage Examples

### Basic Python Usage

```python
import CASSIA
import pandas as pd

# Load marker data (any supported format)
markers = pd.read_csv("seurat_markers.csv")

# Run batch annotation
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="pbmc_annotation",
    model="anthropic/claude-sonnet-4.5",
    tissue="blood",
    species="human",
    provider="openrouter",
    max_workers=6,
    n_genes=50,
    temperature=0
)

# Output files generated:
# - pbmc_annotation_summary.csv
# - pbmc_annotation_conversations.json
# - pbmc_annotation_report.html
```

### Advanced Configuration

```python
CASSIA.runCASSIA_batch(
    marker=markers,
    output_name="brain_annotation",
    model="openai/gpt-5.1",
    tissue="hippocampus",
    species="mouse",
    provider="openrouter",
    max_workers=8,
    n_genes=75,
    temperature=0,
    validator_involvement="v0",  # Strict validation
    ranking_method="p_val_adj",  # Rank by p-value
    additional_info="Samples from Alzheimer's disease model at 12 months",
    reasoning="high",  # Extended reasoning for complex cases
    max_retries=2
)
```

### R Usage with Seurat Integration

```r
library(Seurat)
library(CASSIA)

# Extract markers from Seurat object
markers <- FindAllMarkers(seurat_obj, only.pos = TRUE)

# Run batch annotation
runCASSIA_batch(
  marker = markers,
  output_name = "seurat_annotation",
  model = "anthropic/claude-sonnet-4.5",
  tissue = "brain",
  species = "human",
  provider = "openrouter",
  max_workers = 4
)

# Add results back to Seurat object
seurat_obj <- add_cassia_to_seurat(
  seurat_obj = seurat_obj,
  cassia_results_path = "seurat_annotation_summary.csv",
  cluster_col = "seurat_clusters"
)
```

Sources: [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:11-156](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:11-173]()

---

## Comparison with Other Analysis Modes

| Feature | Single Cluster (`runCASSIA`) | Batch Processing (`runCASSIA_batch`) | Pipeline Mode (`runCASSIA_pipeline`) |
|---------|------------------------------|--------------------------------------|--------------------------------------|
| **Processing** | Sequential, one cluster | Parallel, multiple clusters | Parallel + quality scoring + boost |
| **Input** | Single marker list | Full marker DataFrame | Full marker DataFrame |
| **Output** | 3-tuple return value | CSV + JSON + HTML files | Organized folder structure |
| **Quality Scoring** | Manual (separate call) | Not included | Automatic |
| **Annotation Boost** | Manual (separate call) | Not included | Automatic for low scores |
| **Use Case** | Testing, single cluster | Standard annotation workflow | Production-ready pipeline |
| **Execution Time** | ~5-30 seconds | ~1-5 minutes (6 clusters) | ~5-10 minutes (includes scoring) |

**When to Use Batch Processing:**
- You have a complete dataset with multiple clusters
- You want straightforward annotation without quality assessment
- You need to inspect all cluster annotations before deciding on boost
- You're comparing different models or parameters

**When to Use Pipeline Mode Instead:**
- You want automatic quality control and refinement
- You need annotations merged into hierarchical categories
- You prefer a hands-off, production-ready workflow

Sources: [CASSIA_python/CASSIA/__init__.py:25-170](), [CASSIA_python/CASSIA/pipeline/pipeline.py:1-500]()

---