

The `runCASSIA_batch` function is the core workhorse for high-throughput cell type annotation, enabling parallel processing of multiple cell clusters simultaneously. This function scales CASSIA's multi-agent annotation workflow from single-cluster analysis to batch-level operations while maintaining the same rigorous validation and quality control mechanisms.

## Architecture Overview

`runCASSIA_batch` orchestrates parallel annotation workflows using a thread pool executor pattern. Each cluster is processed independently through the complete multi-agent pipeline—Annotation Agent → Coupling Validator → Formatting Agent—with results aggregated into comprehensive output formats.

```mermaid
flowchart TD
    A[Input Marker Data] --> B[Data Processing]
    B --> B1[Gene ID Conversion<br/>if auto_convert_ids=True]
    B --> B2[Top Gene Extraction<br/>get_top_markers]
    
    B1 --> C[Thread Pool Executor<br/>max_workers]
    B2 --> C
    
    C --> D[Parallel Workers]
    
    subgraph WorkerThread [Per-Cluster Processing]
        D1[API Pre-validation<br/>if enabled]
        D2[Reference Agent<br/>optional]
        D3[runCASSIA<br/>Multi-agent pipeline]
        D4[Retry Logic<br/>exponential backoff]
    end
    
    D --> WorkerThread
    
    WorkerThread --> E[Result Aggregation]
    E --> F[Progress Tracking<br/>BatchProgressTracker]
    
    F --> G1[Output 1: Summary CSV]
    F --> G2[Output 2: Conversations JSON]
    F --> G3[Output 3: HTML Report]
    
    G1 --> H[Analysis Complete]
    G2 --> H
    G3 --> H
```

## Core Parameters and Configuration

### Input Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `marker` | DataFrame/str | required | Marker data as pandas DataFrame or CSV file path |
| `output_name` | str | "cell_type_analysis_results.json" | Base filename for outputs (extension auto-added) |
| `n_genes` | int | 50 | Number of top marker genes per cluster |
| `max_workers` | int | 10 | Maximum parallel processing threads |
| `model` | str | None | LLM model name (uses provider default if None) |
| `temperature` | float | None | Sampling temperature (uses default if None) |
| `provider` | str | "openrouter" | LLM provider: "openai", "anthropic", "openrouter", or custom URL |
| `tissue` | str | "lung" | Tissue context for annotation |
| `species` | str | "human" | Species context for annotation |

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L494-L520)

### Advanced Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `validator_involvement` | str | "v1" | Validation level: "v0" (none), "v1" (standard), "v2" (strict) |
| `reasoning` | str/dict | None | Reasoning effort for reasoning-enabled models: "high"/"medium"/"low" |
| `use_reference` | bool | False | Enable intelligent reference retrieval per cluster |
| `reference_model` | str | None | Model for complexity assessment (defaults to fast model) |
| `max_retries` | int | 1 | Retry attempts per cluster (exponential backoff) |
| `ranking_method` | str | "avg_log2FC" | Gene ranking method: "avg_log2FC", "p_val_adj", "pct_diff", "Score" |
| `auto_convert_ids` | bool | True | Auto-convert Ensembl/Entrez IDs to gene symbols |
| `validate_api_key_before_start` | bool | True | Pre-validate API key to prevent batch failures |

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L521-L540)

## Input Data Processing

`runCASSIA_batch` supports two input formats:

### 1. Pre-processed Marker Data
- **Format**: Two-column DataFrame with cluster names and comma-separated marker lists
- **Detection**: Automatically identified if DataFrame has exactly 2 columns or contains comma-separated marker lists
- **Usage**: Direct processing without gene ranking

```python
# Pre-processed format example
cluster_name,marker_genes
cluster0,CD3D,CD3E,CD3G,IL7R
cluster1,CD14,LYZ,S100A8,S100A9
```

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L613-L635)

### 2. Raw Marker Data
- **Format**: Full differential expression table with multiple statistical columns
- **Processing**: Automatically applies `get_top_markers` to extract top N genes per cluster
- **Ranking**: Supports multiple ranking methods via `ranking_method` parameter

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L636-L648)

### Gene ID Conversion
When `auto_convert_ids=True`, the function automatically detects and converts Ensembl/Entrez gene IDs to gene symbols using the `mygene` package. This feature handles common marker data formats from scRNA-seq analysis pipelines like Seurat or Scanpy.

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L650-L658)

## Parallel Processing Architecture

### Thread Pool Execution
The function uses `ThreadPoolExecutor` to process multiple clusters concurrently. Each worker thread executes the complete `runCASSIA` pipeline independently, ensuring thread-safety through result aggregation at the end.

```mermaid
sequenceDiagram
    participant Main as Main Thread
    participant Executor as ThreadPoolExecutor
    participant W1 as Worker 1
    participant W2 as Worker 2
    participant W3 as Worker 3
    participant LLM as LLM API
    
    Main->>Executor: Submit all cluster tasks
    Executor->>W1: Cluster 0 task
    Executor->>W2: Cluster 1 task
    Executor->>W3: Cluster 2 task
    
    par Parallel Execution
        W1->>LLM: API call for Cluster 0
        W2->>LLM: API call for Cluster 1
        W3->>LLM: API call for Cluster 2
    end
    
    LLM-->>W1: Response
    LLM-->>W2: Response
    LLM-->>W3: Response
    
    W1->>Main: Result 0
    W2->>Main: Result 1
    W3->>Main: Result 2
    
    Main->>Main: Aggregate & format outputs
```

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L758-L795)

### Progress Tracking
The `BatchProgressTracker` provides real-time progress monitoring:
- Displays completed/active/pending cluster counts
- Updates continuously as workers complete tasks
- Finalizes with success/failure summary

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L668-L672)

> [!TIP]
> **Worker Count Tuning**: Set `max_workers` based on your API rate limits and system resources. For OpenRouter (no rate limit), use 5-10 workers. For OpenAI/Anthropic (rate-limited), use 2-3 workers to avoid 429 errors.

## Error Handling and Resilience

### Authentication Error Fail-Fast
The `_AuthErrorTracker` implements intelligent fail-fast behavior for authentication errors:
- Monitors authentication errors across all workers
- Aborts remaining tasks after threshold (default: 2) auth errors
- Prevents repetitive error messages and wasted API calls
- Provides consolidated error guidance

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L448-L490), [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L720-L748)

### Retry Logic with Exponential Backoff
Transient failures trigger automatic retries with exponential backoff:
- **Attempt 1**: Immediate
- **Attempt 2**: Wait 2¹ = 2 seconds
- **Attempt 3**: Wait 2² = 4 seconds
- Authentication errors are NOT retried (fail-fast)

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L750-L785)

### API Key Pre-Validation
When `validate_api_key_before_start=True`, the function validates credentials before processing:
- Makes minimal test API call to verify key
- Prevents batch failures from invalid keys
- Can be disabled for custom HTTP endpoints

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L580-L596)

## Reference Agent Integration

The `use_reference=True` flag enables intelligent reference retrieval per cluster based on marker complexity:

```mermaid
flowchart LR
    A[Cluster Markers] --> B[Complexity Assessment]
    B --> C{Complexity Score}
    C -->|Low| D[Skip Reference]
    C -->|High| E[Retrieve Literature]
    E --> F[Format for Prompt]
    F --> G[Enhanced Annotation]
```

**Reference Statistics**: Tracks reference usage across the batch:
- **Used**: Clusters where reference was retrieved
- **Not Needed**: Clusters where reference was skipped (low complexity)
- **Errors**: Reference retrieval failures

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L660-L670), [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L782-L786)

## Output Files

`runCASSIA_batch` generates three output files with a shared base name:

### 1. Summary CSV (`{output_name}_summary.csv`)
Structured tabular format for downstream analysis:

| Column | Description |
|--------|-------------|
| Cluster ID | Original cluster identifier |
| Predicted General Cell Type | High-level cell classification |
| Predicted Detailed Cell Type | Specific sub-cell type(s) |
| Possible Mixed Cell Types | Detected mixed populations |
| Marker Number | Number of markers used |
| Marker List | Comma-separated marker genes |
| Iterations | Agent conversation rounds |
| Model/Provider/Tissue/Species | Analysis metadata |
| Reference Used | Yes/No (if `use_reference=True`) |

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L917-L936)

### 2. Conversation History JSON (`{output_name}_conversations.json`)
Complete agent conversation history for each cluster:

```json
{
  "cluster_0": {
    "annotations": ["agent message 1", "agent message 2"],
    "validations": ["validator message 1"],
    "formatting": "formatting agent output",
    "scoring": ""
  }
}
```

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L897-L913)

### 3. HTML Report (`{output_name}_report.html`)
Interactive web report with:
- Cluster-by-cluster annotation details
- Full conversation histories with formatting preserved
- Filtering and search capabilities
- Visual presentation of marker lists and cell types

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L964-L981)

## Usage Examples

### Basic Batch Annotation

```python
from CASSIA import runCASSIA_batch
import pandas as pd

# Load marker data
marker_df = pd.read_csv("my_markers.csv")

# Run batch annotation
runCASSIA_batch(
    marker=marker_df,
    output_name="results/batch_annotation",
    n_genes=30,
    model="google/gemini-2.5-flash",
    provider="openrouter",
    tissue="lung",
    species="human",
    max_workers=5
)
```

### With Reference Agent

```python
runCASSIA_batch(
    marker=marker_df,
    output_name="results/batch_with_ref",
    n_genes=50,
    model="anthropic/claude-3.5-sonnet",
    provider="openrouter",
    tissue="brain",
    species="mouse",
    use_reference=True,  # Enable intelligent reference retrieval
    reference_model="google/gemini-2.5-flash"  # Fast model for complexity check
)
```

### With Retry and Validation

```python
runCASSIA_batch(
    marker=marker_df,
    output_name="results/batch_robust",
    n_genes=40,
    model="openai/gpt-4o",
    provider="openai",
    tissue="intestine",
    species="human",
    max_workers=3,  # Lower for rate-limited APIs
    max_retries=3,  # More retries for stability
    validator_involvement="v2",  # Strict validation
    validate_api_key_before_start=True
)
```

## R Integration

The R package provides seamless access to `runCASSIA_batch` via reticulate:

```r
library(CASSIA)

# Load marker data
marker_df <- read.csv("my_markers.csv")

# Run batch annotation
result <- runCASSIA_batch(
  marker = marker_df,
  output_name = "results/batch_annotation",
  n_genes = 30,
  model = "google/gemini-2.5-flash",
  provider = "openrouter",
  tissue = "lung",
  species = "human",
  max_workers = 5
)
```

Sources: [annotator.R](CASSIA_R/R/annotator.R#L1-L50)

## Best Practices

### 1. Worker Configuration
- **OpenRouter**: 5-10 workers (no rate limit)
- **OpenAI/Anthropic**: 2-3 workers (respect rate limits)
- **Custom endpoints**: Test rate limits before scaling

### 2. Retry Strategy
- Use `max_retries=1-3` for production stability
- Exponential backoff prevents API overload
- Authentication errors trigger immediate fail-fast

### 3. Memory Management
- Large batches (>100 clusters): Process in chunks
- Memory-intensive operations: Gene ID conversion, progress tracking
- Monitor system resources when using high `max_workers`

### 4. Output Organization
- Use descriptive `output_name` with project context
- Organize output files by experiment/tissue
- Keep conversation JSONs for audit trails and debugging

### 5. Validation Selection
- **v0**: Fast annotation without validation (quick screening)
- **v1**: Standard validation (recommended for most use cases)
- **v2**: Strict validation (high-stakes analysis, publication)

## Integration with Other CASSIA Functions

`runCASSIA_batch` is designed to work seamlessly with other CASSIA components:

- **Quality Scoring**: Use `runCASSIA_score_batch` to evaluate annotation quality
- **Merging**: Use `merge_annotations` to group related clusters
- **Uncertainty Quantification**: Use `runCASSIA_batch` with multiple runs for confidence intervals
- **Pipeline**: Use `runCASSIA_pipeline` for fully automated end-to-end workflows

For automated end-to-end workflows, see [runCASSIA_pipeline: End-to-End Automated Workflow](11-runcassia_pipeline-end-to-end-automated-workflow).

For understanding the multi-agent architecture that `runCASSIA_batch` orchestrates, see [Multi-Agent System Architecture](6-multi-agent-system-architecture).

For configuring validator versions (v0/v1/v2), see [Understanding and Configuring Validator Versions](16-understanding-and-configuring-validator-versions-v0-v1-v2).