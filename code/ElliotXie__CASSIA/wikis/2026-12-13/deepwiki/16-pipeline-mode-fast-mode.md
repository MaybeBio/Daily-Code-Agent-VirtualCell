# Pipeline Mode (Fast Mode)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_python/README.md](CASSIA_python/README.md)
- [CASSIA_python/logo.png](CASSIA_python/logo.png)
- [CASSIA_python/logo2.png](CASSIA_python/logo2.png)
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

Pipeline Mode provides a streamlined, automated workflow that combines all major CASSIA analysis stages in a single function call: annotation, quality scoring, conditional annotation boost, and optional hierarchical merging. This mode is designed for users who want a complete end-to-end analysis with automatic quality control and refinement.

For individual cluster annotation, see [Single Cluster Analysis](#7.1). For parallel annotation without automatic quality control, see [Batch Processing](#7.2). For details on the quality scoring system, see [Quality Scoring Agent](#8.3). For annotation boost details, see [Annotation Boost Agent](#8.4). For merging functionality, see [Merging Agent](#8.7).

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:1-106](), [CASSIA_python/README.md:35-51]()

---

## Overview

Pipeline Mode executes a four-stage workflow through the `runCASSIA_pipeline` function (Python) or `runCASSIA_pipeline` function (R). Unlike batch processing which only performs annotation, pipeline mode includes automatic quality assessment and iterative refinement for low-confidence results.

### Key Differences from Batch Mode

| Feature | Batch Mode | Pipeline Mode |
|---------|-----------|---------------|
| Function | `runCASSIA_batch` | `runCASSIA_pipeline` |
| Quality Scoring | Manual (separate call to `runCASSIA_score_batch`) | Automatic |
| Annotation Boost | Manual (separate call per cluster) | Automatic for low-scoring clusters |
| Merging | Manual (separate call to `merge_annotations`) | Optional via parameter |
| Output Organization | Flat structure | Organized into 3 subfolders |
| Use Case | When you want control over each step | When you want automated quality control |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:5-8](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:1-156]()

---

## The Four Pipeline Stages

```mermaid
flowchart TD
    Input["Input: Marker Gene Data<br/>(DataFrame or file path)"]
    
    Stage1["Stage 1: Annotation<br/>runCASSIA_batch<br/>Model: annotation_model<br/>Provider: annotation_provider"]
    
    Stage2["Stage 2: Quality Scoring<br/>runCASSIA_score_batch<br/>Model: score_model<br/>Provider: score_provider"]
    
    Decision{"Score Check<br/>For each cluster:<br/>Score >= score_threshold?"}
    
    Stage3["Stage 3: Annotation Boost<br/>runCASSIA_annotationboost<br/>Model: annotationboost_model<br/>Provider: annotationboost_provider"]
    
    Bypass["High Quality<br/>No boost needed"]
    
    Stage4{"Stage 4: Merging<br/>(Optional)<br/>merge_annotations=True?"}
    
    Merge["merge_annotations_all<br/>Model: merge_model<br/>Provider: merge_provider<br/>3 granularity levels"]
    
    NoMerge["Skip merging"]
    
    Output["Output:<br/>01_annotation_report/<br/>02_annotation_boost/<br/>03_csv_files/"]
    
    Input --> Stage1
    Stage1 --> Stage2
    Stage2 --> Decision
    
    Decision -->|"Score < threshold"| Stage3
    Decision -->|"Score >= threshold"| Bypass
    
    Stage3 --> Stage4
    Bypass --> Stage4
    
    Stage4 -->|"Yes"| Merge
    Stage4 -->|"No"| NoMerge
    
    Merge --> Output
    NoMerge --> Output
```

**Diagram: Pipeline Execution Flow with Function Calls**

### Stage 1: Annotation

The pipeline begins by calling `runCASSIA_batch` internally to annotate all clusters in parallel. This stage uses the `annotation_model` and `annotation_provider` parameters.

- Processes all clusters using `max_workers` parallel threads
- Applies marker gene filtering and ranking using `ranking_method`
- Generates initial cell type predictions with reasoning
- Produces `{output_name}_summary.csv` and `{output_name}_conversations.json`

### Stage 2: Quality Scoring

After annotation, the pipeline automatically invokes `runCASSIA_score_batch` to assess the quality of each cluster's annotation. This stage uses the `score_model` and `score_provider` parameters.

- Evaluates reasoning quality, marker gene consistency, and biological plausibility
- Assigns scores from 0-100 for each cluster
- Produces `{output_name}_scored.csv` with score column added
- Scores are used to determine which clusters need refinement

### Stage 3: Annotation Boost (Conditional)

For clusters scoring below `score_threshold` (default: 75), the pipeline automatically triggers `runCASSIA_annotationboost` for iterative refinement. This stage uses the `annotationboost_model` and `annotationboost_provider` parameters.

- Only executes for low-confidence annotations
- Implements multi-round reasoning with gene checking
- Creates a separate subfolder per boosted cluster in `02_annotation_boost/`
- Generates detailed boost reports showing the refinement process

### Stage 4: Merging (Optional)

If `merge_annotations=True` (default), the pipeline calls `merge_annotations_all` to group detailed cell types into hierarchical categories. This stage uses the `merge_model` and `merge_provider` parameters.

- Creates three levels of granularity: broad, detailed, very_detailed
- Produces `{output_name}_merged.csv`
- All results are combined into `{output_name}_FINAL_RESULTS.csv`

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:64-96]()

---

## Function Interface

### Python Signature

```python
CASSIA.runCASSIA_pipeline(
    output_file_name: str,
    tissue: str,
    species: str,
    marker: Union[pd.DataFrame, str],
    max_workers: int = 6,
    overall_provider: str = "openrouter",
    score_threshold: int = 75,
    additional_info: Optional[str] = None,
    validator_involvement: str = "v1",
    merge_annotations: bool = True,
    annotation_model: str = "anthropic/claude-sonnet-4.5",
    annotation_provider: str = "openrouter",
    score_model: str = "openai/gpt-5.1",
    score_provider: str = "openrouter",
    annotationboost_model: str = "anthropic/claude-sonnet-4.5",
    annotationboost_provider: str = "openrouter",
    merge_model: str = "google/gemini-2.5-flash",
    merge_provider: str = "openrouter",
    overall_reasoning: Optional[str] = None,
    annotation_reasoning: Optional[str] = None,
    score_reasoning: Optional[str] = None,
    annotationboost_reasoning: Optional[str] = None,
    merge_reasoning: Optional[str] = None,
    # ... additional batch processing parameters
)
```

### R Signature

```r
runCASSIA_pipeline(
    output_file_name,
    tissue,
    species,
    marker,
    max_workers = 6,
    overall_provider = "openrouter",
    score_threshold = 75,
    additional_info = NULL,
    validator_involvement = "v1",
    merge_annotations = TRUE,
    annotation_model = "anthropic/claude-sonnet-4.5",
    annotation_provider = "openrouter",
    score_model = "openai/gpt-5.1",
    score_provider = "openrouter",
    annotationboost_model = "anthropic/claude-sonnet-4.5",
    annotationboost_provider = "openrouter",
    merge_model = "google/gemini-2.5-flash",
    merge_provider = "openrouter",
    overall_reasoning = NULL,
    annotation_reasoning = NULL,
    score_reasoning = NULL,
    annotationboost_reasoning = NULL,
    merge_reasoning = NULL
    # ... additional batch processing parameters
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:31-62](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:31-62]()

---

## Key Parameters

### Required Parameters

| Parameter | Type | Description |
|-----------|------|-------------|
| `output_file_name` | String | Base name for output folder and files |
| `tissue` | String | Tissue type (e.g., "brain", "blood", "lung") |
| `species` | String | Species (e.g., "human", "mouse") |
| `marker` | DataFrame/path | Marker gene data in any supported format |

### Pipeline Control Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `max_workers` | 6 | Number of parallel threads for batch processing |
| `overall_provider` | `"openrouter"` | Default provider for all stages |
| `score_threshold` | 75 | Quality score threshold (0-100) that triggers annotation boost |
| `merge_annotations` | `True` / `TRUE` | Whether to perform hierarchical merging |
| `validator_involvement` | `"v1"` | Validation strictness: `"v1"` (moderate) or `"v0"` (strict) |
| `additional_info` | `None` / `NULL` | Optional experimental context to include in prompts |

### Stage-Specific Model Parameters

| Parameter | Default | Purpose |
|-----------|---------|---------|
| `annotation_model` | `"anthropic/claude-sonnet-4.5"` | Model for initial annotation |
| `annotation_provider` | `"openrouter"` | Provider for annotation model |
| `score_model` | `"openai/gpt-5.1"` | Model for quality scoring |
| `score_provider` | `"openrouter"` | Provider for score model |
| `annotationboost_model` | `"anthropic/claude-sonnet-4.5"` | Model for iterative refinement |
| `annotationboost_provider` | `"openrouter"` | Provider for boost model |
| `merge_model` | `"google/gemini-2.5-flash"` | Model for hierarchical merging |
| `merge_provider` | `"openrouter"` | Provider for merge model |

### Stage-Specific Reasoning Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `overall_reasoning` | `None` / `NULL` | Reasoning level for all stages: `"low"`, `"medium"`, `"high"` (GPT-5 only) |
| `annotation_reasoning` | `None` / `NULL` | Override reasoning level for annotation stage |
| `score_reasoning` | `None` / `NULL` | Override reasoning level for scoring stage |
| `annotationboost_reasoning` | `None` / `NULL` | Override reasoning level for boost stage |
| `merge_reasoning` | `None` / `NULL` | Override reasoning level for merging stage |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:31-62](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:31-62]()

---

## Output Structure

Pipeline mode creates a timestamped main folder containing three organized subfolders:

```
CASSIA_Pipeline_{tissue}_{species}_{timestamp}/
├── 01_annotation_report/
│   └── {output_name}_report.html
├── 02_annotation_boost/
│   ├── {cluster_0}/
│   │   └── {output_name}_{cluster_0}_boosted_report.html
│   ├── {cluster_3}/
│   │   └── {output_name}_{cluster_3}_boosted_report.html
│   └── ... (one folder per low-scoring cluster)
└── 03_csv_files/
    ├── {output_name}_summary.csv
    ├── {output_name}_conversations.json
    ├── {output_name}_scored.csv
    ├── {output_name}_merged.csv
    └── {output_name}_FINAL_RESULTS.csv
```

### Folder Contents

```mermaid
graph TD
    Main["CASSIA_Pipeline_{tissue}_{species}_{timestamp}/"]
    
    Folder1["01_annotation_report/"]
    Report1["{output_name}_report.html<br/>Interactive HTML with all initial annotations"]
    
    Folder2["02_annotation_boost/"]
    ClusterFolder1["{cluster_X}/<br/>One folder per low-scoring cluster"]
    Report2["{output_name}_{cluster_X}_boosted_report.html<br/>Detailed boost analysis and reasoning"]
    
    Folder3["03_csv_files/"]
    Summary["{output_name}_summary.csv<br/>Initial annotation results"]
    Conversations["{output_name}_conversations.json<br/>Full LLM conversation history"]
    Scored["{output_name}_scored.csv<br/>Annotations + quality scores"]
    Merged["{output_name}_merged.csv<br/>Hierarchical groupings (if enabled)"]
    Final["{output_name}_FINAL_RESULTS.csv<br/>Combined final results (PRIMARY OUTPUT)"]
    
    Main --> Folder1
    Main --> Folder2
    Main --> Folder3
    
    Folder1 --> Report1
    Folder2 --> ClusterFolder1
    ClusterFolder1 --> Report2
    Folder3 --> Summary
    Folder3 --> Conversations
    Folder3 --> Scored
    Folder3 --> Merged
    Folder3 --> Final
```

**Diagram: Pipeline Output File Structure**

### Output File Descriptions

| File | Location | Description |
|------|----------|-------------|
| `{output_name}_report.html` | `01_annotation_report/` | Interactive HTML report with all initial annotations, includes tooltips for conversation history |
| `{output_name}_{cluster}_boosted_report.html` | `02_annotation_boost/{cluster}/` | Per-cluster boost analysis (only for clusters scoring below threshold) |
| `{output_name}_summary.csv` | `03_csv_files/` | Initial annotation results from Stage 1 |
| `{output_name}_conversations.json` | `03_csv_files/` | Complete LLM conversation history for all clusters |
| `{output_name}_scored.csv` | `03_csv_files/` | Annotation results with quality scores from Stage 2 |
| `{output_name}_merged.csv` | `03_csv_files/` | Hierarchical groupings (if `merge_annotations=True`) |
| `{output_name}_FINAL_RESULTS.csv` | `03_csv_files/` | **Primary output**: Combined results including scores, boosted annotations (if any), and merged categories (if enabled) |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:64-96](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:64-96]()

---

## Score Threshold Logic

The `score_threshold` parameter (default: 75) acts as a quality gate that determines whether a cluster's annotation requires refinement through the Annotation Boost stage.

```mermaid
flowchart LR
    Annotation["Annotation Stage<br/>Produces initial predictions"]
    
    Scoring["Scoring Stage<br/>Evaluates each cluster<br/>Score: 0-100"]
    
    HighScore["High Quality<br/>Score >= score_threshold"]
    LowScore["Low Quality<br/>Score < score_threshold"]
    
    NoBoost["Skip Annotation Boost<br/>Use initial annotation"]
    Boost["Trigger Annotation Boost<br/>Iterative refinement"]
    
    Final["Combine Results"]
    
    Annotation --> Scoring
    Scoring --> HighScore
    Scoring --> LowScore
    
    HighScore --> NoBoost
    LowScore --> Boost
    
    NoBoost --> Final
    Boost --> Final
```

**Diagram: Quality Score Threshold Decision Logic**

### Score Interpretation

| Score Range | Quality Level | Pipeline Action |
|-------------|---------------|-----------------|
| 90-100 | Excellent | No boost needed, proceed directly to merging |
| 76-89 | Good | No boost needed if threshold is 75 (default) |
| 75 | Boundary | At default threshold - boost depends on exact value |
| 0-74 | Needs Improvement | Automatic annotation boost triggered |

### Threshold Configuration Strategies

| Threshold Value | Use Case | Trade-offs |
|----------------|----------|------------|
| 90 | Maximum quality focus | More clusters get boosted; slower but highest quality |
| 75 (default) | Balanced approach | Good balance between quality and speed |
| 60 | Speed-optimized | Fewer clusters boosted; faster but lower quality threshold |
| 0 | Disable boost | No automatic refinement; equivalent to batch mode |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:46-47](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:46-47]()

---

## Model Configuration Strategy

Each pipeline stage can use a different model and provider, allowing you to optimize for quality, speed, or cost at each step.

```mermaid
graph TB
    Overall["overall_provider<br/>Default for all stages"]
    
    subgraph "Stage 1: Annotation"
        Ann_Model["annotation_model<br/>Default: anthropic/claude-sonnet-4.5"]
        Ann_Provider["annotation_provider<br/>Overrides overall_provider"]
        Ann_Reasoning["annotation_reasoning<br/>Optional: low/medium/high"]
    end
    
    subgraph "Stage 2: Scoring"
        Score_Model["score_model<br/>Default: openai/gpt-5.1"]
        Score_Provider["score_provider<br/>Overrides overall_provider"]
        Score_Reasoning["score_reasoning<br/>Optional: low/medium/high"]
    end
    
    subgraph "Stage 3: Boost (Conditional)"
        Boost_Model["annotationboost_model<br/>Default: anthropic/claude-sonnet-4.5"]
        Boost_Provider["annotationboost_provider<br/>Overrides overall_provider"]
        Boost_Reasoning["annotationboost_reasoning<br/>Optional: low/medium/high"]
    end
    
    subgraph "Stage 4: Merge (Optional)"
        Merge_Model["merge_model<br/>Default: google/gemini-2.5-flash"]
        Merge_Provider["merge_provider<br/>Overrides overall_provider"]
        Merge_Reasoning["merge_reasoning<br/>Optional: low/medium/high"]
    end
    
    Overall -.fallback.-> Ann_Provider
    Overall -.fallback.-> Score_Provider
    Overall -.fallback.-> Boost_Provider
    Overall -.fallback.-> Merge_Provider
```

**Diagram: Pipeline Model Configuration Hierarchy**

### Recommended Model Combinations

| Strategy | Annotation | Scoring | Boost | Merge | Rationale |
|----------|-----------|---------|-------|-------|-----------|
| **Best Quality** | `claude-sonnet-4.5` | `gpt-5.1` | `claude-opus-4` | `gemini-2.5-flash` | Highest accuracy at each stage |
| **Balanced** (default) | `claude-sonnet-4.5` | `gpt-5.1` | `claude-sonnet-4.5` | `gemini-2.5-flash` | Good quality/speed balance |
| **Speed-Optimized** | `gemini-2.5-flash` | `gemini-2.5-flash` | `gemini-2.5-flash` | `gemini-2.5-flash` | Fast execution, lower cost |
| **Cost-Optimized** | `gemini-2.5-flash` | `gpt-4o-mini` | `gemini-2.5-flash` | `gemini-2.5-flash` | Minimal API costs |

### Provider Flexibility

Each stage can use a different provider:

- `"openrouter"`: Multi-model gateway with access to all major providers
- `"openai"`: Direct OpenAI API for GPT models
- `"anthropic"`: Direct Anthropic API for Claude models
- Custom base URL: For DeepSeek, Qwen, or local models (Ollama, LM Studio)

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:40-62](), [CASSIA_python/README.md:36-51]()

---

## Usage Examples

### Minimal Example (Python)

```python
import CASSIA

# Load marker data
markers = CASSIA.loadmarker(marker_type="unprocessed")

# Run complete pipeline with defaults
CASSIA.runCASSIA_pipeline(
    output_file_name="my_analysis",
    tissue="brain",
    species="human",
    marker=markers
)
```

### Minimal Example (R)

```r
library(CASSIA)

# Load marker data
markers <- loadExampleMarkers()

# Run complete pipeline with defaults
runCASSIA_pipeline(
    output_file_name = "my_analysis",
    tissue = "brain",
    species = "human",
    marker = markers
)
```

### Advanced Configuration (Python)

```python
import CASSIA

# Custom configuration with high quality threshold
CASSIA.runCASSIA_pipeline(
    output_file_name="high_quality_analysis",
    tissue="large intestine",
    species="human",
    marker=marker_data,
    
    # Pipeline control
    max_workers=6,
    score_threshold=85,  # Higher threshold = more boost triggers
    merge_annotations=True,
    
    # Stage-specific models
    annotation_model="anthropic/claude-opus-4",
    score_model="openai/gpt-5.1",
    annotationboost_model="anthropic/claude-opus-4",
    merge_model="google/gemini-2.5-flash",
    
    # All use OpenRouter
    overall_provider="openrouter",
    
    # Experimental context
    additional_info="Samples from tumor microenvironment",
    
    # Extended reasoning for critical stages
    annotation_reasoning="high",
    score_reasoning="medium",
    annotationboost_reasoning="high"
)
```

### Custom Provider Example (Python)

```python
import CASSIA

# Use different providers for different stages
CASSIA.runCASSIA_pipeline(
    output_file_name="mixed_provider_analysis",
    tissue="blood",
    species="human",
    marker=markers,
    
    # Use OpenAI directly for annotation
    annotation_model="gpt-5.1",
    annotation_provider="openai",
    
    # Use Anthropic directly for scoring
    score_model="claude-sonnet-4.5",
    score_provider="anthropic",
    
    # Use OpenRouter for boost and merge
    annotationboost_model="anthropic/claude-sonnet-4.5",
    annotationboost_provider="openrouter",
    merge_model="google/gemini-2.5-flash",
    merge_provider="openrouter"
)
```

**Sources:** [CASSIA_python/README.md:35-51](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:9-19](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:9-19]()

---

## Performance Considerations

### Parallel Processing

The `max_workers` parameter controls parallelization in the annotation stage (Stage 1):

| System Resources | Recommended `max_workers` | Notes |
|------------------|--------------------------|-------|
| 4 CPU cores | 3 | 75% utilization |
| 8 CPU cores | 6 | 75% utilization |
| 16 CPU cores | 12 | 75% utilization |
| 32+ CPU cores | 16-24 | Consider API rate limits |

**Note**: The annotation boost stage (Stage 3) processes clusters sequentially, as each boost iteration builds on previous results.

### Execution Time Estimates

| Dataset Size | Clusters | Avg. Time | Bottleneck Stage |
|--------------|----------|-----------|------------------|
| Small | 5-10 | 5-15 min | Annotation |
| Medium | 11-20 | 15-40 min | Annotation + Boost |
| Large | 21-50 | 40-120 min | Annotation + Boost |

Time estimates assume:
- `max_workers=6`
- `score_threshold=75` (30-50% of clusters typically need boost)
- `merge_annotations=True`
- OpenRouter with Claude Sonnet 4.5 and GPT-5.1

### Cost Optimization

To reduce API costs while maintaining quality:

1. **Use faster models for Stage 4**: `merge_model="google/gemini-2.5-flash"` (default)
2. **Increase score threshold**: `score_threshold=85` to reduce boost frequency
3. **Reduce parallel workers**: Lower `max_workers` to avoid rate limit surcharges
4. **Disable merging if not needed**: `merge_annotations=False`
5. **Use cost-effective models**: Switch annotation to `gemini-2.5-flash` for preliminary analysis

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:97-102](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:109]()

---

## Integration with Seurat (R)

After running the pipeline, R users can easily integrate results back into Seurat objects:

```r
# Run pipeline
runCASSIA_pipeline(
    output_file_name = "my_analysis",
    tissue = "brain",
    species = "human",
    marker = markers,
    max_workers = 4
)

# Add results to Seurat object
seurat_obj <- add_cassia_to_seurat(
    seurat_obj = seurat_obj,
    cassia_results_path = "path/to/03_csv_files/my_analysis_FINAL_RESULTS.csv",
    cluster_col = "seurat_clusters",
    cassia_cluster_col = "Cluster"
)

# Columns added:
# - Cluster ID
# - Predicted General Cell Type
# - Predicted Detailed Cell Type
# - Possible Mixed Cell Types
# - Marker List
# - Quality Score (if from _scored.csv or _FINAL_RESULTS.csv)
# - Merged categories (if merge_annotations=TRUE)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:97-108](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:153-173]()

---

## When to Use Pipeline Mode

### Use Pipeline Mode When:

- You want a complete automated workflow with quality control
- You need high-confidence annotations and are willing to invest time in boost iterations
- You want hierarchical cell type groupings for downstream analysis
- You prefer organized output with clear folder structure
- You want automatic refinement of low-quality annotations

### Use Batch Mode Instead When:

- You want manual control over each analysis stage (scoring, boost, merging)
- You have very large datasets (50+ clusters) and want to selectively boost only specific clusters
- You need to experiment with different scoring or boost strategies
- You want to run scoring or boost with different models/parameters multiple times
- You need maximum flexibility in the workflow

### Use Single Cluster Mode Instead When:

- You're analyzing individual clusters in detail
- You're testing parameters or prompt configurations
- You want to understand the annotation process for specific cell types
- You're validating annotations manually

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:5-8](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:1-8]()

---