

`runCASSIA_pipeline` is CASSIA's flagship orchestration function that automates the entire cell type annotation workflow from marker data input to final comprehensive reports. This unified pipeline integrates annotation, quality scoring, annotation merging, and intelligent low-score cluster re-analysis into a single, streamlined operation with organized output structure.

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L1-L49), [annotator.R](CASSIA_R/R/annotator.R)

## Pipeline Architecture

The pipeline orchestrates four major stages in sequence, with intelligent decision points and automatic quality control:

```mermaid
flowchart TD
    A[Input: Marker Data] --> B[Stage 1: Batch Annotation]
    B --> C{Merge Annotations?}
    C -->|Yes| D[Stage 2a: Annotation Merging]
    C -->|No| E[Stage 2b: Quality Scoring]
    D --> E
    E --> F{Scores Below Threshold?}
    F -->|Yes| G[Stage 3: Annotation Boost]
    F -->|No| H[Stage 4: Report Generation]
    G --> H
    H --> I[Output: Organized Results]
    
    style A fill:#e1f5e1
    style I fill:#e1f5e1
    style G fill:#fff3e0
```

### Stage 1: Batch Annotation
Performs parallel cell type annotation across all clusters using the configured model and provider. This stage validates API keys upfront and supports automatic gene ID conversion. The annotation process includes marker ranking, validator involvement (v0/v1/v2), and conversation history tracking.

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L224-L252), [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)

### Stage 2: Quality Scoring and Optional Merging
The quality scoring stage evaluates each cluster's annotation confidence using conversation history analysis and marker relevance. When `merge_annotations=True`, the pipeline automatically runs intelligent annotation merging to identify hierarchical relationships and group related cell types.

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L254-L319), [scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py), [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py)

### Stage 3: Annotation Boost for Low-Scoring Clusters
For clusters with quality scores below the `score_threshold` (default: 75), the pipeline automatically triggers `runCASSIA_annotationboost`. This advanced agent performs iterative deep analysis with hypothesis testing, examining marker data more thoroughly to refine cell type annotations.

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L373-L430), [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)

### Stage 4: Comprehensive Report Generation
Generates interactive HTML reports with the complete analysis results, including merged annotations (if enabled), quality scores, and boost results. The final output combines all results into a single organized structure.

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L321-L371), [generate_batch_report.py](CASSIA_python/CASSIA/reports/generate_batch_report.py)

## Provider and Model Configuration

The pipeline offers flexible configuration through provider defaults and stage-specific overrides:

```mermaid
flowchart LR
    A[overall_provider] --> B[Get Provider Defaults]
    B --> C{Override Models?}
    C -->|Yes| D[Apply Stage-Specific Models]
    C -->|No| E[Use Provider Defaults]
    D --> F[Resolved Configuration]
    E --> F
    
    style A fill:#e3f2fd
    style F fill:#e8f5e9
```

### Hierarchy of Model Resolution

| Priority | Configuration | Description |
|----------|--------------|-------------|
| 1 | Stage-specific override | `annotation_model`, `score_model`, `merge_model`, `annotationboost_model` |
| 2 | Provider defaults | Auto-resolved from `overall_provider` configuration |
| 3 | Reasoning effort | Applied per stage via `*_reasoning` parameters |

The pipeline uses `get_pipeline_defaults()` to retrieve provider-specific model configurations, ensuring compatibility with each provider's optimal models for different tasks. You can override individual stages while keeping the provider structure intact.

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L99-L127), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)

### Configuration Examples

```python
# Simple: Use provider defaults for all stages
runCASSIA_pipeline(
    output_file_name="my_analysis",
    tissue="brain",
    species="human",
    marker=marker_data,
    overall_provider="openrouter"
)

# Advanced: Mix providers and override specific models
runCASSIA_pipeline(
    output_file_name="my_analysis",
    tissue="brain",
    species="human",
    marker=marker_data,
    overall_provider="openrouter",
    annotation_model="anthropic/claude-sonnet-4.5",
    annotation_provider="anthropic",  # Override provider for annotation only
    merge_model="openai/gpt-4o",
    reasoning="high"  # Apply high reasoning to all stages
)
```

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L16-L127), [test_cassia_pipeline.py](Test/16_cassia_pipeline/test_cassia_pipeline.py#L63-L88)

## Organized Output Structure

The pipeline creates a timestamped, organized output structure:

```
CASSIA_Pipeline_{tissue}_{species}_{timestamp}/
├── 01_annotation_report/
│   └── {output_file_name}_report.html
├── 02_annotation_boost/
│   ├── Cluster_1/
│   │   └── {output_file_name}_Cluster_1_boosted.html
│   └── Cluster_2/
│       └── {output_file_name}_Cluster_2_boosted.html
├── 03_csv_files/
│   ├── {output_file_name}_summary.csv
│   ├── {output_file_name}_conversations.json
│   ├── {output_file_name}_sorted_summary.csv
│   ├── {output_file_name}_scored.csv
│   ├── {output_file_name}_merged.csv
│   └── {output_file_name}_FINAL_RESULTS.csv
```

This organization separates reports, boost results, and raw data for easy access and downstream processing.

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L184-L231)

> [!TIP]
> The `*_FINAL_RESULTS.csv` file contains the comprehensive output with all annotations, quality scores, and merged groupings (if enabled). Use this as your primary data source for downstream analysis.

## Core Parameters

### Required Parameters

| Parameter | Type | Description |
|-----------|------|-------------|
| `output_file_name` | str | Base name for output files (no path needed) |
| `tissue` | str | Tissue type being analyzed (e.g., "brain", "lung") |
| `species` | str | Species (e.g., "human", "mouse") |
| `marker` | DataFrame/str | Marker data as pandas DataFrame or path to CSV file |

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L16-L27)

### Provider and Model Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `overall_provider` | str | "openrouter" | Main provider for all stages (openai, anthropic, openrouter) |
| `annotation_model` | str/None | None | Override annotation model |
| `annotation_provider` | str/None | None | Override provider for annotation |
| `score_model` | str/None | None | Override scoring model |
| `score_provider` | str/None | None | Override provider for scoring |
| `annotationboost_model` | str/None | None | Override boost model |
| `annotationboost_provider` | str/None | None | Override provider for boost |
| `merge_model` | str/None | None | Override merge model |
| `merge_provider` | str/None | None | Override provider for merging |

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L22-L34)

### Reasoning Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `overall_reasoning` | str/None | None | Reasoning level for all stages (low, medium, high) |
| `annotation_reasoning` | str/None | None | Override reasoning for annotation |
| `score_reasoning` | str/None | None | Override reasoning for scoring |
| `annotationboost_reasoning` | str/None | None | Override reasoning for boost |
| `merge_reasoning` | str/None | None | Override reasoning for merging |

> [!TIP]
> Extended reasoning ("high") increases accuracy but significantly increases cost and latency. Use selectively for complex tissues or low-quality annotations.

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L44-L48), [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L129-L148)

### Pipeline Behavior Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `merge_annotations` | bool | True | Whether to merge annotations from LLM |
| `score_threshold` | float | 75 | Threshold for triggering boost (0-100) |
| `max_workers` | int | 4 | Maximum concurrent workers |
| `max_retries` | int | 1 | Maximum retry attempts for failed analyses |
| `report_style` | str | "per_iteration" | Report style: "per_iteration" or "total_summary" |
| `validator_involvement` | str | "v1" | Validator version: v0, v1, or v2 |
| `conversation_history_mode` | str | "final" | History mode: "full", "final", or "none" |

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L29-L39)

### Data Processing Options

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `ranking_method` | str | "avg_log2FC" | Gene ranking method (avg_log2FC, p_val_adj, pct_diff, Score) |
| `ascending` | bool/None | None | Sort direction (None uses method default) |
| `auto_convert_ids` | bool | True | Auto-convert Ensembl/Entrez IDs to gene symbols |
| `additional_info` | str | "None" | Additional context for analysis |

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L36-L41)

### Output Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `output_dir` | str/None | None | Directory for pipeline output (default: current working directory) |
| `validate_api_keys_before_start` | bool | True | Validate API key before starting (fail-fast) |

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L40-L42)

## Python Usage

### Basic Usage

```python
from CASSIA import runCASSIA_pipeline
import pandas as pd

# Load your marker data
marker_df = pd.read_csv("my_markers.csv")

# Run the complete pipeline
runCASSIA_pipeline(
    output_file_name="brain_cortex_analysis",
    tissue="cortex",
    species="human",
    marker=marker_df,
    overall_provider="openrouter"
)
```

Sources: [test_cassia_pipeline.py](Test/16_cassia_pipeline/test_cassia_pipeline.py#L1-L88)

### Advanced Usage with Custom Configuration

```python
from CASSIA import runCASSIA_pipeline

runCASSIA_pipeline(
    output_file_name="advanced_analysis",
    tissue="peripheral blood",
    species="human",
    marker=marker_df,
    
    # Provider configuration
    overall_provider="openrouter",
    
    # Override specific models for cost optimization
    annotation_model="google/gemini-2.5-flash",
    score_model="google/gemini-2.5-flash",
    merge_model="anthropic/claude-sonnet-4.5",
    
    # Quality control settings
    score_threshold=85,  # Higher threshold for more aggressive boosting
    merge_annotations=True,
    
    # Performance settings
    max_workers=8,
    max_retries=2,
    
    # Advanced features
    validator_involvement="v2",  # Stronger validation
    ranking_method="avg_log2FC",
    auto_convert_ids=True,
    
    # Output customization
    output_dir="./my_analysis_results",
    report_style="per_iteration"
)
```

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L16-L49)

### Using Extended Reasoning

```python
from CASSIA import runCASSIA_pipeline

runCASSIA_pipeline(
    output_file_name="high_quality_analysis",
    tissue="brain",
    species="mouse",
    marker=marker_df,
    overall_provider="openai",
    
    # Apply high reasoning to critical stages only
    overall_reasoning="medium",
    annotation_reasoning="high",  # Most critical stage
    score_reasoning="low",
    merge_reasoning="medium"
)
```

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L129-L148)

## R Usage

The R version wraps the Python implementation via reticulate, providing the same functionality with R-native data types.

### Basic Usage

```r
library(CASSIA)

# Load your marker data
marker_df <- read.csv("my_markers.csv")

# Run the complete pipeline
runCASSIA_pipeline(
    output_file_name = "brain_cortex_analysis",
    tissue = "cortex",
    species = "human",
    marker = marker_df,
    overall_provider = "openrouter"
)
```

Sources: [annotator.R](CASSIA_R/R/annotator.R)

### Advanced Usage

```r
library(CASSIA)

# Configure environment if needed
setup_cassia_env(
    conda_env = "cassia_env",
    method = "auto"
)

# Set API key
setOpenRouterApiKey("your-api-key", persist = TRUE)

# Run pipeline with custom configuration
runCASSIA_pipeline(
    output_file_name = "advanced_analysis",
    tissue = "large intestine",
    species = "human",
    marker = marker_df,
    
    # Provider configuration
    overall_provider = "openrouter",
    annotation_model = "google/gemini-2.5-flash",
    score_model = "google/gemini-2.5-flash",
    merge_model = "anthropic/claude-sonnet-4.5",
    
    # Quality control
    score_threshold = 85,
    merge_annotations = TRUE,
    validator_involvement = "v2",
    
    # Performance
    max_workers = 8,
    max_retries = 2,
    
    # Data processing
    ranking_method = "avg_log2FC",
    auto_convert_ids = TRUE,
    additional_info = "Sample from healthy adult donor"
)
```

Sources: [annotator.R](CASSIA_R/R/annotator.R#L1300-L1499), [NAMESPACE](CASSIA_R/NAMESPACE#L30)

## Output Interpretation

### Final Results CSV Structure

The `*_FINAL_RESULTS.csv` file contains the complete analysis results:

| Column | Description |
|--------|-------------|
| `Cluster ID` | Cluster identifier |
| `Cell Type` | Main cell type annotation |
| `Sub Cell Types` | Detailed sub-cell type annotations |
| `Possible Mixed Cell Types` | Potential mixed populations |
| `Score` | Quality confidence score (0-100) |
| `Merged Annotation` | Merged cell type (if enabled) |
| `Merged Group` | Cluster grouping (if enabled) |
| `Markers Used` | Number of markers analyzed |

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L351-L370)

### HTML Report Contents

The interactive HTML report includes:

- **Summary Dashboard**: Overview of all clusters with quality scores
- **Cluster Details**: Individual cluster analysis with markers and reasoning
- **Boost Results**: Enhanced analysis for low-scoring clusters
- **Merging Visualization**: Hierarchical relationships (if merged)
- **Conversation History**: Agent dialogues for transparency

Sources: [generate_batch_report.py](CASSIA_python/CASSIA/reports/generate_batch_report.py)

## Error Handling and Validation

The pipeline includes robust error handling:

1. **API Key Validation**: Validates API keys before processing if `validate_api_keys_before_start=True`
2. **Input Validation**: Checks marker data format and required columns
3. **Output Verification**: Ensures batch annotation produces valid results before proceeding
4. **Graceful Degradation**: Continues without optional features (e.g., merging) if they fail

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L149-L171), [validation.py](CASSIA_python/CASSIA/core/validation.py)

## Performance Considerations

### Parallel Processing

- Use `max_workers` to control concurrency
- Higher values increase speed but may hit rate limits
- Typical optimal values: 4-8 for most providers

### Cost Optimization

- Use faster models (e.g., gemini-flash) for initial annotation
- Reserve reasoning-intensive models for critical stages
- Set appropriate `score_threshold` to minimize unnecessary boost operations

### Marker Data Size

- The pipeline processes all clusters but respects ranking_method
- Top `n_genes` (default: 50) are used per cluster
- Auto-conversion adds overhead for large datasets with non-symbol IDs

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L21-L23), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)

## Integration with Other CASSIA Functions

The pipeline orchestrates multiple core CASSIA components:

- **[runCASSIA_batch](10-runcassia_batch-parallel-cluster-annotation)**: Parallel cluster annotation
- **[runCASSIA_score_batch](10-runcassia_batch-parallel-cluster-annotation)**: Quality scoring
- **[runCASSIA_annotationboost](19-annotationboost-iterative-deep-analysis)**: Low-score cluster re-analysis
- **[merge_annotations_all](22-merging-agents-at-different-granularity-levels)**: Annotation merging
- **[generate_batch_html_report_from_data](29-html-report-generation-and-customization)**: Report generation

Sources: [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L92-L97)

## Best Practices

1. **Start Simple**: Use `overall_provider` defaults before customizing individual models
2. **Set Appropriate Thresholds**: Adjust `score_threshold` based on tissue complexity and desired sensitivity
3. **Enable Auto-Conversion**: Keep `auto_convert_ids=True` unless using pre-converted data
4. **Validate First**: Use `validate_api_keys_before_start=True` to catch configuration issues early
5. **Monitor Output**: Check the organized output structure to verify all stages completed
6. **Review Low Scores**: Examine boost results for clusters below the score threshold

Sources: [test_cassia_pipeline.py](Test/16_cassia_pipeline/test_cassia_pipeline.py#L63-L88)

## Troubleshooting

| Issue | Possible Cause | Solution |
|-------|----------------|----------|
| Pipeline fails immediately | Invalid API key | Verify key with `validate_api_keys()`, check environment variables |
| Empty results file | Marker data format issue | Ensure required columns exist, check ranking method compatibility |
| No boost results | All scores above threshold | Lower `score_threshold` if boost is expected |
| High latency | Slow model or reasoning setting | Use faster models, reduce reasoning level |
| Out of memory | Too many concurrent workers | Decrease `max_workers` or process in smaller batches |
