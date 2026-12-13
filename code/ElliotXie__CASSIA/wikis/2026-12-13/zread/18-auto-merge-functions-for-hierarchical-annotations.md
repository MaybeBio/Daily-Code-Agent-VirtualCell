

The auto-merge functionality in CASSIA provides intelligent hierarchical grouping of cell type annotations, enabling researchers to organize single-cell RNA-seq cluster results at multiple granularity levels. These functions leverage large language models to consolidate fine-grained annotations into biologically meaningful categories, supporting both high-level overviews and detailed cellular characterizations.

## Overview of Hierarchical Annotation Merging

Hierarchical annotation merging addresses a common challenge in single-cell analysis: reconciling multiple specific cell type labels into interpretable groups. The merging functions process batch annotation results and generate three levels of groupings simultaneously, each serving distinct analytical needs—from broad lineage categories to normalized specific cell type names.

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L23-L34), [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L1-L12)

### Three-Tier Hierarchy

The merging system operates on a three-tier hierarchy, automatically generating groupings at different levels of specificity:

```mermaid
graph TD
    A[Original Annotations] --> B[Broad Level - Merged_Grouping_1]
    A --> C[Detailed Level - Merged_Grouping_2]
    A --> D[Very Detailed Level - Merged_Grouping_3]
    
    B --> E[General Lineage Categories]
    B --> F[Examples: Myeloid cells, T cells, B cells]
    
    C --> G[Intermediate Specificity]
    C --> H[Examples: Macrophages, CD4 T cells, Plasma cells]
    
    D --> I[Normalized Specific Names]
    D --> J[Examples: Inflammatory macrophages, Naive CD4+ T cells]
    
    style B fill:#e1f5ff
    style C fill:#fff4e1
    style D fill:#ffe1f5
```

This tiered approach enables flexible analysis workflows where researchers can zoom in and out of cellular landscapes depending on their biological questions.

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L31-L33), [README.md](/Test/07_merging_annotation/README.md#L13-L18)

## Core Functions

### merge_annotations()

The primary function `merge_annotations()` processes cluster annotations at a single specified detail level, generating intelligent groupings based on both general and subtype annotations.

**Function Signature (Python)**:
```python
def merge_annotations(
    csv_path: str,
    output_path: Optional[str] = None,
    provider: str = "openrouter",
    model: Optional[str] = None,
    temperature: Optional[float] = None,
    api_key: Optional[str] = None,
    additional_context: Optional[str] = None,
    batch_size: int = 20,
    detail_level: str = "broad",
    reasoning: Optional[str] = None
) -> pd.DataFrame
```

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L23-L34)

**Parameters**:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `csv_path` | str | Required | Path to CSV file containing batch annotation results with columns: "Cluster ID", "Predicted General Cell Type", "Predicted Detailed Cell Type" |
| `output_path` | Optional[str] | None | Path to save merged results; if None, returns DataFrame without saving |
| `provider` | str | "openrouter" | LLM provider: "openai", "anthropic", or "openrouter" |
| `model` | Optional[str] | None | Specific model (uses provider's merging default if None) |
| `temperature` | Optional[float] | None | Temperature setting (uses provider's merging default if None) |
| `api_key` | Optional[str] | None | API key for provider (defaults to environment variable) |
| `additional_context` | Optional[str] | None | Domain-specific context to improve merging accuracy |
| `batch_size` | int | 20 | Number of clusters processed per LLM call |
| `detail_level` | str | "broad" | Granularity: "broad", "detailed", or "very_detailed" |
| `reasoning` | Optional[str] | None | Reasoning effort: "low", "medium", "high" |

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L23-L34)

**Return Value**: DataFrame with original annotations plus a new column (`Merged_Grouping_1`, `Merged_Grouping_2`, or `Merged_Grouping_3`) containing the suggested groupings.

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L125-L130)

### merge_annotations_all()

For comprehensive analysis, `merge_annotations_all()` processes all three detail levels in parallel using a thread pool executor, returning a combined DataFrame with all grouping columns.

**Function Signature (Python)**:
```python
def merge_annotations_all(
    csv_path: str,
    output_path: Optional[str] = None,
    provider: str = "openrouter",
    model: Optional[str] = None,
    temperature: Optional[float] = None,
    api_key: Optional[str] = None,
    additional_context: Optional[str] = None,
    batch_size: int = 20,
    reasoning: Optional[str] = None
) -> pd.DataFrame
```

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L322-L332)

**Key Features**:
- **Parallel Processing**: Uses ThreadPoolExecutor with 3 workers to process all detail levels concurrently
- **Combined Output**: Returns DataFrame with columns `Merged_Grouping_1`, `Merged_Grouping_2`, and `Merged_Grouping_3`
- **Progress Tracking**: Includes BatchProgressTracker for monitoring parallel execution
- **Error Resilience**: Continues processing even if individual levels fail, reporting errors at completion

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L373-L409)

## Detail Level Specifications

### Broad Level (Merged_Grouping_1)

The broad level creates general lineage categories that span multiple specific cell types, ideal for high-level population analysis and visualization.

**Prompt Strategy**: The LLM is instructed to "Use general cell lineage categories when possible, combining related cell types into a single group" and "Prioritize creating broader categories that span multiple specific cell types."

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L176-L193)

**Example Transformations**:

| Original Annotation | Broad Grouping |
|-------------------|----------------|
| macrophage, inflammatory macrophage | Myeloid cells |
| dendritic cell, conventional dendritic cell | Myeloid cells |
| CD4 T cell, naive CD4 T cell | T cells |
| CD8 T cell, cytotoxic CD8 T cell | T cells |
| B cell, memory B cell | B cells |
| plasma cell, antibody-secreting plasma cell | B cells / Plasma cells |

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L178-L186), [README.md](/Test/07_merging_annotation/README.md#L63-L67)

### Detailed Level (Merged_Grouping_2)

The detailed level provides intermediate specificity, maintaining important biological distinctions while consolidating highly similar subtypes.

**Prompt Strategy**: "Maintain biological specificity when important, but still group very similar subtypes together" and "Aim for a middle ground - not too general, but also not too specific."

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L195-L221)

**Example Transformations**:

| Original Annotation | Detailed Grouping |
|-------------------|------------------|
| macrophage, inflammatory macrophage | Macrophages |
| CD4 T cell, naive CD4 T cell | CD4 T cells |
| CD4 T cell, memory CD4 T cell | CD4 T cells |
| CD8 T cell, cytotoxic CD8 T cell | CD8 T cells |
| B cell, naive B cell | B cells |
| plasma cell, antibody-secreting plasma cell | Plasma cells |

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L205-L211), [README.md](/Test/07_merging_annotation/README.md#L68-L72)

### Very Detailed Level (Merged_Grouping_3)

The very detailed level normalizes and standardizes cell type names while preserving maximum biological specificity, including functional states and activation markers.

**Prompt Strategy**: The LLM is instructed to create labels that:
1. Maintain the highest level of biological specificity
2. Use consistent nomenclature across similar cell types
3. Follow standard cell type naming conventions
4. Preserve functional or activation state information
5. Normalize naming variations

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L223-L279)

**Example Transformations**:

| Original Annotation | Very Detailed Grouping |
|-------------------|----------------------|
| macrophage, inflammatory macrophage | Inflammatory macrophages |
| CD4 T cell, naive CD4 T cell | Naive CD4+ T cells |
| CD8 T cell, cytotoxic CD8 T cell | Cytotoxic CD8+ T cells |
| dendritic cell, plasmacytoid dendritic cell | Plasmacytoid dendritic cells |
| B cell, memory B cell | Memory B cells |
| NK cell, CD56bright NK cell | CD56bright NK cells |

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L247-L257), [README.md](/Test/07_merging_annotation/README.md#L73-L77)

## Implementation Architecture

### Processing Workflow

The merging function follows a systematic workflow that transforms raw batch annotations into hierarchical groupings:

```mermaid
flowchart TD
    A[Load CSV File] --> B[Validate Required Columns]
    B --> C[Extract First Subtype from Comma-Separated Lists]
    C --> D[Initialize Result Column]
    D --> E[Process Clusters in Batches]
    E --> F{Batch Size Reached?}
    F -->|Yes| G[Create Annotation Prompt]
    F -->|No| E
    G --> H[Call LLM with Detail-Level Instructions]
    H --> I[Parse JSON Response]
    I --> J[Update DataFrame with Groupings]
    J --> K{More Batches?}
    K -->|Yes| E
    K -->|No| L[Save Results if Output Path Provided]
    L --> M[Return Enhanced DataFrame]
    
    style G fill:#e8f5e9
    style H fill:#fff3e0
    style I fill:#f3e5f5
```

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L66-L130)

### Key Implementation Details

**CSV Requirements**: The input CSV must contain three specific columns:
- `Cluster ID`: Unique identifier for each cluster
- `Predicted General Cell Type`: High-level annotation from batch processing
- `Predicted Detailed Cell Type`: Fine-grained annotation from batch processing

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L72-L82)

**Subtype Extraction**: When the detailed cell type column contains comma-separated values (e.g., "macrophage, inflammatory macrophage"), the function extracts the first subtype for processing:

```python
working_df["processed_subtype"] = working_df[subtype_col].apply(
    lambda x: x.split(',')[0].strip() if isinstance(x, str) and ',' in x else x
)
```

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L85-L89)

> [!TIP]
> The temperature parameter is internally set to 0.3 for merging operations, regardless of the input temperature value. This ensures more deterministic and consistent groupings across multiple runs, which is essential for hierarchical analysis reproducibility.

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L112)

**Response Parsing**: The function employs robust JSON extraction with regex matching, falling back to line-by-line parsing if JSON structure detection fails:

```python
json_match = re.search(r'({[\s\S]*})', response)
if json_match:
    json_str = json_match.group(1)
    parsed = json.loads(json_str)
```

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L296-L300)

## R Integration

### runCASSIA_merge_annotations()

R users access merging functionality through `runCASSIA_merge_annotations()`, which wraps the Python implementation via reticulate.

**Function Signature (R)**:
```r
runCASSIA_merge_annotations(
  csv_path,
  output_path = NULL,
  provider = "openrouter",
  model = "deepseek/deepseek-chat-v3-0324",
  additional_context = NULL,
  batch_size = 20,
  detail_level = "broad",
  process_all = FALSE,
  debug = FALSE
)
```

Sources: [merge_annotations.R](/CASSIA_R/R/merge_annotations.R#L17-L42)

**Key Differences from Python**:
- Sequential processing for multiple detail levels (no parallel execution)
- Saves results directly to CSV file
- Returns invisibly TRUE on success
- File accessibility checks on Windows
- Deprecated `process_all` parameter (use `detail_level = "all"` instead)

Sources: [merge_annotations.R](/CASSIA_R/R/merge_annotations.R#L69-L131)

**Sequential Processing Flow**:

```mermaid
graph LR
    A[Load CSV Data] --> B{Detail Level = 'all'?}
    B -->|Yes| C[Process Broad Level]
    C --> D[Process Detailed Level]
    D --> E[Process Very Detailed Level]
    B -->|No| F[Process Single Level]
    F --> G[Update R DataFrame]
    E --> G
    G --> H[Save Combined Results to CSV]
    H --> I[Return TRUE Invisibly]
    
    style C fill:#ffebee
    style D fill:#fff3e0
    style E fill:#e8f5e9
```

Sources: [merge_annotations.R](/CASSIA_R/R/merge_annotations.R#L75-L111)

## Usage Examples

### Basic Python Example

```python
import CASSIA

# Single detail level merge
broad_results = CASSIA.merge_annotations(
    csv_path="batch_results_summary.csv",
    output_path="merged_broad.csv",
    provider="openrouter",
    model="google/gemini-2.5-flash",
    detail_level="broad",
    batch_size=10
)

# Process all detail levels in parallel
all_levels = CASSIA.merge_annotations_all(
    csv_path="batch_results_summary.csv",
    output_path="merged_all_levels.csv",
    provider="openrouter",
    model="google/gemini-2.5-flash",
    batch_size=10
)
```

Sources: [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L73-L102), [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L125-L145)

### Basic R Example

```r
# Single detail level merge
CASSIA::runCASSIA_merge_annotations(
  csv_path = "batch_results_summary.csv",
  output_path = "merged_broad.csv",
  provider = "openrouter",
  model = "google/gemini-2.5-flash",
  detail_level = "broad",
  batch_size = 10
)

# Process all detail levels
CASSIA::runCASSIA_merge_annotations(
  csv_path = "batch_results_summary.csv",
  output_path = "merged_all_levels.csv",
  provider = "openrouter",
  model = "google/gemini-2.5-flash",
  detail_level = "all"
)
```

Sources: [merge_annotations.R](/CASSIA_R/R/merge_annotations.R#L17-L42)

### Advanced Example with Custom Context

```python
import CASSIA

# Merge with domain-specific context for immune cell analysis
results = CASSIA.merge_annotations(
    csv_path="tumor_microenvironment_batch.csv",
    output_path="merged_immune_context.csv",
    provider="openrouter",
    model="openai/gpt-4o",
    detail_level="detailed",
    additional_context="Focus on distinguishing between tumor-infiltrating lymphocytes and resident immune populations. Pay special attention to exhaustion markers in T cells.",
    batch_size=15,
    reasoning="medium"
)
```

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L23-L34), [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L258-L279)

## Testing and Validation

### Test Suite Coverage

Test 07 in the CASSIA test suite provides comprehensive validation of merging functionality through three scenarios:

1. **Test 1: Broad Merge** - Validates general category grouping
2. **Test 2: Detailed Merge** - Validates intermediate specificity grouping
3. **Test 3: All Levels Parallel** - Validates concurrent processing of all three levels

Sources: [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L56-L145)

**Test Execution**:

```mermaid
flowchart TD
    A[Start Merging Test] --> B{Batch Results Exist?}
    B -->|No| C[Run Batch Annotation First]
    C --> D[Generate batch_results_summary.csv]
    B -->|Yes| D
    D --> E[Test 1: Broad Merge]
    E --> F{Success?}
    F -->|Yes| G[Test 2: Detailed Merge]
    F -->|No| H[Record Error]
    G --> I{Success?}
    I -->|Yes| J[Test 3: All Levels Parallel]
    I -->|No| H
    J --> K{All Tests Passed?}
    K -->|Yes| L[Status: passed]
    K -->|Partial| M[Status: partial]
    K -->|None| N[Status: failed]
    L --> O[Save Metadata and Results]
    M --> O
    N --> O
    
    style E fill:#c8e6c9
    style G fill:#fff9c4
    style J fill:#b2dfdb
```

Sources: [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L45-L205)

**Validation Criteria**:
- Successful merge produces the expected result column
- Output DataFrame matches input row count
- Parallel processing generates all three columns simultaneously
- Results are saved to specified output paths

Sources: [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L84-L103), [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L113-L133)

## Performance and Optimization

### Batch Processing Strategy

The merging functions use configurable batch sizes to optimize LLM API calls. The default `batch_size=20` balances efficiency and context window utilization, but this can be adjusted based on:

- **Cluster Count**: Larger datasets benefit from larger batches (20-30 clusters)
- **Model Context Limit**: Smaller context windows require smaller batches (10-15 clusters)
- **API Rate Limits**: Adjust batch size to respect provider rate limits
- **Memory Constraints**: Very large datasets may require smaller batches

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L31), [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L90)

> [!TIP]
> When using `merge_annotations_all()` for large datasets, ensure your API key has sufficient rate limits. The function processes all three levels in parallel with 3 concurrent threads, effectively tripling your per-second API request rate compared to sequential processing.

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L373-L388)

### Parallel vs Sequential Processing

| Aspect | merge_annotations_all() (Python) | runCASSIA_merge_annotations() (R) |
|--------|----------------------------------|-----------------------------------|
| Execution Mode | Parallel (3 threads) | Sequential |
| Processing Time | ~1/3 of sequential time | Baseline |
| Memory Usage | Higher (concurrent processing) | Lower |
| API Rate Impact | 3x concurrent requests | 1x sequential requests |
| Error Isolation | Partial success supported | Stops on first error |

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L373-L409), [merge_annotations.R](/CASSIA_R/R/merge_annotations.R#L75-L111)

## Integration with CASSIA Pipeline

The merge functions are designed to work seamlessly with other CASSIA components in a typical workflow:

```mermaid
graph LR
    A[Marker Data] --> B[runCASSIA_batch]
    B --> C[Batch Results CSV]
    C --> D[Quality Scoring]
    C --> E[merge_annotations / merge_annotations_all]
    D --> E
    E --> F[Hierarchical Annotations]
    F --> G[Visualization & Analysis]
    F --> H[HTML Report Generation]
    
    style E fill:#f3e5f5
    style F fill:#e1bee7
```

Sources: [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L47-L72), [CASSIA_python_tutorial.ipynb](/CASSIA_example/CASSIA_python_tutorial.ipynb#L1-L150)

### Typical Workflow Integration

1. **Batch Annotation**: Use `[runCASSIA_batch](10-runcassia_batch-parallel-cluster-annotation)` to generate initial cluster annotations
2. **Quality Assessment**: Apply `[Quality Scoring](15-quality-scoring-with-confidence-metrics)` to filter low-confidence annotations
3. **Hierarchical Merging**: Use merge functions to organize annotations at multiple levels
4. **Advanced Analysis**: Apply `[Subclustering](21-subclustering-and-multi-level-annotation)` or `[AnnotationBoost](19-annotationboost-iterative-deep-analysis)` for refined analysis
5. **Report Generation**: Create comprehensive HTML reports with merged annotations

Sources: [test_merging_annotation.py](/Test/07_merging_annotation/test_merging_annotation.py#L47-L72)

## Error Handling and Troubleshooting

### Common Issues and Solutions

| Issue | Cause | Solution |
|-------|-------|----------|
| `ValueError: Required columns not found` | Input CSV missing expected columns | Ensure CSV contains "Cluster ID", "Predicted General Cell Type", "Predicted Detailed Cell Type" |
| `ValueError: detail_level must be one of: 'broad', 'detailed', or 'very_detailed'` | Invalid detail_level parameter | Use one of the three valid values |
| `Error parsing response` | LLM returned non-JSON format | Check model compatibility, temperature settings, or try a different model |
| `The output file appears to be open or inaccessible` | CSV file open in external application (R) | Close the file in Excel or other programs before running |
| `All parallel processing tasks failed` | API key issues or rate limits | Verify API keys, check rate limits, reduce batch_size |

Sources: [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L68-L71), [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L52-L55), [merge_annotations.R](/CASSIA_R/R/merge_annotations.R#L41-L51)

### Debugging Tips

- **Enable Debug Mode**: Set `debug=TRUE` in R wrapper for additional output
- **Check Batch Size**: Reduce batch_size if encountering context window errors
- **Verify Model Settings**: Use appropriate model defaults via `[get_agent_default](24-model-selection-and-cost-optimization)`
- **Monitor Progress**: Use `[BatchProgressTracker](/CASSIA_python/CASSIA/core/progress_tracker.py)` output to track processing

Sources: [merge_annotations.R](/CASSIA_R/R/merge_annotations.R#L38-L42), [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L38-L56)

## Best Practices

### Annotation Merging Guidelines

1. **Start with Batch Results**: Ensure you have valid batch annotation output before attempting merging
2. **Use Appropriate Detail Levels**: Select the detail level that matches your analytical needs:
   - **Broad**: For high-level visualization and population overview
   - **Detailed**: For intermediate analysis and lineage identification
   - **Very Detailed**: For specific cell type characterization and publication
3. **Leverage Additional Context**: Provide domain-specific information for improved accuracy in specialized tissues
4. **Validate Results**: Cross-reference merged annotations with original marker expressions and known biology
5. **Document Your Workflow**: Record the detail level, model, and parameters used for reproducibility

Sources: [README.md](/Test/07_merging_annotation/README.md#L1-L12)

### Model Selection Recommendations

| Use Case | Recommended Model | Rationale |
|----------|-------------------|-----------|
| Large datasets (100+ clusters) | google/gemini-2.5-flash | Fast processing, good accuracy |
| High-precision merging | openai/gpt-4o | Superior biological knowledge |
| Cost-sensitive workflows | google/gemini-2.5-flash | Lower cost per token |
| Specialized tissues | openai/gpt-4o or anthropic/claude-3.5-sonnet | Better domain expertise |

Sources: [model_settings.json](/CASSIA_python/CASSIA/data/model_settings.json), [merging_annotation.py](/CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L38-L56)

## Next Steps

After generating hierarchical annotations, you may want to:

- **Explore Multi-Level Analysis**: Learn about `[Subclustering and Multi-Level Annotation](21-subclustering-and-multi-level-annotation)` for deeper cellular characterization
- **Integrate Reference Data**: Apply `[Reference Agent Integration](20-reference-agent-integration)` to validate merged annotations against known datasets
- **Compare Across Methods**: Use `[Symphony Compare](23-symphony-compare-for-reference-based-validation)` to benchmark merging results
- **Generate Reports**: Create detailed `[HTML Reports](29-html-report-generation-and-customization)` with visualized hierarchical structures
- **Optimize Costs**: Review `[Model Selection and Cost Optimization](24-model-selection-and-cost-optimization)` for efficient processing strategies

The auto-merge functions provide a powerful foundation for organizing single-cell annotation results into interpretable hierarchies, enabling both broad biological insights and detailed cellular characterizations within a unified framework.