

The Merging Agent addresses a fundamental challenge in single-cell RNA-seq analysis: harmonizing annotations across clusters at varying levels of biological specificity. After initial cluster annotation, researchers often need to organize clusters into hierarchical categories—from broad cell lineages to precise functional subtypes. This agent uses large language models to intelligently merge and standardize cluster annotations at three configurable granularity levels, producing a structured annotation hierarchy that facilitates downstream analysis and biological interpretation.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L1-L435), [merge_annotations.R](CASSIA_R/R/merge_annotations.R#L1-L131)

## Three-Tier Granularity Architecture

The merging agent operates on a hierarchical principle where annotations are processed and organized at three progressively detailed levels. Each level serves distinct analytical purposes, from high-level overview to fine-grained cell type discrimination.

| Granularity Level | Column Output | Description | Biological Example |
|-------------------|---------------|-------------|-------------------|
| **Broad** | `Merged_Grouping_1` | General cell lineage categories spanning multiple related types | "Myeloid cells" for macrophages, monocytes, and dendritic cells |
| **Detailed** | `Merged_Grouping_2` | Intermediate specificity balancing consolidation with distinction | "Macrophages" or "CD4 T cells" instead of broader "Myeloid" or "T cells" |
| **Very Detailed** | `Merged_Grouping_3` | Maximum biological specificity with standardized nomenclature | "Inflammatory macrophages" or "Naive CD4+ T cells" preserving functional states |

The three-tier structure enables researchers to view their data at appropriate resolution for different analytical questions—comparing major cell populations, examining specific cell type distributions, or investigating fine-scale functional heterogeneity.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L63-L78), [Test README](Test/07_merging_annotation/README.md#L13-L21)

## Agent Workflow and Processing Architecture

The merging agent follows a structured workflow that transforms raw cluster annotations into hierarchical groupings. The architecture emphasizes efficiency through batch processing and parallelization for multi-level analysis.

```mermaid
flowchart TD
    A[Input CSV with<br/>Cluster Annotations] --> B[Validate Required Columns<br/>Cluster ID, General Type, Subtype]
    B --> C[Process Subtype Field<br/>Extract first from comma-separated values]
    C --> D{Process Mode}
    
    D -->|Single Level| E[Batch Processing<br/>Process groups of clusters<br/>Default batch_size=20]
    D -->|All Levels| F[Parallel Processing<br/>ThreadPoolExecutor with 3 workers<br/>Simultaneous broad/detailed/very_detailed]
    
    E --> G[Create Granularity-Specific Prompt]
    F --> G
    
    G --> H[Call LLM<br/>Temperature=0.3 for consistency<br/>System prompt: Cell biologist expertise]
    
    H --> I[Parse LLM Response<br/>Extract JSON mapping<br/>Handle parsing errors gracefully]
    
    I --> J[Update DataFrame<br/>Add grouping column<br/>Preserve original annotations]
    
    J --> K{Single or All Levels?}
    
    K -->|Single| L[Return/Save Single-Level DataFrame]
    K -->|All| M[Combine Results<br/>Merge all three grouping columns<br/>Output unified DataFrame]
    
    L --> N[Output CSV or Return DataFrame]
    M --> N
    
    style F fill:#e1f5ff
    style M fill:#e1f5ff
```

The workflow demonstrates key design decisions: batch processing optimizes LLM API usage, parallel execution accelerates multi-level processing, and robust error handling ensures partial success even if individual batches fail. The agent preserves original annotations while adding hierarchical grouping columns, enabling downstream analysis at any granularity level.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L115-L165), [merge_annotations_all](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L277-L399)

## Granularity-Specific Prompt Engineering

Each granularity level uses a distinct prompt tailored to produce appropriate grouping specificity. The prompts guide the LLM to apply different levels of biological abstraction while maintaining consistency within each level.

### Broad Level Prompting Strategy

The broad level prompt emphasizes **cell lineage consolidation**. It instructs the LLM to create general categories that span multiple specific cell types based on shared developmental origin. The prompt provides examples such as grouping "macrophage, inflammatory macrophage" and "dendritic cell" under "Myeloid cells", or combining "CD4 T cell, naive CD4 T cell" and "CD8 T cell, cytotoxic CD8 T cell" under "T cells". This approach preserves major biological lineages while abstracting away functional nuances that may distract from high-level analysis.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L201-L225)

### Detailed Level Prompting Strategy

The detailed level prompt targets **intermediate biological specificity**. It guides the LLM to find a middle ground—maintaining meaningful biological distinctions while consolidating highly similar subtypes. For example, "macrophage, inflammatory macrophage" becomes "Macrophages" rather than the broader "Myeloid cells", while "CD4 T cell, naive CD4 T cell" groups as "CD4 T cells" rather than the overly general "T cells". This level enables analysis of specific cell populations without overwhelming granularity.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L226-L254)

### Very Detailed Level Prompting Strategy

The very detailed level prompt focuses on **nomenclature normalization and specificity preservation**. It instructs the LLM to maintain the highest level of biological information while ensuring consistent naming conventions across all clusters. The prompt specifies preserving functional states (e.g., "inflammatory"), activation markers (e.g., "CD56bright"), and differentiation states (e.g., "naive", "memory"). It explicitly calls for standardizing variations—for instance, normalizing "inflammatory macrophage" and "M1 macrophage" to a single consistent term. This level produces the most biologically informative annotations suitable for fine-scale analysis.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L255-L290)

> [!TIP]
> The three-tier prompting strategy balances efficiency with biological accuracy. Rather than requiring separate annotation rounds for each granularity, the agent derives all levels from the same source annotations, ensuring hierarchical consistency while minimizing redundant LLM calls.

## API Usage and Configuration

The merging agent provides flexible APIs for both Python and R environments, supporting single-level processing and parallel multi-level generation.

### Python API

**Single-Level Processing**:
```python
from CASSIA import merge_annotations

result = merge_annotations(
    csv_path="batch_results_summary.csv",
    output_path="merged_broad.csv",  # Optional, returns DataFrame if None
    provider="openrouter",
    model="deepseek/deepseek-chat-v3-0324",  # Uses provider default if None
    temperature=0.3,  # Uses provider default if None
    additional_context="Focus on immune cell heterogeneity",  # Optional domain guidance
    batch_size=20,
    detail_level="broad",  # Options: "broad", "detailed", "very_detailed"
    reasoning="medium"  # Optional reasoning effort for compatible models
)
```

**Multi-Level Parallel Processing**:
```python
from CASSIA import merge_annotations_all

result = merge_annotations_all(
    csv_path="batch_results_summary.csv",
    output_path="merged_all_levels.csv",
    provider="openrouter",
    model="deepseek/deepseek-chat-v3-0324",
    batch_size=20,
    reasoning="high"  # Optional reasoning effort
)
# Returns DataFrame with Merged_Grouping_1, Merged_Grouping_2, Merged_Grouping_3
```

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L12-L78), [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L311-L399)

### R API

```r
library(CASSIA)

# Single level
runCASSIA_merge_annotations(
    csv_path = "batch_results_summary.csv",
    output_path = "merged_detailed.csv",
    provider = "openrouter",
    model = "deepseek/deepseek-chat-v3-0324",
    additional_context = "Intestinal tissue context",
    batch_size = 20,
    detail_level = "detailed"
)

# All levels (deprecated: use detail_level="all")
runCASSIA_merge_annotations(
    csv_path = "batch_results_summary.csv",
    detail_level = "all"  # Processes broad, detailed, very_detailed sequentially
)
```

Sources: [merge_annotations.R](CASSIA_R/R/merge_annotations.R#L1-L131)

## Input Data Requirements and Preprocessing

The merging agent requires CSV files generated from batch annotation workflows with specific column structure. Understanding input requirements ensures proper data preparation.

### Required Input Columns

| Column Name | Description | Example Content |
|-------------|-------------|-----------------|
| `Cluster ID` | Unique identifier for each cluster | "1", "2", "Cluster_3" |
| `Predicted General Cell Type` | Broad cell type annotation from initial CASSIA run | "T cell", "Macrophage", "B cell" |
| `Predicted Detailed Cell Type` | Specific subtype annotation, may contain comma-separated values | "CD4 T cell, naive CD4 T cell", "Macrophage, inflammatory macrophage" |

The agent automatically handles **comma-separated subtype annotations** by extracting the first value for grouping analysis. This prevents ambiguity when clusters have multiple plausible subtypes assigned during initial annotation. The original column remains unchanged, while a temporary `processed_subtype` column is created for merging operations.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L95-L115)

### Data Validation

The agent performs comprehensive input validation:

1. **File existence check**: Verifies the input CSV file exists and is accessible
2. **Column verification**: Confirms required columns are present
3. **Output file accessibility**: Tests write permissions for output paths (particularly important on Windows where files may be locked)
4. **Detail level validation**: Ensures `detail_level` is one of "broad", "detailed", or "very_detailed"

Validation errors provide descriptive messages guiding users to resolve issues before processing begins.

Sources: [merge_annotations.R](CASSIA_R/R/merge_annotations.R#L33-L52), [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L82-L92)

## Parallel Processing and Performance Optimization

The `merge_annotations_all()` function implements parallel processing to accelerate multi-level generation. Understanding this architecture helps optimize performance for large datasets.

### Threading Architecture

```mermaid
graph LR
    A[merge_annotations_all Call] --> B[ThreadPoolExecutor<br/>max_workers=3]
    B --> C1[Thread 1: broad]
    B --> C2[Thread 2: detailed] 
    B --> C3[Thread 3: very_detailed]
    
    C1 --> D1[Batch 1-20]
    C1 --> D2[Batch 21-40]
    C1 --> D3[Batch 41-N]
    
    C2 --> E1[Batch 1-20]
    C2 --> E2[Batch 21-40]
    C2 --> E3[Batch 41-N]
    
    C3 --> F1[Batch 1-20]
    C3 --> F2[Batch 21-40]
    C3 --> F3[Batch 41-N]
    
    D3 --> G[Combine Results]
    E3 --> G
    F3 --> G
    
    G --> H[Output CSV with<br/>Merged_Grouping_1, 2, 3]
    
    style B fill:#e1f5ff
    style G fill:#fff4e1
```

Key performance characteristics:

- **Thread-based parallelism**: Uses `ThreadPoolExecutor` with 3 workers, one for each granularity level. Each thread independently processes batches for its assigned level.
- **Batch processing within threads**: Each thread processes its clusters in configurable batches (default `batch_size=20`), balancing LLM API efficiency with memory constraints.
- **Error resilience**: Individual thread failures are logged but don't terminate the entire process. Partial results are preserved when possible.
- **Progress tracking**: The `BatchProgressTracker` provides real-time feedback on completion status for each granularity level.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L277-L338)

### Performance Considerations

| Factor | Impact | Recommendation |
|--------|--------|----------------|
| **Batch size** | Larger batches reduce API call overhead but increase per-call complexity | Default 20 works well; increase to 30-50 for very similar clusters |
| **Dataset size** | Larger datasets benefit more from parallel processing | Use `merge_annotations_all()` for datasets with 50+ clusters |
| **LLM model speed** | Faster models (e.g., Gemini Flash) benefit from larger batches | Consider model cost vs. speed tradeoffs |
| **Network latency** | High latency favors larger batches and parallelism | Adjust `batch_size` upward if experiencing slow response times |

> [!TIP]
> For very large datasets (500+ clusters), consider processing in chunks and merging results. The agent's batch processing handles clusters sequentially within each granularity level, so extremely large datasets may encounter timeouts or rate limits. Chunking the input CSV and running multiple parallel merge operations can mitigate this.

## LLM Provider Configuration and Model Selection

The merging agent supports all CASSIA-configured LLM providers, with automatic default selection based on provider capabilities.

### Provider-Specific Defaults

The agent uses the `get_agent_default()` function to retrieve provider-optimized settings for merging operations:

```python
# Internal implementation of default resolution
from CASSIA.core.model_settings import get_agent_default

if model is None or temperature is None:
    defaults = get_agent_default("merging", provider)
    if model is None:
        model = defaults["model"]
    if temperature is None:
        temperature = defaults["temperature"]
```

Merging operations typically use lower temperatures (around 0.3) than creative tasks to ensure consistency across similar cell types. The model defaults are chosen based on:
- **Biological reasoning capability**: Models with strong domain knowledge
- **JSON output reliability**: Consistency in structured response formatting
- **Cost-efficiency**: Balancing accuracy with operational costs

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L44-L56)

### Reasoning Token Configuration

For models supporting advanced reasoning (e.g., OpenAI o1 series, DeepSeek R1), the `reasoning` parameter enables control over reasoning effort:

```python
result = merge_annotations(
    csv_path="batch_results_summary.csv",
    detail_level="very_detailed",
    reasoning="high"  # Options: "low", "medium", "high"
)
```

Higher reasoning levels improve accuracy for complex cell type distinctions but increase latency and cost. For most merging operations, "medium" reasoning provides good balance.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L147-L155)

## Integration with CASSIA Workflow

The merging agent is designed to operate on outputs from [runCASSIA_batch](10-runcassia_batch-parallel-cluster-annotation) and integrates naturally into the complete CASSIA analysis pipeline.

### Typical Workflow Sequence

```mermaid
flowchart LR
    A[Cluster Identification<br/>Seurat/Scanpy] --> B[runCASSIA_batch<br/>Initial annotation]
    B --> C{Quality Assessment<br/>CS Scores > threshold?}
    C -->|Yes| D[Optional: AnnotationBoost<br/>Refine ambiguous clusters]
    C -->|No| E[Investigation<br/>Reference agent, uncertainty quantification]
    D --> F[merge_annotations_all<br/>Generate hierarchical groupings]
    E --> F
    F --> G[Optional: Subclustering<br/>Analyze heterogeneous clusters]
    G --> H[HTML Report Generation<br/>Final analysis documentation]
    
    style F fill:#e1f5ff
    style B fill:#f0f0f0
    style D fill:#f0f0f0
    style E fill:#f0f0f0
    style G fill:#f0f0f0
```

The merging agent provides the critical bridge between individual cluster annotations and holistic biological interpretation. By organizing clusters into a coherent hierarchy, it enables researchers to:

1. **Summarize dataset composition** using broad categories
2. **Compare cell type distributions** across conditions at appropriate resolution
3. **Identify biological themes** driving cluster diversity
4. **Prepare annotations for publication** with standardized terminology

Sources: [Tutorial](CASSIA_example/CASSIA_tutorial_final.Rmd#L1-L100), [Test README](Test/07_merging_annotation/README.md#L1-L84)

## Error Handling and Robustness

The merging agent implements comprehensive error handling to ensure graceful degradation when issues occur.

### Batch-Level Error Recovery

When processing in batches, the agent catches exceptions at the batch level rather than failing the entire operation:

```python
try:
    response = call_llm(...)
    groupings = _parse_llm_response(response, batch.index)
    for idx, grouping in groupings.items():
        working_df.at[idx, result_column] = grouping
except Exception as e:
    print(f"Warning: Merging batch failed for {detail_level}: {str(e)}")
```

This approach ensures that partial results are preserved even if some batches encounter LLM API errors, network issues, or parsing failures. Failed clusters can be identified by empty or "Error parsing response" entries in the output.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L156-L175)

### Parallel Processing Error Isolation

In `merge_annotations_all()`, errors in individual granularity levels are isolated:

```python
errors = []
try:
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as executor:
        # ... submit tasks ...
        for future in concurrent.futures.as_completed(future_to_level):
            level = future_to_level[future]
            try:
                df = future.result()
                results[level] = df
                tracker.complete_task(level)
            except Exception as e:
                tracker.complete_task(level)
                errors.append(f"Error processing {level}: {str(e)}")
finally:
    tracker.finish()
```

If all three levels fail, an informative exception is raised. If one or two succeed, the partial results are combined and returned with logged warnings.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L321-L345)

## Practical Example: Three-Level Annotation Hierarchy

Consider a set of T cell clusters annotated during batch processing. The merging agent would produce the following hierarchical organization:

| Cluster ID | Predicted General Cell Type | Predicted Detailed Cell Type | Merged_Grouping_1 (Broad) | Merged_Grouping_2 (Detailed) | Merged_Grouping_3 (Very Detailed) |
|------------|----------------------------|------------------------------|---------------------------|------------------------------|-----------------------------------|
| 1 | T cell | CD4 T cell, naive CD4 T cell | T cells | CD4 T cells | Naive CD4+ T cells |
| 2 | T cell | CD4 T cell, memory CD4 T cell | T cells | CD4 T cells | Memory CD4+ T cells |
| 3 | T cell | CD8 T cell, cytotoxic CD8 T cell | T cells | CD8 T cells | Cytotoxic CD8+ T cells |
| 4 | T cell | Regulatory T cell | T cells | Regulatory T cells | Regulatory T cells |
| 5 | T cell | NK T cell | T cells | NKT cells | NKT cells |
| 6 | B cell | Plasma cell | B cells / Plasma cells | Plasma cells | Plasma cells |
| 7 | Macrophage | Macrophage, inflammatory macrophage | Myeloid cells | Macrophages | Inflammatory macrophages |
| 8 | Dendritic cell | Plasmacytoid dendritic cell | Myeloid cells | Dendritic cells | Plasmacytoid dendritic cells |

This hierarchical structure enables researchers to:
- **View overall dataset composition**: 6 T cells, 1 B cell, 2 myeloid cells (broad level)
- **Analyze major T cell subsets**: 2 CD4, 1 CD8, 1 Treg, 1 NKT (detailed level)
- **Investigate functional states**: Naive vs. memory CD4, activation states of macrophages (very detailed level)

Sources: [Test README](Test/07_merging_annotation/README.md#L68-L84)

## Advanced Usage: Additional Context Integration

The `additional_context` parameter enables domain-specific guidance for merging operations, improving accuracy for specialized tissues or experimental conditions.

### Context Types and Examples

| Context Type | Example Use Case | Sample Input |
|--------------|------------------|--------------|
| **Tissue-specific** | Immune cell variations across tissues | "Focus on intestinal mucosal immune cells with specialized phenotypes" |
| **Disease context** | Tumor microenvironment immune profiling | "Consider tumor-infiltrating lymphocyte phenotypes and myeloid-derived suppressor cells" |
| **Developmental stage** | Embryonic vs. adult tissue analysis | "Prioritize developmental stage-specific markers over mature cell phenotypes" |
| **Technical considerations** | Batch effect mitigation | "Emphasize marker-based classification over activation states that may vary by batch" |

The additional context is appended to the granularity-specific prompt, providing the LLM with relevant domain knowledge that influences grouping decisions.

Sources: [merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py#L288-L291)

## Output Format and Downstream Integration

The merging agent outputs CSV files or DataFrames with the original annotations plus three new grouping columns. This format facilitates integration with downstream analysis tools.

### Output Column Structure

| Column | Description | Source |
|--------|-------------|--------|
| Original columns | All columns from input CSV (Cluster ID, Predicted General Cell Type, Predicted Detailed Cell Type, etc.) | Input CSV |
| `Merged_Grouping_1` | Broad cell lineage categories | LLM-generated |
| `Merged_Grouping_2` | Intermediate specificity groupings | LLM-generated |
| `Merged_Grouping_3` | Detailed standardized annotations | LLM-generated |

### Seurat Integration

The merged annotations can be added back to Seurat objects for visualization and analysis:

```r
library(Seurat)

# Load merged results
merged_data <- read.csv("merged_all_levels.csv")

# Add to Seurat metadata
seurat_obj$Broad_Cell_Type <- merged_data$Merged_Grouping_1[match(seurat_obj$seurat_clusters, merged_data$Cluster_ID)]
seurat_obj$Detailed_Cell_Type <- merged_data$Merged_Grouping_2[match(seurat_obj$seurat_clusters, merged_data$Cluster_ID)]

# Visualize at different levels
DimPlot(seurat_obj, group.by = "Broad_Cell_Type", label = TRUE)
DimPlot(seurat_obj, group.by = "Detailed_Cell_Type", label = TRUE)
```

For automated Seurat integration, see the [add_cassia_to_seurat](30-seurat-integration-with-add_cassia_to_seurat) documentation.

Sources: [Tutorial](CASSIA_example/CASSIA_tutorial_final.Rmd#L200-L250)

## Next Steps in the Analysis Pipeline

After generating hierarchical annotations with the merging agent, several complementary analyses become available:

- **[HTML Report Generation and Customization](29-html-report-generation-and-customization)**: Create comprehensive reports incorporating all three granularity levels with visual summaries
- **[AnnotationBoost: Iterative Deep Analysis](19-annotationboost-iterative-deep-analysis)**: Investigate clusters with ambiguous or conflicting hierarchical assignments
- **[Subclustering and Multi-Level Annotation](21-subclustering-and-multi-level-annotation)**: For broad categories containing heterogeneous populations, apply subclustering and re-merge at appropriate granularity
- **[Symphony Compare for Reference-Based Validation](23-symphony-compare-for-reference-based-validation)**: Validate hierarchical groupings against reference datasets

The merging agent provides the organizational foundation for these advanced analyses, enabling a structured exploration of cellular heterogeneity from multiple biological perspectives.
