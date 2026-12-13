

Subclustering and multi-level annotation extends CASSIA's capabilities from broad cell type classification to fine-grained subpopulation analysis. This workflow enables hierarchical cell type discovery, where major cell type clusters identified in initial batch annotation can be further decomposed into biologically distinct subclusters with context-aware annotations that preserve parent cluster information.

The subclustering module addresses a critical analytical need in single-cell genomics: after identifying broad categories like "T cells" or "Monocytes," researchers often need to identify functionally distinct subpopulations such as CD8+ memory T cells, exhausted T cells, or classical vs. non-classical monocytes. CASSIA's subclustering workflow incorporates major cluster context during subcluster annotation, ensuring biological consistency across hierarchy levels.

## Architecture and Workflow

The subclustering architecture integrates seamlessly with CASSIA's batch annotation pipeline, creating a hierarchical analysis framework. When major cell types are identified through initial batch processing, specific clusters can be re-clustered to reveal finer-grained populations, which are then annotated with awareness of their parent cluster identity.

```mermaid
flowchart TB
    A[Initial Batch Annotation<br/>runCASSIA_batch] --> B[Identify Major Cluster<br/>e.g., T cells]
    B --> C[Re-cluster Cells<br/>from Major Cluster]
    C --> D[Extract Subcluster Markers<br/>for Each Subpopulation]
    D --> E{Choose Annotation Mode}
    E --> F[Single Run<br/>runCASSIA_subclusters]
    E --> G[N-Times Parallel<br/>runCASSIA_n_subcluster]
    F --> H[Generate CSV + HTML Report]
    G --> I[Generate Multiple CSVs<br/>+ Index Report]
    H --> J[Merge with Major Cluster<br/>Annotations]
    I --> J
    J --> K[Multi-Level Cell Type<br/>Hierarchy]
```

The workflow begins with loading batch annotation results from a previous `runCASSIA_batch` execution, selecting a major cluster for deeper analysis, extracting subcluster marker data through re-clustering, and then applying specialized subclustering annotation functions that incorporate the major cluster context to produce biologically consistent subpopulation labels.

Sources: [test_subclustering.py](Test/09_subclustering/test_subclustering.py#L46-L90), [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L100-L148)

## Core API Functions

### runCASSIA_subclusters()

The primary function for single-run subcluster annotation, this function processes subcluster marker data and generates structured annotations with automatic HTML report generation. It accepts a DataFrame of marker data for subclusters, a description of the major cluster type, and various model configuration parameters.

**Key Parameters:**

| Parameter | Type | Description | Default |
|-----------|------|-------------|---------|
| `marker` | DataFrame | Subcluster marker data (cluster IDs, marker genes) | Required |
| `major_cluster_info` | str | Description of parent cluster (e.g., "human large intestine T cells") | Required |
| `output_name` | str | Base name for output CSV file | Required |
| `model` | str | Model name for annotation | Provider default |
| `temperature` | float | Generation temperature (0-1) | Provider default |
| `provider` | str | LLM provider ("openai", "anthropic", "openrouter", custom URL) | "openrouter" |
| `n_genes` | int | Number of top markers to use per subcluster | 50 |

**Output Format:** The function generates a CSV file with the following structure:

| Column | Description |
|--------|-------------|
| Result ID | Subcluster identifier |
| main_cell_type | Primary cell type prediction |
| sub_cell_type | Secondary cell type prediction (alternative) |
| key_markers | Most informative marker genes |
| reason | Biological explanation for annotation |

The function also automatically generates an HTML report for visualization of the subclustering results.

Sources: [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L230-L280)

### runCASSIA_n_subcluster()

For uncertainty quantification in subclustering, this function runs multiple parallel analyses with variability introduced through temperature settings. It produces multiple CSV outputs with indexed filenames and generates a comprehensive HTML index report summarizing all iterations.

**Additional Parameters (vs. single run):**

| Parameter | Type | Description | Default |
|-----------|------|-------------|---------|
| `n` | int | Number of parallel analyses to run | Required |
| `base_output_name` | str | Base name for indexed output files | Required |
| `max_workers` | int | Maximum parallel threads | 5 |

**Agent Default Configuration:** The `n_times` subclustering uses the "subclustering_n" agent defaults, which typically employ higher temperature settings (default: 0.3) to introduce variability across iterations for robust uncertainty assessment.

**Failure Handling:** The function implements sophisticated error handling that distinguishes between total failures (all iterations fail) and partial failures (some iterations succeed), providing detailed error reporting while preserving successful results.

Sources: [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L283-L398)

## Prompt Engineering with Context Integration

The subclustering prompt system incorporates major cluster context to guide annotation specificity. The `construct_prompt_from_csv_subcluster()` function builds prompts that explicitly state the hierarchical relationship, instructing the LLM to remember that subclusters originate from a specific major cell type.

**Prompt Structure:**

```
You are an expert biologist specializing in cell type annotation...
You will be given sets of highly expressed markers ranked by significance 
for some subclusters from the {major_cluster_info} cluster...

For each output, provide:
1. Key marker
2. Explanation  
3. Most likely top2 cell types

Remember these subclusters are from a {major_cluster_info} big cluster. 
You must include all clusters mentioned in the analysis.
```

**Marker Processing:** When the input DataFrame contains more than two columns (unprocessed marker data with statistical columns), the function automatically calls `get_top_markers()` to extract the top N genes based on significance ranking. For pre-processed DataFrames with exactly two columns (cluster IDs and marker lists), the data is used directly.

Sources: [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L68-L98)

## Structured Output and Parsing

Subclustering uses XML-based structured output to ensure reliable parsing of multi-component results. Two extraction functions are provided for different use cases:

### Extract with Full Reasoning

`extract_subcluster_results_with_llm()` extracts complete annotations with detailed biological explanations:

```xml
<cluster id="1">
<celltype1>CD8+ memory T cells</celltype1>
<celltype2>Tissue-resident memory CD8+ T cells</celltype2>
<reason>The presence of IL7R, CD8A, and CD8B suggests a CD8+ T cell identity. 
CCL4 is associated with effector functions, while KLRB1 (CD161) and ITK indicate 
a memory-like or tissue-resident phenotype.</reason>
</cluster>
```

### Extract with Brief Reasoning (Batch Mode)

`extract_subcluster_results_with_llm_multiple_output()` provides a token-efficient alternative for batch processing with concise explanations:

```xml
<cluster id="1">
<celltype1>CD8+ memory T cells</celltype1>
<celltype2>Tissue-resident memory CD8+ T cells</celltype2>
<reason>Memory markers IL7R, CD8A/B with residency markers KLRB1, ITK</reason>
</cluster>
```

**CSV Generation:** The `write_results_to_csv()` function parses XML responses using regex patterns, extracts all required fields, and generates structured CSV output. If XML parsing fails, raw output is saved to a `.txt` file for debugging with a detailed error message.

Sources: [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L148-L193), [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L101-L130)

## Integration with Batch Annotation

The subclustering workflow is designed to integrate naturally with CASSIA's batch annotation pipeline. The test suite demonstrates a typical workflow where batch results provide both the cluster selection and context information for subclustering.

**Data Flow Pattern:**

```mermaid
sequenceDiagram
    participant BA as Batch Annotation
    participant SC as Subclustering
    participant LLM as LLM Provider
    
    BA->>BA: runCASSIA_batch()
    BA->>BA: Generate summary CSV<br/>+ conversations JSON
    BA->>SC: Load batch results<br/>Select major cluster
    SC->>SC: Extract subcluster markers<br/>from re-clustering
    SC->>LLM: Construct prompt with<br/>major cluster context
    LLM->>SC: XML-structured response
    SC->>SC: Parse and generate CSV<br/>+ HTML report
    SC->>BA: Merge with batch results<br/>for multi-level hierarchy
```

**Context Extraction:** The test workflow shows how major cluster information is extracted from batch results using the format: `"{species} {tissue} {predicted_cell_type}"` (e.g., "human large intestine T cells"). This context is then passed to subclustering functions to ensure hierarchical consistency.

**Marker Simulation:** In the test suite, subcluster data is simulated by selecting a subset of the original marker data. In real usage, this would be generated by re-clustering cells from a specific major cluster using standard single-cell analysis tools (Seurat, Scanpy, etc.) and extracting marker genes for each subcluster.

Sources: [test_subclustering.py](Test/09_subclustering/test_subclustering.py#L91-L140), [README.md](Test/09_subclustering/README.md#L1-L74)

## HTML Report Generation

Both single-run and n-times subclustering functions automatically generate HTML reports for visualization:

- **Single Run:** Generates a detailed HTML report for the single CSV output
- **N-Times Batch:** Generates individual HTML reports for each iteration plus an `index.html` summary page with links to all iterations

**Report Features:** The HTML reports provide visual representations of subcluster annotations, including main cell types, alternative predictions, key markers, and biological explanations. This enables rapid assessment of annotation quality and biological plausibility.

Sources: [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L270-L280), [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L390-L398)

## Agent Default Configuration

The subclustering module uses CASSIA's agent default system to provide model- and provider-specific defaults:

**Agent Types:**

- `subclustering`: Used for single-run annotation, typically with lower temperature (e.g., 0.0-0.2) for consistent results
- `subclustering_n`: Used for n-times parallel execution, typically with higher temperature (e.g., 0.3) to introduce variability

**Default Resolution:** When `model` or `temperature` parameters are not specified, the system automatically retrieves defaults from `model_settings.json` based on the provider, enabling consistent behavior across different LLM providers without manual configuration.

Sources: [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L15-L45), [subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py#L230-L245)

## Usage Example

```python
import CASSIA
import pandas as pd

# Setup API key
CASSIA.set_api_key("your-api-key", provider="openrouter")

# Load subcluster marker data (from re-clustering a major T cell cluster)
subcluster_markers = pd.DataFrame({
    'cluster': ['subcluster1', 'subcluster2', 'subcluster3'],
    'markers': [
        'IL7R, CD8A, CD8B, CCL4, KLRB1, ITK, LTB, MALAT1',
        'LAYN, HAVCR2, TIGIT, PDCD1, LAG3, CTLA4, TOX',
        'GZMK, GZMH, PRF1, NKG7, CCL5, CTSW'
    ]
})

# Run subclustering annotation with major cluster context
CASSIA.runCASSIA_subclusters(
    marker=subcluster_markers,
    major_cluster_info="human large intestine T cells",
    output_name="t_cell_subclusters",
    model="google/gemini-2.5-flash",
    temperature=0.3,
    provider="openrouter",
    n_genes=50
)

# Output: t_cell_subclusters.csv + t_cell_subclusters.html
```

## Next Steps

After completing subclustering annotation, you can:

- **Merge Annotations:** Use [Merging Agents at Different Granularity Levels](22-merging-agents-at-different-granularity-levels) to integrate multi-level annotations with batch results
- **Validate Results:** Apply [Symphony Compare for Reference-Based Validation](23-symphony-compare-for-reference-based-validation) to assess subcluster quality against reference datasets
- **Iterate with AnnotationBoost:** Use [AnnotationBoost: Iterative Deep Analysis](19-annotationboost-iterative-deep-analysis) for deeper investigation of uncertain subclusters
- **Quantify Uncertainty:** Run [Uncertainty Quantification with n-Times Runs](17-uncertainty-quantification-with-n-times-runs) on subclusters requiring confidence assessment