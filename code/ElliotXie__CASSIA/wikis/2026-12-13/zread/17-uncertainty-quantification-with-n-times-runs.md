

Uncertainty quantification in CASSIA provides a robust framework for measuring annotation reliability by running the annotation process multiple times and analyzing consistency across iterations. This approach enables developers to assess the confidence of cell type annotations, detect potential mixed populations, and make informed decisions about annotation quality.

## Architectural Overview

The uncertainty quantification system operates on a multi-iteration consensus model where each independent run produces cell type predictions, and statistical analysis aggregates these results into confidence metrics. The architecture supports both single-cluster analysis for detailed uncertainty profiling and batch-mode analysis for assessing reproducibility across multiple clusters.

```mermaid
flowchart TB
    subgraph Input["Input Parameters"]
        A[Marker List]
        B[Tissue/Species Info]
        C[Model Settings]
        D[Number of Runs n]
    end
    
    subgraph ParallelRuns["Parallel Execution n-Times"]
        direction LR
        R1[Run 1]
        R2[Run 2]
        R3[Run 3]
        Rn[Run n]
    end
    
    subgraph Processing["Consensus Analysis"]
        E[Cell Type Extraction]
        F[Standardization]
        G[Similarity Calculation]
        H[LLM Consensus Judgement]
    end
    
    subgraph Outputs["Output Metrics"]
        I[Similarity Score 0-1]
        J[LLM Consensus Score 0-100]
        K[General Cell Type]
        L[Sub Cell Type]
        M[Mixed Cell Types]
        N[HTML Report]
    end
    
    A & B & C & D --> ParallelRuns
    R1 & R2 & R3 & Rn --> E --> F --> G
    F --> H
    G --> I & J & K & L & M
    G & H --> N
    
    style ParallelRuns fill:#e1f5ff
    style Processing fill:#fff4e1
    style Outputs fill:#e8f5e9
```

## Core Uncertainty Quantification Functions

CASSIA provides three primary functions for uncertainty quantification, each designed for different use cases. The selection depends on whether you're analyzing a single cluster in detail, running batch analyses, or processing existing batch results.

### Single-Cluster Analysis with Similarity Scores

The `runCASSIA_n_times_similarity_score()` function is the primary tool for detailed uncertainty analysis of individual clusters. It executes n independent annotation runs on the same marker list and computes multiple confidence metrics.

**Function Signature:**
```python
runCASSIA_n_times_similarity_score(
    tissue, species, additional_info, temperature, marker_list,
    model=None, max_workers=10, n=3, provider="openrouter",
    main_weight=0.5, sub_weight=0.5, validator_involvement="v1",
    use_reference=False, generate_report=True, report_output_path=None
)
```

**Key Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `n` | int | 3 | Number of independent annotation runs |
| `main_weight` | float | 0.5 | Weight for general cell type in similarity calculation |
| `sub_weight` | float | 0.5 | Weight for sub cell type in similarity calculation |
| `max_workers` | int | 10 | Parallel execution workers |
| `generate_report` | bool | True | Generate HTML visualization report |

**Return Structure:**
```python
{
    'general_celltype_llm': str,           # LLM-determined general cell type
    'sub_celltype_llm': str,               # LLM-determined sub cell type
    'similarity_score': float,             # Algorithmic similarity (0-1)
    'llm_generated_consensus_score_llm': float,  # LLM consensus (0-100)
    'consensus_types': tuple,              # (general, sub) most common types
    'Possible_mixed_celltypes_llm': list,  # Detected mixed populations
    'unified_results': str,                # Standardized all-run results
    'original_results': list               # Raw results from each run
}
```

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L1547-L1653)

### Batch Multi-Run Analysis

The `runCASSIA_batch_n_times()` function extends uncertainty quantification to multiple clusters, executing the entire batch annotation process n times to measure reproducibility across the entire dataset.

**Function Signature:**
```python
runCASSIA_batch_n_times(
    n, marker, output_name="cell_type_analysis_results",
    model=None, temperature=None, tissue="lung", species="human",
    additional_info=None, celltype_column=None, gene_column_name=None,
    max_workers=10, batch_max_workers=5, provider="openrouter",
    max_retries=1, validator_involvement="v1"
)
```

**Key Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `n` | int | Required | Number of batch iterations to run |
| `batch_max_workers` | int | 5 | Maximum concurrent batch runs |
| `max_workers` | int | 10 | Workers per individual batch |

**Output Pattern:**
- Each iteration generates three files:
  - `{output_name}_{i}_summary.csv` - Annotation summary for all clusters
  - `{output_name}_{i}_conversations.json` - Full conversation history
  - `{output_name}_{i}_report.html` - Interactive HTML report

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L76-L200)

### Post-Hoc Batch Result Analysis

The `runCASSIA_similarity_score_batch()` function analyzes pre-existing batch results from multiple iterations, computing similarity scores and generating comprehensive reports without re-running annotations.

**Function Signature:**
```python
runCASSIA_similarity_score_batch(
    marker, file_pattern, output_name, celltype_column=None,
    max_workers=10, model=None, provider="openrouter",
    main_weight=0.5, sub_weight=0.5, temperature=None,
    generate_report=True, report_output_path=None
)
```

**Key Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `file_pattern` | str | Glob pattern matching batch result CSVs (e.g., `batch_results_*_summary.csv`) |
| `generate_report` | bool | Generate consolidated HTML report |

**Output CSV Structure:**

| Column | Description |
|--------|-------------|
| Cluster ID | Original cluster identifier |
| Consensus General | Most common general cell type |
| Consensus Sub | Most common sub cell type |
| Similarity Score | Algorithmic consistency score (0-1) |
| LLM Consensus Score | LLM-generated confidence (0-100) |
| Mixed Cell Types | Evidence of mixed populations |
| Full Agreement Count | Runs matching consensus exactly |

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L1356-L1419)

## Consensus Calculation Mechanisms

CASSIA employs two complementary consensus calculation methods to provide both algorithmic and intelligence-based confidence assessments.

### Algorithmic Similarity Score

The `consensus_similarity_flexible()` function computes a weighted similarity score by analyzing the frequency distribution of predicted cell types across all runs.

**Calculation Formula:**

```python
similarity_score = total_score / (n * (main_weight + sub_weight))

where total_score = sum over runs:
    if main matches consensus_main: add main_weight
    if main matches consensus_sub: add main_weight * sub_weight
    if sub matches consensus_sub: add sub_weight
    if sub matches consensus_general: add sub_weight * main_weight
```

**Key Properties:**
- Range: 0.0 to 1.0
- Higher values indicate stronger consensus
- Weights allow tuning emphasis on general vs. sub-type agreement
- Handles partial matches (e.g., main type agreement compensates for sub-type disagreement)

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L507-L569)

### LLM-Based Consensus Judgement

The `agent_judgement()` function leverages LLM reasoning to evaluate consensus and detect mixed cell populations that algorithmic methods might miss.

**LLM Prompt Structure:**
```
You are a careful professional biologist, specializing in single-cell RNA-seq analysis.
You will be given a series of results from a cell type annotator.

Your task is to determine the consensus cell type. The first entry of each result is 
the general cell type and the second entry is the subtype. You should provide the final 
general cell type and the subtype. Considering all results, if you think there is very 
strong evidence of mixed cell types, please also list them.

Output in JSON format:
{
  "final_results": ["General cell type here", "Sub cell type here"],
  "possible_mixed_celltypes": ["Mixed cell type 1", "Mixed cell type 2"],
  "consensus_score": 0-100
}
```

**Advantages of LLM Consensus:**
- Detects subtle semantic relationships (e.g., "progenitor" vs "immature")
- Identifies biologically meaningful mixed populations
- Provides reasoning trace for human validation
- Scores consistency on a 0-100 scale with contextual interpretation

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L716-L790)

## Cell Type Standardization Pipeline

The uncertainty quantification system includes automatic cell type standardization through multiple processing stages to ensure consistent comparison across runs.

### Standardization Flow

```mermaid
flowchart LR
    A[Raw LLM Responses] --> B[Extract Cell Types]
    B --> C[Parse to Structured Format]
    C --> D[Apply De-pluralization]
    D --> E[Agent Unification]
    E --> F[Ontology Standardization<br/>(Optional)]
    F --> G[Standardized Results]
    
    style E fill:#ffe1e1
    style F fill:#e1ffe1
```

### Key Standardization Functions

**`standardize_cell_types()`**
- Applies multiple regex patterns to extract cell types from diverse LLM outputs
- Returns original input if parsing fails (graceful degradation)

**`agent_unification()`**
- Normalizes capitalization (title case)
- Removes plurals (e.g., "cells" → "cell")
- Unifies semantic equivalents ("stem" = "progenitor" = "immature")
- Preserves exact input structure for downstream processing

**`get_cell_type_info()`**
- Queries EBI OLS (Ontology Lookup Service) API
- Retrieves canonical names from Cell Ontology (CL)
- Handles mixed cell type detection (case-insensitive)
- Optional based on `include_ontology` parameter

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L853-L925)

## Interpreting Uncertainty Metrics

Understanding the output from uncertainty quantification requires interpreting both algorithmic scores and LLM-generated assessments in biological context.

### Similarity Score Interpretation

| Score Range | Interpretation | Recommended Action |
|-------------|---------------|-------------------|
| > 0.90 | High confidence - consistent annotation | Accept as-is; proceed with analysis |
| 0.70 - 0.90 | Moderate confidence - some variation | Review consensus; consider manual validation |
| 0.50 - 0.70 | Low confidence - significant disagreement | Investigate markers; check for mixed populations |
| < 0.50 | Very low confidence - potential mixed population | Consider subclustering; review biological context |

> [!TIP]
> Similarity scores should be interpreted in conjunction with LLM consensus scores. A moderate algorithmic score with a high LLM consensus score may indicate semantic agreement (e.g., different but equivalent terms) that algorithmic methods penalize.

### LLM Consensus Score Interpretation

The LLM-generated consensus score (0-100) provides a more nuanced assessment that considers biological semantics:

- **90-100**: Strong agreement with clear consensus
- **70-89**: Generally consistent with minor variations
- **50-69**: Moderate agreement with conflicting signals
- **30-49**: Weak agreement suggesting ambiguity
- **0-29**: No clear consensus; likely mixed or ambiguous population

### Mixed Cell Type Detection

The system flags potential mixed populations when:

1. Multiple distinct cell types appear with similar frequency across runs
2. LLM judgement identifies `possible_mixed_celltypes` in output
3. Similarity scores are low despite consistent individual runs
4. Markers show expression patterns for multiple lineages

**Example Output:**
```json
{
  "Possible_mixed_celltypes_llm": [
    "T cell",
    "NK cell"
  ],
  "similarity_score": 0.42,
  "llm_generated_consensus_score_llm": 35
}
```

Sources: [Test/README.md](Test/08_uncertainty_quantification/README.md#L69-L77)

## HTML Report Generation

CASSIA automatically generates interactive HTML reports that visualize uncertainty quantification results with charts, tables, and statistical summaries.

### Single-Cluster Report Features

The `generate_uq_html_report()` function creates comprehensive visualizations for single-cluster analysis:

**Visual Components:**

1. **Consensus Score Gauge**: Large, color-coded gauge showing LLM consensus score
   - Green: >70
   - Yellow: 50-70
   - Orange: 30-50
   - Red: <30

2. **Pie Charts**: Side-by-side distribution charts
   - Main cell type frequency across runs
   - Sub cell type frequency across runs

3. **Rounds Table**: Detailed breakdown of each iteration
   - Iteration number
   - Predicted cell type
   - Agreement status with consensus (full/partial/none)

4. **LLM Reasoning**: Full text explanation from consensus judgment agent

5. **Metadata Section**: Analysis parameters
   - Model, provider, tissue, species
   - Number of iterations
   - Weight configuration
   - Marker list

Sources: [generate_report_uncertainty.py](CASSIA_python/CASSIA/reports/generate_report_uncertainty.py#L290-L400)

### Batch Report Features

The `generate_uq_batch_html_report()` function extends reporting to multi-cluster analyses:

**Report Structure:**

- **Cluster Summary Table**: All clusters with similarity scores
- **Per-Cluster Detail Sections**: Expandable for each cluster
  - Individual cluster pie charts
  - Iteration-by-iteration breakdown
  - Consensus types and scores
- **Aggregate Statistics**: 
  - Average similarity score across dataset
  - Distribution of confidence levels
  - Mixed cell type prevalence

Sources: [generate_report_uncertainty.py](CASSIA_python/CASSIA/reports/generate_report_uncertainty.py#L744-L1148)

## Configuration and Optimization

### Selecting Number of Iterations (n)

The choice of `n` balances statistical power with computational cost:

| Use Case | Recommended n | Rationale |
|----------|---------------|-----------|
| Quick validation | 3-5 | Minimum for meaningful variance assessment |
| Standard analysis | 5-10 | Good balance of reliability and efficiency |
| Publication-grade | 10-20 | Maximum statistical power |
| Production batch | 3-5 | Sufficient for most reproducibility checks |

### Tuning Weight Parameters

The `main_weight` and `sub_weight` parameters control emphasis in similarity calculation:

**Recommended Configurations:**

```python
# Balanced approach (default)
main_weight=0.5, sub_weight=0.5

# Prioritize general cell type agreement
main_weight=0.7, sub_weight=0.3

# Prioritize sub-type specificity
main_weight=0.3, sub_weight=0.7
```

**Selection Guidelines:**
- Higher `main_weight` when general cell type classification is critical
- Higher `sub_weight` when fine-grained subtyping matters
- Balanced weights (0.5/0.5) for most scenarios

### Temperature Settings

Temperature controls LLM variation between runs:

| Temperature | Variation Profile | Use Case |
|-------------|-------------------|----------|
| 0.0 | Minimal variation | Testing reproducibility without variation |
| 0.3 | Moderate variation | Default uncertainty quantification |
| 0.5-0.7 | High variation | Stress-testing robustness |

> [!TIP]
> For uncertainty quantification, use temperature=0.3 to introduce sufficient variation to test robustness while maintaining biological consistency. Higher temperatures may produce inconsistent results that don't reflect true uncertainty.

## Workflow Integration

Uncertainty quantification integrates seamlessly into standard CASSIA workflows:

```mermaid
flowchart LR
    subgraph Standard["Standard Workflow"]
        A[Marker Data] --> B[runCASSIA_batch]
        B --> C[Annotation Results]
    end
    
    subgraph UQ["Uncertainty Quantification"]
        D[Same Markers] --> E[runCASSIA_n_times_similarity_score]
        E --> F[Similarity Metrics]
    end
    
    subgraph Decision["Quality Assessment"]
        G{Confidence High?}
        G -->|Yes| H[Accept Annotations]
        G -->|No| I[Review/Merge/Subcluster]
    end
    
    A --> D
    C --> G
    F --> G
    I --> B
```

### Integration Example

```python
from CASSIA import runCASSIA_batch, runCASSIA_n_times_similarity_score

# Step 1: Standard batch annotation
batch_results = runCASSIA_batch(
    marker=markers_df,
    output_name="batch_annotations"
)

# Step 2: Validate critical clusters with UQ
uncertain_clusters = []
for cluster_id in batch_results['Cluster ID']:
    cluster_markers = get_markers_for_cluster(cluster_id)
    uq_result = runCASSIA_n_times_similarity_score(
        tissue="lung",
        species="human",
        additional_info=None,
        temperature=0.3,
        marker_list=cluster_markers,
        n=5,
        main_weight=0.5,
        sub_weight=0.5
    )
    
    if uq_result['similarity_score'] < 0.7:
        uncertain_clusters.append(cluster_id)

# Step 3: Flag or reprocess uncertain clusters
if uncertain_clusters:
    print(f"Low-confidence clusters: {uncertain_clusters}")
    # Consider subclustering or manual review
```

Sources: [test_uncertainty_quantification.py](Test/08_uncertainty_quantification/test_uncertainty_quantification.py#L1-L100)

## Performance Considerations

### Parallel Execution Strategy

Uncertainty quantification leverages thread-based parallelism for efficient execution:

**`max_workers` Parameter:**
- Controls concurrent runs within single analysis
- Default: 10 workers
- Adjust based on API rate limits and compute resources

**`batch_max_workers` Parameter:**
- Controls concurrent batch executions in `runCASSIA_batch_n_times()`
- Default: 5 workers
- Lower than `max_workers` to prevent resource exhaustion

### Computational Cost Estimation

Cost per cluster analysis:
```
Total Time = (Time per run × n) / max_workers + Consensus processing time

Example with n=5, max_workers=3:
Time per run = 30 seconds
Total = (30 × 5) / 3 + 5 seconds = 55 seconds
```

### API Rate Limit Management

The system respects provider rate limits through:
- Configurable retry logic (`max_retries` parameter)
- Thread-safe progress tracking
- Concurrent request limiting via `max_workers`

Sources: [Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py#L124-L182)

## Advanced Usage Patterns

### Custom Weight Tuning for Specific Tissues

Different tissues may require different emphasis on granularity:

```python
# Brain tissue: High emphasis on sub-types (neuronal subtypes matter)
brain_uq = runCASSIA_n_times_similarity_score(
    tissue="brain",
    species="human",
    temperature=0.3,
    marker_list=neuron_markers,
    main_weight=0.3,
    sub_weight=0.7,
    n=7
)

# Immune tissue: Balanced approach (general lineage important)
immune_uq = runCASSIA_n_times_similarity_score(
    tissue="blood",
    species="human",
    temperature=0.3,
    marker_list=immune_markers,
    main_weight=0.5,
    sub_weight=0.5,
    n=5
)
```

### Iterative Refinement with Reference Integration

Combine uncertainty quantification with reference-based validation:

```python
# Initial UQ without references
initial_uq = runCASSIA_n_times_similarity_score(
    tissue="lung",
    species="human",
    temperature=0.3,
    marker_list=markers,
    use_reference=False,
    n=5
)

# If low confidence, retry with reference
if initial_uq['similarity_score'] < 0.7:
    refined_uq = runCASSIA_n_times_similarity_score(
        tissue="lung",
        species="human",
        temperature=0.3,
        marker_list=markers,
        use_reference=True,  # Enable reference agent
        n=7  # More iterations for refinement
    )
```

### Batch Validation Pipeline

Implement automated quality control for large-scale projects:

```python
from CASSIA import runCASSIA_batch_n_times, runCASSIA_similarity_score_batch

# Run 5 iterations of entire dataset
runCASSIA_batch_n_times(
    n=5,
    marker=full_marker_df,
    output_name="validation_run",
    batch_max_workers=3,
    max_workers=5
)

# Analyze results and generate QC report
runCASSIA_similarity_score_batch(
    marker=full_marker_df,
    file_pattern="validation_run_*_summary.csv",
    output_name="qc_results",
    generate_report=True,
    report_output_path="qc_report.html"
)

# Automatically flag low-confidence clusters
import pandas as pd
qc_df = pd.read_csv("qc_results.csv")
low_confidence = qc_df[qc_df['Similarity Score'] < 0.7]
print(f"Clusters requiring review: {len(low_confidence)}")
```

## Troubleshooting Guide

### Common Issues and Solutions

| Issue | Likely Cause | Solution |
|-------|--------------|----------|
| Very low similarity scores (<0.3) | True mixed population or marker noise | Verify marker quality; consider subclustering |
| High similarity but low LLM consensus | Semantic disagreement (synonyms) | Review standardization; manually validate |
| Timeout errors | Too many parallel requests | Reduce `max_workers` or `batch_max_workers` |
| Inconsistent results across providers | Provider-specific behavior patterns | Use consistent provider within study |

### Debugging Mode

Enable detailed output for troubleshooting:

```python
# Run with reduced parallelism and verbose output
result = runCASSIA_n_times_similarity_score(
    tissue="lung",
    species="human",
    temperature=0.3,
    marker_list=markers,
    n=3,  # Fewer iterations for debugging
    max_workers=1,  # Sequential execution
    generate_report=True,
    report_output_path="debug_report.html"
)

# Inspect raw results
for i, run_result in enumerate(result['original_results']):
    print(f"Run {i+1}: {run_result}")
```

## Best Practices

### Production Deployment

1. **Consistent Configuration**: Use same `n`, `temperature`, and weights across project
2. **Documentation Tracking**: Record model versions and parameter settings
3. **Threshold Calibration**: Establish similarity score thresholds based on validation set
4. **Report Archiving**: Save HTML reports for audit trail
5. **Automated QC**: Integrate UQ scores into quality control pipelines

### Publication Guidelines

When reporting uncertainty quantification results:

1. Include both similarity score and LLM consensus score
2. Report number of iterations (n) and parameter settings
3. Provide distribution of scores across all clusters
4. Include examples of low-confidence cases with explanations
5. Describe action taken for low-confidence clusters (re-annotation, exclusion, etc.)

### Cost Optimization

- Use tiered approach: low `n` (3) for initial screening, high `n` (10+) for final validation
- Cache results: re-run only clusters that fail quality thresholds
- Batch processing: group similar clusters together for efficient `runCASSIA_batch_n_times()`
- Provider selection: use faster models for iteration, premium models for consensus judgment

## Related Features

Uncertainty quantification integrates with several advanced CASSIA features:

- **[AnnotationBoost: Iterative Deep Analysis](19-annotationboost-iterative-deep-analysis)**: For clusters with low confidence, use AnnotationBoost to gather more evidence
- **[Subclustering and Multi-Level Annotation](21-subclustering-and-multi-level-annotation)**: Separate mixed populations detected by UQ
- **[Symphony Compare for Reference-Based Validation](23-symphony-compare-for-reference-based-validation)**: Cross-validate UQ results with reference datasets
- **[Understanding and Configuring Validator Versions (v0/v1/v2)](16-understanding-and-configuring-validator-versions-v0-v1-v2)**: Adjust validator involvement to balance consistency with sensitivity
