

AnnotationBoost represents CASSIA's advanced analytical engine for performing iterative deep analysis of cell type annotations. This module enables you to systematically explore ambiguous or complex cluster annotations through hypothesis-driven investigation, leveraging LLM reasoning to design targeted gene validation experiments. The module provides two complementary implementations: the classic **AnnotationBoost** for marker-based iterative analysis and **SuperAnnotationBoost** for integrated scanpy-based analysis with multiple computational tools.

## Architecture Overview

AnnotationBoost implements an iterative refinement loop that transforms preliminary annotations into validated, evidence-based conclusions. The architecture follows a **hypothesis-test-refine** paradigm where the LLM acts as a senior computational biologist, systematically investigating cell type possibilities through targeted marker gene validation.

```mermaid
flowchart TB
    A[Input: Batch Annotation Results] --> B[Load Cluster Data & Conversation History]
    B --> C[Initialize AnnotationBoost]
    C --> D{Search Strategy}
    
    D -->|Breadth| E1[Generate Multiple Hypotheses<br/>Up to 3 cell types/states]
    D -->|Depth| E2[Generate Single Hypothesis<br/>Focus on one cell type]
    
    E1 --> F[Check Marker Genes<br/><check_genes>GENE1,GENE2</check_genes>]
    E2 --> F
    
    F --> G{Expresssion Results}
    G --> H[LLM Analyzes Results]
    H --> I{Decision}
    
    I -->|Confirm| J[Deepen Analysis<br/>Subtypes/States]
    I -->|Refute| K[Pivot to Alternative]
    I -->|Inconclusive| L[Targeted Follow-up]
    
    J --> M[Iteration Complete?]
    K --> M
    L --> M
    
    M -->|No| F
    M -->|Yes| N[Generate Final Annotation]
    N --> O[Output: HTML Report + Raw Conversation]
```

### Core Components

**Classic AnnotationBoost** (`annotation_boost.py`) focuses on **iterative marker gene checking** through hypothesis generation and validation. This approach is ideal when you have predefined marker data (e.g., from `FindAllMarkers`) and want to systematically test cell type hypotheses without performing additional computational analyses.

**SuperAnnotationBoost** (`super_annotation_boost.py`) provides **integrated scanpy tools** including gene expression checking, quality control metrics, subclustering, differential expression, ontology search, and pathway enrichment. This advanced version enables the LLM to dynamically select computational tools for each iteration, providing a more autonomous and comprehensive analysis capability.

## Classic AnnotationBoost API

### Primary Function: runCASSIA_annotationboost

The main entry point for iterative deep analysis requires batch annotation results as input and produces detailed reports with conversation history.

```python
from CASSIA import runCASSIA_annotationboost

results = runCASSIA_annotationboost(
    full_result_path="path/to/batch_results_summary.csv",
    marker="path/to/markers.csv",
    cluster_name="plasma cell",
    major_cluster_info="Human PBMC dataset",
    output_name="boost_analysis",
    
    # Analysis parameters
    num_iterations=10,
    search_strategy="breadth",  # or "depth"
    temperature=0,
    
    # Model configuration
    provider="openrouter",
    model="google/gemini-2.5-flash",
    reasoning=None,  # "low", "medium", "high"
    
    # Output control
    conversation_history_mode="full",  # "full", "final", "none"
    report_style="per_iteration",  # "per_iteration", "total_summary"
    validator_involvement="v1",  # "v0", "v1", "v2"
    
    # Data handling
    conversations_json_path="auto",
    species="human",
    auto_convert_ids=True
)
```

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L1580-L1650)

### Parameter Configuration Matrix

| **Parameter Category** | **Parameter** | **Type** | **Default** | **Description** |
|------------------------|---------------|----------|-------------|-----------------|
| **Input Data** | `full_result_path` | str | Required | Path to batch results CSV from `runCASSIA_batch` |
| | `marker` | str/DataFrame | Required | Path to marker genes CSV or DataFrame |
| | `cluster_name` | str | Required | Specific cluster to analyze |
| | `major_cluster_info` | str | Required | Context (e.g., "Human PBMC") |
| | `conversations_json_path` | str | "auto" | Path to saved conversations from batch |
| **Analysis Control** | `num_iterations` | int | 10 | Maximum LLM iteration rounds |
| | `search_strategy` | str | "breadth" | "breadth" (multi-hypothesis) or "depth" (single-hypothesis) |
| | `temperature` | float | 0 | LLM sampling temperature |
| | `reasoning` | str | None | Extended reasoning: "low", "medium", "high" |
| **Model Settings** | `provider` | str | "openrouter" | LLM provider: "openai", "anthropic", "openrouter" |
| | `model` | str | None | Specific model (uses provider default if None) |
| | `validator_involvement` | str | "v1" | Validation level: "v0" (strong), "v1" (moderate), "v2" (light) |
| **Output Control** | `conversation_history_mode` | str | "full" | History extraction: "full", "final", "none" |
| | `report_style` | str | "per_iteration" | Report format: "per_iteration" or "total_summary" |
| **Data Handling** | `species` | str | "human" | Species for gene ID conversion |
| | `auto_convert_ids` | bool | True | Auto-convert Ensembl/Entrez to gene symbols |

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L1580-L1598)

### Additional Task Analysis

For specialized queries beyond standard cell type annotation, use the additional task variant to investigate specific biological questions:

```python
from CASSIA import runCASSIA_annotationboost_additional_task

results = runCASSIA_annotationboost_additional_task(
    full_result_path="batch_results_summary.csv",
    marker="markers.csv",
    cluster_name="cluster_5",
    major_cluster_info="Human brain tissue",
    output_name="cancer_analysis",
    
    # Additional task query
    additional_task="check if this is a cancer cluster",
    
    # Standard parameters
    num_iterations=5,
    search_strategy="breadth",
    model="google/gemini-2.5-flash",
    provider="openrouter"
)
```

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L1743-L1763)

## Search Strategies: Breadth vs Depth

### Breadth-First Strategy (Default)

The breadth-first strategy tests **multiple hypotheses simultaneously**, exploring up to three cell type possibilities per iteration. This approach is ideal for **initial exploration** where multiple plausible cell types exist and you want to systematically narrow down possibilities.

**Workflow Pattern:**
```
Iteration 1: Test 3 hypotheses (T cells, B cells, NK cells)
→ Analyze results
→ Eliminate refuted hypotheses, retain confirmed

Iteration 2: Test 3 refined hypotheses based on Iteration 1
→ Continue until final annotation emerges
```

**Prompt Structure for Breadth-First:**
```
celltype to check 1
<check_genes>CD3D,CD3E,CD2</check_genes>
<reasoning>Test for T cell lineage markers</reasoning>

celltype to check 2
<check_genes>CD79A,CD79B,MS4A1</check_genes>
<reasoning>Test for B cell lineage markers</reasoning>

hypothesis to check 3
<check_genes>NCAM1,NKG7,PRF1</check_genes>
<reasoning>Test for NK cell markers</reasoning>
```

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L242-L340)

### Depth-First Strategy

The depth-first strategy focuses on **one hypothesis at a time**, drilling deeply into validation or refutation before considering alternatives. This approach is superior for **ambiguous clusters** where one hypothesis seems promising but requires thorough investigation of subtypes, activation states, or edge cases.

> [!TIP]
> The depth-first strategy enforces a minimum of **2 rounds of gene checking** before allowing final annotation, preventing premature conclusions. The LLM must explicitly receive and analyze expression results for requested genes before concluding analysis.

**Workflow Pattern:**
```
Round 1: Test T cell hypothesis with 5 genes
→ Receive expression data
→ Analyze results: Strong T cell signature
→ Deepen into T cell subtypes

Round 2: Test CD4+ vs CD8+ distinction
→ Receive expression data
→ Analyze results: CD4+ pattern confirmed
→ Test for helper T cell subsets

Continue until confident subtype identification
```

**Prompt Structure for Depth-First:**
```
Focused Evaluation
[One paragraph explaining chosen hypothesis and rationale]

Primary hypothesis to investigate:
CD4+ helper T cells

<check_genes>CD4,IL7R,CCR7</check_genes>

<reasoning>
Positive markers for CD4+ helper T cells. Expect high expression.
If confirmed, will test TH1/TH2/TH17 subsets next.
```

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L139-L240)

### Strategy Selection Guidelines

| **Scenario** | **Recommended Strategy** | **Rationale** |
|--------------|---------------------------|---------------|
| **Unknown tissue/cell type** | Breadth-first | Explore multiple possibilities systematically |
| **Well-known tissue, ambiguous cluster** | Depth-first | Focus deeply on most promising hypothesis |
| **Mixed population suspected** | Breadth-first | Test multiple lineage markers simultaneously |
| **Subtype identification needed** | Depth-first | Drill down into specific cell type hierarchy |
| **Limited iteration budget** | Breadth-first | Eliminate incorrect hypotheses faster |
| **High confidence in initial annotation** | Depth-first | Validate and refine existing hypothesis |
| **Cancer or pathological states** | Depth-first | Requires thorough validation of oncogenic markers |

## SuperAnnotationBoost: Integrated Tool-Based Analysis

SuperAnnotationBoost represents the evolution of iterative analysis by integrating **7 specialized scanpy tools** that the LLM can dynamically select and execute. This approach provides autonomous, data-driven analysis where the LLM determines which computational analyses are needed based on current evidence.

### Architecture

```mermaid
flowchart LR
    A[Initialize SuperAnnotationBoost] --> B[Load AnnData]
    B --> C[Initial Cluster Assessment]
    C --> D[LLM Analysis + Tool Selection]
    D --> E{Tool Selected?}
    
    E -->|Gene Expression| F[check_gene_expression]
    E -->|Quality Control| G[qc_metrics]
    E -->|Subclustering| H[subcluster_markers]
    E -->|Differential Expression| I[diffexp]
    E -->|Ontology Search| J[ontology_search]
    E -->|Pathway Enrichment| K[pathway_enrich]
    E -->|None| L[Reasoning only]
    
    F --> M[Format Results]
    G --> M
    H --> M
    I --> M
    J --> M
    K --> M
    L --> M
    
    M --> N[Update Analysis State]
    N --> O{Iteration Limit Reached?}
    O -->|No| D
    O -->|Yes| P[Generate Final Annotation]
    P --> Q[HTML Report]
```

### Available Tools

| **Tool** | **Function** | **Use Case** | **Parameters** |
|----------|--------------|--------------|----------------|
| `check_gene_expression` | Verify specific gene expression in target cluster | Validate hypothesis-specific markers | `gene_name`, `target_cluster` |
| `qc_metrics` | Calculate quality control metrics | Detect doublets, low-quality cells | `target_cluster` |
| `subcluster_markers` | Perform subclustering and find markers | Identify heterogeneity within cluster | `target_cluster`, `method`, `resolution`, `top_n` |
| `diffexp` | Differential expression between clusters | Compare with neighboring clusters | `cluster1`, `cluster2`, `top_n` |
| `ontology_search` | Search Cell Ontology for marker matches | Find official cell type labels | `marker_genes`, `top_n` |
| `pathway_enrich` | Pathway enrichment analysis | Functional characterization | `gene_list`, `organism`, `top_n` |

Sources: [super_annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/super_annotation_boost.py#L179-L200)

### SuperAnnotationBoost API

```python
from CASSIA.agents.annotation_boost import runSuperAnnotationBoost
import scanpy as sc

# Load your AnnData
adata = sc.read_h5ad("your_data.h5ad")

results = runSuperAnnotationBoost(
    # Data specification
    adata=adata,
    cluster_column="leiden",
    cluster_id="5",
    tissue="brain",
    species="mouse",
    additional_info="Cluster shows high neural activity markers",
    initial_markers=["SNAP25", "SYT1"],  # Optional starting markers
    
    # Analysis control
    max_iterations=15,
    
    # LLM configuration
    provider="openrouter",
    model="google/gemini-2.5-flash-preview-05-20",
    temperature=0.1,
    
    # Output
    output_file="super_annotation_results.json"
)
```

Sources: [super_annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/super_annotation_boost.py#L2428-L2465)

### Response Structure

The function returns a comprehensive dictionary containing:

```python
{
    "cluster_column": "leiden",
    "cluster_id": "5",
    "tissue": "brain",
    "species": "mouse",
    "final_annotation": "Excitatory neurons, layer 2/3",
    "conversation_history": [...],  # Full LLM conversation
    "tool_results": {  # Results from each tool execution
        "check_gene_expression": {...},
        "subcluster_markers": {...},
        "diffexp": {...}
    },
    "analysis_metadata": {
        "iterations_completed": 8,
        "tools_used": ["check_gene_expression", "subcluster_markers", "diffexp"],
        "genes_tested": ["SNAP25", "SYT1", "CUX2", "RORB"],
        "subclusters_created": ["5_0", "5_1"],
        "provider": "openrouter",
        "timestamp": "2025-01-15T10:30:00Z"
    }
}
```

Sources: [super_annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/super_annotation_boost.py#L2466-L2495)

## Implementation Workflow

### Complete Analysis Pipeline

```mermaid
flowchart TB
    A[Start: Batch Annotation Results] --> B[Run runCASSIA_batch]
    B --> C{Select Cluster for Deep Analysis}
    C --> D[runCASSIA_annotationboost]
    
    D --> E[Load Conversation History]
    E --> F[Initialize Iterative Loop]
    
    F --> G[Generate Hypotheses]
    G --> H[Check Marker Genes]
    H --> I[LLM Analyzes Results]
    I --> J{Continue Iterating?}
    
    J -->|Yes| K{Iteration < num_iterations?}
    K -->|Yes| G
    K -->|No| L[Generate Final Report]
    J -->|No| L
    
    L --> M[generate_summary_report]
    M --> N[format_summary_to_html]
    N --> O[Save HTML Report]
    O --> P[Save Raw Conversation]
    P --> Q[End]
```

### Step-by-Step Execution

**1. Prerequisites: Batch Annotation**

AnnotationBoost requires results from [runCASSIA_batch](10-runcassia_batch-parallel-cluster-annotation) as input, which provides initial annotations and saves conversation history for each cluster.

```python
from CASSIA import runCASSIA_batch

# Run batch annotation first
batch_output = runCASSIA_batch(
    marker="markers.csv",
    output_name="batch_results",
    n_genes=30,
    model="google/gemini-2.5-flash",
    tissue="PBMC",
    species="human"
)
# Produces: batch_results_summary.csv + batch_results_conversations.json
```

**2. Select Target Cluster**

Choose a cluster that shows:
- Low confidence scores
- Ambiguous annotations
- Mixed cell type predictions
- Unexpected biological context

**3. Run AnnotationBoost**

```python
from CASSIA import runCASSIA_annotationboost

results = runCASSIA_annotationboost(
    full_result_path="batch_results_summary.csv",
    marker="markers.csv",
    cluster_name="cluster_5",  # Cluster with low confidence
    major_cluster_info="Human peripheral blood mononuclear cells",
    output_name="boost_cluster5",
    num_iterations=10,
    search_strategy="breadth",
    report_style="per_iteration"
)
```

**4. Analyze Results**

The function returns either:
- **Tuple format**: `(analysis_result, messages_history)` for programmatic access
- **Dictionary format**: Paths to generated reports when `report_style="per_iteration"`

**5. Review Reports**

- **HTML Summary Report**: Formatted report with per-iteration analysis, gene badges showing expression levels, and final conclusion
- **Raw Conversation Text**: Complete LLM conversation for transparency and debugging

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L1186-L1280)

## Report Generation and Interpretation

### HTML Report Structure

AnnotationBoost generates comprehensive HTML reports documenting the entire iterative analysis process. Reports include:

```mermaid
flowchart TB
    A[HTML Report] --> B[Header Section<br/>Cluster metadata, analysis settings]
    A --> C[Analysis Overview<br/>Total iterations, search strategy, final annotation]
    A --> D[Iteration History]
    
    D --> E1[Iteration 1]
    D --> E2[Iteration 2]
    D --> En[Iteration N]
    
    E1 --> F1[Evaluation paragraph<br/>Hypotheses proposed]
    E1 --> F2[Gene expression checks<br/>Gene badges with stats]
    E1 --> F3[LLM reasoning<br/>Interpretation of results]
    
    En --> G[Final Annotation Section]
    G --> H[Cell type label]
    G --> I[Confidence level]
    G --> J[Key supporting markers]
    G --> K[Alternative possibilities if applicable]
```

### Gene Badges and Expression Statistics

The HTML report uses gene badges to visually convey expression patterns:

```html
<span class="gene-badge high">CD3D</span>
<span class="gene-badge medium">CD8A</span>
<span class="gene-badge low">CD4</span>
<span class="gene-badge unknown">IL7R</span>
```

Badge colors indicate:
- **High expression**: Strong marker confirmation (pct > 30%)
- **Medium expression**: Moderate expression (10% < pct < 30%)
- **Low expression**: Weak or absent marker (pct < 10%)
- **Unknown**: Gene not found in marker data

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L771-L818)

### Report Style Options

| **Report Style** | **Output Format** | **Best For** |
|------------------|-------------------|--------------|
| `per_iteration` | Detailed per-iteration breakdown with gene badges | Understanding analysis trajectory and decision process |
| `total_summary` | Consolidated summary without detailed iterations | Quick overview of final conclusion |

## Advanced Configuration

### Conversation History Management

The `conversation_history_mode` parameter controls how prior batch annotation conversations are incorporated:

| **Mode** | **Behavior** | **Use Case** |
|----------|-------------|--------------|
| `"full"` | Load complete conversation history from batch results | Maximum context, most thorough analysis |
| `"final"` | Load only final annotation summary | Faster analysis, reduced token usage |
| `"none"` | No conversation history loaded | Fresh start analysis |

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L1186-L1200)

### Validator Involvement Levels

Configure validation aggressiveness through the `validator_involvement` parameter:

| **Level** | **Description** | **When to Use** |
|-----------|----------------|-----------------|
| `"v0"` | High validation, strict checking | Critical applications, high stakes |
| `"v1"` | Moderate validation (default) | Balanced approach, general use |
| `"v2"` | Light validation, faster analysis | Exploratory analysis, time constraints |

### Gene ID Conversion

The `auto_convert_ids` parameter automatically converts Ensembl and Entrez gene IDs to HGNC gene symbols:

```python
# Automatic conversion (default)
results = runCASSIA_annotationboost(
    marker="markers_with_ensembl_ids.csv",
    species="human",
    auto_convert_ids=True  # Converts ENSG00000139618 -> CDK2
)

# Manual control
results = runCASSIA_annotationboost(
    marker="markers_with_symbols.csv",
    auto_convert_ids=False  # Assumes gene symbols are already correct
)
```

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L473-L500)

> [!TIP]
> When working with mouse data, always set `species="mouse"` to enable correct gene ID conversion. The system uses species-specific mapping databases to ensure accurate symbol conversion.

## Integration with Other CASSIA Features

### Coupling with Uncertainty Quantification

Combine AnnotationBoost with [n-times uncertainty analysis](17-uncertainty-quantification-with-n-times-runs) for robust validation:

```python
# Step 1: Run uncertainty quantification
from CASSIA import runCASSIA_ntimes

uncertainty_results = runCASSIA_ntimes(
    n=5,
    marker_list=["CD3D", "CD3E", "CD8A"],
    tissue="blood",
    species="human",
    temperature=0.3
)

# Step 2: Identify high-uncertainty clusters
uncertain_clusters = [c for c, u in uncertainty_results.items() if u < 0.7]

# Step 3: Apply AnnotationBoost to uncertain clusters
for cluster in uncertain_clusters:
    results = runCASSIA_annotationboost(
        full_result_path="batch_results.csv",
        cluster_name=cluster,
        major_cluster_info="Human blood",
        output_name=f"boost_{cluster}",
        num_iterations=10
    )
```

### Integration with Reference Agent

For complex annotations, AnnotationBoost can leverage [reference-based annotation](20-reference-agent-integration):

```python
from CASSIA import runCASSIA_annotationboost

results = runCASSIA_annotationboost(
    full_result_path="batch_results.csv",
    cluster_name="cluster_12",
    major_cluster_info="Human brain cortex",
    output_name="boost_with_reference",
    
    # Reference agent will be consulted if needed
    validator_involvement="v0"  # Strong validation with reference support
)
```

## Best Practices and Performance Considerations

### Iteration Count Optimization

| **Scenario** | **Recommended Iterations** | **Expected Duration** |
|--------------|---------------------------|----------------------|
| **Quick validation** | 3-5 | ~1-2 minutes |
| **Standard analysis** | 10 | ~3-5 minutes |
| **Deep investigation** | 15-20 | ~5-10 minutes |
| **Complex mixed populations** | 20+ | 10+ minutes |

> [!TIP]
> Start with lower iteration counts (5-10) for initial exploration. If results are inconclusive, increase iterations or switch to depth-first strategy for more focused investigation.

### Cost Optimization Strategies

1. **Temperature Selection**: Use `temperature=0` for deterministic, cost-effective analysis. Increase only when exploring diverse hypotheses.

2. **Model Selection**: For iterative analysis, balance cost and capability:
   - `google/gemini-2.5-flash`: Fast, cost-effective (recommended)
   - `openai/gpt-4o-mini`: Economical alternative
   - `anthropic/claude-3.5-sonnet`: Higher reasoning capability

3. **Search Strategy Choice**: Breadth-first may require fewer iterations to eliminate incorrect hypotheses, while depth-first provides more focused analysis per iteration.

See [Model Selection and Cost Optimization](24-model-selection-and-cost-optimization) for detailed guidance.

### Handling Common Issues

**Issue: Premature "FINAL ANNOTATION COMPLETED"**

**Cause**: Depth-first strategy requires explicit gene expression results before concluding. The LLM may incorrectly attempt to conclude after requesting genes.

**Solution**: The depth-first prompt enforces minimum 2 rounds of gene checking. Ensure your implementation correctly parses the `<check_genes>` tags and provides expression results before the next iteration.

Sources: [annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py#L139-L165)

**Issue: Token limit exceeded in long conversations**

**Cause**: Accumulating conversation history across many iterations may exceed LLM context windows.

**Solution**: SuperAnnotationBoost implements automatic conversation summarization when context exceeds 50% of the window size:

```python
class SuperAnnotationBoost:
    def __init__(self, ...):
        self.context_window_size = 8192
        self.summarization_threshold = 0.5  # Summarize at 50% capacity
```

Sources: [super_annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/super_annotation_boost.py#L206-L210)

**Issue: Gene not found in marker data**

**Cause**: Requested genes may not be present in the input marker DataFrame.

**Solution**: The system marks unknown genes with "unknown" badge. Verify that your marker data includes the requested genes, or use SuperAnnotationBoost's `check_gene_expression` tool to directly query expression from AnnData objects.

## R Integration

The AnnotationBoost functionality is fully accessible in R through the reticulate interface:

```r
library(CASSIA)

# Configure API key
setOpenRouterApiKey("your-api-key")

# Run annotation boost (requires batch results first)
# Note: R uses Python implementation via reticulate
# Ensure batch annotation has been run previously

# The R wrapper calls Python's runCASSIA_annotationboost
# Results are converted to R data frames and lists
```

See [Configuring Python Environment with Reticulate](5-configuring-python-environment-with-reticulate) for setup instructions.

Sources: [annotator.R](CASSIA_R/R/annotator.R#L1-L100)

## Testing and Validation

Test suite for AnnotationBoost is located in `Test/06_annotation_boost/`:

```bash
# Python test
python Test/06_annotation_boost/test_annotation_boost.py

# R test
Rscript Test/06_annotation_boost/test_annotation_boost.R
```

**Test Coverage:**
- Basic annotation boost functionality
- Conversation history loading
- Hypothesis generation and validation
- Report generation (HTML + raw text)
- Search strategies (breadth and depth)

**Expected Output:**
- `boost_<cluster>_summary.html`: Formatted analysis report
- `boost_<cluster>_raw_conversation.txt`: Complete conversation log
- `results.json`: Structured results summary

Sources: [test_annotation_boost.py](Test/06_annotation_boost/test_annotation_boost.py#L51-L150)

## Next Steps

After mastering AnnotationBoost, explore these advanced features:

- **[Reference Agent Integration](20-reference-agent-integration)**: Leverage curated reference datasets for complex annotations
- **[Subclustering and Multi-Level Annotation](21-subclustering-and-multi-level-annotation)**: Apply hierarchical analysis to heterogeneous clusters
- **[Uncertainty Quantification](17-uncertainty-quantification-with-n-times-runs)**: Quantify annotation confidence through repeated sampling
- **[Model Selection and Cost Optimization](24-model-selection-and-cost-optimization)**: Optimize cost-performance tradeoffs for large-scale analysis

For complete end-to-end workflows, see [runCASSIA_pipeline: End-to-End Automated Workflow](11-runcassia_pipeline-end-to-end-automated-workflow).