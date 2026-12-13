# Analysis Workflows

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_python/README.md](CASSIA_python/README.md)
- [CASSIA_python/logo.png](CASSIA_python/logo.png)
- [CASSIA_python/logo2.png](CASSIA_python/logo2.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/batch-processing.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/fast-mode.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/single-cluster-analysis.md)

</details>



This document provides an overview of CASSIA's three main analysis modes and guidance on selecting the appropriate workflow for your use case. Each mode offers different levels of automation and control over the annotation process.

For detailed function parameters and examples, see:
- [Single Cluster Analysis](#7.1) - `runCASSIA()` function
- [Batch Processing](#7.2) - `runCASSIA_batch()` function  
- [Pipeline Mode (Fast Mode)](#7.3) - `runCASSIA_pipeline()` function

For information about individual analysis components (scoring, boost, merging, etc.), see [Multi-Agent Framework](#8).

---

## Three Analysis Modes

CASSIA provides three workflows with increasing levels of automation:

| Mode | Function | Description | Use Case |
|------|----------|-------------|----------|
| **Single Cluster** | `runCASSIA()` | Annotates one cluster at a time | Testing, exploratory analysis, single cluster of interest |
| **Batch Processing** | `runCASSIA_batch()` | Parallel annotation of all clusters | Full dataset annotation with manual quality control |
| **Pipeline Mode** | `runCASSIA_pipeline()` | Batch + scoring + boost + merging in one call | Automated end-to-end analysis with quality assurance |

All three modes share the same core annotation logic implemented in [CASSIA_python/tools_function.py]() and [CASSIA_python/main_function_code.py](), ensuring consistent annotation quality regardless of the chosen workflow.

**Sources:** [CASSIA_python/README.md:35-51](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:1-23](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:1-20]()

---

## Workflow Decision Flow

```mermaid
flowchart TD
    Start["Single-cell RNA-seq<br/>Marker Gene Data"] --> Question1{"How many clusters<br/>need annotation?"}
    
    Question1 -->|"1 cluster"| SingleMode["Single Cluster Mode<br/>runCASSIA()"]
    Question1 -->|"Multiple clusters"| Question2{"Need automated<br/>quality control?"}
    
    Question2 -->|"No, manual review"| BatchMode["Batch Processing<br/>runCASSIA_batch()"]
    Question2 -->|"Yes, automated QC"| PipelineMode["Pipeline Mode<br/>runCASSIA_pipeline()"]
    
    SingleMode --> SingleOutput["• Cell type prediction<br/>• Conversation history<br/>• Structured result"]
    
    BatchMode --> BatchOutput["• summary.csv<br/>• conversations.json<br/>• report.html"]
    
    BatchOutput --> ManualReview{"Manual quality<br/>assessment"}
    ManualReview -->|"Low quality clusters"| ManualBoost["runCASSIA_annotationboost()<br/>Manual refinement"]
    ManualReview -->|"All good"| ManualMerge["Optional:<br/>merge_annotations()"]
    
    PipelineMode --> PipelineSteps["Four Automated Stages:<br/>1. runCASSIA_batch()<br/>2. runCASSIA_score_batch()<br/>3. runCASSIA_annotationboost()<br/>4. merge_annotations()"]
    
    PipelineSteps --> PipelineOutput["• FINAL_RESULTS.csv<br/>• All intermediate files<br/>• Organized folder structure"]
    
    ManualBoost --> FinalResults["Final Results"]
    ManualMerge --> FinalResults
    PipelineOutput --> FinalResults
    SingleOutput --> FinalResults
```

**Diagram:** Analysis mode selection and workflow progression

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:5-23](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:5-20]()

---

## Code-Level Workflow Architecture

```mermaid
flowchart TB
    subgraph "Input Processing"
        MarkerData["Marker Data<br/>DataFrame or CSV"]
        PreProcess["process_markers_for_batch()<br/>tools_function.py"]
        MarkerData --> PreProcess
    end
    
    subgraph "Mode 1: Single Cluster"
        SingleFunc["runCASSIA()<br/>main_function_code.py"]
        CoreAnnotation1["Annotation Agent<br/>tools_function.py"]
        CoreValidation1["Validation Agent<br/>validator_v1/v0"]
        CoreFormat1["Formatting Agent<br/>formatting_wrapper()"]
        
        SingleFunc --> CoreAnnotation1
        CoreAnnotation1 --> CoreValidation1
        CoreValidation1 --> CoreFormat1
    end
    
    subgraph "Mode 2: Batch Processing"
        BatchFunc["runCASSIA_batch()<br/>main_function_code.py"]
        ThreadPool["ThreadPoolExecutor<br/>max_workers threads"]
        BatchProgress["BatchProgressTracker"]
        WriteSummary["write_summary_csv()"]
        WriteConvo["write_conversations_json()"]
        GenReport["generate_html_report()"]
        
        BatchFunc --> ThreadPool
        ThreadPool --> CoreAnnotation1
        ThreadPool --> BatchProgress
        CoreFormat1 --> WriteSummary
        CoreFormat1 --> WriteConvo
        WriteConvo --> GenReport
    end
    
    subgraph "Mode 3: Pipeline"
        PipelineFunc["runCASSIA_pipeline()<br/>main_function_code.py"]
        Stage1["Stage 1:<br/>runCASSIA_batch()"]
        Stage2["Stage 2:<br/>runCASSIA_score_batch()"]
        ScoreCheck{"score < threshold?"}
        Stage3["Stage 3:<br/>runCASSIA_annotationboost()"]
        Stage4["Stage 4:<br/>merge_annotations()"]
        OrgOutput["organize_pipeline_output()"]
        
        PipelineFunc --> Stage1
        Stage1 --> Stage2
        Stage2 --> ScoreCheck
        ScoreCheck -->|"Yes"| Stage3
        ScoreCheck -->|"No"| Stage4
        Stage3 --> Stage4
        Stage4 --> OrgOutput
    end
    
    PreProcess --> SingleFunc
    PreProcess --> BatchFunc
    PreProcess --> PipelineFunc
    
    subgraph "LLM Integration"
        LLMCall["call_llm()<br/>llm_utils.py"]
        ModelSettings["ModelSettings<br/>model_settings.py"]
    end
    
    CoreAnnotation1 --> LLMCall
    LLMCall --> ModelSettings
    
    subgraph "Output Files"
        CSVOut["*_summary.csv<br/>*_scored.csv<br/>*_merged.csv<br/>*_FINAL_RESULTS.csv"]
        JSONOut["*_conversations.json"]
        HTMLOut["*_report.html"]
    end
    
    GenReport --> CSVOut
    GenReport --> JSONOut
    GenReport --> HTMLOut
    OrgOutput --> CSVOut
    OrgOutput --> JSONOut
    OrgOutput --> HTMLOut
```

**Diagram:** Function-level workflow showing how the three modes map to code implementations

**Sources:** [CASSIA_python/main_function_code.py](), [CASSIA_python/tools_function.py](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:90-155](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:64-96]()

---

## Mode 1: Single Cluster Analysis

The `runCASSIA()` function provides direct access to CASSIA's core annotation logic for a single cluster. This mode is useful for:

- Testing CASSIA on example data
- Exploring annotation behavior with different parameters
- Analyzing a specific cluster of interest in detail
- Integrating CASSIA into custom workflows

**Function Signature:**
```python
runCASSIA(
    model,
    temperature,
    marker_list,
    tissue,
    species,
    additional_info=None,
    provider="openrouter",
    validator_involvement="v1",
    reasoning=None
)
```

**Returns:** `(result_dict, conversation_history, _)`

The function executes the core three-agent workflow:
1. Annotation Agent - generates cell type predictions
2. Validation Agent - checks consistency and refines if needed
3. Formatting Agent - structures output as JSON

For detailed parameters and examples, see [Single Cluster Analysis](#7.1).

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:1-71](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md:1-96]()

---

## Mode 2: Batch Processing

The `runCASSIA_batch()` function extends single cluster analysis to process multiple clusters in parallel. This is the recommended mode for annotating complete datasets when you want control over the quality assessment and refinement process.

**Function Signature:**
```python
runCASSIA_batch(
    marker,
    output_name,
    model,
    tissue,
    species,
    provider,
    max_workers=4,
    n_genes=50,
    ranking_method="avg_log2FC",
    validator_involvement="v1",
    additional_info=None,
    temperature=0,
    reasoning=None
)
```

**Key Features:**
- Parallel processing using `ThreadPoolExecutor` with configurable `max_workers`
- Progress tracking via `BatchProgressTracker` 
- Automatic marker gene selection and ranking
- Generates three output files: `*_summary.csv`, `*_conversations.json`, `*_report.html`

**Workflow:**
1. Input validation and marker processing via `process_markers_for_batch()`
2. Parallel execution of `runCASSIA()` for each cluster
3. Result aggregation and file generation
4. HTML report creation for interactive review

After batch processing, you can manually:
- Review quality using the HTML report
- Run `runCASSIA_score_batch()` to quantify quality (see [Quality Scoring Agent](#8.3))
- Apply `runCASSIA_annotationboost()` to low-quality clusters (see [Annotation Boost Agent](#8.4))
- Use `merge_annotations()` for hierarchical grouping (see [Merging Agent](#8.7))

For detailed parameters and examples, see [Batch Processing](#7.2).

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:1-156](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:1-173]()

---

## Mode 3: Pipeline Mode (Fast Mode)

The `runCASSIA_pipeline()` function provides a fully automated analysis workflow that combines annotation, quality scoring, refinement, and merging in a single function call. This is the recommended mode for production analyses and when you want automated quality control.

**Function Signature:**
```python
runCASSIA_pipeline(
    output_file_name,
    tissue,
    species,
    marker,
    max_workers=6,
    score_threshold=75,
    merge_annotations=True,
    annotation_model="anthropic/claude-sonnet-4.5",
    score_model="openai/gpt-5.1",
    annotationboost_model="anthropic/claude-sonnet-4.5",
    merge_model="google/gemini-2.5-flash",
    overall_provider="openrouter",
    validator_involvement="v1",
    additional_info=None
)
```

**Four-Stage Automated Workflow:**

| Stage | Function | Purpose | Output |
|-------|----------|---------|--------|
| 1. Annotation | `runCASSIA_batch()` | Annotate all clusters in parallel | `*_summary.csv`, `*_conversations.json` |
| 2. Scoring | `runCASSIA_score_batch()` | Evaluate annotation quality (0-100 scale) | `*_scored.csv` |
| 3. Boost | `runCASSIA_annotationboost()` | Refine clusters below threshold | Per-cluster boost folders |
| 4. Merging | `merge_annotations()` | Group into hierarchical categories | `*_merged.csv` |

**Pipeline Output Structure:**
```
CASSIA_Pipeline_{tissue}_{species}_{timestamp}/
├── 01_annotation_report/
│   └── {name}_report.html
├── 02_annotation_boost/
│   └── {cluster}/
│       └── {name}_{cluster}_boosted_report.html
└── 03_csv_files/
    ├── {name}_summary.csv
    ├── {name}_conversations.json
    ├── {name}_scored.csv
    ├── {name}_merged.csv
    └── {name}_FINAL_RESULTS.csv  # Main output
```

**Quality Control Logic:**
- Annotations scoring ≥ `score_threshold` (default: 75) proceed directly to merging
- Annotations scoring < `score_threshold` trigger `runCASSIA_annotationboost()`
- Boost uses iterative refinement with gene-checking to improve low-quality annotations
- Final results combine original high-quality annotations with boosted annotations

**Model Selection Strategy:**
- Each stage can use a different model optimized for its task
- `overall_provider` sets default provider for all stages
- Individual model parameters override `overall_provider`
- Reasoning parameters can be set globally (`overall_reasoning`) or per-stage

For detailed parameters and examples, see [Pipeline Mode (Fast Mode)](#7.3).

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:1-106](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:1-119](), [CASSIA_python/README.md:35-51]()

---

## Input Data Compatibility

All three analysis modes accept the same input data formats:

**Supported Formats:**

1. **Seurat FindAllMarkers output** - Standard R workflow output
   - Required columns: `p_val`, `avg_log2FC`, `pct.1`, `pct.2`, `p_val_adj`, `cluster`, `gene`

2. **Scanpy rank_genes_groups output** - Standard Python workflow output  
   - Required columns: `group`, `names`, `scores`, `pvals`, `pvals_adj`, `logfoldchanges`

3. **Simplified format** - Two-column format
   - Required columns: `cluster`, `marker_genes` (comma-separated)

**Automatic Processing:**
- Column name detection via pattern matching
- Gene ID conversion (Ensembl/Entrez → gene symbols)
- Marker filtering (p_val_adj < 0.05, avg_log2FC > 0.25, pct > 0.1)
- Ranking by `ranking_method` parameter
- Selection of top N genes per cluster

The input processing logic is implemented in [CASSIA_python/tools_function.py]() via `process_markers_for_batch()`.

For detailed format specifications, see [Input Data Formats](#10.1).

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:28-89](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:28-84]()

---

## Output File Patterns

All analysis modes generate consistent output file patterns:

| File Pattern | Description | Generated By |
|--------------|-------------|--------------|
| `*_summary.csv` | Annotation results with cell types and markers | All modes |
| `*_conversations.json` | Complete LLM conversation history | All modes |
| `*_report.html` | Interactive HTML report with tooltips | Batch, Pipeline |
| `*_scored.csv` | Results with quality scores (0-100) | Pipeline, or manual scoring |
| `*_merged.csv` | Hierarchical cell type groupings | Pipeline with `merge_annotations=True` |
| `*_FINAL_RESULTS.csv` | Combined final output | Pipeline only |

**CSV Structure:**
- `Cluster` - Cluster identifier
- `Predicted General Cell Type` - Broad category
- `Predicted Detailed Cell Type` - Specific cell type
- `Possible Mixed Cell Types` - Alternative interpretations
- `Marker List` - Genes used for annotation
- `Iterations` - Number of validation refinements
- `Model`, `Provider`, `Tissue`, `Species` - Metadata
- `Score` - Quality score (if scored)
- `Broad`/`Detailed`/`Very Detailed` - Merged categories (if merged)

**HTML Report Features:**
- Interactive cluster navigation
- Conversation history tooltips on hover
- Marker gene display
- Quality score visualization (if available)
- Export functionality

For detailed output specifications, see [Output Files](#10.3) and [HTML Reports](#11.1).

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:147-156](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:64-96]()

---

## Workflow Selection Guidelines

**Choose Single Cluster Analysis (`runCASSIA()`) when:**
- Testing CASSIA for the first time
- Exploring parameter effects on annotation quality
- You have only one cluster to annotate
- Building a custom workflow with programmatic control
- Debugging annotation issues for specific clusters

**Choose Batch Processing (`runCASSIA_batch()`) when:**
- Annotating a complete dataset with multiple clusters
- You want manual control over quality assessment
- You need to review annotations before refinement
- Computational resources are limited (can control parallelism)
- You want to selectively apply boost/merging to specific clusters

**Choose Pipeline Mode (`runCASSIA_pipeline()`) when:**
- You want a fully automated end-to-end workflow
- Consistent quality assurance across all clusters is required
- Processing large datasets in production
- You want organized output with all intermediate results
- Time efficiency is important (one-command analysis)

**Hybrid Workflows:**
You can combine modes for custom workflows:
```python
# Example: Batch annotation + selective boost
results = runCASSIA_batch(marker, "analysis", model, tissue, species, provider)

# Review HTML report manually, identify clusters 3, 7, 10 as low quality

# Apply boost only to specific clusters
for cluster_id in [3, 7, 10]:
    runCASSIA_annotationboost(
        cluster_identifier=cluster_id,
        input_csv="analysis_summary.csv",
        json_file="analysis_conversations.json"
    )

# Merge all results
merge_annotations("analysis_summary.csv", model, provider)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:97-106](), [CASSIA_python/README.md:35-53]()

---

## Performance Considerations

**Parallelization:**
- Both `runCASSIA_batch()` and `runCASSIA_pipeline()` use `ThreadPoolExecutor`
- `max_workers` parameter controls parallel threads
- Recommended: 75% of available CPU cores
- Example: 6 workers for 8-core machine, 4 workers for 6-core machine
- LLM API calls are I/O-bound, so thread-based parallelism is efficient

**Execution Time Factors:**
- Number of clusters
- LLM model selection (GPT-5 > Claude > Gemini in speed)
- Validation level (`v0` vs `v1`)
- Reasoning parameter (if used)
- Network latency to LLM provider
- Whether annotation boost is triggered

**Optimization Strategies:**
- Use `google/gemini-2.5-flash` for preliminary analysis (faster, lower cost)
- Set `validator_involvement="v1"` for moderate validation (default)
- Adjust `score_threshold` in pipeline mode to balance quality vs throughput
- Process large datasets in batches by filtering input markers

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:105-120](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:97-102]()

---

## Cross-Language Consistency

All three analysis modes are available in both Python and R with identical functionality:

| Python | R | Behavior |
|--------|---|----------|
| `CASSIA.runCASSIA()` | `runCASSIA()` | Identical annotation logic |
| `CASSIA.runCASSIA_batch()` | `runCASSIA_batch()` | Same parallel processing |
| `CASSIA.runCASSIA_pipeline()` | `runCASSIA_pipeline()` | Same four-stage workflow |

**R-Python Bridge:**
- R package uses `reticulate` to call Python functions
- Python code bundled in [inst/python/CASSIA]()
- Automatic data frame conversion between R and Python
- Shared configuration and model settings

**R-Specific Integration:**
- Direct Seurat object integration via `add_cassia_to_seurat()`
- Automatic handling of FindAllMarkers output format
- Native R data structures in/out

See [R Package](#5) and [R-Python Bridge Architecture](#5.1) for implementation details.

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:153-173](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/fast-mode.md:97-108]()

---