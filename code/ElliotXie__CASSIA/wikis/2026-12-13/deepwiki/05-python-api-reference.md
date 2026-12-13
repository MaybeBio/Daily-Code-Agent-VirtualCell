# Python API Reference

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/R/data.R](CASSIA_R/R/data.R)
- [CASSIA_R/R/model_settings.R](CASSIA_R/R/model_settings.R)
- [CASSIA_R/inst/python/CASSIA/__init__.py](CASSIA_R/inst/python/CASSIA/__init__.py)
- [CASSIA_python/CASSIA.egg-info/PKG-INFO](CASSIA_python/CASSIA.egg-info/PKG-INFO)
- [CASSIA_python/CASSIA.egg-info/SOURCES.txt](CASSIA_python/CASSIA.egg-info/SOURCES.txt)
- [CASSIA_python/CASSIA.egg-info/requires.txt](CASSIA_python/CASSIA.egg-info/requires.txt)
- [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py)
- [CASSIA_python/setup.py](CASSIA_python/setup.py)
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



This page provides a comprehensive reference for all public functions in the CASSIA Python package. For information about package structure and internal organization, see [Python Package Structure](#4.1). For workflow-specific guides and usage patterns, see [Analysis Workflows](#7) and [Multi-Agent Framework](#8).

## Installation and Import

```python
pip install CASSIA

import CASSIA
```

All public functions are accessible directly from the `CASSIA` namespace as shown in [CASSIA_python/CASSIA/__init__.py:1-347]().

---

## Function Categories Overview

```mermaid
graph TB
    subgraph "Core Analysis"
        runCASSIA["runCASSIA()"]
        runCASSIA_batch["runCASSIA_batch()"]
        runCASSIA_pipeline["runCASSIA_pipeline()"]
    end
    
    subgraph "Agent Functions"
        runCASSIA_score_batch["runCASSIA_score_batch()"]
        runCASSIA_annotationboost["runCASSIA_annotationboost()"]
        runCASSIA_n_times["runCASSIA_n_times()"]
        runCASSIA_subclusters["runCASSIA_subclusters()"]
        merge_annotations["merge_annotations()"]
    end
    
    subgraph "Data Management"
        loadmarker["loadmarker()"]
        list_available_markers["list_available_markers()"]
        convert_gene_ids["convert_gene_ids()"]
        add_cassia_to_anndata["add_cassia_to_anndata()"]
    end
    
    subgraph "Configuration"
        set_api_key["set_api_key()"]
        ModelSettings["ModelSettings"]
        resolve_model_name["resolve_model_name()"]
        validate_api_keys["validate_api_keys()"]
    end
    
    subgraph "Reporting"
        generate_html_report["generate_html_report()"]
        generate_batch_html_report_from_data["generate_batch_html_report_from_data()"]
        generate_uq_html_report["generate_uq_html_report()"]
    end
    
    subgraph "Utilities"
        call_llm["call_llm()"]
        BatchProgressTracker["BatchProgressTracker"]
        validate_marker_list["validate_marker_list()"]
    end
    
    runCASSIA_batch --> runCASSIA
    runCASSIA_pipeline --> runCASSIA_batch
    runCASSIA_pipeline --> runCASSIA_score_batch
    runCASSIA_pipeline --> runCASSIA_annotationboost
    runCASSIA --> call_llm
    runCASSIA_annotationboost --> call_llm
    loadmarker --> runCASSIA_batch
    set_api_key --> call_llm
    ModelSettings --> resolve_model_name
    validate_api_keys --> call_llm
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:23-290]()

---

## Core Analysis Functions

### Single Cluster Analysis

| Function | Signature | Purpose |
|----------|-----------|---------|
| `runCASSIA` | `runCASSIA(model, marker_list, tissue, species, provider, temperature=0, additional_info=None, validator_involvement="v1", reasoning=None, max_retries=1)` | Annotate a single cluster of marker genes |

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model` | str | required | LLM model identifier (e.g., `"anthropic/claude-sonnet-4.5"`) |
| `marker_list` | List[str] | required | List of marker gene symbols for the cluster |
| `tissue` | str | required | Tissue type (e.g., `"brain"`, `"blood"`) |
| `species` | str | required | Species (e.g., `"human"`, `"mouse"`) |
| `provider` | str | required | API provider: `"openrouter"`, `"openai"`, `"anthropic"`, or custom base URL |
| `temperature` | float | 0 | Output randomness (0-1). Keep at 0 for reproducibility |
| `additional_info` | str/None | None | Optional experimental context |
| `validator_involvement` | str | `"v1"` | Validation level: `"v1"` (moderate) or `"v0"` (strict) |
| `reasoning` | str/dict/None | None | Reasoning effort for GPT-5 models: `"low"`, `"medium"`, `"high"`, or `{"effort": "high"}` |
| `max_retries` | int | 1 | Maximum API retry attempts |

**Returns:** `Tuple[Dict, List[Dict], Any]`
- `result`: Dictionary with `main_cell_type` and `sub_cell_types`
- `conversation_history`: Complete LLM conversation log
- `formatted_output`: Formatted annotation result

**Example:**
```python
result, history, _ = CASSIA.runCASSIA(
    model="anthropic/claude-sonnet-4.5",
    marker_list=["CD3D", "CD3E", "CD2", "TRAC"],
    tissue="blood",
    species="human",
    provider="openrouter"
)
print(result['main_cell_type'])
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:25-27](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:14-45]()

---

### Batch Processing

| Function | Signature | Purpose |
|----------|-----------|---------|
| `runCASSIA_batch` | `runCASSIA_batch(marker, output_name, model, tissue, species, provider, max_workers=4, n_genes=50, additional_info=None, temperature=0, validator_involvement="v1", reasoning=None, ranking_method="avg_log2FC", ascending=None, celltype_column=None, gene_column_name=None, max_retries=1, auto_convert_ids=True)` | Process multiple clusters in parallel |

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `marker` | DataFrame/str | required | Marker data (DataFrame, CSV path, or filepath) |
| `output_name` | str | required | Base name for output files |
| `model` | str | required | LLM model identifier |
| `tissue` | str | required | Tissue type |
| `species` | str | required | Species |
| `provider` | str | required | API provider |
| `max_workers` | int | 4 | Number of parallel threads (~75% of CPU cores recommended) |
| `n_genes` | int | 50 | Top N marker genes per cluster |
| `additional_info` | str/None | None | Optional experimental context |
| `temperature` | float | 0 | Output randomness (0-1) |
| `validator_involvement` | str | `"v1"` | Validation level |
| `reasoning` | str/dict/None | None | Reasoning effort for GPT-5 models |
| `ranking_method` | str | `"avg_log2FC"` | Gene ranking method: `"avg_log2FC"`, `"p_val_adj"`, `"pct_diff"`, `"Score"` |
| `ascending` | bool/None | None | Sort direction (auto-determined by method if None) |
| `celltype_column` | str/None | None | Column name for cluster IDs |
| `gene_column_name` | str/None | None | Column name for gene symbols |
| `max_retries` | int | 1 | Maximum API retry attempts |
| `auto_convert_ids` | bool | True | Automatically convert Ensembl/Entrez IDs to gene symbols |

**Returns:** None (writes files to disk)

**Output Files:**
- `{output_name}_summary.csv`: Annotation results with cell types and markers
- `{output_name}_conversations.json`: Complete conversation history
- `{output_name}_report.html`: Interactive HTML report

**Example:**
```python
CASSIA.runCASSIA_batch(
    marker=marker_df,
    output_name="my_annotation",
    model="anthropic/claude-sonnet-4.5",
    tissue="brain",
    species="human",
    provider="openrouter",
    max_workers=6
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:25-34](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:13-156]()

---

### Pipeline Mode (Fast Mode)

| Function | Signature | Purpose |
|----------|-----------|---------|
| `runCASSIA_pipeline` | `runCASSIA_pipeline(output_file_name, tissue, species, marker, max_workers=6, overall_provider="openrouter", score_threshold=75, additional_info=None, validator_involvement="v1", merge_annotations=True, annotation_model=None, score_model=None, annotationboost_model=None, merge_model=None, annotation_provider=None, score_provider=None, annotationboost_provider=None, merge_provider=None, overall_reasoning=None, annotation_reasoning=None, score_reasoning=None, annotationboost_reasoning=None, merge_reasoning=None, ...)` | Complete pipeline with annotation, scoring, boost, and merging |

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `output_file_name` | str | required | Base name for output folder |
| `tissue` | str | required | Tissue type |
| `species` | str | required | Species |
| `marker` | DataFrame/str | required | Marker gene data |
| `max_workers` | int | 6 | Parallel threads |
| `overall_provider` | str | `"openrouter"` | Default provider for all stages |
| `score_threshold` | int | 75 | Minimum score to skip annotation boost (0-100) |
| `additional_info` | str/None | None | Experimental context |
| `validator_involvement` | str | `"v1"` | Validation level |
| `merge_annotations` | bool | True | Enable merging into broader categories |
| `annotation_model` | str/None | `"anthropic/claude-sonnet-4.5"` | Model for annotation stage |
| `score_model` | str/None | `"openai/gpt-5.1"` | Model for scoring stage |
| `annotationboost_model` | str/None | `"anthropic/claude-sonnet-4.5"` | Model for boost stage |
| `merge_model` | str/None | `"google/gemini-2.5-flash"` | Model for merging stage |
| `annotation_provider` | str/None | inherits `overall_provider` | Provider for annotation |
| `score_provider` | str/None | inherits `overall_provider` | Provider for scoring |
| `annotationboost_provider` | str/None | inherits `overall_provider` | Provider for boost |
| `merge_provider` | str/None | inherits `overall_provider` | Provider for merging |
| `overall_reasoning` | str/None | None | Default reasoning level for all stages |
| `annotation_reasoning` | str/None | None | Override reasoning for annotation |
| `score_reasoning` | str/None | None | Override reasoning for scoring |
| `annotationboost_reasoning` | str/None | None | Override reasoning for boost |
| `merge_reasoning` | str/None | None | Override reasoning for merging |

**Returns:** None (creates timestamped output folder)

**Output Structure:**
```
CASSIA_Pipeline_{tissue}_{species}_{timestamp}/
├── 01_annotation_report/
│   └── {name}_report.html
├── 02_annotation_boost/
│   └── {cluster_name}/
│       └── {name}_{cluster}_boosted_report.html
└── 03_csv_files/
    ├── {name}_summary.csv
    ├── {name}_conversations.json
    ├── {name}_scored.csv
    ├── {name}_merged.csv
    └── {name}_FINAL_RESULTS.csv
```

**Example:**
```python
CASSIA.runCASSIA_pipeline(
    output_file_name="my_analysis",
    tissue="brain",
    species="human",
    marker=marker_data,
    max_workers=4,
    score_threshold=75
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:164-169](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:1-106]()

---

## Agent Functions

### Quality Scoring Agent

| Function | Signature | Purpose |
|----------|-----------|---------|
| `runCASSIA_score_batch` | `runCASSIA_score_batch(input_file, model, provider, output_file=None, conversations_json_path=None, max_workers=4, generate_report=True, reasoning=None)` | Evaluate annotation quality with 0-100 scores |

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `input_file` | str | required | Path to `_summary.csv` from `runCASSIA_batch` |
| `model` | str | required | LLM model for scoring (recommend `"openai/gpt-5.1"`) |
| `provider` | str | required | API provider |
| `output_file` | str/None | auto-generated | Output path (defaults to `{input}_scored.csv`) |
| `conversations_json_path` | str/None | auto-detected | Path to `_conversations.json` (auto-detected from input file name) |
| `max_workers` | int | 4 | Parallel threads |
| `generate_report` | bool | True | Generate HTML report |
| `reasoning` | str/dict/None | None | Reasoning effort for GPT-5 models |

**Returns:** None (writes scored CSV and optional HTML report)

**Output Files:**
- `{output_file}`: CSV with quality scores and reasoning
- `{output_file}_report.html`: Interactive report (if `generate_report=True`)

**Score Interpretation:**

| Score Range | Confidence | Action |
|-------------|------------|--------|
| 90-100 | High | Strong evidence, reliable annotation |
| 76-89 | Good | Adequate evidence, generally trustworthy |
| <75 | Low | Run through Annotation Boost Agent |

**Example:**
```python
CASSIA.runCASSIA_score_batch(
    input_file="my_annotation_summary.csv",
    model="openai/gpt-5.1",
    provider="openrouter",
    output_file="my_annotation_scored.csv"
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:108-115](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md:13-86]()

---

### Annotation Boost Agent

| Function | Signature | Purpose |
|----------|-----------|---------|
| `runCASSIA_annotationboost` | `runCASSIA_annotationboost(model, provider, marker_list, tissue, species, initial_annotation_history, max_iterations=5, temperature=0, reasoning=None, search_strategy="breadth", additional_info=None)` | Iteratively refine low-quality annotations |

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model` | str | required | LLM model identifier |
| `provider` | str | required | API provider |
| `marker_list` | List[str] | required | List of marker genes |
| `tissue` | str | required | Tissue type |
| `species` | str | required | Species |
| `initial_annotation_history` | List[Dict] | required | Conversation history from initial annotation |
| `max_iterations` | int | 5 | Maximum refinement iterations |
| `temperature` | float | 0 | Output randomness |
| `reasoning` | str/dict/None | None | Reasoning effort |
| `search_strategy` | str | `"breadth"` | Search strategy: `"breadth"` (explore multiple hypotheses) or `"depth"` (focus on single path) |
| `additional_info` | str/None | None | Experimental context |

**Returns:** `Tuple[Dict, List[Dict]]`
- `result`: Refined annotation with `main_cell_type` and `sub_cell_types`
- `full_conversation`: Complete conversation including boost iterations

**Example:**
```python
refined_result, full_history = CASSIA.runCASSIA_annotationboost(
    model="anthropic/claude-sonnet-4.5",
    provider="openrouter",
    marker_list=marker_genes,
    tissue="brain",
    species="human",
    initial_annotation_history=initial_history,
    max_iterations=5,
    search_strategy="breadth"
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:175-179](), [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:1-500]()

---

### Uncertainty Quantification Agent

| Function | Signature | Purpose |
|----------|-----------|---------|
| `runCASSIA_n_times` | `runCASSIA_n_times(model, marker_list, tissue, species, provider, n=3, temperature=0.7, additional_info=None, validator_involvement="v1", reasoning=None)` | Run annotation multiple times to assess consistency |
| `runCASSIA_batch_n_times` | `runCASSIA_batch_n_times(marker, output_name, model, tissue, species, provider, n=3, max_workers=4, temperature=0.7, ...)` | Batch version with uncertainty quantification |

**Parameters (runCASSIA_n_times):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model` | str | required | LLM model identifier |
| `marker_list` | List[str] | required | Marker genes |
| `tissue` | str | required | Tissue type |
| `species` | str | required | Species |
| `provider` | str | required | API provider |
| `n` | int | 3 | Number of independent runs |
| `temperature` | float | 0.7 | Output randomness (higher for variation) |
| `additional_info` | str/None | None | Experimental context |
| `validator_involvement` | str | `"v1"` | Validation level |
| `reasoning` | str/dict/None | None | Reasoning effort |

**Returns:** `List[Tuple[Dict, List[Dict], Any]]`
- List of `n` results, each containing `(result, conversation_history, formatted_output)`

**Example:**
```python
results = CASSIA.runCASSIA_n_times(
    model="anthropic/claude-sonnet-4.5",
    marker_list=markers,
    tissue="brain",
    species="human",
    provider="openrouter",
    n=5,
    temperature=0.7
)

# Analyze consistency
cell_types = [r[0]['main_cell_type'] for r in results]
print(f"Predictions: {cell_types}")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:200-205](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:1-400]()

---

### Subclustering Agent

| Function | Signature | Purpose |
|----------|-----------|---------|
| `runCASSIA_subclusters` | `runCASSIA_subclusters(model, provider, marker_list, tissue, species, major_cluster_annotation, temperature=0, reasoning=None, additional_info=None)` | Analyze sub-populations within a major cluster |
| `runCASSIA_n_subcluster` | `runCASSIA_n_subcluster(model, provider, marker_list, tissue, species, major_cluster_annotation, n=3, temperature=0.7, ...)` | Subclustering with uncertainty quantification |

**Parameters (runCASSIA_subclusters):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model` | str | required | LLM model identifier |
| `provider` | str | required | API provider |
| `marker_list` | List[str] | required | Marker genes for subcluster |
| `tissue` | str | required | Tissue type |
| `species` | str | required | Species |
| `major_cluster_annotation` | str | required | Parent cluster cell type |
| `temperature` | float | 0 | Output randomness |
| `reasoning` | str/dict/None | None | Reasoning effort |
| `additional_info` | str/None | None | Experimental context |

**Returns:** `Tuple[Dict, List[Dict]]`
- `result`: Subcluster annotation with `main_cell_type` and `sub_cell_types`
- `conversation_history`: Complete conversation log

**Example:**
```python
subcluster_result, history = CASSIA.runCASSIA_subclusters(
    model="anthropic/claude-sonnet-4.5",
    provider="openrouter",
    marker_list=subcluster_markers,
    tissue="brain",
    species="human",
    major_cluster_annotation="T cells"
)
print(f"Subcluster type: {subcluster_result['main_cell_type']}")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:215-220](), [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:1-300]()

---

### Merging Agent

| Function | Signature | Purpose |
|----------|-----------|---------|
| `merge_annotations` | `merge_annotations(annotation_results, model, provider, granularity="broad", tissue=None, species=None, reasoning=None)` | Group cell types into hierarchical categories |
| `merge_annotations_all` | `merge_annotations_all(annotation_results, model, provider, tissue=None, species=None, reasoning=None)` | Generate all three granularity levels |

**Parameters (merge_annotations):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `annotation_results` | List[Dict] | required | List of annotation results to merge |
| `model` | str | required | LLM model identifier |
| `provider` | str | required | API provider |
| `granularity` | str | `"broad"` | Merging level: `"broad"`, `"detailed"`, or `"very_detailed"` |
| `tissue` | str/None | None | Tissue type (optional context) |
| `species` | str/None | None | Species (optional context) |
| `reasoning` | str/dict/None | None | Reasoning effort |

**Returns:** `Dict`
- Dictionary mapping original cell types to merged categories

**Granularity Levels:**

| Level | Description | Example |
|-------|-------------|---------|
| `"broad"` | General categories | "Immune cells", "Epithelial cells" |
| `"detailed"` | Intermediate groups | "T cells", "B cells", "Myeloid cells" |
| `"very_detailed"` | Specific subtypes | "CD4+ T cells", "CD8+ T cells" |

**Example:**
```python
merged = CASSIA.merge_annotations(
    annotation_results=results_list,
    model="google/gemini-2.5-flash",
    provider="openrouter",
    granularity="broad",
    tissue="brain",
    species="human"
)

# Get all three levels
all_levels = CASSIA.merge_annotations_all(
    annotation_results=results_list,
    model="google/gemini-2.5-flash",
    provider="openrouter"
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:189-191](), [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:1-350]()

---

## API Configuration Functions

### API Key Management

| Function | Signature | Purpose |
|----------|-----------|---------|
| `set_api_key` | `set_api_key(api_key, provider="openrouter")` | Set API key for a provider |
| `set_openai_api_key` | `set_openai_api_key(api_key)` | Set OpenAI API key |
| `set_anthropic_api_key` | `set_anthropic_api_key(api_key)` | Set Anthropic API key |
| `set_openrouter_api_key` | `set_openrouter_api_key(api_key)` | Set OpenRouter API key |

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `api_key` | str | API key string |
| `provider` | str | Provider name: `"openrouter"`, `"openai"`, `"anthropic"` |

**Returns:** None (sets environment variable)

**Example:**
```python
# Option 1: Generic function
CASSIA.set_api_key("sk-or-...", provider="openrouter")

# Option 2: Provider-specific functions
CASSIA.set_openai_api_key("sk-...")
CASSIA.set_anthropic_api_key("sk-ant-...")
CASSIA.set_openrouter_api_key("sk-or-...")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:30-34](), [CASSIA_python/CASSIA/engine/tools_function.py:1-200]()

---

### API Key Validation

| Function | Signature | Purpose |
|----------|-----------|---------|
| `validate_api_keys` | `validate_api_keys(provider)` | Check if API keys are valid |
| `clear_validation_cache` | `clear_validation_cache()` | Clear cached validation results |

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `provider` | str | Provider to validate: `"openrouter"`, `"openai"`, `"anthropic"` |

**Returns (validate_api_keys):** `Tuple[bool, str]`
- `is_valid`: Boolean indicating if key is valid
- `message`: Success or error message

**Example:**
```python
is_valid, message = CASSIA.validate_api_keys("openrouter")
if not is_valid:
    print(f"API key error: {message}")
    
# Clear cache after updating keys
CASSIA.clear_validation_cache()
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:52](), [CASSIA_python/CASSIA/core/api_validation.py:1-200]()

---

## Model Configuration Functions

### Model Settings System

```mermaid
graph LR
    User["User Input"]
    resolve_model_name["resolve_model_name()"]
    ModelSettings["ModelSettings class"]
    model_settings_json["model_settings.json"]
    
    User -->|"'gpt' or 'claude'"| resolve_model_name
    resolve_model_name --> ModelSettings
    ModelSettings --> model_settings_json
    resolve_model_name -->|"Actual model ID + provider"| Output["('openai/gpt-5.1', 'openrouter')"]
    
    get_recommended_model["get_recommended_model()"]
    get_available_aliases["get_available_aliases()"]
    print_available_models["print_available_models()"]
    
    User --> get_recommended_model
    User --> get_available_aliases
    User --> print_available_models
    
    get_recommended_model --> ModelSettings
    get_available_aliases --> ModelSettings
    print_available_models --> ModelSettings
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:57-64]()

---

### Model Resolution and Aliases

| Function | Signature | Purpose |
|----------|-----------|---------|
| `resolve_model_name` | `resolve_model_name(model_name, provider=None)` | Resolve aliases and shortcuts to actual model names |
| `get_recommended_model` | `get_recommended_model(use_case=None, provider=None)` | Get recommended model for use case |
| `get_available_aliases` | `get_available_aliases()` | List all available model aliases |
| `print_available_models` | `print_available_models()` | Display all available models |
| `print_available_aliases` | `print_available_aliases()` | Display all model aliases |

**Parameters (resolve_model_name):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model_name` | str | required | Model name or alias (e.g., `"gpt"`, `"claude"`, `"gemini"`) |
| `provider` | str/None | None | Provider hint (auto-detected if None) |

**Returns:** `Tuple[str, str]`
- `resolved_model`: Actual model identifier
- `provider`: Provider name

**Supported Aliases:**

| Alias | Resolves To | Provider |
|-------|-------------|----------|
| `"gpt"` | `"openai/gpt-5.1"` | `"openrouter"` |
| `"claude"` | `"anthropic/claude-sonnet-4.5"` | `"openrouter"` |
| `"gemini"` | `"google/gemini-2.5-flash"` | `"openrouter"` |
| `"sonnet"` | `"anthropic/claude-3.5-sonnet"` | `"openrouter"` |
| `"best"` | Highest quality model | varies |
| `"balanced"` | Quality/cost balance | varies |
| `"fast"` | Speed-optimized | varies |

**Example:**
```python
# Resolve alias
model, provider = CASSIA.resolve_model_name("gpt")
print(f"{model} via {provider}")  # "openai/gpt-5.1 via openrouter"

# Get recommended model for use case
model, provider = CASSIA.get_recommended_model(use_case="annotation")

# List available aliases
aliases = CASSIA.get_available_aliases()
print(aliases)

# Print all models
CASSIA.print_available_models()
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:57-64](), [CASSIA_python/CASSIA/core/model_settings.py:1-500]()

---

### ModelSettings Class

| Class | Purpose |
|-------|---------|
| `ModelSettings` | Configuration class for managing model settings and defaults |

**Key Methods:**

| Method | Description |
|--------|-------------|
| `get_agent_default(agent_name)` | Get default model and temperature for specific agent |
| `get_pipeline_defaults()` | Get default models for all pipeline stages |
| `resolve_tier(tier_name)` | Resolve tier shortcuts (`"best"`, `"balanced"`, `"fast"`) to models |

**Example:**
```python
settings = CASSIA.ModelSettings()

# Get defaults for annotation agent
agent_config = settings.get_agent_default("annotation")
print(f"Model: {agent_config['model']}, Temp: {agent_config['temperature']}")

# Get all pipeline defaults
pipeline_config = settings.get_pipeline_defaults()
print(pipeline_config['annotation_model'])
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:57](), [CASSIA_python/CASSIA/core/model_settings.py:1-500]()

---

## Data Management Functions

### Marker Data Loading

| Function | Signature | Purpose |
|----------|-----------|---------|
| `loadmarker` | `loadmarker(marker_type="unprocessed")` | Load built-in example marker data |
| `list_available_markers` | `list_available_markers()` | List all available built-in marker files |

**Parameters (loadmarker):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `marker_type` | str | `"unprocessed"` | Marker type: `"processed"`, `"unprocessed"`, `"subcluster_results"` |

**Returns:** `pandas.DataFrame`
- Marker data in appropriate format for CASSIA functions

**Available Marker Types:**

| Type | Description | Use Case |
|------|-------------|----------|
| `"unprocessed"` | Raw differential expression results | Standard batch processing |
| `"processed"` | Pre-filtered marker genes | Quick testing |
| `"subcluster_results"` | Subcluster analysis results | Testing subclustering agent |

**Example:**
```python
# Load example data
markers = CASSIA.loadmarker(marker_type="unprocessed")
print(markers.head())

# List available marker files
available = CASSIA.list_available_markers()
print(available)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:42](), [CASSIA_python/CASSIA/core/marker_utils.py:1-300]()

---

### Marker Data Utilities

| Function | Signature | Purpose |
|----------|-----------|---------|
| `split_markers` | `split_markers(marker_df, n_genes=50)` | Split marker DataFrame by cluster |
| `get_top_markers` | `get_top_markers(marker_df, cluster_id, n_genes=50, ranking_method="avg_log2FC")` | Extract top N markers for a cluster |

**Parameters (split_markers):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `marker_df` | DataFrame | required | Marker DataFrame |
| `n_genes` | int | 50 | Top N genes per cluster |

**Returns:** `Dict[str, List[str]]`
- Dictionary mapping cluster IDs to lists of marker genes

**Parameters (get_top_markers):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `marker_df` | DataFrame | required | Marker DataFrame |
| `cluster_id` | str/int | required | Cluster identifier |
| `n_genes` | int | 50 | Number of top genes |
| `ranking_method` | str | `"avg_log2FC"` | Ranking method |

**Returns:** `List[str]`
- List of top N marker gene symbols

**Example:**
```python
# Split markers by cluster
markers_dict = CASSIA.split_markers(marker_df, n_genes=50)
print(f"Cluster 0 markers: {markers_dict['0']}")

# Get top markers for specific cluster
top_genes = CASSIA.get_top_markers(
    marker_df, 
    cluster_id="0", 
    n_genes=50,
    ranking_method="avg_log2FC"
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:42](), [CASSIA_python/CASSIA/core/marker_utils.py:1-300]()

---

### Gene ID Conversion

| Function | Signature | Purpose |
|----------|-----------|---------|
| `convert_gene_ids` | `convert_gene_ids(gene_list, species="human", from_type="ensembl")` | Convert Ensembl/Entrez IDs to gene symbols |
| `convert_dataframe_gene_ids` | `convert_dataframe_gene_ids(df, gene_column, species="human", from_type="ensembl")` | Convert gene IDs in DataFrame |
| `is_mygene_available` | `is_mygene_available()` | Check if mygene package is available |

**Parameters (convert_gene_ids):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `gene_list` | List[str] | required | List of gene identifiers to convert |
| `species` | str | `"human"` | Species: `"human"`, `"mouse"`, etc. |
| `from_type` | str | `"ensembl"` | ID type: `"ensembl"`, `"entrezgene"` |

**Returns:** `Dict[str, str]`
- Mapping from input IDs to gene symbols

**Parameters (convert_dataframe_gene_ids):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `df` | DataFrame | required | DataFrame with gene IDs |
| `gene_column` | str | required | Column name containing gene IDs |
| `species` | str | `"human"` | Species |
| `from_type` | str | `"ensembl"` | ID type |

**Returns:** `pandas.DataFrame`
- DataFrame with gene symbols added/replaced

**Example:**
```python
# Convert list of IDs
ensembl_ids = ["ENSG00000223972", "ENSG00000227232"]
symbols = CASSIA.convert_gene_ids(ensembl_ids, species="human", from_type="ensembl")
print(symbols)

# Convert IDs in DataFrame
converted_df = CASSIA.convert_dataframe_gene_ids(
    df=marker_df,
    gene_column="gene",
    species="human",
    from_type="ensembl"
)

# Check if mygene is available
if CASSIA.is_mygene_available():
    print("Gene ID conversion is available")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:99-103](), [CASSIA_python/CASSIA/core/gene_id_converter.py:1-200]()

---

### AnnData Integration

| Function | Signature | Purpose |
|----------|-----------|---------|
| `add_cassia_to_anndata` | `add_cassia_to_anndata(adata, cassia_results, cluster_column="leiden")` | Add CASSIA results to AnnData object |
| `enhance_scanpy_markers` | `enhance_scanpy_markers(adata, groupby="leiden", **rank_genes_kwargs)` | Enhanced marker detection for Scanpy |

**Parameters (add_cassia_to_anndata):**

| Parameter | Type | Description |
|-----------|------|-------------|
| `adata` | AnnData | AnnData object to modify |
| `cassia_results` | DataFrame/str | CASSIA results (DataFrame or CSV path) |
| `cluster_column` | str | Column name for cluster assignments |

**Returns:** `AnnData`
- Modified AnnData object with CASSIA annotations in `.obs`

**Example:**
```python
import scanpy as sc

# Add CASSIA results to AnnData
adata = CASSIA.add_cassia_to_anndata(
    adata=adata,
    cassia_results="my_annotation_summary.csv",
    cluster_column="leiden"
)

# Access annotations
print(adata.obs['CASSIA_main_cell_type'])

# Enhanced marker detection
CASSIA.enhance_scanpy_markers(
    adata, 
    groupby="leiden",
    method="wilcoxon"
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:284-289](), [CASSIA_python/CASSIA/core/anndata_utils.py:1-300]()

---

## Validation Functions

### Input Validation

```mermaid
graph TB
    Input["User Input"]
    
    validate_runCASSIA_inputs["validate_runCASSIA_inputs()"]
    validate_runCASSIA_batch_inputs["validate_runCASSIA_batch_inputs()"]
    validate_runCASSIA_with_reference_inputs["validate_runCASSIA_with_reference_inputs()"]
    
    validate_marker_list["validate_marker_list()"]
    validate_marker_dataframe["validate_marker_dataframe()"]
    validate_temperature["validate_temperature()"]
    validate_tissue["validate_tissue()"]
    validate_species["validate_species()"]
    validate_provider["validate_provider()"]
    validate_model["validate_model()"]
    
    Input --> validate_runCASSIA_inputs
    Input --> validate_runCASSIA_batch_inputs
    Input --> validate_runCASSIA_with_reference_inputs
    
    validate_runCASSIA_inputs --> validate_marker_list
    validate_runCASSIA_batch_inputs --> validate_marker_dataframe
    validate_runCASSIA_inputs --> validate_temperature
    validate_runCASSIA_inputs --> validate_tissue
    validate_runCASSIA_inputs --> validate_species
    validate_runCASSIA_inputs --> validate_provider
    validate_runCASSIA_inputs --> validate_model
    
    validate_marker_list -->|"Raises exception"| ValidationErrors["CASSIAValidationError<br/>MarkerValidationError<br/>TemperatureValidationError<br/>etc."]
    validate_temperature -->|"Raises exception"| ValidationErrors
    validate_tissue -->|"Raises exception"| ValidationErrors
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:83-94](), [CASSIA_python/CASSIA/core/validation.py:1-400]()

---

### Individual Validators

| Function | Signature | Purpose |
|----------|-----------|---------|
| `validate_marker_list` | `validate_marker_list(marker_list)` | Validate marker gene list |
| `validate_marker_dataframe` | `validate_marker_dataframe(df)` | Validate marker DataFrame format |
| `validate_temperature` | `validate_temperature(temperature)` | Validate temperature parameter (0-1) |
| `validate_tissue` | `validate_tissue(tissue)` | Validate tissue string |
| `validate_species` | `validate_species(species)` | Validate species string |
| `validate_provider` | `validate_provider(provider)` | Validate provider name |
| `validate_model` | `validate_model(model, provider)` | Validate model identifier |

**Example:**
```python
# These are automatically called by main functions,
# but can be used directly for validation

try:
    CASSIA.validate_marker_list(["CD3D", "CD3E"])
    CASSIA.validate_temperature(0.5)
    CASSIA.validate_tissue("brain")
    CASSIA.validate_species("human")
    CASSIA.validate_provider("openrouter")
except CASSIA.CASSIAValidationError as e:
    print(f"Validation error: {e}")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:83-94](), [CASSIA_python/CASSIA/core/validation.py:1-400]()

---

### High-Level Validators

| Function | Signature | Purpose |
|----------|-----------|---------|
| `validate_runCASSIA_inputs` | `validate_runCASSIA_inputs(model, marker_list, tissue, species, provider, temperature, ...)` | Validate all inputs for `runCASSIA` |
| `validate_runCASSIA_batch_inputs` | `validate_runCASSIA_batch_inputs(marker, output_name, model, tissue, species, provider, ...)` | Validate all inputs for `runCASSIA_batch` |
| `validate_runCASSIA_with_reference_inputs` | `validate_runCASSIA_with_reference_inputs(...)` | Validate inputs for reference-augmented runs |

**Example:**
```python
# These are called automatically by main functions
# Raises appropriate exception if validation fails

CASSIA.validate_runCASSIA_inputs(
    model="anthropic/claude-sonnet-4.5",
    marker_list=["CD3D", "CD3E"],
    tissue="blood",
    species="human",
    provider="openrouter",
    temperature=0
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:91-94](), [CASSIA_python/CASSIA/core/validation.py:200-400]()

---

## Report Generation Functions

### HTML Report Generation

| Function | Signature | Purpose |
|----------|-----------|---------|
| `generate_html_report` | `generate_html_report(summary_csv, conversations_json, output_path=None)` | Generate interactive HTML report for single analysis |
| `generate_batch_html_report_from_data` | `generate_batch_html_report_from_data(summary_df, conversations_dict, output_path)` | Generate batch analysis HTML report |
| `generate_uq_html_report` | `generate_uq_html_report(results_list, output_path)` | Generate uncertainty quantification report |

**Parameters (generate_html_report):**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `summary_csv` | str | required | Path to summary CSV file |
| `conversations_json` | str | required | Path to conversations JSON file |
| `output_path` | str/None | auto-generated | Output HTML path |

**Returns:** `str`
- Path to generated HTML report

**Example:**
```python
# Generate report from batch results
report_path = CASSIA.generate_html_report(
    summary_csv="my_annotation_summary.csv",
    conversations_json="my_annotation_conversations.json",
    output_path="my_report.html"
)

# Generate batch report from data
CASSIA.generate_batch_html_report_from_data(
    summary_df=summary_dataframe,
    conversations_dict=conversations_dictionary,
    output_path="batch_report.html"
)

# Generate UQ report
CASSIA.generate_uq_html_report(
    results_list=uncertainty_results,
    output_path="uq_report.html"
)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:133-159](), [CASSIA_python/CASSIA/reports/generate_reports.py:1-500](), [CASSIA_python/CASSIA/reports/generate_batch_report.py:1-400](), [CASSIA_python/CASSIA/reports/generate_report_uncertainty.py:1-300]()

---

## LLM Interaction Functions

### Direct LLM Calling

| Function | Signature | Purpose |
|----------|-----------|---------|
| `call_llm` | `call_llm(messages, model, provider, temperature=0, reasoning=None, max_tokens=4096)` | Direct LLM API call with provider abstraction |

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `messages` | List[Dict] | required | Conversation messages in OpenAI format |
| `model` | str | required | Model identifier |
| `provider` | str | required | API provider or base URL |
| `temperature` | float | 0 | Output randomness (0-1) |
| `reasoning` | str/dict/None | None | Reasoning effort for GPT-5 models |
| `max_tokens` | int | 4096 | Maximum response tokens |

**Returns:** `str`
- LLM response text

**Message Format:**
```python
messages = [
    {"role": "system", "content": "You are a helpful assistant."},
    {"role": "user", "content": "What is the capital of France?"}
]
```

**Example:**
```python
messages = [
    {"role": "system", "content": "You are a cell type annotation expert."},
    {"role": "user", "content": "What cell type has markers CD3D, CD3E?"}
]

response = CASSIA.call_llm(
    messages=messages,
    model="anthropic/claude-sonnet-4.5",
    provider="openrouter",
    temperature=0
)
print(response)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:47](), [CASSIA_python/CASSIA/core/llm_utils.py:1-300]()

---

## Utility Classes and Functions

### Progress Tracking

| Class | Purpose |
|-------|---------|
| `BatchProgressTracker` | Thread-safe progress tracker for batch processing |

**Key Methods:**

| Method | Description |
|--------|-------------|
| `update(cluster_id, status, message=None)` | Update status for a cluster |
| `increment_success()` | Increment success counter |
| `increment_error()` | Increment error counter |
| `get_summary()` | Get progress summary |

**Example:**
```python
tracker = CASSIA.BatchProgressTracker(total_clusters=10)

tracker.update("cluster_0", "processing", "Starting annotation")
tracker.increment_success()

summary = tracker.get_summary()
print(f"Completed: {summary['completed']}/{summary['total']}")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:279](), [CASSIA_python/CASSIA/core/progress_tracker.py:1-200]()

---

### General Utilities

| Function | Signature | Purpose |
|----------|-----------|---------|
| `safe_get` | `safe_get(dictionary, key, default=None)` | Safely get dictionary value |
| `natural_sort_key` | `natural_sort_key(text)` | Generate natural sort key for strings |
| `clean_conversation_history` | `clean_conversation_history(history)` | Clean and format conversation history |
| `write_csv` | `write_csv(data, filepath)` | Write data to CSV with error handling |

**Example:**
```python
# Safe dictionary access
value = CASSIA.safe_get(result, "main_cell_type", default="Unknown")

# Natural sorting
clusters = ["cluster_1", "cluster_10", "cluster_2"]
sorted_clusters = sorted(clusters, key=CASSIA.natural_sort_key)
# Result: ["cluster_1", "cluster_2", "cluster_10"]

# Clean conversation history
cleaned = CASSIA.clean_conversation_history(conversation_history)

# Write CSV safely
CASSIA.write_csv(dataframe, "output.csv")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:278](), [CASSIA_python/CASSIA/core/utils.py:1-200]()

---

## Exception Classes

### CASSIA-Specific Exceptions

| Exception | Purpose |
|-----------|---------|
| `CASSIAValidationError` | Base exception for validation errors |
| `MarkerValidationError` | Invalid marker data |
| `TemperatureValidationError` | Invalid temperature value |
| `ProviderValidationError` | Invalid provider specification |
| `ModelValidationError` | Invalid model identifier |
| `TissueSpeciesValidationError` | Invalid tissue/species specification |
| `BatchParameterValidationError` | Invalid batch processing parameters |
| `APIValidationError` | API key or authentication errors |

**Example:**
```python
try:
    CASSIA.runCASSIA_batch(
        marker=invalid_data,
        model="invalid_model",
        tissue="",
        species="",
        provider="invalid",
        output_name="test"
    )
except CASSIA.MarkerValidationError as e:
    print(f"Marker data error: {e}")
except CASSIA.ModelValidationError as e:
    print(f"Model error: {e}")
except CASSIA.APIValidationError as e:
    print(f"API error: {e}")
except CASSIA.CASSIAValidationError as e:
    print(f"General validation error: {e}")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:69-82](), [CASSIA_python/CASSIA/core/exceptions.py:1-200]()

---

## Diagnostic Functions

### Module Availability Checking

| Function | Signature | Purpose |
|----------|-----------|---------|
| `get_available_modules` | `get_available_modules()` | Get dictionary of available optional modules |
| `get_import_errors` | `get_import_errors()` | Get error messages for failed module imports |
| `check_module_available` | `check_module_available(module_name)` | Check if specific module is available |

**Returns:**
- `get_available_modules()`: `Dict[str, bool]` - Module names mapped to availability
- `get_import_errors()`: `Dict[str, str]` - Module names mapped to error messages
- `check_module_available()`: `bool` - True if module available

**Available Modules:**

| Module | Description |
|--------|-------------|
| `"comparison"` | Multi-model comparison (symphonyCompare) |
| `"reports"` | HTML report generation |
| `"batch_report"` | Batch report generation |
| `"uncertainty_report"` | Uncertainty quantification reports |
| `"pipeline"` | Pipeline mode |
| `"annotation_boost"` | Annotation boost agent |
| `"merging"` | Merging agent |
| `"uncertainty"` | Uncertainty quantification agent |
| `"subclustering"` | Subclustering agent |
| `"reference_agent"` | Reference/RAG agent |
| `"hypothesis"` | Hypothesis generation |
| `"imaging"` | Image analysis |
| `"anndata"` | AnnData/Scanpy integration |

**Example:**
```python
# Check all modules
modules = CASSIA.get_available_modules()
for module, available in modules.items():
    print(f"{module}: {'✓' if available else '✗'}")

# Get import errors
errors = CASSIA.get_import_errors()
if errors:
    print("Import errors:")
    for module, error in errors.items():
        print(f"  {module}: {error}")

# Check specific module
if CASSIA.check_module_available('pipeline'):
    from CASSIA import runCASSIA_pipeline
    print("Pipeline available!")
else:
    print("Pipeline not available")
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:296-344]()

---

## Function Dependency Graph

```mermaid
graph TB
    subgraph "Entry Points"
        runCASSIA["runCASSIA()"]
        runCASSIA_batch["runCASSIA_batch()"]
        runCASSIA_pipeline["runCASSIA_pipeline()"]
    end
    
    subgraph "Core Engine"
        prompt_creator["prompt_creator()"]
        prompt_creator_formatter["prompt_creator_formatter()"]
        validator_v0["validator_v0()"]
        validator_v1["validator_v1()"]
        call_llm["call_llm()"]
    end
    
    subgraph "Data Processing"
        split_markers["split_markers()"]
        get_top_markers["get_top_markers()"]
        convert_gene_ids["convert_gene_ids()"]
        validate_marker_dataframe["validate_marker_dataframe()"]
    end
    
    subgraph "Agents"
        runCASSIA_score_batch["runCASSIA_score_batch()"]
        runCASSIA_annotationboost["runCASSIA_annotationboost()"]
        merge_annotations["merge_annotations()"]
    end
    
    subgraph "Configuration"
        validate_api_keys["validate_api_keys()"]
        resolve_model_name["resolve_model_name()"]
        ModelSettings["ModelSettings"]
    end
    
    subgraph "Output"
        generate_html_report["generate_html_report()"]
        write_csv["write_csv()"]
    end
    
    runCASSIA_batch --> split_markers
    runCASSIA_batch --> validate_marker_dataframe
    runCASSIA_batch --> convert_gene_ids
    runCASSIA_batch --> runCASSIA
    
    runCASSIA --> prompt_creator
    runCASSIA --> validator_v1
    runCASSIA --> validator_v0
    runCASSIA --> prompt_creator_formatter
    runCASSIA --> call_llm
    
    runCASSIA_pipeline --> runCASSIA_batch
    runCASSIA_pipeline --> runCASSIA_score_batch
    runCASSIA_pipeline --> runCASSIA_annotationboost
    runCASSIA_pipeline --> merge_annotations
    
    validator_v1 --> call_llm
    validator_v0 --> call_llm
    prompt_creator --> call_llm
    prompt_creator_formatter --> call_llm
    runCASSIA_annotationboost --> call_llm
    runCASSIA_score_batch --> call_llm
    merge_annotations --> call_llm
    
    call_llm --> validate_api_keys
    call_llm --> resolve_model_name
    resolve_model_name --> ModelSettings
    
    runCASSIA_batch --> write_csv
    runCASSIA_batch --> generate_html_report
    runCASSIA_score_batch --> generate_html_report
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:1-347](), [CASSIA_python/CASSIA/engine/tools_function.py:1-500](), [CASSIA_python/CASSIA/engine/main_function_code.py:1-800]()

---

## Code Entity Mapping

```mermaid
graph LR
    subgraph "Python Modules"
        engine_tools["engine/tools_function.py"]
        engine_main["engine/main_function_code.py"]
        core_llm["core/llm_utils.py"]
        core_marker["core/marker_utils.py"]
        core_validation["core/validation.py"]
        core_model_settings["core/model_settings.py"]
        evaluation_scoring["evaluation/scoring.py"]
        agents_boost["agents/annotation_boost/annotation_boost.py"]
        agents_merging["agents/merging/merging_annotation.py"]
        agents_uncertainty["agents/uncertainty/Uncertainty_quantification.py"]
        agents_subclustering["agents/subclustering/subclustering.py"]
        pipeline_pipeline["pipeline/pipeline.py"]
    end
    
    subgraph "Function Names"
        runCASSIA_func["runCASSIA"]
        runCASSIA_batch_func["runCASSIA_batch"]
        runCASSIA_pipeline_func["runCASSIA_pipeline"]
        runCASSIA_score_batch_func["runCASSIA_score_batch"]
        runCASSIA_annotationboost_func["runCASSIA_annotationboost"]
        merge_annotations_func["merge_annotations"]
        call_llm_func["call_llm"]
        loadmarker_func["loadmarker"]
        validate_marker_list_func["validate_marker_list"]
        resolve_model_name_func["resolve_model_name"]
    end
    
    subgraph "Class Names"
        ModelSettings_class["ModelSettings"]
        BatchProgressTracker_class["BatchProgressTracker"]
        ReferenceAgent_class["ReferenceAgent"]
    end
    
    engine_tools --> runCASSIA_func
    engine_tools --> runCASSIA_batch_func
    engine_main --> runCASSIA_func
    core_llm --> call_llm_func
    core_marker --> loadmarker_func
    core_validation --> validate_marker_list_func
    core_model_settings --> ModelSettings_class
    core_model_settings --> resolve_model_name_func
    evaluation_scoring --> runCASSIA_score_batch_func
    agents_boost --> runCASSIA_annotationboost_func
    agents_merging --> merge_annotations_func
    pipeline_pipeline --> runCASSIA_pipeline_func
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:1-347]()

---

## Version Information

Current version: `0.3.18`

To check installed version:
```python
import CASSIA
print(CASSIA.__version__)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:4](), [CASSIA_python/setup.py:5]()

---