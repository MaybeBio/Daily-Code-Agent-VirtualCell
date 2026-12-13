# Merging Agent

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py](CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_R/inst/python/CASSIA/core/model_settings.py](CASSIA_R/inst/python/CASSIA/core/model_settings.py)
- [CASSIA_R/inst/python/CASSIA/data/model_settings.json](CASSIA_R/inst/python/CASSIA/data/model_settings.json)
- [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py](CASSIA_R/inst/python/CASSIA/evaluation/scoring.py)
- [CASSIA_R/inst/python/CASSIA/reports/generate_reports.py](CASSIA_R/inst/python/CASSIA/reports/generate_reports.py)
- [CASSIA_python/CASSIA/CASSIA_python_tutorial.py](CASSIA_python/CASSIA/CASSIA_python_tutorial.py)
- [CASSIA_python/CASSIA/agents/merging/merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_python/CASSIA/data/model_settings.json](CASSIA_python/CASSIA/data/model_settings.json)
- [CASSIA_python/CASSIA/evaluation/scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py)
- [CASSIA_python/CASSIA/reports/generate_reports.py](CASSIA_python/CASSIA/reports/generate_reports.py)

</details>



## Purpose and Scope

The Merging Agent consolidates cell type annotations into hierarchical groupings at three levels of granularity. After individual clusters have been annotated by the Annotation Agent ([8.1](#8.1)), this agent groups similar cell types together to provide broader biological context and identify relationships between clusters. 

For the complete pipeline workflow that includes merging as an optional final stage, see Pipeline Mode ([7.3](#7.3)). For quality assessment of annotations before merging, see Quality Scoring Agent ([8.3](#8.3)).

## Overview

The Merging Agent processes annotated single-cell clusters and organizes them into three hierarchical levels of groupings using LLM-based analysis. It reads cluster annotations from CSV output files and adds three new columns representing different levels of biological organization, from broad cell lineages down to specific normalized cell type labels.

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:23-161]()

## Three-Tier Merging Hierarchy

The agent produces three distinct grouping levels, each serving a different analytical purpose:

| Detail Level | Output Column | Description | Example Mapping |
|--------------|---------------|-------------|-----------------|
| **broad** | `Merged_Grouping_1` | General cell lineage categories spanning multiple cell types | "macrophage, inflammatory macrophage" → "Myeloid cells" |
| **detailed** | `Merged_Grouping_2` | Intermediate groupings balancing specificity and generality | "macrophage, inflammatory macrophage" → "Macrophages" |
| **very_detailed** | `Merged_Grouping_3` | Normalized, specific labels preserving biological detail | "macrophage, inflammatory macrophage" → "Inflammatory macrophages" |

The three levels form a hierarchy where each subsequent level maintains more biological specificity while standardizing nomenclature.

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:64-74](), [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:162-280]()

## Merging Process Flow

```mermaid
flowchart TD
    Input["CSV File with Annotations"]
    Input --> ReadCSV["Read CSV File<br/>pd.read_csv()"]
    
    ReadCSV --> ValidateCols["Validate Required Columns<br/>- Cluster ID<br/>- Predicted General Cell Type<br/>- Predicted Detailed Cell Type"]
    
    ValidateCols --> ProcessSubtype["Process Subtype Column<br/>Extract first subtype from comma-separated"]
    
    ProcessSubtype --> Choice{Single or All Levels?}
    
    Choice -->|"merge_annotations()"| SingleLevel["Single Detail Level"]
    Choice -->|"merge_annotations_all()"| AllLevels["All Three Levels<br/>ThreadPoolExecutor<br/>max_workers=3"]
    
    SingleLevel --> BatchLoop["Batch Processing Loop<br/>batch_size=20 clusters"]
    AllLevels --> Parallel1["Thread 1: broad"]
    AllLevels --> Parallel2["Thread 2: detailed"]
    AllLevels --> Parallel3["Thread 3: very_detailed"]
    
    Parallel1 --> BatchLoop
    Parallel2 --> BatchLoop
    Parallel3 --> BatchLoop
    
    BatchLoop --> CreatePrompt["_create_annotation_prompt()<br/>Format based on detail_level"]
    
    CreatePrompt --> CallLLM["call_llm()<br/>Request groupings"]
    
    CallLLM --> ParseResponse["_parse_llm_response()<br/>Extract JSON groupings"]
    
    ParseResponse --> UpdateDF["Update DataFrame Column<br/>Merged_Grouping_1/2/3"]
    
    UpdateDF --> MoreBatches{More Batches?}
    MoreBatches -->|Yes| BatchLoop
    MoreBatches -->|No| Combine
    
    Combine["Combine Results<br/>All levels in one DataFrame"]
    
    Combine --> SaveOutput["Save to CSV<br/>output_path"]
    
    SaveOutput --> Return["Return pd.DataFrame"]
```

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:23-161](), [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:322-426]()

## Architecture Components

### Core Functions

#### `merge_annotations()`

The primary function that processes annotations at a single detail level.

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

**Key Parameters:**
- `csv_path`: Input CSV with cluster annotations
- `detail_level`: One of `"broad"`, `"detailed"`, `"very_detailed"`
- `batch_size`: Number of clusters processed per LLM call (default: 20)
- `additional_context`: Optional domain-specific information to guide grouping

**Process:**
1. Reads CSV and validates required columns
2. Processes annotations in batches for efficiency
3. Generates detail-level-specific prompts
4. Calls LLM to suggest groupings
5. Parses JSON responses and updates DataFrame
6. Returns DataFrame with new `Merged_Grouping_X` column

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:23-161]()

#### `merge_annotations_all()`

Convenience function that processes all three detail levels in parallel.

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

**Implementation Details:**
- Uses `ThreadPoolExecutor` with 3 threads (one per detail level)
- Employs `BatchProgressTracker` for progress monitoring
- Returns single DataFrame with all three `Merged_Grouping_X` columns
- Handles partial failures gracefully (returns available results)

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:322-426]()

### Helper Functions

#### `_create_annotation_prompt()`

Generates LLM prompts tailored to each detail level with specific instructions and examples.

**Broad Level Prompt Strategy:**
- Emphasizes general cell lineage categories
- Encourages combining related cell types into single groups
- Example: "macrophage" + "dendritic cell" → "Myeloid cells"

**Detailed Level Prompt Strategy:**
- Balances specificity and generality
- Maintains biological distinctions (e.g., CD4 vs CD8 T cells)
- Example: "naive CD4 T cell" → "CD4 T cells"

**Very Detailed Level Prompt Strategy:**
- Preserves maximum biological specificity
- Normalizes naming conventions across similar types
- Maintains functional/activation state information
- Example: "inflammatory macrophage" → "Inflammatory macrophages"

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:162-280]()

#### `_parse_llm_response()`

Extracts grouping suggestions from LLM responses, handling multiple response formats.

**Parsing Strategy:**
1. Attempts to extract JSON object using regex
2. Falls back to line-by-line parsing if JSON extraction fails
3. Maps cluster IDs from JSON to DataFrame indices
4. Returns error placeholders for parsing failures

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:282-320]()

## Prompt Engineering by Detail Level

```mermaid
graph TD
    subgraph "Broad Level Prompt"
        B1["Goal: General cell lineage categories"]
        B2["Strategy: Combine related types"]
        B3["Example:<br/>macrophage + dendritic cell<br/>→ Myeloid cells"]
        B1 --> B2 --> B3
    end
    
    subgraph "Detailed Level Prompt"
        D1["Goal: Intermediate-level groupings"]
        D2["Strategy: Balance detail and generality"]
        D3["Example:<br/>naive CD4 T cell<br/>→ CD4 T cells"]
        D1 --> D2 --> D3
    end
    
    subgraph "Very Detailed Level Prompt"
        V1["Goal: Normalized specific labels"]
        V2["Strategy: Preserve biological specificity"]
        V3["Example:<br/>inflammatory macrophage<br/>→ Inflammatory macrophages"]
        V1 --> V2 --> V3
    end
    
    Clusters["Cluster Annotations"] --> B1
    Clusters --> D1
    Clusters --> V1
    
    B3 --> Output["Merged_Grouping_1"]
    D3 --> Output2["Merged_Grouping_2"]
    V3 --> Output3["Merged_Grouping_3"]
```

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:191-274]()

## Parallel Processing Architecture

```mermaid
flowchart LR
    subgraph "merge_annotations_all Function"
        Main["Main Thread"]
        Tracker["BatchProgressTracker<br/>total=3"]
        
        Main --> CreateFunc["partial()<br/>Common arguments"]
        CreateFunc --> Executor["ThreadPoolExecutor<br/>max_workers=3"]
        
        Executor --> T1["Thread 1<br/>detail_level='broad'"]
        Executor --> T2["Thread 2<br/>detail_level='detailed'"]
        Executor --> T3["Thread 3<br/>detail_level='very_detailed'"]
        
        T1 --> Merge1["merge_annotations()<br/>Returns DataFrame"]
        T2 --> Merge2["merge_annotations()<br/>Returns DataFrame"]
        T3 --> Merge3["merge_annotations()<br/>Returns DataFrame"]
        
        Merge1 --> Collect["futures.as_completed()"]
        Merge2 --> Collect
        Merge3 --> Collect
        
        Collect --> Results["results dict<br/>key=level, value=df"]
        
        Results --> Combine["Combine DataFrames<br/>Add columns from each level"]
        
        Combine --> Final["Final DataFrame<br/>with all 3 columns"]
    end
    
    Tracker -.tracks.-> T1
    Tracker -.tracks.-> T2
    Tracker -.tracks.-> T3
```

**Error Handling:**
- Each thread operates independently
- Partial failures are tolerated (returns available results)
- Errors are collected and reported after completion
- Progress tracker ensures UI updates even on errors

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:350-426]()

## Input/Output Schema

### Required Input Columns

The Merging Agent expects CSV files with these columns (standard CASSIA annotation output format):

| Column Name | Type | Description |
|-------------|------|-------------|
| `Cluster ID` | str/int | Unique identifier for each cluster |
| `Predicted General Cell Type` | str | Broad cell type annotation |
| `Predicted Detailed Cell Type` | str | Specific cell subtype (may be comma-separated) |

**Column Validation:**
```python
column_mapping = {
    "cluster": "Cluster ID",
    "general_annotation": "Predicted General Cell Type",
    "subtype_annotation": "Predicted Detailed Cell Type"
}
```

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:84-93]()

### Output Columns Added

| Column Name | Detail Level | Description |
|-------------|--------------|-------------|
| `Merged_Grouping_1` | broad | General cell lineage categories |
| `Merged_Grouping_2` | detailed | Intermediate-level groupings |
| `Merged_Grouping_3` | very_detailed | Normalized specific cell type labels |

**Column Name Mapping:**
```python
result_column_map = {
    "broad": "Merged_Grouping_1",
    "detailed": "Merged_Grouping_2",
    "very_detailed": "Merged_Grouping_3"
}
```

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:69-74]()

## Integration with Pipeline

The Merging Agent is invoked as the final optional stage in `runCASSIA_pipeline()` when `merge_annotations=True`.

```mermaid
flowchart TD
    Start["runCASSIA_pipeline()"]
    Start --> Annotate["Annotation Stage<br/>runCASSIA_batch()"]
    Annotate --> Score["Scoring Stage<br/>runCASSIA_score_batch()"]
    Score --> Check{Score >= Threshold?}
    Check -->|No| Boost["Annotation Boost<br/>runCASSIA_annotationboost()"]
    Check -->|Yes| MergeCheck{merge_annotations?}
    Boost --> MergeCheck
    
    MergeCheck -->|False| End1["Output: _FINAL_RESULTS.csv"]
    MergeCheck -->|True| Merge["Merging Agent<br/>merge_annotations_all()"]
    
    Merge --> AddCols["Add 3 Merged Columns<br/>to FINAL_RESULTS.csv"]
    AddCols --> End2["Output: _FINAL_RESULTS.csv<br/>with merged groupings"]
```

**Pipeline Parameters:**
```python
def runCASSIA_pipeline(
    # ... other parameters ...
    merge_annotations: bool = False,
    merge_model: Optional[str] = None,
    merge_provider: Optional[str] = None,
    # ...
)
```

When enabled, the pipeline:
1. Performs annotation, scoring, and optional boosting
2. Calls `merge_annotations_all()` on the final results CSV
3. Adds all three grouping columns to the output
4. Saves enhanced results to `_FINAL_RESULTS.csv`

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:153-185]()

## Model Configuration

### Default Models by Provider

The Merging Agent uses lightweight, fast models by default since grouping is a simpler task than annotation:

| Provider | Default Model | Temperature |
|----------|---------------|-------------|
| openrouter | `google/gemini-2.5-flash` | 0 |
| openai | `gpt-5-mini` | 0 |
| anthropic | `claude-haiku-4-5` | 0 |

**Configuration Retrieval:**
```python
if model is None or temperature is None:
    defaults = get_agent_default("merging", provider)
    if model is None:
        model = defaults["model"]
    if temperature is None:
        temperature = defaults["temperature"]
```

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:56-62](), [CASSIA_python/CASSIA/data/model_settings.json:133-141]()

### Agent-Specific Defaults

From `model_settings.json`:

```json
"agent_defaults": {
  "openrouter": {
    "merging": {"model": "google/gemini-2.5-flash", "temperature": 0}
  },
  "openai": {
    "merging": {"model": "gpt-5-mini", "temperature": 0}
  },
  "anthropic": {
    "merging": {"model": "claude-haiku-4-5", "temperature": 0}
  }
}
```

**Sources:** [CASSIA_python/CASSIA/data/model_settings.json:137](), [CASSIA_python/CASSIA/data/model_settings.json:146](), [CASSIA_python/CASSIA/data/model_settings.json:155]()

## Batch Processing Strategy

### Why Batch Processing?

Processing clusters in batches reduces the number of LLM API calls and improves efficiency by allowing the model to see relationships between multiple clusters simultaneously.

**Default Batch Size:** 20 clusters per LLM call

```mermaid
flowchart LR
    All["100 Clusters"] --> B1["Batch 1<br/>Clusters 0-19"]
    All --> B2["Batch 2<br/>Clusters 20-39"]
    All --> B3["Batch 3<br/>Clusters 40-59"]
    All --> B4["..."]
    All --> B5["Batch 5<br/>Clusters 80-99"]
    
    B1 --> Call1["LLM Call 1"]
    B2 --> Call2["LLM Call 2"]
    B3 --> Call3["LLM Call 3"]
    B4 --> Call4["..."]
    B5 --> Call5["LLM Call 5"]
    
    Call1 --> Result1["Groupings 0-19"]
    Call2 --> Result2["Groupings 20-39"]
    Call3 --> Result3["Groupings 40-59"]
    Call4 --> Result4["..."]
    Call5 --> Result5["Groupings 80-99"]
    
    Result1 --> Combined["Combined DataFrame"]
    Result2 --> Combined
    Result3 --> Combined
    Result4 --> Combined
    Result5 --> Combined
```

**Implementation:**
```python
total_rows = len(working_df)
for i in range(0, total_rows, batch_size):
    batch_end = min(i + batch_size, total_rows)
    batch = working_df.iloc[i:batch_end]
    # Process batch...
```

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:112-126]()

## Usage Examples

### Basic Single-Level Merging

```python
from CASSIA.agents.merging.merging_annotation import merge_annotations

# Merge at broad level only
result_df = merge_annotations(
    csv_path="intestine_summary.csv",
    output_path="intestine_broad_merged.csv",
    provider="openrouter",
    detail_level="broad",
    additional_context="These are cell clusters from human large intestine."
)
```

### All Three Levels in Parallel

```python
from CASSIA.agents.merging.merging_annotation import merge_annotations_all

# Process all three detail levels simultaneously
result_df = merge_annotations_all(
    csv_path="intestine_summary.csv",
    output_path="intestine_merged_all.csv",
    provider="openrouter",
    model="google/gemini-2.5-flash",
    additional_context="These are cell clusters from human large intestine.",
    batch_size=20
)

# Result has three new columns:
# - Merged_Grouping_1 (broad)
# - Merged_Grouping_2 (detailed)
# - Merged_Grouping_3 (very_detailed)
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:209-281]()

### Integration in Pipeline

```python
from CASSIA import runCASSIA_pipeline

# Enable merging as final pipeline stage
runCASSIA_pipeline(
    output_file_name="FastAnalysisResults",
    tissue="large intestine",
    species="human",
    marker_path="unprocessed.csv",
    max_workers=6,
    annotation_model="google/gemini-2.5-flash-preview",
    annotation_provider="openrouter",
    score_model="google/gemini-2.5-flash-preview",
    score_provider="openrouter",
    score_threshold=97,
    annotationboost_model="google/gemini-2.5-flash-preview",
    annotationboost_provider="openrouter",
    merge_annotations=True,  # Enable merging
    merge_model="google/gemini-2.5-flash-preview",
    merge_provider="openrouter"
)
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:167-184]()

## Error Handling and Robustness

### Column Validation

The agent validates that required input columns exist before processing:

```python
missing_columns = [col for col in column_mapping.values() if col not in df.columns]
if missing_columns:
    raise ValueError(f"Required columns not found: {', '.join(missing_columns)}. "
                     f"Available columns: {', '.join(df.columns)}")
```

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:91-93]()

### Batch Failure Handling

If a batch fails during processing, the error is logged but processing continues:

```python
try:
    response = call_llm(...)
    groupings = _parse_llm_response(response, batch.index)
    for idx, grouping in groupings.items():
        working_df.at[idx, result_column] = grouping
except Exception as e:
    print(f"Warning: Merging batch failed for {detail_level}: {str(e)}")
```

This allows partial results to be saved rather than failing the entire process.

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:128-151]()

### Parallel Processing Errors

In `merge_annotations_all()`, errors are collected but don't halt other threads:

```python
for future in concurrent.futures.as_completed(future_to_level):
    level = future_to_level[future]
    try:
        df = future.result()
        results[level] = df
        tracker.complete_task(level)
    except Exception as e:
        tracker.complete_task(level)
        errors.append(f"Error processing {level}: {str(e)}")
```

After all threads complete, errors are reported together.

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:383-391]()

## Progress Tracking

The `merge_annotations_all()` function uses `BatchProgressTracker` to monitor parallel execution:

```python
tracker = BatchProgressTracker(total=len(detail_levels), title="Annotation Merging")

# Start tracking each level
for level in detail_levels:
    future = executor.submit(merge_func, detail_level=level)
    future_to_level[future] = level
    tracker.start_task(level)

# Complete as they finish
for future in concurrent.futures.as_completed(future_to_level):
    level = future_to_level[future]
    # ... process result ...
    tracker.complete_task(level)

tracker.finish()
```

This provides real-time feedback during parallel processing.

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:354](), [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:376-393]()

## Subtype Processing

Before merging, the agent preprocesses comma-separated subtype annotations by extracting only the first subtype:

```python
subtype_col = column_mapping["subtype_annotation"]
if working_df[subtype_col].dtype == 'object':
    working_df["processed_subtype"] = working_df[subtype_col].apply(
        lambda x: x.split(',')[0].strip() if isinstance(x, str) and ',' in x else x
    )
else:
    working_df["processed_subtype"] = working_df[subtype_col]
```

This simplifies the LLM's task by providing a single representative subtype per cluster.

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:99-106]()

## LLM Call Configuration

The agent uses specific settings for LLM calls to ensure consistent, high-quality groupings:

```python
response = call_llm(
    prompt=prompt,
    provider=provider,
    model=model,
    api_key=api_key,
    temperature=0.3,  # Lower temperature for consistent results
    max_tokens=4096,
    system_prompt="You are an expert cell biologist specializing in single-cell analysis. "
                  "Your task is to analyze cluster annotations and suggest general cell groupings.",
    reasoning=reasoning_param
)
```

**Key Settings:**
- **Temperature 0.3**: Balances consistency with some flexibility
- **Max tokens 4096**: Ensures complete responses for large batches
- **System prompt**: Establishes expert role and task context

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:134-143]()

## Example Merging Results

Given input annotations:

| Cluster ID | Predicted General Cell Type | Predicted Detailed Cell Type |
|------------|----------------------------|------------------------------|
| 1 | macrophage | inflammatory macrophage |
| 2 | T cell | CD4-positive, alpha-beta T cell |
| 3 | T cell | CD8-positive, alpha-beta T cell |
| 4 | B cell | memory B cell |
| 5 | dendritic cell | plasmacytoid dendritic cell |

Expected output columns:

| Cluster ID | Merged_Grouping_1 | Merged_Grouping_2 | Merged_Grouping_3 |
|------------|-------------------|-------------------|-------------------|
| 1 | Myeloid cells | Macrophages | Inflammatory macrophages |
| 2 | T cells | CD4 T cells | CD4-positive, alpha-beta T cells |
| 3 | T cells | CD8 T cells | CD8-positive, alpha-beta T cells |
| 4 | B cells | B cells | Memory B cells |
| 5 | Myeloid cells | Dendritic cells | Plasmacytoid dendritic cells |

**Sources:** [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:197-213](), [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:222-241](), [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:256-263]()

---