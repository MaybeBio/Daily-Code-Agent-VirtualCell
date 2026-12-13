# Subclustering Agent

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_python/CASSIA/CASSIA_python_tutorial.py](CASSIA_python/CASSIA/CASSIA_python_tutorial.py)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)

</details>



## Purpose and Scope

The Subclustering Agent analyzes sub-populations within a major cluster by identifying specific cell types for each subcluster based on marker gene expression. This agent is designed for situations where initial clustering has identified a broad cell type (e.g., "CD8+ T cells" or "myeloid cells"), and further subclustering reveals heterogeneous populations that need more specific annotation.

For general cell type annotation, see [Annotation Agent](#8.1). For merging annotations hierarchically, see [Merging Agent](#8.7). For assessing annotation confidence through multiple iterations, see [Uncertainty Quantification](#8.5).

---

## Overview

The Subclustering Agent provides context-aware annotation by incorporating information about the parent cluster. When analyzing subclusters from a "CD8+ T cell" population, the agent knows to focus on CD8+ T cell subtypes rather than considering the entire cell type ontology. This dramatically improves accuracy and relevance of annotations.

### Key Features

| Feature | Description |
|---------|-------------|
| **Context-Aware Analysis** | Uses major cluster information to constrain cell type hypotheses |
| **Batch Processing** | Analyzes multiple subclusters in a single LLM call for efficiency |
| **Structured Output** | XML-tagged format ensures reliable parsing across LLM providers |
| **Parallel Execution** | `runCASSIA_n_subcluster` runs multiple iterations concurrently |
| **Automatic Reporting** | Generates HTML reports with interactive visualization |
| **Provider Flexibility** | Supports OpenAI, Anthropic, OpenRouter, and custom endpoints |

### When to Use

```python
# Scenario 1: You have subclusters within a major cluster
major_cluster = "CD8+ T cell"
subcluster_markers = pd.read_csv("cd8_subclusters.csv")  # Multiple subclusters
runCASSIA_subclusters(subcluster_markers, major_cluster, "cd8_subtypes")

# Scenario 2: Assess consistency of subcluster annotations
runCASSIA_n_subcluster(
    n=5, 
    marker=subcluster_markers, 
    major_cluster_info=major_cluster,
    base_output_name="cd8_uncertainty"
)
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:258-307]()

---

## Architecture and Workflow

### Function Hierarchy

```mermaid
graph TD
    runCASSIA_subclusters["runCASSIA_subclusters()<br/>(Single Run)"]
    runCASSIA_n_subcluster["runCASSIA_n_subcluster()<br/>(Parallel N-Times)"]
    
    annotate_subclusters["annotate_subclusters()<br/>Core annotation logic"]
    
    construct_prompt["construct_prompt_from_csv_subcluster()<br/>Build prompt with context"]
    
    subcluster_agent["subcluster_agent_annotate_subcluster()<br/>Unified LLM caller"]
    
    extract_full["extract_subcluster_results_with_llm()<br/>Extract with full reasoning"]
    extract_brief["extract_subcluster_results_with_llm_multiple_output()<br/>Extract with brief reasoning"]
    
    write_csv["write_results_to_csv()<br/>Parse XML and save"]
    
    get_top_markers["_get_get_top_markers()<br/>Lazy import"]
    call_llm["call_llm()<br/>from llm_utils"]
    get_agent_default["get_agent_default()<br/>from model_settings"]
    
    process_csv["process_evaluation_csv()<br/>Generate HTML report"]
    
    runCASSIA_subclusters --> annotate_subclusters
    runCASSIA_subclusters --> extract_full
    runCASSIA_subclusters --> write_csv
    runCASSIA_subclusters --> process_csv
    
    runCASSIA_n_subcluster --> annotate_subclusters
    runCASSIA_n_subcluster --> extract_brief
    runCASSIA_n_subcluster --> ThreadPoolExecutor
    runCASSIA_n_subcluster --> create_index_html
    
    annotate_subclusters --> construct_prompt
    annotate_subclusters --> subcluster_agent
    
    construct_prompt --> get_top_markers
    
    subcluster_agent --> get_agent_default
    subcluster_agent --> call_llm
    
    extract_full --> subcluster_agent
    extract_brief --> subcluster_agent
    
    write_csv --> parse_xml["Parse XML tags<br/><cluster id='1'>..."]
    
    style runCASSIA_subclusters fill:#e1f5ff
    style runCASSIA_n_subcluster fill:#e1f5ff
    style subcluster_agent fill:#fff4e1
    style call_llm fill:#ffe1e1
```

**Diagram: Function call hierarchy showing the two main entry points and their dependencies**

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:1-598]()

---

## Core Functions

### `runCASSIA_subclusters()`

Main function for single-run subcluster analysis. Processes all subclusters in one LLM call, extracts structured results, and generates an HTML report.

**Signature:**
```python
runCASSIA_subclusters(
    marker,              # DataFrame or path with subcluster markers
    major_cluster_info,  # e.g., "CD8+ T cell"
    output_name,         # Base name for output files
    model=None,          # Defaults to provider's subclustering default
    temperature=None,    # Defaults to 0 for deterministic output
    provider="openrouter",
    n_genes=50          # Top N genes per subcluster
)
```

**Key Behavior:**
- Applies agent defaults via `get_agent_default("subclustering", provider)` [line 276-281]()
- Processes DataFrame to extract top N markers if needed [line 284]()
- Uses `extract_subcluster_results_with_llm()` for full reasoning extraction [line 288]()
- Automatically generates HTML report via `process_evaluation_csv()` [line 295-305]()

**Output Files:**
- `{output_name}.csv` - Structured results with columns: Result ID, main_cell_type, sub_cell_type, key_markers, reason
- `{output_name}_report.html` - Interactive visualization

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:258-307]()

---

### `runCASSIA_n_subcluster()`

Runs multiple subcluster analyses in parallel for uncertainty quantification. Each iteration generates independent annotations, enabling consensus analysis.

**Signature:**
```python
runCASSIA_n_subcluster(
    n,                    # Number of iterations
    marker,
    major_cluster_info,
    base_output_name,
    model=None,           # Defaults to subclustering_n (higher temp)
    temperature=None,     # Defaults to 0.3 for variation
    provider="openrouter",
    max_workers=5,        # Parallel threads
    n_genes=50
)
```

**Key Differences from Single Run:**
- Uses `get_agent_default("subclustering_n", provider)` with higher temperature (0.3) for variation [line 332-337]()
- Uses `extract_subcluster_results_with_llm_multiple_output()` with brief reasoning to save tokens [line 345]()
- Swaps cluster IDs to match original marker DataFrame ordering [line 378-407]()
- Generates multiple CSVs: `{base_output_name}_1.csv`, `{base_output_name}_2.csv`, etc.
- Creates an `index.html` summary page linking all results [line 464-467]()

**Error Handling:**
- Tracks failed iterations separately [line 415-427]()
- Warns about partial failures but continues if some succeed [line 441-446]()
- Raises RuntimeError only if ALL iterations fail [line 429-438]()

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:311-468]()

---

## Data Flow

```mermaid
graph TD
    Input["Input DataFrame<br/>Subcluster markers"]
    
    CheckColumns{"More than<br/>2 columns?"}
    
    GetTop["get_top_markers()<br/>Extract top N by significance"]
    
    UseDirectly["Use directly<br/>(Pre-processed format)"]
    
    ConstructPrompt["construct_prompt_from_csv_subcluster()<br/>Build prompt"]
    
    PromptContent["Prompt includes:<br/>• Major cluster context<br/>• Expert instructions<br/>• Numbered marker lists"]
    
    LLMCall["subcluster_agent_annotate_subcluster()<br/>Call LLM"]
    
    RawResponse["Raw LLM Response<br/>Unstructured text"]
    
    ExtractAgent["Extract Agent<br/>(Another LLM call)"]
    
    XMLOutput["XML-Tagged Output<br/>&lt;cluster id='1'&gt;...&lt;/cluster&gt;"]
    
    ParseXML["write_results_to_csv()<br/>Regex parsing"]
    
    StructuredData["Structured DataFrame<br/>Result ID | main_cell_type | sub_cell_type | reason"]
    
    SaveCSV["Save to CSV"]
    GenerateHTML["Generate HTML Report"]
    
    Input --> CheckColumns
    CheckColumns -->|Yes| GetTop
    CheckColumns -->|No| UseDirectly
    GetTop --> ConstructPrompt
    UseDirectly --> ConstructPrompt
    
    ConstructPrompt --> PromptContent
    PromptContent --> LLMCall
    
    LLMCall --> RawResponse
    RawResponse --> ExtractAgent
    ExtractAgent --> XMLOutput
    XMLOutput --> ParseXML
    
    ParseXML --> StructuredData
    StructuredData --> SaveCSV
    StructuredData --> GenerateHTML
    
    style Input fill:#e1f5ff
    style ExtractAgent fill:#fff4e1
    style StructuredData fill:#e1ffe1
```

**Diagram: Data transformation pipeline from input markers to structured output**

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:71-103,107-125,128-195,198-254]()

---

## Prompt Construction

The `construct_prompt_from_csv_subcluster()` function builds a specialized prompt that provides context about the major cluster:

```python
def construct_prompt_from_csv_subcluster(marker, major_cluster_info, n_genes=50):
    # Process DataFrame if needed
    if len(marker.columns) > 2:
        print(f"Processing input dataframe to get top {n_genes} markers")
        marker = get_top_markers(marker, n_genes=n_genes)
    
    # Build prompt with major cluster context
    prompt = f"""
You are an expert biologist specializing in cell type annotation...
You will be given sets of highly expressed markers for some subclusters 
from the {major_cluster_info} cluster, identify what is the most likely 
top2 cell type each marker set implies.

For each output, provide:
1. Key marker:
2. Explanation:
3. Most likely top2 cell types:

Remember these subclusters are from a {major_cluster_info} big cluster.
"""
    
    # Add numbered marker lists
    for i, (index, row) in enumerate(marker.iterrows(), start=1):
        cluster_name = row.iloc[0]
        markers = row.iloc[1]
        prompt += f"{i}.{markers}\n"
    
    return prompt
```

**Key Elements:**
- **Major cluster context** constrains the search space [line 84]()
- **Top 2 cell types** requested for each subcluster (main + sub) [line 92]()
- **Numbered format** enables batch processing of multiple subclusters [line 98-101]()
- **Reminder** reinforces context at the end [line 94]()

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:71-103]()

---

## XML Output Format and Parsing

### Output Format

The agent uses XML tags to structure LLM responses for reliable parsing across different models:

```xml
<cluster id="1">
<celltype1>CD8+ effector memory T cell</celltype1>
<celltype2>TEMRA cell</celltype2>
<reason>High expression of GZMK, GZMH indicates effector function...</reason>
</cluster>

<cluster id="2">
<celltype1>CD8+ tissue-resident memory T cell</celltype1>
<celltype2>TRM cell</celltype2>
<reason>CD69, ITGAE (CD103) are canonical markers for tissue residency...</reason>
</cluster>
```

### Extraction Process

```mermaid
graph LR
    RawResponse["Raw LLM<br/>Text Response"]
    
    ExtractPrompt["Extraction Prompt:<br/>'Extract cell type annotations...<br/>Output in XML format'"]
    
    ExtractLLM["LLM Call<br/>(Same or different model)"]
    
    XMLString["XML-Tagged<br/>String"]
    
    RegexParse["Regex Patterns:<br/>cluster_pattern<br/>celltype1/2_pattern<br/>reason_pattern"]
    
    Matches["Extracted Matches:<br/>List of tuples"]
    
    DataFrame["pandas DataFrame"]
    
    ErrorCheck{"All clusters<br/>parsed?"}
    
    Success["Return DataFrame"]
    RuntimeError["RuntimeError with<br/>raw output saved"]
    
    RawResponse --> ExtractPrompt
    ExtractPrompt --> ExtractLLM
    ExtractLLM --> XMLString
    XMLString --> RegexParse
    RegexParse --> Matches
    Matches --> DataFrame
    DataFrame --> ErrorCheck
    ErrorCheck -->|Yes| Success
    ErrorCheck -->|No| RuntimeError
    
    style ExtractLLM fill:#fff4e1
    style RuntimeError fill:#ffe1e1
```

**Diagram: Two-stage extraction with error handling**

### Parsing Implementation

The `write_results_to_csv()` function handles XML parsing:

```python
def write_results_to_csv(results, output_name='subcluster_results'):
    results_str = str(results)
    
    # Parse XML-tagged clusters
    cluster_pattern = r'<cluster[^>]*id=["\']?(\d+)["\']?[^>]*>(.*?)</cluster>'
    cluster_matches = re.findall(cluster_pattern, results_str, re.DOTALL | re.IGNORECASE)
    
    rows = []
    if cluster_matches:
        for cluster_id, content in cluster_matches:
            # Extract celltype1
            ct1_match = re.search(r'<celltype1>(.*?)</celltype1>', content, re.DOTALL)
            celltype1 = ct1_match.group(1).strip() if ct1_match else 'Unknown'
            
            # Extract celltype2
            ct2_match = re.search(r'<celltype2>(.*?)</celltype2>', content, re.DOTALL)
            celltype2 = ct2_match.group(1).strip() if ct2_match else 'Unknown'
            
            # Extract reason
            reason_match = re.search(r'<reason>(.*?)</reason>', content, re.DOTALL)
            reason = reason_match.group(1).strip() if reason_match else ''
            
            rows.append([cluster_id, celltype1, celltype2, '', reason])
    
    # Error handling if parsing fails
    if not rows:
        raw_output_file = f"{output_name}.txt"
        with open(raw_output_file, "w") as f:
            f.write(results_str)
        raise RuntimeError(
            f"Could not parse LLM results. Raw output saved to: {raw_output_file}"
        )
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:198-254]()

---

## Configuration and Model Selection

### Agent-Specific Defaults

The subclustering agent uses dedicated defaults from [model_settings.py:337-401]():

| Agent Type | Purpose | Default Temperature | Rationale |
|------------|---------|---------------------|-----------|
| `subclustering` | Single deterministic run | 0.0 | Ensures consistent, focused annotations |
| `subclustering_n` | Multiple iterations | 0.3 | Introduces variation for uncertainty quantification |

**Example Configuration:**

```python
from CASSIA.core.model_settings import get_agent_default

# Get defaults for single run
defaults = get_agent_default("subclustering", "openrouter")
# Returns: {'model': 'anthropic/claude-sonnet-4.5', 'temperature': 0}

# Get defaults for n-times run
defaults_n = get_agent_default("subclustering_n", "openrouter")
# Returns: {'model': 'anthropic/claude-sonnet-4.5', 'temperature': 0.3}
```

### Override Examples

```python
# Use a faster model for large-scale subclustering
runCASSIA_subclusters(
    marker=subclusters,
    major_cluster_info="Myeloid cell",
    output_name="myeloid_subtypes",
    model="google/gemini-2.5-flash",  # Fast, cost-effective
    provider="openrouter"
)

# Use higher temperature for more diverse hypotheses
runCASSIA_n_subcluster(
    n=10,
    marker=subclusters,
    major_cluster_info="CD4+ T cell",
    base_output_name="cd4_exploration",
    temperature=0.5,  # Higher variation
    model="anthropic/claude-sonnet-4.5"
)
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:37-68,276-281,332-337](), [CASSIA_python/CASSIA/core/model_settings.py:337-401]()

---

## Input Data Formats

### Pre-Processed Format (Recommended)

Two columns: cluster identifier and comma-separated marker genes.

```csv
cluster,markers
subcluster_1,"GZMK,GZMH,PRF1,NKG7,CCL4,CCL5"
subcluster_2,"LAYN,HAVCR2,TIGIT,LAG3,PDCD1,CTLA4"
subcluster_3,"IL7R,TCF7,LEF1,CCR7,SELL,CD27"
```

### Unprocessed Format

Full marker data with statistics. The agent automatically extracts top N genes:

```csv
cluster,gene,avg_log2FC,p_val_adj,pct.1,pct.2
subcluster_1,GZMK,2.5,1e-50,0.85,0.20
subcluster_1,GZMH,2.3,1e-45,0.80,0.15
subcluster_1,PRF1,2.1,1e-40,0.75,0.18
subcluster_2,LAYN,2.8,1e-60,0.90,0.10
...
```

**Processing Logic:**
```python
if len(marker.columns) > 2:
    print(f"Processing input dataframe to get top {n_genes} markers")
    get_top_markers = _get_get_top_markers()
    marker = get_top_markers(marker, n_genes=n_genes)
else:
    print("Using input dataframe directly as it appears to be pre-processed")
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:71-79]()

---

## Output Schema

All output CSV files follow this structure:

| Column | Type | Description | Example |
|--------|------|-------------|---------|
| `Result ID` | string | Original cluster identifier | "subcluster_1" or "1" |
| `main_cell_type` | string | Primary cell type annotation | "CD8+ effector memory T cell" |
| `sub_cell_type` | string | More specific subtype | "TEMRA cell" |
| `key_markers` | string | Empty (reserved for future use) | "" |
| `reason` | string | Biological reasoning | "High expression of GZMK, GZMH indicates..." |

**Example Output:**

```csv
Result ID,main_cell_type,sub_cell_type,key_markers,reason
subcluster_1,CD8+ effector memory T cell,TEMRA cell,,"High GZMK, GZMH, PRF1 indicate effector function..."
subcluster_2,CD8+ tissue-resident memory T cell,TRM cell,,"CD69 and ITGAE (CD103) are canonical TRM markers..."
subcluster_3,CD8+ naive T cell,Central memory precursor,,"IL7R, TCF7, LEF1 indicate naive/memory precursor state..."
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:234-238,367]()

---

## Parallel Execution Architecture

### ThreadPoolExecutor Implementation

```mermaid
graph TB
    MainThread["Main Thread<br/>runCASSIA_n_subcluster()"]
    
    TPE["ThreadPoolExecutor<br/>max_workers=5"]
    
    Worker1["Worker 1<br/>run_single_analysis(0)"]
    Worker2["Worker 2<br/>run_single_analysis(1)"]
    Worker3["Worker 3<br/>run_single_analysis(2)"]
    WorkerN["Worker N<br/>run_single_analysis(n-1)"]
    
    LLM1["LLM Call 1<br/>annotate_subclusters()"]
    LLM2["LLM Call 2<br/>annotate_subclusters()"]
    LLM3["LLM Call 3<br/>annotate_subclusters()"]
    LLMN["LLM Call N<br/>annotate_subclusters()"]
    
    Extract1["XML Extraction 1"]
    Extract2["XML Extraction 2"]
    Extract3["XML Extraction 3"]
    ExtractN["XML Extraction N"]
    
    CSV1["output_1.csv"]
    CSV2["output_2.csv"]
    CSV3["output_3.csv"]
    CSVN["output_n.csv"]
    
    Collector["Future Collector<br/>as_completed()"]
    
    FailTrack["Failed Iterations<br/>Tracking"]
    
    Check{"All failed?"}
    
    Reports["Generate HTML Reports<br/>+ index.html"]
    
    Error["RuntimeError:<br/>All iterations failed"]
    Success["Return with warnings"]
    
    MainThread --> TPE
    TPE --> Worker1
    TPE --> Worker2
    TPE --> Worker3
    TPE --> WorkerN
    
    Worker1 --> LLM1 --> Extract1 --> CSV1
    Worker2 --> LLM2 --> Extract2 --> CSV2
    Worker3 --> LLM3 --> Extract3 --> CSV3
    WorkerN --> LLMN --> ExtractN --> CSVN
    
    CSV1 --> Collector
    CSV2 --> Collector
    CSV3 --> Collector
    CSVN --> Collector
    
    Worker1 -.failure.-> FailTrack
    Worker2 -.failure.-> FailTrack
    
    Collector --> Check
    Check -->|Yes| Error
    Check -->|No| Reports
    Reports --> Success
    
    style TPE fill:#e1f5ff
    style Collector fill:#fff4e1
    style FailTrack fill:#ffe1e1
    style Error fill:#ffe1e1
```

**Diagram: Parallel execution with error tracking and HTML report generation**

### Implementation Details

```python
failed_iterations = []
with ThreadPoolExecutor(max_workers=max_workers) as executor:
    futures = {executor.submit(run_single_analysis, i): i for i in range(n)}
    result_files = []
    for future in as_completed(futures):
        i = futures[future]
        try:
            result_file = future.result()
            print(f"Results for iteration {i+1} have been written to {result_file}")
            result_files.append(result_file)
        except Exception as exc:
            print(f"Iteration {i+1} generated an exception: {exc}")
            failed_iterations.append((i+1, str(exc)))

# Check if ALL iterations failed - this is a total failure
if len(result_files) == 0 and len(failed_iterations) > 0:
    raise RuntimeError(f"All {n} iterations failed")

# Warn about partial failures
if failed_iterations:
    print(f"Warning: {len(failed_iterations)} of {n} iterations failed")
```

**Graceful Degradation:**
- Continues if some iterations succeed [line 424-427]()
- Only raises error if all fail [line 429-438]()
- Limits warning output to first 5 failures [line 443-446]()

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:415-467]()

---

## HTML Report Generation

### Single Run Reports

After `runCASSIA_subclusters()` completes, it automatically generates an HTML report:

```python
try:
    from CASSIA.reports.generate_reports import process_evaluation_csv
except ImportError:
    # Handle various import paths
    ...

csv_file = output_name if output_name.endswith('.csv') else output_name + '.csv'
if os.path.exists(csv_file):
    process_evaluation_csv(csv_file, overwrite=True, model_name=model)
```

### Batch Run Reports

For `runCASSIA_n_subcluster()`, generates individual reports plus an index:

```python
from CASSIA.reports.generate_reports import process_evaluation_csv, create_index_html

# Generate HTML report for each CSV
for csv_file in result_files:
    if os.path.exists(csv_file):
        process_evaluation_csv(csv_file, overwrite=True)

# Create an index.html summary
if result_files:
    output_dir = os.path.dirname(result_files[0]) or '.'
    create_index_html(result_files, output_dir)
    print(f"Batch HTML reports and index generated in {output_dir}")
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:294-305,448-467]()

---

## Integration with Model Settings

The subclustering agent integrates with the centralized model configuration system:

```mermaid
graph LR
    UserCall["runCASSIA_subclusters()<br/>model=None, temp=None"]
    
    CheckParams{"Model or<br/>temp None?"}
    
    GetDefaults["get_agent_default()<br/>('subclustering', provider)"]
    
    ModelSettings["ModelSettings<br/>model_settings.json"]
    
    AgentDefaults["Agent-Specific Defaults:<br/>subclustering: temp=0<br/>subclustering_n: temp=0.3"]
    
    ResolveModel["resolve_model_name()<br/>Handle aliases/tiers"]
    
    CallLLM["call_llm()<br/>with resolved model"]
    
    UserCall --> CheckParams
    CheckParams -->|Yes| GetDefaults
    CheckParams -->|No| ResolveModel
    GetDefaults --> ModelSettings
    ModelSettings --> AgentDefaults
    AgentDefaults --> ResolveModel
    ResolveModel --> CallLLM
    
    style GetDefaults fill:#fff4e1
    style ModelSettings fill:#e1f5ff
```

**Diagram: Configuration resolution flow**

**Configuration Hierarchy:**

1. **Explicit parameters** (highest priority)
2. **Agent defaults** from `get_agent_default("subclustering", provider)`
3. **Model aliases** resolved via `resolve_model_name()`
4. **Fallback values** (lowest priority)

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:37-56,275-281,332-337](), [CASSIA_python/CASSIA/core/model_settings.py:337-401]()

---

## Error Handling and Recovery

### Parsing Failures

When XML parsing fails, the agent saves raw output for debugging:

```python
if not rows:  # No successful parses
    raw_output_file = f"{output_name}.txt"
    with open(raw_output_file, "w") as f:
        f.write(results_str)
    
    raise RuntimeError(
        f"\n{'='*60}\n"
        f"SUBCLUSTERING FAILED - Could not parse LLM results\n"
        f"{'='*60}\n"
        f"Raw output saved to: {raw_output_file}\n"
        f"Expected XML format: <cluster id=\"1\"><celltype1>...</celltype1>...</cluster>\n"
        f"{'='*60}"
    )
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:242-254]()

### Batch Execution Failures

For `runCASSIA_n_subcluster()`:

```python
# Track failures per iteration
failed_iterations.append((i+1, str(exc)))

# Total failure check
if len(result_files) == 0 and len(failed_iterations) > 0:
    error_sample = failed_iterations[0][1][:200]
    raise RuntimeError(
        f"SUBCLUSTERING BATCH FAILED - All {n} iterations failed\n"
        f"Sample error: {error_sample}"
    )

# Partial failure warning
if failed_iterations:
    print(f"Warning: {len(failed_iterations)} of {n} iterations failed:")
    for iter_num, err in failed_iterations[:5]:  # Show first 5
        print(f"  - Iteration {iter_num}: {err[:80]}...")
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:415-446]()

---

## Usage Examples

### Basic Single Run

```python
import pandas as pd
from CASSIA.agents.subclustering import runCASSIA_subclusters

# Load subcluster markers
markers = pd.read_csv("cd8_subclusters.csv")

# Annotate with context
runCASSIA_subclusters(
    marker=markers,
    major_cluster_info="CD8+ T cell",
    output_name="cd8_subtypes",
    provider="openrouter",
    n_genes=50
)

# Output files:
# - cd8_subtypes.csv (structured results)
# - cd8_subtypes_report.html (interactive report)
```

### Uncertainty Quantification

```python
from CASSIA.agents.subclustering import runCASSIA_n_subcluster

# Run 5 independent iterations
runCASSIA_n_subcluster(
    n=5,
    marker=markers,
    major_cluster_info="Myeloid cell",
    base_output_name="myeloid_uncertainty",
    provider="openrouter",
    max_workers=3  # Parallel workers
)

# Output files:
# - myeloid_uncertainty_1.csv through myeloid_uncertainty_5.csv
# - Individual HTML reports for each iteration
# - index.html (summary page)
```

### Custom Model Configuration

```python
# Use a specific fast model
runCASSIA_subclusters(
    marker=markers,
    major_cluster_info="B cell",
    output_name="b_cell_subtypes",
    model="google/gemini-2.5-flash",  # Fast, cost-effective
    temperature=0,
    provider="openrouter"
)

# Use higher temperature for exploratory analysis
runCASSIA_n_subcluster(
    n=10,
    marker=markers,
    major_cluster_info="Fibroblast",
    base_output_name="fibroblast_exploration",
    model="anthropic/claude-sonnet-4.5",
    temperature=0.5,  # More variation
    provider="openrouter"
)
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:258-468]()

---

## Integration with Other Agents

### Comparison with Annotation Agent

| Aspect | Annotation Agent | Subclustering Agent |
|--------|-----------------|---------------------|
| **Purpose** | General cell type annotation | Context-aware sub-population analysis |
| **Context** | Tissue + species | Major cluster + tissue + species |
| **Input Scale** | Single cluster or batch | Multiple subclusters within one parent |
| **Output Detail** | Main + sub cell type | Two-level hierarchy specific to parent |
| **Use Case** | Initial clustering | Secondary refinement |

See [Annotation Agent](#8.1) for general annotation workflows.

### Relationship with Uncertainty Quantification

The `runCASSIA_n_subcluster()` function implements the same uncertainty quantification pattern as `runCASSIA_batch_n_times()`:

- Multiple independent iterations
- Parallel execution with ThreadPoolExecutor
- Consensus-based confidence assessment
- HTML report aggregation

See [Uncertainty Quantification](#8.5) for detailed methodology.

### Relationship with Merging Agent

Subclustering annotations can be further merged using the Merging Agent:

```python
# Step 1: Annotate subclusters
runCASSIA_subclusters(markers, "T cell", "t_cell_subtypes")

# Step 2: Merge related subtypes
from CASSIA.agents.merging import merge_annotations

merge_annotations(
    csv_path="t_cell_subtypes.csv",
    output_path="t_cell_merged.csv",
    detail_level="detailed"
)
```

See [Merging Agent](#8.7) for hierarchical grouping strategies.

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:1-598]()

---

## Best Practices

### 1. Provide Clear Major Cluster Context

```python
# Good - Specific and biological
major_cluster_info = "CD8+ effector memory T cell"

# Avoid - Too vague
major_cluster_info = "T cell"  # Too broad, may not constrain search space
```

### 2. Use Appropriate Number of Genes

```python
# Standard - Good balance
n_genes = 50  # Default, works for most cases

# High specificity needed
n_genes = 100  # More markers for complex populations

# Quick exploration
n_genes = 20  # Fewer genes for fast initial analysis
```

### 3. Choose Model Based on Scale

```python
# Small dataset (< 10 subclusters) - Use best model
runCASSIA_subclusters(
    marker=markers,
    major_cluster_info="CD4+ T cell",
    output_name="cd4_subtypes",
    model="anthropic/claude-sonnet-4.5"  # High quality
)

# Large dataset (> 20 subclusters) - Use fast model
runCASSIA_subclusters(
    marker=markers,
    major_cluster_info="Myeloid cell",
    output_name="myeloid_subtypes",
    model="google/gemini-2.5-flash"  # Fast and cost-effective
)
```

### 4. Uncertainty Quantification for Critical Decisions

```python
# When results will inform downstream experiments
runCASSIA_n_subcluster(
    n=5,  # Multiple runs for confidence
    marker=critical_subclusters,
    major_cluster_info="Cancer-associated fibroblast",
    base_output_name="caf_validation"
)
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:71-103,258-307,311-468]()

---

## Performance Considerations

### Token Usage Optimization

The agent uses two extraction modes to optimize token consumption:

| Mode | Function | Reasoning Detail | Use Case |
|------|----------|-----------------|----------|
| **Full** | `extract_subcluster_results_with_llm()` | Complete explanation | Single runs, detailed reports |
| **Brief** | `extract_subcluster_results_with_llm_multiple_output()` | Concise reason | Batch runs, cost optimization |

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:128-195]()

### Parallelization Strategy

```python
# Conservative - API rate limits
runCASSIA_n_subcluster(
    n=10,
    marker=markers,
    major_cluster_info="T cell",
    base_output_name="t_cell_analysis",
    max_workers=3  # Avoid rate limit errors
)

# Aggressive - Fast computation
runCASSIA_n_subcluster(
    n=10,
    marker=markers,
    major_cluster_info="T cell",
    base_output_name="t_cell_analysis",
    max_workers=10  # Maximum throughput
)
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:311-468]()

---

## Troubleshooting

### Common Issues and Solutions

**Issue: "Could not parse LLM results"**

**Cause:** LLM did not follow XML format instructions

**Solution:**
1. Check the raw output file saved by the agent: `{output_name}.txt`
2. Try a different model that follows instructions better
3. Reduce the number of subclusters processed simultaneously

```python
# Try with a more instruction-following model
runCASSIA_subclusters(
    marker=markers,
    major_cluster_info="CD8+ T cell",
    output_name="cd8_retry",
    model="anthropic/claude-sonnet-4.5"  # Better instruction following
)
```

---

**Issue: "All N iterations failed"**

**Cause:** Systemic problem (API key, network, model availability)

**Solution:**
1. Check API key configuration
2. Verify network connectivity
3. Test with a single run first: `runCASSIA_subclusters()`
4. Check provider status page

```python
# Test connection first
from CASSIA import runCASSIA

result, history, ref_info = runCASSIA(
    marker_list=["CD3D", "CD8A", "CD8B"],
    tissue="blood",
    species="human",
    provider="openrouter"
)
```

---

**Issue: Cluster IDs don't match original data**

**Cause:** DataFrame index vs. cluster column mismatch

**Solution:** Ensure first column contains cluster identifiers:

```python
# Correct format
df = pd.DataFrame({
    'cluster': ['subcluster_1', 'subcluster_2', 'subcluster_3'],
    'markers': ['GENE1,GENE2', 'GENE3,GENE4', 'GENE5,GENE6']
})

# The agent will preserve these cluster names in output
```

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:242-254,378-407,429-438]()

---