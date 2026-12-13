# Quality Scoring Agent

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py](CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_R/inst/python/CASSIA/core/model_settings.py](CASSIA_R/inst/python/CASSIA/core/model_settings.py)
- [CASSIA_R/inst/python/CASSIA/data/model_settings.json](CASSIA_R/inst/python/CASSIA/data/model_settings.json)
- [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py](CASSIA_R/inst/python/CASSIA/evaluation/scoring.py)
- [CASSIA_R/inst/python/CASSIA/reports/generate_reports.py](CASSIA_R/inst/python/CASSIA/reports/generate_reports.py)
- [CASSIA_python/CASSIA/agents/merging/merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_python/CASSIA/data/model_settings.json](CASSIA_python/CASSIA/data/model_settings.json)
- [CASSIA_python/CASSIA/evaluation/scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py)
- [CASSIA_python/CASSIA/reports/generate_reports.py](CASSIA_python/CASSIA/reports/generate_reports.py)
- [CASSIA_python/README.md](CASSIA_python/README.md)
- [CASSIA_python/logo.png](CASSIA_python/logo.png)
- [CASSIA_python/logo2.png](CASSIA_python/logo2.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/single-cluster-analysis.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/quality-scoring-and-report-generation.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/quality-scoring-and-report-generation.md)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/single-cluster-analysis.md](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/r/single-cluster-analysis.md)

</details>



## Purpose and Scope

The Quality Scoring Agent evaluates the reliability of cell type annotations produced by CASSIA's annotation pipeline. It assigns confidence scores (0-100) to each annotation by analyzing the reasoning, evidence, and marker gene usage in the annotation conversation history. This agent helps identify low-quality annotations that may need refinement through the [Annotation Boost Agent](#8.4).

For information about the initial annotation process, see [Annotation Agent](#8.1). For information about validation that occurs before scoring, see [Validation Agent](#8.2). For the complete pipeline that includes scoring, see [Pipeline Mode (Fast Mode)](#7.3).

---

## Overview

The Quality Scoring Agent operates as a post-processing step after batch annotation. It takes the results from `runCASSIA_batch` (a summary CSV and conversation JSON) and produces scored results with quality assessments for each cluster. The scoring focuses on:

- Correctness of cell type predictions
- Balanced consideration of multiple markers (not over-focusing on specific genes)
- Ability to capture the general biological picture
- Proper consideration of marker rank (earlier markers are more important)

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:1-140](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md:1-86]()

---

## Scoring Workflow

```mermaid
flowchart TD
    Input["Input Files<br/>(Summary CSV + Conversations JSON)"]
    AutoDetect["Auto-detect Conversations JSON<br/>_summary.csv → _conversations.json"]
    LoadData["Load Data<br/>pd.read_csv() + json.load()"]
    CheckScored["Check for Unscored Rows<br/>pd.isna(row['Score'])"]
    
    Input --> AutoDetect
    AutoDetect --> LoadData
    LoadData --> CheckScored
    
    CheckScored -->|"All scored"| EarlyReturn["Return DataFrame"]
    CheckScored -->|"Has unscored"| InitTracker["Initialize BatchProgressTracker"]
    
    InitTracker --> ParallelProc["Parallel Processing<br/>ThreadPoolExecutor(max_workers)"]
    
    ParallelProc --> ProcessRow["process_single_row()"]
    
    ProcessRow --> GetHistory["Extract Conversation History<br/>get_conversation_history_from_json()"]
    GetHistory --> CreatePrompt["Create Scoring Prompt<br/>prompt_creator_score()"]
    CreatePrompt --> CallLLM["Call LLM<br/>call_llm(provider, model, temperature=0)"]
    CallLLM --> Extract["Extract Score & Reasoning<br/>extract_score_and_reasoning()"]
    
    Extract --> CheckScore{"Score<br/>Extracted?"}
    CheckScore -->|"None"| Retry["Retry up to 3x"]
    Retry --> CreatePrompt
    CheckScore -->|"Valid"| UpdateDF["Update DataFrame<br/>results.loc[idx, 'Score']"]
    
    UpdateDF --> SaveIntermediate["Save Intermediate Results<br/>to_csv(output_file)"]
    
    SaveIntermediate --> CheckComplete{"All Rows<br/>Processed?"}
    CheckComplete -->|"No"| ProcessRow
    CheckComplete -->|"Yes"| GenReport{"generate_report<br/>== True?"}
    
    GenReport -->|"Yes"| HTMLReport["Generate HTML Report<br/>generate_batch_html_report_from_data()"]
    GenReport -->|"No"| ReturnDF["Return Scored DataFrame"]
    HTMLReport --> ReturnDF
    
    style ProcessRow fill:#e1f5ff
    style CreatePrompt fill:#fff4e1
    style CallLLM fill:#ffe1e1
    style Extract fill:#e1ffe1
```

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:314-533]()

---

## Main Components

### Core Function: `runCASSIA_score_batch`

The primary entry point for quality scoring that orchestrates the entire scoring process.

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `input_file` | str | Required | Path to summary CSV from `runCASSIA_batch` |
| `output_file` | str | None | Output path (auto-generates `{input}_scored.csv` if not provided) |
| `max_workers` | int | 4 | Number of parallel scoring threads |
| `model` | str | None | Model to use (uses agent default if None) |
| `temperature` | float | None | Sampling temperature (uses agent default if None) |
| `provider` | str | "openrouter" | LLM provider ("openai", "anthropic", "openrouter") |
| `max_retries` | int | 1 | Maximum retries for failed analyses |
| `generate_report` | bool | True | Whether to generate HTML report |
| `conversations_json_path` | str | None | Path to conversations JSON (auto-detected if None) |
| `reasoning` | str | None | Reasoning effort level ("low", "medium", "high") |

**Returns:** `pd.DataFrame` with added `Score` and `Scoring_Reasoning` columns.

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:314-348]()

### Conversation History Extraction

```mermaid
flowchart LR
    JSON["Conversations JSON<br/>{cluster_id: {annotations, validations, formatting}}"]
    Lookup["get_conversation_history_from_json()"]
    ClusterID["Cluster ID from CSV row"]
    
    ClusterID --> Lookup
    JSON --> Lookup
    
    Lookup --> Interleave["Interleave Annotations & Validations"]
    Interleave --> Format["Format with Section Headers<br/>=== Annotation Attempt N ===<br/>=== Validation N ===<br/>=== Formatting ==="]
    Format --> History["Complete Conversation History String"]
    
    style Lookup fill:#e1f5ff
```

**Function:** `get_conversation_history_from_json(conversations_data, cluster_name)`

Reconstructs the complete annotation conversation for a cluster by:
1. Looking up the cluster in the JSON data structure
2. Extracting annotations and validations lists
3. Interleaving them chronologically with section headers
4. Appending formatting output if present

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:49-80]()

### Prompt Construction

```mermaid
flowchart TD
    Input["Input Data"]
    Info["major_cluster_info<br/>(species + tissue)"]
    Markers["marker<br/>(comma-separated genes)"]
    History["annotation_history<br/>(conversation log)"]
    
    Input --> Info
    Input --> Markers
    Input --> History
    
    Info --> Prompt["prompt_creator_score()"]
    Markers --> Prompt
    History --> Prompt
    
    Prompt --> Template["Scoring Prompt Template"]
    
    Template --> Aspects["Evaluation Aspects:<br/>1. Correctness of annotations<br/>2. Balanced marker consideration<br/>3. General picture capture<br/>4. Marker rank consideration"]
    
    Template --> Format["Required Format:<br/>&lt;reasoning&gt;...&lt;/reasoning&gt;<br/>&lt;score&gt;0-100&lt;/score&gt;"]
    
    style Prompt fill:#fff4e1
```

The `prompt_creator_score` function generates a comprehensive evaluation prompt that instructs the LLM to:
- Analyze annotation correctness
- Check for balanced use of multiple markers
- Assess whether the annotation captures the general biological picture
- Verify proper consideration of marker importance (rank order)
- Provide structured output with reasoning and numerical score (0-100)

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:83-140]()

### Score and Reasoning Extraction

```mermaid
flowchart TD
    LLMResponse["LLM Response Text"]
    Extract["extract_score_and_reasoning()"]
    
    LLMResponse --> Extract
    
    Extract --> ScorePatterns["Score Extraction Patterns"]
    Extract --> ReasoningPatterns["Reasoning Extraction Patterns"]
    
    ScorePatterns --> SP1["&lt;score&gt;(\\d+)&lt;/score&gt;"]
    ScorePatterns --> SP2["Score: (\\d+)"]
    ScorePatterns --> SP3["(\\d+)/100"]
    ScorePatterns --> SP4["(\\d+)%"]
    
    ReasoningPatterns --> RP1["&lt;reasoning&gt;(.*?)&lt;/reasoning&gt;"]
    ReasoningPatterns --> RP2["Reasoning: (.*?)"]
    ReasoningPatterns --> RP3["Analysis: (.*?)"]
    
    SP1 --> ParseScore["Parse Integer Score"]
    RP1 --> ParseReason["Extract Reasoning Text"]
    
    ParseScore --> Tuple["Return (score, reasoning)"]
    ParseReason --> Tuple
    
    Tuple --> Fallback{"Both<br/>Extracted?"}
    Fallback -->|"No"| UseFull["Use Full Text as Reasoning"]
    Fallback -->|"Yes"| Done["Complete"]
    
    style Extract fill:#e1ffe1
```

**Function:** `extract_score_and_reasoning(text)`

Robust extraction that tries multiple patterns to handle different LLM response formats:
- **Score patterns:** XML tags, "Score: N", "N/100", "N%", etc.
- **Reasoning patterns:** XML tags, "Reasoning:", "Analysis:", "Evaluation:", etc.
- **Fallback:** Uses entire response text as reasoning if no specific pattern matches

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:143-203]()

---

## Input Requirements

### File Auto-Detection

The scoring agent automatically locates the conversations JSON file using pattern matching:

```mermaid
flowchart TD
    InputCSV["input_file<br/>(e.g., results_summary.csv)"]
    CheckProvided{"conversations_json_path<br/>Provided?"}
    
    InputCSV --> CheckProvided
    CheckProvided -->|"Yes"| UseProvided["Use Provided Path"]
    CheckProvided -->|"No"| StripExt["Strip .csv Extension"]
    
    StripExt --> Pattern1{"Ends with<br/>_summary?"}
    Pattern1 -->|"Yes"| Candidate1["{base}_conversations.json"]
    Pattern1 -->|"No"| Pattern2{"Ends with<br/>_scored?"}
    
    Pattern2 -->|"Yes"| Candidate2["{base}_conversations.json"]
    Pattern2 -->|"No"| Candidate3["{base}_conversations.json"]
    
    Candidate1 --> TryFiles["Try Each Candidate<br/>os.path.exists()"]
    Candidate2 --> TryFiles
    Candidate3 --> TryFiles
    
    TryFiles --> Found{"File<br/>Found?"}
    Found -->|"Yes"| LoadJSON["Load JSON<br/>json.load()"]
    Found -->|"No"| FallbackCSV["Fallback to CSV Column<br/>(backward compatibility)"]
    
    style TryFiles fill:#e1f5ff
```

**Supported patterns:**
- `{base}_summary.csv` → `{base}_conversations.json`
- `{base}_scored.csv` → `{base}_conversations.json` (for re-scoring)
- `{base}.csv` → `{base}_conversations.json`

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:349-384]()

### Required CSV Columns

The input CSV must contain these columns (flexible naming supported via `MARKER_COLUMN_OPTIONS`, `CLUSTER_ID_COLUMN_OPTIONS`):

| Column Purpose | Expected Names | Description |
|----------------|----------------|-------------|
| Cluster ID | "Cluster ID", "cluster", "Result ID" | Unique identifier for each cluster |
| Species | "Species" | Species name (e.g., "human", "mouse") |
| Tissue | "Tissue" | Tissue type (e.g., "blood", "brain") |
| Markers | Multiple options | Comma-separated marker gene list |

**Sources:** [CASSIA_R/inst/python/CASSIA/core/utils.py]() (referenced in imports), [CASSIA_python/CASSIA/evaluation/scoring.py:274-286]()

---

## Scoring Process Details

### Single Row Processing

```mermaid
flowchart TD
    RowData["Row Data<br/>(idx, row)"]
    Extract["Extract Components"]
    
    RowData --> Extract
    
    Extract --> Info["major_cluster_info<br/>=species + tissue"]
    Extract --> Markers["marker genes<br/>(from flexible column names)"]
    Extract --> ClusterID["cluster_name<br/>(for JSON lookup)"]
    
    ClusterID --> JSON{"Conversations<br/>JSON Available?"}
    JSON -->|"Yes"| GetFromJSON["get_conversation_history_from_json()"]
    JSON -->|"No"| GetFromCSV["Get from CSV column<br/>(backward compatibility)"]
    
    GetFromJSON --> History["annotation_history"]
    GetFromCSV --> History
    
    Info --> Score["score_single_analysis()"]
    Markers --> Score
    History --> Score
    
    Score --> LLM["call_llm(prompt, provider, model)"]
    LLM --> Response["LLM Response"]
    
    Response --> ExtractData["extract_score_and_reasoning()"]
    
    ExtractData --> Check{"Score<br/>is None?"}
    Check -->|"Yes & retries < 3"| Score
    Check -->|"No or retries == 3"| Return["Return (idx, score, reasoning)"]
    
    style Score fill:#ffe1e1
    style ExtractData fill:#e1ffe1
```

**Function:** `process_single_row(row_data, model, provider, conversations_data, reasoning)`

Processes a single cluster annotation:
1. Extracts species, tissue, markers from the CSV row
2. Retrieves conversation history (from JSON or CSV fallback)
3. Calls `score_single_analysis` with up to 3 retry attempts if score extraction fails
4. Returns tuple of (index, score, reasoning)

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:258-311]()

### LLM Call Configuration

**Model defaults from configuration:**
- OpenRouter: `anthropic/claude-sonnet-4.5` at temperature 0
- OpenAI: `gpt-5.1` at temperature 0  
- Anthropic: `claude-sonnet-4-5` at temperature 0

**Call parameters:**
- `max_tokens`: 4096 (ensures responses aren't truncated)
- `temperature`: 0 (deterministic scoring)
- `reasoning`: Optional effort level ("low", "medium", "high") for GPT-5 models

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:206-239](), [CASSIA_R/inst/python/CASSIA/data/model_settings.json:134-142]()

---

## Parallel Processing Architecture

```mermaid
flowchart TD
    Unscored["Unscored Rows List<br/>(filtered by pd.isna(Score))"]
    Tracker["BatchProgressTracker<br/>(total_to_score)"]
    
    Unscored --> Executor["ThreadPoolExecutor<br/>(max_workers=N)"]
    Tracker --> Executor
    
    Executor --> Submit["Submit Jobs<br/>executor.submit(process_with_retry)"]
    
    Submit --> Retry["Retry Logic Wrapper"]
    Retry --> Auth{"Authentication<br/>Error?"}
    Auth -->|"Yes"| FailFast["Fail Fast<br/>(no retry)"]
    Auth -->|"No"| Attempt{"Retry<br/>Attempts?"}
    
    Attempt -->|"< max_retries"| CallProc["process_single_row()"]
    Attempt -->|">= max_retries"| ReturnFail["Return Error"]
    
    CallProc --> Success{"Success?"}
    Success -->|"Yes"| Complete["tracker.complete_task()"]
    Success -->|"No"| Attempt
    
    Complete --> Lock["Acquire df_lock"]
    Lock --> Update["Update DataFrame<br/>results.loc[idx, 'Score']"]
    Update --> Save["Save Intermediate<br/>results.to_csv()"]
    Save --> Release["Release Lock"]
    
    Release --> CheckAll{"All<br/>Complete?"}
    CheckAll -->|"No"| Submit
    CheckAll -->|"Yes"| Final["tracker.finish()"]
    
    style Executor fill:#e1f5ff
    style Lock fill:#fff4e1
```

**Threading strategy:**
- Uses `ThreadPoolExecutor` (not `ProcessPoolExecutor`) for I/O-bound LLM API calls
- Thread-safe DataFrame updates via `threading.Lock()`
- Intermediate results saved after each completion
- Progress tracked via `BatchProgressTracker`

**Error handling:**
- Authentication errors (401, "API key", "authentication") trigger immediate fail-fast
- Other errors retry up to `max_retries` times with exponential backoff
- Failed analyses tracked separately for reporting
- Total failure (all clusters failed) raises `RuntimeError`

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:418-493]()

---

## Output Format

### Scored CSV Structure

The output CSV includes all original columns plus two new columns:

| Column | Type | Description |
|--------|------|-------------|
| `Score` | int/float | Quality score (0-100) |
| `Scoring_Reasoning` | str | Detailed explanation of the score |

### HTML Report Generation

```mermaid
flowchart LR
    ScoredDF["Scored DataFrame"]
    Check{"generate_report<br/>== True?"}
    
    ScoredDF --> Check
    
    Check -->|"Yes"| Convert["Convert to List of Dicts<br/>to_dict('records')"]
    Check -->|"No"| Skip["Skip Report"]
    
    Convert --> GenReport["generate_batch_html_report_from_data()"]
    GenReport --> HTML["Interactive HTML Report<br/>{output}_report.html"]
    
    HTML --> Features["Report Features:<br/>- Score distribution visualization<br/>- Cluster navigation<br/>- Conversation tooltips<br/>- Filtering by score range"]
    
    style GenReport fill:#e1f5ff
```

When `generate_report=True`, produces an interactive HTML report with:
- Score distribution charts
- Cluster-by-cluster navigation
- Hover tooltips showing conversation history
- Filtering and sorting capabilities
- Score-based color coding

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:505-527](), [CASSIA_python/CASSIA/reports/generate_reports.py:534-680]()

---

## Score Interpretation Guidelines

### Score Bands and Recommended Actions

| Score Range | Confidence Level | Interpretation | Recommended Action |
|-------------|------------------|----------------|--------------------|
| 90-100 | High | Strong evidence, balanced marker usage, captures biological picture well | Accept annotation as reliable |
| 76-89 | Good | Adequate evidence, generally trustworthy with minor issues | Generally acceptable, review if critical |
| <75 | Low | Weak evidence, over-reliance on few markers, or misses key biology | Run through Annotation Boost Agent |

### Score Evaluation Criteria

The scoring LLM evaluates annotations based on:

1. **Correctness**: Are the cell type predictions scientifically accurate?
2. **Marker Balance**: Is there balanced consideration of multiple markers, or over-focus on specific genes?
3. **Completeness**: Does the annotation capture the general biological picture?
4. **Marker Rank**: Are highly-ranked markers given appropriate weight?
5. **Evidence Quality**: Is reasoning backed by appropriate marker gene evidence?

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md:79-86](), [CASSIA_python/CASSIA/evaluation/scoring.py:114-125]()

---

## Integration with Pipeline Mode

```mermaid
flowchart TD
    Pipeline["runCASSIA_pipeline()"]
    Stage1["Stage 1: Annotation<br/>runCASSIA_batch()"]
    Stage2["Stage 2: Scoring<br/>runCASSIA_score_batch()"]
    
    Pipeline --> Stage1
    Stage1 --> Output1["summary.csv<br/>conversations.json"]
    Output1 --> Stage2
    
    Stage2 --> Scored["scored.csv with Score column"]
    Scored --> Check{"Score Check"}
    
    Check --> Filter["Filter by Threshold<br/>score < score_threshold"]
    Filter --> LowScores{"Clusters with<br/>Score < Threshold?"}
    
    LowScores -->|"Yes"| Stage3["Stage 3: Annotation Boost<br/>runCASSIA_annotationboost()"]
    LowScores -->|"No"| Stage4["Stage 4: Merging<br/>merge_annotations_all()"]
    
    Stage3 --> Refined["Refined annotations"]
    Refined --> Stage4
    Stage4 --> Final["FINAL_RESULTS.csv"]
    
    style Stage2 fill:#fff4e1
    style Check fill:#ffe1e1
```

In pipeline mode, scoring acts as a quality gate:
1. All clusters are scored after initial annotation
2. Scores are compared against `score_threshold` parameter (default 75)
3. Low-scoring clusters are automatically sent to Annotation Boost Agent
4. High-scoring clusters proceed directly to merging

**Key configuration:**
- `score_threshold`: Minimum score to bypass annotation boost (default 75)
- `generate_report=False`: Pipeline handles final report generation
- Scoring uses provider-specific defaults from model settings

**Sources:** [CASSIA_R/inst/python/CASSIA/core/main_function_code.py]() (referenced in pipeline), [CASSIA_R/inst/python/CASSIA/data/model_settings.json:113-131]()

---

## Configuration and Model Selection

### Agent Defaults

Model defaults are retrieved via `get_agent_default("scoring", provider)`:

```mermaid
flowchart LR
    Config["model_settings.json"]
    AgentDefaults["agent_defaults section"]
    
    Config --> AgentDefaults
    
    AgentDefaults --> OR["openrouter:<br/>anthropic/claude-sonnet-4.5<br/>temperature: 0"]
    AgentDefaults --> OAI["openai:<br/>gpt-5.1<br/>temperature: 0"]
    AgentDefaults --> ANT["anthropic:<br/>claude-sonnet-4-5<br/>temperature: 0"]
    
    OR --> Reason["Strong reasoning capability<br/>required for evaluation"]
    OAI --> Reason
    ANT --> Reason
```

**Why these models?**
- Scoring requires strong analytical and reasoning capabilities
- Models must evaluate complex multi-factor criteria
- Temperature 0 ensures consistent, deterministic scoring
- Premium models (Claude Sonnet, GPT-5.1) recommended for accuracy

**Override options:**
- Specify `model` parameter to override default
- Specify `temperature` parameter (though 0 is strongly recommended)
- Use tier shortcuts: "best", "balanced", "fast"
- Use provider aliases: "gpt", "claude", "sonnet"

**Sources:** [CASSIA_R/inst/python/CASSIA/data/model_settings.json:134-142](), [CASSIA_R/inst/python/CASSIA/core/model_settings.py:337-367]()

### Reasoning Parameter

For GPT-5 series models via OpenRouter, the `reasoning` parameter controls thinking depth:

```python
# Python format (dict or string)
reasoning = {"effort": "high"}  # or "high", "medium", "low"

# R format (string only)
reasoning = "high"  # or "medium", "low"
```

This parameter is normalized to dict format internally before passing to `call_llm()`.

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:224-236]()

---

## Progress Tracking and Monitoring

### BatchProgressTracker Integration

```mermaid
flowchart TD
    Init["BatchProgressTracker(total_to_score)"]
    
    Init --> Display["Display:<br/>Progress: 0/N completed | Active: 0 | Failed: 0"]
    
    Submit["Task Submitted"]
    Submit --> Start["tracker.start_task(cluster_id)"]
    Start --> UpdateActive["Active count++"]
    
    Complete["Task Completed"]
    Complete --> Finish["tracker.complete_task(cluster_id)"]
    Finish --> UpdateComplete["Completed count++"]
    Finish --> UpdateActive2["Active count--"]
    
    AllDone["All Tasks Done"]
    AllDone --> Final["tracker.finish()"]
    Final --> Summary["Print Summary:<br/>- Total rows<br/>- Successfully scored<br/>- Failed/Skipped"]
    
    style Init fill:#e1f5ff
```

**Console output example:**
```
Starting scoring of 50 rows with 4 parallel workers...

Progress: 12/50 completed | Active: 4 | Failed: 0
Progress: 25/50 completed | Active: 4 | Failed: 1
Progress: 50/50 completed | Active: 0 | Failed: 2

Summary:
Total rows: 50
Successfully scored: 48
Failed/Skipped: 2
```

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:414-502]()

### Failure Handling and Reporting

Failed analyses are tracked and reported:
- Each failure records cluster ID and error message
- Failures printed after completion with truncated error messages
- Total failure (all clusters failed) raises `RuntimeError` with sample error
- Partial failures allow continuation and partial results

**Sources:** [CASSIA_python/CASSIA/evaluation/scoring.py:477-493]()

---

## Usage Examples

### Basic Usage (Python)

```python
import CASSIA

# Score batch annotation results
scored_df = CASSIA.runCASSIA_score_batch(
    input_file="results_summary.csv",
    output_file="results_scored.csv",
    model="openai/gpt-5.1",
    provider="openrouter",
    max_workers=4
)

# Access scores
print(scored_df[['Cluster ID', 'Score', 'Scoring_Reasoning']])
```

### Basic Usage (R)

```R
library(CASSIA)

# Score batch annotation results
scored_df <- runCASSIA_score_batch(
    input_file = "results_summary.csv",
    output_file = "results_scored.csv",
    model = "openai/gpt-5.1",
    provider = "openrouter",
    max_workers = 4
)

# View scores
print(scored_df[, c('Cluster ID', 'Score', 'Scoring_Reasoning')])
```

### Advanced: Re-scoring with Different Model

```python
# Re-score existing results with a different model
scored_df = CASSIA.runCASSIA_score_batch(
    input_file="results_scored.csv",  # Already has Score column
    output_file="results_rescored.csv",
    model="anthropic/claude-sonnet-4.5",
    provider="openrouter"
)
# Only unscored rows will be processed
```

### Advanced: Custom Reasoning Effort

```python
# Use high reasoning effort for complex annotations
scored_df = CASSIA.runCASSIA_score_batch(
    input_file="complex_results_summary.csv",
    model="openai/gpt-5.1",
    provider="openrouter",
    reasoning="high"  # or {"effort": "high"}
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md:13-20](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/quality-scoring-and-report-generation.md:13-20]()

---