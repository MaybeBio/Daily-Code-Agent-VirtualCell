# Annotation Boost Agent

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
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/layout.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx](docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx](docs/cassia_javascript/cassia-web/app/agents/merging/page.tsx)
- [docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx](docs/cassia_javascript/cassia-web/app/agents/scoring/page.tsx)
- [docs/cassia_javascript/cassia-web/app/batch/page.tsx](docs/cassia_javascript/cassia-web/app/batch/page.tsx)
- [docs/cassia_javascript/cassia-web/app/pipeline/page.tsx](docs/cassia_javascript/cassia-web/app/pipeline/page.tsx)
- [docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx](docs/cassia_javascript/cassia-web/components/auth/AuthProvider.tsx)
- [docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx](docs/cassia_javascript/cassia-web/components/dashboard/UserDashboard.tsx)
- [docs/cassia_javascript/cassia-web/lib/supabase/types.ts](docs/cassia_javascript/cassia-web/lib/supabase/types.ts)
- [docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts](docs/cassia_javascript/cassia-web/lib/utils/storage-cleanup.ts)

</details>



## Purpose and Scope

The Annotation Boost Agent performs iterative refinement of cell type annotations through hypothesis-driven marker gene analysis. It is invoked when initial annotations receive quality scores below a configurable threshold (default: 75) in pipeline mode, or can be run independently for any annotation requiring deeper analysis. The agent implements an interactive loop where an LLM generates hypotheses, requests additional gene expression data, and refines conclusions based on accumulated evidence.

For initial cell type annotation without iterative refinement, see [Annotation Agent](#8.1). For quality assessment that determines when boost is needed, see [Quality Scoring Agent](#8.3). For pipeline integration that automatically triggers boost for low-scoring results, see [Pipeline Mode (Fast Mode)](#7.3).

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:1-1500](), [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:1-100]()

---

## Core Concept: Iterative Hypothesis Testing

The annotation boost agent differs from standard annotation by implementing a multi-round conversation where the LLM:

1. **Generates hypotheses** about cell type identity based on available markers
2. **Requests specific genes** to validate/refute hypotheses using `<check_genes>...</check_genes>` XML tags
3. **Receives expression data** for requested genes from the marker dataset
4. **Refines hypotheses** based on new evidence
5. **Repeats** until reaching a confident conclusion or maximum iterations

This iterative approach allows the agent to explore biological hypotheses systematically rather than making a single-pass determination.

**Workflow Diagram**

```mermaid
graph TD
    Start["Start Annotation Boost"] --> LoadHistory["summarize_conversation_history()"]
    LoadHistory --> SelectStrategy{"Search Strategy"}
    
    SelectStrategy -->|breadth| BreadthPrompt["prompt_hypothesis_generator()"]
    SelectStrategy -->|depth| DepthPrompt["prompt_hypothesis_generator_depth_first()"]
    
    BreadthPrompt --> InitialCall["call_llm()<br/>Initial Analysis"]
    DepthPrompt --> InitialCall
    
    InitialCall --> ParseGenes["extract_genes_to_check()"]
    ParseGenes --> CheckComplete{"Contains<br/>FINAL ANNOTATION?"}
    
    CheckComplete -->|Yes| ExtractFinal["extract_final_annotation()"]
    CheckComplete -->|No| FetchGenes["fetch_gene_expression_from_dataframe()"]
    
    FetchGenes --> FormatResponse["Format gene expression<br/>as text response"]
    FormatResponse --> NextCall["call_llm()<br/>with gene data"]
    NextCall --> CheckIterations{"Max iterations<br/>reached?"}
    
    CheckIterations -->|No| ParseGenes
    CheckIterations -->|Yes| ForceFinal["Force final annotation"]
    
    ExtractFinal --> SaveResults["Save to CSV/HTML"]
    ForceFinal --> SaveResults
    SaveResults --> End["End"]
```

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:241-877]()

---

## Search Strategies: Breadth vs Depth

The agent supports two distinct search strategies that fundamentally change how hypotheses are explored:

### Breadth-First Strategy

The breadth-first approach (`prompt_hypothesis_generator()`) evaluates multiple hypotheses simultaneously:

- **Multiple hypotheses**: Tests 2-3 competing cell type hypotheses in parallel
- **Broad coverage**: Checks markers across different hypotheses to rule out alternatives
- **Quick convergence**: Rapidly narrows down possibilities through elimination
- **Default behavior**: Used when `search_strategy='breadth'`

Key characteristics from the prompt:
- "Design up to 3 follow-up checks (cell types or biological hypotheses)"
- Tests multiple competing hypotheses simultaneously
- Broad marker coverage across hypotheses

### Depth-First Strategy

The depth-first approach (`prompt_hypothesis_generator_depth_first()`) focuses intensively on one hypothesis:

- **Single hypothesis**: Examines ONE specific hypothesis at a time
- **Deep investigation**: Drills down into subtypes, activation states, functional variants
- **Thorough validation**: Checks both positive and negative markers for definitive confirmation
- **Systematic pivot**: Only moves to next hypothesis if current one is definitively refuted

Key characteristics from the prompt:
- "Examine ONE specific hypothesis at a time and dive deep"
- "Go DEEP rather than broad"
- Requires at least 2 rounds of gene checking before conclusion
- Never says "FINAL ANNOTATION COMPLETED" immediately after gene request

**Strategy Comparison Table**

| Aspect | Breadth-First | Depth-First |
|--------|---------------|-------------|
| Hypotheses tested | 2-3 simultaneously | 1 at a time |
| Marker checking | Broad coverage | Deep validation |
| Convergence speed | Faster | Slower but thorough |
| Best for | Clear alternatives | Complex/ambiguous cases |
| Minimum rounds | 1 | 2 (enforced) |
| Prompt function | `prompt_hypothesis_generator()` | `prompt_hypothesis_generator_depth_first()` |

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:139-240, 242-460]()

---

## Implementation Architecture

### Core Functions

**Main Entry Points**

```mermaid
graph TB
    subgraph "Public API"
        RCA["runCASSIA_annotationboost()"]
        RCA_Task["runCASSIA_annotationboost_additional_task()"]
        IMA["iterative_marker_analysis()"]
    end
    
    subgraph "Internal Functions"
        SCH["summarize_conversation_history()"]
        PHG["prompt_hypothesis_generator()"]
        PHGD["prompt_hypothesis_generator_depth_first()"]
        EGC["extract_genes_to_check()"]
        FGE["fetch_gene_expression_from_dataframe()"]
        EFA["extract_final_annotation()"]
    end
    
    subgraph "LLM Integration"
        CallLLM["call_llm()<br/>from llm_utils"]
        AgentDefault["get_agent_default()<br/>from model_settings"]
    end
    
    subgraph "Gene ID Handling"
        ConvertGenes["convert_gene_ids()<br/>from gene_id_converter"]
    end
    
    RCA --> IMA
    RCA_Task --> IMA
    IMA --> SCH
    IMA --> PHG
    IMA --> PHGD
    IMA --> EGC
    IMA --> FGE
    IMA --> EFA
    
    SCH --> CallLLM
    PHG --> CallLLM
    PHGD --> CallLLM
    IMA --> CallLLM
    IMA --> AgentDefault
    FGE --> ConvertGenes
```

**Function Responsibilities**

| Function | Purpose | Key Parameters |
|----------|---------|----------------|
| `iterative_marker_analysis()` | Main orchestration loop | `search_strategy`, `max_iterations`, `provider`, `model` |
| `summarize_conversation_history()` | Compress prior annotation history | `full_history`, `provider`, `model` |
| `prompt_hypothesis_generator()` | Generate breadth-first prompt | `major_cluster_info`, `comma_separated_genes`, `annotation_history` |
| `prompt_hypothesis_generator_depth_first()` | Generate depth-first prompt | Same as above |
| `extract_genes_to_check()` | Parse `<check_genes>` tags from LLM | `response_text` |
| `fetch_gene_expression_from_dataframe()` | Retrieve expression for requested genes | `marker_df`, `gene_list` |
| `extract_final_annotation()` | Parse final annotation after "FINAL ANNOTATION COMPLETED" | `full_conversation` |

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:27-95, 96-240, 461-877]()

---

## Iterative Loop Mechanism

### Conversation Flow

The iterative loop maintains a message history that grows with each round:

**Conversation Structure**

```mermaid
stateDiagram-v2
    [*] --> Initialize
    Initialize --> Round1: Initial prompt with<br/>marker genes + history
    
    Round1 --> Parse1: LLM response
    Parse1 --> CheckFinal1: Check for<br/>"FINAL ANNOTATION COMPLETED"
    
    CheckFinal1 --> Extract: Found
    CheckFinal1 --> ExtractGenes1: Not found
    
    ExtractGenes1 --> FetchData1: Parse <check_genes>
    FetchData1 --> Round2: Append gene expression<br/>data to conversation
    
    Round2 --> Parse2: LLM response
    Parse2 --> CheckFinal2: Check for final
    
    CheckFinal2 --> Extract: Found
    CheckFinal2 --> ExtractGenes2: Not found
    
    ExtractGenes2 --> FetchData2: Parse <check_genes>
    FetchData2 --> Round3: Continue...
    
    Round3 --> MaxCheck: ...
    MaxCheck --> Extract: Max iterations
    MaxCheck --> Continue: Continue loop
    
    Extract --> [*]
```

### Message History Structure

Each iteration appends to the conversation history:

1. **Initial message** (Round 0):
   - System role with prompt (breadth or depth strategy)
   - Context: cluster info, top markers, prior annotation summary

2. **LLM hypothesis** (Round N, assistant):
   - Analysis of current evidence
   - Hypothesis statement
   - `<check_genes>GENE1,GENE2,GENE3</check_genes>` request
   - `<reasoning>Why these genes...</reasoning>` explanation

3. **Gene expression response** (Round N, user):
   - Formatted expression data for requested genes
   - Expression values: "highly expressed", "moderately expressed", "lowly expressed", "not detected"

4. **Refined hypothesis** (Round N+1, assistant):
   - Analysis of new gene data
   - Updated hypothesis or pivot
   - Either: new `<check_genes>` OR "FINAL ANNOTATION COMPLETED"

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:578-820]()

---

## Gene Checking System

### XML Tag Parsing

The agent uses XML tags for structured gene requests:

**Format Requirements** (from prompts):
```xml
<check_genes>GENE1,GENE2,GENE3</check_genes>
```

**Critical formatting rules**:
- Only official gene symbols inside tags
- Comma-separated, no spaces after commas
- No newlines within the tag content
- No numbering or commentary inside tags

**Extraction Implementation**

The `extract_genes_to_check()` function uses regex to parse genes:

```python
# Pattern: <check_genes>...</check_genes>
genes_match = re.search(r'<check_genes>(.*?)</check_genes>', response_text, re.DOTALL | re.IGNORECASE)
```

Then splits on commas and cleans:
```python
genes = [gene.strip() for gene in genes_str.split(',')]
```

### Gene Expression Retrieval

**Data Flow Diagram**

```mermaid
sequenceDiagram
    participant LLM as LLM
    participant Parser as extract_genes_to_check()
    participant Converter as convert_gene_ids()
    participant Fetcher as fetch_gene_expression_from_dataframe()
    participant DataFrame as marker_df
    
    LLM->>Parser: Response with<br/><check_genes>TP53,KRAS</check_genes>
    Parser->>Parser: Extract: ["TP53", "KRAS"]
    Parser->>Converter: Convert symbols if needed
    Converter->>Fetcher: Validated gene list
    Fetcher->>DataFrame: Query expression values
    DataFrame->>Fetcher: avg_log2FC values
    Fetcher->>Fetcher: Classify expression levels
    Fetcher->>LLM: "TP53: highly expressed (FC=4.5)<br/>KRAS: not detected"
```

### Expression Level Classification

The `fetch_gene_expression_from_dataframe()` function classifies expression:

| avg_log2FC Range | Classification |
|------------------|----------------|
| ≥ 2.0 | "highly expressed" |
| 1.0 - 1.99 | "moderately expressed" |
| 0.5 - 0.99 | "lowly expressed" |
| < 0.5 or not found | "not detected" |

Gene ID conversion is automatic - the function handles Ensembl/Entrez IDs and converts them to symbols before lookup.

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:461-577, 821-877]()

---

## Integration Points

### Pipeline Integration

**Automatic Triggering in runCASSIA_pipeline()**

```mermaid
graph LR
    Annotation["runCASSIA_batch()"] --> Scoring["runCASSIA_score_batch()"]
    Scoring --> CheckScore{"Score >= threshold?"}
    
    CheckScore -->|Yes| Skip["Skip boost<br/>High quality"]
    CheckScore -->|No| Filter["Filter low-scoring<br/>clusters"]
    
    Filter --> Boost["runCASSIA_annotationboost()<br/>for each low cluster"]
    Boost --> Replace["Replace original<br/>annotations"]
    
    Skip --> Merge["Optional:<br/>merge_annotations()"]
    Replace --> Merge
    Merge --> Final["Final results"]
```

**Code Location**: [CASSIA_python/CASSIA/engine/tools_function.py:2500-2900]()

The pipeline calls boost when:
- `score_threshold` parameter is set (default 75)
- Any cluster's quality score < threshold
- Only boosts the low-scoring clusters, keeps others

### Standalone Usage

Can be invoked directly for any annotation requiring deeper analysis:

**Python**:
```python
from CASSIA import runCASSIA_annotationboost

results = runCASSIA_annotationboost(
    major_cluster_info="Human PBMC T cells",
    marker=marker_dataframe,
    annotation_history=prior_analysis_text,
    num_iterations=5,
    search_strategy='depth',
    provider='openrouter',
    model='anthropic/claude-sonnet-4.5'
)
```

**R**:
```r
library(CASSIA)

results <- runCASSIA_annotationboost(
  major_cluster_info = "Human PBMC T cells",
  marker = marker_dataframe,
  annotation_history = prior_analysis_text,
  num_iterations = 5L,
  search_strategy = 'depth'
)
```

Sources: [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py:1100-1300]()

---

## Web UI Interface

### Page Structure

The web interface at `/agents/annotation-boost` provides a browser-based interface for annotation boost analysis.

**Component Architecture**

```mermaid
graph TB
    Page["page.tsx<br/>AnnotationBoostPage"] --> FileUpload["File Upload<br/>useDropzone hooks"]
    Page --> ModelSelector["AgentModelSelector<br/>Provider/Model selection"]
    Page --> ApiKeyInput["API Key Management<br/>Load/Test functionality"]
    Page --> HistorySource["History Source Selection<br/>CSV extraction vs Manual"]
    
    FileUpload --> ConvFile["Conversation CSV<br/>onConversationDrop()"]
    FileUpload --> MarkerFile["Marker CSV<br/>onMarkerDrop()"]
    
    HistorySource --> ExtractHistory["extractConversationForCluster()<br/>from annotationBoost.ts"]
    HistorySource --> ManualInput["Manual text input"]
    
    Page --> RunButton["handleRunAnalysis()"]
    RunButton --> IterativeAnalysis["iterativeMarkerAnalysis()<br/>from annotationBoost.ts"]
    IterativeAnalysis --> SummaryReport["generateSummaryReport()<br/>HTML output"]
```

### Key Features

**Dual History Input Modes**:
1. **CSV extraction**: Upload conversation history CSV, select cluster column, extract specific cluster's history
2. **Manual input**: Directly paste annotation history text

**Cluster Selection Workflow**:
```typescript
// Automatically load clusters when CSV uploaded
useEffect(() => {
  if (conversationData && selectedClusterColumn) {
    loadClusters(); // getAvailableClusters()
  }
}, [conversationData, selectedClusterColumn]);

// Auto-extract when cluster selected
useEffect(() => {
  if (conversationData && selectedCluster && selectedClusterColumn) {
    extractConversation(); // extractConversationForCluster()
  }
}, [selectedCluster]);
```

**Analysis Parameters** (from UI state):
- `majorClusterInfo`: Sample context (e.g., "Human PBMC")
- `numIterations`: 1-5 iterations (slider)
- `searchStrategy`: 'breadth' or 'depth' (dropdown)
- `provider`, `model`: Via `AgentModelSelector`
- `reasoningEffort`: Optional reasoning parameter

**Example Data Loading**:

The page includes `loadExampleData()` function that fetches:
- `/examples/cassia_analysis_full.csv` - Conversation history
- `/examples/batch_raw_seurat_example.csv` - Marker data

With fallback embedded data if files unavailable.

Sources: [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:1-1200]()

---

## Configuration Options

### Parameters

**Core Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `major_cluster_info` | str | required | Context about the cell cluster (tissue/species) |
| `marker` | DataFrame | required | Marker gene data with expression values |
| `annotation_history` | str | required | Prior annotation/analysis text for context |
| `num_iterations` | int | 5 | Maximum number of hypothesis-testing rounds |
| `search_strategy` | str | 'breadth' | 'breadth' or 'depth' search mode |
| `provider` | str | 'openrouter' | LLM provider ('openrouter', 'openai', 'anthropic', URL) |
| `model` | str | None | Model name (uses agent default if None) |
| `temperature` | float | None | Generation temperature (uses agent default if None) |
| `reasoning` | str/dict | None | Reasoning effort for supported models ('low', 'medium', 'high') |

**Advanced Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `additional_task` | str | None | Extra instructions to append to prompt |
| `n_genes` | int | 20 | Number of top marker genes to include in initial prompt |
| `comma_separated_genes` | str | None | Pre-formatted gene list (overrides n_genes extraction) |
| `output_strategy` | str | 'per_iteration' | Report format: 'per_iteration' or 'all_together' |

### Agent Defaults

The annotation boost agent uses provider-specific defaults from `model_settings.py`:

**Agent Default Lookup**

```python
defaults = get_agent_default("annotation_boost", provider)
# Returns: {"model": "...", "temperature": 0}
```

**Default Models by Provider**:
- **OpenRouter**: `anthropic/claude-sonnet-4.5` (temp: 0)
- **OpenAI**: `gpt-5.1` (temp: 0)
- **Anthropic**: `claude-sonnet-4-5` (temp: 0)

Temperature is always 0 for consistent, deterministic hypothesis generation.

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:42-47, 1100-1150](), [CASSIA_python/CASSIA/core/model_settings.py:200-250]()

---

## Output and Results

### Conversation Messages

The `iterative_marker_analysis()` function returns:

```python
{
    'final_annotation': str,  # Extracted final conclusion
    'messages': List[Dict],   # Full conversation history
    'num_iterations': int,    # Actual iterations completed
    'reasoning': str         # Final reasoning explanation
}
```

**Message Format**:
```python
{
    'role': 'user' | 'assistant',
    'content': str,
    'timestamp': str  # Optional
}
```

### HTML Report Generation

The `generateSummaryReport()` function (web) or similar creates formatted HTML output:

**Report Sections**:
1. **Analysis Summary**
   - Cluster information
   - Search strategy used
   - Total iterations
   - Model/provider details

2. **Iteration Details**
   - Each round's hypothesis
   - Genes requested (parsed from `<check_genes>`)
   - Gene expression results received
   - Reasoning provided (`<reasoning>` tags)

3. **Final Annotation**
   - Cell type determination
   - Confidence level
   - Key supporting markers
   - Alternative possibilities (if any)

**Download Options**:
- HTML report (interactive, with conversation history)
- CSV results (structured annotations)
- JSON conversation log (raw messages)

### Output File Naming

When called from pipeline mode:
```
{output_name}_annotationboost_{cluster_id}.csv
{output_name}_annotationboost_{cluster_id}.html
```

Standalone mode:
```
{output_name}_boosted.csv
{output_name}_boosted_report.html
```

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:900-1100](), [docs/cassia_javascript/cassia-web/app/agents/annotation-boost/page.tsx:440-456]()

---

## Conversation History Summarization

### Purpose

Before starting iterative analysis, the agent may need to process long prior annotation histories. The `summarize_conversation_history()` function uses an LLM to compress lengthy histories into concise summaries.

**Summarization Prompt Structure**:

```
You are a specialized scientific summarization agent...

Extract and summarize the key information:
1. Previously Identified Cell Type
2. Key Supporting Markers
3. Alternative Hypotheses
4. Remaining Uncertainties

Aim for 150-300 words.
```

**Fallback Behavior**:

If summarization fails (API error, etc.), the function:
1. Catches the exception
2. Prints warning
3. Returns truncated original text (first 2000 chars) with note

This ensures the analysis can continue even if summarization isn't possible.

**Usage in Main Function**:

```python
# Before iteration loop
if annotation_history and len(annotation_history) > 2000:
    annotation_history = summarize_conversation_history(
        full_history=annotation_history,
        provider=provider,
        model=model,
        temperature=temperature,
        reasoning=reasoning
    )
```

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:27-94]()

---

## Error Handling and Edge Cases

### Gene Request Validation

**Missing Gene Check**: If LLM doesn't provide `<check_genes>` tags but also doesn't conclude:
- Parser returns empty list
- System appends "No genes requested" message
- Next iteration can try again

**Invalid Gene Symbols**: 
- `convert_gene_ids()` validates against mygene API
- Unknown genes marked as "not detected"
- Analysis continues with available data

### Iteration Limits

**Max Iterations Reached**:
```python
if iteration >= max_iterations:
    # Force final annotation
    final_annotation = extract_final_annotation(full_conversation)
    if not final_annotation:
        # Use last response as final
        final_annotation = messages[-1]['content']
```

**Premature Conclusion Detection**:

The depth-first prompt explicitly prevents:
```
CRITICAL: After proposing genes to check, STOP and WAIT
DO NOT say "FINAL ANNOTATION COMPLETED" until you have 
received and analyzed gene expression data
```

This prevents the LLM from concluding before seeing results.

### Empty Marker Data

If `fetch_gene_expression_from_dataframe()` finds no matching genes:
```python
if len(found_genes) == 0:
    return "None of the requested genes were found in the dataset."
```

This informs the LLM that the genes aren't available, allowing it to pivot strategy.

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:461-577, 700-820]()

---