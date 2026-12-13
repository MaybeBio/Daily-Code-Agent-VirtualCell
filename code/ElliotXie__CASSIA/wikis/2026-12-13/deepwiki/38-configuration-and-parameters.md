# Configuration and Parameters

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R)
- [CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc)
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



This page provides a comprehensive reference for all configuration options and parameters in CASSIA. It covers model settings, API authentication, analysis parameters, performance tuning, and quality control thresholds used across CASSIA's multi-agent annotation framework.

For information about data formats (input/output files), see [Data Formats](#10). For details about the model settings system architecture, see [Model Settings System](#9.2).

---

## Configuration Architecture Overview

CASSIA's configuration system operates at three levels: **system-level settings** (API keys, environment setup), **analysis parameters** (per-function configuration), and **model settings** (centralized model selection and agent defaults).

```mermaid
graph TB
    subgraph "User Configuration Layer"
        EnvVars["Environment Variables<br/>OPENAI_API_KEY<br/>ANTHROPIC_API_KEY<br/>OPENROUTER_API_KEY"]
        FunctionParams["Function Parameters<br/>model, temperature<br/>tissue, species<br/>max_workers, etc."]
        ExplicitKeys["Explicit API Key Setting<br/>set_api_key()<br/>setLLMApiKey()"]
    end
    
    subgraph "Configuration Processing Layer"
        ModelSettings["ModelSettings Class<br/>model_settings.py<br/>resolve_model_name()<br/>get_agent_default()"]
        Validation["Input Validation<br/>validation.py<br/>validate_runCASSIA_inputs()<br/>validate_runCASSIA_batch_inputs()"]
        DefaultResolution["Default Value Resolution<br/>None → defaults<br/>Tier mapping<br/>Alias resolution"]
    end
    
    subgraph "Runtime Configuration"
        AgentConfig["Agent Configuration<br/>Per-agent model<br/>Per-agent temperature<br/>Provider routing"]
        ParallelConfig["Parallel Execution Config<br/>ThreadPoolExecutor<br/>max_workers<br/>BatchProgressTracker"]
        QualityConfig["Quality Control Config<br/>validator_involvement<br/>score_threshold<br/>max_retries"]
    end
    
    EnvVars --> AgentConfig
    FunctionParams --> Validation
    ExplicitKeys --> AgentConfig
    Validation --> DefaultResolution
    DefaultResolution --> ModelSettings
    ModelSettings --> AgentConfig
    FunctionParams --> ParallelConfig
    FunctionParams --> QualityConfig
    
    AgentConfig --> LLMCalls["LLM API Calls<br/>call_llm()<br/>OpenAI/Anthropic/OpenRouter"]
```

**Sources:** [CASSIA_R/R/annotator.R:1-1572](), [CASSIA_R/inst/python/tools_function.py:1-100]()

---

## Parameter Categories

CASSIA parameters fall into six functional categories:

| Category | Purpose | Key Parameters | Typical Use Cases |
|----------|---------|----------------|-------------------|
| **Model Selection** | Choose LLM models for analysis | `model`, `provider`, `reasoning` | Balance quality vs. speed |
| **Authentication** | API access credentials | `api_key`, environment variables | Initial setup, multi-provider |
| **Analysis Context** | Domain-specific information | `tissue`, `species`, `additional_info` | Guide annotation accuracy |
| **Quality Control** | Validation and scoring thresholds | `validator_involvement`, `score_threshold`, `max_retries` | Ensure annotation reliability |
| **Performance Tuning** | Parallelization and efficiency | `max_workers`, `batch_size` | Optimize runtime |
| **Data Processing** | Gene selection and ranking | `n_genes`, `ranking_method`, `ascending` | Control input data |

---

## Common Parameters Across Functions

These parameters are consistent across `runCASSIA()`, `runCASSIA_batch()`, and `runCASSIA_pipeline()`:

### Model and Provider Configuration

```mermaid
graph LR
    User["User Specifies"] --> ModelParam["model parameter"]
    User --> ProviderParam["provider parameter"]
    
    ModelParam --> Resolution["resolve_model_name()"]
    ProviderParam --> Resolution
    
    Resolution --> Exact["Exact model ID<br/>e.g., openai/gpt-5.1"]
    Resolution --> Tier["Tier shortcut<br/>best/balanced/fast"]
    Resolution --> Alias["Model alias<br/>gpt/claude/gemini"]
    
    Exact --> APICall["call_llm()"]
    Tier --> APICall
    Alias --> APICall
    
    ProviderParam --> RouterLogic["Provider Routing"]
    RouterLogic --> OpenRouter["openrouter → OpenRouter API"]
    RouterLogic --> OpenAI["openai → OpenAI Direct"]
    RouterLogic --> Anthropic["anthropic → Anthropic Direct"]
    RouterLogic --> Custom["http... → Custom Base URL"]
```

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model` | String | `"anthropic/claude-sonnet-4.5"` | LLM model identifier. Can be exact ID, tier shortcut (`best`, `balanced`, `fast`), or alias (`gpt`, `claude`, `gemini`) |
| `provider` | String | `"openrouter"` | API provider: `"openrouter"`, `"openai"`, `"anthropic"`, or custom base URL starting with `http` |
| `temperature` | Float | `0` | Output randomness (0 = deterministic, 1 = creative). **Recommended: keep at 0** for reproducible annotations |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:92-115](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:89-116]()

### Analysis Context Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `tissue` | String | **Required** | Tissue type (e.g., `"brain"`, `"blood"`, `"lung"`). Guides cell type annotation by tissue context |
| `species` | String | **Required** | Species (e.g., `"human"`, `"mouse"`). Affects gene nomenclature and cell type databases |
| `additional_info` | String | `None` (Python) / `NULL` (R) | Optional experimental context. Examples: `"Samples were antibody-treated"`, `"Focus on immune infiltration"` |

**Usage Example:**

```python
# Python
CASSIA.runCASSIA_batch(
    marker=markers,
    model="anthropic/claude-sonnet-4.5",
    tissue="tumor",
    species="human",
    additional_info="Tumor microenvironment, focus on distinguishing cancer vs immune cells",
    provider="openrouter"
)
```

```r
# R
runCASSIA_batch(
    marker=markers,
    model="anthropic/claude-sonnet-4.5",
    tissue="tumor",
    species="human",
    additional_info="Tumor microenvironment, focus on distinguishing cancer vs immune cells",
    provider="openrouter"
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:133-143](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:134-139]()

### Quality Control Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `validator_involvement` | String | `"v1"` | Validation strictness. `"v1"` = moderate (faster), `"v0"` = high strictness (slower, more thorough) |
| `max_retries` | Integer | `1` | Maximum retry attempts for failed API calls. Helps handle transient network issues |

**Validator Involvement Comparison:**

```mermaid
graph TD
    Annotation["Annotation Result"] --> ValidatorCheck{validator_involvement?}
    
    ValidatorCheck -->|v1 moderate| V1["coupling_validator_system_v1<br/>Focus on marker consistency<br/>Flag major conflicts"]
    ValidatorCheck -->|v0 strict| V0["coupling_validator_system_v0<br/>Comprehensive validation<br/>Detailed feedback loop"]
    
    V1 --> Pass1{Validation?}
    V0 --> Pass0{Validation?}
    
    Pass1 -->|PASSED| Format1["Formatting Agent"]
    Pass1 -->|FAILED| Refine1["Refinement Loop<br/>1-2 iterations"]
    
    Pass0 -->|PASSED| Format0["Formatting Agent"]
    Pass0 -->|FAILED| Refine0["Refinement Loop<br/>2-3 iterations"]
    
    Refine1 --> Pass1
    Refine0 --> Pass0
    
    Format1 --> Output["Final Output"]
    Format0 --> Output
```

**Sources:** [CASSIA_R/inst/python/main_function_code.cpython-310.pyc:1-100](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:109-115]()

---

## Reasoning Parameter (GPT-5 Extended Thinking)

The `reasoning` parameter enables extended reasoning for GPT-5 series models via OpenRouter, allowing models to "think" longer before responding.

### Configuration

| Parameter | Type | Default | Valid Values | Description |
|-----------|------|---------|--------------|-------------|
| `reasoning` | String or Dict | `None` | `"low"`, `"medium"`, `"high"` or `{"effort": "high"}` (Python only) | Reasoning depth for GPT-5 models. **Only works with OpenRouter provider** |

### Format Differences

**Python:**
```python
# String format (both Python and R)
reasoning = "high"

# Dictionary format (Python only)
reasoning = {"effort": "high"}
```

**R:**
```r
# String format only
reasoning = "high"
```

### Effect on Analysis

```mermaid
graph LR
    NoReasoning["reasoning = NULL/None<br/>Standard mode"] --> StandardCall["Standard LLM call<br/>Immediate response"]
    
    LowReasoning["reasoning = 'low'<br/>~1-2 min thinking"] --> GPT5Call1["GPT-5 extended reasoning<br/>Shallow exploration"]
    
    MediumReasoning["reasoning = 'medium'<br/>~3-5 min thinking"] --> GPT5Call2["GPT-5 extended reasoning<br/>Moderate depth"]
    
    HighReasoning["reasoning = 'high'<br/>~5-10 min thinking"] --> GPT5Call3["GPT-5 extended reasoning<br/>Deep analysis"]
    
    StandardCall --> Result["Annotation Result"]
    GPT5Call1 --> Result
    GPT5Call2 --> Result
    GPT5Call3 --> Result
    
    Result --> QualityTrend["Quality: high > medium > low > standard"]
```

### Usage Examples

**Single cluster analysis:**
```python
# Python
result, history, _ = CASSIA.runCASSIA(
    model="openai/gpt-5.1",
    provider="openrouter",
    reasoning="high",  # or {"effort": "high"}
    marker_list=markers,
    tissue="brain",
    species="human"
)
```

```r
# R
result <- runCASSIA(
    model="openai/gpt-5.1",
    provider="openrouter",
    reasoning="high",
    marker_list=markers,
    tissue="brain",
    species="human"
)
```

**Batch processing with reasoning:**
```python
CASSIA.runCASSIA_batch(
    marker=markers,
    model="openai/gpt-5.1",
    provider="openrouter",
    reasoning="medium",
    tissue="brain",
    species="human",
    output_name="batch_with_reasoning"
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:114](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:110](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md:53]()

---

## Parallel Processing Configuration

CASSIA uses `ThreadPoolExecutor` for parallel cluster analysis. The `max_workers` parameter controls parallelization.

### Configuration

| Parameter | Type | Default | Recommended Range | Description |
|-----------|------|---------|-------------------|-------------|
| `max_workers` | Integer | `4` (batch mode) / `6` (pipeline mode) | 2-16 | Number of parallel worker threads. **Recommend ~75% of CPU cores** |

### Parallel Execution Architecture

```mermaid
graph TB
    Input["Input: N clusters<br/>marker data"] --> Executor["ThreadPoolExecutor<br/>max_workers threads"]
    
    Executor --> Worker1["Worker Thread 1<br/>Cluster A"]
    Executor --> Worker2["Worker Thread 2<br/>Cluster B"]
    Executor --> Worker3["Worker Thread 3<br/>Cluster C"]
    Executor --> WorkerN["Worker Thread N<br/>Cluster ..."]
    
    Worker1 --> API1["call_llm()<br/>Annotation Agent"]
    Worker2 --> API2["call_llm()<br/>Annotation Agent"]
    Worker3 --> API3["call_llm()<br/>Annotation Agent"]
    WorkerN --> APIN["call_llm()<br/>Annotation Agent"]
    
    API1 --> Tracker["BatchProgressTracker<br/>Monitor progress"]
    API2 --> Tracker
    API3 --> Tracker
    APIN --> Tracker
    
    Tracker --> Results["Aggregated Results<br/>DataFrame"]
```

### Performance Guidelines

| Scenario | Recommended `max_workers` | Rationale |
|----------|---------------------------|-----------|
| **Development/Testing** | 2-4 | Easier debugging, lower API rate limits |
| **Production (4-core CPU)** | 3-4 | ~75% of CPU cores |
| **Production (8-core CPU)** | 6-8 | ~75% of CPU cores |
| **Production (16-core CPU)** | 12-14 | ~75% of CPU cores |
| **High-volume (32+ cores)** | 16-24 | Balance API rate limits vs. throughput |
| **API rate limit concerns** | 2-4 | Reduce concurrent API requests |

### Tuning Strategy

```python
# Conservative (prioritize stability)
max_workers = 2

# Balanced (recommended default)
import multiprocessing
max_workers = max(1, int(multiprocessing.cpu_count() * 0.75))

# Aggressive (maximize throughput, ensure sufficient API quota)
max_workers = 16
```

**Sources:** [CASSIA_R/inst/python/tools_function.py:850-900](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:109]()

---

## Gene Selection and Ranking Parameters

These parameters control how marker genes are selected and ranked before analysis.

### Configuration

| Parameter | Type | Default | Valid Values | Description |
|-----------|------|---------|--------------|-------------|
| `n_genes` | Integer | `50` | 10-200 | Number of top marker genes per cluster to use for annotation |
| `ranking_method` | String | `"avg_log2FC"` | `"avg_log2FC"`, `"p_val_adj"`, `"pct_diff"`, `"Score"` | Method to rank genes |
| `ascending` | Boolean | `None` (uses method default) | `True`, `False`, `None` | Sort direction for ranking |
| `celltype_column` | String | `None` (auto-detect) | Column name | Column containing cluster IDs |
| `gene_column_name` | String | `None` (auto-detect) | Column name | Column containing gene symbols |

### Ranking Method Comparison

```mermaid
graph TD
    Input["Marker Data"] --> RankMethod{ranking_method?}
    
    RankMethod -->|avg_log2FC| LogFC["Rank by Log2 Fold Change<br/>Default: descending<br/>Filters: log2FC > 0.25"]
    RankMethod -->|p_val_adj| PVal["Rank by Adjusted P-value<br/>Default: ascending<br/>Filters: p_val_adj < 0.05"]
    RankMethod -->|pct_diff| PctDiff["Rank by Pct Expression Diff<br/>Default: descending<br/>Filters: min pct > 0.1"]
    RankMethod -->|Score| Score["Rank by Custom Score<br/>Default: descending<br/>User-defined metric"]
    
    LogFC --> Filter["Apply Filters"]
    PVal --> Filter
    PctDiff --> Filter
    Score --> Filter
    
    Filter --> TopN["Select Top n_genes<br/>Default: 50"]
    TopN --> Output["Ranked Gene List"]
```

### Filtering Criteria (Applied Before Ranking)

| Metric | Threshold | Applied For |
|--------|-----------|-------------|
| `p_val_adj` | < 0.05 | `avg_log2FC`, `pct_diff`, `Score` methods |
| `avg_log2FC` | > 0.25 | All methods with this column |
| `min(pct.1, pct.2)` | > 0.1 | Methods with percentage columns |

### Usage Examples

**Use log2FC ranking (default):**
```python
CASSIA.runCASSIA_batch(
    marker=markers,
    n_genes=50,
    ranking_method="avg_log2FC",  # Default
    ascending=None  # Uses descending (default for log2FC)
)
```

**Use p-value ranking for conservative selection:**
```python
CASSIA.runCASSIA_batch(
    marker=markers,
    n_genes=30,
    ranking_method="p_val_adj",
    ascending=True  # Most significant first
)
```

**Custom column names:**
```python
CASSIA.runCASSIA_batch(
    marker=markers,
    celltype_column="seurat_clusters",
    gene_column_name="gene_symbol",
    n_genes=50
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:124-132](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/r/batch-processing.md:124-132]()

---

## Quality Scoring Configuration

Quality scoring parameters control how annotations are evaluated and when refinement is triggered.

### Configuration

| Parameter | Type | Default | Valid Range | Description |
|-----------|------|---------|-------------|-------------|
| `score_threshold` | Integer | `75` | 0-100 | Annotations below this score trigger Annotation Boost in pipeline mode |
| `generate_report` | Boolean | `True` (Python) / `TRUE` (R) | - | Whether to automatically generate HTML report after scoring |

### Score Interpretation Thresholds

```mermaid
graph LR
    Score["Quality Score<br/>0-100"] --> Range{Score Range?}
    
    Range -->|90-100| High["High Confidence<br/>Strong evidence<br/>Annotation reliable"]
    Range -->|76-89| Good["Good Confidence<br/>Adequate evidence<br/>Generally trustworthy"]
    Range -->|<75| Low["Low Confidence<br/>Insufficient evidence<br/>Trigger Annotation Boost"]
    
    High --> Accept["Accept Annotation"]
    Good --> Accept
    Low --> Boost["runCASSIA_annotationboost()<br/>Iterative refinement"]
    
    Boost --> Refined["Refined Annotation"]
```

### Pipeline Mode Score-Triggered Workflow

```mermaid
graph TD
    Start["runCASSIA_pipeline()"] --> Batch["runCASSIA_batch()<br/>Initial annotations"]
    Batch --> Score["runCASSIA_score_batch()<br/>Calculate quality scores"]
    
    Score --> Check{score >= threshold?}
    
    Check -->|Yes| High["High-scoring clusters<br/>No further action"]
    Check -->|No| Low["Low-scoring clusters<br/>Below threshold"]
    
    Low --> Boost["runCASSIA_annotationboost()<br/>Iterative refinement"]
    Boost --> Refined["Refined annotations"]
    
    High --> Merge{merge_annotations?}
    Refined --> Merge
    
    Merge -->|True| MergeAgent["merge_annotations()<br/>Hierarchical grouping"]
    Merge -->|False| Final["Final Results"]
    
    MergeAgent --> Final
```

### Usage Examples

**Conservative threshold (more refinement):**
```python
CASSIA.runCASSIA_pipeline(
    marker=markers,
    tissue="brain",
    species="human",
    score_threshold=85,  # Higher bar, more clusters get boost
    output_file_name="conservative_analysis"
)
```

**Permissive threshold (less refinement):**
```python
CASSIA.runCASSIA_pipeline(
    marker=markers,
    tissue="brain",
    species="human",
    score_threshold=65,  # Lower bar, fewer clusters get boost
    output_file_name="permissive_analysis"
)
```

**Scoring without automatic report:**
```python
CASSIA.runCASSIA_score_batch(
    input_file="results_summary.csv",
    model="openai/gpt-5.1",
    provider="openrouter",
    generate_report=False  # Skip HTML report generation
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/quality-scoring-and-report-generation.md:47-53](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/quality-scoring-and-report-generation.md:47-53](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:46-47]()

---

## API Key Management

CASSIA requires API keys for LLM providers. Keys can be set via environment variables or programmatically.

### Environment Variable Configuration

```bash
# OpenAI
export OPENAI_API_KEY="sk-..."

# Anthropic
export ANTHROPIC_API_KEY="sk-ant-..."

# OpenRouter
export OPENROUTER_API_KEY="sk-or-..."

# Custom provider
export CUSTOMIZED_API_KEY="your-custom-key"
```

### Programmatic Configuration

```mermaid
graph TD
    User["User Application"] --> SetKey{Set API Key Method}
    
    SetKey -->|Python| PyFunc["CASSIA.set_api_key()<br/>provider, api_key"]
    SetKey -->|R| RFunc["setLLMApiKey()<br/>provider, api_key"]
    
    PyFunc --> EnvVar["Set Environment Variable"]
    RFunc --> EnvVar
    
    EnvVar --> OpenAI["OPENAI_API_KEY"]
    EnvVar --> Anthropic["ANTHROPIC_API_KEY"]
    EnvVar --> OpenRouter["OPENROUTER_API_KEY"]
    EnvVar --> Custom["CUSTOMIZED_API_KEY"]
    
    OpenAI --> Runtime["Runtime API Calls"]
    Anthropic --> Runtime
    OpenRouter --> Runtime
    Custom --> Runtime
```

**Python API:**
```python
import CASSIA

# Set OpenRouter key
CASSIA.set_api_key(api_key="sk-or-...", provider="openrouter")

# Set OpenAI key
CASSIA.set_api_key(api_key="sk-...", provider="openai")

# Set Anthropic key
CASSIA.set_api_key(api_key="sk-ant-...", provider="anthropic")

# Set custom provider key (base URL starting with http)
CASSIA.set_api_key(api_key="your-key", provider="https://custom-api.com")
```

**R API:**
```r
library(CASSIA)

# Set OpenRouter key
setLLMApiKey(api_key="sk-or-...", provider="openrouter")

# Set OpenAI key
setLLMApiKey(api_key="sk-...", provider="openai")

# Set Anthropic key
setLLMApiKey(api_key="sk-ant-...", provider="anthropic")
```

### Provider Validation Logic

The `set_api_key()` function validates the provider and sets the appropriate environment variable:

```python
# Pseudo-code from set_api_key() logic
if provider.lower() == "openai":
    os.environ["OPENAI_API_KEY"] = api_key
elif provider.lower() == "anthropic":
    os.environ["ANTHROPIC_API_KEY"] = api_key
elif provider.lower() == "openrouter":
    os.environ["OPENROUTER_API_KEY"] = api_key
elif provider.startswith("http"):
    os.environ["CUSTOMIZED_API_KEY"] = api_key
else:
    raise ValueError("Provider must be 'openai', 'anthropic', 'openrouter', or base URL")
```

**Sources:** [CASSIA_R/R/annotator.R:1-100](), [CASSIA_R/inst/python/tools_function.py:1-90]()

---

## Pipeline Mode Configuration

`runCASSIA_pipeline()` combines multiple stages with stage-specific model configuration.

### Stage-Specific Model Parameters

```mermaid
graph TD
    Pipeline["runCASSIA_pipeline()"] --> Overall{"overall_provider?<br/>overall_reasoning?"}
    
    Overall -->|Set| Global["Global Settings<br/>Apply to all stages"]
    Overall -->|Not set| Individual["Individual Stage Settings"]
    
    Global --> Stage1["Stage 1: Annotation"]
    Individual --> Stage1
    
    Stage1 --> AnnModel["annotation_model<br/>annotation_provider<br/>annotation_reasoning"]
    
    AnnModel --> Stage2["Stage 2: Scoring"]
    Stage2 --> ScoreModel["score_model<br/>score_provider<br/>score_reasoning"]
    
    ScoreModel --> CheckScore{Score < threshold?}
    CheckScore -->|Yes| Stage3["Stage 3: Annotation Boost"]
    CheckScore -->|No| Stage4
    
    Stage3 --> BoostModel["annotationboost_model<br/>annotationboost_provider<br/>annotationboost_reasoning"]
    
    BoostModel --> Stage4["Stage 4: Merging"]
    Stage4 --> MergeModel["merge_model<br/>merge_provider<br/>merge_reasoning"]
```

### Configuration Matrix

| Stage | Default Model | Default Provider | Override Parameters | Purpose |
|-------|---------------|------------------|---------------------|---------|
| **Annotation** | `anthropic/claude-sonnet-4.5` | `openrouter` | `annotation_model`, `annotation_provider`, `annotation_reasoning` | Initial cell type identification |
| **Scoring** | `openai/gpt-5.1` | `openrouter` | `score_model`, `score_provider`, `score_reasoning` | Quality assessment |
| **Annotation Boost** | `anthropic/claude-sonnet-4.5` | `openrouter` | `annotationboost_model`, `annotationboost_provider`, `annotationboost_reasoning` | Iterative refinement |
| **Merging** | `google/gemini-2.5-flash` | `openrouter` | `merge_model`, `merge_provider`, `merge_reasoning` | Hierarchical grouping |

### Configuration Examples

**Use global settings for all stages:**
```python
CASSIA.runCASSIA_pipeline(
    marker=markers,
    tissue="brain",
    species="human",
    overall_provider="openrouter",
    overall_reasoning="high",  # Applied to all stages
    output_file_name="global_config"
)
```

**Override individual stages:**
```python
CASSIA.runCASSIA_pipeline(
    marker=markers,
    tissue="brain",
    species="human",
    # Annotation stage - use Claude
    annotation_model="anthropic/claude-sonnet-4.5",
    annotation_provider="anthropic",  # Direct Anthropic API
    annotation_reasoning="medium",
    # Scoring stage - use GPT-5 with high reasoning
    score_model="openai/gpt-5.1",
    score_provider="openrouter",
    score_reasoning="high",
    # Boost stage - use Claude again
    annotationboost_model="anthropic/claude-sonnet-4.5",
    annotationboost_provider="openrouter",
    # Merge stage - use fast model
    merge_model="google/gemini-2.5-flash",
    merge_provider="openrouter",
    output_file_name="custom_config"
)
```

**Cost-optimized configuration (use faster models):**
```python
CASSIA.runCASSIA_pipeline(
    marker=markers,
    tissue="brain",
    species="human",
    annotation_model="google/gemini-2.5-flash",
    score_model="google/gemini-2.5-flash",
    annotationboost_model="google/gemini-2.5-flash",
    overall_provider="openrouter",
    output_file_name="fast_analysis"
)
```

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:30-63](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/zh/docs/python/fast-mode.md:30-62]()

---

## Merging Configuration

The `merge_annotations()` function hierarchically groups cell types. Configuration controls the level of granularity.

### Configuration

| Parameter | Type | Default | Valid Values | Description |
|-----------|------|---------|--------------|-------------|
| `detail_level` | String | `"broad"` | `"broad"`, `"detailed"`, `"very_detailed"` | Granularity of groupings |

### Detail Level Comparison

```mermaid
graph TD
    Input["Detailed Annotations<br/>e.g., 'inflammatory macrophage'<br/>'naive CD4 T cell'<br/>'memory B cell'"] --> Merge{detail_level?}
    
    Merge -->|broad| Broad["Broad Categories<br/>'Myeloid cells'<br/>'T cells'<br/>'B cells'"]
    
    Merge -->|detailed| Detailed["Intermediate Groups<br/>'Macrophages'<br/>'CD4 T cells'<br/>'B cells'"]
    
    Merge -->|very_detailed| VeryDetailed["Specific Types<br/>'Inflammatory macrophages'<br/>'Naive CD4 T cells'<br/>'Memory B cells'"]
    
    Broad --> BroadUse["Use Case: General overview<br/>Cross-study comparisons"]
    Detailed --> DetailedUse["Use Case: Balanced analysis<br/>Standard reporting"]
    VeryDetailed --> VeryDetailedUse["Use Case: Granular analysis<br/>Subtype focus"]
```

### Grouping Strategy by Level

| Detail Level | Grouping Strategy | Example Input | Example Output |
|--------------|-------------------|---------------|----------------|
| `"broad"` | General lineage categories | "inflammatory macrophage", "M1 macrophage", "dendritic cell" | "Myeloid cells" |
| `"detailed"` | Cell type families | "naive CD4 T cell", "memory CD4 T cell", "regulatory T cell" | "CD4 T cells" |
| `"very_detailed"` | Specific subtypes with normalization | "inflammatory macrophage", "inflammatory macrophages", "Inflammatory Macrophage" | "Inflammatory macrophages" (standardized) |

### Usage Examples

**Broad groupings for overview:**
```python
CASSIA.merge_annotations(
    csv_path="annotations_summary.csv",
    detail_level="broad",
    output_path="annotations_broad_merged.csv"
)
```

**Detailed groupings for standard analysis:**
```python
CASSIA.merge_annotations(
    csv_path="annotations_summary.csv",
    detail_level="detailed",
    output_path="annotations_detailed_merged.csv"
)
```

**Very detailed with additional context:**
```python
CASSIA.merge_annotations(
    csv_path="annotations_summary.csv",
    detail_level="very_detailed",
    additional_context="Focus on immune cell subtypes in tumor microenvironment",
    output_path="annotations_very_detailed_merged.csv"
)
```

**Sources:** [CASSIA_R/inst/python/merging_annotation_code.cpython-310.pyc:1-100]()

---

## Annotation Boost Configuration

Annotation Boost performs iterative refinement for uncertain or low-quality annotations.

### Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `search_strategy` | String | `"full"` | Search strategy: `"full"` (breadth-first) or `"depth"` (depth-first hypothesis testing) |

### Search Strategy Comparison

```mermaid
graph TD
    Start["Low Confidence Annotation"] --> Strategy{search_strategy?}
    
    Strategy -->|full| Full["Breadth-First Strategy<br/>Generate multiple hypotheses<br/>Test all in parallel"]
    Strategy -->|depth| Depth["Depth-First Strategy<br/>Focus on one hypothesis<br/>Go deep before pivoting"]
    
    Full --> FullIter1["Iteration 1: Test hypotheses A, B, C"]
    FullIter1 --> FullIter2["Iteration 2: Refine all hypotheses"]
    FullIter2 --> FullDecision["Decision: Choose best hypothesis"]
    
    Depth --> DepthIter1["Iteration 1: Test hypothesis A deeply"]
    DepthIter1 --> DepthCheck{A confirmed?}
    DepthCheck -->|Yes| DepthSubtype["Iteration 2: Subtype classification"]
    DepthCheck -->|No| DepthPivot["Iteration 2: Pivot to hypothesis B"]
    DepthSubtype --> DepthDecision["Decision: Final cell type"]
    DepthPivot --> DepthDecision
    
    FullDecision --> Output["Refined Annotation"]
    DepthDecision --> Output
```

### Iteration Limit and Gene Checking

Annotation Boost iteratively requests additional gene expression data to refine hypotheses:

```mermaid
graph LR
    Start["Start Boost"] --> Hypothesis["Generate Hypothesis"]
    Hypothesis --> CheckGenes["Request Genes<br/><check_genes>GENE1,GENE2,GENE3</check_genes>"]
    CheckGenes --> FetchData["Fetch Gene Expression Data"]
    FetchData --> Analyze["Analyze Results"]
    Analyze --> Decision{Confident?}
    Decision -->|No| IterCheck{Iterations < max?}
    IterCheck -->|Yes| Hypothesis
    IterCheck -->|No| Fallback["Return Best Guess"]
    Decision -->|Yes| Final["FINAL ANNOTATION COMPLETED"]
```

### Usage Examples

**Breadth-first search (default):**
```python
CASSIA.runCASSIA_annotationboost(
    major_cluster_info="Cluster 5: uncertain immune cell",
    comma_separated_genes="CD3D,CD3E,CD4,CD8A",
    model="anthropic/claude-sonnet-4.5",
    provider="openrouter",
    search_strategy="full"  # Test multiple hypotheses
)
```

**Depth-first search (focused analysis):**
```python
CASSIA.runCASSIA_annotationboost(
    major_cluster_info="Cluster 5: uncertain immune cell",
    comma_separated_genes="CD3D,CD3E,CD4,CD8A",
    model="anthropic/claude-sonnet-4.5",
    provider="openrouter",
    search_strategy="depth"  # Deep dive on one hypothesis
)
```

**Sources:** [CASSIA_R/inst/python/annotation_boost.cpython-310.pyc:1-100]()

---

## Reference and RAG Configuration

Optional reference retrieval can be enabled to enhance annotations with literature context.

### Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `use_reference` | Boolean | `False` | Enable intelligent reference retrieval based on marker complexity |
| `reference_threshold` | Float | `50.0` | Complexity score threshold (0-100) for triggering reference retrieval |
| `reference_model` | String | `None` (uses fast default) | Model for complexity assessment |
| `reference_provider` | String | Same as main `provider` | Provider for reference complexity assessment |
| `skip_reference_llm` | Boolean | `False` | Skip LLM-based complexity assessment, use rule-based only |

### Reference Triggering Logic

```mermaid
graph TD
    Start["runCASSIA()<br/>use_reference=True"] --> Assess["Assess Marker Complexity<br/>ReferenceAgent.get_reference_for_markers()"]
    
    Assess --> LLM{skip_reference_llm?}
    
    LLM -->|False| LLMAssess["LLM Complexity Assessment<br/>reference_model"]
    LLM -->|True| RuleBased["Rule-Based Assessment<br/>Marker patterns"]
    
    LLMAssess --> Score["Complexity Score<br/>0-100"]
    RuleBased --> Score
    
    Score --> Threshold{Score >= threshold?}
    
    Threshold -->|Yes| Retrieve["Retrieve References<br/>get_reference_content()"]
    Threshold -->|No| NoRef["Skip Reference<br/>Proceed with standard annotation"]
    
    Retrieve --> Format["format_reference_for_prompt()<br/>Integrate into prompt"]
    Format --> Annotate["Enhanced Annotation<br/>With literature context"]
    NoRef --> StandardAnnotate["Standard Annotation"]
```

### Usage Examples

**Enable reference retrieval with default settings:**
```python
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    model="anthropic/claude-sonnet-4.5",
    tissue="brain",
    species="human",
    provider="openrouter",
    use_reference=True  # Enable reference retrieval
)

# Check if reference was used
print(ref_info['reference_used'])  # True or False
print(ref_info['complexity_score'])  # 0-100
print(ref_info['references_used'])  # List of references
```

**Configure reference threshold:**
```python
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=markers,
    model="anthropic/claude-sonnet-4.5",
    tissue="brain",
    species="human",
    provider="openrouter",
    use_reference=True,
    reference_threshold=60.0  # Only use reference if complexity > 60
)
```

**Use batch reference retrieval:**
```python
results = CASSIA.runCASSIA_batch(
    marker=markers,
    model="anthropic/claude-sonnet-4.5",
    tissue="brain",
    species="human",
    provider="openrouter",
    use_reference=True,  # Enable per-cluster reference
    output_name="batch_with_reference"
)
```

**Sources:** [CASSIA_R/inst/python/tools_function.py:200-300]()

---

## Complete Parameter Reference Tables

### runCASSIA() Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model` | String | `"google/gemini-2.5-flash-preview"` | LLM model ID |
| `temperature` | Float | `0` | Output randomness (0-1) |
| `marker_list` | List[String] | **Required** | Marker gene names |
| `tissue` | String | `"lung"` | Tissue type |
| `species` | String | `"human"` | Species |
| `additional_info` | String | `None`/`NULL` | Extra context |
| `provider` | String | `"openrouter"` | API provider |
| `validator_involvement` | String | `"v1"` | Validation level |
| `use_reference` | Boolean | `False` | Enable reference retrieval |
| `reference_threshold` | Float | `50.0` | Reference trigger threshold |
| `reference_model` | String | `None` | Model for reference assessment |
| `reference_provider` | String | Same as `provider` | Provider for reference |
| `skip_reference_llm` | Boolean | `False` | Skip LLM reference assessment |
| `reasoning` | String/Dict | `None` | Reasoning depth |
| `verbose` | Boolean | `False` | Print progress info |

### runCASSIA_batch() Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `marker` | DataFrame/Path | **Required** | Marker data |
| `output_name` | String | **Required** | Base name for outputs |
| `n_genes` | Integer | `50` | Top genes per cluster |
| `model` | String | `"google/gemini-2.5-flash-preview"` | LLM model ID |
| `temperature` | Float | `0` | Output randomness |
| `tissue` | String | `"lung"` | Tissue type |
| `species` | String | `"human"` | Species |
| `additional_info` | String | `None`/`NULL` | Extra context |
| `celltype_column` | String | `None` | Cluster ID column |
| `gene_column_name` | String | `None` | Gene symbol column |
| `max_workers` | Integer | `4` | Parallel workers |
| `provider` | String | `"openrouter"` | API provider |
| `max_retries` | Integer | `1` | Retry attempts |
| `ranking_method` | String | `"avg_log2FC"` | Gene ranking method |
| `ascending` | Boolean | `None` | Sort direction |
| `validator_involvement` | String | `"v1"` | Validation level |
| `use_reference` | Boolean | `False` | Enable reference retrieval |
| `reference_model` | String | `None` | Reference assessment model |
| `reasoning` | String/Dict | `None` | Reasoning depth |
| `verbose` | Boolean | `True` | Print progress |

### runCASSIA_pipeline() Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `output_file_name` | String | **Required** | Base name for folder/files |
| `tissue` | String | **Required** | Tissue type |
| `species` | String | **Required** | Species |
| `marker` | DataFrame/Path | **Required** | Marker data |
| `max_workers` | Integer | `6` | Parallel workers |
| `overall_provider` | String | `"openrouter"` | Global provider |
| `score_threshold` | Integer | `75` | Score threshold for boost |
| `additional_info` | String | `None`/`NULL` | Extra context |
| `validator_involvement` | String | `"v1"` | Validation level |
| `merge_annotations` | Boolean | `True` | Enable merging |
| `annotation_model` | String | `"anthropic/claude-sonnet-4.5"` | Annotation model |
| `annotation_provider` | String | `"openrouter"` | Annotation provider |
| `score_model` | String | `"openai/gpt-5.1"` | Scoring model |
| `score_provider` | String | `"openrouter"` | Scoring provider |
| `annotationboost_model` | String | `"anthropic/claude-sonnet-4.5"` | Boost model |
| `annotationboost_provider` | String | `"openrouter"` | Boost provider |
| `merge_model` | String | `"google/gemini-2.5-flash"` | Merge model |
| `merge_provider` | String | `"openrouter"` | Merge provider |
| `overall_reasoning` | String | `None` | Global reasoning |
| `annotation_reasoning` | String | `None` | Annotation reasoning |
| `score_reasoning` | String | `None` | Score reasoning |
| `annotationboost_reasoning` | String | `None` | Boost reasoning |
| `merge_reasoning` | String | `None` | Merge reasoning |

**Sources:** [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/batch-processing.md:92-120](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/fast-mode.md:30-63](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/content/en/docs/python/single-cluster-analysis.md:14-58]()

---

## Configuration Best Practices

### Development and Testing

```python
# Recommended configuration for testing
CASSIA.runCASSIA_batch(
    marker=test_markers,
    model="google/gemini-2.5-flash",  # Fast, low-cost
    max_workers=2,  # Low parallelism for debugging
    n_genes=30,  # Fewer genes for faster testing
    temperature=0,  # Reproducible results
    validator_involvement="v1",  # Faster validation
    output_name="test_run"
)
```

### Production Analysis

```python
# Recommended configuration for production
CASSIA.runCASSIA_pipeline(
    marker=production_markers,
    tissue="brain",
    species="human",
    annotation_model="anthropic/claude-sonnet-4.5",  # High quality
    score_model="openai/gpt-5.1",  # Accurate scoring
    max_workers=8,  # Balanced parallelism
    score_threshold=75,  # Standard threshold
    validator_involvement="v1",  # Moderate validation
    merge_annotations=True,  # Enable hierarchical grouping
    output_file_name="production_analysis"
)
```

### High-Quality Analysis (Research Publication)

```python
# Maximum quality configuration
CASSIA.runCASSIA_pipeline(
    marker=research_markers,
    tissue="tumor",
    species="human",
    annotation_model="openai/gpt-5.1",  # Highest quality
    annotation_reasoning="high",  # Extended thinking
    score_model="openai/gpt-5.1",
    score_reasoning="high",
    annotationboost_model="anthropic/claude-sonnet-4.5",
    max_workers=4,  # Conservative for stability
    score_threshold=85,  # High bar for quality
    validator_involvement="v0",  # Strictest validation
    use_reference=True,  # Literature-enhanced
    additional_info="Tumor microenvironment, distinguish malignant vs immune cells",
    output_file_name="high_quality_research"
)
```

### Cost-Optimized Analysis

```python
# Minimize API costs
CASSIA.runCASSIA_batch(
    marker=markers,
    model="google/gemini-2.5-flash",  # Most economical
    max_workers=2,  # Reduce API call rate
    n_genes=40,  # Moderate gene count
    validator_involvement="v1",  # Faster validation
    output_name="budget_analysis"
)
```

**Sources:** Multiple documentation files

---

This configuration reference provides comprehensive guidance for tuning CASSIA's behavior across all analysis modes and quality levels. For specific use cases, consult the workflow-specific documentation: [Single Cluster Analysis](#7.1), [Batch Processing](#7.2), and [Pipeline Mode](#7.3).

---