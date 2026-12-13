# Advanced Topics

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



This page covers advanced usage scenarios and technical implementation details for power users and developers working with CASSIA. Topics include parallel execution strategies, error handling mechanisms, custom provider integration, and agent extension patterns.

For basic usage patterns, see [Analysis Workflows](#7). For agent-specific details, see [Multi-Agent Framework](#8). For LLM configuration, see [LLM Integration](#9).

---

## Parallel Processing Architecture

CASSIA implements sophisticated parallel execution using Python's `ThreadPoolExecutor` to process multiple clusters concurrently. Understanding the parallel processing architecture is critical for optimizing performance and troubleshooting batch operations.

### Thread Pool Execution Model

CASSIA uses a two-level parallelism model for batch operations:

```mermaid
graph TB
    subgraph "Batch Controller"
        Main["Main Thread<br/>runCASSIA_batch"]
        Executor["ThreadPoolExecutor<br/>max_workers=N"]
        Tracker["BatchProgressTracker<br/>Thread-safe progress"]
        AuthTracker["_AuthErrorTracker<br/>Fail-fast detection"]
    end
    
    subgraph "Worker Pool"
        W1["Worker 1<br/>Cluster A"]
        W2["Worker 2<br/>Cluster B"]
        W3["Worker 3<br/>Cluster C"]
        WN["Worker N<br/>Cluster ..."]
    end
    
    subgraph "Per-Worker Operations"
        Analysis["runCASSIA<br/>Single cluster analysis"]
        LLM["call_llm<br/>API request"]
        Validation["Validator<br/>Consistency check"]
        Format["Formatter<br/>JSON extraction"]
    end
    
    Main --> Executor
    Main --> Tracker
    Main --> AuthTracker
    
    Executor --> W1
    Executor --> W2
    Executor --> W3
    Executor --> WN
    
    W1 --> Analysis
    W2 --> Analysis
    W3 --> Analysis
    WN --> Analysis
    
    Analysis --> LLM
    Analysis --> Validation
    Analysis --> Format
    
    W1 -.Progress.-> Tracker
    W2 -.Progress.-> Tracker
    W3 -.Progress.-> Tracker
    WN -.Progress.-> Tracker
    
    W1 -.Auth Error.-> AuthTracker
    W2 -.Auth Error.-> AuthTracker
    W3 -.Auth Error.-> AuthTracker
```

**Diagram: Two-Level Parallel Execution Architecture**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:494-625]()

### Worker Pool Configuration

The `max_workers` parameter controls the number of concurrent threads. Optimal values depend on:

| Factor | Consideration | Recommended Range |
|--------|---------------|-------------------|
| **API Rate Limits** | Most LLM providers throttle requests | 3-10 workers |
| **Cluster Count** | More clusters benefit from higher parallelism | min(clusters, 10) |
| **Memory** | Each worker holds conversation history | 5-15 workers |
| **Network Latency** | High latency benefits from more workers | 10-20 workers |
| **Provider Specific** | OpenRouter: 5-10, OpenAI: 10-20, Anthropic: 5-10 | Varies |

**Configuration Example:**

```python
# Conservative: Good for API rate limit compliance
runCASSIA_batch(marker, max_workers=5)

# Balanced: Most common use case
runCASSIA_batch(marker, max_workers=10)

# Aggressive: For many clusters with high latency
runCASSIA_batch(marker, max_workers=20)
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:505]()

### Progress Tracking System

The `BatchProgressTracker` class provides thread-safe progress monitoring:

```mermaid
graph LR
    subgraph "Progress Tracking Flow"
        Start["Task Submitted"]
        Update["Worker Updates<br/>_update_progress"]
        Lock["threading.Lock<br/>Synchronized access"]
        Display["Progress Bar<br/>Console output"]
        Complete["Task Complete<br/>_complete_task"]
    end
    
    Start --> Update
    Update --> Lock
    Lock --> Display
    Display --> Complete
    Complete -.Next Task.-> Start
```

**Diagram: Thread-Safe Progress Tracking**

The tracker maintains thread-safe counters and provides real-time feedback:

- **Completed count**: Number of finished tasks
- **Active tasks**: Currently executing clusters
- **Failed tasks**: Errors encountered
- **Progress bar**: Visual representation (█░░░░)

Sources: [CASSIA_python/CASSIA/core/progress_tracker.py]() (implied from imports)

### Nested Parallelism for Uncertainty Quantification

Uncertainty quantification uses a two-level parallel structure:

```mermaid
graph TB
    subgraph "Outer Level: Batch Parallelism"
        UQMain["runCASSIA_batch_n_times<br/>batch_max_workers=3"]
        B1["Batch 1<br/>All clusters"]
        B2["Batch 2<br/>All clusters"]
        B3["Batch 3<br/>All clusters"]
    end
    
    subgraph "Inner Level: Cluster Parallelism"
        B1Inner["runCASSIA_batch<br/>max_workers=6"]
        C1["Cluster 1"]
        C2["Cluster 2"]
        C3["Cluster ..."]
    end
    
    UQMain --> B1
    UQMain --> B2
    UQMain --> B3
    
    B1 --> B1Inner
    B1Inner --> C1
    B1Inner --> C2
    B1Inner --> C3
```

**Diagram: Nested Parallelism for Uncertainty Quantification**

**Key Parameters:**
- `batch_max_workers`: Controls outer parallelism (default: 5)
- `max_workers`: Controls inner cluster parallelism (default: 10)
- Total concurrent tasks: `batch_max_workers × max_workers` (use conservatively)

Sources: [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:76-198]()

---

## Error Handling and Fail-Fast Strategies

CASSIA implements robust error handling with intelligent fail-fast behavior to prevent cascading failures and provide actionable error messages.

### Authentication Error Detection

The `_AuthErrorTracker` class detects repeated authentication failures across parallel workers:

```mermaid
stateDiagram-v2
    [*] --> Normal: Init tracker
    Normal --> FirstError: Auth error detected
    FirstError --> Tracking: count=1
    Tracking --> SecondError: Another auth error
    SecondError --> Abort: count>=threshold (2)
    Abort --> FailFast: Signal all workers
    FailFast --> [*]: Stop processing
    
    note right of Abort
        Prevents repetitive errors
        from invalid API keys
    end note
```

**Diagram: Authentication Error Fail-Fast State Machine**

**Implementation Details:**

| Component | Purpose | Location |
|-----------|---------|----------|
| `_AuthErrorTracker` | Track auth errors across threads | [tools_function.py:448-492]() |
| `record_auth_error()` | Increment counter, check threshold | [tools_function.py:471-479]() |
| `check_abort()` | Query abort status | [tools_function.py:481-484]() |
| `mark_logged()` | Prevent duplicate error messages | [tools_function.py:486-491]() |

**Usage Pattern in Batch Processing:**

```python
# Initialize tracker
auth_tracker = _AuthErrorTracker(threshold=2)

# In worker thread
try:
    result = runCASSIA(...)
except AuthenticationError as e:
    if auth_tracker.record_auth_error(str(e)):
        # Threshold reached, abort remaining tasks
        if not auth_tracker.mark_logged():
            logger.error("Multiple auth errors detected. Aborting batch.")
        return None
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:448-492](), [CASSIA_python/CASSIA/engine/tools_function.py:733-750]()

### Input Validation System

CASSIA validates inputs early using a centralized validation system:

```mermaid
graph TD
    Input["User Input"] --> Validate["validate_runCASSIA_inputs"]
    
    Validate --> CheckModel["Check model parameter"]
    Validate --> CheckTemp["Check temperature range"]
    Validate --> CheckMarkers["Check marker_list"]
    Validate --> CheckTissue["Check tissue/species"]
    Validate --> CheckProvider["Check provider"]
    
    CheckModel --> Valid{All Valid?}
    CheckTemp --> Valid
    CheckMarkers --> Valid
    CheckTissue --> Valid
    CheckProvider --> Valid
    
    Valid -->|Yes| Normalized["Return normalized values"]
    Valid -->|No| Error["Raise CASSIAValidationError"]
    
    Error --> Message["Actionable error message"]
    Normalized --> Execute["Execute analysis"]
```

**Diagram: Input Validation Flow**

**Validation Functions:**

| Function | Purpose | Key Checks |
|----------|---------|------------|
| `validate_runCASSIA_inputs` | Single cluster validation | model, temperature, markers, tissue, species |
| `validate_runCASSIA_batch_inputs` | Batch validation | marker DataFrame, n_genes, max_workers |
| `validate_runCASSIA_uncertainty_inputs` | Uncertainty validation | n > 0, marker_list not empty |
| `validate_runCASSIA_with_reference_inputs` | Reference validation | reference parameters |

Sources: [CASSIA_python/CASSIA/core/validation.py]() (implied from imports in [tools_function.py:63-87]())

### Retry Logic Patterns

Different agents implement different retry strategies:

**Batch Processing Retry:**
```python
max_retries = 1  # Default in runCASSIA_batch
retry_count = 0
while retry_count <= max_retries:
    try:
        result = process_cluster(...)
        break
    except Exception as e:
        retry_count += 1
        if retry_count > max_retries:
            raise
```

**Subclustering Fail-Safe:**
- Individual iteration failures don't abort entire batch
- Partial results are preserved
- Failed iterations are logged but processing continues

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:415-447]()

### API Key Validation

Pre-validation prevents confusing error spam:

```mermaid
sequenceDiagram
    participant User
    participant Batch as runCASSIA_batch
    participant Validator as _validate_single_provider
    participant API as LLM Provider
    
    User->>Batch: Start batch (validate_api_key_before_start=True)
    Batch->>Validator: Check API key
    Validator->>API: Minimal test call
    
    alt API Key Valid
        API-->>Validator: Success
        Validator-->>Batch: Valid
        Batch->>Batch: Process all clusters
        Batch-->>User: Results
    else API Key Invalid
        API-->>Validator: 401 Unauthorized
        Validator-->>Batch: Invalid + error message
        Batch-->>User: ValueError with fix instructions
    end
```

**Diagram: Pre-Batch API Key Validation**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:611-627]()

---

## Custom Provider Integration

CASSIA supports custom OpenAI-compatible providers through base URL configuration, enabling integration with local LLMs, custom APIs, and alternative providers.

### Provider Resolution Flow

```mermaid
graph TD
    Input["provider parameter"] --> Check{Check provider type}
    
    Check -->|"openai"| OpenAI["OpenAI Direct<br/>api.openai.com"]
    Check -->|"anthropic"| Anthropic["Anthropic Direct<br/>api.anthropic.com"]
    Check -->|"openrouter"| OpenRouter["OpenRouter Gateway<br/>openrouter.ai"]
    Check -->|"http://"| Custom["Custom Provider<br/>User base URL"]
    Check -->|"https://"| Custom
    
    OpenAI --> UseStd["Use standard client<br/>run_cell_type_analysis"]
    Anthropic --> UseStd
    OpenRouter --> UseStd
    
    Custom --> CheckLocal{Is localhost?}
    CheckLocal -->|Yes| NoKey["API key optional<br/>Use 'ollama' placeholder"]
    CheckLocal -->|No| NeedKey["Require CUSTOMIZED_API_KEY<br/>env variable"]
    
    NoKey --> CustomClient["Use custom client<br/>run_cell_type_analysis_custom"]
    NeedKey --> CustomClient
```

**Diagram: Provider Resolution and Client Selection**

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:217-256]()

### Custom Provider Implementation

**Setting Up Custom Provider:**

```python
# Example: DeepSeek integration
CASSIA.set_api_key("sk-your-key-here", provider="https://api.deepseek.com")

# Use with any CASSIA function
result = CASSIA.runCASSIA(
    model="deepseek-chat",
    provider="https://api.deepseek.com",
    marker_list=markers,
    tissue="brain",
    species="human"
)
```

**Custom Provider Requirements:**
1. OpenAI-compatible API endpoints
2. Support for `/v1/chat/completions` endpoint
3. Accept standard chat completion format
4. Return OpenAI-compatible response structure

**Localhost/Ollama Pattern:**
```python
# Local Ollama server
result = CASSIA.runCASSIA(
    model="llama2",
    provider="http://localhost:11434",
    marker_list=markers
)
# No API key needed for localhost
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:233-243]()

### Model Settings for Custom Providers

Custom providers can leverage the model settings system:

```python
from CASSIA.core.model_settings import ModelSettings

settings = ModelSettings()

# Resolve model name (works with custom providers)
model, provider = settings.resolve_model_name(
    model_name="deepseek-chat",
    provider="https://api.deepseek.com"
)
# Returns: ("deepseek-chat", "https://api.deepseek.com")
```

Sources: [CASSIA_python/CASSIA/core/model_settings.py:205-235]()

---

## Agent Extension Patterns

CASSIA's modular architecture allows developers to extend functionality by adding custom agents.

### Standard Agent Interface

All agents follow a common pattern:

```mermaid
graph LR
    subgraph "Agent Interface Pattern"
        Input["Input Data<br/>markers, context"]
        Prompt["Prompt Generator<br/>construct_prompt_*"]
        LLM["LLM Caller<br/>call_llm"]
        Parse["Response Parser<br/>extract_*, parse_*"]
        Output["Structured Output<br/>dict, DataFrame"]
    end
    
    Input --> Prompt
    Prompt --> LLM
    LLM --> Parse
    Parse --> Output
```

**Diagram: Standard Agent Interface Pattern**

### Agent Components Breakdown

**1. Prompt Construction:**
- Function naming: `construct_prompt_*` or `prompt_hypothesis_generator*`
- Takes domain parameters (tissue, species, markers)
- Returns formatted prompt string

**2. LLM Interaction:**
- Unified via `call_llm` function
- Supports all provider types
- Handles reasoning parameter
- Returns raw text response

**3. Response Parsing:**
- Function naming: `extract_*`, `parse_*`, `write_results_to_csv`
- Extracts structured data from LLM output
- Handles XML, JSON, or custom formats
- Returns structured data (dict, DataFrame)

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:71-104](), [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:96-136]()

### Example: Subclustering Agent Structure

```mermaid
graph TB
    subgraph "Subclustering Agent Implementation"
        Entry["runCASSIA_subclusters<br/>Main entry point"]
        Prompt["construct_prompt_from_csv_subcluster<br/>Build analysis prompt"]
        Call["subcluster_agent_annotate_subcluster<br/>Wrapper for call_llm"]
        Extract["extract_subcluster_results_with_llm<br/>Parse with LLM"]
        Write["write_results_to_csv<br/>Save structured results"]
        Report["process_evaluation_csv<br/>Generate HTML report"]
    end
    
    Entry --> Prompt
    Prompt --> Call
    Call --> Extract
    Extract --> Write
    Write --> Report
```

**Diagram: Subclustering Agent Call Chain**

**Key Implementation Details:**

| Component | Location | Responsibilities |
|-----------|----------|------------------|
| `runCASSIA_subclusters` | [subclustering.py:258-307]() | Main function, orchestrates flow |
| `construct_prompt_from_csv_subcluster` | [subclustering.py:71-103]() | Builds prompt with context |
| `subcluster_agent_annotate_subcluster` | [subclustering.py:37-68]() | Wraps call_llm with defaults |
| `extract_subcluster_results_with_llm` | [subclustering.py:164-194]() | XML-based parsing |
| `write_results_to_csv` | [subclustering.py:198-254]() | Regex parsing + CSV output |

Sources: [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:1-598]()

### Iterative Agent Pattern (Annotation Boost)

Annotation boost demonstrates an advanced iterative agent pattern:

```mermaid
stateDiagram-v2
    [*] --> Initialize: Load conversation history
    Initialize --> Summarize: summarize_conversation_history
    Summarize --> GenerateHypothesis: prompt_hypothesis_generator
    GenerateHypothesis --> CallLLM: call_llm
    CallLLM --> ParseResponse: Extract <check_genes>
    
    ParseResponse --> CheckGenes: extract_genes_from_conversation
    CheckGenes --> FetchData: get_marker_info
    FetchData --> Iterate: iterative_marker_analysis
    
    Iterate --> CheckComplete{FINAL ANNOTATION?}
    CheckComplete -->|No| GenerateHypothesis: Continue iteration
    CheckComplete -->|Yes| Extract: extract_final_annotation
    Extract --> [*]: Return results
    
    note right of Iterate
        Supports breadth-first
        and depth-first strategies
    end note
```

**Diagram: Iterative Annotation Boost State Machine**

**Key Functions:**

| Function | Purpose | Line Reference |
|----------|---------|----------------|
| `summarize_conversation_history` | Condense prior analysis with LLM | [annotation_boost.py:27-94]() |
| `prompt_hypothesis_generator` | Generate breadth-first prompt | [annotation_boost.py:242-339]() |
| `prompt_hypothesis_generator_depth_first` | Generate depth-first prompt | [annotation_boost.py:139-239]() |
| `iterative_marker_analysis` | Main iteration loop | [annotation_boost.py:700-920]() |
| `extract_genes_from_conversation` | Parse <check_genes> tags | [annotation_boost.py:655-697]() |
| `get_marker_info` | Fetch gene expression data | [annotation_boost.py:473-653]() |

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:1-1500]()

### Creating a Custom Agent

**Template Structure:**

```python
# 1. Import dependencies
from CASSIA.core.llm_utils import call_llm
from CASSIA.core.model_settings import get_agent_default

# 2. Define prompt constructor
def construct_prompt_for_my_agent(input_data, context):
    return f"""Your analysis prompt here with {input_data}"""

# 3. Define agent caller (optional, wraps call_llm)
def my_agent_call_llm(prompt, model=None, temperature=None, provider="openrouter"):
    if model is None or temperature is None:
        defaults = get_agent_default("my_agent", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]
    
    return call_llm(
        prompt=prompt,
        provider=provider,
        model=model,
        temperature=temperature
    )

# 4. Define response parser
def parse_my_agent_response(response_text):
    # Extract structured data
    return {"result": "parsed_data"}

# 5. Define main function
def runCASSIA_my_agent(input_data, model=None, provider="openrouter"):
    prompt = construct_prompt_for_my_agent(input_data, context)
    response = my_agent_call_llm(prompt, model=model, provider=provider)
    result = parse_my_agent_response(response)
    return result
```

**Integration with Model Settings:**

Add agent defaults to `model_settings.json`:

```json
{
  "agent_defaults": {
    "openrouter": {
      "my_agent": {
        "model": "anthropic/claude-sonnet-4.5",
        "temperature": 0.3
      }
    }
  }
}
```

Sources: [CASSIA_python/CASSIA/core/model_settings.py:337-402]()

---

## Advanced Model Configuration

Understanding the model configuration system enables fine-tuned control over LLM behavior across different agents and providers.

### Model Resolution Hierarchy

```mermaid
graph TD
    UserInput["User specifies model"] --> CheckType{Check input type}
    
    CheckType -->|Tier| ResolveTier["Resolve tier<br/>best/balanced/fast/recommended"]
    CheckType -->|Alias| ResolveAlias["Resolve alias<br/>gpt/claude/gemini/sonnet"]
    CheckType -->|Exact| PassThrough["Pass through<br/>Exact model name"]
    
    ResolveTier --> ProviderMap["Look up in provider map<br/>model_settings.json"]
    ResolveAlias --> ProviderMap
    
    ProviderMap --> FinalModel["Final model name"]
    PassThrough --> FinalModel
    
    FinalModel --> AgentDefaults{Agent-specific defaults?}
    AgentDefaults -->|Yes| UseAgentDefaults["Use agent temperature"]
    AgentDefaults -->|No| UseFallback["Use fallback defaults"]
    
    UseAgentDefaults --> Execute["Execute with resolved config"]
    UseFallback --> Execute
```

**Diagram: Model Resolution Hierarchy**

Sources: [CASSIA_python/CASSIA/core/model_settings.py:166-236]()

### Agent-Specific Defaults

Different agents have different optimal configurations:

| Agent | Default Model (OpenRouter) | Default Temperature | Rationale |
|-------|---------------------------|---------------------|-----------|
| **Annotation** | `openai/gpt-5.1` | 0.0 | Deterministic, accurate |
| **Scoring** | `anthropic/claude-sonnet-4.5` | 0.3 | Nuanced evaluation |
| **Merging** | `google/gemini-2.5-flash` | 0.0 | Fast, deterministic |
| **Subclustering** | `anthropic/claude-sonnet-4.5` | 0.0 | Precise classification |
| **Subclustering_n** | `anthropic/claude-sonnet-4.5` | 0.3 | Variability for consensus |
| **Annotation Boost** | `anthropic/claude-sonnet-4.5` | 0.3 | Creative hypothesis generation |
| **Uncertainty** | `openai/gpt-5.1` | 0.3 | Variability for sampling |

**Configuration Example:**

```python
from CASSIA.core.model_settings import get_agent_default

# Get defaults for annotation agent
defaults = get_agent_default("annotation", "openrouter")
# Returns: {"model": "openai/gpt-5.1", "temperature": 0.0}

# Get defaults for uncertainty quantification
defaults = get_agent_default("uncertainty", "openai")
# Returns: {"model": "gpt-5.1", "temperature": 0.3}
```

Sources: [CASSIA_python/CASSIA/core/model_settings.py:337-402]()

### Reasoning Parameter Configuration

The `reasoning` parameter enables extended thinking for supported models:

```python
# Simple string format
result = CASSIA.runCASSIA(
    model="gpt-5.1",
    reasoning="high",  # or "medium", "low"
    marker_list=markers
)

# Dict format for advanced use
result = CASSIA.runCASSIA(
    model="claude-opus-4-5",
    reasoning={"effort": "high"},
    marker_list=markers
)
```

**Normalization Function:**

```python
def _normalize_reasoning(reasoning):
    """Normalize reasoning parameter to dict format."""
    if reasoning is None:
        return None
    if isinstance(reasoning, str):
        return {"effort": reasoning.lower()}
    return reasoning  # Already a dict
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:154-172]()

### Temperature Strategy by Task

**Temperature Selection Guidelines:**

```mermaid
graph LR
    subgraph "Temperature Selection Strategy"
        T0["temp=0.0<br/>Deterministic"]
        T03["temp=0.3<br/>Slight variation"]
        T07["temp=0.7<br/>High creativity"]
    end
    
    T0 -.->|Use for| D1["Annotation<br/>Merging<br/>Subclustering"]
    T03 -.->|Use for| D2["Scoring<br/>Annotation Boost<br/>Uncertainty (single)"]
    T03 -.->|Use for| D3["Subclustering_n<br/>Uncertainty (batch)"]
```

**Diagram: Temperature Selection Strategy**

---

## Performance Optimization Techniques

Advanced techniques for optimizing CASSIA performance in production environments.

### Memory Management

**Conversation History Summarization:**

Annotation boost uses LLM-based summarization to reduce memory footprint:

```python
def summarize_conversation_history(full_history, provider, model, temperature):
    """Use an LLM to summarize conversation history."""
    summarization_prompt = f"""
    Summarize this cell type annotation analysis (150-300 words):
    {full_history}
    """
    summary = call_llm(prompt=summarization_prompt, ...)
    return summary.strip()
```

This prevents memory bloat in iterative agents with long conversations.

Sources: [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:27-94]()

### Lazy Loading Pattern

CASSIA uses lazy imports to avoid circular dependencies and reduce startup time:

```python
def _get_runCASSIA():
    """Lazy import of runCASSIA to avoid circular imports."""
    try:
        from CASSIA.engine.tools_function import runCASSIA
        return runCASSIA
    except ImportError:
        # Fallback paths...
        from tools_function import runCASSIA
        return runCASSIA
```

This pattern is used throughout uncertainty quantification and subclustering agents.

Sources: [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:22-46]()

### Batch Size Optimization

**Merging Agent Batch Processing:**

```python
def merge_annotations(csv_path, batch_size=20, ...):
    """Process annotations in batches to avoid token limits."""
    # Split large datasets into chunks of 20 annotations
    for i in range(0, len(df), batch_size):
        batch = df.iloc[i:i+batch_size]
        process_batch(batch)
```

Prevents hitting LLM context limits when processing many clusters.

Sources: [CASSIA_python/CASSIA_python_tutorial.py:211-247]() (example usage)

### Progress Bar Optimization

**Thread-Safe Progress Updates:**

The progress tracker uses locks to prevent race conditions:

```python
class BatchProgressTracker:
    def __init__(self):
        self._lock = threading.Lock()
        self._completed = 0
    
    def _update_progress(self):
        with self._lock:  # Thread-safe update
            self._completed += 1
            self._print_progress()
```

This ensures accurate progress reporting without performance degradation.

Sources: Implied from [CASSIA_python/CASSIA/engine/tools_function.py:122-127]()

### API Validation Caching

Pre-validation results can be cached to avoid repeated checks:

```python
# Validate once before batch
if validate_api_key_before_start:
    is_valid, error_msg = _validate_single_provider(
        provider, 
        force_revalidate=False  # Use cached result if available
    )
```

Reduces overhead when running multiple batch operations.

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:611-627]()

---

## Debugging and Diagnostics

### Verbose Mode

Enable verbose output for debugging:

```python
result = CASSIA.runCASSIA_batch(
    marker=data,
    verbose=True,  # Print detailed progress
    use_reference=True,
    reference_verbose=True  # Print reference retrieval info
)
```

### Logger Configuration

CASSIA uses a structured logging system:

```python
from CASSIA.core.logging_config import get_logger, set_log_level

logger = get_logger(__name__)
set_log_level("DEBUG")  # Enable debug logging
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py:36-45]()

### Common Performance Bottlenecks

| Issue | Symptom | Solution |
|-------|---------|----------|
| **Too many workers** | High error rate, throttling | Reduce `max_workers` to 5-10 |
| **Memory overflow** | Process killed, OOM errors | Reduce `max_workers`, enable summarization |
| **Slow API responses** | Long wait times | Check network, try different provider |
| **Repeated auth errors** | Immediate batch failure | Verify API key, check provider status |
| **Token limit exceeded** | Truncation errors | Reduce `n_genes`, enable batch processing |

---

## Thread Safety Considerations

All shared state in CASSIA uses proper synchronization:

- `threading.Lock` for counters and progress
- Immutable data structures where possible
- Thread-local storage for per-worker state
- No global mutable state

This ensures safe parallel execution without race conditions.

Sources: [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:100-136]()

---