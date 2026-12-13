# Annotation Agent

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)
- [CASSIA_python/README.md](CASSIA_python/README.md)
- [CASSIA_python/logo.png](CASSIA_python/logo.png)
- [CASSIA_python/logo2.png](CASSIA_python/logo2.png)

</details>



The Annotation Agent is the primary agent in CASSIA's multi-agent framework, responsible for analyzing marker gene expression data and generating initial cell type predictions. It constructs biological context-aware prompts, interfaces with Large Language Models through multiple provider backends, and returns structured cell type annotations.

For information about the validation process that follows annotation, see [Validation Agent](#8.2). For iterative refinement of annotations, see [Annotation Boost Agent](#8.4). For batch processing of multiple clusters, see [Batch Processing](#7.2).

---

## Role in Multi-Agent Framework

The Annotation Agent serves as the entry point for all cell type annotation workflows in CASSIA. It operates as the first stage in the annotation pipeline, followed by validation, formatting, and optional quality scoring.

```mermaid
graph TD
    Input["Marker Gene Data<br/>(DataFrame or list)"]
    AnnotAgent["Annotation Agent<br/>runCASSIA()"]
    Context["Prompt Construction<br/>tissue + species + markers"]
    LLM["LLM Provider<br/>(OpenAI/Anthropic/OpenRouter)"]
    Response["Raw LLM Response<br/>(conversation history)"]
    ValidAgent["Validation Agent<br/>(consistency checking)"]
    Format["Formatting Agent<br/>(structured JSON)"]
    Output["Annotation Result<br/>(main_cell_type, sub_cell_type)"]
    
    Input --> AnnotAgent
    AnnotAgent --> Context
    Context --> LLM
    LLM --> Response
    Response --> ValidAgent
    ValidAgent --> Format
    Format --> Output
    
    RefAgent["Optional: Reference Agent<br/>(literature retrieval)"]
    Input -.complexity assessment.-> RefAgent
    RefAgent -.enhanced context.-> Context
```

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:258-413]()
- High-level architecture diagrams (Diagram 2, Diagram 6)

---

## Core Function: `runCASSIA`

The `runCASSIA` function is the main entry point for single-cluster annotation. It handles input validation, model resolution, provider routing, and optional reference retrieval.

### Function Signature

```python
runCASSIA(
    model=None,                    # Model name (defaults to provider's annotation default)
    temperature=None,              # Temperature (defaults to agent default: 0.0)
    marker_list=None,              # List of marker genes (required)
    tissue="lung",                 # Tissue context
    species="human",               # Species context
    additional_info=None,          # Optional additional context
    provider="openrouter",         # LLM provider
    validator_involvement="v1",    # Validation strictness level
    reasoning=None,                # Extended thinking (GPT-5 models)
    use_reference=False,           # Enable reference retrieval
    reference_threshold=40,        # Complexity threshold for reference
    reference_provider=None,       # Provider for reference complexity
    reference_model=None,          # Model for reference complexity
    skip_reference_llm=False,      # Skip LLM-based complexity assessment
    verbose=False                  # Print debug information
)
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `model` | str | Provider default | Model identifier (e.g., "gpt-5.1", "claude-sonnet-4-5") |
| `temperature` | float | 0.0 | Sampling temperature (0.0 = deterministic, 1.0 = creative) |
| `marker_list` | list | Required | List of marker gene names |
| `tissue` | str | "lung" | Tissue type for biological context |
| `species` | str | "human" | Species for gene symbol interpretation |
| `additional_info` | str | None | Additional annotation guidance |
| `provider` | str | "openrouter" | LLM provider ("openai", "anthropic", "openrouter", or HTTP URL) |
| `validator_involvement` | str | "v1" | Validation level ("v0" = strict, "v1" = moderate) |
| `reasoning` | str/dict | None | Extended thinking effort ("low", "medium", "high") |

### Return Value

The function returns a tuple of three elements:

```python
(analysis_result, conversation_history, reference_info)
```

- **`analysis_result`**: Tuple containing `(main_cell_type, sub_cell_type, key_markers, reasoning)`
- **`conversation_history`**: List of `(role, message)` tuples for the full LLM conversation
- **`reference_info`**: Dictionary with keys: `reference_used`, `complexity_score`, `preliminary_cell_type`, `references_used`, `reason`

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:258-413]()
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py:258-413]()

---

## Annotation Workflow

The annotation process follows a structured workflow with multiple stages, from input validation to final result extraction.

```mermaid
flowchart TD
    Start["runCASSIA() called"]
    
    ValidateInputs["Input Validation<br/>validate_runCASSIA_inputs()"]
    ResolveModel["Model Resolution<br/>ModelSettings.resolve_model_name()"]
    CheckRef["Reference Check<br/>use_reference flag"]
    
    RefAgent["Reference Agent<br/>ReferenceAgent.get_reference_for_markers()"]
    RefEval["Complexity Assessment<br/>score: 0-100"]
    RefDecision{"Score >= threshold?"}
    RefContent["Retrieve Literature<br/>format_reference_for_prompt()"]
    
    ConstructPrompt["Prompt Construction<br/>construct_prompt_marker()"]
    Context["Add Context:<br/>• tissue type<br/>• species<br/>• additional_info<br/>• optional reference"]
    
    RouteProvider["Provider Routing<br/>_run_core_analysis()"]
    CallLLM["LLM API Call<br/>call_llm() via provider"]
    
    ParseResponse["Parse Response<br/>extract cell type"]
    ValidateResp["Validation Agent<br/>consistency check"]
    FormatResp["Formatting Agent<br/>extract_json_from_reply()"]
    
    Result["Return Result<br/>(cell_type, history, ref_info)"]
    
    Start --> ValidateInputs
    ValidateInputs --> ResolveModel
    ResolveModel --> CheckRef
    
    CheckRef -->|"use_reference=True"| RefAgent
    CheckRef -->|"use_reference=False"| ConstructPrompt
    
    RefAgent --> RefEval
    RefEval --> RefDecision
    RefDecision -->|Yes| RefContent
    RefDecision -->|No| ConstructPrompt
    RefContent --> ConstructPrompt
    
    ConstructPrompt --> Context
    Context --> RouteProvider
    RouteProvider --> CallLLM
    CallLLM --> ParseResponse
    ParseResponse --> ValidateResp
    ValidateResp --> FormatResp
    FormatResp --> Result
```

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:258-413]()
- [CASSIA_python/CASSIA/engine/tools_function.py:217-255]()
- High-level architecture Diagram 2

---

## Prompt Construction

The Annotation Agent constructs structured prompts that include biological context, marker gene lists, and optional reference information. The prompt engineering is critical for eliciting accurate cell type predictions.

### Prompt Components

```mermaid
graph LR
    subgraph "Prompt Assembly"
        SystemMsg["System Message<br/>Role definition"]
        Tissue["Tissue Context<br/>e.g., 'lung', 'brain'"]
        Species["Species Context<br/>e.g., 'human', 'mouse'"]
        Markers["Marker Gene List<br/>ranked by significance"]
        AddInfo["Additional Info<br/>(optional)"]
        RefData["Reference Content<br/>(optional)"]
    end
    
    subgraph "Final Prompt"
        CombinedPrompt["Complete Annotation Prompt<br/>sent to LLM"]
    end
    
    SystemMsg --> CombinedPrompt
    Tissue --> CombinedPrompt
    Species --> CombinedPrompt
    Markers --> CombinedPrompt
    AddInfo --> CombinedPrompt
    RefData --> CombinedPrompt
```

### Example Prompt Structure

The annotation prompt follows this general structure:

```
You are an expert biologist specializing in cell type annotation,
with deep expertise in immunology, cancer biology, and developmental biology.

Analyze the following marker genes from [TISSUE] tissue in [SPECIES]:
[MARKER_LIST]

[OPTIONAL: Reference information from literature...]
[OPTIONAL: Additional user-provided context...]

Provide:
1. Main cell type
2. Specific cell subtype
3. Key marker genes supporting the annotation
4. Reasoning for the identification
```

The actual prompt construction happens in provider-specific functions within `main_function_code.py`, which is called by `_run_core_analysis`.

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:217-255]()
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:96-239]() (similar pattern)

---

## Provider Integration

The Annotation Agent supports multiple LLM providers through a unified routing mechanism. The `_run_core_analysis` helper function dispatches to provider-specific implementations based on the `provider` parameter.

```mermaid
flowchart TD
    Entry["_run_core_analysis()<br/>(model, temperature, markers, context)"]
    
    Router{"provider value?"}
    
    OpenAI["OpenAI Provider<br/>run_cell_type_analysis()"]
    OAIClient["OpenAI API Client<br/>chat.completions.create()"]
    
    Anthropic["Anthropic Provider<br/>run_cell_type_analysis_claude()"]
    AntClient["Anthropic API Client<br/>messages.create()"]
    
    OpenRouter["OpenRouter Provider<br/>run_cell_type_analysis_openrouter()"]
    ORClient["OpenRouter API<br/>(multi-model gateway)"]
    
    Custom["Custom HTTP Provider<br/>run_cell_type_analysis_custom()"]
    CustomClient["OpenAI-compatible API<br/>custom base URL"]
    
    Result["Return:<br/>(result, conversation_history)"]
    
    Entry --> Router
    
    Router -->|"'openai'"| OpenAI
    Router -->|"'anthropic'"| Anthropic
    Router -->|"'openrouter'"| OpenRouter
    Router -->|"'http://' or 'https://'"| Custom
    
    OpenAI --> OAIClient
    Anthropic --> AntClient
    OpenRouter --> ORClient
    Custom --> CustomClient
    
    OAIClient --> Result
    AntClient --> Result
    ORClient --> Result
    CustomClient --> Result
```

### Provider-Specific Functions

| Provider | Function | API Client | Key Features |
|----------|----------|------------|--------------|
| OpenAI | `run_cell_type_analysis()` | `openai.OpenAI` | Native support, structured outputs, reasoning parameter |
| Anthropic | `run_cell_type_analysis_claude()` | `anthropic.Anthropic` | Extended context, system messages, reasoning parameter |
| OpenRouter | `run_cell_type_analysis_openrouter()` | OpenAI-compatible | Multi-model access, unified API, cost optimization |
| Custom HTTP | `run_cell_type_analysis_custom()` | OpenAI-compatible | Local LLMs (Ollama), custom deployments, DeepSeek, Qwen |

### API Key Management

Each provider requires an API key set in environment variables:

- **OpenAI**: `OPENAI_API_KEY`
- **Anthropic**: `ANTHROPIC_API_KEY`
- **OpenRouter**: `OPENROUTER_API_KEY`
- **Custom HTTP**: `CUSTOMIZED_API_KEY` (optional for localhost)

API keys can be set using:
```python
CASSIA.set_api_key(api_key="your-key", provider="openrouter")
```

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:217-255]()
- [CASSIA_python/CASSIA/engine/tools_function.py:184-204]()
- [CASSIA_python/CASSIA/core/llm_utils.py]() (imported functions)

---

## Model Configuration and Defaults

The Annotation Agent uses the `ModelSettings` system for flexible model selection, supporting tier shortcuts, provider aliases, and exact model names.

### Model Resolution Process

```mermaid
flowchart TD
    Input["User Input<br/>model parameter"]
    
    CheckNone{"model is None?"}
    GetDefault["get_agent_default('annotation', provider)"]
    
    ResolveAlias["resolve_model_name()<br/>ModelSettings"]
    
    TierCheck{"Is tier shortcut?<br/>(best/balanced/fast)"}
    AliasCheck{"Is alias?<br/>(gpt/claude/gemini)"}
    
    TierMap["Map to provider-specific tier"]
    AliasMap["Map to full model name"]
    PassThrough["Use exact model name"]
    
    FinalModel["Final Model Identifier"]
    
    Input --> CheckNone
    CheckNone -->|Yes| GetDefault
    CheckNone -->|No| ResolveAlias
    GetDefault --> ResolveAlias
    
    ResolveAlias --> TierCheck
    TierCheck -->|Yes| TierMap
    TierCheck -->|No| AliasCheck
    
    AliasCheck -->|Yes| AliasMap
    AliasCheck -->|No| PassThrough
    
    TierMap --> FinalModel
    AliasMap --> FinalModel
    PassThrough --> FinalModel
```

### Agent-Specific Defaults

The Annotation Agent has provider-specific defaults defined in `model_settings.json`:

| Provider | Default Model | Default Temperature |
|----------|--------------|---------------------|
| OpenRouter | `openai/gpt-5.1` | 0.0 |
| OpenAI | `gpt-5.1` | 0.0 |
| Anthropic | `claude-sonnet-4-5` | 0.0 |

The low temperature (0.0) ensures deterministic, reproducible annotations by minimizing random sampling in the LLM's output.

### Model Selection Examples

```python
# Using tier shortcuts
result = CASSIA.runCASSIA(
    model="best",           # Resolves to best model for provider
    provider="openrouter"
)

# Using provider aliases
result = CASSIA.runCASSIA(
    model="gpt",           # Resolves to gpt-5.1 for OpenAI
    provider="openai"
)

# Using exact model names
result = CASSIA.runCASSIA(
    model="anthropic/claude-opus-4.5",  # Exact OpenRouter model path
    provider="openrouter"
)

# Using agent defaults (None)
result = CASSIA.runCASSIA(
    model=None,            # Uses annotation agent default
    provider="openrouter"  # openai/gpt-5.1 @ temp=0.0
)
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:1-698]()
- [CASSIA_python/CASSIA/engine/tools_function.py:312-344]()
- [CASSIA_python/CASSIA/core/model_settings.py:337-367]()

---

## Extended Thinking (Reasoning Parameter)

The Annotation Agent supports an optional `reasoning` parameter for models that offer extended thinking capabilities. This allows the model to deliberate longer before producing an answer, improving accuracy for complex or ambiguous cell types.

### Supported Models

| Model Family | Extended Thinking Support |
|--------------|---------------------------|
| GPT-5 series | ✅ Native (via `reasoning_effort` parameter) |
| Claude Opus 4.5 | ✅ Native (via `thinking` feature) |
| Other models | ❌ Parameter ignored |

### Reasoning Levels

The `reasoning` parameter accepts three effort levels:

- **"low"**: Minimal extended thinking (~1-5 seconds)
- **"medium"**: Moderate deliberation (~5-15 seconds)
- **"high"**: Maximum thinking time (~15-60 seconds)

### Usage

```python
# String format (recommended)
result = CASSIA.runCASSIA(
    model="gpt-5.1",
    reasoning="high",        # Extended thinking for complex cases
    marker_list=markers,
    tissue="brain",
    species="human"
)

# Dictionary format (advanced)
result = CASSIA.runCASSIA(
    model="anthropic/claude-opus-4.5",
    reasoning={"effort": "medium"},
    marker_list=markers
)
```

The reasoning parameter is normalized internally by `_normalize_reasoning()` and passed to provider-specific functions.

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:154-172]()
- [CASSIA_python/CASSIA/engine/tools_function.py:310-311]()
- [CASSIA_python/README.md:1-66]()

---

## Validator Involvement

The Annotation Agent integrates with the Validation Agent through the `validator_involvement` parameter, which controls the strictness of consistency checking applied to LLM outputs.

### Validation Levels

| Level | Description | Use Case |
|-------|-------------|----------|
| `"v0"` | **Strict validation** | High-stakes annotations, publication-quality results |
| `"v1"` | **Moderate validation** (default) | General use, balanced speed and accuracy |

The validator runs after the initial LLM response to check for:
- Consistency between marker genes and predicted cell type
- Logical coherence in reasoning
- Biological plausibility

If validation fails, the agent may request the LLM to revise its response, creating an iterative refinement loop.

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:266]()
- High-level architecture Diagram 6 (validation state)

---

## Reference-Augmented Annotation

The Annotation Agent can optionally enhance annotations with scientific literature through the Reference Agent. This feature is particularly useful for rare, novel, or complex cell types.

### Reference Workflow Integration

```mermaid
flowchart TD
    Start["runCASSIA() with use_reference=True"]
    
    CheckAgent{"ReferenceAgent<br/>available?"}
    
    InitAgent["Initialize ReferenceAgent<br/>(provider, model)"]
    
    Complexity["Assess Marker Complexity<br/>get_reference_for_markers()"]
    
    RuleScore["Rule-based Scoring<br/>• Rare markers<br/>• Novel combinations<br/>• Ambiguous patterns"]
    
    LLMScore["Optional LLM Assessment<br/>preliminary_cell_type"]
    
    FinalScore["Complexity Score<br/>0-100"]
    
    Decision{"Score >= threshold?"}
    
    Retrieve["Retrieve References<br/>literature databases"]
    Format["format_reference_for_prompt()"]
    
    Inject["Inject into additional_info"]
    
    StandardAnnot["Standard Annotation<br/>(no reference)"]
    
    EnhancedAnnot["Enhanced Annotation<br/>(with reference context)"]
    
    Result["Return with reference_info"]
    
    Start --> CheckAgent
    CheckAgent -->|Yes| InitAgent
    CheckAgent -->|No| StandardAnnot
    
    InitAgent --> Complexity
    Complexity --> RuleScore
    RuleScore --> LLMScore
    LLMScore --> FinalScore
    
    FinalScore --> Decision
    Decision -->|Yes| Retrieve
    Decision -->|No| StandardAnnot
    
    Retrieve --> Format
    Format --> Inject
    Inject --> EnhancedAnnot
    
    StandardAnnot --> Result
    EnhancedAnnot --> Result
```

### Reference Parameters

```python
result, history, ref_info = CASSIA.runCASSIA(
    model="gpt-5.1",
    marker_list=markers,
    tissue="brain",
    species="mouse",
    use_reference=True,           # Enable reference retrieval
    reference_threshold=40,       # Complexity threshold (0-100)
    reference_provider="openrouter",  # Provider for complexity assessment
    reference_model="fast",       # Model for complexity assessment
    skip_reference_llm=False,     # Use LLM for complexity scoring
    verbose=True                  # Print reference info
)

# Reference info dictionary
ref_info = {
    "reference_used": bool,           # Whether reference was retrieved
    "complexity_score": float,        # Calculated complexity (0-100)
    "preliminary_cell_type": str,     # Initial cell type guess
    "references_used": list,          # List of PMIDs/DOIs retrieved
    "reason": str                     # Explanation for decision
}
```

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:347-417]()
- [CASSIA_python/CASSIA/engine/tools_function.py:105-118]()

---

## Input Validation

The Annotation Agent performs comprehensive input validation before processing to ensure data quality and prevent common errors.

### Validation Checks

```mermaid
graph TD
    subgraph "validate_runCASSIA_inputs()"
        CheckMarkers["Marker List Validation<br/>• Not empty<br/>• Valid gene symbols<br/>• Proper format"]
        
        CheckTemp["Temperature Validation<br/>• Range: 0.0-1.0<br/>• Numeric type<br/>• Not None"]
        
        CheckTissue["Tissue Validation<br/>• String type<br/>• Not empty<br/>• Strip whitespace"]
        
        CheckSpecies["Species Validation<br/>• String type<br/>• Not empty<br/>• Common values"]
        
        CheckProvider["Provider Validation<br/>• Valid provider name<br/>• or HTTP URL<br/>• API key check"]
        
        CheckModel["Model Validation<br/>• String type<br/>• Resolvable name<br/>• Provider compatibility"]
        
        CheckValidator["Validator Validation<br/>• 'v0' or 'v1'<br/>• String type"]
    end
    
    Result["Return Validated Dict<br/>or raise CASSIAValidationError"]
    
    CheckMarkers --> Result
    CheckTemp --> Result
    CheckTissue --> Result
    CheckSpecies --> Result
    CheckProvider --> Result
    CheckModel --> Result
    CheckValidator --> Result
```

### Error Handling

If validation fails, a `CASSIAValidationError` is raised with a clear, actionable message:

```python
try:
    result = CASSIA.runCASSIA(
        marker_list=[],  # Invalid: empty list
        tissue="",       # Invalid: empty string
        temperature=2.0  # Invalid: out of range
    )
except CASSIAValidationError as e:
    print(f"Validation failed: {e}")
    # Provides specific error message about which parameter failed
```

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:322-340]()
- [CASSIA_python/CASSIA/core/validation.py]() (imported functions)
- [CASSIA_python/CASSIA/core/exceptions.py]() (CASSIAValidationError)

---

## Output Format

The Annotation Agent returns a structured tuple containing the annotation result, conversation history, and optional reference information.

### Output Structure

```python
(analysis_result, conversation_history, reference_info) = CASSIA.runCASSIA(...)
```

#### 1. Analysis Result Tuple

```python
analysis_result = (
    main_cell_type,      # str: Primary cell type (e.g., "T cell")
    sub_cell_type,       # str: Specific subtype (e.g., "CD8+ effector T cell")
    key_markers,         # str: Supporting markers (e.g., "CD8A, CD8B, GZMB, PRF1")
    reasoning            # str: Explanation for annotation
)
```

#### 2. Conversation History List

```python
conversation_history = [
    ("system", "You are an expert biologist..."),
    ("user", "Analyze the following markers..."),
    ("assistant", "Based on the markers provided..."),
    ("user", "Please validate consistency..."),
    ("assistant", "The annotation is consistent because...")
]
```

Each entry is a `(role, message)` tuple tracking the full LLM conversation, including validation rounds.

#### 3. Reference Info Dictionary

```python
reference_info = {
    "reference_used": False,              # Whether literature was retrieved
    "complexity_score": None,             # Complexity assessment (0-100)
    "preliminary_cell_type": None,        # Initial cell type guess
    "references_used": [],                # PMIDs/DOIs retrieved
    "reason": "Reference disabled",       # Explanation
    "cell_type_range": []                 # Possible cell types from literature
}
```

### Example Usage

```python
# Run annotation
result, history, ref_info = CASSIA.runCASSIA(
    marker_list=["CD3D", "CD8A", "CD8B", "GZMB", "PRF1"],
    tissue="blood",
    species="human",
    model="gpt-5.1",
    provider="openai"
)

# Extract results
main_type, sub_type, markers, reasoning = result

print(f"Main cell type: {main_type}")
# Output: "T cell"

print(f"Subtype: {sub_type}")
# Output: "Cytotoxic CD8+ T cell"

print(f"Supporting markers: {markers}")
# Output: "CD8A, CD8B, GZMB, PRF1"

print(f"Number of conversation turns: {len(history)}")
# Output: 6 (system, user, assistant, validation rounds)
```

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:301-307]()
- [CASSIA_python/CASSIA/engine/tools_function.py:347-362]()

---

## Integration with Batch Processing

While `runCASSIA` handles single-cluster annotation, it serves as the building block for batch processing workflows through `runCASSIA_batch`.

### Single vs. Batch Annotation

```mermaid
graph TB
    subgraph "Single Cluster"
        Single["runCASSIA()<br/>one cluster"]
        SingleResult["One annotation result"]
        Single --> SingleResult
    end
    
    subgraph "Batch Processing"
        Batch["runCASSIA_batch()<br/>multiple clusters"]
        
        subgraph "Parallel Execution"
            Thread1["Worker 1<br/>runCASSIA()"]
            Thread2["Worker 2<br/>runCASSIA()"]
            Thread3["Worker 3<br/>runCASSIA()"]
            ThreadN["Worker N<br/>runCASSIA()"]
        end
        
        Progress["BatchProgressTracker<br/>real-time status"]
        BatchResult["Multiple results<br/>+ summary CSV"]
        
        Batch --> Thread1
        Batch --> Thread2
        Batch --> Thread3
        Batch --> ThreadN
        
        Thread1 --> Progress
        Thread2 --> Progress
        Thread3 --> Progress
        ThreadN --> Progress
        
        Progress --> BatchResult
    end
    
    SingleResult -.reused by.-> Thread1
    SingleResult -.reused by.-> Thread2
    SingleResult -.reused by.-> Thread3
    SingleResult -.reused by.-> ThreadN
```

The batch function uses `ThreadPoolExecutor` to run multiple `runCASSIA` calls in parallel, with `max_workers` controlling concurrency.

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:258-413]() (single annotation)
- [CASSIA_python/CASSIA/engine/tools_function.py]() (batch processing functions)
- [CASSIA_python/CASSIA/core/progress_tracker.py]() (BatchProgressTracker)

---

## Performance Considerations

The Annotation Agent's performance depends on several factors related to LLM API calls, network latency, and parallel processing.

### Performance Factors

| Factor | Impact | Mitigation Strategy |
|--------|--------|---------------------|
| **Model size** | Larger models = slower inference | Use tier shortcuts ("fast" for quick analyses) |
| **Network latency** | API call overhead | Use local LLMs for low-latency requirements |
| **Marker list length** | Longer prompts = slower processing | Limit to top 50-100 markers via preprocessing |
| **Validation rounds** | Multiple LLM calls if inconsistent | Use `validator_involvement="v1"` for speed |
| **Reasoning parameter** | Extended thinking adds 5-60s | Reserve for complex cases only |
| **Reference retrieval** | Additional API call + literature lookup | Use threshold to limit to complex cases |

### Optimization Tips

```python
# Fast annotation (lower cost, faster)
result = CASSIA.runCASSIA(
    model="fast",                    # Fast tier model
    temperature=0,                   # Deterministic (no sampling)
    marker_list=markers[:50],        # Limit marker count
    validator_involvement="v1",      # Moderate validation
    use_reference=False,             # Disable reference
    provider="openrouter"
)

# High-quality annotation (higher cost, slower)
result = CASSIA.runCASSIA(
    model="best",                    # Best tier model
    temperature=0,                   # Still deterministic
    reasoning="high",                # Extended thinking
    marker_list=markers[:100],       # More markers
    validator_involvement="v0",      # Strict validation
    use_reference=True,              # Enable reference
    reference_threshold=30,          # Lower threshold
    provider="openrouter"
)
```

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:258-413]()
- [CASSIA_python/CASSIA/core/model_settings.py]() (tier definitions)

---

## Error Handling and Retry Logic

The Annotation Agent implements robust error handling for LLM API failures, with automatic retry mechanisms for transient errors.

### Error Categories

```mermaid
graph TD
    subgraph "Error Types"
        ValError["Validation Errors<br/>CASSIAValidationError"]
        AuthError["Authentication Errors<br/>Invalid API key"]
        RateError["Rate Limit Errors<br/>429 status"]
        NetError["Network Errors<br/>Timeout, connection"]
        ModelError["Model Errors<br/>Invalid model name"]
        ParseError["Parse Errors<br/>Invalid JSON response"]
    end
    
    subgraph "Error Handling"
        FailFast["Fail Fast<br/>(validation)"]
        Retry["Retry with Backoff<br/>(rate limit, network)"]
        FallbackModel["Fallback to Default<br/>(model errors)"]
        ManualParse["Manual Extraction<br/>(parse errors)"]
    end
    
    ValError --> FailFast
    AuthError --> FailFast
    
    RateError --> Retry
    NetError --> Retry
    
    ModelError --> FallbackModel
    ParseError --> ManualParse
```

### Retry Configuration

The retry logic is implemented in `llm_utils.py` via the `call_llm` function:

- **Max retries**: Configurable (default: 3)
- **Backoff strategy**: Exponential (2^attempt seconds)
- **Retry conditions**: Rate limits (429), temporary network errors (500, 502, 503)
- **No retry**: Validation errors, authentication errors, invalid input

**Sources:**
- [CASSIA_python/CASSIA/core/validation.py]() (validation exceptions)
- [CASSIA_python/CASSIA/core/exceptions.py]() (error classes)
- [CASSIA_python/CASSIA/core/llm_utils.py]() (retry logic)
- [CASSIA_python/CASSIA/core/logging_config.py]() (error logging)

---

## Code Architecture Summary

The Annotation Agent's implementation spans multiple modules with clear separation of concerns:

```mermaid
graph TB
    subgraph "Entry Point"
        RunCASSIA["runCASSIA()<br/>tools_function.py:258-413"]
    end
    
    subgraph "Validation Layer"
        Validate["validate_runCASSIA_inputs()<br/>validation.py"]
        APIValidate["_validate_single_provider()<br/>api_validation.py"]
    end
    
    subgraph "Configuration Layer"
        ModelSettings["ModelSettings.resolve_model_name()<br/>model_settings.py:166-236"]
        AgentDefaults["get_agent_default()<br/>model_settings.py:337-367"]
    end
    
    subgraph "Core Logic"
        RunCore["_run_core_analysis()<br/>tools_function.py:217-255"]
        
        subgraph "Provider Implementations"
            OpenAIFunc["run_cell_type_analysis()<br/>main_function_code.py"]
            AnthropicFunc["run_cell_type_analysis_claude()<br/>main_function_code.py"]
            OpenRouterFunc["run_cell_type_analysis_openrouter()<br/>main_function_code.py"]
            CustomFunc["run_cell_type_analysis_custom()<br/>main_function_code.py"]
        end
    end
    
    subgraph "LLM Interface"
        CallLLM["call_llm()<br/>llm_utils.py"]
        Retry["Retry Logic with Backoff"]
    end
    
    subgraph "Optional Agents"
        RefAgent["ReferenceAgent<br/>reference_agent.py"]
        ValidAgent["Validation Agent<br/>main_function_code.py"]
        FormatAgent["Formatting Agent<br/>main_function_code.py"]
    end
    
    RunCASSIA --> Validate
    Validate --> APIValidate
    APIValidate --> ModelSettings
    ModelSettings --> AgentDefaults
    AgentDefaults --> RunCore
    
    RunCore --> OpenAIFunc
    RunCore --> AnthropicFunc
    RunCore --> OpenRouterFunc
    RunCore --> CustomFunc
    
    OpenAIFunc --> CallLLM
    AnthropicFunc --> CallLLM
    OpenRouterFunc --> CallLLM
    CustomFunc --> CallLLM
    
    CallLLM --> Retry
    
    RunCASSIA -.optional.-> RefAgent
    CallLLM --> ValidAgent
    ValidAgent --> FormatAgent
```

**Sources:**
- [CASSIA_python/CASSIA/engine/tools_function.py:1-1445]()
- [CASSIA_python/CASSIA/core/model_settings.py:1-698]()
- [CASSIA_python/CASSIA/core/validation.py]()
- [CASSIA_python/CASSIA/core/llm_utils.py]()

---