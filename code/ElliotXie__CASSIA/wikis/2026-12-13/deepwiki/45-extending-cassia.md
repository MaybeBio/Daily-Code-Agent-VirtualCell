# Extending CASSIA

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/R/data.R](CASSIA_R/R/data.R)
- [CASSIA_R/R/model_settings.R](CASSIA_R/R/model_settings.R)
- [CASSIA_R/inst/python/CASSIA/__init__.py](CASSIA_R/inst/python/CASSIA/__init__.py)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_python/CASSIA.egg-info/PKG-INFO](CASSIA_python/CASSIA.egg-info/PKG-INFO)
- [CASSIA_python/CASSIA.egg-info/SOURCES.txt](CASSIA_python/CASSIA.egg-info/SOURCES.txt)
- [CASSIA_python/CASSIA.egg-info/requires.txt](CASSIA_python/CASSIA.egg-info/requires.txt)
- [CASSIA_python/CASSIA/__init__.py](CASSIA_python/CASSIA/__init__.py)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)
- [CASSIA_python/setup.py](CASSIA_python/setup.py)

</details>



This page provides technical guidance for developers who want to extend CASSIA's functionality by adding custom agents, integrating new LLM providers, or modifying the analysis pipeline. For usage of existing agents and workflows, see [Multi-Agent Framework](#8) and [Analysis Workflows](#7).

## Overview

CASSIA is designed with extensibility in mind, following a modular architecture where agents, providers, and pipeline stages are loosely coupled. The system provides well-defined extension points at three levels:

| Extension Level | Use Case | Key Files |
|----------------|----------|-----------|
| **Agent Level** | Add new analysis capabilities (e.g., trajectory inference, pathway analysis) | `CASSIA/agents/*/__init__.py` |
| **Provider Level** | Integrate new LLM APIs or local models | `CASSIA/core/model_settings.py`, `CASSIA/core/llm_utils.py` |
| **Pipeline Level** | Modify analysis workflows or add preprocessing steps | `CASSIA/pipeline/pipeline.py`, `CASSIA/engine/tools_function.py` |

---

## Package Architecture and Extension Points

The CASSIA package follows a layered architecture where each layer has specific extension mechanisms:

```mermaid
graph TB
    subgraph "User API Layer"
        API["Public Functions<br/>runCASSIA, runCASSIA_batch, etc."]
    end
    
    subgraph "Extension Point 1: Agent Layer"
        AA["agents/annotation_boost/<br/>annotation_boost.py"]
        SA["agents/subclustering/<br/>subclustering.py"]
        UA["agents/uncertainty/<br/>Uncertainty_quantification.py"]
        MA["agents/merging/<br/>merging_annotation.py"]
        RA["agents/reference_agent/<br/>reference_agent.py"]
        CA["agents/custom/<br/>YOUR_AGENT.py"]
    end
    
    subgraph "Extension Point 2: Core Layer"
        LLM["core/llm_utils.py<br/>call_llm()"]
        MS["core/model_settings.py<br/>ModelSettings class"]
        VAL["core/validation.py<br/>Input validation"]
    end
    
    subgraph "Extension Point 3: Provider Layer"
        OpenAI["OpenAI API"]
        Anthropic["Anthropic API"]
        OpenRouter["OpenRouter API"]
        Custom["Custom Provider<br/>HTTP base URL"]
    end
    
    subgraph "Extension Point 4: Pipeline Layer"
        PL["pipeline/pipeline.py<br/>runCASSIA_pipeline()"]
        TF["engine/tools_function.py<br/>Core workflow logic"]
    end
    
    API --> AA
    API --> SA
    API --> UA
    API --> MA
    API --> RA
    API --> CA
    
    AA --> LLM
    SA --> LLM
    UA --> LLM
    MA --> LLM
    RA --> LLM
    CA --> LLM
    
    LLM --> MS
    MS --> OpenAI
    MS --> Anthropic
    MS --> OpenRouter
    MS --> Custom
    
    API --> PL
    PL --> TF
    TF --> AA
    TF --> SA
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:1-347](), [CASSIA_python/CASSIA/core/model_settings.py:1-600](), [CASSIA_python/CASSIA/core/llm_utils.py:1-400]()

---

## Adding Custom Agents

### Agent Interface Pattern

All CASSIA agents follow a consistent pattern for integration with the framework. The key requirements are:

1. **Lazy imports** to avoid circular dependencies
2. **Agent default retrieval** from `model_settings.py`
3. **Unified LLM calling** through `call_llm()`
4. **Structured output parsing**

### Example: Subclustering Agent Structure

```mermaid
graph TD
    Entry["runCASSIA_subclusters()<br/>Entry point function"]
    Defaults["get_agent_default()<br/>Retrieve model/temp defaults"]
    Prompt["construct_prompt_from_csv_subcluster()<br/>Build specialized prompt"]
    LLM["subcluster_agent_annotate_subcluster()<br/>Wrapper around call_llm()"]
    Parse["extract_subcluster_results_with_llm()<br/>XML parsing with LLM"]
    CSV["write_results_to_csv()<br/>Save structured results"]
    
    Entry --> Defaults
    Defaults --> Prompt
    Prompt --> LLM
    LLM --> Parse
    Parse --> CSV
    
    LLM -.uses.-> CallLLM["call_llm()<br/>from core/llm_utils.py"]
```

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:258-307](), [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py:258-307]()

### Implementation Steps

#### Step 1: Create Agent Module Structure

Create a new directory under `CASSIA/agents/your_agent/`:

```
CASSIA/agents/your_agent/
├── __init__.py
└── your_agent.py
```

In `__init__.py`, export your main functions following the pattern from existing agents:

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/__init__.py:1-20]()

#### Step 2: Implement Lazy Imports

Use the lazy import pattern to avoid circular dependencies:

```python
# Handle both package and direct imports
try:
    from CASSIA.core.llm_utils import call_llm
    from CASSIA.core.model_settings import get_agent_default
except ImportError:
    try:
        from ...core.llm_utils import call_llm
        from ...core.model_settings import get_agent_default
    except ImportError:
        from llm_utils import call_llm
        from model_settings import get_agent_default
```

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:1-18](), [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:8-17]()

#### Step 3: Define Agent-Specific Defaults

Add your agent's defaults to `CASSIA/core/data/model_settings.json`:

```json
{
  "agent_defaults": {
    "your_agent": {
      "openai": {
        "model": "gpt-4o",
        "temperature": 0.2
      },
      "anthropic": {
        "model": "claude-3-5-sonnet-latest",
        "temperature": 0.2
      },
      "openrouter": {
        "model": "openai/gpt-4o",
        "temperature": 0.2
      }
    }
  }
}
```

**Sources:** [CASSIA_python/CASSIA/core/model_settings.py:307-400]()

#### Step 4: Implement Core Agent Function

Follow the pattern of applying agent defaults if parameters are not specified:

```python
def run_your_agent(marker, output_name, model=None, temperature=None, 
                   provider="openrouter", **kwargs):
    """
    Your agent's main entry point.
    
    Args:
        marker: Input data
        output_name: Output file path
        model: Model name (defaults to agent's recommended model)
        temperature: Temperature (defaults to agent's recommended value)
        provider: LLM provider
        **kwargs: Agent-specific parameters
    
    Returns:
        Analysis results
    """
    # Apply agent defaults if not specified
    if model is None or temperature is None:
        defaults = get_agent_default("your_agent", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]
    
    # Build prompt
    prompt = construct_your_prompt(marker, **kwargs)
    
    # Call LLM using unified interface
    result = call_llm(
        prompt=prompt,
        provider=provider,
        model=model,
        temperature=temperature,
        max_tokens=4096
    )
    
    # Parse and save results
    parsed = parse_your_results(result)
    save_results(parsed, output_name)
    
    return parsed
```

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:258-307](), [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:732-850]()

#### Step 5: Register Agent in Package Init

Add your agent to `CASSIA/__init__.py` for package-level export:

```python
# -----------------------------------------------------------------------------
# YOUR AGENT
# -----------------------------------------------------------------------------
try:
    from .agents.your_agent import (
        run_your_agent,
        your_agent_helper_function
    )
    _module_availability['your_agent'] = True
except ImportError as e:
    _module_availability['your_agent'] = False
    _import_errors['your_agent'] = str(e)
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:213-224](), [CASSIA_R/inst/python/CASSIA/__init__.py:213-224]()

### Parallel Execution Pattern

For agents that process multiple items, follow the batch processing pattern using `ThreadPoolExecutor`:

```python
from concurrent.futures import ThreadPoolExecutor, as_completed

def run_batch_analysis(n, marker, base_output_name, model=None, 
                       temperature=None, provider="openrouter", 
                       max_workers=5):
    """Run agent n times in parallel."""
    
    def single_analysis(i):
        output_name = f"{base_output_name}_{i+1}.csv"
        return run_your_agent(
            marker=marker,
            output_name=output_name,
            model=model,
            temperature=temperature,
            provider=provider
        )
    
    failed_iterations = []
    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(single_analysis, i): i for i in range(n)}
        result_files = []
        
        for future in as_completed(futures):
            i = futures[future]
            try:
                result_file = future.result()
                print(f"Iteration {i+1} completed → {result_file}")
                result_files.append(result_file)
            except Exception as exc:
                print(f"Iteration {i+1} failed: {exc}")
                failed_iterations.append((i+1, str(exc)))
    
    # Handle failures appropriately
    if len(result_files) == 0 and len(failed_iterations) > 0:
        raise RuntimeError(f"All {n} iterations failed")
    
    return result_files
```

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:311-467](), [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:76-201]()

---

## Integrating New LLM Providers

### Provider Integration Architecture

```mermaid
graph LR
    User["User Code<br/>runCASSIA()"]
    Resolve["resolve_model_name()<br/>model_settings.py"]
    CallLLM["call_llm()<br/>llm_utils.py"]
    
    subgraph "Provider Routing"
        CheckProvider["Check provider type"]
        OpenAI["call_openai()"]
        Anthropic["call_anthropic()"]
        OpenRouter["call_openrouter()"]
        Custom["call_custom_openai()"]
    end
    
    User --> Resolve
    Resolve --> CallLLM
    CallLLM --> CheckProvider
    CheckProvider -->|"provider='openai'"| OpenAI
    CheckProvider -->|"provider='anthropic'"| Anthropic
    CheckProvider -->|"provider='openrouter'"| OpenRouter
    CheckProvider -->|"provider starts with http"| Custom
    
    OpenAI --> API1["OpenAI API"]
    Anthropic --> API2["Anthropic API"]
    OpenRouter --> API3["OpenRouter API"]
    Custom --> API4["Custom API<br/>OpenAI-compatible"]
```

**Sources:** [CASSIA_python/CASSIA/core/llm_utils.py:1-400](), [CASSIA_python/CASSIA/core/model_settings.py:166-236]()

### Adding a Standard Provider

#### Step 1: Add Provider to Model Settings

Update `CASSIA/core/data/model_settings.json` to include your provider:

```json
{
  "providers": {
    "openai": { ... },
    "anthropic": { ... },
    "openrouter": { ... },
    "your_provider": {
      "best": "your-provider/best-model",
      "balanced": "your-provider/balanced-model",
      "fast": "your-provider/fast-model",
      "recommended": "your-provider/recommended-model"
    }
  },
  "aliases": {
    "provider_specific": {
      "your_provider": {
        "shortname": "your-provider/full-model-name"
      }
    }
  }
}
```

**Sources:** [CASSIA_python/CASSIA/core/model_settings.py:73-137]()

#### Step 2: Implement Provider Function in llm_utils.py

Add a new function following the OpenAI-compatible pattern:

```python
def call_your_provider(
    prompt: str,
    model: str,
    temperature: float = 0.0,
    max_tokens: int = 4000,
    reasoning: Optional[Dict] = None
) -> str:
    """
    Call your provider's API.
    
    Args:
        prompt: The prompt text
        model: Model identifier
        temperature: Generation temperature
        max_tokens: Maximum tokens to generate
        reasoning: Optional reasoning configuration
    
    Returns:
        Generated text response
    """
    api_key = os.environ.get("YOUR_PROVIDER_API_KEY")
    if not api_key:
        raise ValueError("YOUR_PROVIDER_API_KEY not set")
    
    # Initialize client (adjust based on provider's SDK)
    client = YourProviderClient(api_key=api_key)
    
    # Build request parameters
    params = {
        "model": model,
        "messages": [{"role": "user", "content": prompt}],
        "temperature": temperature,
        "max_tokens": max_tokens
    }
    
    # Handle reasoning if supported
    if reasoning and "effort" in reasoning:
        params["reasoning"] = reasoning
    
    # Make API call with retry logic
    response = client.chat.completions.create(**params)
    
    return response.choices[0].message.content
```

**Sources:** [CASSIA_python/CASSIA/core/llm_utils.py:100-300]()

#### Step 3: Update call_llm Routing

Add your provider to the routing logic in `call_llm()`:

```python
def call_llm(
    prompt: str,
    provider: str = "openrouter",
    model: str = None,
    temperature: float = 0.0,
    max_tokens: int = 4000,
    reasoning: Optional[Union[str, Dict]] = None
) -> str:
    """Unified LLM calling interface."""
    
    # Normalize provider
    provider_lower = provider.lower().strip()
    
    # Route to appropriate provider
    if provider_lower == "openai":
        return call_openai(prompt, model, temperature, max_tokens, reasoning)
    elif provider_lower == "anthropic":
        return call_anthropic(prompt, model, temperature, max_tokens, reasoning)
    elif provider_lower == "openrouter":
        return call_openrouter(prompt, model, temperature, max_tokens, reasoning)
    elif provider_lower == "your_provider":
        return call_your_provider(prompt, model, temperature, max_tokens, reasoning)
    elif provider_lower.startswith("http"):
        # Custom OpenAI-compatible endpoint
        return call_custom_openai(provider, api_key, prompt, model, 
                                 temperature, max_tokens, reasoning)
    else:
        raise ValueError(f"Unknown provider: {provider}")
```

**Sources:** [CASSIA_python/CASSIA/core/llm_utils.py:1-100]()

#### Step 4: Add API Key Management

Add functions to `CASSIA/engine/tools_function.py`:

```python
def set_your_provider_api_key(api_key):
    """Set the Your Provider API key in environment variables."""
    os.environ["YOUR_PROVIDER_API_KEY"] = api_key

def set_api_key(api_key, provider="openai"):
    """Set API key for any provider."""
    if provider.lower() == "your_provider":
        os.environ["YOUR_PROVIDER_API_KEY"] = api_key
    # ... existing providers ...
```

**Sources:** [CASSIA_python/CASSIA/engine/tools_function.py:174-205]()

### Using Custom OpenAI-Compatible Endpoints

For providers that implement the OpenAI API specification, no code changes are needed. Simply pass the base URL as the provider:

```python
# Example: Using a local Ollama instance
runCASSIA(
    marker_list=["CD8A", "CD8B", "GZMK"],
    tissue="blood",
    species="human",
    model="llama3.2",
    provider="http://localhost:11434/v1"  # Custom base URL
)

# Example: Using DeepSeek via custom endpoint
runCASSIA(
    marker_list=["CD8A", "CD8B", "GZMK"],
    tissue="blood",
    species="human",
    model="deepseek-chat",
    provider="https://api.deepseek.com/v1"
)
```

The `provider` parameter accepts any HTTP/HTTPS URL. The system automatically detects base URLs (strings starting with `http://` or `https://`) and routes through the OpenAI-compatible handler.

**Sources:** [CASSIA_python/CASSIA/engine/tools_function.py:217-256](), [CASSIA_python/CASSIA/core/model_settings.py:196-236]()

---

## Modifying the Analysis Pipeline

### Pipeline Execution Flow

```mermaid
graph TD
    Start["runCASSIA_pipeline()"]
    ValidateInput["validate_runCASSIA_batch_inputs()"]
    PrepareMarker["Convert gene IDs<br/>Get top markers"]
    
    subgraph "Stage 1: Batch Annotation"
        Batch["runCASSIA_batch()<br/>Parallel annotation"]
        SaveSummary["Save _summary.csv<br/>_conversations.json"]
    end
    
    subgraph "Stage 2: Quality Scoring"
        Score["runCASSIA_score_batch()<br/>Evaluate quality"]
        SaveScored["Save _scored.csv"]
    end
    
    subgraph "Stage 3: Annotation Boost (Conditional)"
        CheckScore{"score >= threshold?"}
        Boost["runCASSIA_annotationboost()<br/>Iterative refinement"]
        SaveBoosted["Save _boosted.csv"]
    end
    
    subgraph "Stage 4: Merging (Optional)"
        CheckMerge{"merge_annotations?"}
        Merge["merge_annotations_all()<br/>Hierarchical grouping"]
        SaveMerged["Save _merged.csv"]
    end
    
    FinalResults["Save _FINAL_RESULTS.csv"]
    GenerateReport["generate_html_report()"]
    
    Start --> ValidateInput
    ValidateInput --> PrepareMarker
    PrepareMarker --> Batch
    Batch --> SaveSummary
    SaveSummary --> Score
    Score --> SaveScored
    SaveScored --> CheckScore
    CheckScore -->|"score < threshold"| Boost
    CheckScore -->|"score >= threshold"| CheckMerge
    Boost --> SaveBoosted
    SaveBoosted --> CheckMerge
    CheckMerge -->|"merge=True"| Merge
    CheckMerge -->|"merge=False"| FinalResults
    Merge --> SaveMerged
    SaveMerged --> FinalResults
    FinalResults --> GenerateReport
```

**Sources:** [CASSIA_python/CASSIA/pipeline/pipeline.py:1-600]()

### Adding Pipeline Stages

To add a new stage to the pipeline, modify `CASSIA/pipeline/pipeline.py`:

#### Example: Adding a Validation Stage

```python
def runCASSIA_pipeline(
    marker,
    output_file_name,
    # ... existing parameters ...
    # Add new parameters for your stage
    run_custom_validation=False,
    validation_model=None,
    validation_threshold=0.85
):
    """
    Extended pipeline with custom validation stage.
    """
    # ... existing preprocessing ...
    
    # Stage 1: Batch Annotation
    batch_result = runCASSIA_batch(...)
    
    # Stage 2: Quality Scoring
    score_result = runCASSIA_score_batch(...)
    
    # NEW STAGE: Custom Validation
    if run_custom_validation:
        print("\n=== Stage 2.5: Running Custom Validation ===")
        validation_results = run_custom_validation_agent(
            annotations=batch_result,
            model=validation_model or get_agent_default("validation", provider)["model"],
            threshold=validation_threshold
        )
        
        # Update results with validation scores
        df_scored["validation_score"] = validation_results["scores"]
        df_scored["validation_notes"] = validation_results["notes"]
        
        # Save intermediate results
        validation_file = f"{output_file_name}_validated.csv"
        df_scored.to_csv(validation_file, index=False)
        print(f"Validation results saved to {validation_file}")
    
    # Stage 3: Annotation Boost (conditional)
    if needs_boost:
        boost_result = runCASSIA_annotationboost(...)
    
    # ... rest of pipeline ...
```

**Sources:** [CASSIA_python/CASSIA/pipeline/pipeline.py:1-600]()

### Modifying runCASSIA_batch Behavior

To customize the batch processing workflow, modify or extend `runCASSIA_batch()` in `CASSIA/engine/tools_function.py`:

```python
def runCASSIA_batch_extended(
    marker,
    output_name,
    # ... standard parameters ...
    # Add custom preprocessing
    custom_preprocessor=None,
    custom_postprocessor=None,
    filter_low_quality=False,
    quality_threshold=0.7
):
    """
    Extended batch processing with custom hooks.
    """
    # Apply custom preprocessing if provided
    if custom_preprocessor:
        marker = custom_preprocessor(marker)
    
    # Standard batch processing
    results = runCASSIA_batch(
        marker=marker,
        output_name=output_name,
        # ... parameters ...
    )
    
    # Apply custom postprocessing
    if custom_postprocessor:
        results = custom_postprocessor(results)
    
    # Filter by quality if requested
    if filter_low_quality:
        results_df = pd.read_csv(f"{output_name}_summary.csv")
        
        # Score results
        scored = runCASSIA_score_batch(
            marker=marker,
            annotation_results=results_df,
            output_name=f"{output_name}_filtered"
        )
        
        # Keep only high-quality annotations
        high_quality = scored[scored["score"] >= quality_threshold * 100]
        high_quality.to_csv(f"{output_name}_high_quality.csv", index=False)
        
        print(f"Filtered {len(scored) - len(high_quality)} low-quality annotations")
    
    return results
```

**Sources:** [CASSIA_python/CASSIA/engine/tools_function.py:500-900]()

---

## R Package Extensions

### Adding R Wrappers for New Agents

When you add a new agent to the Python package, create corresponding R wrapper functions in `CASSIA_R/R/`:

#### Step 1: Create R Wrapper File

Create `CASSIA_R/R/your_agent.R`:

```R
#' Run Your Custom Agent
#'
#' @param marker DataFrame containing marker data
#' @param output_name Output file name
#' @param model Model to use (optional)
#' @param temperature Temperature parameter (optional)
#' @param provider LLM provider to use
#' @param ... Additional agent-specific parameters
#'
#' @export
run_your_agent <- function(marker, output_name, model = NULL, 
                           temperature = NULL, provider = "openrouter", ...) {
  .require_python("run_your_agent")
  
  # Convert R data frame to Python-compatible format
  marker_py <- reticulate::r_to_py(marker)
  
  # Call Python function
  result <- py_cassia$run_your_agent(
    marker = marker_py,
    output_name = output_name,
    model = model,
    temperature = temperature,
    provider = provider,
    ...
  )
  
  # Convert result back to R if needed
  if (!is.null(result)) {
    result <- reticulate::py_to_r(result)
  }
  
  return(result)
}
```

**Sources:** [CASSIA_R/R/subclustering.R:1-100](), [CASSIA_R/R/annotation_boost.R:1-100]()

#### Step 2: Export in NAMESPACE

Add your function to `CASSIA_R/NAMESPACE`:

```R
export(run_your_agent)
```

**Sources:** [CASSIA_R/NAMESPACE:1-59]()

#### Step 3: Update Package Documentation

Add roxygen documentation comments as shown in the example above. The documentation should include:
- Clear description of the function's purpose
- Parameter descriptions with types
- Return value description
- Usage examples in `@examples`
- `@export` tag for package export

**Sources:** [CASSIA_R/R/data.R:1-108]()

---

## Best Practices and Guidelines

### Code Organization

| Practice | Implementation | Example Location |
|----------|---------------|------------------|
| **Lazy Imports** | Use try/except blocks for multiple import paths | [subclustering.py:1-34]() |
| **Agent Defaults** | Always retrieve from `get_agent_default()` | [annotation_boost.py:42-47]() |
| **Unified LLM Calls** | Route through `call_llm()` not direct APIs | [subclustering.py:58-67]() |
| **Error Handling** | Wrap in try/except with informative messages | [Uncertainty_quantification.py:204-227]() |
| **Parallel Execution** | Use `ThreadPoolExecutor` for batch operations | [subclustering.py:415-467]() |

### Testing Your Extensions

Create test scripts following the pattern in `CASSIA_python_tutorial.py`:

```python
def test_your_agent():
    """Test your custom agent implementation."""
    import pandas as pd
    from CASSIA import run_your_agent, loadmarker
    
    # Load test data
    marker = loadmarker("processed")
    
    # Run with default parameters
    print("Testing with defaults...")
    result1 = run_your_agent(
        marker=marker,
        output_name="test_default"
    )
    
    # Run with custom parameters
    print("Testing with custom parameters...")
    result2 = run_your_agent(
        marker=marker,
        output_name="test_custom",
        model="gpt-4o",
        temperature=0.3,
        provider="openai"
    )
    
    # Verify outputs exist
    assert os.path.exists("test_default.csv")
    assert os.path.exists("test_custom.csv")
    
    print("All tests passed!")

if __name__ == "__main__":
    test_your_agent()
```

**Sources:** [CASSIA_python/CASSIA/CASSIA_python_tutorial.py:1-500]()

### Documentation Standards

Follow these documentation conventions:

1. **Docstrings**: Include Args, Returns, and Examples sections
2. **Type Hints**: Use for function parameters where appropriate
3. **Comments**: Explain non-obvious logic, especially in parsing code
4. **README Updates**: Document new agents in package README files

**Sources:** [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:258-273]()

### Version Compatibility

When adding extensions:

1. **Maintain backward compatibility**: New parameters should have default values
2. **Update version numbers**: Follow semantic versioning in `setup.py` and `DESCRIPTION`
3. **Test cross-platform**: Verify functionality in both Python and R packages
4. **Update dependencies**: Add any new requirements to `setup.py` and `DESCRIPTION`

**Sources:** [CASSIA_python/setup.py:1-43](), [CASSIA_python/CASSIA.egg-info/PKG-INFO:1-103]()

### Module Availability Tracking

Use the diagnostic system to track optional module availability:

```python
# In your agent's __init__.py or main module
_module_availability = {}
_import_errors = {}

try:
    from .your_agent import run_your_agent
    _module_availability['your_agent'] = True
except ImportError as e:
    _module_availability['your_agent'] = False
    _import_errors['your_agent'] = str(e)

# Users can check availability
from CASSIA import check_module_available
if check_module_available('your_agent'):
    from CASSIA import run_your_agent
```

**Sources:** [CASSIA_python/CASSIA/__init__.py:18-344]()

---

**Complete Sources:**
- [CASSIA_python/CASSIA/__init__.py:1-347]()
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:1-598]()
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:1-1000]()
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:1-700]()
- [CASSIA_python/CASSIA/core/model_settings.py:1-600]()
- [CASSIA_python/CASSIA/core/llm_utils.py:1-400]()
- [CASSIA_python/CASSIA/engine/tools_function.py:1-1200]()
- [CASSIA_python/CASSIA/pipeline/pipeline.py:1-600]()
- [CASSIA_python/setup.py:1-43]()
- [CASSIA_R/NAMESPACE:1-59]()
- [CASSIA_R/R/data.R:1-108]()
- [CASSIA_R/R/model_settings.R:1-345]()

---