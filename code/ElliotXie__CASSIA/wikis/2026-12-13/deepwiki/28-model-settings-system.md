# Model Settings System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [CASSIA_R/NAMESPACE](CASSIA_R/NAMESPACE)
- [CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_R/inst/python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py](CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py](CASSIA_R/inst/python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_R/inst/python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_R/inst/python/CASSIA/core/model_settings.py](CASSIA_R/inst/python/CASSIA/core/model_settings.py)
- [CASSIA_R/inst/python/CASSIA/data/model_settings.json](CASSIA_R/inst/python/CASSIA/data/model_settings.json)
- [CASSIA_R/inst/python/CASSIA/engine/tools_function.py](CASSIA_R/inst/python/CASSIA/engine/tools_function.py)
- [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py](CASSIA_R/inst/python/CASSIA/evaluation/scoring.py)
- [CASSIA_R/inst/python/CASSIA/reports/generate_reports.py](CASSIA_R/inst/python/CASSIA/reports/generate_reports.py)
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py](CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py)
- [CASSIA_python/CASSIA/agents/merging/merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py](CASSIA_python/CASSIA/agents/subclustering/subclustering.py)
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py](CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py)
- [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py)
- [CASSIA_python/CASSIA/data/model_settings.json](CASSIA_python/CASSIA/data/model_settings.json)
- [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py)
- [CASSIA_python/CASSIA/evaluation/scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py)
- [CASSIA_python/CASSIA/reports/generate_reports.py](CASSIA_python/CASSIA/reports/generate_reports.py)
- [Test/156_input_validation/test_ensembl_markers.csv](Test/156_input_validation/test_ensembl_markers.csv)
- [Test/156_input_validation/test_entrez_markers.csv](Test/156_input_validation/test_entrez_markers.csv)
- [Test/156_input_validation/test_symbol_markers.csv](Test/156_input_validation/test_symbol_markers.csv)
- [docs/cassia_javascript/cassia-web/app/layout.tsx](docs/cassia_javascript/cassia-web/app/layout.tsx)
- [docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts](docs/cassia_javascript/cassia-web/lib/utils/model-settings.ts)

</details>



## Purpose and Scope

The Model Settings System provides centralized configuration and resolution of LLM models across all CASSIA agents and workflows. This page explains how CASSIA manages model selection through tier shortcuts (`best`, `balanced`, `fast`), model aliases (`gpt`, `claude`, `gemini`), and agent-specific defaults defined in `model_settings.json`.

For information about configuring specific LLM providers (OpenAI, Anthropic, OpenRouter), see [Provider Configuration](#9.1). For API key management, see [API Key Management](#9.3). For extended thinking modes on GPT-5 models, see [Reasoning Parameter](#9.4).

---

## Architecture Overview

The model settings system consists of three main components: a JSON configuration file, a Python class that manages model resolution, and integration points throughout the agent framework.

```mermaid
graph TB
    subgraph "Configuration Layer"
        JSON["model_settings.json<br/>Centralized Config"]
    end
    
    subgraph "Core Module: model_settings.py"
        MS["ModelSettings class"]
        RMN["resolve_model_name()"]
        GAD["get_agent_default()"]
        GPD["get_pipeline_defaults()"]
    end
    
    subgraph "Agent Integration Points"
        ANN["Annotation Agent<br/>subclustering.py:52"]
        SCORE["Scoring Agent<br/>scoring.py:33"]
        BOOST["Annotation Boost<br/>annotation_boost.py:43"]
        MERGE["Merging Agent<br/>merging_annotation.py:57"]
        UNC["Uncertainty Agent<br/>Uncertainty_quantification.py:104"]
    end
    
    subgraph "Resolution Outputs"
        RESOLVED["Resolved Model Name"]
        TEMP["Temperature Setting"]
        PROV["Provider Selection"]
    end
    
    JSON --> MS
    MS --> RMN
    MS --> GAD
    MS --> GPD
    
    RMN --> RESOLVED
    GAD --> RESOLVED
    GAD --> TEMP
    GPD --> RESOLVED
    
    ANN --> GAD
    SCORE --> GAD
    BOOST --> GAD
    MERGE --> GAD
    UNC --> GAD
    
    RESOLVED --> ANN
    TEMP --> ANN
    RESOLVED --> SCORE
    TEMP --> SCORE
```

**Sources:** 
- [CASSIA_python/CASSIA/core/model_settings.py:1-500]()
- [CASSIA_python/CASSIA/data/model_settings.json:1-163]()
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:50-56]()
- [CASSIA_python/CASSIA/evaluation/scoring.py:32-38]()
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:41-47]()

---

## Configuration File Structure

The `model_settings.json` file defines all model configurations and mappings. It contains four main sections:

| Section | Purpose | Location in JSON |
|---------|---------|------------------|
| `providers` | Tier shortcuts for each provider | Lines 4-23 |
| `aliases` | Model name aliases (provider-specific and global) | Lines 24-112 |
| `pipeline_defaults` | Default models for pipeline stages | Lines 113-132 |
| `agent_defaults` | Model and temperature per agent | Lines 133-161 |

### Providers Section

Maps tier shortcuts to actual model names for each provider:

```json
{
  "providers": {
    "openai": {
      "best": "gpt-5.1",
      "balanced": "gpt-4o",
      "fast": "gpt-5-mini",
      "recommended": "gpt-5.1"
    },
    "anthropic": {
      "best": "claude-opus-4-5",
      "balanced": "claude-sonnet-4-5",
      "fast": "claude-haiku-4-5",
      "recommended": "claude-sonnet-4-5"
    },
    "openrouter": {
      "best": "anthropic/claude-sonnet-4.5",
      "balanced": "openai/gpt-5.1",
      "fast": "google/gemini-2.5-flash",
      "recommended": "anthropic/claude-sonnet-4.5"
    }
  }
}
```

### Aliases Section

Provides user-friendly shortcuts that map to full model names:

| Alias Type | Examples | Provider Scope |
|------------|----------|----------------|
| Provider-specific | `gpt` → `gpt-5.1`, `claude` → `claude-sonnet-4-5` | Single provider |
| Global | `sonnet` → `claude-sonnet-4-5`, `opus` → `claude-opus-4-5` | All providers |
| Version shortcuts | `4o` → `gpt-4o`, `mini` → `gpt-5-mini` | Provider-specific |

### Agent Defaults Section

Each agent has its own default model and temperature optimized for its task:

```json
{
  "agent_defaults": {
    "openrouter": {
      "annotation": {"model": "openai/gpt-5.1", "temperature": 0},
      "scoring": {"model": "anthropic/claude-sonnet-4.5", "temperature": 0},
      "merging": {"model": "google/gemini-2.5-flash", "temperature": 0},
      "subclustering": {"model": "anthropic/claude-sonnet-4.5", "temperature": 0},
      "subclustering_n": {"model": "anthropic/claude-sonnet-4.5", "temperature": 0.3},
      "annotation_boost": {"model": "anthropic/claude-sonnet-4.5", "temperature": 0.1},
      "uncertainty": {"model": "openai/gpt-5.1", "temperature": 0}
    }
  }
}
```

**Sources:**
- [CASSIA_python/CASSIA/data/model_settings.json:1-163]()
- [CASSIA_R/inst/python/CASSIA/data/model_settings.json:1-163]()

---

## Tier Shortcuts

Tier shortcuts provide a simple way to select models based on quality/cost trade-offs without needing to know specific model names.

### Available Tiers

| Tier | Purpose | OpenAI Default | Anthropic Default | OpenRouter Default |
|------|---------|----------------|-------------------|-------------------|
| `best` | Highest quality | `gpt-5.1` | `claude-opus-4-5` | `anthropic/claude-sonnet-4.5` |
| `balanced` | Quality/cost balance | `gpt-4o` | `claude-sonnet-4-5` | `openai/gpt-5.1` |
| `fast` | Speed/cost optimized | `gpt-5-mini` | `claude-haiku-4-5` | `google/gemini-2.5-flash` |
| `recommended` | General purpose | `gpt-5.1` | `claude-sonnet-4-5` | `anthropic/claude-sonnet-4.5` |

### Usage

Tier shortcuts are resolved through the `ModelSettings.resolve_model_name()` method:

```python
from CASSIA.core.model_settings import ModelSettings

settings = ModelSettings()
model, provider = settings.resolve_model_name("best", "openai")
# Returns: ("gpt-5.1", "openai")
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:32-33]()
- [CASSIA_python/CASSIA/core/model_settings.py:166-226]()
- [CASSIA_python/CASSIA/data/model_settings.json:4-23]()

---

## Model Aliases

Model aliases provide intuitive shortcuts for commonly used models. There are two types: provider-specific and global.

### Provider-Specific Aliases

These aliases only work with their designated provider:

```mermaid
graph LR
    subgraph "OpenAI Aliases"
        gpt["gpt"] --> gpt51["gpt-5.1"]
        gpt4["gpt4"] --> gpt4o["gpt-4o"]
        mini["mini"] --> gptmini["gpt-5-mini"]
    end
    
    subgraph "Anthropic Aliases"
        claude["claude"] --> sonnet45["claude-sonnet-4-5"]
        opus["opus"] --> opus45["claude-opus-4-5"]
        haiku["haiku"] --> haiku45["claude-haiku-4-5"]
    end
    
    subgraph "OpenRouter Aliases"
        gemini["gemini"] --> flash["google/gemini-2.5-flash"]
        deepseek["deepseek"] --> dschat["deepseek/deepseek-chat"]
        llama["llama"] --> llama70b["meta-llama/llama-3.1-70b-instruct"]
    end
```

### Global Aliases

Global aliases work across all providers but resolve to provider-specific model names:

| Global Alias | Resolves To |
|--------------|-------------|
| `sonnet` | `claude-sonnet-4-5` |
| `opus` | `claude-opus-4-5` |
| `haiku` | `claude-haiku-4-5` |

### Alias Resolution Example

When an alias is used, the system prints a resolution message:

```python
model, provider = settings.resolve_model_name("gpt", "openai")
# Prints: Note: Resolved 'gpt' to 'gpt-5.1' for openai
# Returns: ("gpt-5.1", "openai")
```

The `verbose` parameter can disable these messages:

```python
model, provider = settings.resolve_model_name("gpt", "openai", verbose=False)
# No output, just returns: ("gpt-5.1", "openai")
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:138-164]()
- [CASSIA_python/CASSIA/core/model_settings.py:220-224]()
- [CASSIA_python/CASSIA/data/model_settings.json:24-112]()

---

## Agent-Specific Defaults

Each agent in CASSIA has optimized default model and temperature settings based on its task requirements.

### Agent Default Configuration

```mermaid
graph TB
    subgraph "Agent Types and Defaults"
        ANN["annotation<br/>Model: gpt-5.1<br/>Temp: 0"]
        SCORE["scoring<br/>Model: claude-sonnet-4.5<br/>Temp: 0"]
        MERGE["merging<br/>Model: gemini-2.5-flash<br/>Temp: 0"]
        SUB["subclustering<br/>Model: claude-sonnet-4.5<br/>Temp: 0"]
        SUBN["subclustering_n<br/>Model: claude-sonnet-4.5<br/>Temp: 0.3"]
        BOOST["annotation_boost<br/>Model: claude-sonnet-4.5<br/>Temp: 0.1"]
        UNC["uncertainty<br/>Model: gpt-5.1<br/>Temp: 0"]
    end
    
    GAD_FUNC["get_agent_default()<br/>model_settings.py:337"]
    
    GAD_FUNC --> ANN
    GAD_FUNC --> SCORE
    GAD_FUNC --> MERGE
    GAD_FUNC --> SUB
    GAD_FUNC --> SUBN
    GAD_FUNC --> BOOST
    GAD_FUNC --> UNC
```

### Temperature Settings Rationale

| Agent | Temperature | Rationale |
|-------|-------------|-----------|
| `annotation` | 0.0 | Deterministic cell type identification |
| `scoring` | 0.0 | Consistent quality evaluation |
| `merging` | 0.0 | Reproducible grouping decisions |
| `subclustering` | 0.0 | Single-run precision |
| `subclustering_n` | 0.3 | Variation across multiple runs for uncertainty quantification |
| `annotation_boost` | 0.1 | Slight creativity in hypothesis generation while maintaining focus |
| `uncertainty` | 0.0 | Consistent consensus scoring |

### Using Agent Defaults

Agents automatically apply defaults when model or temperature are not specified:

```python
from CASSIA.core.model_settings import get_agent_default

# Get defaults for annotation agent with OpenRouter
defaults = get_agent_default("annotation", "openrouter")
# Returns: {"model": "openai/gpt-5.1", "temperature": 0}

model = defaults["model"]
temperature = defaults["temperature"]
```

Example from subclustering agent:

```python
# From subclustering.py:50-56
if model is None or temperature is None:
    defaults = get_agent_default("subclustering", provider)
    if model is None:
        model = defaults["model"]
    if temperature is None:
        temperature = defaults["temperature"]
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:337-367]()
- [CASSIA_python/CASSIA/core/model_settings.py:369-414]()
- [CASSIA_python/CASSIA/data/model_settings.json:133-161]()
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:50-56]()

---

## Model Resolution Process

The `ModelSettings` class provides a multi-stage resolution process that handles tier shortcuts, aliases, and exact model names.

### Resolution Priority

```mermaid
flowchart TD
    Start["resolve_model_name(model, provider)"] --> CheckEmpty{"model_name<br/>empty?"}
    CheckEmpty -->|Yes| Error1["ValueError:<br/>Model name cannot be empty"]
    CheckEmpty -->|No| CheckProvider{"provider<br/>specified?"}
    
    CheckProvider -->|No| Error2["ValueError:<br/>Provider must be specified"]
    CheckProvider -->|Yes| CheckCustom{"Is custom<br/>HTTP provider?"}
    
    CheckCustom -->|Yes| CustomAlias["Try alias resolution"]
    CheckCustom -->|No| CheckTier{"Is tier<br/>shortcut?"}
    
    CheckTier -->|Yes| ResolveTier["Resolve from providers section<br/>e.g., 'best' → 'gpt-5.1'"]
    CheckTier -->|No| TryProviderAlias["Try provider-specific alias<br/>e.g., 'gpt' → 'gpt-5.1'"]
    
    TryProviderAlias --> FoundProviderAlias{"Alias<br/>found?"}
    FoundProviderAlias -->|Yes| PrintNote["Print resolution note<br/>(if verbose=True)"]
    FoundProviderAlias -->|No| TryGlobalAlias["Try global alias<br/>e.g., 'sonnet' → 'claude-sonnet-4-5'"]
    
    TryGlobalAlias --> FoundGlobalAlias{"Alias<br/>found?"}
    FoundGlobalAlias -->|Yes| PrintNote
    FoundGlobalAlias -->|No| PassThrough["Pass through unchanged<br/>(exact model name)"]
    
    CustomAlias --> FoundCustomAlias{"Alias<br/>found?"}
    FoundCustomAlias -->|Yes| PrintNote
    FoundCustomAlias -->|No| PassThrough
    
    ResolveTier --> Return["Return (resolved_model, provider)"]
    PrintNote --> Return
    PassThrough --> Return
```

### Resolution Examples

| Input | Provider | Resolution Path | Output |
|-------|----------|-----------------|--------|
| `"best"` | `"openai"` | Tier shortcut | `("gpt-5.1", "openai")` |
| `"gpt"` | `"openai"` | Provider-specific alias | `("gpt-5.1", "openai")` |
| `"sonnet"` | `"openai"` | Global alias | `("claude-sonnet-4-5", "openai")` |
| `"gpt-4o"` | `"openai"` | Pass-through | `("gpt-4o", "openai")` |
| `"claude"` | `"openrouter"` | Provider-specific alias | `("anthropic/claude-sonnet-4.5", "openrouter")` |
| `"gemini"` | `"openrouter"` | Provider-specific alias | `("google/gemini-2.5-flash", "openrouter")` |

### Custom Provider Handling

For custom HTTP providers (e.g., `http://localhost:11434`), the system:
1. Skips tier shortcuts (not applicable to custom endpoints)
2. Attempts alias resolution
3. Passes through the model name unchanged if no alias matches

```python
# Custom provider example
model, provider = settings.resolve_model_name(
    "llama3", 
    "http://localhost:11434"
)
# Returns: ("llama3", "http://localhost:11434")
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:166-235]()
- [CASSIA_python/CASSIA/core/model_settings.py:138-164]()
- [CASSIA_python/CASSIA/core/model_settings.py:205-234]()

---

## ModelSettings Class API

The `ModelSettings` class provides the primary interface for model configuration management.

### Key Methods

| Method | Purpose | Returns |
|--------|---------|---------|
| `resolve_model_name(model_name, provider, verbose)` | Resolve model name with tier/alias support | `(str, str)` tuple |
| `get_agent_default(agent_name, provider)` | Get default model and temperature for agent | `Dict[str, any]` |
| `get_pipeline_defaults(provider)` | Get models for all pipeline stages | `Dict[str, str]` |
| `get_available_tiers()` | List available tier shortcuts | `list` |
| `get_available_providers()` | List supported providers | `list` |
| `get_available_aliases(provider)` | Get alias mappings for provider | `Dict` |
| `print_available_models()` | Display all tier mappings | None |
| `print_available_aliases()` | Display all alias mappings | None |

### Class Instantiation

```python
from CASSIA.core.model_settings import ModelSettings

# Use default config location
settings = ModelSettings()

# Use custom config file
settings = ModelSettings(config_path="/path/to/model_settings.json")
```

### Fallback Behavior

If `model_settings.json` is not found or cannot be parsed, the class falls back to hardcoded defaults defined in `_get_fallback_settings()` and `_get_fallback_aliases()`:

```python
# From model_settings.py:73-97
def _get_fallback_settings(self) -> Dict:
    """Fallback settings if JSON file is not available."""
    return {
        "providers": {
            "openai": {
                "best": "gpt-5.1",
                "balanced": "gpt-4o",
                "fast": "gpt-5-mini",
                "recommended": "gpt-5.1"
            },
            # ... more providers
        },
        "aliases": self._get_fallback_aliases()
    }
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:39-71]()
- [CASSIA_python/CASSIA/core/model_settings.py:73-97]()
- [CASSIA_python/CASSIA/core/model_settings.py:237-305]()

---

## Pipeline Defaults

Pipeline mode uses different models for different stages to optimize for both quality and cost.

### Stage-Specific Models

```mermaid
graph LR
    subgraph "OpenRouter Pipeline"
        OR_ANN["annotation<br/>openai/gpt-5.1"]
        OR_SCORE["score<br/>anthropic/claude-sonnet-4.5"]
        OR_MERGE["merge<br/>google/gemini-2.5-flash"]
        OR_BOOST["annotationboost<br/>anthropic/claude-sonnet-4.5"]
    end
    
    subgraph "OpenAI Pipeline"
        OAI_ANN["annotation<br/>gpt-5.1"]
        OAI_SCORE["score<br/>gpt-5.1"]
        OAI_MERGE["merge<br/>gpt-5-mini"]
        OAI_BOOST["annotationboost<br/>gpt-5.1"]
    end
    
    subgraph "Anthropic Pipeline"
        ANT_ANN["annotation<br/>claude-sonnet-4-5"]
        ANT_SCORE["score<br/>claude-sonnet-4-5"]
        ANT_MERGE["merge<br/>claude-haiku-4-5"]
        ANT_BOOST["annotationboost<br/>claude-sonnet-4-5"]
    end
```

### Stage Optimization Rationale

| Stage | Model Tier | Rationale |
|-------|-----------|-----------|
| `annotation` | Best/Balanced | Core task requiring highest accuracy |
| `score` | Best/Balanced | Quality evaluation requires strong reasoning |
| `merge` | Fast | Simple grouping task, cost-optimized |
| `annotationboost` | Best/Balanced | Iterative refinement needs quality |

### Retrieving Pipeline Defaults

```python
from CASSIA.core.model_settings import ModelSettings

settings = ModelSettings()
defaults = settings.get_pipeline_defaults("openrouter")

print(defaults)
# Output:
# {
#     'annotation': 'openai/gpt-5.1',
#     'score': 'anthropic/claude-sonnet-4.5', 
#     'merge': 'google/gemini-2.5-flash',
#     'annotationboost': 'anthropic/claude-sonnet-4.5'
# }
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:307-335]()
- [CASSIA_python/CASSIA/data/model_settings.json:113-132]()

---

## Integration with Agents

Agents integrate with the model settings system through the `get_agent_default()` function, which they call when model or temperature parameters are not explicitly provided.

### Agent Integration Pattern

```mermaid
sequenceDiagram
    participant User
    participant Agent as "Agent Function<br/>(e.g., runCASSIA_subclusters)"
    participant GAD as "get_agent_default()"
    participant MS as "ModelSettings"
    participant LLM as "call_llm()"
    
    User->>Agent: Call with model=None, temperature=None
    Agent->>GAD: get_agent_default("subclustering", provider)
    GAD->>MS: Load agent_defaults config
    MS-->>GAD: {"model": "...", "temperature": ...}
    GAD-->>Agent: Return defaults dict
    Agent->>Agent: Apply defaults if params None
    Agent->>LLM: call_llm(prompt, model, temperature, provider)
    LLM-->>Agent: LLM response
    Agent-->>User: Return results
```

### Code Examples from Agents

#### Subclustering Agent

```python
# From subclustering.py:275-281
def runCASSIA_subclusters(marker, major_cluster_info, output_name,
                       model=None, temperature=None, provider="openrouter", n_genes=50):
    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        defaults = get_agent_default("subclustering", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]
```

#### Annotation Boost Agent

```python
# From annotation_boost.py:41-47
def summarize_conversation_history(full_history: str, provider: str = "openrouter", 
                                  model: Optional[str] = None, 
                                  temperature: Optional[float] = None, 
                                  reasoning: Optional[str] = None) -> str:
    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        defaults = get_agent_default("annotation_boost", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]
```

#### Uncertainty Quantification Agent

```python
# From Uncertainty_quantification.py:102-109
def runCASSIA_batch_n_times(n, marker, output_name="cell_type_analysis_results", 
                           model=None, temperature=None, ...):
    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        get_agent_default = _get_agent_default()
        defaults = get_agent_default("uncertainty", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]
```

### Agent Name Mapping

| Agent Name | Used In Function | File Location |
|------------|------------------|---------------|
| `annotation` | `run_cell_type_analysis()` | `engine/main_function_code.py` |
| `scoring` | `prompt_creator_score()` | `evaluation/scoring.py:33` |
| `merging` | `merge_annotations()` | `agents/merging/merging_annotation.py:57` |
| `subclustering` | `runCASSIA_subclusters()` | `agents/subclustering/subclustering.py:277` |
| `subclustering_n` | `runCASSIA_n_subcluster()` | `agents/subclustering/subclustering.py:333` |
| `annotation_boost` | `summarize_conversation_history()` | `agents/annotation_boost/annotation_boost.py:43` |
| `uncertainty` | `runCASSIA_batch_n_times()` | `agents/uncertainty/Uncertainty_quantification.py:104` |

**Sources:**
- [CASSIA_python/CASSIA/agents/subclustering/subclustering.py:275-281]()
- [CASSIA_python/CASSIA/agents/annotation_boost/annotation_boost.py:41-47]()
- [CASSIA_python/CASSIA/agents/uncertainty/Uncertainty_quantification.py:102-109]()
- [CASSIA_python/CASSIA/evaluation/scoring.py:32-38]()
- [CASSIA_python/CASSIA/agents/merging/merging_annotation.py:56-60]()

---

## Helper Functions

The `model_settings` module provides convenient standalone functions that create a `ModelSettings` instance internally.

### resolve_model_name()

Standalone function for model name resolution:

```python
from CASSIA.core.model_settings import resolve_model_name

model, provider = resolve_model_name("best", "openai")
# Returns: ("gpt-5.1", "openai")
```

This function is a wrapper around `ModelSettings().resolve_model_name()`.

### get_agent_default()

Standalone function for retrieving agent defaults:

```python
from CASSIA.core.model_settings import get_agent_default

defaults = get_agent_default("annotation", "openrouter")
# Returns: {"model": "openai/gpt-5.1", "temperature": 0}
```

This function creates a `ModelSettings` instance and calls `get_agent_default()` on it.

### get_recommended_model()

Gets the recommended model for a provider:

```python
from CASSIA.core.model_settings import get_recommended_model

model = get_recommended_model("openai")
# Returns: "gpt-5.1"
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:416-456]()

---

## Usage Examples

### Basic Model Selection

```python
from CASSIA.core.model_settings import ModelSettings

settings = ModelSettings()

# Use tier shortcuts
model, provider = settings.resolve_model_name("best", "openai")
# ("gpt-5.1", "openai")

# Use aliases
model, provider = settings.resolve_model_name("gpt", "openai")
# Note: Resolved 'gpt' to 'gpt-5.1' for openai
# ("gpt-5.1", "openai")

# Use exact model names
model, provider = settings.resolve_model_name("gpt-4o", "openai")
# ("gpt-4o", "openai")
```

### Agent Default Retrieval

```python
from CASSIA.core.model_settings import get_agent_default

# Get annotation agent defaults for OpenRouter
defaults = get_agent_default("annotation", "openrouter")
model = defaults["model"]          # "openai/gpt-5.1"
temperature = defaults["temperature"]  # 0

# Get scoring agent defaults for OpenAI
defaults = get_agent_default("scoring", "openai")
model = defaults["model"]          # "gpt-5.1"
temperature = defaults["temperature"]  # 0
```

### Pipeline Configuration

```python
from CASSIA.core.model_settings import ModelSettings

settings = ModelSettings()

# Get all pipeline stage models
pipeline = settings.get_pipeline_defaults("openrouter")

annotation_model = pipeline["annotation"]        # "openai/gpt-5.1"
scoring_model = pipeline["score"]                # "anthropic/claude-sonnet-4.5"
merging_model = pipeline["merge"]                # "google/gemini-2.5-flash"
boost_model = pipeline["annotationboost"]        # "anthropic/claude-sonnet-4.5"
```

### Discovery and Inspection

```python
from CASSIA.core.model_settings import ModelSettings

settings = ModelSettings()

# List available tiers
tiers = settings.get_available_tiers()
# ['best', 'balanced', 'fast', 'recommended']

# List available providers
providers = settings.get_available_providers()
# ['openai', 'anthropic', 'openrouter']

# Get aliases for a provider
aliases = settings.get_available_aliases("openai")
# Returns dict with provider_specific and global aliases

# Print formatted model information
settings.print_available_models()
settings.print_available_aliases()
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:166-235]()
- [CASSIA_python/CASSIA/core/model_settings.py:237-305]()
- [CASSIA_python/CASSIA/core/model_settings.py:416-456]()

---

## Custom Configuration

Users can provide a custom `model_settings.json` file to override defaults.

### Custom Configuration Path

```python
from CASSIA.core.model_settings import ModelSettings

# Use custom config file
settings = ModelSettings(config_path="/path/to/my_model_settings.json")
```

### Configuration File Locations

The `ModelSettings` class searches for configuration files in this order:

1. User-provided `config_path` parameter
2. `<module_dir>/data/model_settings.json`
3. `<module_dir>/model_settings.json`
4. Fallback to hardcoded defaults

```python
# From model_settings.py:49-61
if config_path is None:
    current_dir = Path(__file__).parent
    possible_paths = [
        current_dir / "data" / "model_settings.json",
        current_dir / "model_settings.json",
    ]
    for path in possible_paths:
        if path.exists():
            config_path = path
            break
```

### Custom Configuration Example

Create a custom configuration to add new providers or modify defaults:

```json
{
  "version": "2.2.0",
  "providers": {
    "openai": {
      "best": "gpt-5.1",
      "balanced": "gpt-4o",
      "fast": "gpt-5-mini",
      "recommended": "gpt-5.1"
    }
  },
  "aliases": {
    "provider_specific": {
      "openai": {
        "my-model": "gpt-4o-custom-fine-tune"
      }
    }
  },
  "agent_defaults": {
    "openai": {
      "annotation": {"model": "gpt-5.1", "temperature": 0.1}
    }
  }
}
```

**Sources:**
- [CASSIA_python/CASSIA/core/model_settings.py:42-63]()
- [CASSIA_python/CASSIA/core/model_settings.py:65-71]()

---