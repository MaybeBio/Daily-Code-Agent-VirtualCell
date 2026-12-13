

CASSIA's model settings system provides a sophisticated yet user-friendly approach to LLM model management, featuring fuzzy name matching, tier-based shortcuts, and comprehensive alias support. This system abstracts away the complexity of managing different provider-specific model names, allowing you to work with intuitive shortcuts while maintaining precision control when needed. The architecture supports three primary providers (OpenAI, Anthropic, OpenRouter) plus custom OpenAI-compatible endpoints, with intelligent fallback mechanisms ensuring robust operation across deployment scenarios.

## Architecture Overview

The model settings system is built around a hierarchical resolution pipeline that prioritizes user convenience without sacrificing flexibility. At its core, the `ModelSettings` class manages a JSON-based configuration file that encodes provider-specific model mappings, alias definitions, and pipeline defaults. The system follows a strict resolution priority: tier shortcuts (best, balanced, fast, recommended) take precedence, followed by provider-specific aliases, then global aliases, and finally pass-through for exact model names. This design enables both rapid prototyping with simple shortcuts and precise production configuration with explicit model specifications.

```mermaid
flowchart TD
    A[Input: model_name + provider] --> B{Is tier shortcut?}
    B -->|Yes| C[Resolve from providers.tier]
    B -->|No| D{Is provider-specific alias?}
    C --> E[Return resolved model]
    D -->|Yes| F[Resolve from aliases.provider_specific]
    D -->|No| G{Is global alias?}
    F --> H[Note resolution + Return]
    G -->|Yes| I[Resolve from aliases.global]
    G -->|No| J{Is exact model name?}
    I --> H
    J -->|Yes| K[Pass-through unchanged]
    J -->|No| L[Return input unchanged]
    
    style C fill:#e1f5e1
    style F fill:#e1f5e1
    style I fill:#e1f5e1
    style K fill:#fff4e1
```

The configuration loading mechanism implements a robust fallback strategy. The system first attempts to locate `model_settings.json` in the package data directory (`CASSIA/data/model_settings.json`), then searches the same directory as the `model_settings.py` module, parent directories for development scenarios, and finally resorts to hardcoded fallback settings if no configuration file is found. This multi-tier approach ensures that the system functions reliably whether running from an installed package, development environment, or containerized deployment.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L42-L75), [README_model_settings.md](CASSIA_python/CASSIA/data/README_model_settings.md#L8-L28)

## Tier Shortcuts System

Tier shortcuts provide a powerful abstraction layer for model selection based on performance-cost tradeoffs. The system supports four predefined tiers: `best`, `balanced`, `fast`, and `recommended`. Each provider maps these tiers to specific model names optimized for different use cases. This approach allows you to specify quality requirements rather than memorizing exact model identifiers, while the system automatically translates these intentions into the appropriate provider-specific model names.

| Tier | OpenAI | Anthropic | OpenRouter | Use Case |
|------|--------|-----------|------------|----------|
| **best** | gpt-5.1 | claude-opus-4-5 | anthropic/claude-sonnet-4.5 | Highest quality annotation, critical decisions |
| **balanced** | gpt-4o | claude-sonnet-4-5 | openai/gpt-5.1 | Production workloads, quality-cost equilibrium |
| **fast** | gpt-5-mini | claude-haiku-4-5 | google/gemini-2.5-flash | Rapid prototyping, large-scale batch processing |
| **recommended** | gpt-5.1 | claude-sonnet-4-5 | anthropic/claude-sonnet-4.5 | Default choice for most users |

The tier resolution occurs at the highest priority in the resolution pipeline, making it instantly accessible and unambiguous. When you specify a tier shortcut, the system directly looks up the corresponding model in the `providers` section of the configuration file, bypassing alias resolution entirely. This design ensures that tier shortcuts are always interpreted consistently regardless of any alias definitions that might conflict. For custom HTTP-based providers (non-standard providers specified as URLs), tier shortcuts are not supported, and the system requires explicit model names.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L32-L33), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L5-L23), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L181-L188)

## Provider-Specific Aliases

Provider-specific aliases enable fuzzy matching of model names within each provider's namespace. These aliases accommodate common shorthand, version abbreviations, and intuitive nicknames that users might naturally use. The alias resolution is context-aware—the same alias can map to different models depending on the provider specified, providing maximum flexibility while maintaining predictability.

For example, the alias "gpt" resolves to `gpt-5.1` for OpenAI but to `openai/gpt-5.1` for OpenRouter, reflecting the different naming conventions across providers. Similarly, "claude" maps to `claude-sonnet-4-5` for Anthropic, while on OpenRouter it becomes `anthropic/claude-sonnet-4.5` to include the provider prefix. This provider-aware resolution prevents ambiguity and ensures that aliases behave consistently within each provider's context.

**OpenAI aliases include:**
- `gpt`, `gpt5`, `gpt-5`, `5.1` → gpt-5.1
- `gpt4`, `gpt-4`, `4o`, `gpt4o` → gpt-4o
- `mini`, `gpt-mini` → gpt-5-mini

**Anthropic aliases include:**
- `claude`, `claude4`, `claude-4` → claude-sonnet-4-5
- `sonnet`, `sonnet4`, `sonnet-4` → claude-sonnet-4-5
- `opus`, `opus4`, `opus-4` → claude-opus-4-5
- `haiku`, `haiku4`, `haiku-4` → claude-haiku-4-5

**OpenRouter aliases are particularly extensive**, covering models from multiple providers:
- `gemini`, `flash`, `gemini-flash` → google/gemini-2.5-flash
- `deepseek`, `deepseek-chat` → deepseek/deepseek-chat
- `llama`, `llama3` → meta-llama/llama-3.1-70b-instruct
- `mistral`, `mistral-large` → mistralai/mistral-large-latest

When an alias match is found, the system prints a notification message (unless verbose=False is set) to inform you of the resolution. This transparency helps you understand which specific model is being used and aids in debugging unexpected behavior. The message format is: `Note: Resolved '{alias}' to '{model}' for {provider}`.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L138-L160), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L24-L103), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L198-L211)

## Global Aliases

Global aliases provide provider-independent shortcuts that resolve to the same model across all providers. Currently, the global alias system focuses on Anthropic's Claude family, which maintains consistent naming across providers. These aliases are particularly useful when writing provider-agnostic code or when you want to ensure consistent behavior regardless of which provider is selected.

The available global aliases are:
- `sonnet` → claude-sonnet-4-5
- `opus` → claude-opus-4-5
- `haiku` → claude-haiku-4-5

Global aliases are resolved after provider-specific aliases in the priority chain. This means that if a provider defines its own version of an alias (e.g., OpenRouter might define a provider-specific "sonnet" alias), that takes precedence over the global definition. However, for providers without a provider-specific definition, the global alias provides a consistent fallback. This design ensures that you can use familiar model family names confidently across all supported providers.

> [!TIP]
> When working with multiple providers simultaneously (e.g., using OpenAI for annotation and OpenRouter for scoring), consider using exact model names rather than global aliases to avoid confusion about which model will be used for each provider.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L138-L160), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L104-L109)

## Pipeline and Agent Defaults

The model settings system integrates deeply with CASSIA's pipeline architecture, providing intelligent defaults for different stages of the annotation workflow. These defaults are organized into two categories: `pipeline_defaults` for stage-level model selection and `agent_defaults` for granular agent-specific configuration including temperature settings.

### Pipeline Defaults

Pipeline defaults specify which model to use for each major pipeline stage: annotation, scoring, merging, and annotation boost. These defaults are provider-specific, allowing each provider to optimize models for different tasks based on their strengths. For example, OpenAI defaults to gpt-5.1 for annotation and scoring, but switches to gpt-5-mini for merging tasks where lower cost is acceptable. Anthropic uses claude-sonnet-4-5 for most tasks but employs claude-haiku-4-5 for merging. OpenRouter demonstrates a mixed approach, using OpenAI's gpt-5.1 for annotation, Anthropic's claude-sonnet-4.5 for scoring, and Google's gemini-2.5-flash for merging.

### Agent Defaults

Agent defaults provide more granular control, specifying both the model and temperature for each specific agent type. This configuration enables fine-tuning of agent behavior based on the task requirements. The system recognizes seven agent types:

| Agent Type | Purpose | Typical Temperature |
|------------|---------|---------------------|
| **annotation** | Primary cell type annotation | 0.0 (deterministic) |
| **scoring** | Quality assessment of annotations | 0.0 (deterministic) |
| **merging** | Combining hierarchical annotations | 0.0 (deterministic) |
| **subclustering** | Identifying subpopulations | 0.0 (deterministic) |
| **subclustering_n** | Subclustering with exploration | 0.3 (moderate creativity) |
| **annotation_boost** | Iterative deep analysis | 0.1-0.3 (slight creativity) |
| **uncertainty** | Quantifying prediction uncertainty | 0.0-0.3 (task-dependent) |

The `runCASSIA_pipeline` function automatically resolves model parameters by first consulting `get_pipeline_defaults()` for the specified provider, then applying any user-provided overrides. This layered approach enables sensible defaults while allowing precise customization for specific use cases. The resolution logic ensures that individual stage model parameters override the overall_provider default, and explicit model names override alias resolution.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L307-L335), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L337-L367), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L113-L163), [pipeline.py](CASSIA_python/CASSIA/pipeline/pipeline.py#L119-L137)

## Configuration File Structure

The `model_settings.json` file follows a hierarchical JSON structure with several top-level sections. Understanding this structure is essential for customizing model settings for your specific requirements.

```mermaid
graph TD
    A[model_settings.json] --> B[version & last_updated]
    A --> C[providers - tier shortcuts]
    A --> D[aliases - fuzzy matching]
    A --> E[pipeline_defaults - stage models]
    A --> F[agent_defaults - agent configs]
    
    C --> C1[openai: best, balanced, fast, recommended]
    C --> C2[anthropic: best, balanced, fast, recommended]
    C --> C3[openrouter: best, balanced, fast, recommended]
    
    D --> D1[provider_specific]
    D --> D2[global]
    
    D1 --> D1a[openai: gpt, gpt4, mini, etc.]
    D1 --> D1b[anthropic: claude, sonnet, opus, etc.]
    D1 --> D1c[openrouter: gemini, deepseek, llama, etc.]
    
    E --> E1[openai: annotation, score, merge, annotationboost]
    E --> E2[anthropic: annotation, score, merge, annotationboost]
    E --> E3[openrouter: annotation, score, merge, annotationboost]
    
    F --> F1[openai: 7 agent types with model + temp]
    F --> F2[anthropic: 7 agent types with model + temp]
    F --> F3[openrouter: 7 agent types with model + temp]
```

The **version** field (currently "2.2.0") and **last_updated** field track the configuration schema and help maintain backward compatibility. The **providers** section contains the tier shortcut mappings for each supported provider. The **aliases** section is divided into `provider_specific` (aliases that depend on the provider) and `global` (provider-independent aliases). The **pipeline_defaults** section defines which model each provider uses for each pipeline stage. The **agent_defaults** section provides detailed configuration for each agent type, including both model and temperature settings.

The configuration file is loaded as a Python dictionary by the `ModelSettings` class, which makes it easy to programmatically inspect and modify settings. The system validates provider names against a predefined set (`VALID_PROVIDERS = {"openai", "anthropic", "openrouter"}`) and raises clear error messages for unknown providers. For custom HTTP-based providers (specified with URLs starting with `http://` or `https://`), the system applies a different set of rules that primarily support alias resolution without tier shortcuts.

Sources: [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L1-L5), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L35-L36), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L190-L197)

## Python API Reference

The Python API provides several high-level functions for interacting with the model settings system. These functions are exported at the package level for convenient access: `from CASSIA import resolve_model_name, get_recommended_model, print_available_models`.

**resolve_model_name(model_name, provider, verbose=True)**

This is the core function for model name resolution. It takes a model name (which can be a tier shortcut, alias, or exact model name), a provider name, and an optional verbose flag. Returns a tuple of `(resolved_model_name, provider)`. The function follows the resolution priority chain and prints notification messages when aliases are resolved.

```python
from CASSIA import resolve_model_name

# Using tier shortcuts
model, provider = resolve_model_name("best", "openai")
# Returns: ("gpt-5.1", "openai")

# Using aliases (prints: Note: Resolved 'gpt' to 'gpt-5.1' for openai)
model, provider = resolve_model_name("gpt", "openai")
# Returns: ("gpt-5.1", "openai")

# Using exact names (no resolution note)
model, provider = resolve_model_name("gpt-4o", "openai")
# Returns: ("gpt-4o", "openai")

# Suppressing resolution notes
model, provider = resolve_model_name("gpt", "openai", verbose=False)
# Returns: ("gpt-5.1", "openai") silently
```

**get_available_aliases(provider=None)**

Returns a dictionary of available aliases, optionally filtered by provider. The returned dictionary has two sections: `provider_specific` (aliases that work only with specific providers) and `global` (aliases that work with any provider).

**print_available_models()** and **print_available_aliases()**

These utility functions print formatted lists of available models and aliases, useful for interactive exploration and debugging. They display tier mappings, provider-specific aliases, and global aliases in a human-readable format.

**ModelSettings Class**

For advanced use cases, you can directly instantiate the `ModelSettings` class with an optional custom configuration path:

```python
from CASSIA.core.model_settings import ModelSettings

# Use default configuration
settings = ModelSettings()

# Use custom configuration file
settings = ModelSettings(config_path="/path/to/custom_model_settings.json")

# Access methods
model = settings.get_model_for_tier("best", "openai")
defaults = settings.get_pipeline_defaults("anthropic")
agent_config = settings.get_agent_default("annotation", "openrouter")
```

The class provides thread-safe initialization through the `get_model_settings()` function, which returns a singleton instance using a lock to prevent race conditions in multi-threaded environments.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L443-L473), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L488-L500), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L428-L436), [__init__.py](CASSIA_python/CASSIA/__init__.py#L53-L58)

## R API Reference

The R package provides reticulate-based bindings to the Python model settings functionality, maintaining a consistent API surface across both languages. All R functions return lists that mirror the Python return values for easy programmatic access.

**resolve_model_name(model_name, provider)**

Resolves a model name through the fuzzy matching system and returns a list with `model` and `provider` elements. The function internally calls the Python implementation and converts the tuple to an R list.

```r
library(CASSIA)

# Resolve tier shortcuts
result <- resolve_model_name("best", "openai")
# Returns: list(model = "gpt-5.1", provider = "openai")

# Resolve aliases
result <- resolve_model_name("gemini", "openrouter")
# Returns: list(model = "google/gemini-2.5-flash", provider = "openrouter")

# Exact model names pass through unchanged
result <- resolve_model_name("gpt-4o", "openai")
# Returns: list(model = "gpt-4o", provider = "openai")
```

**get_recommended_model(provider, use_case)**

Gets the recommended model for a specific provider and use case. Valid use cases include "annotation", "scoring", "annotation_boost", and "merging". Returns a list with `model` and `provider` elements.

**get_model_info(model_name, provider)**

Retrieves detailed information about a specific model, including capabilities, cost tier, and recommended use cases. Returns `NULL` if the model is not found in the configuration.

**list_models(provider, cost_tier, use_case)**

Lists available models with optional filtering by provider, cost tier (very_low, low, medium, high), and use case. Returns a data frame with model information for easy manipulation and analysis.

The R functions implement comprehensive error handling with tryCatch blocks that emit warning messages when Python calls fail. The `_get_py_model_settings` internal function manages the reticulate import logic, searching for the CASSIA Python module in the package namespace, parent frames, and global environment before attempting a direct import. This multi-tier approach ensures compatibility across different R execution environments including interactive sessions, package loading, and scripted execution.

Sources: [model_settings.R](CASSIA_R/R/model_settings.R#L32-L75), [model_settings.R](CASSIA_R/R/model_settings.R#L77-L107), [model_settings.R](CASSIA_R/R/model_settings.R#L109-L132), [model_settings.R](CASSIA_R/R/model_settings.R#L134-L172)

## Custom Configuration and Integration

The model settings system is designed for extensibility, supporting custom configuration files and integration with custom OpenAI-compatible API providers. When working with custom providers (specified as HTTP/HTTPS URLs), the system adapts its resolution logic to accommodate different naming conventions while maintaining the fuzzy alias functionality.

For custom providers, tier shortcuts are not supported since the system cannot assume which models correspond to each tier. However, provider-specific alias resolution still works if you define aliases in a custom configuration file. To use custom configuration, create a `model_settings.json` file with your desired mappings and pass the path to the `ModelSettings` constructor.

> [!TIP]
> When integrating custom OpenAI-compatible providers, use exact model names rather than relying on the built-in alias system. This avoids confusion and ensures your code works predictably with the custom provider's model namespace.

The system integrates seamlessly with the main CASSIA functions. The `Agent` class in `main_function_code.py` accepts model and provider parameters that are passed directly to `call_llm`, which internally uses `resolve_model_name` for fuzzy matching. Similarly, `runCASSIA_pipeline` and `runCASSIA_batch` both support the model resolution system through their model and provider parameters.

The test suite in `Test/05_model_settings/` provides comprehensive examples of the resolution system in action, including tests for tier shortcuts, alias resolution, practical usage with `runCASSIA`, and error handling for invalid inputs. These tests serve as both validation of the system behavior and additional documentation for common usage patterns.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L213-L236), [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L25-L60), [test_model_settings.py](Test/05_model_settings/test_model_settings.py#L43-L100)

## Next Steps

With model settings and aliases configured, you may want to explore related configuration topics:

- **[Custom OpenAI-Compatible API Providers](26-custom-openai-compatible-api-providers)** - Learn how to integrate custom LLM providers with OpenAI-compatible APIs
- **[Reasoning Token Configuration](27-reasoning-token-configuration-for-advanced-models)** - Configure extended reasoning capabilities for advanced models like GPT-5 and Claude Opus 4.5
- **[Prompt Engineering and System Prompts](28-prompt-engineering-and-system-prompts)** - Understand how to customize prompts for different use cases

For practical application of model settings in your annotation workflows, refer to:
- **[runCASSIA_batch: Parallel Cluster Annotation](10-runcassia_batch-parallel-cluster-annotation)** - Using model parameters in batch annotation
- **[runCASSIA_pipeline: End-to-End Automated Workflow](11-runcassia_pipeline-end-to-end-automated-workflow)** - Managing multiple pipeline stages with different models