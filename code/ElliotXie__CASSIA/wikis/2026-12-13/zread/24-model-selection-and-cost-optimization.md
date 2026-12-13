

CASSIA provides a sophisticated model selection system that balances annotation quality with computational cost through tier-based shortcuts, intelligent alias resolution, and agent-specific defaults. This guide explores how to leverage these features for optimal performance across different use cases.

## Understanding the Model Settings Architecture

The model settings system centers around a JSON-based configuration that defines model mappings, aliases, and defaults across three supported providers: OpenAI, Anthropic, and OpenRouter. This configuration enables flexible model selection while maintaining consistency across the annotation pipeline.

The architecture follows a hierarchical resolution pattern designed for both convenience and precision. When you specify a model, CASSIA processes your input through four resolution stages: tier shortcuts, provider-specific aliases, global aliases, and finally exact model name pass-through. This design allows you to use simple commands like `"fast"` for quick iterations or `"gpt-4o"` for precise model specification.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L1-L25), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L1-L45)

```mermaid
flowchart TD
    A[User Input Model Name] --> B{Is Tier Shortcut?}
    B -->|best/balanced/fast| C[Resolve to Provider's Tier Model]
    B -->|No| D{Is Provider Alias?}
    D -->|gpt/claude/gemini| E[Resolve to Provider's Default]
    D -->|No| F{Is Global Alias?}
    F -->|sonnet/opus/haiku| G[Resolve to Global Default]
    F -->|No| H[Use Exact Model Name]
    C --> I[Return Model + Provider]
    E --> I
    G --> I
    H --> I
    
    style C fill:#e3f2fd
    style E fill:#e3f2fd
    style G fill:#e3f2fd
    style H fill:#fff3e0
```

## Tier-Based Model Selection

CASSIA provides four tier shortcuts that abstract away model-specific details while targeting different quality-cost tradeoffs. These shortcuts map to the most appropriate models for each provider based on current performance benchmarks.

The **best** tier targets maximum annotation quality, ideal for critical analyses where accuracy outweighs cost considerations. For OpenAI, this maps to `gpt-5.1`; for Anthropic, `claude-opus-4-5`; and for OpenRouter, `anthropic/claude-sonnet-4.5`. The **balanced** tier offers a middle ground, using `gpt-4o` (OpenAI), `claude-sonnet-4-5` (Anthropic), or `openai/gpt-5.1` (OpenRouter). The **fast** tier prioritizes speed and cost efficiency for large-scale exploratory analyses, selecting `gpt-5-mini` (OpenAI), `claude-haiku-4-5` (Anthropic), or `google/gemini-2.5-flash` (OpenRouter).

> [!TIP]
> The **recommended** tier provides CASSIA's curated default for each provider: `gpt-5.1` for OpenAI and `claude-sonnet-4-5` for both Anthropic and OpenRouter. This tier represents the optimal balance for typical single-cell annotation workflows.

Sources: [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L5-L24)

| Tier | OpenAI | Anthropic | OpenRouter | Best Use Case |
|------|--------|-----------|------------|---------------|
| **best** | gpt-5.1 | claude-opus-4-5 | anthropic/claude-sonnet-4.5 | Publication-quality results, complex cell types |
| **balanced** | gpt-4o | claude-sonnet-4-5 | openai/gpt-5.1 | Standard analysis, quality-cost balance |
| **fast** | gpt-5-mini | claude-haiku-4-5 | google/gemini-2.5-flash | Large datasets, exploratory analysis |
| **recommended** | gpt-5.1 | claude-sonnet-4-5 | anthropic/claude-sonnet-4.5 | Default for most workflows |

## Fuzzy Model Name Resolution

CASSIA's alias system allows you to use simplified model names that automatically resolve to provider-specific models. This feature dramatically simplifies model specification while maintaining precision.

Provider-specific aliases map common shorthand to current model versions. For OpenAI, aliases like `"gpt"` resolve to `gpt-5.1`, `"gpt4"` to `gpt-4o`, and `"mini"` to `gpt-5-mini`. Anthropic aliases include `"claude"` mapping to `claude-sonnet-4-5`, `"sonnet"` to the same model, `"opus"` to `claude-opus-4-5`, and `"haiku"` to `claude-haiku-4-5`. OpenRouter extends this with additional aliases for Google models (`"gemini"`, `"flash"`), DeepSeek (`"deepseek"`), and Llama (`"llama"`).

Global aliases work across all providers: `"sonnet"` universally maps to Claude Sonnet models, `"opus"` to Claude Opus, and `"haiku"` to Claude Haiku. These are particularly useful when switching providers without changing model names.

> [!TIP]
> When using aliases, CASSIA prints a notification showing the resolution: `Note: Resolved 'gpt' to 'gpt-5.1' for openai`. This transparency helps you understand exactly which model is being used. To suppress this notification, use `verbose=False` in your function call.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L166-L236), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L26-L95)

```python
# Python examples
from CASSIA import resolve_model_name

# Tier shortcuts
model, provider = resolve_model_name("best", "openai")      # ('gpt-5.1', 'openai')
model, provider = resolve_model_name("fast", "anthropic")   # ('claude-haiku-4-5', 'anthropic')

# Provider aliases
model, provider = resolve_model_name("gemini", "openrouter")  # ('google/gemini-2.5-flash', 'openrouter')
model, provider = resolve_model_name("deepseek", "openrouter") # ('deepseek/deepseek-chat', 'openrouter')

# Exact model names (no resolution note)
model, provider = resolve_model_name("gpt-4o", "openai")     # ('gpt-4o', 'openai')
```

## Agent-Specific Model Defaults

Different agents in CASSIA's multi-agent system have distinct model requirements based on their tasks. The annotation agent performs the primary cell type identification and typically uses high-quality models with zero temperature for deterministic results. The scoring agent validates annotations and uses balanced models for quality assessment. The merging agent consolidates hierarchical annotations and can leverage faster models without significant quality loss.

Agent-specific defaults are configured per provider in `model_settings.json`, optimizing both cost and quality for each task. For OpenAI, annotation and scoring both use `gpt-5.1` at temperature 0, while merging uses the faster `gpt-5-mini`. Anthropic defaults assign `claude-sonnet-4-5` to annotation and scoring, with `claude-haiku-4-5` for merging. OpenRouter demonstrates cross-provider optimization: using `openai/gpt-5.1` for annotation, `anthropic/claude-sonnet-4.5` for scoring, and the very fast `google/gemini-2.5-flash` for merging.

Sources: [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L109-L163), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L337-L368)

| Agent | Task | OpenAI Model | Anthropic Model | OpenRouter Model | Temperature |
|-------|------|--------------|-----------------|------------------|-------------|
| **annotation** | Primary cell type identification | gpt-5.1 | claude-sonnet-4-5 | openai/gpt-5.1 | 0 |
| **scoring** | Quality validation | gpt-5.1 | claude-sonnet-4-5 | anthropic/claude-sonnet-4.5 | 0 |
| **merging** | Hierarchical consolidation | gpt-5-mini | claude-haiku-4-5 | google/gemini-2.5-flash | 0 |
| **subclustering** | Cluster refinement | gpt-5.1 | claude-sonnet-4-5 | anthropic/claude-sonnet-4.5 | 0 |
| **subclustering_n** | Subcluster naming | gpt-5.1 | claude-sonnet-4-5 | anthropic/claude-sonnet-4.5 | 0.3 |
| **annotation_boost** | Deep analysis iteration | gpt-5.1 | claude-sonnet-4-5 | anthropic/claude-sonnet-4.5 | 0.1 |
| **uncertainty** | Uncertainty quantification | gpt-5.1 | claude-sonnet-4-5 | openai/gpt-5.1 | 0 |

## Cost Optimization Strategies

CASSIA provides multiple pathways for cost optimization without sacrificing annotation quality. Understanding these strategies enables you to scale analyses efficiently while maintaining scientific rigor.

### Tier-Based Optimization

Start with the **fast** tier for exploratory analysis on large datasets. This provides quick insights into major cell populations and data quality. Once you've identified interesting clusters, re-annotate those specific clusters with the **balanced** or **best** tiers for detailed characterization. This staged approach minimizes costs on less interesting data while maximizing quality where it matters most.

### Pipeline-Level Optimization

The pipeline defaults demonstrate strategic model assignment across analysis stages. By using faster models for merging and more capable models for annotation, CASSIA achieves cost efficiency without compromising the core scientific output. You can further optimize by customizing pipeline defaults for your specific use case patterns.

### Provider Comparison

Different providers offer varying cost-performance characteristics. OpenRouter provides access to multiple model ecosystems, enabling cost optimization through model selection (e.g., using Google's Gemini Flash for merging). OpenAI's GPT-5-mini offers exceptional speed, while Anthropic's Haiku provides balanced performance with competitive pricing.

> [!TIP]
> For large-scale batch processing with `runCASSIA_batch()`, consider using the **fast** tier for the initial run to identify clusters of interest, then selectively re-annotate with higher-tier models. This approach can reduce costs by 60-80% while maintaining quality for critical cell types.

Sources: [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L166-L236), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L97-L107)

## Using Model Settings in Practice

### Python Implementation

Python users access model settings through imported functions that handle resolution automatically. When calling `runCASSIA()`, you can specify models using any supported format—tier shortcuts, aliases, or exact names. The system resolves these before making API calls.

```python
from CASSIA import runCASSIA, resolve_model_name, get_recommended_model

# Using tier shortcuts
result, history, ref_info = runCASSIA(
    marker_list=["CD3D", "CD3E", "CD8A"],
    tissue="blood",
    model="fast",  # Uses provider's fast model
    provider="openrouter"
)

# Using fuzzy aliases
result, history, ref_info = runCASSIA(
    marker_list=["MS4A1", "CD79A"],
    tissue="blood",
    model="claude",  # Resolves to claude-sonnet-4-5 for anthropic
    provider="anthropic"
)

# Getting recommended model for specific use case
rec = get_recommended_model(provider="openai", use_case="annotation")
# Returns: {'model': 'gpt-5.1', 'provider': 'openai'}

# Listing available aliases
aliases = resolve_model_name("", provider="openrouter")
```

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L443-L488), [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L236-L349)

### R Implementation

R users access the same model settings system through reticulate-wrapped functions, ensuring consistent behavior across languages. The R implementation calls the Python model settings module, maintaining feature parity.

```r
library(CASSIA)

# Using tier shortcuts
result <- runCASSIA(
    marker_list = c("CD3D", "CD3E", "CD8A"),
    tissue = "blood",
    model = "balanced",
    provider = "openai"
)

# Resolving model names
resolved <- resolve_model_name("gemini", "openrouter")
# Returns: list(model = "google/gemini-2.5-flash", provider = "openrouter")

# Getting recommended models
rec <- get_recommended_model(provider = "anthropic", use_case = "annotation")
# Returns: list(model = "claude-sonnet-4-5", provider = "anthropic")

# Listing available models
models <- list_models(provider = "openrouter", cost_tier = "low")
```

Sources: [model_settings.R](CASSIA_R/R/model_settings.R#L1-L200)

## Customizing Model Settings

CASSIA allows customization of model settings at multiple levels to suit your specific requirements and constraints.

### Temporary Override

For individual function calls, override defaults by specifying the model and provider directly:

```python
result, history, ref_info = runCASSIA(
    marker_list=["EPCAM", "KRT8", "KRT18"],
    tissue="lung",
    model="gpt-4o",  # Exact model specification
    provider="openai",
    temperature=0
)
```

### Agent-Level Customization

When building custom agents or modifying existing ones, use `get_agent_default()` to retrieve optimal settings:

```python
from CASSIA import get_agent_default

# Get optimal settings for scoring agent
defaults = get_agent_default("scoring", "openrouter")
# Returns: {'model': 'anthropic/claude-sonnet-4.5', 'temperature': 0}

# Use in custom agent
agent = Agent(
    model=defaults["model"],
    temperature=defaults["temperature"],
    provider="openrouter"
)
```

### Pipeline-Level Customization

For batch operations, use `get_pipeline_defaults()` to understand the full pipeline configuration:

```python
from CASSIA import get_pipeline_defaults

defaults = get_pipeline_defaults("openai")
# Returns: {
#     'annotation': 'gpt-5.1',
#     'score': 'gpt-5.1',
#     'merge': 'gpt-5-mini',
#     'annotationboost': 'gpt-5.1'
# }
```

### Permanent Configuration

For persistent customization across sessions, modify `model_settings.json` located in the CASSIA package data directory. This file controls all tier mappings, aliases, and defaults.

> [!TIP]
> The model settings system supports fallback to built-in configurations if the JSON file is unavailable, ensuring CASSIA functions correctly even with corrupted or missing configuration files.

Sources: [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L307-L423), [README_model_settings.md](CASSIA_python/CASSIA/data/README_model_settings.md#L1-L41)

## Testing Model Settings

Test 05 in the validation suite specifically tests model name resolution and provider shortcuts. This test ensures that tier shortcuts, fuzzy aliases, and exact model names resolve correctly across all supported providers.

The test suite validates:
- Tier shortcut resolution (best, balanced, fast, recommended)
- Provider-specific alias matching (gpt, claude, gemini, deepseek)
- Global alias functionality (sonnet, opus, haiku)
- Case-insensitive matching
- Exact name pass-through (no resolution notes)

Run the tests to verify your model settings configuration:

```bash
# Python
python Test/05_model_settings/test_model_settings.py

# R
Rscript Test/05_model_settings/test_model_settings.R
```

Test results are saved to `Test/05_model_settings/results/<timestamp>/` with detailed resolution logs and practical annotation outcomes.

Sources: [test_model_settings.py](Test/05_model_settings/test_model_settings.py#L1-L200), [README.md](Test/05_model_settings/README.md#L1-L40)

## Advanced: Custom Provider Integration

CASSIA supports custom OpenAI-compatible API providers through HTTP/HTTPS base URLs. When using custom providers, the model resolution system preserves your exact model names while still supporting alias resolution.

```python
# Custom provider with localhost LLM (e.g., Ollama)
result, history, ref_info = runCASSIA(
    marker_list=["CD3D", "CD3E"],
    tissue="blood",
    model="llama3",
    provider="http://localhost:11434/v1"  # Custom base URL
)

# Custom provider with API key
CASSIA.set_api_key("your-key", provider="https://your-api.com/v1")
result, history, ref_info = runCASSIA(
    marker_list=["MS4A1", "CD79A"],
    tissue="blood",
    model="your-custom-model",
    provider="https://your-api.com/v1"
)
```

For custom providers, API key management uses the `CUSTOMIZED_API_KEY` environment variable. Localhost URLs (containing "localhost" or "127.0.0.1") bypass API key requirements for local LLM deployments.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L1-L100), [tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L166-L220)

## Cost Estimation Guidelines

While exact costs vary by provider and model tier, CASSIA's tier-based system provides relative cost guidance. The **fast** tier typically costs 10-20% of the **best** tier per token. The **balanced** tier offers 50-70% of best-tier performance at 30-40% of the cost.

For a typical 10,000-cell dataset with 50 marker genes per cluster:
- **Fast tier**: ~$5-10 using Gemini Flash
- **Balanced tier**: ~$15-25 using Claude Sonnet or GPT-4o
- **Best tier**: ~$30-50 using GPT-5.1 or Claude Opus

These estimates vary significantly based on data complexity, number of clusters, and whether you use advanced features like AnnotationBoost or uncertainty quantification.

Sources: [model_config.json](CASSIA_python/CASSIA/comparison/model_config.json#L1-L27)

## Next Steps

After optimizing your model selection strategy, explore related configuration topics:

- [Model Settings and Aliases Configuration](25-model-settings-and-aliases-configuration) - Advanced customization of model settings file
- [Reasoning Token Configuration for Advanced Models](27-reasoning-token-configuration-for-advanced-models) - Leveraging extended reasoning capabilities
- [Custom OpenAI-Compatible API Providers](26-custom-openai-compatible-api-providers) - Deep dive into custom provider integration

For practical applications, see the batch processing workflow in [runCASSIA_batch: Parallel Cluster Annotation](10-runcassia_batch-parallel-cluster-annotation) and cost-efficient strategies in [Quality Scoring with Confidence Metrics](15-quality-scoring-with-confidence-metrics).