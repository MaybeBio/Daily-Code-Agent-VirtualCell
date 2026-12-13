

Reasoning token configuration enables advanced language models to engage in extended internal deliberation before producing final outputs. This configuration controls how much computation and reasoning tokens a model should allocate during inference, significantly impacting response quality, latency, and cost. CASSIA's implementation supports reasoning tokens across OpenAI's Responses API (GPT-5 series), Anthropic's beta effort API (Claude Opus 4.5), and OpenRouter's standardized interface.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L61-L86), [test_reasoning_effort.py](Test/19_reasoning_effort/test_reasoning_effort.py#L1-L50)

## Architecture Overview

The reasoning token system operates through a unified abstraction layer in CASSIA's `call_llm` function. When the `reasoning` parameter is provided, the system automatically routes requests through provider-specific reasoning APIs instead of standard chat completions endpoints. This intelligent routing ensures that reasoning-capable models leverage their extended thinking capabilities while maintaining backward compatibility with models that don't support reasoning.

```mermaid
flowchart TD
    A[User Code] --> B{reasoning param?}
    B -->|Yes| C{Provider Type}
    B -->|No| F[Standard Chat Completions]
    
    C -->|openai| D[Responses API]
    C -->|anthropic| E[Beta Messages API]
    C -->|openrouter| G[Chat Completions + reasoning param]
    
    D --> H[Internal Reasoning Tokens]
    E --> H
    G --> H
    
    H --> I[Final Response]
    F --> I
    
    style D fill:#0066cc
    style E fill:#ff6600
    style G fill:#00cc66
    style H fill:#ffcc00
```

The architecture demonstrates CASSIA's provider abstraction design, where reasoning configuration is handled transparently regardless of which provider you're using. The system automatically detects when to switch between standard chat completions and reasoning-enhanced APIs based on the presence of the `reasoning` parameter.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L140-L200), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L300-L350)

## Configuration Syntax

The reasoning parameter accepts a dictionary with a single key `effort` that specifies the reasoning intensity. Three effort levels are supported, each representing different trade-offs between response quality and resource consumption.

| Effort Level | Description | Use Case | Cost Impact | Latency Impact |
|--------------|-------------|----------|--------------|----------------|
| **low** | Minimal internal reasoning | Quick validations, simple cell types | 1-1.5x standard | 1.2-1.5x standard |
| **medium** | Balanced reasoning (default for GPT-5 on OpenRouter) | Standard annotation workflows | 2-3x standard | 2-4x standard |
| **high** | Extensive reasoning | Complex cell types, ambiguous markers | 4-8x standard | 5-10x standard |

> [!TIP]
> Use `effort="low"` for batch processing of well-documented cell types where marker patterns are clear. This maintains accuracy while significantly reducing costs and processing time for large datasets.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L66-L77), [test_reasoning_effort.py](Test/19_reasoning_effort/test_reasoning_effort.py#L38-L68)

## Provider-Specific Implementation

### OpenAI Responses API

OpenAI implements reasoning tokens through the Responses API, which requires GPT-5 series models. The system automatically switches from `chat.completions.create()` to `responses.create()` when reasoning is configured. Messages are converted to the Responses API format, where the "system" role becomes "developer" and the messages array becomes an "input" array.

For GPT-5 models and o-series models (o1, o3, o4), the system also automatically uses `max_completion_tokens` instead of `max_tokens` to properly control the final response length independent of reasoning token consumption.

```python
# Python example with OpenAI reasoning
result = runCASSIA(
    marker_list=marker_list,
    model="gpt-5.1",
    provider="openai",
    reasoning={"effort": "medium"},  # Triggers Responses API
    tissue="blood",
    species="human"
)
```

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L140-L175), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L177-L195)

### Anthropic Beta Effort API

Anthropic implements reasoning through the `effort` parameter in their beta messages API. This requires enabling the `effort-2025-11-24` beta flag and specifying the output configuration. The system uses `client.beta.messages.create()` instead of the standard `messages.create()` when reasoning is configured.

The effort parameter directly influences how much compute Anthropic allocates to generating responses, with the token cost scaling with the effort level specified.

```r
# R example with Anthropic reasoning
result <- CASSIA::runCASSIA(
    marker_list = marker_list,
    model = "claude-opus-4-5",
    provider = "anthropic",
    reasoning = list(effort = "high"),  # Triggers beta API
    tissue = "brain",
    species = "human"
)
```

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L280-L320)

### OpenRouter Reasoning Support

OpenRouter provides a unified interface that passes reasoning parameters to compatible models through the standard chat completions endpoint. This enables reasoning tokens for models like OpenAI's GPT-5 series through OpenRouter's infrastructure.

OpenRouter includes an important auto-default behavior: when using GPT-5 series models (detected by "gpt-5" or "gpt5" in the model name) without explicitly setting reasoning, the system automatically defaults to `reasoning={"effort": "medium"}`. This ensures that GPT-5 models leverage their reasoning capabilities by default while still allowing explicit override to `None` for standard behavior.

```python
# Python example with OpenRouter reasoning
result = runCASSIA_batch(
    marker=marker_df,
    output_name="reasoning_results",
    model="openai/gpt-5.1",
    provider="openrouter",
    reasoning={"effort": "low"},  # Explicit low effort
    n_genes=15,
    max_workers=2
)
```

> [!TIP]
> OpenRouter's auto-default to medium effort for GPT-5 can be overridden by passing `reasoning=None` explicitly if you need to disable reasoning tokens and use standard chat completions.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L345-L365), [test_reasoning_effort.py](Test/19_reasoning_effort/test_reasoning_effort.py#L103-L146)

## Integration with CASSIA Functions

The reasoning parameter integrates seamlessly with all major CASSIA annotation functions. Both single-cluster and batch annotation workflows support reasoning configuration, enabling you to scale reasoning-enhanced analysis across entire datasets.

### Single Annotation (runCASSIA)

For single cluster analysis, pass the reasoning parameter directly to `runCASSIA`. This is ideal for testing reasoning configurations before applying them to larger datasets, or for particularly challenging clusters that require deeper analysis.

```python
from CASSIA import runCASSIA

# High effort reasoning for complex cell type
result, conv, extra = runCASSIA(
    marker_list=top_20_markers,
    model="gpt-5.1",
    temperature=0.3,
    tissue="large intestine",
    species="human",
    provider="openai",
    reasoning={"effort": "high"},
    validator_involvement="v1"
)
```

Sources: [test_reasoning_effort.py](Test/19_reasoning_effort/test_reasoning_effort.py#L38-L68), [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L61-L86)

### Batch Annotation (runCASSIA_batch)

For batch processing across multiple clusters, the reasoning parameter applies uniformly to all clusters in the batch. This ensures consistent reasoning behavior across the entire dataset while enabling parallel processing through the `max_workers` parameter.

```r
library(CASSIA)

# Batch processing with reasoning effort
results <- CASSIA::runCASSIA_batch(
    marker = marker_df,
    output_name = "batch_reasoning_output",
    n_genes = 15,
    model = "openai/gpt-5.1",
    temperature = 0.3,
    tissue = "blood",
    species = "human",
    max_workers = 4,
    provider = "openrouter",
    reasoning = list(effort = "medium"),
    validator_involvement = "v1"
)
```

Sources: [test_reasoning_effort.py](Test/19_reasoning_effort/test_reasoning_effort.py#L103-L146), [test_reasoning_effort.R](Test/19_reasoning_effort/test_reasoning_effort.R#L25-L65)

### Agent Class Integration

The underlying `Agent` class in CASSIA's architecture supports reasoning tokens through its constructor. The reasoning configuration is maintained across conversation history, ensuring consistent behavior throughout multi-turn interactions between agents.

```python
from CASSIA.engine.main_function_code import Agent

# Create reasoning-enabled agent
reasoning_agent = Agent(
    system="You are a cell type annotation expert.",
    model="gpt-5.1",
    temperature=0.3,
    provider="openai",
    reasoning={"effort": "high"}
)

# Agent maintains reasoning across conversation
response = reasoning_agent("Analyze these markers...", "cluster_1")
follow_up = reasoning_agent("Can you explain the ambiguity...", "cluster_1")
```

Sources: [main_function_code.py](CASSIA_python/CASSIA/engine/main_function_code.py#L13-L45)

## Practical Usage Patterns

### Tiered Reasoning Strategy

Implement a tiered approach where you use different reasoning levels based on annotation confidence or complexity. This balances cost and quality across your dataset.

```python
# Two-stage reasoning strategy
from CASSIA import runCASSIA

# Stage 1: Low effort for initial screening
result_initial, _, _ = runCASSIA(
    marker_list=markers,
    model="openai/gpt-5.1",
    provider="openrouter",
    reasoning={"effort": "low"},
    # ... other parameters
)

# Stage 2: High effort only for low-confidence results
if result_initial.get('confidence_score', 0) < 70:
    result_refined, _, _ = runCASSIA(
        marker_list=markers,
        model="openai/gpt-5.1",
        provider="openrouter",
        reasoning={"effort": "high"},
        # ... other parameters
    )
```

### Cost Optimization

Monitor the trade-off between reasoning effort and annotation quality to find the optimal setting for your use case.

```r
# Test different reasoning levels on a sample
test_clusters <- c("monocyte", "plasma cell")

for (effort in c("low", "medium", "high")) {
  results <- CASSIA::runCASSIA_batch(
    marker = test_data,
    output_name = paste0("test_", effort),
    reasoning = list(effort = effort),
    # ... other parameters
  )
  
  # Compare quality vs cost
  cat("\nEffort:", effort, "- Cost:", results$total_cost)
}
```

Sources: [test_reasoning_effort.py](Test/19_reasoning_effort/test_reasoning_effort.py#L240-L337)

## Model Compatibility Matrix

Not all models support reasoning tokens. The table below shows support across different providers and models.

| Provider | Model | Reasoning Support | Default Behavior | API Used |
|----------|-------|-------------------|------------------|----------|
| OpenAI | GPT-5.1 | Yes (Responses API) | No reasoning unless specified | responses.create() |
| OpenAI | GPT-4o | No | Standard chat completions | chat.completions.create() |
| OpenAI | GPT-5-mini | Yes (Responses API) | No reasoning unless specified | responses.create() |
| Anthropic | Claude Opus 4.5 | Yes (beta effort API) | No reasoning unless specified | beta.messages.create() |
| Anthropic | Claude Sonnet 4.5 | No | Standard messages API | messages.create() |
| OpenRouter | openai/gpt-5.1 | Yes | Auto-defaults to medium effort | chat.completions + reasoning |
| OpenRouter | openai/gpt-4o | Yes (OpenRouter implementation) | No reasoning unless specified | chat.completions + reasoning |
| OpenRouter | anthropic/claude-opus-4.5 | Yes | No reasoning unless specified | chat.completions + reasoning |

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L140-L200), [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L1-L60)

## Troubleshooting

### Unsupported Model

If you encounter errors about unsupported reasoning features, verify your model supports reasoning tokens.

```python
# Check if model supports reasoning
from CASSIA.core.llm_utils import call_llm

try:
    result = call_llm(
        prompt="Test",
        model="gpt-4o",
        provider="openai",
        reasoning={"effort": "high"}  # Will fail for non-reasoning models
    )
except Exception as e:
    print(f"Model doesn't support reasoning: {e}")
```

### Unexpected Costs

Reasoning tokens can significantly increase costs. Monitor your API usage and start with lower effort levels.

```r
# Use lower effort for initial testing
results <- CASSIA::runCASSIA_batch(
    marker = marker_df,
    reasoning = list(effort = "low"),  # Start with low
    # ... other parameters
)

# Scale up only if quality is insufficient
```

### Timeout Issues

Higher reasoning levels increase response latency, which may cause timeouts in batch processing. Increase timeout values or reduce `max_workers`.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L100-L120)

## Next Steps

Understanding reasoning token configuration is one aspect of advanced model customization. For comprehensive model configuration guidance, explore [Model Settings and Aliases Configuration](25-model-settings-and-aliases-configuration). To optimize your workflow for specific use cases, review [Model Selection and Cost Optimization](24-model-selection-and-cost-optimization). For fine-tuning model behavior at the prompt level, see [Prompt Engineering and System Prompts](28-prompt-engineering-and-system-prompts).