

CASSIA provides flexible support for custom OpenAI-compatible API providers, enabling you to integrate specialized or self-hosted LLM services beyond the default OpenAI, Anthropic, and OpenRouter options. This capability allows you to leverage local models (like Ollama), specialized commercial APIs (like DeepSeek), or enterprise-hosted solutions while maintaining the same CASSIA annotation workflow.

## Architecture Overview

The custom provider detection mechanism operates through a simple yet powerful pattern: when the `provider` parameter begins with "http" or "https", CASSIA automatically treats it as a custom OpenAI-compatible endpoint rather than a predefined provider name. This design enables seamless integration with any API that follows the OpenAI Chat Completions specification.

```mermaid
flowchart TD
    A[User calls call_llm] --> B{Provider starts with http?}
    B -->|Yes| C[Custom Provider Path]
    B -->|No| D["Standard Provider Path<br/>openai/anthropic/openrouter"]
    
    C --> E{Is localhost URL?}
    E -->|Yes| F["Set API key = 'ollama'<br/>Auth optional"]
    E -->|No| G[Get CUSTOMIZED_API_KEY<br/>from env var or param]
    
    F --> H[Create OpenAI client<br/>with custom base_url]
    G --> H
    
    H --> I[Merge message history<br/>from additional_params]
    I --> J["Call chat.completions.create<br/>with standard OpenAI format"]
    J --> K["Return response.content"]
    
    D --> L[Use provider-specific<br/>SDK implementation]
```

The architecture leverages the OpenAI Python SDK's `base_url` parameter to redirect requests to custom endpoints while maintaining full compatibility with the standard Chat Completions API format. This approach ensures that all conversation history management, system prompt handling, and additional parameters work consistently across custom providers.

## Basic Configuration

### Setting Up Your API Key

For remote custom providers, you must authenticate using an API key. CASSIA looks for the `CUSTOMIZED_API_KEY` environment variable by default:

**Linux/macOS:**
```bash
export CUSTOMIZED_API_KEY="your-api-key-here"
```

**Windows PowerShell:**
```powershell
$env:CUSTOMIZED_API_KEY="your-api-key-here"
```

Alternatively, you can pass the API key directly to the `call_llm` function:

```python
from CASSIA import call_llm

response = call_llm(
    prompt="Your annotation task here",
    provider="https://api.your-provider.com",
    model="your-model-name",
    api_key="your-api-key-here"  # Override environment variable
)
```

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L243-L250)

### Local Provider Exception

For localhost-based providers (like Ollama running locally), API authentication is optional. CASSIA automatically detects localhost URLs by checking for "localhost" or "127.0.0.1" in the provider string and uses a placeholder "ollama" API key when no credentials are provided.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L244-L252)

## Usage Examples

### DeepSeek Integration

DeepSeek serves as a practical example of a commercial custom provider. The test suite demonstrates integration with their API endpoint:

**Python Example:**
```python
import os
from CASSIA import call_llm

# Set API key (or use environment variable)
os.environ["CUSTOMIZED_API_KEY"] = "your-deepseek-api-key"

# Make annotation request
response = call_llm(
    prompt="Annotate this cell cluster based on these markers...",
    provider="https://api.deepseek.com",
    model="deepseek-chat",
    temperature=0.3,
    max_tokens=500
)
```

**R Example:**
```r
library(CASSIA)

# Set API key (or use environment variable)
Sys.setenv(CUSTOMIZED_API_KEY = "your-deepseek-api-key")

# Import CASSIA Python module
CASSIA <- import_cassia()

# Make annotation request
response <- CASSIA$call_llm(
    prompt = "Annotate this cell cluster based on these markers...",
    provider = "https://api.deepseek.com",
    model = "deepseek-chat",
    temperature = 0.3,
    max_tokens = 500L
)
```

Sources: [test_customized_provider.py](Test/14_customized_provider/test_customized_provider.py#L35-L46), [test_customized_provider.R](Test/14_customized_provider/test_customized_provider.R#L45-L57)

### Local LLM (Ollama)

For local deployments like Ollama running on your machine:

```python
from CASSIA import call_llm

# No API key required for localhost
response = call_llm(
    prompt="Annotate this cell cluster based on these markers...",
    provider="http://localhost:11434/v1",  # Ollama endpoint
    model="llama2",  # Model available in your local Ollama
    temperature=0.2,
    max_tokens=500
)
```

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L244-L252)

## Integration with CASSIA Pipeline

Custom providers integrate seamlessly with all CASSIA functions by using the `provider` parameter alongside `model` specification. This applies to batch annotation, pipeline workflows, and individual agent calls.

### Batch Annotation with Custom Provider

```python
from CASSIA import runCASSIA_batch

results = runCASSIA_batch(
    seurat_obj,
    marker_file = "markers.csv",
    provider = "https://api.deepseek.com",
    model = "deepseek-chat",
    n_jobs = 4,
    output_dir = "results"
)
```

### Pipeline Configuration

For end-to-end workflows using `runCASSIA_pipeline`, you can configure different agents to use custom providers:

```python
from CASSIA import runCASSIA_pipeline

results = runCASSIA_pipeline(
    seurat_obj,
    marker_file = "markers.csv",
    model_config = {
        "annotation": {"provider": "https://api.deepseek.com", "model": "deepseek-chat"},
        "scoring": {"provider": "https://api.openai.com", "model": "gpt-4o"},
        "merging": {"provider": "https://api.deepseek.com", "model": "deepseek-chat"}
    },
    output_dir = "results"
)
```

Sources: [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L85-L110)

## Model Alias Integration

CASSIA's model resolution system supports custom providers through the alias system. When using OpenRouter as an intermediary for accessing custom models, you can leverage predefined aliases. For example, DeepSeek models have an alias configured in the model settings:

```python
from CASSIA.core.model_settings import resolve_model_name

# Resolve DeepSeek alias through OpenRouter
model, provider = resolve_model_name("deepseek", "openrouter")
# Returns: ("deepseek/deepseek-chat", "openrouter")
```

This enables usage through OpenRouter's unified interface while accessing custom model backends:

```python
from CASSIA import call_llm

response = call_llm(
    prompt="Your annotation task",
    provider = "openrouter",  # Use OpenRouter as provider
    model = "deepseek",  # Alias resolves to deepseek/deepseek-chat
    temperature = 0.3
)
```

Sources: [model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L60-L63), [model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L40-L70)

## Conversation History Management

Custom providers support conversation history through the `additional_params` parameter, enabling multi-turn interactions and agent dialogue patterns:

```python
from CASSIA import call_llm

# Prepare conversation history
conversation_history = [
    {"role": "user", "content": "What are these markers expressing?"},
    {"role": "assistant", "content": "These markers indicate T cell activation."},
    {"role": "user", "content": "What specific T cell subtype?"}
]

response = call_llm(
    prompt = conversation_history[-1]["content"],
    provider = "https://api.deepseek.com",
    model = "deepseek-chat",
    additional_params = {
        "messages": conversation_history  # Full history passed here
    }
)
```

The implementation automatically merges the provided conversation history with any system prompt, ensuring the complete context is transmitted to the custom provider.

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L263-L275)

## Error Handling and Troubleshooting

CASSIA provides actionable error messages for common API failures through the `_handle_api_error` function. When using custom providers, you may encounter these specific issues:

### Authentication Errors (401)

**Problem:** API key is missing or invalid

**Solution:** Verify your `CUSTOMIZED_API_KEY` environment variable or pass the correct API key directly

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L24-L32)

### Model Not Found (404)

**Problem:** The specified model doesn't exist on the custom provider

**Solution:** Check the provider's documentation for available model names and update your `model` parameter

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L47-L53)

### Rate Limit Errors (429)

**Problem:** Exceeded the provider's API rate limits

**Solution:** Reduce `max_workers` in batch processing or wait before retrying

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L34-L40)

### Timeout Errors

**Problem:** Request took too long to complete

**Solution:** The model may be overloaded; try again later or switch to a faster model

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L42-L46)

## Best Practices

> [!TIP]
> When configuring custom providers for production use, create a dedicated configuration file that maps provider endpoints to their appropriate models and API keys. This centralizes configuration and makes it easier to switch between providers without modifying code throughout your analysis pipeline.

**Recommended Configuration Pattern:**

```python
# custom_providers_config.py
PROVIDER_CONFIG = {
    "deepseek": {
        "url": "https://api.deepseek.com",
        "model": "deepseek-chat",
        "env_var": "DEEPSEEK_API_KEY",
        "temperature": 0.3,
        "max_tokens": 2000
    },
    "ollama_local": {
        "url": "http://localhost:11434/v1",
        "model": "llama2",
        "env_var": None,  # Local, no auth needed
        "temperature": 0.2,
        "max_tokens": 1000
    }
}

def get_provider_config(provider_name):
    config = PROVIDER_CONFIG[provider_name]
    return {
        "provider": config["url"],
        "model": config["model"],
        "api_key": os.environ.get(config["env_var"]) if config["env_var"] else None,
        "temperature": config["temperature"],
        "max_tokens": config["max_tokens"]
    }

# Usage
from CASSIA import call_llm
config = get_provider_config("deepseek")
response = call_llm(prompt="Annotate...", **config)
```

> [!TIP]
> When testing new custom providers, start with minimal parameters and a simple prompt to verify connectivity before integrating into full annotation workflows. The test suite in `Test/14_customized_provider/` provides a template for this validation approach.

## Testing Custom Providers

CASSIA includes a dedicated test suite for validating custom provider configurations. Run these tests to ensure your setup works correctly:

**Python:**
```bash
cd Test/14_customized_provider
python test_customized_provider.py
```

**R:**
```bash
cd Test/14_customized_provider
Rscript test_customized_provider.R
```

These tests verify:
- API key availability and validity
- Endpoint connectivity
- Model availability
- Response parsing and content extraction

Sources: [test_customized_provider.py](Test/14_customized_provider/test_customized_provider.py#L1-L201), [test_customized_provider.R](Test/14_customized_provider/test_customized_provider.R#L1-L222)

## Parameter Reference

| Parameter | Required | Type | Description |
|-----------|----------|------|-------------|
| `provider` | Yes | string | HTTP URL of custom API endpoint (e.g., `"https://api.deepseek.com"`) |
| `model` | Yes | string | Model name available on the custom provider |
| `prompt` | Yes | string | User prompt for the LLM |
| `api_key` | No* | string | API key for authentication (optional for localhost) |
| `temperature` | No | float | Sampling temperature (0-1, default: 0.7) |
| `max_tokens` | No | int | Maximum tokens to generate (default: 4096) |
| `system_prompt` | No | string | System prompt for conversation context |
| `additional_params` | No | dict | Additional parameters including `messages` for conversation history |

*Required for remote providers, optional for localhost URLs

Sources: [llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L60-L95)

## Related Topics

- **Model Selection and Cost Optimization**: Compare different custom providers and model options for optimal performance and cost efficiency. [Model Selection and Cost Optimization](24-model-selection-and-cost-optimization)

- **Model Settings and Aliases Configuration**: Learn how to configure model aliases and tier shortcuts for simplified provider switching. [Model Settings and Aliases Configuration](25-model-settings-and-aliases-configuration)

- **Prompt Engineering and System Prompts**: Design effective prompts tailored to specific custom provider capabilities. [Prompt Engineering and System Prompts](28-prompt-engineering-and-system-prompts)

- **Local LLM Integration**: Explore comprehensive setup for local model deployments including Docker configurations. For additional local LLM examples, see the test cases in [Test/20_local_llm](Test/20_local_llm/README.md)