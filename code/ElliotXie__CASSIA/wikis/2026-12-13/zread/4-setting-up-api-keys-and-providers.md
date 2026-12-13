

This guide walks you through configuring API keys and LLM providers for CASSIA, enabling access to powerful language models for single-cell annotation. Proper API configuration is essential for CASSIA to perform cell type annotation, quality scoring, and multi-agent analysis.

## Understanding the Provider Architecture

CASSIA abstracts LLM interactions through a unified interface that supports multiple providers. The architecture uses a provider-agnostic design with intelligent model name resolution, allowing you to switch between providers and models with minimal code changes.

![CASSIA Architecture](https://github.com/ElliotXie/CASSIA/blob/main/docs/finallogo.png?raw=true)

```mermaid
graph TB
    A[CASSIA Functions] --> B[call_llm Interface]
    B --> C{Provider Detection}
    C -->|OpenAI| D[OpenAI Client]
    C -->|Anthropic| E[Anthropic Client]
    C -->|OpenRouter| F[OpenRouter Client]
    C -->|Custom URL| G[OpenAI-compatible Client]
    
    D --> H["Environment Variable: OPENAI_API_KEY"]
    E --> I["Environment Variable: ANTHROPIC_API_KEY"]
    F --> J["Environment Variable: OPENROUTER_API_KEY"]
    G --> K["Environment Variable: CUSTOMIZED_API_KEY"]
    
    H --> L["Model Resolution"]
    I --> L
    J --> L
    K --> L
    
    L --> M["model_settings.json"]
    M --> N["Tier Shortcuts"]
    M --> O["Model Aliases"]
    M --> P["Agent Defaults"]
```

The provider system automatically handles model name resolution, API key retrieval, and provider-specific API calls. When you specify a model, CASSIA resolves it through the model settings configuration, supporting both exact model names and convenient aliases [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L443-L476).

## Supported Providers

CASSIA supports three major LLM providers plus custom OpenAI-compatible endpoints:

| Provider | Environment Variable | Example Models | Strengths |
|----------|---------------------|----------------|-----------|
| **OpenAI** | `OPENAI_API_KEY` | gpt-5.1, gpt-4o, gpt-5-mini | Cutting-edge reasoning, multi-modal capabilities |
| **Anthropic** | `ANTHROPIC_API_KEY` | claude-opus-4-5, claude-sonnet-4-5, claude-haiku-4-5 | Strong analytical capabilities, long context |
| **OpenRouter** | `OPENROUTER_API_KEY` | openai/gpt-5.1, anthropic/claude-sonnet-4.5, google/gemini-2.5-flash | Unified access to 100+ models, cost optimization |
| **Custom** | `CUSTOMIZED_API_KEY` | Any OpenAI-compatible model | Local LLMs, specialized endpoints, self-hosted |

> [!TIP]
> OpenRouter provides the most flexibility, allowing you to access models from multiple providers through a single API key while often offering better pricing than direct provider access.

## Quick Start: Setting API Keys in Python

### Method 1: Direct Function Calls (Recommended)

The simplest approach is to use CASSIA's built-in functions to set API keys programmatically:

```python
import CASSIA

# Set individual provider keys
CASSIA.set_api_key("sk-proj-...", provider="openai")
CASSIA.set_api_key("sk-ant-...", provider="anthropic")
CASSIA.set_api_key("sk-or-...", provider="openrouter")

# Or use provider-specific functions
CASSIA.set_openai_api_key("sk-proj-...")
CASSIA.set_anthropic_api_key("sk-ant-...")
CASSIA.set_openrouter_api_key("sk-or-...")
```

Sources: [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L184-L200)

### Method 2: Configuration File (For Development)

Create a local configuration file to manage keys across sessions:

```python
# config/api_keys.py
import os

# Add your API keys below
OPENAI_API_KEY = "your-openai-key-here"
ANTHROPIC_API_KEY = "your-anthropic-key-here"
OPENROUTER_API_KEY = "your-openrouter-key-here"

# Set environment variables
os.environ["OPENAI_API_KEY"] = OPENAI_API_KEY
os.environ["ANTHROPIC_API_KEY"] = ANTHROPIC_API_KEY
os.environ["OPENROUTER_API_KEY"] = OPENROUTER_API_KEY

# Import in your notebook
from config.api_keys import *
```

Sources: [Test/config/set_api_keys.py](Test/config/set_api_keys.py#L1-L48)

> [!TIP]
> Never commit API keys to version control. Add configuration files to your `.gitignore` immediately after creating them. Consider using environment variable management tools like `python-dotenv` or system environment variables for production environments.

### Method 3: System Environment Variables

Set keys at the operating system level for persistence across sessions:

**Linux/Mac (Bash/Zsh):**
```bash
export OPENAI_API_KEY="sk-proj-..."
export ANTHROPIC_API_KEY="sk-ant-..."
export OPENROUTER_API_KEY="sk-or-..."

# Add to ~/.bashrc or ~/.zshrc for persistence
echo 'export OPENAI_API_KEY="sk-proj-..."' >> ~/.bashrc
```

**Windows (PowerShell):**
```powershell
$env:OPENAI_API_KEY="sk-proj-..."
$env:ANTHROPIC_API_KEY="sk-ant-..."
$env:OPENROUTER_API_KEY="sk-or-..."

# For persistence, use System Environment Variables settings
```

## Quick Start: Setting API Keys in R

CASSIA's R interface provides a simple function for API key configuration:

```r
library(CASSIA)

# Set API keys
setLLMApiKey("sk-proj-...", provider = "openai")
setLLMApiKey("sk-ant-...", provider = "anthropic")
setLLMApiKey("sk-or-...", provider = "openrouter")

# Run annotation
result <- runCASSIA(
  marker_list = markers,
  tissue = "PBMC",
  species = "human"
)
```

Sources: [CASSIA_R/README.md](CASSIA_R/README.md#L25-L30)

## Using Tier Shortcuts and Model Aliases

CASSIA provides convenient shortcuts to avoid memorizing complex model names:

### Tier Shortcuts

```python
# Use tier shortcuts for automatic model selection
CASSIA.runCASSIA_batch(
    marker = markers,
    model = "best",  # Best quality model for the provider
    provider = "openai",  # Automatically resolves to gpt-5.1
    tissue = "large intestine",
    species = "human"
)

# Or specify other tiers
model = "balanced"  # Good quality/cost balance
model = "fast"      # Fastest option for quick iterations
model = "recommended"  # Provider-recommended default
```

### Model Aliases

Use fuzzy model name matching for convenience:

```python
# These all resolve to gpt-5.1 on OpenAI
model = "gpt"
model = "gpt5"
model = "5.1"

# These all resolve to claude-sonnet-4-5 on Anthropic
model = "claude"
model = "sonnet"
model = "sonnet4.5"

# These work on OpenRouter
model = "gemini"  # → google/gemini-2.5-flash
model = "deepseek"  # → deepseek/deepseek-chat
model = "llama"  # → meta-llama/llama-3.1-70b-instruct
```

Sources: [CASSIA_python/CASSIA/data/model_settings.json](CASSIA_python/CASSIA/data/model_settings.json#L24-L106)

### Available Aliases by Provider

```mermaid
flowchart TD
    A[Model Aliases] --> B[OpenAI]
    A --> C[Anthropic]
    A --> D[OpenRouter]
    
    B --> B1["gpt → gpt-5.1"]
    B --> B2["gpt4 → gpt-4o"]
    B --> B3["mini → gpt-5-mini"]
    B --> B4["o1 → o1"]
    
    C --> C1["claude → claude-sonnet-4-5"]
    C --> C2["sonnet → claude-sonnet-4-5"]
    C --> C3["opus → claude-opus-4-5"]
    C --> C4["haiku → claude-haiku-4-5"]
    
    D --> D1["gemini → google/gemini-2.5-flash"]
    D --> D2["deepseek → deepseek/deepseek-chat"]
    D --> D3["llama → meta-llama/llama-3.1-70b-instruct"]
    D --> D4[All OpenAI and Anthropic aliases supported]
```

## API Key Validation

CASSIA includes intelligent API key validation to catch configuration issues before running expensive operations:

```python
# Validate keys before running analysis
from CASSIA import validate_api_keys

# Validate all configured providers
results = validate_api_keys(
    providers=["openai", "anthropic", "openrouter"],
    verbose=True
)

# Output example:
# Openai (gpt-5-nano): Testing...
# Openai: OK ✓
# Anthropic (claude-3-haiku-20240307): Testing...
# Anthropic: OK ✓
# Openrouter (google/gemini-2.5-flash-lite): Testing...
# Openrouter: OK ✓

# Check results
if all(r[0] for r in results.values()):
    print("All API keys valid!")
else:
    for provider, (is_valid, error) in results.items():
        if not is_valid:
            print(f"{provider}: {error}")
```

Sources: [CASSIA_python/CASSIA/core/api_validation.py](CASSIA_python/CASSIA/core/api_validation.py#L115-L200)

The validation system uses intelligent caching to minimize costs—each key is only validated once per session using the cheapest available model (~$0.000001 per validation) [CASSIA_python/CASSIA/core/api_validation.py](CASSIA_python/CASSIA/core/api_validation.py#L28-L38).

## Configuring Custom OpenAI-Compatible Providers

For local LLMs or specialized endpoints, use the custom provider functionality:

### Local LLM Configuration (Ollama Example)

```python
import CASSIA

# Set a placeholder key for localhost (not used for auth)
CASSIA.set_api_key("ollama", provider="openrouter")

# Use localhost URL as provider
result = CASSIA.runCASSIA_batch(
    marker = markers,
    output_name = "local_llm_results",
    model = "llama3.1",  # Your local model name
    provider = "http://localhost:11434/v1",  # Ollama endpoint
    tissue = "large intestine",
    species = "human",
    max_workers = 4
)
```

Sources: [CASSIA_python/CASSIA/core/llm_utils.py](CASSIA_python/CASSIA/core/llm_utils.py#L237-L280)

### Custom API Endpoint Configuration

```python
# Configure custom provider with authentication
CASSIA.set_api_key("your-custom-api-key", provider="custom")

# Use base URL as provider identifier
result = CASSIA.runCASSIA(
    marker_list = cluster_markers,
    model = "custom-model-name",
    provider = "https://your-api-endpoint.com/v1",  # OpenAI-compatible endpoint
    tissue = "brain",
    species = "human"
)
```

## Provider Selection by Use Case

Different annotation tasks benefit from different model choices. CASSIA provides intelligent defaults, but understanding trade-offs helps optimize cost and quality:

| Use Case | Recommended Provider | Model Tier | Reasoning |
|----------|---------------------|------------|-----------|
| **Initial Exploration** | OpenRouter | fast | Quick iterations, low cost (gemini-2.5-flash) |
| **Production Annotation** | OpenAI | best | Highest accuracy, gpt-5.1 |
| **Balanced Workflow** | Anthropic | balanced | Good accuracy/cost ratio (claude-sonnet-4-5) |
| **Cost Optimization** | OpenRouter | fast | Access to many low-cost models |
| **Reasoning Tasks** | OpenAI/Anthropic | best | Enhanced reasoning tokens |

## YAML Configuration for Batch Operations

For reproducible batch workflows, use YAML configuration files:

```yaml
# config/cassia_config.yaml
llm:
  provider: "openrouter"
  model: "google/gemini-2.5-flash-lite"
  temperature: 0.3
  max_workers: 6

annotation:
  score_model: "anthropic/claude-sonnet-4.5"
  score_threshold: 75
  annotationboost_model: "anthropic/claude-sonnet-4.5"

data:
  tissue: "large intestine"
  species: "human"
  n_genes: 50

validator:
  default: "v1"  # Moderate strictness
```

```python
import yaml

# Load configuration
with open("config/cassia_config.yaml") as f:
    config = yaml.safe_load(f)

# Apply configuration to CASSIA
CASSIA.runCASSIA_batch(
    marker = markers,
    **config['llm'],
    tissue = config['data']['tissue'],
    species = config['data']['species'],
    n_genes = config['data']['n_genes']
)
```

Sources: [Test/config/test_config.yaml](Test/config/test_config.yaml#L1-L32)

## Troubleshooting Common Issues

### Issue: "API key not found" Error

**Symptoms:** Error message indicating environment variable not set

```python
ValueError: API key not provided and OPENAI_API_KEY not found in environment
```

**Solutions:**
1. Verify key is set before running CASSIA functions
2. Check for typos in provider name (case-insensitive)
3. Ensure configuration file is imported before CASSIA calls

```python
# Debug: Check if key is set
import os
print(os.environ.get("OPENAI_API_KEY"))  # Should show your key or None

# Set key again if needed
CASSIA.set_api_key("sk-proj-...", provider="openai")
```

### Issue: "Authentication failed" or "Invalid API Key"

**Symptoms:** API returns 401 or authentication errors

**Solutions:**
1. Verify API key is correct and active
2. Check key has sufficient credits/quota
3. Ensure key isn't expired or revoked
4. Validate key with test function:

```python
from CASSIA import validate_api_keys
validate_api_keys(providers=["openai"], verbose=True)
```

Sources: [CASSIA_python/CASSIA/core/api_validation.py](CASSIA_python/CASSIA/core/api_validation.py#L115-L200)

### Issue: "Model not found" or "Model resolution failed"

**Symptoms:** Error when using model name

**Solutions:**
1. Check model name spelling or use alias
2. View available models and aliases:

```python
from CASSIA import print_available_models, print_available_aliases

# See all available models for a provider
print_available_models()

# See all available aliases
print_available_aliases()

# Get specific provider aliases
aliases = CASSIA.get_available_aliases(provider="openrouter")
print(aliases)
```

Sources: [CASSIA_python/CASSIA/core/model_settings.py](CASSIA_python/CASSIA/core/model_settings.py#L279-L307)

### Issue: "ImportError" for Provider Packages

**Symptoms:** Missing provider client library

**Solutions:**
```bash
# Install required provider packages
pip install openai anthropic openai
# Or
pip install CASSIA[all]  # Installs all dependencies
```

### Issue: Concurrent Authentication Errors

**Symptoms:** Multiple workers fail with same authentication error

**Diagnosis:** CASSIA includes fail-fast authentication tracking that detects repeated auth errors and aborts processing to prevent wasted time:

```python
# The error tracker automatically logs when auth failures repeat
# Check logs for pattern like:
# "Multiple authentication errors detected. Aborting batch processing."
```

**Solution:** Fix the API key issue before retrying—the tracker prevents redundant attempts with invalid credentials.

Sources: [CASSIA_python/CASSIA/engine/tools_function.py](CASSIA_python/CASSIA/engine/tools_function.py#L448-L487)

## Security Best Practices

> [!TIP]
> Always follow these security practices when managing API keys: 1) Never commit API keys to version control, 2) Use environment variables in production, 3) Rotate keys periodically, 4) Monitor usage to detect unauthorized access, 5) Use separate keys for development and production environments.

### Recommended Project Structure

```
your-project/
├── .gitignore              # Contains *.pyc, __pycache__, config/api_keys.py
├── .env                    # Local environment variables (gitignored)
├── config/
│   └── api_keys_template.py  # Template without actual keys
├── analysis/
│   ├── notebook.ipynb      # Your analysis
│   └── results/            # Output directory
└── requirements.txt        # Package dependencies
```

### Using python-dotenv for Production

```python
# .env file (gitignored!)
OPENAI_API_KEY=sk-proj-...
ANTHROPIC_API_KEY=sk-ant-...
OPENROUTER_API_KEY=sk-or-...

# analysis.py
from dotenv import load_dotenv
import CASSIA

load_dotenv()  # Load from .env

# Keys now available automatically
result = CASSIA.runCASSIA_batch(
    marker = markers,
    provider = "openrouter",
    tissue = "brain",
    species = "human"
)
```

## Complete Example: End-to-End Setup

```python
#!/usr/bin/env python3
"""
Complete CASSIA API setup and usage example
"""

import CASSIA
from CASSIA import validate_api_keys, print_available_models

# =============================================================================
# STEP 1: Configure API Keys
# =============================================================================

# Method 1: Direct setting (recommended for notebooks)
CASSIA.set_openai_api_key("sk-proj-...")
CASSIA.set_anthropic_api_key("sk-ant-...")
CASSIA.set_openrouter_api_key("sk-or-...")

# =============================================================================
# STEP 2: Validate Configuration
# =============================================================================

print("Validating API keys...")
validation_results = validate_api_keys(
    providers=["openai", "anthropic", "openrouter"],
    verbose=True
)

# Check all validations passed
if all(r[0] for r in validation_results.values()):
    print("\n✓ All API keys validated successfully!")
else:
    print("\n✗ Some API keys failed validation")
    for provider, (is_valid, error) in validation_results.items():
        if not is_valid:
            print(f"  {provider}: {error}")
    exit(1)

# =============================================================================
# STEP 3: Explore Available Models
# =============================================================================

print("\nAvailable models for OpenRouter:")
print_available_models()

# =============================================================================
# STEP 4: Load Data and Run Annotation
# =============================================================================

# Load marker data
unprocessed_markers = CASSIA.loadmarker(marker_type="unprocessed")

# Run analysis with tier shortcuts
result = CASSIA.runCASSIA_batch(
    marker=unprocessed_markers,
    output_name="cassia_analysis_results",
    model="fast",  # Uses google/gemini-2.5-flash on OpenRouter
    provider="openrouter",
    tissue="large intestine",
    species="human",
    max_workers=6,
    n_genes=50
)

print(f"\n✓ Analysis complete! Results saved to: {result}")
```

Sources: [CASSIA_example/CASSIA_python_tutorial.ipynb](CASSIA_example/CASSIA_python_tutorial.ipynb#L56-L107)

## Next Steps

Now that you've configured your API keys and providers, continue with:

- [Configuring Python Environment with Reticulate](5-configuring-python-environment-with-reticulate) - Set up Python environment for R users
- [Model Selection and Cost Optimization](24-model-selection-and-cost-optimization) - Learn how to optimize model choices for your workflow
- [Custom OpenAI-Compatible API Providers](26-custom-openai-compatible-api-providers) - Advanced configuration for specialized endpoints
- [Model Settings and Aliases Configuration](25-model-settings-and-aliases-configuration) - Deep dive into model resolution system

For a complete workflow overview, proceed to [Quick Start](2-quick-start) to see API key configuration in action.