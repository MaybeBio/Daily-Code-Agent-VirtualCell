# Provider Configuration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.claude/settings.local.json](.claude/settings.local.json)
- [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R)
- [CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/annotation_boost.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/llm_utils.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/main_function_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/merging_annotation_code.cpython-310.pyc)
- [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc](CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg)
- [docs/README.md](docs/README.md)
- [docs/README_CN.md](docs/README_CN.md)
- [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx](docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx)
- [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx](docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx)
- [docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx](docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx)
- [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts](docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts)
- [docs/cassia_javascript/cassia-web/package.json](docs/cassia_javascript/cassia-web/package.json)
- [docs/cassia_javascript/cassia-web/pnpm-lock.yaml](docs/cassia_javascript/cassia-web/pnpm-lock.yaml)
- [docs/finallogo.png](docs/finallogo.png)

</details>



## Purpose and Scope

This page documents CASSIA's LLM provider system, including built-in providers (OpenRouter, OpenAI, Anthropic), custom OpenAI-compatible providers, and local LLM support. It covers which providers are supported, how they are configured, and the routing mechanisms used to connect to different LLM services.

For information about model selection and tier shortcuts, see [Model Settings System](#9.2). For API key storage and management functions, see [API Key Management](#9.3). For extended reasoning configuration, see [Reasoning Parameter](#9.4).

---

## Overview

CASSIA supports multiple LLM provider backends through a unified interface. The provider system enables users to:

- **Access multiple models through a single API** (OpenRouter gateway)
- **Use direct provider APIs** (OpenAI, Anthropic) for potentially lower latency
- **Connect to custom OpenAI-compatible endpoints** (DeepSeek, Qwen, GLM, etc.)
- **Run local LLMs** (Ollama, LM Studio) for data privacy and zero API costs

All providers use the same parameter interface, making it easy to switch between them without changing analysis code.

Sources: [docs/README.md:76-111](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:50-96]()

---

## Provider Architecture

```mermaid
graph TB
    subgraph "User Interface Layer"
        RFunc["R Functions<br/>(runCASSIA, runCASSIA_batch)"]
        PyFunc["Python Functions<br/>(tools_function.py)"]
        WebUI["Web UI<br/>(ApiKeyInput.tsx)"]
    end
    
    subgraph "Provider Selection"
        ProviderParam["provider parameter<br/>(string)"]
        ValidProviders["Valid values:<br/>openrouter | openai | anthropic | custom URL"]
    end
    
    subgraph "Routing Logic"
        LLMUtils["llm_utils.py<br/>call_llm()"]
        ProviderCheck{"Provider<br/>Type?"}
    end
    
    subgraph "Built-in Providers"
        OpenRouter["OpenRouter<br/>https://openrouter.ai/api/v1"]
        OpenAI["OpenAI<br/>https://api.openai.com/v1"]
        Anthropic["Anthropic<br/>https://api.anthropic.com/v1"]
    end
    
    subgraph "Custom Providers"
        CustomURL["Custom Base URL<br/>(OpenAI-compatible)"]
        DeepSeek["DeepSeek<br/>api.deepseek.com"]
        Qwen["Qwen<br/>dashscope-intl.aliyuncs.com"]
        Kimi["Kimi<br/>api.moonshot.cn/v1"]
        LocalLLM["Local LLMs<br/>localhost:11434/v1"]
    end
    
    RFunc --> ProviderParam
    PyFunc --> ProviderParam
    WebUI --> ProviderParam
    
    ProviderParam --> ValidProviders
    ValidProviders --> LLMUtils
    
    LLMUtils --> ProviderCheck
    
    ProviderCheck -->|"openrouter"| OpenRouter
    ProviderCheck -->|"openai"| OpenAI
    ProviderCheck -->|"anthropic"| Anthropic
    ProviderCheck -->|"http/https URL"| CustomURL
    
    CustomURL --> DeepSeek
    CustomURL --> Qwen
    CustomURL --> Kimi
    CustomURL --> LocalLLM
```

**Provider Routing Architecture**

The provider parameter determines which API endpoint receives LLM requests. String values `"openrouter"`, `"openai"`, and `"anthropic"` map to built-in providers, while any string starting with `"http"` is treated as a custom OpenAI-compatible endpoint.

Sources: [docs/README.md:76-99](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:50-67]()

---

## Built-in Providers

CASSIA includes three built-in provider configurations that work out-of-the-box once API keys are set.

### OpenRouter (Recommended)

**Provider ID**: `"openrouter"`

OpenRouter serves as a unified gateway to multiple LLM providers through a single API key. This is the recommended provider for most users.

**Advantages**:
- Access to models from OpenAI, Anthropic, Google, Meta, and others through one API key
- No need to sign up for multiple provider accounts
- Consistent API format across all models
- Often cheaper routing options available

**Configuration**:
```r
# R
setLLMApiKey("your_openrouter_api_key", provider = "openrouter", persist = TRUE)

# Analysis uses OpenRouter by default
runCASSIA_batch(
    marker = markers,
    model = "anthropic/claude-sonnet-4.5",
    provider = "openrouter"
)
```

```python
# Python
from CASSIA import set_api_key, runCASSIA_batch

set_api_key("your_openrouter_api_key", provider="openrouter")
runCASSIA_batch(marker, model="anthropic/claude-sonnet-4.5", provider="openrouter")
```

**Model Name Format**: When using OpenRouter, model names must include the provider prefix (e.g., `"anthropic/claude-sonnet-4.5"`, `"openai/gpt-5.1"`).

Sources: [docs/README.md:76-111](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:62-79]()

### OpenAI Direct

**Provider ID**: `"openai"`

Connects directly to OpenAI's API endpoint, bypassing OpenRouter.

**When to use**:
- When you have OpenAI credits or organizational access
- For potentially lower latency on OpenAI models
- When using official OpenAI features not available through gateways

**Configuration**:
```r
# R
setLLMApiKey("your_openai_api_key", provider = "openai", persist = TRUE)
runCASSIA_batch(marker, model = "gpt-5.1", provider = "openai")
```

**Model Name Format**: Use bare model names without prefixes (e.g., `"gpt-5.1"`, `"gpt-4o"`).

Sources: [docs/README.md:84-85](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:103-105]()

### Anthropic Direct

**Provider ID**: `"anthropic"`

Connects directly to Anthropic's API endpoint.

**When to use**:
- When you have Anthropic credits or organizational access
- For potentially lower latency on Claude models
- When using official Anthropic features

**Configuration**:
```r
# R
setLLMApiKey("your_anthropic_api_key", provider = "anthropic", persist = TRUE)
runCASSIA_batch(marker, model = "claude-sonnet-4.5", provider = "anthropic")
```

**Model Name Format**: Use bare model names (e.g., `"claude-sonnet-4.5"`, `"claude-haiku-4.5"`).

Sources: [docs/README.md:87-88](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:107-110]()

---

## Custom Provider System

CASSIA supports any OpenAI-compatible API endpoint by specifying the base URL as the provider parameter.

### How Custom Providers Work

```mermaid
flowchart LR
    UserCode["User Code<br/>provider = base_url"]
    ValidateURL{"URL starts<br/>with http?"}
    SetEnvVar["Set CUSTOMIZED_API_KEY<br/>environment variable"]
    CallAPI["Make API request to<br/>specified base_url"]
    
    UserCode --> ValidateURL
    ValidateURL -->|"Yes"| SetEnvVar
    ValidateURL -->|"No"| BuiltIn["Use built-in<br/>provider"]
    SetEnvVar --> CallAPI
```

**Custom Provider Routing Logic**

When the provider parameter starts with `"http"`, CASSIA treats it as a custom OpenAI-compatible endpoint and routes requests accordingly.

Sources: [docs/README.md:90-92](), [docs/README.md:97-98]()

### Configuration Syntax

```r
# R - Generic custom provider
setLLMApiKey(
    "your_custom_api_key", 
    provider = "https://api.example.com/v1",
    persist = TRUE
)

runCASSIA_batch(
    marker = markers,
    model = "custom-model-name",
    provider = "https://api.example.com/v1"
)
```

The provider parameter must:
1. Start with `"http://"` or `"https://"`
2. Point to an OpenAI-compatible `/v1/chat/completions` endpoint
3. Be consistently used in both `setLLMApiKey()` and analysis functions

Sources: [docs/README.md:90-92]()

---

## Pre-configured Custom Providers

The web UI includes pre-configured custom provider presets for common Chinese and international LLM services. These presets can also be used in R/Python by specifying the base URL.

### Available Presets

| Provider | Base URL | Models | Documentation |
|----------|----------|--------|---------------|
| DeepSeek | `https://api.deepseek.com` | `deepseek-chat`, `deepseek-reasoner` | [api-docs.deepseek.com](https://api-docs.deepseek.com/) |
| Qwen (Alibaba) | `https://dashscope-intl.aliyuncs.com/compatible-mode/v1` | `qwen-max`, `qwen-plus`, `qwen-turbo` | [dashscope.console.aliyun.com](https://dashscope.console.aliyun.com/apiKey) |
| Kimi (Moonshot) | `https://api.moonshot.cn/v1` | `kimi-k2-turbo-preview` | [platform.moonshot.cn](https://platform.moonshot.cn/console/api-keys) |
| SiliconFlow | `https://api.siliconflow.cn/v1` | `deepseek-ai/DeepSeek-V3.2` | [cloud.siliconflow.cn](https://cloud.siliconflow.cn/account/ak) |
| MiniMax | `https://api.minimax.io/v1` | `MiniMax-M2` | [platform.minimaxi.com](https://platform.minimaxi.com/user-center/basic-information/interface-key) |
| Zhipu AI (智谱) | `https://open.bigmodel.cn/api/paas/v4` | `glm-4.6` | [open.bigmodel.cn](https://open.bigmodel.cn/usercenter/apikeys) |

Sources: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:14-58](), [docs/README.md:162-165](), [docs/README_CN.md:154-157]()

### Example: Using DeepSeek

DeepSeek is highlighted in documentation as a high-performance, affordable option.

```r
# R
setLLMApiKey(
    "your_deepseek_api_key",
    provider = "https://api.deepseek.com",
    persist = TRUE
)

runCASSIA_batch(
    marker = markers,
    model = "deepseek-chat",
    provider = "https://api.deepseek.com"
)
```

```python
# Python
from CASSIA import set_api_key, runCASSIA_batch

set_api_key("your_deepseek_api_key", provider="https://api.deepseek.com")
runCASSIA_batch(marker, model="deepseek-chat", provider="https://api.deepseek.com")
```

Sources: [docs/README.md:162](), [docs/README_CN.md:155]()

---

## Local LLM Support

CASSIA supports local LLMs through OpenAI-compatible servers like Ollama and LM Studio. This enables:

- **Complete data privacy** (no data leaves your machine)
- **Zero API costs** (no per-token charges)
- **Offline analysis** (no internet connection required)

### Ollama Configuration

Ollama provides an OpenAI-compatible API endpoint at `http://localhost:11434/v1` by default.

```r
# R
# No API key needed for local LLMs
setLLMApiKey(provider = "http://localhost:11434/v1", persist = TRUE)

runCASSIA_batch(
    marker = markers,
    model = "gpt-oss:20b",  # or any Ollama model name
    provider = "http://localhost:11434/v1"
)
```

```python
# Python
from CASSIA import set_api_key, runCASSIA_batch

# Empty string for API key with local LLMs
set_api_key("", provider="http://localhost:11434/v1")
runCASSIA_batch(marker, model="gpt-oss:20b", provider="http://localhost:11434/v1")
```

**Note**: The `gpt-oss:20b` model is specifically mentioned in documentation as suitable for bulk analysis with acceptable accuracy.

Sources: [docs/README.md:93-95](), [docs/README.md:167](), [docs/README_CN.md:160]()

### LM Studio Configuration

LM Studio also provides an OpenAI-compatible endpoint, typically at `http://localhost:1234/v1`.

```r
# R
setLLMApiKey(provider = "http://localhost:1234/v1", persist = TRUE)
runCASSIA_batch(marker, model = "local-model", provider = "http://localhost:1234/v1")
```

Sources: [docs/README.md:99]()

### Local LLM Requirements

- The local LLM server must implement the OpenAI `/v1/chat/completions` API format
- Model names should match what your local server expects
- No API key is needed (pass empty string or omit for localhost URLs)
- Performance depends on local hardware capabilities

Sources: [docs/README.md:93-95](), [docs/README.md:99]()

---

## Web UI Provider Selection

The web application provides a graphical interface for provider configuration through the `ApiKeyInput` component.

### Provider Selection Flow

```mermaid
stateDiagram-v2
    [*] --> SelectProvider: User clicks provider
    
    SelectProvider --> OpenRouter: openrouter
    SelectProvider --> OpenAI: openai
    SelectProvider --> Anthropic: anthropic
    SelectProvider --> CustomConfig: custom
    
    OpenRouter --> EnterKey: Show API key input
    OpenAI --> EnterKey
    Anthropic --> EnterKey
    
    CustomConfig --> SelectPreset: Show preset dropdown
    SelectPreset --> DeepSeek
    SelectPreset --> Qwen
    SelectPreset --> Kimi
    SelectPreset --> SiliconFlow
    SelectPreset --> MiniMax
    SelectPreset --> ZhipuAI
    SelectPreset --> Manual: Manual Entry
    
    DeepSeek --> BaseURL: Auto-fill base URL
    Qwen --> BaseURL
    Kimi --> BaseURL
    SiliconFlow --> BaseURL
    MiniMax --> BaseURL
    ZhipuAI --> BaseURL
    Manual --> BaseURL: User enters URL
    
    BaseURL --> EnterKey: Show API key input
    
    EnterKey --> TestAPI: Optional: Test API
    TestAPI --> [*]: Configuration complete
    EnterKey --> [*]: Configuration complete
```

**Web UI Provider Configuration Flow**

The web interface guides users through provider selection with preset options for common services and validation features.

Sources: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:94-332]()

### Custom Provider Preset Management

In the web UI, custom provider configurations are stored per-preset, allowing users to maintain API keys for multiple custom providers simultaneously:

```typescript
// Custom provider storage structure (ApiKeyInput.tsx)
customProviders: Record<CustomPresetKey, CustomProviderConfig>
selectedCustomPreset: CustomPresetKey

interface CustomProviderConfig {
  apiKey: string
  baseUrl: string
}
```

Each preset (DeepSeek, Qwen, etc.) has its own stored API key and base URL. When switching between presets, the corresponding configuration is automatically loaded.

Sources: [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:10-27](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:332-407]()

---

## Provider Parameter Validation

### R Package Validation

The R package validates provider parameters during environment setup and function calls:

```r
# Valid provider values checked in set_api_key() (annotator.R)
# - "openai"
# - "anthropic" 
# - "openrouter"
# - Strings starting with "http" (custom URLs)
```

Invalid provider values raise a `ValueError` with the message: "Provider must be either 'openai', 'anthropic', 'openrouter', or a base URL (http...)".

Sources: [CASSIA_R/R/annotator.R:1093-1103]()

### Python Package Validation

Python validation occurs in `tools_function.py` and related modules:

```python
# Provider routing in _run_core_analysis() (tools_function.py)
def _run_core_analysis(marker_list, model, temperature, tissue, species, 
                       provider, additional_info, validator_involvement):
    if provider.lower() == 'openai':
        return run_cell_type_analysis(...)
    elif provider.lower() == 'anthropic':
        return run_cell_type_analysis_claude(...)
    elif provider.lower() == 'openrouter':
        return run_cell_type_analysis_openrouter(...)
    elif provider.startswith('http'):
        # Custom provider handling
        api_key = os.environ.get('CUSTOMIZED_API_KEY')
        if not api_key:
            raise ValueError("CUSTOMIZED_API_KEY environment variable is not set...")
        return run_cell_type_analysis_custom(...)
    else:
        raise ValueError("Provider must be either 'openai', 'anthropic', 'openrouter', or a base URL (http...)")
```

Sources: [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc]()

---

## Provider-Specific Considerations

### Model Name Formats

Different providers require different model name formats:

| Provider | Format | Example |
|----------|--------|---------|
| OpenRouter | `provider/model` | `anthropic/claude-sonnet-4.5` |
| OpenAI | Bare name | `gpt-5.1` |
| Anthropic | Bare name | `claude-sonnet-4.5` |
| Custom | Provider-specific | `deepseek-chat` |
| Local | Server-specific | `gpt-oss:20b` |

Using incorrect format may cause API errors. The model name format must match what the provider expects.

Sources: [docs/README.md:140-167]()

### API Endpoint Paths

Built-in providers use standard OpenAI-compatible endpoints:
- All providers expect `/v1/chat/completions` endpoint
- Custom providers must implement this OpenAI-compatible format
- Base URLs should typically end with `/v1` (e.g., `https://api.example.com/v1`)

Sources: [docs/README.md:90-92]()

### Rate Limiting

Different providers have different rate limits:
- **OpenRouter**: Varies by model and payment tier
- **OpenAI**: Varies by organization tier (free/pay-as-you-go/enterprise)
- **Anthropic**: Varies by API tier
- **Custom providers**: Check provider documentation
- **Local LLMs**: Limited only by local hardware

When using `max_workers` for parallel processing, ensure your rate limits can handle concurrent requests.

Sources: [docs/README.md:126-134]()

---

## Troubleshooting Provider Issues

### Common Provider Errors

| Error Message | Cause | Solution |
|---------------|-------|----------|
| "Provider must be either 'openai', 'anthropic', 'openrouter', or a base URL" | Invalid provider parameter | Check provider spelling and format |
| "CUSTOMIZED_API_KEY environment variable is not set" | Missing API key for custom provider | Call `setLLMApiKey()` before analysis |
| "Authentication failed" | Invalid API key | Verify API key is correct and active |
| "API call failed" | Network/server issues | Check internet connection and provider status |
| "Connection refused" | Local LLM server not running | Start Ollama/LM Studio before running analysis |

Sources: [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc]()

### Verifying Provider Configuration

#### R Package
```r
# Check if API key is set (will be stored in environment)
Sys.getenv("OPENAI_API_KEY")          # For OpenAI
Sys.getenv("ANTHROPIC_API_KEY")       # For Anthropic
Sys.getenv("OPENROUTER_API_KEY")      # For OpenRouter
Sys.getenv("CUSTOMIZED_API_KEY")      # For custom providers
```

#### Python Package
```python
import os
print(os.environ.get("OPENAI_API_KEY"))
print(os.environ.get("ANTHROPIC_API_KEY"))
print(os.environ.get("OPENROUTER_API_KEY"))
print(os.environ.get("CUSTOMIZED_API_KEY"))
```

#### Web UI
The web UI includes an **API Test** button that validates API keys by making a test request to the selected provider.

Sources: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:256-291]()

---

## Summary

CASSIA's provider system offers flexibility through:

1. **Three built-in providers** (OpenRouter, OpenAI, Anthropic) with simple configuration
2. **Custom provider support** for any OpenAI-compatible API via base URLs
3. **Pre-configured presets** for popular services (DeepSeek, Qwen, etc.)
4. **Local LLM integration** for privacy-focused, offline analysis
5. **Consistent interface** across all providers through unified parameter format

The provider parameter is specified in every analysis function and must match the provider used when setting the API key. For most users, OpenRouter is recommended as it provides access to multiple models through a single API key.

Sources: [docs/README.md:76-111](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:1-567]()

---