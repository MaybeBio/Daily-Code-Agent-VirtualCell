# LLM Integration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.claude/settings.local.json](.claude/settings.local.json)
- [CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py](CASSIA_R/inst/python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_R/inst/python/CASSIA/core/model_settings.py](CASSIA_R/inst/python/CASSIA/core/model_settings.py)
- [CASSIA_R/inst/python/CASSIA/data/model_settings.json](CASSIA_R/inst/python/CASSIA/data/model_settings.json)
- [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py](CASSIA_R/inst/python/CASSIA/evaluation/scoring.py)
- [CASSIA_R/inst/python/CASSIA/reports/generate_reports.py](CASSIA_R/inst/python/CASSIA/reports/generate_reports.py)
- [CASSIA_python/CASSIA/agents/merging/merging_annotation.py](CASSIA_python/CASSIA/agents/merging/merging_annotation.py)
- [CASSIA_python/CASSIA/data/model_settings.json](CASSIA_python/CASSIA/data/model_settings.json)
- [CASSIA_python/CASSIA/evaluation/scoring.py](CASSIA_python/CASSIA/evaluation/scoring.py)
- [CASSIA_python/CASSIA/reports/generate_reports.py](CASSIA_python/CASSIA/reports/generate_reports.py)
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

This page documents how CASSIA integrates with Large Language Models (LLMs) to perform cell type annotation. It covers the provider architecture, model configuration system, and the mechanics of making LLM API calls. The system is designed to support multiple providers and models through a unified interface while providing flexibility for advanced use cases.

For specific details on:
- Configuring individual providers and their API endpoints, see [Provider Configuration](#9.1)
- The model_settings.json schema and model resolution rules, see [Model Settings System](#9.2)
- Managing API keys across platforms, see [API Key Management](#9.3)
- Using the reasoning parameter for extended thinking, see [Reasoning Parameter](#9.4)

## Provider Architecture

CASSIA supports multiple LLM providers through a unified abstraction layer. Users can choose from:

- **OpenRouter**: Multi-model gateway providing access to OpenAI, Anthropic, Google, and other providers through a single API
- **OpenAI**: Direct access to GPT models (GPT-4o, GPT-5.1, O1, etc.)
- **Anthropic**: Direct access to Claude models (Sonnet, Opus, Haiku)
- **Custom Providers**: Any OpenAI-compatible API endpoint (DeepSeek, Qwen, Kimi, etc.)
- **Local LLMs**: Self-hosted models via Ollama, LM Studio, or similar tools

### Provider Routing Architecture

```mermaid
graph TD
    User["User Code"] --> ResolveModel["resolve_model_name()"]
    ResolveModel --> CheckProvider{"Provider Type"}
    
    CheckProvider -->|"openrouter"| OpenRouter["OpenRouter Gateway<br/>api.openrouter.ai"]
    CheckProvider -->|"openai"| OpenAI["OpenAI Direct API<br/>api.openai.com"]
    CheckProvider -->|"anthropic"| Anthropic["Anthropic Direct API<br/>api.anthropic.com"]
    CheckProvider -->|"https://*"| CustomHTTP["Custom HTTP Provider<br/>User-specified base URL"]
    CheckProvider -->|"http://localhost:*"| LocalLLM["Local LLM Server<br/>Ollama/LM Studio"]
    
    OpenRouter --> CallLLM["call_llm()<br/>core/llm_utils.py"]
    OpenAI --> CallLLM
    Anthropic --> CallLLM
    CustomHTTP --> CallLLM
    LocalLLM --> CallLLM
    
    CallLLM --> OpenAIClient["OpenAI Python SDK<br/>openai.OpenAI()"]
    OpenAIClient --> APIRequest["HTTP POST Request<br/>Chat Completions API"]
    
    APIRequest --> RetryLogic["Retry with Exponential Backoff"]
    RetryLogic -->|Success| Response["LLM Response"]
    RetryLogic -->|"Max Retries"| Error["Raise Exception"]
```

**Sources**: [CASSIA_R/inst/python/CASSIA/core/model_settings.py:1-470](), [docs/README.md:78-111]()

### Provider Capabilities

| Provider | Authentication | Models Available | Cost | Special Features |
|----------|---------------|------------------|------|------------------|
| OpenRouter | Single API key | 100+ models from multiple providers | Variable by model | No identity verification, unified billing |
| OpenAI | OpenAI API key | GPT-4o, GPT-5.1, O1 series | Medium-High | Reasoning mode support (O1, GPT-5.1) |
| Anthropic | Anthropic API key | Claude Sonnet/Opus/Haiku 4.x | Medium-High | Best accuracy in benchmarks |
| Custom (DeepSeek) | Provider-specific key | deepseek-chat, deepseek-reasoner | Very Low | High quality at low cost |
| Local (Ollama) | None | Any downloaded model | Free | Complete data privacy, no API costs |

**Sources**: [docs/README.md:140-168](), [CASSIA_R/inst/python/CASSIA/data/model_settings.json:1-162]()

## Model Configuration System

CASSIA uses a centralized configuration file and resolution system to map user-friendly model names to actual API model identifiers.

### ModelSettings Class Architecture

```mermaid
graph TD
    ConfigFile["model_settings.json<br/>data/model_settings.json"] --> ModelSettings["ModelSettings Class<br/>core/model_settings.py"]
    
    ModelSettings --> Providers["providers:<br/>{openai, anthropic, openrouter}"]
    ModelSettings --> Aliases["aliases:<br/>{provider_specific, global}"]
    ModelSettings --> PipelineDefaults["pipeline_defaults:<br/>Per-stage model selection"]
    ModelSettings --> AgentDefaults["agent_defaults:<br/>Per-agent model + temperature"]
    
    Providers --> Tiers["Tier Shortcuts:<br/>best/balanced/fast/recommended"]
    Aliases --> ProviderAliases["Provider-Specific:<br/>gpt→gpt-5.1<br/>claude→claude-sonnet-4.5"]
    Aliases --> GlobalAliases["Global Aliases:<br/>sonnet→claude-sonnet-4-5"]
    
    UserInput["User: model='gpt'<br/>provider='openai'"] --> ResolveFunc["resolve_model_name()"]
    ResolveFunc --> Priority{"Resolution Priority"}
    
    Priority -->|"1"| CheckTiers["Check Tier Shortcuts"]
    Priority -->|"2"| CheckProviderAliases["Check Provider Aliases"]
    Priority -->|"3"| CheckGlobalAliases["Check Global Aliases"]
    Priority -->|"4"| PassThrough["Pass Through Exact Name"]
    
    CheckTiers --> Resolved["Resolved: 'gpt-5.1'"]
    CheckProviderAliases --> Resolved
    CheckGlobalAliases --> Resolved
    PassThrough --> Resolved
```

**Sources**: [CASSIA_R/inst/python/CASSIA/core/model_settings.py:39-470](), [CASSIA_R/inst/python/CASSIA/data/model_settings.json:1-162]()

### Model Name Resolution Flow

The `resolve_model_name()` function implements a four-tier resolution system:

1. **Tier Shortcuts**: `"best"`, `"balanced"`, `"fast"`, `"recommended"` map to provider-specific models
2. **Provider-Specific Aliases**: Short names like `"gpt"`, `"claude"`, `"gemini"` resolve based on provider context
3. **Global Aliases**: Universal names like `"sonnet"`, `"opus"`, `"haiku"` work across providers
4. **Pass-Through**: Exact model names are used as-is

```mermaid
flowchart TD
    Start["resolve_model_name(model, provider)"] --> ValidateInput{"Validate<br/>Inputs"}
    ValidateInput -->|Empty| Error["Raise ValueError"]
    ValidateInput -->|Valid| CheckCustom{"Custom<br/>Provider?"}
    
    CheckCustom -->|"Yes (http://...)"| CustomFlow["Custom Provider Flow"]
    CheckCustom -->|"No (standard)"| StandardFlow["Standard Provider Flow"]
    
    StandardFlow --> IsTier{"model in<br/>{best, balanced,<br/>fast, recommended}?"}
    IsTier -->|Yes| LookupTier["settings['providers'][provider][model]"]
    LookupTier --> Return["Return (resolved_model, provider)"]
    
    IsTier -->|No| CheckAlias["_resolve_alias(model, provider)"]
    CheckAlias --> AliasFound{"Alias<br/>Found?"}
    
    AliasFound -->|"Yes"| PrintNote["Print: 'Note: Resolved X to Y'"]
    AliasFound -->|"No"| PassThrough["Use model name as-is"]
    
    PrintNote --> Return
    PassThrough --> Return
    
    CustomFlow --> CheckCustomAlias["Check provider-specific aliases"]
    CheckCustomAlias --> CustomReturn["Return (model, base_url)"]
```

**Sources**: [CASSIA_R/inst/python/CASSIA/core/model_settings.py:166-236]()

### Example Resolution Patterns

| User Input | Provider | Resolved Model | Notes |
|------------|----------|----------------|-------|
| `model="best"` | `openrouter` | `anthropic/claude-sonnet-4.5` | Tier shortcut |
| `model="gpt"` | `openai` | `gpt-5.1` | Provider-specific alias |
| `model="claude"` | `openrouter` | `anthropic/claude-sonnet-4.5` | Provider-specific alias with prefix |
| `model="sonnet"` | `anthropic` | `claude-sonnet-4-5` | Global alias |
| `model="gpt-4o"` | `openai` | `gpt-4o` | Pass-through exact name |
| `model="deepseek-chat"` | `https://api.deepseek.com` | `deepseek-chat` | Custom provider pass-through |

**Sources**: [CASSIA_R/inst/python/CASSIA/core/model_settings.py:443-471]()

## LLM Call Mechanics

The `call_llm()` function in `llm_utils.py` provides a unified interface for making API calls across all providers.

### Request Flow with Error Handling

```mermaid
sequenceDiagram
    participant Agent as "Agent Function<br/>(e.g., annotation_agent)"
    participant CallLLM as "call_llm()<br/>llm_utils.py"
    participant Resolve as "resolve_model_name()"
    participant SDK as "OpenAI SDK<br/>openai.OpenAI()"
    participant API as "Provider API<br/>(OpenRouter/OpenAI/etc)"
    participant Retry as "Retry Logic<br/>exponential backoff"
    
    Agent->>CallLLM: call_llm(prompt, provider, model, temperature, reasoning)
    CallLLM->>Resolve: resolve_model_name(model, provider)
    Resolve-->>CallLLM: (resolved_model, provider)
    
    CallLLM->>CallLLM: Get API key from environment
    CallLLM->>SDK: Create client with base_url
    
    loop Retry Loop (max 3 attempts)
        CallLLM->>SDK: client.chat.completions.create(...)
        SDK->>API: POST /v1/chat/completions
        
        alt Success
            API-->>SDK: 200 OK + response
            SDK-->>CallLLM: completion
            CallLLM-->>Agent: response.choices[0].message.content
        else Rate Limit (429)
            API-->>SDK: 429 Too Many Requests
            SDK-->>CallLLM: RateLimitError
            CallLLM->>Retry: Wait with exponential backoff
            Retry-->>CallLLM: Continue retry loop
        else Authentication Error (401)
            API-->>SDK: 401 Unauthorized
            SDK-->>CallLLM: AuthenticationError
            CallLLM-->>Agent: Raise exception (no retry)
        else Timeout
            API-->>SDK: Timeout
            SDK-->>CallLLM: APITimeoutError
            CallLLM->>Retry: Wait and retry
        end
    end
    
    Note over CallLLM: If all retries fail, raise final exception
```

**Sources**: Referenced from context about error handling in [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py:206-240]()

### Key Parameters

The `call_llm()` function accepts the following key parameters:

| Parameter | Type | Description | Default |
|-----------|------|-------------|---------|
| `prompt` | `str` | The prompt text to send to the LLM | Required |
| `provider` | `str` | Provider identifier or base URL | `"openrouter"` |
| `model` | `str` | Model name, tier, or alias | Provider's default |
| `temperature` | `float` | Sampling temperature (0.0-2.0) | `0.0` |
| `max_tokens` | `int` | Maximum response length | `4096` |
| `reasoning` | `dict` or `str` | Reasoning effort config (`{"effort": "low/medium/high"}`) | `None` |

**Sources**: [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py:206-240]()

### Environment Variable Management

API keys are retrieved from environment variables or passed explicitly:

```mermaid
graph TD
    CallLLM["call_llm() invoked"] --> CheckAPIKey{"api_key<br/>parameter<br/>provided?"}
    
    CheckAPIKey -->|"Yes"| UseProvidedKey["Use provided API key"]
    CheckAPIKey -->|"No"| CheckProvider{"Provider type?"}
    
    CheckProvider -->|"openrouter"| EnvOR["os.environ['OPENROUTER_API_KEY']"]
    CheckProvider -->|"openai"| EnvOAI["os.environ['OPENAI_API_KEY']"]
    CheckProvider -->|"anthropic"| EnvAnt["os.environ['ANTHROPIC_API_KEY']"]
    CheckProvider -->|"http(s)://"| EnvCustom["os.environ['CUSTOM_API_KEY']<br/>or no key required"]
    
    EnvOR --> CreateClient["Create OpenAI client<br/>with base_url and api_key"]
    EnvOAI --> CreateClient
    EnvAnt --> CreateClient
    EnvCustom --> CreateClient
    UseProvidedKey --> CreateClient
    
    CreateClient --> MakeRequest["client.chat.completions.create()"]
```

**Sources**: [docs/README.md:74-111](), [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py:206-240]()

## Agent-Specific Model Configuration

Each agent in CASSIA can have its own default model and temperature settings optimized for its specific task.

### Agent Default Configuration

```mermaid
graph TD
    AgentCall["Agent Function Called<br/>(e.g., score_single_analysis)"] --> CheckParams{"model and<br/>temperature<br/>provided?"}
    
    CheckParams -->|"Yes"| UseProvided["Use provided parameters"]
    CheckParams -->|"No"| GetDefaults["get_agent_default(agent_name, provider)"]
    
    GetDefaults --> LoadJSON["Load agent_defaults from<br/>model_settings.json"]
    LoadJSON --> AgentConfig["agent_defaults[provider][agent_name]"]
    
    AgentConfig --> ModelDefault["model: 'openai/gpt-5.1'"]
    AgentConfig --> TempDefault["temperature: 0.0"]
    
    ModelDefault --> Merge["Merge with provided params"]
    TempDefault --> Merge
    UseProvided --> Merge
    
    Merge --> CallLLM["call_llm(model=..., temperature=...)"]
```

**Sources**: [CASSIA_R/inst/python/CASSIA/core/model_settings.py:337-401](), [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py:56-62]()

### Agent-Specific Defaults by Provider

The following table shows the default model and temperature for each agent type:

| Agent | OpenRouter Default | OpenAI Default | Anthropic Default | Temperature |
|-------|-------------------|----------------|-------------------|-------------|
| **annotation** | `openai/gpt-5.1` | `gpt-5.1` | `claude-sonnet-4-5` | 0.0 |
| **scoring** | `anthropic/claude-sonnet-4.5` | `gpt-5.1` | `claude-sonnet-4-5` | 0.0 |
| **merging** | `google/gemini-2.5-flash` | `gpt-5-mini` | `claude-haiku-4-5` | 0.0 |
| **subclustering** | `anthropic/claude-sonnet-4.5` | `gpt-5.1` | `claude-sonnet-4-5` | 0.0 |
| **subclustering_n** | `anthropic/claude-sonnet-4.5` | `gpt-5.1` | `claude-sonnet-4-5` | 0.3 |
| **annotation_boost** | `anthropic/claude-sonnet-4.5` | `gpt-5.1` | `claude-sonnet-4-5` | 0.1 |
| **uncertainty** | `openai/gpt-5.1` | `gpt-5.1` | `claude-sonnet-4-5` | 0.0 |

**Sources**: [CASSIA_R/inst/python/CASSIA/data/model_settings.json:133-161]()

### Usage in Agent Functions

Agent functions like `score_single_analysis()` use this pattern:

```python
def score_single_analysis(..., model=None, temperature=None, provider="openrouter", reasoning=None):
    # Apply agent defaults if model or temperature not specified
    if model is None or temperature is None:
        defaults = get_agent_default("scoring", provider)
        if model is None:
            model = defaults["model"]
        if temperature is None:
            temperature = defaults["temperature"]
    
    # Now call LLM with resolved model and temperature
    response = call_llm(
        prompt=prompt,
        provider=provider,
        model=model,
        temperature=temperature,
        reasoning=reasoning
    )
```

**Sources**: [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py:206-240]()

## Cross-Platform Integration

CASSIA's LLM integration is consistent across Python, R, and Web platforms, with platform-specific wrappers for API key management and configuration.

### Platform-Specific LLM Integration

```mermaid
graph TB
    subgraph "Python Package"
        PyUser["Python User Code"] --> PyFunc["CASSIA.runCASSIA_batch()"]
        PyFunc --> PyCore["Python Core<br/>main_function_code.py"]
        PyEnv["os.environ['OPENROUTER_API_KEY']"] --> PyCore
    end
    
    subgraph "R Package"
        RUser["R User Code"] --> RFunc["runCASSIA_batch()"]
        RFunc --> Reticulate["reticulate Bridge"]
        Reticulate --> PyInst["inst/python/CASSIA"]
        RSetKey["setLLMApiKey()<br/>Sets env var via Sys.setenv()"] --> RFunc
    end
    
    subgraph "Web Application"
        WebUser["Web UI User"] --> ApiKeyInput["ApiKeyInput Component<br/>components/ApiKeyInput.tsx"]
        ApiKeyInput --> WebStore["useApiKeyStore<br/>Zustand State Management"]
        WebStore --> WebAPI["API Route<br/>Server-side execution"]
        WebAPI --> WebBackend["Dynamic Python Import<br/>Server-side core logic"]
    end
    
    PyCore --> SharedLLM["call_llm()<br/>core/llm_utils.py"]
    PyInst --> SharedLLM
    WebBackend --> SharedLLM
    
    SharedLLM --> Providers["LLM Providers<br/>OpenRouter/OpenAI/Anthropic/Custom"]
```

**Sources**: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:1-567](), [CASSIA_R/inst/python/CASSIA/core/model_settings.py:1-470]()

### Python Package Integration

In the Python package, LLM integration is direct:

```python
import os
from CASSIA import runCASSIA_batch

# Set API key via environment variable
os.environ['OPENROUTER_API_KEY'] = 'your_key_here'

# Call with model specification
results = runCASSIA_batch(
    marker=markers,
    tissue="Brain",
    species="Human",
    model="anthropic/claude-sonnet-4.5",  # Resolved to actual model
    provider="openrouter",
    temperature=0.0
)
```

**Sources**: [docs/README.md:122-138]()

### R Package Integration

The R package uses `reticulate` to bridge to the Python core:

```R
library(CASSIA)

# Set API key (persists across sessions if persist=TRUE)
setLLMApiKey("your_openrouter_key", provider="openrouter", persist=TRUE)

# Call with same parameters
results <- runCASSIA_batch(
  marker=markers,
  tissue="Brain",
  species="Human",
  model="anthropic/claude-sonnet-4.5",
  provider="openrouter"
)
```

The `setLLMApiKey()` function internally calls `Sys.setenv()` to set the appropriate environment variable before invoking Python functions through reticulate.

**Sources**: [docs/README.md:78-96]()

### Web Application Integration

The web application manages API keys through Zustand stores and passes them to server-side API routes:

```typescript
// Client-side: API key management
import { useApiKeyStore } from '@/lib/stores/api-key-store-simple'

const { provider, model, apiKey, setApiKey, setProvider, setModel } = useApiKeyStore()

// User sets API key via UI
setApiKey('your_openrouter_key', 'openrouter')
setModel('anthropic/claude-sonnet-4.5')

// Server-side: API route receives config and makes LLM call
// API keys are passed explicitly to Python functions
```

The `ApiKeyInput` component provides a UI for managing API keys with provider selection, model configuration, and validation.

**Sources**: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:1-567](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-290]()

### Model Selection in Web UI

```mermaid
graph TD
    User["User in Web UI"] --> ApiKeyComp["ApiKeyInput Component"]
    User --> ModelSel["AgentModelSelector Component"]
    
    ApiKeyComp --> ProviderSel["Provider Selection<br/>{openrouter, openai, anthropic, custom}"]
    ProviderSel --> CustomCheck{"Custom<br/>Provider?"}
    
    CustomCheck -->|"Yes"| PresetDropdown["Custom Preset Dropdown<br/>DeepSeek/Qwen/Kimi/etc"]
    CustomCheck -->|"No"| StandardModels["Standard Model List<br/>from model_settings.json"]
    
    PresetDropdown --> CustomConfig["Custom Base URL<br/>+ API Key"]
    StandardModels --> ModelConfig["Model Selection<br/>+ Reasoning Effort"]
    
    CustomConfig --> ZustandStore["useApiKeyStore<br/>Zustand State"]
    ModelConfig --> ZustandStore
    
    ZustandStore --> APIRoute["API Route Invocation<br/>/api/pipeline"]
    APIRoute --> ServerPython["Server-side Python Execution<br/>call_llm() with config"]
```

**Sources**: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:14-567](), [docs/cassia_javascript/cassia-web/components/AgentModelSelector.tsx:1-300]()

## Performance Considerations

### Parallel Execution

When processing multiple clusters in batch mode, CASSIA uses `ThreadPoolExecutor` to parallelize LLM calls:

```python
from concurrent.futures import ThreadPoolExecutor

with ThreadPoolExecutor(max_workers=max_workers) as executor:
    futures = {
        executor.submit(process_cluster, row): row 
        for _, row in df.iterrows()
    }
    
    for future in as_completed(futures):
        result = future.result()
        # Process result
```

This allows multiple LLM API calls to execute concurrently, significantly reducing total processing time for large datasets.

**Sources**: [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py:258-340]()

### Rate Limiting and Backoff

The system implements exponential backoff for rate limit errors:

1. First retry: wait 2 seconds
2. Second retry: wait 4 seconds
3. Third retry: wait 8 seconds
4. After 3 retries, raise exception

This prevents overwhelming the API provider while allowing temporary rate limits to resolve.

**Sources**: Referenced from [CASSIA_R/inst/python/CASSIA/evaluation/scoring.py:206-240]()

### Cost Optimization

Users can optimize costs by selecting appropriate model tiers:

- **`"fast"` tier**: Low-cost models like `gemini-2.5-flash` for batch processing
- **`"balanced"` tier**: Mid-tier models for general use
- **`"best"` tier**: Highest-quality models for difficult cases only

Agent-specific defaults are pre-configured to balance quality and cost. For example, the merging agent defaults to fast models since it's a simpler task.

**Sources**: [CASSIA_R/inst/python/CASSIA/data/model_settings.json:1-162]()

---