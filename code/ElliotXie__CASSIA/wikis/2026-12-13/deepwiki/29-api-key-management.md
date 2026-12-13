# API Key Management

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



This page documents how CASSIA manages API keys for accessing Large Language Model (LLM) providers across its three deployment modes (Python, R, and Web). API keys are required to authenticate with LLM providers like OpenRouter, OpenAI, Anthropic, and custom providers.

**Scope**: This page covers API key configuration, storage, and security across all CASSIA interfaces. For information about selecting which models to use with these keys, see [Model Settings System](#9.2). For information about supported LLM providers, see [Provider Configuration](#9.1).

---

## Overview

CASSIA requires API keys to authenticate with LLM providers. Each deployment mode handles API key management differently:

- **Python Package**: Environment variables set programmatically or via shell
- **R Package**: Wrapper functions that set environment variables in the Python backend
- **Web Application**: Encrypted storage in Supabase with local browser persistence

All three modes ultimately pass API keys to the Python core through environment variables, ensuring consistent authentication behavior regardless of interface.

**Sources**: [CASSIA_R/R/annotator.R:1-1572](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:1-567](), [CASSIA_R/inst/python/tools_function.py:1-50]()

---

## Environment Variables

The Python core uses the following environment variables to access API keys:

| Environment Variable | Purpose | Provider |
|---------------------|---------|----------|
| `OPENAI_API_KEY` | OpenAI direct API authentication | `openai` |
| `ANTHROPIC_API_KEY` | Anthropic direct API authentication | `anthropic` |
| `OPENROUTER_API_KEY` | OpenRouter gateway authentication | `openrouter` |
| `CUSTOMIZED_API_KEY` | Custom OpenAI-compatible endpoints | `custom` (any base URL) |

These variables are checked at runtime when making LLM calls. If a required key is missing, CASSIA raises an error with instructions for setting it.

**Sources**: [CASSIA_R/inst/python/tools_function.py:24-41]()

---

## API Key Flow Architecture

```mermaid
graph TB
    subgraph "R Interface"
        R_User["R User Code"]
        R_SetKey["setLLMApiKey()"]
        R_Env["R Environment<br/>Variables"]
    end
    
    subgraph "Python Interface"
        Py_User["Python User Code"]
        Py_SetKey["set_api_key()"]
        Py_Env["Python os.environ"]
    end
    
    subgraph "Web Interface"
        Web_User["Web UI User"]
        Web_Input["ApiKeyInput Component"]
        Web_Store["useApiKeyStore<br/>(Zustand)"]
        Web_Supabase["Supabase Storage<br/>(Encrypted)"]
        Web_LocalStorage["Browser localStorage<br/>(Encrypted)"]
    end
    
    subgraph "Python Core"
        Core_Env["os.environ Access"]
        Core_LLM["call_llm()<br/>function"]
        Core_Validation["API Key Validation"]
    end
    
    subgraph "LLM Providers"
        OpenRouter["OpenRouter API"]
        OpenAI["OpenAI API"]
        Anthropic["Anthropic API"]
        Custom["Custom Provider"]
    end
    
    R_User --> R_SetKey
    R_SetKey --> R_Env
    R_Env --> Py_Env
    
    Py_User --> Py_SetKey
    Py_SetKey --> Py_Env
    
    Web_User --> Web_Input
    Web_Input --> Web_Store
    Web_Store --> Web_Supabase
    Web_Store --> Web_LocalStorage
    Web_Store --> Py_Env
    
    Py_Env --> Core_Env
    Core_Env --> Core_Validation
    Core_Validation --> Core_LLM
    
    Core_LLM --> OpenRouter
    Core_LLM --> OpenAI
    Core_LLM --> Anthropic
    Core_LLM --> Custom
```

**Sources**: [CASSIA_R/R/annotator.R:1-100](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-350](), [CASSIA_R/inst/python/tools_function.py:24-90]()

---

## R Package API Key Functions

The R package provides `setLLMApiKey()` as the primary interface for configuring API keys. This function sets environment variables that are accessible to the Python backend.

### Function Signature

```r
setLLMApiKey(api_key, provider = "openrouter", persist = FALSE)
```

### Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `api_key` | string | required | The API key to set |
| `provider` | string | `"openrouter"` | Provider identifier: `"openrouter"`, `"openai"`, `"anthropic"`, or a base URL |
| `persist` | boolean | `FALSE` | Whether to save the key to `.Renviron` for future sessions |

### Supported Providers

The `provider` parameter accepts:

- **Standard providers**: `"openrouter"`, `"openai"`, `"anthropic"`
- **Custom base URLs**: Any URL starting with `"http"` (e.g., `"https://api.deepseek.com"`)
- **Local endpoints**: Localhost URLs for local LLMs (e.g., `"http://localhost:11434/v1"`)

### Usage Examples

```r
# OpenRouter (recommended - access to multiple models)
setLLMApiKey("sk-or-v1-...", provider = "openrouter", persist = TRUE)

# OpenAI direct
setLLMApiKey("sk-...", provider = "openai", persist = TRUE)

# Anthropic direct  
setLLMApiKey("sk-ant-...", provider = "anthropic", persist = TRUE)

# Custom provider (DeepSeek)
setLLMApiKey("sk-...", provider = "https://api.deepseek.com", persist = TRUE)

# Local LLM (no API key needed for localhost)
setLLMApiKey(provider = "http://localhost:11434/v1", persist = TRUE)
```

### Persistence Mechanism

When `persist = TRUE`, the function writes to `~/.Renviron`:

```
OPENROUTER_API_KEY=sk-or-v1-...
OPENAI_API_KEY=sk-...
ANTHROPIC_API_KEY=sk-ant-...
CUSTOMIZED_API_KEY=sk-...  # for custom providers
```

The file is reloaded on the next R session startup.

**Sources**: [docs/README.md:74-111](), [CASSIA_R/R/annotator.R:800-895]()

---

## Python Package API Key Functions

The Python package provides multiple functions for setting API keys, all of which modify `os.environ`.

### Core Functions

```python
# Provider-specific functions
set_openai_api_key(api_key: str)
set_anthropic_api_key(api_key: str)  
set_openrouter_api_key(api_key: str)

# Unified function
set_api_key(api_key: str, provider: str)
```

### Implementation Details

All functions directly modify environment variables:

```python
def set_openai_api_key(api_key):
    os.environ['OPENAI_API_KEY'] = api_key

def set_anthropic_api_key(api_key):
    os.environ['ANTHROPIC_API_KEY'] = api_key
    
def set_openrouter_api_key(api_key):
    os.environ['OPENROUTER_API_KEY'] = api_key
```

The unified `set_api_key()` function routes to the appropriate variable based on provider:

```python
def set_api_key(api_key, provider):
    if provider.lower() == 'openai':
        os.environ['OPENAI_API_KEY'] = api_key
    elif provider.lower() == 'anthropic':
        os.environ['ANTHROPIC_API_KEY'] = api_key
    elif provider.lower() == 'openrouter':
        os.environ['OPENROUTER_API_KEY'] = api_key
    elif provider.startswith('http'):
        os.environ['CUSTOMIZED_API_KEY'] = api_key
    else:
        raise ValueError("Provider must be 'openai', 'anthropic', 'openrouter', or a base URL (http...)")
```

### Usage Examples

```python
from CASSIA import set_api_key

# OpenRouter
set_api_key("sk-or-v1-...", provider="openrouter")

# Custom provider
set_api_key("sk-...", provider="https://api.deepseek.com")
```

**Sources**: [CASSIA_R/inst/python/tools_function.py:24-90]()

---

## Web Application API Key Management

The web interface provides a visual API key management system through the `ApiKeyInput` component, with state managed by the `useApiKeyStore` Zustand store.

### Component Architecture

```mermaid
graph TB
    ApiKeyInput["ApiKeyInput.tsx<br/>React Component"]
    ApiKeyStore["useApiKeyStore<br/>Zustand Store"]
    AuthStore["useAuthStore<br/>Authentication"]
    
    subgraph "Storage Layer"
        Supabase["Supabase<br/>user_api_keys table"]
        LocalStorage["Browser localStorage<br/>cassia-api-keys"]
    end
    
    subgraph "Provider Presets"
        StandardProviders["Standard Providers<br/>openrouter, openai, anthropic"]
        CustomPresets["Custom Presets<br/>deepseek, qwen, kimi, etc."]
    end
    
    ApiKeyInput --> ApiKeyStore
    ApiKeyStore --> AuthStore
    ApiKeyStore --> Supabase
    ApiKeyStore --> LocalStorage
    ApiKeyStore --> StandardProviders
    ApiKeyStore --> CustomPresets
```

**Sources**: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:1-567](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-350]()

### State Management

The `useApiKeyStore` Zustand store manages API keys with the following structure:

```typescript
interface ApiKeyState {
  // Standard provider keys
  apiKeys: {
    openrouter: string
    anthropic: string
    openai: string
  }
  
  // Custom provider configurations
  customProviders: Record<CustomPresetKey, CustomProviderConfig>
  selectedCustomPreset: CustomPresetKey
  
  // Current selections
  provider: Provider
  model: string
  reasoningEffort: ReasoningEffort | null
  
  // Actions
  setApiKey(key: string, provider?: Provider): Promise<void>
  loadApiKeys(): Promise<void>
  setCustomProviderKey(preset: CustomPresetKey, key: string): Promise<void>
  // ... other actions
}
```

**Sources**: [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:29-72]()

### Custom Provider Presets

The web interface supports predefined custom provider presets:

| Preset Key | Provider Name | Base URL | Default Models |
|-----------|---------------|----------|----------------|
| `deepseek` | DeepSeek | `https://api.deepseek.com` | `deepseek-chat`, `deepseek-reasoner` |
| `qwen` | Qwen (Alibaba) | `https://dashscope-intl.aliyuncs.com/compatible-mode/v1` | `qwen-max`, `qwen-plus`, `qwen-turbo` |
| `kimi` | Kimi (Moonshot) | `https://api.moonshot.cn/v1` | `kimi-k2-turbo-preview` |
| `siliconflow` | SiliconFlow | `https://api.siliconflow.cn/v1` | `deepseek-ai/DeepSeek-V3.2` |
| `minimax` | MiniMax | `https://api.minimax.io/v1` | `MiniMax-M2` |
| `zhipuai` | Zhipu AI | `https://open.bigmodel.cn/api/paas/v4` | `glm-4.6` |
| `manual` | Manual Entry | (user-provided) | (user-provided) |

Each preset stores its own API key and base URL independently.

**Sources**: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:14-58](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:18-27]()

### User Interface Features

The `ApiKeyInput` component provides:

1. **Provider Selection**: Visual grid for selecting standard or custom providers
2. **API Key Input**: Password-masked input with show/hide toggle
3. **Validation**: Client-side format validation and live API testing
4. **Test API Button**: Sends test request to verify key validity
5. **Load Keys Button**: Retrieves encrypted keys from Supabase (authenticated users only)
6. **Preset Dropdown**: For custom providers, select from predefined configurations

**Sources**: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:94-566]()

---

## Storage and Persistence

### Python/R: Environment Variables

- **Session-scoped**: Keys set with `setLLMApiKey(persist = FALSE)` last only for the current session
- **Persistent**: Keys set with `setLLMApiKey(persist = TRUE)` are written to `~/.Renviron` and loaded automatically in future sessions
- **Manual**: Users can also set environment variables directly in their shell or `.Renviron` file

### Web: Multi-tier Storage

```mermaid
graph LR
    User["User Action"]
    
    subgraph "Storage Tiers"
        Memory["In-Memory State<br/>Zustand Store"]
        Browser["Browser localStorage<br/>Encrypted with btoa()"]
        Cloud["Supabase Database<br/>Encrypted with btoa()"]
    end
    
    User --> Memory
    Memory --> Browser
    Memory --> Cloud
    
    Browser -.load on init.-> Memory
    Cloud -.load on login.-> Memory
```

#### Tier 1: In-Memory (Zustand)
- Active during user session
- Fastest access
- Lost on page refresh (unless persisted)

#### Tier 2: Browser localStorage
- Persisted across page refreshes
- Keys stored with simple base64 encoding (`btoa(key)`)
- Key: `"cassia-api-keys"` in localStorage
- Automatically loaded on page load

#### Tier 3: Supabase Cloud Storage
- Available only to authenticated users
- Keys stored in `user_api_keys` table with schema:

```sql
CREATE TABLE user_api_keys (
  user_id UUID REFERENCES auth.users,
  provider TEXT,  -- e.g., "openrouter", "custom:deepseek"
  encrypted_key TEXT,  -- btoa(api_key)
  PRIMARY KEY (user_id, provider)
)
```

- Custom providers stored with format: `"custom:deepseek"`, `"custom:qwen"`, etc.
- Loaded via `loadApiKeys()` function when user clicks "Load Keys" button

**Sources**: [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:74-82](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:142-181](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:228-279]()

---

## Security Considerations

### Encryption

**Web Interface**:
- Uses simple base64 encoding (`btoa()` / `atob()`) for storage
- **Not cryptographically secure** - this is obfuscation, not encryption
- Keys are visible in browser DevTools if user inspects localStorage or Supabase
- Suitable for preventing casual observation, not for securing against determined attackers

**Python/R**:
- Environment variables are stored in plaintext in `~/.Renviron`
- File permissions should be set to user-only (`chmod 600 ~/.Renviron`)
- Keys are visible to any process running as the user

### Best Practices

1. **Never commit API keys to version control**
   - Add `.Renviron` to `.gitignore`
   - Use environment variables in CI/CD pipelines

2. **Use separate keys for development/production**
   - Rotate keys regularly
   - Revoke compromised keys immediately

3. **Prefer provider-specific keys over master keys**
   - Limits blast radius if key is compromised
   - Easier to track usage per provider

4. **For local development, use local LLMs when possible**
   - Ollama or LM Studio require no API keys
   - No risk of key exposure or unexpected charges

5. **Web users should sign out on shared computers**
   - Browser localStorage persists across sessions
   - Signing out does not clear localStorage automatically

**Sources**: [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:74-82]()

---

## API Key Validation

### Client-Side Validation (Web)

The web interface performs format validation before accepting keys:

```typescript
const keyPattern: Record<string, RegExp | null> = {
  openrouter: /^sk-or-v1-[a-f0-9]{64}$/i,
  anthropic: /^sk-ant-api03-[a-zA-Z0-9_-]+$/,
  openai: /^sk-[a-zA-Z0-9]{48,}$/,
  custom: null  // Custom providers accept any format
}
```

For keys that pass format validation, users can click "Test API" to verify the key works:

1. Sends a minimal test request to the provider
2. Returns success/failure status
3. Displays specific error messages (e.g., "401 Unauthorized" indicates invalid key)

**Sources**: [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:210-230](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:256-291]()

### Runtime Validation (Python Core)

When `call_llm()` is invoked, the Python core:

1. Checks if required environment variable is set
2. If missing, raises `ValueError` with provider-specific message:

```python
if provider.startswith('http'):
    api_key = os.environ.get('CUSTOMIZED_API_KEY')
    if not api_key:
        raise ValueError("CUSTOMIZED_API_KEY environment variable is not set. "
                        "Please call set_api_key with your API key and provider (base URL).")
```

3. On API call failure, examines HTTP status code:
   - `401`: Authentication failed (invalid key)
   - `403`: Forbidden (insufficient permissions)
   - `429`: Rate limit exceeded
   - Other codes: Generic error message

**Sources**: [CASSIA_R/inst/python/tools_function.py:127-144]()

---

## Cross-Platform API Key Workflow

```mermaid
sequenceDiagram
    participant User
    participant R_Interface
    participant Py_Interface
    participant Web_Interface
    participant Env_Vars
    participant Python_Core
    participant LLM_Provider
    
    Note over User,LLM_Provider: R Package Workflow
    User->>R_Interface: setLLMApiKey("sk-...", provider="openrouter")
    R_Interface->>Env_Vars: Set OPENROUTER_API_KEY
    R_Interface->>Env_Vars: Optional: Write to ~/.Renviron
    
    Note over User,LLM_Provider: Python Package Workflow  
    User->>Py_Interface: set_api_key("sk-...", provider="openrouter")
    Py_Interface->>Env_Vars: os.environ["OPENROUTER_API_KEY"] = "sk-..."
    
    Note over User,LLM_Provider: Web Interface Workflow
    User->>Web_Interface: Enter key in ApiKeyInput
    Web_Interface->>Web_Interface: Store in Zustand + localStorage
    Web_Interface->>Web_Interface: Optional: Save to Supabase
    Web_Interface->>Env_Vars: Pass to server-side Python
    
    Note over User,LLM_Provider: Common LLM Call Path
    User->>Python_Core: runCASSIA(..., provider="openrouter")
    Python_Core->>Env_Vars: Read OPENROUTER_API_KEY
    Python_Core->>Python_Core: Validate key exists
    Python_Core->>LLM_Provider: HTTP Request with API Key
    LLM_Provider-->>Python_Core: Response or Error
    Python_Core-->>User: Results or Error Message
```

**Sources**: [CASSIA_R/R/annotator.R:800-895](), [CASSIA_R/inst/python/tools_function.py:24-90](), [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:142-279]()

---

## Error Messages and Troubleshooting

### Common Error: Missing API Key

**Python/R Error**:
```
ValueError: OPENROUTER_API_KEY environment variable is not set. 
Please call set_api_key with your API key and provider.
```

**Solution**:
```r
setLLMApiKey("your-key-here", provider = "openrouter", persist = TRUE)
```

### Common Error: Invalid API Key

**API Response**:
```
401 Unauthorized: Authentication failed for cluster 'X'. 
Please check your API key is valid.
```

**Solutions**:
1. Verify key format matches provider requirements
2. Check key hasn't been revoked or expired
3. Test key with provider's official tools
4. Generate new key if necessary

### Common Error: Wrong Provider Selected

**Symptom**: API calls fail despite valid key

**Cause**: Using OpenAI key with `provider = "anthropic"`

**Solution**: Ensure provider parameter matches the key type:
```r
# Wrong
setLLMApiKey("sk-ant-...", provider = "openai")  # ❌

# Correct  
setLLMApiKey("sk-ant-...", provider = "anthropic")  # ✓
```

### Web-Specific: Keys Not Persisting

**Symptom**: Keys disappear after refresh

**Cause**: Browser localStorage disabled or cleared

**Solution**: 
1. Enable localStorage in browser settings
2. Use "Load Keys" to retrieve from Supabase (requires sign-in)
3. Re-enter key and ensure it's saved to localStorage

**Sources**: [CASSIA_R/R/annotator.R:800-895](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:256-291]()

---

## Custom Provider Configuration

Custom providers require both an API key and a base URL. The configuration differs by interface.

### R Package: Custom Providers

```r
# DeepSeek example
setLLMApiKey(
  api_key = "sk-...",
  provider = "https://api.deepseek.com",
  persist = TRUE
)

# Use in analysis
runCASSIA_batch(
  marker = my_markers,
  provider = "https://api.deepseek.com",
  model = "deepseek-chat",
  ...
)
```

### Python Package: Custom Providers

```python
from CASSIA import set_api_key, runCASSIA_batch

# Set custom provider
set_api_key("sk-...", provider="https://api.deepseek.com")

# Use in analysis  
runCASSIA_batch(
  marker=my_markers,
  provider="https://api.deepseek.com",
  model="deepseek-chat",
  ...
)
```

### Web Interface: Custom Provider Presets

The web interface offers preset configurations for common custom providers:

1. Select "Custom" provider in ApiKeyInput
2. Choose preset from dropdown (e.g., "DeepSeek")
3. Base URL auto-fills: `https://api.deepseek.com`
4. Enter API key
5. Select model from preset's model list

For unlisted providers, select "Manual Entry" preset and enter both base URL and API key manually.

**Sources**: [docs/README.md:87-111](), [docs/cassia_javascript/cassia-web/components/ApiKeyInput.tsx:59-95]()

---

## Local LLMs: No API Key Required

For local LLM servers (Ollama, LM Studio), no API key is needed:

### R Package

```r
# Set provider to localhost URL, omit api_key
setLLMApiKey(provider = "http://localhost:11434/v1", persist = TRUE)

# Use with local model
runCASSIA_batch(
  marker = my_markers,
  provider = "http://localhost:11434/v1",
  model = "llama2:70b",  # or whatever model you have locally
  ...
)
```

### Web Interface

1. Select "Custom" provider
2. Choose "Manual Entry" preset
3. Set Base URL: `http://localhost:11434/v1`
4. Leave API Key blank (or enter any value, it won't be used)
5. Manually enter model name in model selector

**Note**: Local endpoints bypass API key validation. The server must be running and accessible at the specified URL.

**Sources**: [docs/README.md:93-100]()

---

## Summary

API key management in CASSIA follows a unified architecture across deployment modes:

- **Python/R**: Direct environment variable manipulation with optional persistence to `~/.Renviron`
- **Web**: Multi-tier storage (Zustand → localStorage → Supabase) with visual management UI
- **All modes**: Converge on environment variables read by Python core during LLM calls

Key functions:
- R: `setLLMApiKey(api_key, provider, persist)`
- Python: `set_api_key(api_key, provider)`
- Web: `ApiKeyInput` component + `useApiKeyStore` Zustand store

Supported providers: OpenRouter (recommended), OpenAI, Anthropic, custom OpenAI-compatible APIs, and local LLMs (no key needed).

For model selection and provider features, see [Model Settings System](#9.2). For detailed provider capabilities, see [Provider Configuration](#9.1).

---