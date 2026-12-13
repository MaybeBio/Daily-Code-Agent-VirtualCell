# Installation and Setup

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
- [CASSIA_python/README.md](CASSIA_python/README.md)
- [CASSIA_python/logo.png](CASSIA_python/logo.png)
- [CASSIA_python/logo2.png](CASSIA_python/logo2.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/components/sidebar.tsx)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.png)
- [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg](docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/public/images/cassia-icon.svg)
- [docs/README.md](docs/README.md)
- [docs/README_CN.md](docs/README_CN.md)
- [docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx](docs/cassia_javascript/cassia-web/components/ProgressTracker.tsx)
- [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts](docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts)
- [docs/finallogo.png](docs/finallogo.png)

</details>



## Purpose and Scope

This document covers the installation and initial configuration of CASSIA across all three deployment modes: Python package, R package, and Web application. It includes system requirements, installation procedures, Python environment setup (particularly for R users), and API key configuration. For usage workflows and feature documentation, see Analysis Workflows (#7) and the package-specific guides (#4, #5, #6).

---

## System Requirements

CASSIA has different requirements depending on the deployment mode:

| Component | Requirement | Notes |
|-----------|------------|-------|
| **Python** | 3.8 or higher | Required for all deployment modes |
| **R** | 4.0 or higher | Required only for R package |
| **Operating System** | Windows, macOS, Linux | All platforms supported |
| **Internet Connection** | Required | For API calls and package downloads |
| **Environment Manager** | virtualenv or conda | Automatically configured for R users |

**Important**: The R package bundles Python code in `inst/python/` and requires a working Python installation. The web application requires no local installation.

Sources: [CASSIA_R/R/annotator.R:70-91](), [docs/README.md:54-70]()

---

## Deployment Architecture Overview

```mermaid
graph TB
    subgraph "User Installation Options"
        PythonUser["Python User<br/>pip install CASSIA"]
        RUser["R User<br/>devtools::install_github"]
        WebUser["Web User<br/>Navigate to cassia.bio"]
    end
    
    subgraph "Python Package"
        PipInstall["pip install CASSIA"]
        PythonCore["CASSIA Python Code<br/>• tools_function.py<br/>• main_function_code.py<br/>• agents/*"]
    end
    
    subgraph "R Package Bundle"
        RPackage["CASSIA R Package"]
        Reticulate["reticulate Bridge"]
        InstPython["inst/python/CASSIA<br/>Bundled Python Code"]
        PythonEnv["Python Environment<br/>virtualenv or conda"]
    end
    
    subgraph "Web Application"
        WebUI["cassia.bio"]
        NextJS["Next.js Server"]
        APIRoutes["API Routes"]
    end
    
    subgraph "Common Requirements"
        Python38["Python 3.8+"]
        APIKey["API Keys<br/>OpenRouter/OpenAI/Anthropic"]
        PythonDeps["Python Dependencies<br/>openai, pandas, numpy,<br/>anthropic, requests"]
    end
    
    PythonUser --> PipInstall
    PipInstall --> PythonCore
    
    RUser --> RPackage
    RPackage --> Reticulate
    Reticulate --> InstPython
    InstPython --> PythonEnv
    PythonEnv --> Python38
    
    WebUser --> WebUI
    WebUI --> NextJS
    NextJS --> APIRoutes
    
    PythonCore --> Python38
    PythonCore --> PythonDeps
    InstPython --> PythonDeps
    APIRoutes --> PythonDeps
    
    PythonCore --> APIKey
    InstPython --> APIKey
    APIRoutes --> APIKey
```

**Deployment Mode Selection**: Python package provides direct programmatic access, R package bridges to Python via reticulate, and the web application requires no installation but has limited functionality compared to the full packages.

Sources: [CASSIA_R/R/annotator.R:1-6](), [CASSIA_python/README.md:17-24](), [docs/README.md:54-111]()

---

## Python Package Installation

### Basic Installation

The Python package is installed via pip:

```bash
pip install CASSIA
```

This installs the core CASSIA framework with all essential dependencies including:
- `openai` - OpenAI API client
- `pandas` - Data manipulation
- `numpy` - Numerical operations
- `anthropic` - Anthropic API client
- `requests` - HTTP requests
- `matplotlib`, `seaborn` - Visualization

### Optional RAG Components

For reference retrieval functionality, install the optional RAG package:

```bash
pip install CASSIA_rag
```

### Verification

Verify the installation in Python:

```python
import CASSIA
print(CASSIA.__version__)

# Test basic imports
from CASSIA import runCASSIA_batch
```

Sources: [CASSIA_python/README.md:17-29](), [docs/README.md:54-70]()

---

## R Package Installation

The R package installation is more complex because it wraps Python code using the `reticulate` package and manages a Python environment automatically.

### Prerequisites

Install required R packages:

```r
install.packages("devtools")
install.packages("reticulate")
```

Ensure Python 3.8+ is installed and available in your system PATH. The R package will detect and use it.

### Installation Command

```r
devtools::install_github("ElliotXie/CASSIA/CASSIA_R")
```

### Automatic Environment Setup Process

```mermaid
stateDiagram-v2
    [*] --> LoadPackage: library(CASSIA)
    
    LoadPackage --> CRANCheck: .onLoad()
    CRANCheck --> PythonCheck: Not in CRAN check
    CRANCheck --> [*]: CRAN check detected
    
    PythonCheck --> VersionCheck: check_python_available()
    VersionCheck --> EnvCheck: Python >= 3.8
    VersionCheck --> ErrorPythonNotFound: Python not found
    VersionCheck --> ErrorOldVersion: Python < 3.8
    
    EnvCheck --> CheckExisting: check_env_exists()
    CheckExisting --> ActivateVirtualenv: cassia_env exists<br/>in virtualenv
    CheckExisting --> ActivateConda: cassia_env exists<br/>in conda
    CheckExisting --> CreateEnv: No environment exists
    
    CreateEnv --> TryVirtualenv: setup_cassia_env()
    TryVirtualenv --> ActivateVirtualenv: Success
    TryVirtualenv --> TryConda: Failed
    TryConda --> ActivateConda: Success
    TryConda --> ErrorNoEnvManager: No env manager
    
    ActivateVirtualenv --> ImportPython: use_virtualenv()
    ActivateConda --> ImportPython: use_condaenv()
    
    ImportPython --> LoadSuccess: import_from_path()<br/>inst/python/CASSIA
    LoadSuccess --> [*]: py_cassia available
    
    ErrorPythonNotFound --> ShowError: show_python_not_found_message()
    ErrorOldVersion --> ShowError: show_python_version_message()
    ErrorNoEnvManager --> ShowError: show_no_env_manager_message()
    ShowError --> [*]: Package loads with<br/>limited functionality
```

**Automatic Setup Stages**:

1. **Pre-flight Checks** [CASSIA_R/R/annotator.R:397-418](): Validates Python availability and version
2. **Environment Detection** [CASSIA_R/R/annotator.R:432-459](): Checks for existing `cassia_env` in virtualenv or conda
3. **Environment Creation** [CASSIA_R/R/annotator.R:1004-1047](): Creates environment with required packages if missing
4. **Python Import** [CASSIA_R/R/annotator.R:462-469](): Imports bundled Python code from `inst/python/`

### Manual Environment Setup

If automatic setup fails or you need to recreate the environment:

```r
library(CASSIA)
setup_cassia_env()
```

**Function Signature**: `setup_cassia_env(conda_env, python_version, pip_packages, method)`

| Parameter | Default | Description |
|-----------|---------|-------------|
| `conda_env` | `"cassia_env"` | Environment name |
| `python_version` | Auto-detected | Python version to use (e.g., "3.10") |
| `pip_packages` | Core packages | List of packages to install |
| `method` | `"auto"` | `"auto"`, `"virtualenv"`, or `"conda"` |

**Method Selection Logic** [CASSIA_R/R/annotator.R:1020-1047]():
- `"auto"`: Tries virtualenv first, falls back to conda
- `"virtualenv"`: Forces virtualenv usage
- `"conda"`: Forces conda usage

### Environment Setup Workflow

```mermaid
flowchart TD
    Start["setup_cassia_env()"] --> GetEnvName["get_env_name()<br/>Default: 'cassia_env'"]
    GetEnvName --> DetectPython["detect_python_version()<br/>Find Python >= 3.8"]
    
    DetectPython --> CheckMethod{"method parameter"}
    
    CheckMethod -->|"auto"| CheckExisting["check_env_exists()"]
    CheckMethod -->|"virtualenv"| TryVirtualenv
    CheckMethod -->|"conda"| TryConda
    
    CheckExisting --> ExistVirtualenv{"Exists in<br/>virtualenv?"}
    ExistVirtualenv -->|Yes| UseVirtualenv["use_virtualenv()<br/>+ install packages"]
    ExistVirtualenv -->|No| ExistConda{"Exists in<br/>conda?"}
    
    ExistConda -->|Yes| UseConda["use_condaenv()<br/>+ install packages"]
    ExistConda -->|No| TryVirtualenv["try_virtualenv_setup()"]
    
    TryVirtualenv --> VirtualenvOK{"Success?"}
    VirtualenvOK -->|Yes| SetOptions["Set options:<br/>CASSIA.env_name<br/>CASSIA.env_method"]
    VirtualenvOK -->|No| TryConda["try_conda_setup()"]
    
    TryConda --> CondaOK{"Success?"}
    CondaOK -->|Yes| SetOptions
    CondaOK -->|No| Error["Error: No env<br/>manager available"]
    
    UseVirtualenv --> SetOptions
    UseConda --> SetOptions
    SetOptions --> Complete["Environment ready"]
```

Sources: [CASSIA_R/R/annotator.R:990-1056](), [CASSIA_R/R/annotator.R:898-957]()

### Platform-Specific Troubleshooting

The R package includes detailed platform-specific error messages:

#### Python Not Found

**Windows** [CASSIA_R/R/annotator.R:166-171]():
1. Download Python from python.org
2. **Critical**: Check "Add Python to PATH" during installation
3. Restart R/RStudio
4. Run `library(CASSIA)` and `setup_cassia_env()`

**macOS** [CASSIA_R/R/annotator.R:172-180]():
```bash
# Option 1: Homebrew (recommended)
brew install python@3.10

# Option 2: Download installer from python.org
```

**Linux** [CASSIA_R/R/annotator.R:181-188]():
```bash
# Ubuntu/Debian
sudo apt update && sudo apt install python3 python3-pip python3-venv

# CentOS/RHEL
sudo yum install python3 python3-pip
```

#### No Environment Manager

**Windows** [CASSIA_R/R/annotator.R:220-228]():
```cmd
# Option 1: Install virtualenv
pip install virtualenv

# Option 2: Install Miniconda
# Download from https://docs.conda.io/en/latest/miniconda.html
```

**macOS/Linux** [CASSIA_R/R/annotator.R:229-244]():
```bash
# Install virtualenv
pip3 install virtualenv

# Or install system package (Ubuntu/Debian)
sudo apt install python3-venv
```

#### Permission Issues (Windows)

If environment creation fails due to permissions:
1. Run RStudio as Administrator (one time only)
2. Run `library(CASSIA)` and `setup_cassia_env()`
3. Close and restart RStudio normally

Sources: [CASSIA_R/R/annotator.R:162-314](), [CASSIA_R/R/annotator.R:531-778]()

### Restart After Installation

If the environment is not set up correctly on first load:

```r
# Restart R session (Ctrl+Shift+F10 in RStudio)
library(CASSIA)
setup_cassia_env()
```

Sources: [docs/README.md:65-69]()

---

## Web Application Access

The web application requires no local installation:

1. Navigate to **https://cassia.bio**
2. Configure API keys in the web interface (stored in browser or Supabase if logged in)
3. Upload marker data and run analysis

**Note**: The web application provides core functionality but lacks some advanced features available in the R and Python packages. For full feature access, use the programmatic packages.

Sources: [docs/README.md:12](), [docs/CASSIA_Tutorial_Web/Cassia_Documentation_English/app/[locale]/page.tsx:1-81]()

---

## API Key Configuration

All CASSIA deployment modes require at least one LLM API key. OpenRouter is recommended as it provides access to multiple model providers through a single key.

### Supported Providers

| Provider | Coverage | Setup Complexity | Recommended For |
|----------|----------|------------------|-----------------|
| **OpenRouter** | OpenAI, Anthropic, Google, X.AI, Meta, etc. | Low | General use, especially non-US users |
| **OpenAI** | GPT models | Low | Direct OpenAI access |
| **Anthropic** | Claude models | Low | Claude-specific usage |
| **Custom** | DeepSeek, Qwen, Kimi, etc. | Medium | Specific provider preferences |
| **Local** | Ollama, LM Studio | High | Privacy, zero API costs |

### API Key Acquisition

**OpenRouter** (3 minutes):
1. Visit https://openrouter.ai/settings/keys
2. Create account (email or OAuth)
3. Generate API key
4. Add credits to account

**OpenAI**:
- https://platform.openai.com/api-keys

**Anthropic**:
- https://console.anthropic.com/settings/keys

Sources: [docs/README.md:76-110]()

### Python Configuration

```python
import CASSIA

# OpenRouter (recommended)
CASSIA.set_api_key("your_openrouter_api_key", provider="openrouter")

# OpenAI
CASSIA.set_api_key("your_openai_api_key", provider="openai")

# Anthropic
CASSIA.set_api_key("your_anthropic_api_key", provider="anthropic")

# Custom provider (DeepSeek example)
CASSIA.set_api_key("your_deepseek_api_key", provider="https://api.deepseek.com")

# Local LLM (no API key needed)
CASSIA.set_api_key(provider="http://localhost:11434/v1")
```

The `set_api_key` function maps to provider-specific environment variables:

```mermaid
graph LR
    SetAPIKey["set_api_key(key, provider)"]
    
    SetAPIKey --> CheckProvider{"provider value"}
    
    CheckProvider -->|"openai"| SetOpenAI["os.environ['OPENAI_API_KEY']"]
    CheckProvider -->|"anthropic"| SetAnthropic["os.environ['ANTHROPIC_API_KEY']"]
    CheckProvider -->|"openrouter"| SetOpenRouter["os.environ['OPENROUTER_API_KEY']"]
    CheckProvider -->|starts with "http"| SetCustom["os.environ['CUSTOMIZED_API_KEY']"]
    CheckProvider -->|other| Error["ValueError: Invalid provider"]
```

Sources: [CASSIA_R/inst/python/__pycache__/tools_function.cpython-310.pyc:1-3]() (compiled bytecode, original in tools_function.py)

### R Configuration

```r
library(CASSIA)

# OpenRouter (recommended)
setLLMApiKey("your_openrouter_api_key", provider = "openrouter", persist = TRUE)

# OpenAI
setLLMApiKey("your_openai_api_key", provider = "openai", persist = TRUE)

# Anthropic
setLLMApiKey("your_anthropic_api_key", provider = "anthropic", persist = TRUE)

# Custom provider (DeepSeek example)
setLLMApiKey("your_deepseek_api_key", provider = "https://api.deepseek.com", persist = TRUE)

# Local LLM (no API key needed)
setLLMApiKey(provider = "http://localhost:11434/v1", persist = TRUE)
```

**Parameters**:
- `api_key`: The API key string (optional for local LLMs)
- `provider`: Provider name or base URL
- `persist`: If `TRUE`, saves to R environment file for future sessions

The R function is a wrapper that calls the Python `set_api_key` function via reticulate.

Sources: [docs/README.md:80-95]()

### Web Interface Configuration

```mermaid
flowchart TD
    WebUI["Web UI API Key Input"] --> CheckAuth{"User logged in?"}
    
    CheckAuth -->|Yes| LocalStore["Store in Zustand<br/>(browser memory)"]
    CheckAuth -->|No| LocalStore
    
    LocalStore --> Supabase{"persist = true?"}
    Supabase -->|Yes + Logged In| SaveDB["Save to Supabase<br/>user_api_keys table"]
    Supabase -->|No| OnlyLocal["Keep in browser only"]
    
    SaveDB --> Encrypt["encryptKey()<br/>btoa encoding"]
    Encrypt --> UpsertDB["Upsert to database<br/>key: (user_id, provider)"]
    
    UpsertDB --> Success["API key available<br/>for future sessions"]
    OnlyLocal --> SessionOnly["API key lost<br/>on page refresh"]
```

**Storage Mechanism** [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:225-271]():

1. **Immediate Local Storage**: API key stored in Zustand state (browser memory)
2. **Persistent Storage** (if authenticated): Encrypted and saved to Supabase `user_api_keys` table
3. **Auto-loading** [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:273-349](): Keys automatically loaded from Supabase on future visits

**Custom Provider Presets** [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:11-27]():

The web UI supports preset configurations for common custom providers:
- `deepseek`: DeepSeek API (https://api.deepseek.com)
- `qwen`: Qwen API (https://dashscope-intl.aliyuncs.com/compatible-mode/v1)
- `kimi`: Kimi API (https://api.moonshot.cn/v1)
- `siliconflow`: Silicon Flow API (https://api.siliconflow.cn/v1)
- `minimax`: MiniMax API (https://api.minimax.io/v1)
- `zhipuai`: ZhipuAI API (https://open.bigmodel.cn/api/paas/v4)
- `manual`: Custom base URL

Sources: [docs/cassia_javascript/cassia-web/lib/stores/api-key-store-simple.ts:1-454]()

---

## Initial Verification

### Python Verification

Test basic functionality:

```python
import CASSIA

# Load example data
markers = CASSIA.loadmarker("unprocessed")
print(f"Loaded {len(markers)} clusters")

# Verify API key is set
# This will fail if no API key is configured
try:
    result = CASSIA.runCASSIA(
        model="google/gemini-2.5-flash",
        temperature=0.0,
        marker_list="TP53,KRAS,EGFR",
        tissue="lung",
        species="human",
        provider="openrouter"
    )
    print("✓ CASSIA is working correctly")
except Exception as e:
    print(f"✗ Error: {e}")
```

### R Verification

Test the R package:

```r
library(CASSIA)

# Check if Python environment is loaded
if (exists("py_cassia")) {
  message("✓ Python environment loaded successfully")
} else {
  message("✗ Python environment not loaded - run setup_cassia_env()")
}

# Load example data
markers <- loadExampleMarkers(processed = FALSE)
print(paste("Loaded", nrow(markers), "markers"))

# Test with small example (requires API key)
tryCatch({
  result <- runCASSIA(
    model = "google/gemini-2.5-flash",
    temperature = 0.0,
    marker_list = "TP53,KRAS,EGFR",
    tissue = "lung",
    species = "human",
    provider = "openrouter"
  )
  message("✓ CASSIA is working correctly")
}, error = function(e) {
  message(paste("✗ Error:", e$message))
})
```

### Common Verification Errors

| Error Message | Cause | Solution |
|--------------|-------|----------|
| `Python environment not loaded` | `.onLoad()` failed | Run `setup_cassia_env()` manually |
| `OPENAI_API_KEY not set` | No API key configured | Run `setLLMApiKey()` or `set_api_key()` |
| `Authentication failed` | Invalid API key | Verify key is correct and has credits |
| `Module 'CASSIA' not found` | Python package not installed | Run `pip install CASSIA` |
| `cannot open connection` | Network issue | Check internet connection |

Sources: [CASSIA_R/R/annotator.R:786-895]()

---

## Package-Level Python Environment Management

The R package maintains environment state through R options:

```r
# Check current environment configuration
getOption("CASSIA.env_name")      # Environment name (default: "cassia_env")
getOption("CASSIA.env_method")    # Method used ("virtualenv" or "conda")
getOption("CASSIA.conda_env")     # Legacy option for conda environment
```

**Environment Detection Priority** [CASSIA_R/R/annotator.R:974-988]():
1. Check virtualenv list for matching environment name
2. Check conda list for matching environment name
3. Return existence status for both methods

**Environment Selection Logic** [CASSIA_R/R/annotator.R:425-459]():
- If virtualenv exists: Use `reticulate::use_virtualenv()`
- Else if conda exists: Use `reticulate::use_condaenv()`
- Else: Trigger creation via `setup_cassia_env()`

Sources: [CASSIA_R/R/annotator.R:425-490](), [CASSIA_R/R/annotator.R:974-988]()

---

## Next Steps

After successful installation and API key configuration:

1. **Understand Core Concepts** (#3): Learn about multi-agent architecture and analysis philosophy
2. **Try Example Analysis** (#7.2): Start with batch processing on example data
3. **Explore Optional Agents** (#8): Understand advanced features like uncertainty quantification and annotation boost
4. **Configure Models** (#9.2): Learn about model selection and tier shortcuts

For package-specific workflows, see Python Package (#4) or R Package (#5) documentation.

---