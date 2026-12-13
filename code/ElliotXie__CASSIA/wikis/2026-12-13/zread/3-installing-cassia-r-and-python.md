

CASSIA is a multi-agent Large Language Model framework designed for automated and interpretable single-cell RNA-seq cell type annotation. The project provides both R and Python implementations, with the R package wrapping a Python backend through reticulate integration. This guide will walk you through installing CASSIA on both platforms, setting up your environment, and verifying your installation.

![CASSIA Logo](https://github.com/ElliotXie/CASSIA/blob/main/docs/finallogo.png?raw=true)

## Architecture Overview

CASSIA follows a dual-language architecture where Python provides the core multi-agent LLM framework, and R offers a user-friendly interface for bioinformatics researchers. The R package uses reticulate to interface with the Python backend, allowing seamless integration with popular R bioinformatics tools like Seurat.

```mermaid
graph TB
    subgraph "R Environment"
        RUser[R User]
        RPackage[CASSIA R Package]
        Reticulate[reticulate Interface]
    end
    
    subgraph "Python Environment"
        PyBackend[CASSIA Python Core]
        AgentSystem[Multi-Agent System]
        LLMProviders[LLM APIs]
    end
    
    RUser --> RPackage
    RPackage --> Reticulate
    Reticulate --> PyBackend
    PyBackend --> AgentSystem
    AgentSystem --> LLMProviders
    
    style RUser fill:#e1f5ff
    style RPackage fill:#b3d9ff
    style Reticulate fill:#80bfff
    style PyBackend fill:#ffdb99
    style AgentSystem fill:#ffb366
    style LLMProviders fill:#ff9933
```

Sources: [CASSIA_R/DESCRIPTION](/CASSIA_R/DESCRIPTION#L1-L30), [CASSIA_python/setup.py](/CASSIA_python/setup.py#L1-L43)

## Choosing Your Installation Path

CASSIA supports multiple installation approaches depending on your workflow and technical requirements. The table below will help you choose the appropriate installation method:

| Installation Method | Target Audience | Key Benefits | Use Case |
|-------------------|----------------|-------------|----------|
| **R via GitHub** | R users, Seurat workflow | Seamless Seurat integration | Single-cell analysis in R |
| **Python via pip** | Python users, Scanpy workflow | Direct Python access | Single-cell analysis in Python |
| **Local Development** | Contributors, testers | No internet required | Development and testing |

> [!TIP]
> For most bioinformatics researchers, we recommend the R installation as it provides seamless integration with Seurat, the most widely-used single-cell analysis framework in R. Python users should install via pip for direct access to CASSIA's multi-agent framework.

Sources: [CASSIA_R/README.md](/CASSIA_R/README.md#L9-L14), [CASSIA_python/README.md](/CASSIA_python/README.md#L17-L29)

## R Installation

Installing CASSIA in R is straightforward using the devtools package. The R package version is 0.99.0 and includes comprehensive wrapper functions that interface with the Python backend.

### Prerequisites

Before installing CASSIA, ensure you have R version 3.5.0 or higher installed, along with the required dependencies:

| Dependency | Purpose | Installation Command |
|-----------|---------|---------------------|
| R (>= 3.5.0) | Core language environment | Download from [CRAN](https://cran.r-project.org/) |
| devtools | Package development and GitHub installation | `install.packages("devtools")` |
| reticulate | R-Python interface bridge | `install.packages("reticulate")` |
| Seurat (optional) | Single-cell analysis toolkit | `install.packages("Seurat")` |

Sources: [CASSIA_R/DESCRIPTION](/CASSIA_R/DESCRIPTION#L18-L24)

### Installation Steps

The R installation process follows a sequential workflow to ensure proper setup:

```mermaid
flowchart LR
    A[Install devtools] --> B[Install reticulate]
    B --> C[Install CASSIA from GitHub]
    C --> D[Load CASSIA Library]
    D --> E[Setup Python Environment]
    E --> F[Set API Keys]
    F --> G[Verify Installation]
    
    style A fill:#e8f5e9
    style B fill:#c8e6c9
    style C fill:#a5d6a7
    style D fill:#81c784
    style E fill:#66bb6a
    style F fill:#4caf50
    style G fill:#43a047
```

**Step 1: Install Required Packages**

```r
# Install devtools for GitHub package installation
install.packages("devtools")

# Install reticulate for Python-R interoperability
install.packages("reticulate")
```

**Step 2: Install CASSIA from GitHub**

```r
# Install CASSIA R package from GitHub
devtools::install_github("ElliotXie/CASSIA", subdir = "CASSIA_R")
```

This command downloads the latest version of CASSIA and installs it in your R library. The package includes all necessary R wrapper functions and configuration files for interfacing with the Python backend.

**Step 3: Load and Setup CASSIA Environment**

```r
# Load the CASSIA package
library(CASSIA)

# Setup the Python environment automatically
setup_cassia_env()
```

The `setup_cassia_env()` function configures a conda environment named "cassia_env" with all required Python dependencies. This step is critical for proper R-Python integration.

> [!TIP]
> If the environment setup fails on the first attempt, restart your R session and run `setup_cassia_env()` again. This ensures a clean initialization of the Python environment.

Sources: [CASSIA_R/README.md](/CASSIA_R/README.md#L16-L29), [Test/install_cassia_local.R](/Test/install_cassia_local.R#L1-L62), [CASSIA_R/DESCRIPTION](/CASSIA_R/DESCRIPTION#L26-L29)

### Local R Installation

For development or testing purposes, you can install CASSIA from a local source directory:

```r
# Navigate to the CASSIA repository root
# Install from local source
devtools::install_local("CASSIA_R", force = TRUE, upgrade = "never")
```

This method is useful when you want to test modifications or when network access to GitHub is restricted. The Test directory includes a helper script `install_cassia_local.R` that automates this process.

Sources: [Test/install_cassia_local.R](/Test/install_cassia_local.R#L40-L47)

## Python Installation

CASSIA's Python implementation (version 0.3.18) provides direct access to the multi-agent framework with no R dependencies required. The package is available on PyPI and supports Python versions 3.8 through 3.13.

### Prerequisites

| Requirement | Minimum Version | Recommended Version | Purpose |
|------------|----------------|---------------------|---------|
| Python | 3.8 | 3.10 or 3.11 | Core runtime environment |
| pip | 20.0+ | Latest | Package manager |

Sources: [CASSIA_python/setup.py](/CASSIA_python/setup.py#L40-L41)

### Core Dependencies

CASSIA Python package includes the following core dependencies:

| Package | Minimum Version | Purpose |
|---------|----------------|---------|
| numpy | 1.21.0 | Numerical computations |
| pandas | 1.3.0 | Data manipulation and analysis |
| openai | 1.0.0 | OpenAI API client |
| anthropic | 0.3.0 | Anthropic API client |
| requests | 2.25.0 | HTTP requests for API calls |
| matplotlib | 3.3.0 | Visualization and plotting |
| seaborn | 0.11.0 | Statistical visualizations |
| mygene | 3.2.0 | Gene annotation services |

Sources: [CASSIA_python/setup.py](/CASSIA_python/setup.py#L11-L20)

### Installation Steps

The Python installation process is streamlined for simplicity:

```mermaid
flowchart LR
    A[Verify Python 3.8+] --> B[Update pip]
    B --> C[Install CASSIA via pip]
    C --> D[Optional: Install CASSIA_rag]
    D --> E[Set API Keys]
    E --> F[Verify Installation]
    
    style A fill:#fff3e0
    style B fill:#ffe0b2
    style C fill:#ffcc80
    style D fill:#ffb74d
    style E fill:#ffa726
    style F fill:#ff9800
```

**Step 1: Install Core CASSIA Package**

```bash
pip install CASSIA
```

This command installs the main CASSIA framework with all core dependencies from PyPI. The package includes the multi-agent system, annotation modules, and reporting capabilities.

**Step 2: Optional - Install RAG Module**

For retrieval-augmented generation capabilities:

```bash
pip install CASSIA_rag
```

The RAG module enables advanced features like knowledge base integration and retrieval-based annotation enhancement. This is optional and not required for basic annotation tasks.

Sources: [CASSIA_python/README.md](/CASSIA_python/README.md#L17-L29)

### Local Python Installation

For development or custom builds, you can install CASSIA from source:

```bash
# Navigate to the CASSIA_python directory
cd CASSIA_python

# Install in editable/development mode
pip install -e .

# Or install with all optional dependencies
pip install -e ".[rag]"
```

The repository includes helper scripts for package management:
- `update_and_build.py`: Update version numbers and build distribution packages
- `upload_to_pypi.py`: Upload to official PyPI repository
- `upload_to_testpypi.py`: Upload to TestPyPI for testing

Sources: [CASSIA_python/setup.py](/CASSIA_python/setup.py#L1-L43), [CASSIA_python/upload_to_pypi.py](/CASSIA_python/upload_to_pypi.py#L1-L200)

## Environment Setup and Configuration

After installing CASSIA, you need to configure your API keys and verify the installation. CASSIA supports multiple LLM providers, giving you flexibility in choosing models that best fit your needs and budget.

### Supported LLM Providers

| Provider | Recommended Models | Key Features | API Key Setup |
|----------|-------------------|--------------|---------------|
| **OpenRouter** | `openai/gpt-5.1`, `anthropic/claude-sonnet-4.5` | Unified access to multiple models, no identity verification needed | [Get Key](https://openrouter.ai/settings/keys) |
| **OpenAI** | `gpt-5.1`, `gpt-4o` | Industry-standard models, extensive documentation | [Get Key](https://platform.openai.com/api-keys) |
| **Anthropic** | `claude-sonnet-4-5` | Strong reasoning capabilities, safety-focused | [Get Key](https://console.anthropic.com/settings/keys) |
| **Custom OpenAI-Compatible** | `deepseek-chat`, `glm-4.6` | Support for alternative providers | Provider-specific URLs |
| **Local LLMs** | `gpt-oss:20b` (Ollama) | Zero API cost, data privacy | No key required for localhost |

> [!TIP]
> For beginners, we strongly recommend starting with OpenRouter. It provides access to the best models (OpenAI, Anthropic, Google) through a single API key without requiring identity verification, making it the easiest entry point.

Sources: [docs/README.md](/docs/README.md#L74-L111)

### Setting API Keys in R

```r
# Set API key for OpenRouter (recommended for beginners)
setLLMApiKey("your_openrouter_api_key", provider = "openrouter", persist = TRUE)

# Set API key for OpenAI
setLLMApiKey("your_openai_api_key", provider = "openai", persist = TRUE)

# Set API key for Anthropic
setAnthropicApiKey("your_anthropic_api_key")

# Set custom OpenAI-compatible API (e.g., DeepSeek)
setLLMApiKey("your_deepseek_api_key", provider = "https://api.deepseek.com", persist = TRUE)

# Set up local LLM (e.g., Ollama) - no API key needed
setLLMApiKey(provider = "http://localhost:11434/v1", persist = TRUE)
```

The `persist = TRUE` parameter saves your API key securely across R sessions, so you don't need to re-enter it each time.

Sources: [CASSIA_R/NAMESPACE](/CASSIA_R/NAMESPACE#L39-L44), [docs/README.md](/docs/README.md#L80-L95)

### Setting API Keys in Python

```python
import CASSIA

# Set API key programmatically
CASSIA.set_llm_api_key("your_openrouter_api_key", provider="openrouter")

# Or set as environment variables
import os
os.environ["OPENROUTER_API_KEY"] = "your_openrouter_api_key"
os.environ["OPENAI_API_KEY"] = "your_openai_api_key"
os.environ["ANTHROPIC_API_KEY"] = "your_anthropic_api_key"
```

Python supports both programmatic API key setting and environment variable configuration, giving you flexibility in how you manage credentials.

Sources: [CASSIA_python/CASSIA/__init__.py](/CASSIA_python/CASSIA/__init__.py#L1-L347)

## Verifying Your Installation

After completing the installation, verify that everything is working correctly by running test commands.

### R Verification

```r
# Load the package
library(CASSIA)

# Check Python environment
check_python_env()

# Verify API keys
validate_api_keys()

# Load example markers to test data loading
markers <- loadExampleMarkers(processed = TRUE)
head(markers)

# Run a simple annotation test
result <- runCASSIA(
  marker_list = markers,
  tissue = "PBMC",
  species = "human"
)

print(result)
```

If these commands execute without errors, your CASSIA installation is working correctly. The `check_python_env()` function ensures reticulate can properly interface with the Python backend.

Sources: [CASSIA_R/NAMESPACE](/CASSIA_R/NAMESPACE#L5-L46), [CASSIA_R/README.md](/CASSIA_R/README.md#L32-L45)

### Python Verification

```python
import CASSIA

# Check module availability and import status
print("Available modules:", CASSIA.get_available_modules())
print("Import errors:", CASSIA.get_import_errors())

# Test basic functionality
import pandas as pd

# Load example data
unprocessed_markers = pd.read_csv("CASSIA/data/unprocessed.csv")
print(f"Loaded {len(unprocessed_markers)} markers")

# Run a simple pipeline test
CASSIA.runCASSIA_pipeline(
    output_file_name="TestResults",
    tissue="PBMC",
    species="human",
    marker=unprocessed_markers,
    max_workers=2,
    annotation_model="openai/gpt-4o",
    annotation_provider="openrouter",
    score_threshold=70
)

print("Pipeline test completed successfully!")
```

The `get_available_modules()` and `get_import_errors()` functions help diagnose any missing dependencies or configuration issues.

Sources: [CASSIA_python/CASSIA/__init__.py](/CASSIA_python/CASSIA/__init__.py#L296-L328), [CASSIA_python/README.md](/CASSIA_python/README.md#L33-L51)

## Troubleshooting Common Installation Issues

### R Installation Issues

| Problem | Symptoms | Solution |
|---------|----------|----------|
| **reticulate not found** | `library(CASSIA)` fails with reticulate error | Run `install.packages("reticulate")` and restart R |
| **Python environment not set up** | `setup_cassia_env()` fails | Restart R and run `setup_cassia_env()` again |
| **Conda not found** | Python environment setup fails | Install Miniconda or Anaconda, then retry |
| **API key authentication failed** | API calls return 401 errors | Verify API key is correct and provider matches |

### Python Installation Issues

| Problem | Symptoms | Solution |
|---------|----------|----------|
| **Python version too old** | Installation fails with version requirement error | Upgrade to Python 3.8 or higher |
| **pip not found** | `pip install` command not recognized | Install pip: `python -m ensurepip --upgrade` |
| **Dependency conflicts** | Installation fails with dependency errors | Use virtual environment: `python -m venv cassia_env` |
| **Import errors** | `import CASSIA` fails with module errors | Run `pip install --upgrade CASSIA` to update dependencies |

> [!TIP]
> For persistent issues, use a clean virtual environment for Python or reinstall R packages in a fresh R session. The Test directory includes comprehensive test scripts (`run_all_tests.R`, `run_all_tests.py`) that can help diagnose specific problems.

Sources: [Test/run_test.R](/Test/run_test.R), [Test/run_test.py](/Test/run_test.py)

## Project Structure

Understanding the CASSIA repository structure can help with debugging and extending the framework:

```
CASSIA/
├── CASSIA_R/                    # R package implementation
│   ├── R/                       # R source files
│   ├── man/                     # Documentation
│   └── DESCRIPTION              # Package metadata
├── CASSIA_python/               # Python package implementation
│   ├── CASSIA/                  # Python source modules
│   │   ├── agents/              # Multi-agent system
│   │   ├── core/                # Core functionality
│   │   ├── pipeline/            # Pipeline workflows
│   │   └── reports/             # Report generation
│   └── setup.py                 # Package configuration
├── CASSIA_example/              # Tutorial notebooks and examples
│   ├── CASSIA_python_tutorial.ipynb
│   └── CASSIA_tutorial_final.Rmd
├── Test/                        # Comprehensive test suite
│   ├── 01_single_annotation/
│   └── install_cassia_local.R  # Local installation helper
└── docs/                        # Documentation
    ├── README.md                # Main documentation
    └── README_CN.md             # Chinese documentation
```

Sources: [Repository structure](/docs/README.md#L1-L181)

## Next Steps

After successfully installing CASSIA, you're ready to begin annotating your single-cell data. We recommend following this progression through the documentation:

1. **[Setting Up API Keys and Providers](4-setting-up-api-keys-and-providers)** - Detailed guide on configuring your preferred LLM providers and optimizing for cost and performance

2. **[Quick Start](2-quick-start)** - Jump straight into running your first annotation with minimal setup

3. **[Configuring Python Environment with Reticulate](5-configuring-python-environment-with-reticulate)** - For R users needing advanced Python environment configuration

4. **[Multi-Agent System Architecture](6-multi-agent-system-architecture)** - Understand how CASSIA's multi-agent framework works under the hood

5. **[runCASSIA_pipeline: End-to-End Automated Workflow](11-runcassia_pipeline-end-to-end-automated-workflow)** - Learn about the comprehensive pipeline for production use

For complete documentation including vignettes and API references, visit the official documentation site: https://docs.cassia.bio
