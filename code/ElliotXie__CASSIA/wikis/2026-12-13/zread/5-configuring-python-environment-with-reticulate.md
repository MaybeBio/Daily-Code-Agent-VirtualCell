

This page guides you through setting up and configuring the Python environment for CASSIA using the reticulate package. CASSIA bridges R and Python, leveraging large language models for single-cell RNA-seq annotation through an automated Python environment setup process. The configuration is designed to work seamlessly whether you use virtualenv or conda, with automatic fallback mechanisms to ensure robust installation across different operating systems.

![CASSIA Logo](https://github.com/ElliotXie/CASSIA/blob/main/docs/finallogo4all.png?raw=true)

Sources: [CASSIA_R/DESCRIPTION](CASSIA_R/DESCRIPTION#L1-L30)

## Architecture Overview

CASSIA's R package acts as a wrapper around a Python backend, using reticulate to create an interoperable interface. The architecture consists of three main components: the R package that provides familiar R functions, reticulate as the interoperability layer, and the Python package containing the actual annotation engine. When you load the CASSIA R package, it automatically performs pre-flight checks, sets up or activates a Python environment, and imports the Python module for seamless cross-language function calls.

```mermaid
graph TB
    subgraph "R Environment"
        A[R User Code] -->|calls R functions| B[CASSIA R Package]
        B -->|uses| C[reticulate]
    end
    
    subgraph "Python Environment"
        C -->|bridges to| D[Python Virtual Environment]
        D -->|contains| E[CASSIA Python Package]
        E -->|includes| F[LLM APIs<br/>OpenAI/Anthropic/OpenRouter]
        E -->|includes| G[Data Processing<br/>pandas/numpy]
        E -->|includes| H[Visualization<br/>matplotlib/seaborn]
    end
    
    B -->|automatic setup| D
    B -->|environment detection| I[virtualenv or conda]
    
    style B fill:#e1f5ff
    style E fill:#fff4e1
    style D fill:#ffe1e1
```

The system automatically detects your Python installation, validates version compatibility (requires Python 3.8+), and attempts to create or activate an isolated environment with all required dependencies. This isolation ensures that CASSIA's dependencies don't conflict with other Python projects on your system.

Sources: [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L1-L50), [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L400-L450)

## Automatic Environment Setup

When you first load CASSIA, it performs a comprehensive setup process automatically. The `.onLoad` function executes three critical steps: verifying Python availability and compatibility, setting up or activating the Python environment, and importing the CASSIA Python module. This process occurs transparently, but understanding its mechanics helps with troubleshooting.

The setup follows a strategic order of operations:

```mermaid
flowchart LR
    A[Load library CASSIA] --> B{Python Available?}
    B -->|No| C[Show Python Not Found Error]
    B -->|Yes| D{Python >= 3.8?}
    D -->|No| E[Show Version Error]
    D -->|Yes| F{Environment Exists?}
    F -->|Yes| G[Activate Existing Environment]
    F -->|No| H{Env Manager Available?}
    H -->|No| I[Show No Manager Error]
    H -->|Yes| J[Create New Environment]
    J --> K[Install Dependencies]
    G --> L[Import Python Module]
    K --> L
    L --> M[Load Complete]
    
    style C fill:#ffcccc
    style E fill:#ffcccc
    style I fill:#ffcccc
    style M fill:#ccffcc
```

CASSIA is configured by default to use a conda environment named "cassia_env" as specified in the package DESCRIPTION file. However, the system is flexible and can work with virtualenv as well. The setup function tries virtualenv first (simpler and more reliable for most users), then falls back to conda if virtualenv fails.

Sources: [CASSIA_R/DESCRIPTION](CASSIA_R/DESCRIPTION#L28-L30), [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L363-L450)

## Manual Setup with `setup_cassia_env()`

For manual control over environment setup or troubleshooting failed automatic setup, CASSIA provides the `setup_cassia_env()` function. This function gives you fine-grained control over the environment name, Python version, packages to install, and the method to use (virtualenv, conda, or auto-detection).

```r
# Basic usage - auto-detect everything
setup_cassia_env()

# Specify environment name
setup_cassia_env(conda_env = "my_cassia_env")

# Force specific method
setup_cassia_env(method = "virtualenv")  # or "conda"

# Specify Python version (3.8 minimum required)
setup_cassia_env(python_version = "3.10")
```

The function accepts several parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `conda_env` | character | `"cassia_env"` | Name of the environment to use/create. Despite the parameter name, works with both conda and virtualenv |
| `python_version` | character | `NULL` (auto-detect) | Python version to use. Auto-detects installed version >= 3.8, falls back to "3.8" |
| `pip_packages` | character vector | Pre-configured list | Python packages to install via pip. Includes openai, pandas, numpy, requests, anthropic, matplotlib, seaborn, mygene |
| `method` | character | `"auto"` | Environment creation method: "auto" (try virtualenv first), "virtualenv", or "conda" |

The setup process installs these essential Python packages: `openai>=1.0.0`, `pandas>=1.3.0`, `numpy>=1.21.0`, `anthropic>=0.3.0`, `requests>=2.25.0`, `matplotlib>=3.3.0`, `seaborn>=0.11.0`, and `mygene>=3.2.0`. These dependencies enable LLM API communication, data manipulation, visualization, and gene ID conversion capabilities.

Sources: [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L1001-L1080), [CASSIA_python/setup.py](CASSIA_python/setup.py#L14-L23)

## Platform-Specific Python Installation

Before CASSIA can set up its Python environment, you must have Python 3.8 or higher installed on your system. The installation process varies by operating system, and CASSIA provides detailed, platform-specific error messages to guide you through troubleshooting.

### Windows

On Windows, the most common issue is Python not being added to the system PATH during installation. When installing Python from python.org, **you must check the "Add Python to PATH" box** at the bottom of the installer window. This step is critical and cannot be skipped.

```mermaid
flowchart TD
    A[Install Python 3.10+] --> B{Add to PATH checked?}
    B -->|No| C[Reinstall with PATH checked]
    B -->|Yes| D[Restart RStudio]
    D --> E[library CASSIA]
    E --> F[setup_cassia_env]
    
    style C fill:#ffcccc
    style F fill:#ccffcc
```

After installation, verify Python is accessible by opening a Command Prompt and running `python --version`. The output should show Python 3.8 or higher. If not, you may need to add Python to your PATH manually or reinstall with the correct option selected.

Sources: [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L200-L230)

### macOS

On macOS, you have two primary options: using Homebrew (recommended for easier management) or downloading the official installer from python.org. Homebrew installation is typically cleaner and easier to update.

```bash
# Using Homebrew (recommended)
brew install python@3.10

# Or download from https://www.python.org/downloads/
```

After installation, verify with `python3 --version` in Terminal. On macOS, `python` and `python3` may point to different versions, so CASSIA includes logic to detect both and choose the best available version that meets requirements.

Sources: [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L230-L250)

### Linux

On Linux distributions, Python is often pre-installed, but the version may be too old (Python 3.6 or 3.7 on some distributions). You'll need to install a newer version or use pyenv to manage multiple Python versions.

```bash
# Ubuntu/Debian
sudo apt update
sudo apt install python3 python3-pip python3-venv

# CentOS/RHEL
sudo yum install python3 python3-pip
```

The `python3-venv` package is particularly important as it provides the `venv` module needed to create virtual environments, which CASSIA uses by default.

Sources: [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L250-L280)

## Virtual Environment Managers

CASSIA supports two environment management systems: virtualenv and conda. The choice between them depends on your workflow and existing setup.

### Virtualenv (Recommended)

Virtualenv is lightweight, comes with Python 3.3+, and creates isolated environments using your system Python. It's generally faster and simpler for CASSIA's needs. When you run `setup_cassia_env(method = "virtualenv")`, it creates a virtual environment in `~/.virtualenvs/cassia_env` and installs all required packages.

> [!TIP]
> Virtualenv is preferred for CASSIA because it's simpler, has fewer dependencies, and doesn't require a separate conda installation. It uses your system Python directly, which reduces complexity and potential version conflicts.

### Conda

Conda is a more comprehensive package and environment manager that can handle non-Python dependencies as well. If you already use Anaconda or Miniconda for other projects, CASSIA can integrate seamlessly with your existing conda setup.

```r
# Use existing conda environment
setup_cassia_env(method = "conda", conda_env = "my_existing_env")

# Create new conda environment
setup_cassia_env(method = "conda", conda_env = "cassia_env")
```

Conda environments are typically stored in your conda installation directory and can be listed with `conda env list` in the terminal.

Sources: [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L850-L900), [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L900-L950)

## Environment Detection and Activation

CASSIA includes sophisticated environment detection logic that checks whether an environment exists in either virtualenv or conda before attempting to create it. This prevents unnecessary recreation of existing environments and allows you to switch between environment types seamlessly.

The `.check_env_exists()` function queries both virtualenv and conda:

```r
# Internal logic (simplified)
check_virtualenvs <- reticulate::virtualenv_list()
check_condas <- reticulate::conda_list()$name

env_exists <- list(
  virtualenv = "cassia_env" %in% check_virtualenvs,
  conda = "cassia_env" %in% check_condas
)
```

If an environment exists in either system, CASSIA activates it automatically. If neither exists, it attempts to create one using the specified method (virtualenv first in auto mode, then conda fallback).

The activation process also sets R options to track which environment method is being used:

```r
options(CASSIA.env_name = "cassia_env")
options(CASSIA.env_method = "virtualenv")  # or "conda"
```

These options are used for diagnostics and to maintain backward compatibility with code that expects the older `CASSIA.conda_env` option.

Sources: [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L950-L980), [CASSIA_R/R/utils.R](CASSIA_R/R/utils.R#L115-L150)

## Troubleshooting Common Issues

CASSIA includes comprehensive error handling with platform-specific diagnostic messages. Here are common issues and their solutions:

### Python Not Found

**Symptom**: Error message stating "Python is not installed or not found in your system PATH"

**Cause**: Python is not installed or not accessible from R

**Solution**: Install Python 3.8+ and ensure it's in your PATH

| Platform | Solution |
|----------|----------|
| Windows | Download from python.org, **check "Add to PATH"**, restart RStudio |
| macOS | Run `brew install python@3.10` or download installer |
| Linux | Run `sudo apt install python3 python3-pip python3-venv` |

### Python Version Too Old

**Symptom**: Error stating "Your Python version is not compatible with CASSIA" with current version shown

**Cause**: System Python is older than 3.8

**Solution**: Install a newer Python version. On Windows, uninstall old version first. On Linux, use pyenv or install from a PPA. On macOS, use Homebrew.

### Environment Manager Not Available

**Symptom**: Error "Cannot create Python environment (no virtualenv or conda found)"

**Cause**: Neither python3-venv nor conda is installed

**Solution**: Install one of them:

```bash
# Install python3-venv (recommended)
sudo apt install python3-venv  # Linux
pip3 install virtualenv        # macOS/Windows

# Or install conda
# Download Miniconda from https://docs.conda.io/en/latest/miniconda.html
```

### Package Installation Failed

**Symptom**: Error "Failed to install required Python packages"

**Cause**: Network issues, firewall, or proxy configuration

**Solution**: Check internet connection, configure proxy if needed:

```r
# Configure proxy in R if behind corporate firewall
Sys.setenv(http_proxy = "http://your-proxy:port")
Sys.setenv(https_proxy = "http://your-proxy:port")

# Then retry setup
setup_cassia_env()
```

> [!TIP]
> If automated setup fails repeatedly, you can create the environment manually and then just point CASSIA to it. For example: `python3 -m venv ~/.virtualenvs/cassia_env` followed by `~/.virtualenvs/cassia_env/bin/pip install openai pandas numpy`

Sources: [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L50-L200), [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L800-L850)

## Verifying Your Setup

After setting up the environment, verify everything is working correctly using the built-in diagnostic functions:

```r
# Check if Python environment is properly configured
check_python_env()
# Returns: TRUE if everything is set up correctly

# Validate API keys (optional, requires API keys to be set)
validate_api_keys(provider = "openai")
# Returns: TRUE if key is valid, FALSE otherwise

# Test by loading a simple example
library(CASSIA)
markers <- loadExampleMarkers()
head(markers)
```

If `check_python_env()` returns `TRUE`, your environment is ready. If it returns `FALSE` with a warning, review the error message and follow the platform-specific troubleshooting steps above.

You can also inspect the environment settings:

```r
# See which environment is being used
getOption("CASSIA.env_name")      # Environment name
getOption("CASSIA.env_method")     # "virtualenv" or "conda"

# Check reticulate's Python configuration
reticulate::py_config()
```

Sources: [CASSIA_R/R/utils.R](CASSIA_R/R/utils.R#L100-L120), [CASSIA_R/R/utils.R](CASSIA_R/R/utils.R#L1-L60)

## Complete Setup Workflow

Here's the complete workflow from installation to verification:

```mermaid
flowchart LR
    A[Install CASSIA R Package] --> B[library CASSIA]
    B --> C{Setup Successful?}
    C -->|Yes| D[Set API Keys]
    C -->|No| E[Run setup_cassia_env]
    E --> F{Setup Now Successful?}
    F -->|Yes| D
    F -->|No| G[Check Python Installation]
    G --> H[Install/Update Python]
    H --> I[Restart RStudio]
    I --> E
    D --> J[validate_api_keys]
    J --> K[Ready to Annotate]
    
    style C fill:#e1f5ff
    style F fill:#e1f5ff
    style K fill:#ccffcc
    style G fill:#ffe1e1
```

Example complete setup session:

```r
# Step 1: Install CASSIA
devtools::install_github("ElliotXie/CASSIA", subdir = "CASSIA_R")

# Step 2: Load package (triggers automatic setup)
library(CASSIA)

# Step 3: If automatic setup failed, run manual setup
setup_cassia_env()

# Step 4: Set your API key
setLLMApiKey("your-api-key", provider = "anthropic", persist = TRUE)

# Step 5: Verify setup
check_python_env()
validate_api_keys("anthropic")

# Step 6: Load example data and test
markers <- loadExampleMarkers()
results <- runCASSIA_batch(marker = markers, 
                          tissue = "PBMC", 
                          species = "human",
                          max_workers = 4)
```

Sources: [CASSIA_example/CASSIA_tutorial_final.Rmd](CASSIA_example/CASSIA_tutorial_final.Rmd#L20-L50), [CASSIA_R/README.md](CASSIA_R/README.md#L1-L30)

## Advanced Configuration Options

For advanced users who need specific configurations, CASSIA provides several options:

### Custom Environment Name

If you have multiple projects or want to keep environments separate:

```r
setup_cassia_env(conda_env = "cassia_project_1")
```

Then in future sessions, specify the environment:

```r
set_python_env("cassia_project_1")
```

### Specifying Python Version

If you need a specific Python version (e.g., for compatibility with other packages):

```r
setup_cassia_env(python_version = "3.10")
setup_cassia_env(python_version = "3.11")
```

### Custom Package Installation

If you need additional packages not included by default, install them in the CASSIA environment after setup:

```r
# First activate the environment in R
setup_cassia_env()

# Then use reticulate to install additional packages
reticulate::py_install("scipy", pip = TRUE)
reticulate::py_install("scanpy", pip = TRUE)
```

### Switching Between Environments

If you have multiple CASSIA environments:

```r
# Check available environments
reticulate::virtualenv_list()
reticulate::conda_list()$name

# Switch to specific environment
set_python_env("cassia_env_v2")
```

Sources: [CASSIA_R/R/annotator.R](CASSIA_R/R/annotator.R#L1050-L1100), [CASSIA_R/R/utils.R](CASSIA_R/R/utils.R#L115-L150)

## Integration with Existing Python Setups

If you already have a Python environment with required packages, you can configure CASSIA to use it instead of creating a new one:

```r
# Option 1: Set environment name that already exists
setup_cassia_env(conda_env = "my_existing_env")

# Option 2: Use reticulate directly to point to existing environment
reticulate::use_virtualenv("my_existing_env", required = TRUE)
reticulate::use_condaenv("my_existing_env", required = TRUE)

# Option 3: Use a specific Python interpreter
reticulate::use_python("/path/to/python", required = TRUE)
```

Make sure your existing environment has the required packages: openai, pandas, numpy, requests, anthropic, matplotlib, seaborn, and mygene.

Sources: [CASSIA_R/R/utils.R](CASSIA_R/R/utils.R#L115-L150)

## Next Steps

After successfully configuring your Python environment with reticulate, you're ready to:

1. **Configure API Keys**: Learn how to set up and manage API keys for different LLM providers in [Setting Up API Keys and Providers](4-setting-up-api-keys-and-providers)

2. **Start Annotating**: Begin using CASSIA's annotation functions with [Quick Start](2-quick-start)

3. **Explore Architecture**: Understand the multi-agent system architecture that powers CASSIA in [Multi-Agent System Architecture](6-multi-agent-system-architecture)

4. **Advanced Features**: Dive into quality scoring, uncertainty quantification, and annotation boosting in the [Deep Dive](6-multi-agent-system-architecture) section
