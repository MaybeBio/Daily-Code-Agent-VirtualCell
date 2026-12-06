# Configuration and Infrastructure

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [.pre-commit-config.yaml](.pre-commit-config.yaml)
- [.readthedocs.yaml](.readthedocs.yaml)

</details>



## Purpose and Scope

This document covers the configuration files and infrastructure setup for the AlphaApollo project. It details three main areas: development environment configuration via `.gitignore`, automated code quality enforcement through pre-commit hooks, and documentation build automation using Read the Docs. These configuration files ensure consistent development practices, manage artifacts, and enable automated documentation generation.

For information about workflow-specific configurations (e.g., hyperparameters, model paths), see the Workflows section ([#3](#3)). For runtime environment setup and environment managers, see Environment System ([#5](#5)).

---

## Infrastructure Overview

The AlphaApollo project uses three core configuration files to manage the development and deployment infrastructure:

### Infrastructure File Mapping

```mermaid
graph TB
    subgraph "Development Workspace"
        DEV["Developer Machine"]
        GIT["Git Repository"]
    end
    
    subgraph "Configuration Files"
        GITIGNORE[".gitignore"]
        PRECOMMIT[".pre-commit-config.yaml"]
        RTD[".readthedocs.yaml"]
    end
    
    subgraph "Managed Artifacts"
        MODELS["Model Checkpoints<br/>*.pt, *.ckpt, checkpoints/"]
        DATA["Data Files<br/>*.parquet, dataset/, data/"]
        OUTPUTS["Training Outputs<br/>results/, outputs/, logs/"]
        BUILD["Build Artifacts<br/>dist/, build/, *.egg-info/"]
    end
    
    subgraph "Quality Control"
        RUFF["ruff linter/formatter"]
        HOOKS["Pre-commit Hooks"]
    end
    
    subgraph "Documentation System"
        SPHINX["Sphinx Builder"]
        PYTHON311["Python 3.11"]
        RUST170["Rust 1.70"]
        DOCS_OUT["Built Documentation"]
    end
    
    DEV -->|commits code| GIT
    GIT -->|triggers| HOOKS
    
    GITIGNORE -->|excludes| MODELS
    GITIGNORE -->|excludes| DATA
    GITIGNORE -->|excludes| OUTPUTS
    GITIGNORE -->|excludes| BUILD
    
    PRECOMMIT -->|configures| HOOKS
    HOOKS -->|runs| RUFF
    RUFF -->|checks/formats| GIT
    
    RTD -->|specifies| SPHINX
    RTD -->|requires| PYTHON311
    RTD -->|requires| RUST170
    SPHINX -->|builds| DOCS_OUT
```

**Sources:** [.gitignore](), [.pre-commit-config.yaml](), [.readthedocs.yaml]()

---

## Development Environment Configuration

The [.gitignore]() file manages which files and directories are excluded from version control. This is critical for ML workflows that generate large model checkpoints, datasets, and training artifacts.

### Gitignore Categories

The configuration is organized into several categories:

| Category | Patterns | Purpose |
|----------|----------|---------|
| **ML Artifacts** | `results/*`, `**/*.pt`, `**/checkpoints`, `**/*.ckpt`, `**/*.tar.gz` | Model checkpoints and training results |
| **Data Files** | `dataset/*`, `*.parquet`, `data/`, `rollout_data` | Training datasets and generated data |
| **Training Outputs** | `**/outputs`, `**/wandb`, `logs`, `log`, `*.out` | Experiment logs, W&B artifacts, output files |
| **Build Artifacts** | `build/`, `dist/`, `*.egg-info/`, `__pycache__/`, `*.pyc` | Python package build outputs |
| **Documentation** | `**/_build/`, `docs/_build/` | Sphinx build directory |
| **Development Tools** | `.vscode`, `.idea/`, `.claude`, `.ipynb_checkpoints` | IDE and tool-specific files |
| **Environment** | `venv/`, `.venv/`, `ENV/`, `.env` | Virtual environments and secrets |
| **Temporary Files** | `tmp/`, `.tmp`, `*.swp`, `.cache` | Temporary and cache files |

### ML Workflow-Specific Patterns

```mermaid
graph LR
    subgraph "Training Workflow"
        TRAIN["Training Process"]
        TRAIN_OUT["Generates Artifacts"]
    end
    
    subgraph "Ignored Training Artifacts"
        CKPT["checkpoints/<br/>*.pt<br/>*.ckpt"]
        RESULTS["results/<br/>outputs/"]
        WANDB["wandb/"]
        LOGS["logs/<br/>log/<br/>*.out"]
    end
    
    subgraph "Ignored Data"
        DATASET["dataset/<br/>*.parquet"]
        DATA["data/<br/>rollout_data"]
    end
    
    subgraph "Version Control"
        GIT[".git"]
        GITIGNORE[".gitignore"]
    end
    
    TRAIN -->|saves| TRAIN_OUT
    TRAIN_OUT -->|creates| CKPT
    TRAIN_OUT -->|creates| RESULTS
    TRAIN_OUT -->|creates| WANDB
    TRAIN_OUT -->|creates| LOGS
    TRAIN_OUT -->|writes| DATA
    
    GITIGNORE -->|excludes| CKPT
    GITIGNORE -->|excludes| RESULTS
    GITIGNORE -->|excludes| WANDB
    GITIGNORE -->|excludes| LOGS
    GITIGNORE -->|excludes| DATASET
    GITIGNORE -->|excludes| DATA
    
    GIT -.->|configured by| GITIGNORE
```

**Key Patterns Explained:**

- **`results/*` and `**/outputs`** [.gitignore:1,7](): Exclude all training results and output directories regardless of location
- **`**/*.pt` and `**/*.ckpt`** [.gitignore:2,6](): Exclude PyTorch checkpoint files that can be gigabytes in size
- **`**/checkpoints`** [.gitignore:3](): Exclude checkpoint directories commonly used by training frameworks
- **`**/wandb`** [.gitignore:10](): Exclude Weights & Biases experiment tracking artifacts
- **`dataset/*` and `data/`** [.gitignore:16,131](): Exclude dataset directories that contain training data
- **`*.parquet`** [.gitignore:119](): Exclude Parquet data files used for large datasets
- **`rollout_data` and `ckpts`** [.gitignore:139-140](): Exclude RL rollout data and checkpoint directories

**Sources:** [.gitignore:1-145]()

---

## Code Quality Infrastructure

The [.pre-commit-config.yaml]() file configures automated code quality checks that run before each commit. This ensures consistent code style and catches common issues early.

### Pre-commit Hook Configuration

```mermaid
graph TB
    subgraph "Developer Workflow"
        DEV["Developer<br/>git commit"]
        STAGE["Staged Changes"]
    end
    
    subgraph "Pre-commit Framework"
        TRIGGER["Pre-commit Hook"]
        CONFIG[".pre-commit-config.yaml"]
    end
    
    subgraph "Ruff Hook Execution"
        RUFF_LINT["ruff linter<br/>--fix<br/>--show-fixes<br/>--output-format=full"]
        RUFF_FMT["ruff-format<br/>code formatter"]
    end
    
    subgraph "Exclusions"
        EXCLUDE["*.ipynb files<br/>excluded from linting"]
    end
    
    subgraph "Outcomes"
        PASS["All Checks Pass"]
        FAIL["Checks Fail/<br/>Auto-fix Applied"]
        COMMIT["Commit Proceeds"]
        ABORT["Commit Aborted"]
    end
    
    DEV -->|triggers| TRIGGER
    TRIGGER -->|reads| CONFIG
    CONFIG -->|configures| RUFF_LINT
    CONFIG -->|configures| RUFF_FMT
    CONFIG -->|specifies| EXCLUDE
    
    STAGE -->|checked by| RUFF_LINT
    STAGE -->|formatted by| RUFF_FMT
    
    RUFF_LINT -->|success| PASS
    RUFF_LINT -->|issues found| FAIL
    RUFF_FMT -->|success| PASS
    RUFF_FMT -->|changes made| FAIL
    
    PASS --> COMMIT
    FAIL --> ABORT
```

### Ruff Configuration Details

The configuration uses the Ruff pre-commit hooks with the following settings:

**Repository Configuration:**
```yaml
repo: https://github.com/astral-sh/ruff-pre-commit
rev: "v0.11.4"
```
[.pre-commit-config.yaml:2-3]()

**Ruff Linter Hook:**
- **Hook ID:** `ruff`
- **Arguments:**
  - `--fix`: Automatically fix violations where possible
  - `--show-fixes`: Display what fixes were applied
  - `--output-format=full`: Detailed output format
- **Exclusions:** `^.*\.(ipynb)$` - Jupyter notebooks are excluded from linting
[.pre-commit-config.yaml:5-7]()

**Ruff Formatter Hook:**
- **Hook ID:** `ruff-format`
- Formats code according to Ruff's style guidelines
- No exclusions (formats all Python files including notebooks)
[.pre-commit-config.yaml:8]()

### Hook Execution Flow

| Stage | Action | Files Affected |
|-------|--------|----------------|
| 1. Pre-commit Trigger | Git detects commit attempt | All staged `.py` files |
| 2. Ruff Lint | Check code quality, apply auto-fixes | All `.py` files except `.ipynb` |
| 3. Ruff Format | Apply formatting rules | All staged Python files |
| 4. Outcome | Commit proceeds if all hooks pass | - |

**Sources:** [.pre-commit-config.yaml:1-9]()

---

## Documentation Build System

The [.readthedocs.yaml]() file configures automated documentation builds on Read the Docs. This enables continuous documentation deployment whenever code is pushed.

### Read the Docs Build Configuration

```mermaid
graph TB
    subgraph "Read the Docs Platform"
        RTD_TRIGGER["Git Push Trigger"]
        BUILD_ENV["Build Environment<br/>ubuntu-22.04"]
    end
    
    subgraph "Build Tools"
        PYTHON["Python 3.11"]
        RUST["Rust 1.70"]
    end
    
    subgraph "Sphinx Configuration"
        SPHINX_CONF["docs/conf.py<br/>Sphinx configuration"]
        SPHINX_BUILD["Sphinx Builder"]
    end
    
    subgraph "Python Dependencies"
        DOCS_REQS["docs/requirements-docs.txt"]
        PKG_INSTALL["pip install .<br/>Package installation"]
    end
    
    subgraph "Build Output"
        HTML_DOCS["HTML Documentation"]
        PUBLISH["Published Site"]
    end
    
    RTD_TRIGGER -->|creates| BUILD_ENV
    BUILD_ENV -->|provides| PYTHON
    BUILD_ENV -->|provides| RUST
    
    PYTHON -->|installs from| DOCS_REQS
    PYTHON -->|installs| PKG_INSTALL
    
    SPHINX_CONF -->|configures| SPHINX_BUILD
    PYTHON -->|runs| SPHINX_BUILD
    
    SPHINX_BUILD -->|generates| HTML_DOCS
    HTML_DOCS -->|deployed as| PUBLISH
```

### Configuration Breakdown

**Version and Build Environment:**

```yaml
version: 2

build:
  os: ubuntu-22.04
  tools:
    python: "3.11"
    rust: "1.70"
```
[.readthedocs.yaml:4-10]()

| Setting | Value | Purpose |
|---------|-------|---------|
| `version` | `2` | Read the Docs config format version |
| `build.os` | `ubuntu-22.04` | Ubuntu 22.04 LTS base image |
| `build.tools.python` | `"3.11"` | Python 3.11 interpreter |
| `build.tools.rust` | `"1.70"` | Rust 1.70 toolchain (required for some dependencies) |

**Sphinx Configuration:**

```yaml
sphinx:
  configuration: docs/conf.py
```
[.readthedocs.yaml:12-13]()

Specifies that Sphinx should use `docs/conf.py` as the configuration file. This file contains Sphinx-specific settings like theme, extensions, and build options.

**Python Installation Steps:**

```yaml
python:
  install:
    - requirements: docs/requirements-docs.txt
    - method: pip
      path: .
```
[.readthedocs.yaml:15-20]()

The build process installs dependencies in two steps:

1. **Documentation Requirements:** Installs packages from `docs/requirements-docs.txt` (e.g., Sphinx, theme packages, extensions)
2. **Package Installation:** Installs the AlphaApollo package itself using `pip install .` from the repository root

### Build Tool Requirements

The documentation build requires both Python and Rust:

**Python 3.11 Requirements:**
- Sphinx documentation generator
- Documentation theme packages
- Sphinx extensions
- AlphaApollo package dependencies

**Rust 1.70 Requirements:**
- Some Python packages (like `tokenizers` or `pydantic`) may have Rust-based components
- Required for building native extensions during documentation build
- Ensures compatibility with packages that have Rust dependencies

**Sources:** [.readthedocs.yaml:1-20]()

---

## Configuration File Summary

### Complete Infrastructure Stack

```mermaid
graph LR
    subgraph "Configuration Files"
        GI[".gitignore"]
        PC[".pre-commit-config.yaml"]
        RTD[".readthedocs.yaml"]
    end
    
    subgraph "Managed Aspects"
        VC["Version Control<br/>Exclusions"]
        CQ["Code Quality<br/>Enforcement"]
        DOC["Documentation<br/>Build"]
    end
    
    subgraph "Tools and Services"
        GIT_SVC["Git"]
        RUFF_TOOL["Ruff v0.11.4"]
        RTD_SVC["Read the Docs"]
    end
    
    subgraph "Outcomes"
        CLEAN["Clean Repository"]
        QUALITY["Consistent Code"]
        DOCS_PUB["Published Docs"]
    end
    
    GI -->|controls| VC
    PC -->|controls| CQ
    RTD -->|controls| DOC
    
    VC -->|integrates with| GIT_SVC
    CQ -->|uses| RUFF_TOOL
    DOC -->|deploys to| RTD_SVC
    
    GIT_SVC -->|produces| CLEAN
    RUFF_TOOL -->|produces| QUALITY
    RTD_SVC -->|produces| DOCS_PUB
```

### Key Configuration Mapping

| File | Primary Purpose | Key Technologies | Configured Elements |
|------|----------------|------------------|---------------------|
| `.gitignore` | Artifact management | Git | Model checkpoints, datasets, logs, build outputs |
| `.pre-commit-config.yaml` | Code quality | Ruff v0.11.4 | Linting, formatting, pre-commit hooks |
| `.readthedocs.yaml` | Documentation | Sphinx, Python 3.11, Rust 1.70 | Doc builds, dependencies, publishing |

**Sources:** [.gitignore](), [.pre-commit-config.yaml](), [.readthedocs.yaml]()

---

## Related Configuration

While this page covers infrastructure configuration files, other configuration aspects are documented elsewhere:

- **Workflow Parameters:** See Test Workflow ([#3.1](#3.1)), SFT Workflow ([#3.2](#3.2)), RL Workflow ([#3.3](#3.3)), and Evo Workflow ([#3.4](#3.4)) for workflow-specific configuration
- **Environment Setup:** See Environment Factory ([#5.2](#5.2)) for environment configuration parameters
- **Tool Configuration:** See Tool Groups ([#6.1](#6.1)) for tool-specific settings
- **Memory Configuration:** See Memory Systems ([#6.2](#6.2)) for memory type selection and parameters

---