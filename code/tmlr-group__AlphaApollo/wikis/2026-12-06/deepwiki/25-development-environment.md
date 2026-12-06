# Development Environment

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)

</details>



## Purpose and Scope

This document explains the development environment setup for AlphaApollo, focusing on file management patterns, artifact handling for machine learning workflows, and environment isolation strategies. It covers the `.gitignore` configuration that defines which files and directories are tracked versus excluded from version control, as well as the implications for Python environment setup and ML workflow artifact management.

For information about code quality tooling (linters, formatters), see [Code Quality Tools](#8.2). For documentation build configuration, see [Documentation Build](#8.3).

## Overview

AlphaApollo is a machine learning framework that executes multiple compute-intensive workflows (test, sft, rl, evo) generating substantial artifacts including model checkpoints, training outputs, evaluation results, and dataset files. The development environment is configured to:

1. **Exclude large ML artifacts** from version control while preserving reproducibility through configuration
2. **Isolate Python environments** to avoid dependency conflicts
3. **Manage temporary files** from distributed training, logging, and experimentation
4. **Maintain clean repository state** across different development platforms and IDEs

## Git Ignore Patterns

The `.gitignore` configuration [.gitignore:1-145]() defines exclusion patterns organized by artifact type and purpose.

### ML Workflow Artifacts

The following diagram maps ML workflow stages to their corresponding ignored artifacts:

**Diagram: ML Workflow Artifact Management**

```mermaid
graph TB
    subgraph "Workflow Stages"
        TRAIN["Training<br/>(sft, rl workflows)"]
        EVAL["Evaluation<br/>(test workflow)"]
        EVO["Evolution<br/>(evo workflow)"]
        DATA["Data Processing"]
    end
    
    subgraph "Ignored Artifacts"
        RESULTS["results/*<br/>results/"]
        CHECKPOINTS["**/checkpoints<br/>*.ckpt<br/>*.pt"]
        OUTPUTS["**/outputs<br/>outputs"]
        LOGS["logs<br/>log<br/>*.log<br/>*.out"]
        WANDB["**/wandb"]
        DATASET["dataset/*<br/>data/<br/>*.parquet"]
        ROLLOUT["rollout_data"]
    end
    
    subgraph "Additional Artifacts"
        CKPTS["ckpts<br/>hf_ckpts"]
        ARCHIVES["*.tar.gz"]
        PORTS["*ports"]
        TMP[".tmp"]
    end
    
    TRAIN -->|"generates"| CHECKPOINTS
    TRAIN -->|"generates"| CKPTS
    TRAIN -->|"writes to"| LOGS
    TRAIN -->|"tracks in"| WANDB
    
    EVAL -->|"writes to"| RESULTS
    EVAL -->|"generates"| OUTPUTS
    EVAL -->|"logs to"| LOGS
    
    EVO -->|"produces"| ROLLOUT
    EVO -->|"saves to"| CHECKPOINTS
    
    DATA -->|"stores in"| DATASET
    DATA -->|"creates"| ARCHIVES
    
    TRAIN -->|"uses temp"| TMP
    EVAL -->|"uses temp"| TMP
```

**Sources:** [.gitignore:1-11](), [.gitignore:122-145]()

The patterns follow a hierarchical strategy:

| Pattern Type | Examples | Purpose |
|--------------|----------|---------|
| Top-level directories | `results/*`, `dataset/*`, `data/` | Exclude entire result/data directories |
| Recursive patterns | `**/checkpoints`, `**/outputs`, `**/wandb` | Exclude specific directories at any nesting level |
| File extensions | `*.pt`, `*.ckpt`, `*.parquet`, `*.tar.gz` | Exclude model files, checkpoints, data archives |
| Specific artifacts | `rollout_data`, `ckpts`, `hf_ckpts` | Exclude workflow-specific outputs |

### Python Environment and Build Artifacts

**Diagram: Python Environment Isolation**

```mermaid
graph LR
    subgraph "Source Code"
        SRC["Python modules<br/>(tracked)"]
    end
    
    subgraph "Build Artifacts (Ignored)"
        PYCACHE["__pycache__/"]
        COMPILED["*.py[cod]<br/>*$py.class<br/>*.so"]
        BUILD["build/<br/>dist/<br/>*.egg-info/"]
    end
    
    subgraph "Virtual Environments (Ignored)"
        VENV["venv/<br/>.venv/<br/>ENV/"]
        PYENV[".python-version"]
        ENV_FILE[".env"]
    end
    
    subgraph "Package Management (Ignored)"
        EGGS[".eggs/<br/>*.egg"]
        LOCK["*.lock"]
        INSTALLED[".installed.cfg"]
    end
    
    subgraph "Testing Artifacts (Ignored)"
        TEST_COV["htmlcov/<br/>.coverage<br/>coverage.xml"]
        TEST_CACHE[".cache<br/>.tox/<br/>.hypothesis/"]
        PYTEST[".pytest_cache"]
    end
    
    SRC -.->|"compiles to"| PYCACHE
    SRC -.->|"builds to"| BUILD
    SRC -.->|"runs in"| VENV
    SRC -.->|"tests with"| TEST_CACHE
    SRC -.->|"measures with"| TEST_COV
```

**Sources:** [.gitignore:13-15](), [.gitignore:22-39](), [.gitignore:51-60](), [.gitignore:95-98](), [.gitignore:116]()

Key environment isolation patterns:

| Category | Patterns | Rationale |
|----------|----------|-----------|
| Bytecode | `__pycache__/`, `*.py[cod]`, `*$py.class` | Platform/version-specific compiled Python |
| C extensions | `*.so` | Compiled native code, platform-specific |
| Virtual environments | `venv/`, `.venv/`, `ENV/` | Per-developer environment isolation |
| Environment config | `.env`, `.python-version` | Local configuration, may contain secrets |
| Package builds | `build/`, `dist/`, `*.egg-info/` | Distribution artifacts, regenerable from source |
| Lock files | `*.lock` | May conflict across different platforms/Python versions |

### Development Tool Artifacts

**Diagram: IDE and Tool Configuration**

```mermaid
graph TB
    subgraph "IDE Configurations (Ignored)"
        VSCODE[".vscode"]
        IDEA[".idea/"]
        SPYDER[".spyderproject"]
        ROPE[".ropeproject"]
    end
    
    subgraph "Version Control Internals (Ignored)"
        GITHUB[".github"]
        CLAUDE[".claude"]
    end
    
    subgraph "System Files (Ignored)"
        MAC[".DS_Store"]
        VIM["*.swp"]
        IPYNB[".ipynb_checkpoints"]
    end
    
    subgraph "Build Documentation (Ignored)"
        SPHINX["docs/_build/<br/>**/_build/"]
    end
    
    subgraph "Temporary Files (Ignored)"
        TMP["tmp/<br/>.tmp"]
        SCRATCH["**/playground"]
        NOHUP["*.out"]
        WGET["**/wget-log"]
        BKPS["bkps"]
    end
    
    DEV["Developer Workspace"] -->|"configures"| VSCODE
    DEV -->|"configures"| IDEA
    DEV -->|"creates"| MAC
    DEV -->|"creates"| VIM
    DEV -->|"experiments in"| SCRATCH
    DEV -->|"stores temp in"| TMP
```

**Sources:** [.gitignore:106-110](), [.gitignore:113-114](), [.gitignore:84](), [.gitignore:9](), [.gitignore:36](), [.gitignore:135-138]()

These patterns ensure that:
- **IDE-specific files** don't pollute the repository or cause conflicts between developers using different tools
- **Platform-specific files** (macOS `.DS_Store`, Vim swap files) remain local
- **Experimentation directories** (`playground/`) allow developers to test without affecting the tracked codebase
- **Documentation builds** are regenerated rather than versioned

### Specific Project Exclusions

The following patterns are specific to AlphaApollo's use cases:

```
# AppWorld-related exclusions
data/                    # General data directory
.tmp                     # Temporary files
*ports                   # Port configuration files

# Model storage
ckpts                    # Checkpoint directory
hf_ckpts                 # HuggingFace checkpoint directory
bkps                     # Backup directory

# Workflow outputs
rollout_data             # RL rollout trajectories
AIME_24_3_models_GLM     # Specific model/experiment directory
```

**Sources:** [.gitignore:131-145]()

## Python Environment Setup

While the `.gitignore` doesn't explicitly specify Python version requirements, the patterns reveal environment requirements:

### Environment Management Strategy

**Recommended Setup:**

```
Repository Root
├── .venv/              # Ignored virtual environment
├── .python-version     # Ignored pyenv configuration
├── .env                # Ignored local secrets/config
├── alphaapollo/        # Tracked source code
└── requirements.txt    # Tracked dependencies
```

The exclusion of `venv/`, `.venv/`, and `ENV/` indicates support for standard Python virtual environment workflows. Developers can use:
- `python -m venv .venv` for built-in virtual environments
- `pyenv` for Python version management (`.python-version` excluded)
- `conda`/`mamba` for conda environments

### Dependency Isolation

The exclusion of `*.lock` files [.gitignore:116]() suggests the project does not commit lock files, potentially to maintain flexibility across different Python versions or platforms. This is common in ML frameworks where:
- CUDA versions vary across development machines
- PyTorch/TensorFlow may have platform-specific builds
- Hardware acceleration libraries differ by system

## Artifact Management Strategies

### Model Checkpoint Management

The project excludes multiple checkpoint-related patterns:

| Pattern | Scope | Typical Size | Management Strategy |
|---------|-------|--------------|---------------------|
| `**/checkpoints` | Any nested checkpoints/ directory | GB-TB | Use external storage (S3, shared filesystem) |
| `*.pt` | PyTorch checkpoint files | 100MB-10GB | Download on-demand from model registry |
| `*.ckpt` | Generic checkpoint files | 100MB-10GB | Store in artifact repository |
| `ckpts`, `hf_ckpts` | Specific checkpoint directories | GB-TB | External model storage |

These patterns indicate that **model weights are never committed to Git**. Instead, the repository tracks:
- Configuration files specifying model architectures
- Training scripts that produce checkpoints
- Paths/URLs to external checkpoint storage

### Training Output Management

Training workflows generate multiple artifact types:

**Diagram: Training Artifact Lifecycle**

```mermaid
graph LR
    subgraph "Workflow Execution"
        SCRIPT["Training Script<br/>(tracked)"]
        CONFIG["Config File<br/>(tracked)"]
    end
    
    subgraph "Runtime Artifacts (Ignored)"
        LOGS["logs/<br/>*.log<br/>*.out"]
        WANDB["**/wandb"]
        OUTPUTS["outputs/<br/>**/outputs"]
        RESULTS["results/"]
    end
    
    subgraph "Persistent Storage"
        REGISTRY["Model Registry<br/>(external)"]
        TRACKING["Experiment Tracking<br/>(WandB/MLflow)"]
        ARCHIVE["Archive Storage<br/>(S3/NFS)"]
    end
    
    SCRIPT -->|"generates"| LOGS
    SCRIPT -->|"tracks to"| WANDB
    SCRIPT -->|"writes to"| OUTPUTS
    SCRIPT -->|"saves to"| RESULTS
    
    CONFIG -.->|"configures"| SCRIPT
    
    WANDB -->|"syncs to"| TRACKING
    OUTPUTS -->|"archived to"| ARCHIVE
    RESULTS -->|"archived to"| ARCHIVE
```

**Sources:** [.gitignore:1](), [.gitignore:7](), [.gitignore:10](), [.gitignore:122-124](), [.gitignore:127-128](), [.gitignore:143]()

The `**/wandb` exclusion indicates integration with Weights & Biases for experiment tracking. Local wandb directories are ignored because:
- They contain cached run data that syncs to wandb.ai
- They can be large (GB) for long training runs
- They're regenerable by downloading from the cloud service

### Dataset Management

Dataset handling follows a similar external storage pattern:

| Pattern | File Types | Exclusion Rationale |
|---------|-----------|---------------------|
| `dataset/*` | All files in top-level dataset/ | Datasets too large for Git |
| `data/` | All files in data/ directory | Data stored in external repositories |
| `*.parquet` | Apache Parquet columnar data | Large binary data files |
| `*.tar.gz` | Compressed archives | Pre-processed dataset bundles |

**Sources:** [.gitignore:16](), [.gitignore:119](), [.gitignore:131](), [.gitignore:8]()

This pattern suggests datasets are:
- Downloaded from external sources (HuggingFace, custom URLs)
- Referenced by path/URL in configuration files
- Cached locally but not versioned

### Distributed Training Considerations

The exclusion of `*ports` [.gitignore:133]() indicates support for distributed training where:
- Multiple processes communicate via network ports
- Port configurations may be dynamically assigned
- Port files track runtime state for process coordination

The `rollout_data` exclusion [.gitignore:139]() specifically relates to RL workflows (see [RL Workflow - Reinforcement Learning](#3.3)) where trajectory data is generated during policy rollouts but excluded from version control due to:
- High volume (thousands of episodes × episode length)
- Use as intermediate training data rather than source artifacts
- Reproducibility via seeded random number generators in configs

## Development Workflow Patterns

Based on the ignore patterns, the recommended development workflow is:

```mermaid
graph TB
    CLONE["git clone repository"]
    SETUP["Setup virtual environment<br/>(venv, conda, pyenv)"]
    INSTALL["Install dependencies<br/>(pip, conda)"]
    DOWNLOAD["Download datasets<br/>(to dataset/ or data/)"]
    EXPERIMENT["Run experiments<br/>(outputs to results/, logs/)"]
    COMMIT["Commit code changes<br/>(configs, scripts)"]
    ARCHIVE["Archive artifacts<br/>(to external storage)"]
    
    CLONE --> SETUP
    SETUP --> INSTALL
    INSTALL --> DOWNLOAD
    DOWNLOAD --> EXPERIMENT
    EXPERIMENT -->|"iterate"| EXPERIMENT
    EXPERIMENT --> COMMIT
    EXPERIMENT --> ARCHIVE
    
    COMMIT -->|"push to Git"| GIT["Git Repository<br/>(code only)"]
    ARCHIVE -->|"upload to"| STORAGE["External Storage<br/>(models, data, results)"]
```

**Sources:** [.gitignore:1-145]()

Key principles:
1. **Code is tracked**, artifacts are not
2. **Configurations define** what artifacts to produce/download
3. **External systems** store large binary artifacts
4. **Local directories** cache artifacts for development
5. **Reproducibility** via versioned configs + deterministic seeds

## Platform-Specific Considerations

The `.gitignore` includes patterns for multiple development platforms:

| Platform | Excluded Files | Purpose |
|----------|---------------|---------|
| macOS | `.DS_Store` [.gitignore:110]() | Finder metadata |
| Vim | `*.swp` [.gitignore:113]() | Swap files |
| Jupyter | `.ipynb_checkpoints` [.gitignore:84]() | Notebook auto-saves |
| VSCode | `.vscode` [.gitignore:107](), [.gitignore:136]() | Editor settings |
| PyCharm/IntelliJ | `.idea/` [.gitignore:18]() | IDE project files |
| Spyder | `.spyderproject` [.gitignore:101]() | IDE project settings |

This multi-platform support allows developers to use their preferred tools without polluting the repository with tool-specific configuration files.

## Summary

The AlphaApollo development environment is configured for machine learning workflows where:

- **Source code** (Python modules, configs) is version controlled
- **ML artifacts** (checkpoints, datasets, results) are stored externally and cached locally
- **Python environments** are isolated per-developer using virtual environments
- **Build artifacts** are regenerated rather than committed
- **IDE configurations** remain local to each developer's workspace

This separation ensures the Git repository remains lightweight, transferable, and focused on reproducible configurations rather than binary artifacts.

**Sources:** [.gitignore:1-145]()

---