# Installation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [.pre-commit-config.yaml](.pre-commit-config.yaml)
- [README.md](README.md)

</details>



This page provides detailed instructions for installing AlphaApollo and setting up the development environment. It covers system requirements, dependency installation, development tools configuration, and verification steps.

For information about running your first AlphaApollo workflow after installation, see [Quick Start Examples](#2.2). For details about specific workflow execution, see [Workflows](#3).

---

## System Requirements

AlphaApollo requires specific system configurations to support its multi-workflow architecture and tool-integrated reasoning capabilities.

### Python Environment

| Component | Requirement | Notes |
|-----------|-------------|-------|
| Python Version | 3.12 | Required for compatibility with core dependencies |
| Package Manager | conda | Recommended for environment isolation |
| Operating System | Linux | Primary development and testing platform |

### Hardware Considerations

AlphaApollo's workflows have varying hardware requirements:

| Workflow | GPU Requirement | Memory | Use Case |
|----------|----------------|--------|----------|
| Test (no-tool) | Optional | 8GB+ RAM | Agentic reasoning evaluation |
| Test (tool-enabled) | Optional | 16GB+ RAM | Tool-integrated reasoning |
| SFT | Required | GPU with 16GB+ VRAM | Supervised fine-tuning |
| RL | Required | GPU with 24GB+ VRAM | Reinforcement learning |
| Evo | Required | Multiple GPUs recommended | Self-evolution with multiple models |

**Sources**: [README.md:19-29](), [README.md:49-122]()

---

## Basic Installation Process

The installation follows a standard sequence: environment creation, repository cloning, and dependency installation via script.

### Installation Workflow Diagram

```mermaid
graph TB
    START["Start Installation"]
    CREATE_ENV["conda create -n alphaapollo python==3.12"]
    ACTIVATE["conda activate alphaapollo"]
    CLONE["git clone repository"]
    CD["cd AlphaApollo"]
    INSTALL_SCRIPT["bash installation.sh"]
    VERIFY["Verify Installation"]
    COMPLETE["Installation Complete"]
    
    START --> CREATE_ENV
    CREATE_ENV --> ACTIVATE
    ACTIVATE --> CLONE
    CLONE --> CD
    CD --> INSTALL_SCRIPT
    INSTALL_SCRIPT --> VERIFY
    VERIFY --> COMPLETE
    
    INSTALL_SCRIPT -.->|"installs"| VERL["verl subsystem"]
    INSTALL_SCRIPT -.->|"installs"| VLLM["vllm"]
    INSTALL_SCRIPT -.->|"installs"| SGLANG["sglang"]
    INSTALL_SCRIPT -.->|"installs"| CORE["alphaapollo.core"]
    INSTALL_SCRIPT -.->|"installs"| ENVS["alphaapollo.environments"]
    INSTALL_SCRIPT -.->|"installs"| TOOLS["alphaapollo.tools"]
```

**Sources**: [README.md:19-29](), [README.md:169]()

### Step-by-Step Installation

Execute the following commands in sequence:

```bash
# Create isolated conda environment with Python 3.12
conda create -n alphaapollo python==3.12 -y

# Activate the environment
conda activate alphaapollo

# Clone the AlphaApollo repository
git clone https://github.com/tmlr-group/AlphaApollo.git

# Navigate to repository root
cd AlphaApollo

# Execute installation script
bash installation.sh
```

The `installation.sh` script handles:
- Installation of core dependencies (`verl`, `vllm`, `sglang`)
- Setup of AlphaApollo packages (`alphaapollo.core`, `alphaapollo.environments`, `alphaapollo.tools`)
- Configuration of module aliasing system for `verl` compatibility
- Installation of data preprocessing utilities

**Sources**: [README.md:21-29]()

---

## Dependency Architecture

AlphaApollo's dependency structure reflects its multi-layered architecture, with core infrastructure supporting multiple workflows.

### Dependency Hierarchy Diagram

```mermaid
graph TB
    subgraph "External Dependencies"
        VERL["verl"]
        VLLM["vllm"]
        SGLANG["sglang"]
    end
    
    subgraph "AlphaApollo Core"
        CORE["alphaapollo.core"]
        CORE_INIT["alphaapollo/core/__init__.py<br/>Module aliasing & patching"]
        GEN["alphaapollo.core.generation"]
    end
    
    subgraph "Environment System"
        ENV_BASE["alphaapollo.core.environments"]
        INFORMAL_TRAIN["alphaapollo.core.environments.informal_math_training"]
        INFORMAL_EVO["alphaapollo.core.environments.informal_math_evolving"]
        MEMORY["alphaapollo.core.environments.memory"]
        PROMPTS["alphaapollo.core.environments.prompts"]
    end
    
    subgraph "Tool System"
        TOOLS["alphaapollo.core.tools"]
        PYTHON_CODE["alphaapollo.core.tools.python_code"]
        RAG["alphaapollo.core.tools.rag"]
    end
    
    subgraph "Workflows"
        TEST["alphaapollo.workflows.test"]
        SFT["alphaapollo.workflows.sft"]
        RL["alphaapollo.workflows.rl"]
        EVO["alphaapollo.workflows.evo"]
    end
    
    VERL --> CORE_INIT
    VLLM --> GEN
    SGLANG --> GEN
    
    CORE_INIT --> CORE
    GEN --> CORE
    
    CORE --> ENV_BASE
    ENV_BASE --> INFORMAL_TRAIN
    ENV_BASE --> INFORMAL_EVO
    ENV_BASE --> MEMORY
    ENV_BASE --> PROMPTS
    
    CORE --> TOOLS
    TOOLS --> PYTHON_CODE
    TOOLS --> RAG
    
    CORE --> TEST
    CORE --> SFT
    CORE --> RL
    CORE --> EVO
    
    ENV_BASE --> TEST
    ENV_BASE --> SFT
    ENV_BASE --> RL
    ENV_BASE --> EVO
    
    TOOLS --> INFORMAL_TRAIN
    TOOLS --> INFORMAL_EVO
```

**Sources**: [README.md:124-166](), [README.md:169]()

### Core Dependencies

AlphaApollo builds upon three primary external projects:

| Dependency | Purpose | Integration Point |
|------------|---------|-------------------|
| `verl` | Multi-turn rollout infrastructure, RL algorithms | `alphaapollo/core/__init__.py` module aliasing system |
| `vllm` | High-performance LLM inference | `alphaapollo.core.generation` for model serving |
| `sglang` | Structured generation capabilities | `alphaapollo.core.generation` for constrained decoding |

The module aliasing system in `alphaapollo/core/__init__.py` ensures that `verl` can be imported from multiple paths (`verl`, `alphaapollo.core.verl`, `alphaapollo.core.generation.verl`) while maintaining object identity. This compatibility layer is critical for integrating external RL infrastructure.

**Sources**: [README.md:169]()

---

## Development Environment Setup

AlphaApollo uses pre-commit hooks and automated code quality tools to maintain consistency across the codebase.

### Code Quality Configuration Diagram

```mermaid
graph LR
    GIT_COMMIT["git commit"]
    PRE_COMMIT_HOOK[".pre-commit-config.yaml"]
    RUFF_LINT["ruff linter"]
    RUFF_FMT["ruff formatter"]
    PASS["Commit Success"]
    FAIL["Commit Blocked<br/>Fix Issues"]
    
    GIT_COMMIT --> PRE_COMMIT_HOOK
    PRE_COMMIT_HOOK --> RUFF_LINT
    RUFF_LINT -->|"--fix --show-fixes"| RUFF_FMT
    RUFF_FMT -->|"passes"| PASS
    RUFF_FMT -->|"fails"| FAIL
    
    PRE_COMMIT_HOOK -.->|"exclude"| NOTEBOOKS["*.ipynb files"]
```

**Sources**: [.pre-commit-config.yaml:1-9]()

### Installing Pre-commit Hooks

After completing basic installation, set up development tools:

```bash
# Install pre-commit hooks (if not already installed by installation.sh)
pip install pre-commit

# Install git hooks
pre-commit install

# Manually run on all files (optional)
pre-commit run --all-files
```

### Ruff Configuration

The pre-commit configuration uses `ruff` version `v0.11.4` for both linting and formatting:

| Hook | Arguments | Behavior |
|------|-----------|----------|
| `ruff` | `--fix --show-fixes --output-format=full` | Auto-fixes issues, displays changes, verbose output |
| `ruff-format` | (default) | Formats code according to style guidelines |

Both hooks exclude Jupyter notebooks (`.ipynb` files) from processing.

**Sources**: [.pre-commit-config.yaml:2-8]()

---

## Git Configuration and Artifact Management

The `.gitignore` file defines patterns for excluding generated artifacts, temporary files, and sensitive data from version control.

### Ignored Artifacts by Category

| Category | Patterns | Purpose |
|----------|----------|---------|
| **Model Artifacts** | `**/*.pt`, `**/*.ckpt`, `**/checkpoints`, `**/*.tar.gz`, `ckpts/`, `hf_ckpts/` | Exclude large model weights and checkpoints |
| **Results** | `results/`, `**/outputs`, `logs/`, `log/` | Exclude experiment outputs and logs |
| **Training Infrastructure** | `**/wandb`, `rollout_data/` | Exclude training monitoring and rollout data |
| **Dataset Files** | `dataset/*`, `data/`, `**/*.parquet` | Exclude large dataset files |
| **Python Artifacts** | `__pycache__/`, `*.py[cod]`, `*.egg-info/`, `build/`, `dist/` | Exclude Python build artifacts |
| **Virtual Environments** | `venv/`, `.venv/`, `ENV/` | Exclude environment directories |
| **IDE/Editor** | `.vscode/`, `.idea/`, `*.swp`, `.DS_Store` | Exclude editor-specific files |

The inclusion of `rollout_data/`, `ckpts/`, and `hf_ckpts/` patterns indicates that AlphaApollo generates substantial training artifacts during workflow execution, particularly for RL and self-evolution workflows.

**Sources**: [.gitignore:1-145]()

---

## Optional Components

### RAG Service Setup

For workflows using the local Retrieval-Augmented Generation (RAG) tool, additional setup is required. The RAG system is implemented in `alphaapollo/core/tools/rag/` and requires a separate service to be running.

To enable RAG functionality:

1. Follow the RAG Service Setup instructions in the tools documentation (referenced in README)
2. Configure environment parameters when running test workflows:

```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24 \
  --env.informal_math.enable_local_rag=true
```

The `--env.informal_math.enable_local_rag` flag controls whether the `InformalMathToolGroup` includes the RAG tool in the available toolset.

**Sources**: [README.md:53](), [README.md:165]()

### Model Serving for Self-Evolution Workflow

The self-evolution workflow (`alphaapollo.workflows.evo`) requires serving models via Ray Serve. Before executing evolution workflows, start the required models:

```bash
# Serve a model for policy and verifier
python alphaapollo/utils/ray_serve_llm.py \
  --model_path Qwen/Qwen3-4B-Instruct-2507 \
  --gpus "0,1" \
  --port 8000 \
  --model_id "qwen3_4b_inst"
```

This sets up an OpenAI-compatible API endpoint at `http://localhost:8000/v1` that the evolution workflow can query.

**Sources**: [README.md:109-112]()

---

## Verification

After installation, verify the setup by running a simple test workflow.

### Basic Verification Test

```bash
# Test no-tool reasoning (minimal dependencies)
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.module=alphaapollo.data_preprocess.prepare_single_question \
  --preprocess.question_text="What is 2+2?" \
  --preprocess.ground_truth="4" \
  --data.path=~/data/verify/test.parquet
```

Expected behavior:
- Downloads model `Qwen/Qwen2.5-3B-Instruct` if not cached
- Creates data directory at `~/data/verify/`
- Generates `test.parquet` with the single question
- Runs inference and evaluates the answer
- Outputs success/failure metrics

### Verification Checklist

| Component | Verification Method | Success Indicator |
|-----------|---------------------|-------------------|
| Core Installation | `python -c "import alphaapollo"` | No import errors |
| Workflow Modules | `python -m alphaapollo.workflows.test --help` | Displays help text |
| Data Preprocessing | `python -c "from alphaapollo.data_preprocess import prepare_single_question"` | No import errors |
| Environment System | `python -c "from alphaapollo.core.environments import make_envs"` | No import errors |
| Tools System | `python -c "from alphaapollo.core.tools import InformalMathToolGroup"` | No import errors |
| verl Integration | `python -c "import verl; import alphaapollo.core.verl"` | Both imports succeed, same module object |

**Sources**: [README.md:84-91]()

---

## Troubleshooting Common Installation Issues

### Import Path Conflicts

If you encounter errors related to `verl` imports from different paths, verify that the module aliasing system initialized correctly:

```python
import sys
print("verl" in sys.modules)  # Should be True
print("alphaapollo.core.verl" in sys.modules)  # Should be True
print(sys.modules["verl"] is sys.modules["alphaapollo.core.verl"])  # Should be True
```

The aliasing system in `alphaapollo/core/__init__.py` ensures all import paths point to the same module object.

### GPU Access Issues

For training workflows (SFT, RL), verify GPU availability:

```python
import torch
print(torch.cuda.is_available())  # Should be True
print(torch.cuda.device_count())  # Should show available GPUs
```

### Missing Dependencies

If specific tools fail to import, reinstall dependencies:

```bash
# Reinstall from repository root
bash installation.sh
```

**Sources**: [README.md:169]()

---

## Installation Summary

The complete installation process establishes:

1. **Python 3.12 conda environment** (`alphaapollo`)
2. **Core dependencies** (`verl`, `vllm`, `sglang`)
3. **AlphaApollo packages** (core, environments, tools, workflows)
4. **Module aliasing system** for `verl` compatibility
5. **Development tools** (pre-commit hooks with ruff)
6. **Git configuration** for artifact exclusion

After installation, the system supports all four workflows (test, sft, rl, evo) with tool-integrated reasoning, multi-turn training, and self-evolution capabilities.

**Sources**: [README.md:19-29](), [.pre-commit-config.yaml:1-9](), [.gitignore:1-145]()

---