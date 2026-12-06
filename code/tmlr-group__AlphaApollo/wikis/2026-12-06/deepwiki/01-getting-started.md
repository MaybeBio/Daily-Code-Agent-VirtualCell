# Getting Started

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.pre-commit-config.yaml](.pre-commit-config.yaml)
- [.readthedocs.yaml](.readthedocs.yaml)
- [README.md](README.md)

</details>



This page guides you through setting up AlphaApollo and understanding the basic system structure. You'll learn about installation prerequisites, the four main workflows, and how to verify your setup. For detailed installation instructions including dependencies and development environment setup, see [Installation](#2.1). For hands-on examples of running each workflow, see [Quick Start Examples](#2.2).

## Overview

AlphaApollo is an agentic reasoning framework that provides four distinct workflows for different use cases:

| Workflow | Purpose | Entry Point | Key Features |
|----------|---------|-------------|--------------|
| **test** | Agentic reasoning evaluation | `alphaapollo.workflows.test` | Tool-integrated reasoning, no-training evaluation |
| **sft** | Supervised fine-tuning | `alphaapollo.workflows.sft` | Multi-turn supervised learning |
| **rl** | Reinforcement learning | `alphaapollo.workflows.rl` | GRPO, PPO, DAPO algorithms |
| **evo** | Self-evolution | `alphaapollo.workflows.evo` | Multi-model iterative refinement |

Each workflow operates on mathematical reasoning tasks and can leverage tools (Python execution, RAG) and memory systems to enhance reasoning capabilities.

Sources: [README.md:1-183]()

## Prerequisites

Before installing AlphaApollo, ensure your system meets these requirements:

**System Requirements:**
- Python 3.11 or 3.12
- Conda or similar Python environment manager
- CUDA-capable GPU (for model inference and training)
- Git for repository cloning

**Documentation Build Requirements (optional):**
- Python 3.11
- Rust 1.70 (for certain dependencies)
- Sphinx documentation tools

Sources: [README.md:20-29](), [.readthedocs.yaml:1-20]()

## Installation Quick Reference

The basic installation process involves three steps:

```bash
# 1. Create and activate conda environment
conda create -n alphaapollo python==3.12 -y
conda activate alphaapollo

# 2. Clone repository
git clone https://github.com/tmlr-group/AlphaApollo.git
cd AlphaApollo

# 3. Run installation script
bash installation.sh
```

**Installation Flow Diagram:**

```mermaid
graph TD
    Start["User initiates installation"]
    Conda["conda create -n alphaapollo python==3.12"]
    Activate["conda activate alphaapollo"]
    Clone["git clone repository"]
    Install["bash installation.sh"]
    PreCommit["Pre-commit hooks setup<br/>(ruff linter, ruff formatter)"]
    Verify["Verify installation"]
    
    Start --> Conda
    Conda --> Activate
    Activate --> Clone
    Clone --> Install
    Install --> PreCommit
    PreCommit --> Verify
    
    PreCommit -.->|configures| RuffPC[".pre-commit-config.yaml<br/>ruff v0.11.4"]
    Install -.->|installs| Deps["Dependencies:<br/>verl, vllm, sglang, etc."]
```

Sources: [README.md:19-29](), [.pre-commit-config.yaml:1-9]()

For detailed installation instructions, dependency management, and troubleshooting, see [Installation](#2.1).

## Workflow Entry Points and Code Structure

Each workflow is accessible through Python's `-m` module syntax. Understanding the entry points helps you navigate the codebase and customize workflows.

**Workflow Entry Points Mapping:**

```mermaid
graph TB
    subgraph "Command Line Entry Points"
        TestCmd["python3 -m alphaapollo.workflows.test"]
        SftCmd["python3 -m alphaapollo.workflows.sft"]
        RlCmd["python3 -m alphaapollo.workflows.rl"]
        EvoCmd["python3 -m alphaapollo.workflows.evo"]
    end
    
    subgraph "Workflow Modules"
        TestMod["alphaapollo/workflows/test/__main__.py"]
        SftMod["alphaapollo/workflows/sft/__main__.py"]
        RlMod["alphaapollo/workflows/rl/__main__.py"]
        EvoMod["alphaapollo/workflows/evo/__main__.py"]
    end
    
    subgraph "Core Infrastructure"
        Core["alphaapollo/core/"]
        Envs["alphaapollo/core/environments/"]
        Tools["alphaapollo/core/tools/"]
        Gen["alphaapollo/core/generation/"]
    end
    
    subgraph "Data Preprocessing"
        PrepCustom["alphaapollo/data_preprocess/prepare_custom_data"]
        PrepSingle["alphaapollo/data_preprocess/prepare_single_question"]
        PrepDefault["alphaapollo/data_preprocess/prepare_*"]
    end
    
    TestCmd -->|executes| TestMod
    SftCmd -->|executes| SftMod
    RlCmd -->|executes| RlMod
    EvoCmd -->|executes| EvoMod
    
    TestMod --> Core
    SftMod --> Core
    RlMod --> Core
    EvoMod --> Core
    
    Core --> Envs
    Core --> Tools
    Core --> Gen
    
    TestMod -.->|uses| PrepCustom
    TestMod -.->|uses| PrepSingle
    SftMod -.->|uses| PrepDefault
    RlMod -.->|uses| PrepDefault
    EvoMod -.->|uses| PrepDefault
```

Sources: [README.md:56-122]()

## Configuration System

AlphaApollo uses command-line arguments for configuration, following a hierarchical structure. Each workflow accepts different configuration options.

**Common Configuration Categories:**

| Category | Description | Example Arguments |
|----------|-------------|------------------|
| **model** | Model paths and settings | `--model.path=Qwen/Qwen2.5-3B-Instruct` |
| **preprocess** | Data source and preprocessing | `--preprocess.data_source=math-ai/aime24` |
| **env** | Environment settings | `--env.max_steps=4`<br/>`--env.informal_math.enable_python_code=true` |
| **data** | Data paths and caching | `--data.path=~/data/custom_data/test.parquet` |
| **algorithm** | RL-specific settings | `--algorithm.adv_estimator=grpo` |

**Environment Configuration Options:**

```mermaid
graph LR
    EnvConfig["Environment Configuration"]
    
    EnvConfig --> MaxSteps["max_steps<br/>(turn limit)"]
    EnvConfig --> Tools["Tool Configuration"]
    EnvConfig --> Memory["Memory Configuration"]
    
    Tools --> Python["enable_python_code<br/>(Python interpreter)"]
    Tools --> RAG["enable_local_rag<br/>(RAG retrieval)"]
    Tools --> Verify["enable_verify<br/>(Solution verification)"]
    
    Memory --> MemType["memory_type<br/>(Evolving/NDimensional/Simple)"]
    Memory --> HistLen["history_length<br/>(Context size)"]
    
    Python -.->|implementation| PyCode["alphaapollo/core/tools/python_code.py"]
    RAG -.->|implementation| RAGImpl["alphaapollo/core/tools/rag/"]
```

Sources: [README.md:56-122]()

## Workflow Selection Guide

Choose the appropriate workflow based on your objective:

**Decision Tree:**

```mermaid
graph TD
    Start{{"What is your goal?"}}
    
    Start -->|"Evaluate model<br/>reasoning ability"| TestQ{{"Do you need training?"}}
    Start -->|"Train a model"| TrainQ{{"What training paradigm?"}}
    Start -->|"Improve existing<br/>solutions"| Evo["Use evo workflow<br/>Self-evolution with verifier"]
    
    TestQ -->|No| Test["Use test workflow<br/>Agentic reasoning evaluation"]
    TestQ -->|Yes| TrainQ
    
    TrainQ -->|"Supervised learning<br/>from demonstrations"| Sft["Use sft workflow<br/>Multi-turn SFT"]
    TrainQ -->|"Reinforcement learning<br/>from rewards"| Rl["Use rl workflow<br/>GRPO/PPO/DAPO"]
    
    Test -.->|details| TestPage["See page 3.1"]
    Sft -.->|details| SftPage["See page 3.2"]
    Rl -.->|details| RlPage["See page 3.3"]
    Evo -.->|details| EvoPage["See page 3.4"]
```

**Workflow Characteristics:**

| Workflow | Requires Training Data | Requires Ground Truth | Model Requirements | Output |
|----------|----------------------|----------------------|-------------------|--------|
| test | No | Optional (for evaluation) | Pre-trained model | Evaluation metrics |
| sft | Yes (demonstrations) | Yes | Base or instruct model | Fine-tuned model |
| rl | Yes (prompts) | Yes (for rewards) | Instruct model | RL-trained model |
| evo | No | Optional | Policy + Verifier models | Refined solutions |

Sources: [README.md:31-122]()

## Verification Steps

After installation, verify your setup by running a simple test workflow:

**Basic Verification Command:**

```bash
# Test with a small model and single question
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.module=alphaapollo.data_preprocess.prepare_single_question \
  --preprocess.question_text="What is 2 + 2?" \
  --preprocess.ground_truth="4" \
  --data.path=~/data/verification/test.parquet
```

**Expected Output Indicators:**

1. Model loads successfully from HuggingFace
2. Environment initializes with proper configuration
3. Agent generates multi-turn reasoning steps
4. Final answer is compared against ground truth
5. Evaluation metrics are displayed

**Verification Checklist:**

- [ ] Conda environment activates without errors
- [ ] `python3 -m alphaapollo` command is recognized
- [ ] Model downloads and loads successfully
- [ ] Environment creates and resets properly
- [ ] At least one reasoning turn completes
- [ ] Results are saved to specified path

Sources: [README.md:84-91]()

## Data Preprocessing Modules

AlphaApollo includes several preprocessing modules for different data sources:

**Preprocessing Module Selection:**

```mermaid
graph TB
    DataSource{{"Data Source Type"}}
    
    DataSource -->|"HuggingFace dataset<br/>(math-ai/aime24, etc.)"| Default["Default preprocessing<br/>--preprocess.data_source=dataset_name"]
    DataSource -->|"Subset of HF dataset<br/>(specific indices)"| Custom["prepare_custom_data<br/>--preprocess.sample_indices=0,1,2"]
    DataSource -->|"Single text question"| Single["prepare_single_question<br/>--preprocess.question_text=..."]
    
    Default -.->|module| DefMod["alphaapollo/data_preprocess/prepare_*.py"]
    Custom -.->|module| CustMod["alphaapollo/data_preprocess/prepare_custom_data.py"]
    Single -.->|module| SingMod["alphaapollo/data_preprocess/prepare_single_question.py"]
    
    Default --> Output["Processed .parquet file"]
    Custom --> Output
    Single --> Output
    
    Output --> Workflow["Workflow execution"]
```

Sources: [README.md:73-91]()

## Tool Setup Requirements

Some workflows require additional setup for tool integration:

**Tool Availability:**

| Tool | Description | Setup Required | Configuration Flag |
|------|-------------|----------------|-------------------|
| `python_code` | Python interpreter for code execution | No (built-in) | `--env.informal_math.enable_python_code=true` |
| `local_rag` | Retrieval-Augmented Generation | Yes (see below) | `--env.informal_math.enable_local_rag=true` |
| `informalmath_verify` | Solution verification | No (built-in) | Enabled by default |

**RAG Service Setup:**

Before using the `local_rag` tool, you must set up the RAG service. See the detailed instructions in the [Tools documentation](#6.1).

```bash
# RAG service requires separate setup (see docs/core-modules/tools.md)
# This must be completed before enabling --env.informal_math.enable_local_rag=true
```

Sources: [README.md:44-53](), [README.md:63-70]()

## Development Environment Setup

For contributors, additional development tools are configured:

**Pre-commit Hooks:**

The repository uses `ruff` for code quality:

```bash
# Pre-commit hooks are installed automatically by installation.sh
# Manual installation:
pre-commit install
```

**Configured Checks:**
- **ruff linter**: Checks code style and common errors (`ruff v0.11.4`)
  - Automatically fixes issues when possible
  - Excludes Jupyter notebooks (`.ipynb`)
- **ruff formatter**: Ensures consistent code formatting

Sources: [.pre-commit-config.yaml:1-9]()

## Next Steps

Now that you have AlphaApollo installed, proceed to:

1. **[Installation](#2.1)** - Detailed installation guide including dependency management and troubleshooting
2. **[Quick Start Examples](#2.2)** - Hands-on examples for each workflow with minimal configuration
3. **[Workflows](#3)** - Comprehensive documentation of all four workflows
4. **[Environment System](#5)** - Understanding how environments work for customization
5. **[Tools and Memory Systems](#6)** - Leveraging tools and memory for enhanced reasoning

**Recommended Learning Path:**

For **evaluation users**: Follow [Quick Start Examples](#2.2) → [Test Workflow](#3.1) → [Tools and Memory](#6)

For **training users**: Follow [Quick Start Examples](#2.2) → [SFT](#3.2) or [RL Workflow](#3.3) → [Environment System](#5)

For **researchers**: Follow [Quick Start Examples](#2.2) → [Evo Workflow](#3.4) → [Core Architecture](#4)

Sources: [README.md:1-183]()

---