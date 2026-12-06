# Workflows

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphaapollo/__init__.py](alphaapollo/__init__.py)

</details>



## Purpose and Scope

This page provides a comprehensive overview of AlphaApollo's four main workflows: **test**, **sft**, **rl**, and **evo**. It documents the workflow system architecture, the public API entry points, and how workflows interact with the core infrastructure. For detailed documentation of individual workflows, see:
- Test workflow: [Test Workflow - Agentic Reasoning](#3.1)
- SFT workflow: [SFT Workflow - Supervised Fine-tuning](#3.2)
- RL workflow: [RL Workflow - Reinforcement Learning](#3.3)
- Evo workflow: [Evo Workflow - Self-Evolution](#3.4)

For information about the environment system that workflows use, see [Environment System](#5).

---

## Workflow System Architecture

AlphaApollo exposes four distinct workflows through its public API in [alphaapollo/__init__.py:1-3](). Each workflow represents a different paradigm for working with language models in mathematical reasoning tasks:

| Workflow | Function | Primary Use Case | Key Characteristics |
|----------|----------|------------------|---------------------|
| **test** | `test()` | Agentic reasoning evaluation | Multi-turn reasoning with optional tool integration |
| **sft** | `sft()` | Supervised fine-tuning | Multi-turn supervised training on demonstration data |
| **rl** | `rl()` | Reinforcement learning | Multi-turn RL training with environment rewards |
| **evo** | `evo()` | Self-evolution | Iterative solution refinement using policy and verifier models |

### Workflow API Structure

```mermaid
graph TB
    subgraph "Public API Layer"
        API["alphaapollo/__init__.py"]
        TEST_FN["test()"]
        SFT_FN["sft()"]
        RL_FN["rl()"]
        EVO_FN["evo()"]
    end
    
    subgraph "Workflow Implementation Modules"
        TEST_MOD["alphaapollo.workflows.test"]
        SFT_MOD["alphaapollo.workflows.sft"]
        RL_MOD["alphaapollo.workflows.rl"]
        EVO_MOD["alphaapollo.workflows.evo"]
    end
    
    subgraph "Shared Core Infrastructure"
        ENV_FACTORY["make_envs()"]
        ENV_MGR_BASE["EnvironmentManagerBase"]
        TOOLS["InformalMathToolGroup"]
        MEMORY["Memory Systems"]
    end
    
    API --> TEST_FN
    API --> SFT_FN
    API --> RL_FN
    API --> EVO_FN
    
    TEST_FN --> TEST_MOD
    SFT_FN --> SFT_MOD
    RL_FN --> RL_MOD
    EVO_FN --> EVO_MOD
    
    TEST_MOD --> ENV_FACTORY
    SFT_MOD --> ENV_FACTORY
    RL_MOD --> ENV_FACTORY
    EVO_MOD --> ENV_FACTORY
    
    ENV_FACTORY --> ENV_MGR_BASE
    ENV_FACTORY --> TOOLS
    ENV_FACTORY --> MEMORY
```

**Sources:** [alphaapollo/__init__.py:1-3](), [README.md:32-42]()

---

## Workflow Invocation Patterns

All workflows follow a common invocation pattern through Python's module execution interface. Each workflow is callable as a Python module with command-line arguments.

### Command-Line Entry Points

```mermaid
graph LR
    subgraph "Command-Line Interface"
        CLI["python3 -m alphaapollo.workflows.<workflow>"]
    end
    
    subgraph "Workflow Modules"
        TEST["alphaapollo.workflows.test"]
        SFT["alphaapollo.workflows.sft"]
        RL["alphaapollo.workflows.rl"]
        EVO["alphaapollo.workflows.evo"]
    end
    
    subgraph "Configuration Parameters"
        MODEL["--model.path"]
        PREPROCESS["--preprocess.data_source"]
        ENV["--env.*"]
        ALGO["--algorithm.*"]
    end
    
    CLI -->|"test"| TEST
    CLI -->|"sft"| SFT
    CLI -->|"rl"| RL
    CLI -->|"evo"| EVO
    
    TEST --> MODEL
    TEST --> PREPROCESS
    TEST --> ENV
    
    SFT --> MODEL
    SFT --> PREPROCESS
    
    RL --> MODEL
    RL --> PREPROCESS
    RL --> ALGO
    
    EVO --> PREPROCESS
```

**Sources:** [README.md:56-122]()

---

## Test Workflow Overview

The **test** workflow evaluates language models on mathematical reasoning tasks with optional tool integration. It supports both no-tool reasoning (direct model inference) and tool-integrated reasoning (with Python execution, RAG, etc.).

### Key Features

- Multi-turn agentic reasoning with dynamic step limits
- Optional tool integration (`python_code`, `local_rag`, `informalmath_verify`)
- Single-question evaluation and dataset-based evaluation
- Custom data source support

### Example Invocations

```bash
# No-tool reasoning
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24
```

```bash
# Tool-integrated reasoning
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24 \
  --env.informal_math.enable_python_code=true \
  --env.informal_math.enable_local_rag=false \
  --env.max_steps=4
```

For detailed documentation, see [Test Workflow - Agentic Reasoning](#3.1).

**Sources:** [README.md:55-91]()

---

## SFT Workflow Overview

The **sft** workflow performs multi-turn supervised fine-tuning on demonstration data. It trains models to follow multi-turn reasoning patterns shown in training datasets.

### Key Features

- Multi-turn supervised learning
- Supports datasets with tool usage demonstrations
- Environment-integrated training loop

### Example Invocation

```bash
python3 -m alphaapollo.workflows.sft \
  --model.partial_pretrain=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=AI-MO/NuminaMath-TIR
```

For detailed documentation, see [SFT Workflow - Supervised Fine-tuning](#3.2).

**Sources:** [README.md:93-99]()

---

## RL Workflow Overview

The **rl** workflow performs multi-turn reinforcement learning using environment rewards. It supports multiple RL algorithms including GRPO, PPO, and DAPO.

### Key Features

- Multi-turn reinforcement learning
- Multiple advantage estimators (GRPO, PPO, DAPO)
- Environment-driven reward computation
- Sparse reward signals at episode termination

### Supported Algorithms

| Algorithm | Advantage Estimator | Configuration |
|-----------|-------------------|---------------|
| GRPO | Group Relative Policy Optimization | `--algorithm.adv_estimator=grpo` |
| PPO | Proximal Policy Optimization | `--algorithm.adv_estimator=ppo` |
| DAPO | Data-Augmented Policy Optimization | `--algorithm.adv_estimator=dapo` |

### Example Invocation

```bash
python3 -m alphaapollo.workflows.rl \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=HuggingFaceH4/MATH-500 \
  --algorithm.adv_estimator=grpo
```

For detailed documentation, see [RL Workflow - Reinforcement Learning](#3.3).

**Sources:** [README.md:100-106](), [README.md:36-38]()

---

## Evo Workflow Overview

The **evo** workflow implements self-evolution through iterative refinement using policy and verifier models. It enables multi-round solution improvement via feedback mechanisms.

### Key Features

- Multi-round, multi-model solution refinement
- Separate policy and verifier models
- Iterative improvement via feedback
- Executable verification checks
- Requires model serving infrastructure

### Model Serving Requirement

The evolution workflow requires serving models via Ray:

```bash
python alphaapollo/utils/ray_serve_llm.py \
  --model_path Qwen/Qwen3-4B-Instruct-2507 \
  --gpus "0,1" \
  --port 8000 \
  --model_id "qwen3_4b_inst"
```

### Example Invocation

```bash
python3 -m alphaapollo.workflows.evo \
  --preprocess.data_source=math-ai/aime24 \
  --run.dataset_name=aime24 \
  --policy_model_cfg.model_name=qwen3_4b_inst \
  --policy_model_cfg.base_url=http://localhost:8000/v1 \
  --verifier_cfg.model_name=qwen3_4b_inst \
  --verifier_cfg.base_url=http://localhost:8000/v1
```

For detailed documentation, see [Evo Workflow - Self-Evolution](#3.4).

**Sources:** [README.md:108-122](), [README.md:40-42]()

---

## Workflow Data Flow

All workflows follow a common data processing pipeline, from data preparation through environment interaction to final evaluation.

### End-to-End Data Pipeline

```mermaid
graph TB
    subgraph "Data Preparation"
        PREPROCESS["alphaapollo.data_preprocess"]
        DATA_SOURCE["Dataset Source<br/>(HuggingFace, custom, single question)"]
        PARQUET["Processed .parquet files"]
    end
    
    subgraph "Workflow Execution"
        WORKFLOW["Workflow Module<br/>(test/sft/rl/evo)"]
        CONFIG["Configuration<br/>(model, env, algorithm)"]
    end
    
    subgraph "Environment System"
        ENV_FACTORY["make_envs()"]
        ENV_MGR["EnvironmentManager<br/>(Training or Evolving)"]
        ENV_INSTANCES["Multi-Process Environments"]
    end
    
    subgraph "Interaction Loop"
        LLM["Language Model"]
        TOOLS["Tool Execution"]
        MEMORY["Memory Systems"]
        REWARD["Reward Computation"]
    end
    
    subgraph "Output"
        RESULTS["Evaluation Results"]
        CHECKPOINTS["Model Checkpoints<br/>(for sft/rl)"]
        LOGS["Execution Logs"]
    end
    
    DATA_SOURCE --> PREPROCESS
    PREPROCESS --> PARQUET
    
    PARQUET --> WORKFLOW
    CONFIG --> WORKFLOW
    
    WORKFLOW --> ENV_FACTORY
    ENV_FACTORY --> ENV_MGR
    ENV_MGR --> ENV_INSTANCES
    
    ENV_INSTANCES --> LLM
    LLM --> TOOLS
    TOOLS --> MEMORY
    MEMORY --> REWARD
    REWARD --> ENV_INSTANCES
    
    ENV_INSTANCES --> RESULTS
    WORKFLOW --> CHECKPOINTS
    ENV_INSTANCES --> LOGS
```

**Sources:** [README.md:125-153]()

---

## Workflow-Environment Interaction

Each workflow interacts with the environment system through the `make_envs()` factory function, which instantiates appropriate environment managers based on the workflow type.

### Environment Selection by Workflow

| Workflow | Environment Manager | Environment Type | Use Case |
|----------|-------------------|------------------|----------|
| test | `InformalMathTrainingEnvironmentManager` | Training | Evaluation with tools |
| sft | `InformalMathTrainingEnvironmentManager` | Training | Supervised learning |
| rl | `InformalMathTrainingEnvironmentManager` | Training | RL training |
| evo | `InformalMathEvolvingEnvironmentManager` | Evolving | Self-evolution with verifier |

### Shared Infrastructure Components

```mermaid
graph TB
    subgraph "All Workflows Share"
        FACTORY["make_envs()<br/>Factory Function"]
        BASE["EnvironmentManagerBase<br/>Abstract Interface"]
    end
    
    subgraph "Training Workflows (test, sft, rl)"
        TRAIN_MGR["InformalMathTrainingEnvironmentManager"]
        TRAIN_ENV["InformalMathTrainingMultiProcessEnv"]
        TRAIN_SINGLE["InformalMathTrainingEnv"]
    end
    
    subgraph "Evolution Workflow (evo)"
        EVO_MGR["InformalMathEvolvingEnvironmentManager"]
        EVO_ENV["InformalMathEvolvingMultiProcessEnv"]
        EVO_SINGLE["InformalMathEvolvingEnv"]
    end
    
    subgraph "Shared Components"
        TOOLS["InformalMathToolGroup<br/>(python_code, local_rag, verify)"]
        MEMORY["Memory Systems<br/>(Evolving, NDimensional, Simple)"]
        EVAL["Qwen2.5-Math Evaluation"]
    end
    
    FACTORY --> BASE
    BASE --> TRAIN_MGR
    BASE --> EVO_MGR
    
    TRAIN_MGR --> TRAIN_ENV
    TRAIN_ENV --> TRAIN_SINGLE
    
    EVO_MGR --> EVO_ENV
    EVO_ENV --> EVO_SINGLE
    
    TRAIN_SINGLE --> TOOLS
    EVO_SINGLE --> TOOLS
    
    TRAIN_SINGLE --> MEMORY
    EVO_SINGLE --> MEMORY
    
    TRAIN_SINGLE --> EVAL
    EVO_SINGLE --> EVAL
```

**Sources:** [README.md:125-166]()

---

## Configuration Patterns

All workflows accept configuration through command-line arguments using a hierarchical dot-notation system.

### Common Configuration Categories

| Category | Parameters | Example | Used By |
|----------|-----------|---------|---------|
| Model | `--model.path`, `--model.partial_pretrain` | `--model.path=Qwen/Qwen2.5-3B-Instruct` | test, sft, rl |
| Preprocessing | `--preprocess.data_source`, `--preprocess.module` | `--preprocess.data_source=math-ai/aime24` | All workflows |
| Environment | `--env.max_steps`, `--env.informal_math.*` | `--env.max_steps=4` | test, sft, rl |
| Algorithm | `--algorithm.adv_estimator` | `--algorithm.adv_estimator=grpo` | rl |
| Data | `--data.path` | `--data.path=~/data/test.parquet` | All workflows |

### Tool Configuration

Tool-specific parameters control environment capabilities:

```bash
--env.informal_math.enable_python_code=true   # Enable Python code execution
--env.informal_math.enable_local_rag=false    # Disable RAG retrieval
```

**Sources:** [README.md:56-122]()

---

## Workflow Output Patterns

Each workflow produces different outputs based on its purpose.

### Output Types by Workflow

```mermaid
graph LR
    subgraph "Test Workflow"
        TEST["test workflow"]
        TEST_OUT["- Evaluation metrics<br/>- Accuracy scores<br/>- Execution logs<br/>- Tool usage statistics"]
    end
    
    subgraph "SFT Workflow"
        SFT["sft workflow"]
        SFT_OUT["- Fine-tuned model checkpoints<br/>- Training loss curves<br/>- Validation metrics"]
    end
    
    subgraph "RL Workflow"
        RL["rl workflow"]
        RL_OUT["- RL-trained model checkpoints<br/>- Reward curves<br/>- Policy gradients<br/>- Value function estimates"]
    end
    
    subgraph "Evo Workflow"
        EVO["evo workflow"]
        EVO_OUT["- Evolved solutions<br/>- Refinement history<br/>- Verifier feedback<br/>- Multi-round statistics"]
    end
    
    TEST --> TEST_OUT
    SFT --> SFT_OUT
    RL --> RL_OUT
    EVO --> EVO_OUT
```

**Sources:** [README.md:32-42]()

---

## Custom Data Preprocessing

Workflows support multiple data preprocessing strategies for different use cases.

### Data Source Types

| Module | Purpose | Configuration Example |
|--------|---------|----------------------|
| Default | HuggingFace datasets | `--preprocess.data_source=math-ai/aime24` |
| `prepare_custom_data` | Select specific samples | `--preprocess.module=alphaapollo.data_preprocess.prepare_custom_data`<br/>`--preprocess.sample_indices=0` |
| `prepare_single_question` | Single question evaluation | `--preprocess.module=alphaapollo.data_preprocess.prepare_single_question`<br/>`--preprocess.question_text="What is..."` |

### Custom Data Example

```bash
# Evaluate specific dataset sample
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.module=alphaapollo.data_preprocess.prepare_custom_data \
  --preprocess.data_source=math-ai/aime24 \
  --preprocess.splits=test \
  --preprocess.sample_indices=0 \
  --data.path=~/data/custom_data/test.parquet
```

```bash
# Evaluate plain text question
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.module=alphaapollo.data_preprocess.prepare_single_question \
  --preprocess.question_text="What is the sum of integers from 1 to 1000?" \
  --preprocess.ground_truth="500500" \
  --data.path=~/data/single_question/test.parquet
```

**Sources:** [README.md:72-91]()

---

## Workflow Extensibility

The workflow system is designed for extensibility. New workflows can be added by:

1. Implementing a workflow module in `alphaapollo/workflows/`
2. Defining appropriate configuration parameters
3. Leveraging the existing environment infrastructure via `make_envs()`
4. Exporting the workflow function through [alphaapollo/__init__.py:1-3]()

The shared environment system (documented in [Environment System](#5)) provides consistent interfaces for:
- Multi-turn interaction loops
- Tool integration
- Memory management
- Reward computation

This design allows workflows to focus on their specific training or evaluation logic while reusing robust infrastructure components.

**Sources:** [alphaapollo/__init__.py:1-3](), [README.md:125-166]()

---