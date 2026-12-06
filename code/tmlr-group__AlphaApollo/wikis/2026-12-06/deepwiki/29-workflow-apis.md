# Workflow APIs

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphaapollo/__init__.py](alphaapollo/__init__.py)

</details>



This page documents the public APIs for AlphaApollo's four main workflows: `test`, `sft`, `rl`, and `evo`. These APIs provide both programmatic (Python) and command-line interfaces for executing agentic reasoning, supervised fine-tuning, reinforcement learning, and self-evolution workflows.

For detailed explanations of when and how to use each workflow, see [Workflows](#3). For environment configuration used by these workflows, see [Environment Manager APIs](#9.2).

## API Import Structure

AlphaApollo exposes its workflow APIs through the top-level package namespace. The workflows are defined in `alphaapollo.workflows.api` and re-exported through `alphaapollo/__init__.py`.

**Import Hierarchy:**

```mermaid
graph TB
    USER["User Code"]
    INIT["alphaapollo/__init__.py"]
    API["alphaapollo.workflows.api"]
    TEST_MOD["alphaapollo.workflows.test"]
    SFT_MOD["alphaapollo.workflows.sft"]
    RL_MOD["alphaapollo.workflows.rl"]
    EVO_MOD["alphaapollo.workflows.evo"]
    
    USER -->|"import alphaapollo"| INIT
    USER -->|"python -m alphaapollo.workflows.test"| TEST_MOD
    USER -->|"python -m alphaapollo.workflows.sft"| SFT_MOD
    USER -->|"python -m alphaapollo.workflows.rl"| RL_MOD
    USER -->|"python -m alphaapollo.workflows.evo"| EVO_MOD
    
    INIT -->|"from .workflows.api import"| API
    API -->|"defines"| TEST["test()"]
    API -->|"defines"| SFT["sft()"]
    API -->|"defines"| RL["rl()"]
    API -->|"defines"| EVO["evo()"]
```

Sources: [alphaapollo/__init__.py:1-4]()

## Workflow Invocation Patterns

Each workflow can be invoked in two ways:

1. **Command-Line Interface**: Using Python's module execution (`python -m`)
2. **Programmatic API**: Importing and calling functions directly

**Invocation Pattern Mapping:**

```mermaid
graph LR
    subgraph "Command-Line Interface"
        CLI_TEST["python -m alphaapollo.workflows.test"]
        CLI_SFT["python -m alphaapollo.workflows.sft"]
        CLI_RL["python -m alphaapollo.workflows.rl"]
        CLI_EVO["python -m alphaapollo.workflows.evo"]
    end
    
    subgraph "Programmatic API"
        PY_TEST["alphaapollo.test()"]
        PY_SFT["alphaapollo.sft()"]
        PY_RL["alphaapollo.rl()"]
        PY_EVO["alphaapollo.evo()"]
    end
    
    subgraph "Module Execution Entry Points"
        MAIN_TEST["__main__.py in workflows.test"]
        MAIN_SFT["__main__.py in workflows.sft"]
        MAIN_RL["__main__.py in workflows.rl"]
        MAIN_EVO["__main__.py in workflows.evo"]
    end
    
    CLI_TEST -->|"executes"| MAIN_TEST
    CLI_SFT -->|"executes"| MAIN_SFT
    CLI_RL -->|"executes"| MAIN_RL
    CLI_EVO -->|"executes"| MAIN_EVO
    
    MAIN_TEST -.->|"calls internally"| PY_TEST
    MAIN_SFT -.->|"calls internally"| PY_SFT
    MAIN_RL -.->|"calls internally"| PY_RL
    MAIN_EVO -.->|"calls internally"| PY_EVO
```

Sources: [alphaapollo/__init__.py:1-4](), [README.md:56-122]()

## Test Workflow API

The `test` workflow executes agentic reasoning with optional tool integration. It evaluates a model's ability to solve problems through multi-turn reasoning with environment interaction.

### Command-Line Interface

**Basic No-Tool Reasoning:**
```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24
```

**Tool-Integrated Reasoning:**
```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24 \
  --env.informal_math.enable_python_code=true \
  --env.informal_math.enable_local_rag=false \
  --env.max_steps=4
```

### Configuration Parameters

| Parameter Group | Parameter Name | Type | Description |
|----------------|----------------|------|-------------|
| `model` | `path` | string | Model path or HuggingFace identifier |
| `preprocess` | `data_source` | string | Dataset source (HuggingFace path) |
| `preprocess` | `module` | string | Data preprocessing module path |
| `preprocess` | `splits` | string | Dataset split to use (e.g., "test") |
| `preprocess` | `sample_indices` | int | Specific sample index to evaluate |
| `preprocess` | `question_text` | string | Direct question text (for single-question mode) |
| `preprocess` | `ground_truth` | string | Ground truth answer (for single-question mode) |
| `data` | `path` | string | Output path for processed data |
| `env` | `max_steps` | int | Maximum reasoning steps per episode |
| `env.informal_math` | `enable_python_code` | bool | Enable Python code execution tool |
| `env.informal_math` | `enable_local_rag` | bool | Enable local RAG retrieval tool |

### Data Preprocessing Modes

The test workflow supports multiple data preprocessing modes:

```mermaid
graph TB
    TEST_WORKFLOW["alphaapollo.workflows.test"]
    
    subgraph "Preprocessing Modules"
        DEFAULT["Default Module<br/>(Dataset-based)"]
        CUSTOM["alphaapollo.data_preprocess.prepare_custom_data<br/>(Specific samples)"]
        SINGLE["alphaapollo.data_preprocess.prepare_single_question<br/>(Direct question)"]
    end
    
    subgraph "Data Sources"
        HF_FULL["Full HuggingFace Dataset<br/>(e.g., math-ai/aime24)"]
        HF_SAMPLE["Specific Sample Indices<br/>(e.g., index 0)"]
        TEXT_Q["Plain Text Question<br/>+ Ground Truth"]
    end
    
    TEST_WORKFLOW -->|"--preprocess.data_source"| DEFAULT
    TEST_WORKFLOW -->|"--preprocess.module=...prepare_custom_data"| CUSTOM
    TEST_WORKFLOW -->|"--preprocess.module=...prepare_single_question"| SINGLE
    
    DEFAULT --> HF_FULL
    CUSTOM --> HF_SAMPLE
    SINGLE --> TEXT_Q
```

Sources: [README.md:56-91]()

## SFT Workflow API

The `sft` workflow performs multi-turn supervised fine-tuning on a base model using informal math tasks.

### Command-Line Interface

```bash
python3 -m alphaapollo.workflows.sft \
  --model.partial_pretrain=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=AI-MO/NuminaMath-TIR
```

### Configuration Parameters

| Parameter Group | Parameter Name | Type | Description |
|----------------|----------------|------|-------------|
| `model` | `partial_pretrain` | string | Base model path for fine-tuning |
| `preprocess` | `data_source` | string | Training dataset source |

Sources: [README.md:94-99]()

## RL Workflow API

The `rl` workflow executes multi-turn reinforcement learning with support for multiple algorithms including GRPO, PPO, and DAPO.

### Command-Line Interface

```bash
python3 -m alphaapollo.workflows.rl \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=HuggingFaceH4/MATH-500 \
  --algorithm.adv_estimator=grpo
```

### Configuration Parameters

| Parameter Group | Parameter Name | Type | Description |
|----------------|----------------|------|-------------|
| `model` | `path` | string | Model path for RL training |
| `preprocess` | `data_source` | string | Dataset source for RL episodes |
| `algorithm` | `adv_estimator` | string | Advantage estimator algorithm (grpo, ppo, dapo) |

### Supported RL Algorithms

The workflow supports multiple advantage estimation algorithms:

- **GRPO**: Group Relative Policy Optimization
- **PPO**: Proximal Policy Optimization  
- **DAPO**: Data-Augmented Policy Optimization

Sources: [README.md:101-106]()

## Evo Workflow API

The `evo` workflow implements self-evolution through iterative solution refinement using policy and verifier models. This workflow requires serving models via Ray Serve before execution.

### Model Serving Prerequisite

Before running the evo workflow, models must be served using Ray:

```bash
python alphaapollo/utils/ray_serve_llm.py \
  --model_path Qwen/Qwen3-4B-Instruct-2507 \
  --gpus "0,1" \
  --port 8000 \
  --model_id "qwen3_4b_inst"
```

### Command-Line Interface

```bash
python3 -m alphaapollo.workflows.evo \
  --preprocess.data_source=math-ai/aime24 \
  --run.dataset_name=aime24 \
  --policy_model_cfg.model_name=qwen3_4b_inst \
  --policy_model_cfg.base_url=http://localhost:8000/v1 \
  --verifier_cfg.model_name=qwen3_4b_inst \
  --verifier_cfg.base_url=http://localhost:8000/v1
```

### Configuration Parameters

| Parameter Group | Parameter Name | Type | Description |
|----------------|----------------|------|-------------|
| `preprocess` | `data_source` | string | Dataset source for evolution |
| `run` | `dataset_name` | string | Dataset identifier for run tracking |
| `policy_model_cfg` | `model_name` | string | Policy model identifier |
| `policy_model_cfg` | `base_url` | string | Policy model API endpoint (OpenAI-compatible) |
| `verifier_cfg` | `model_name` | string | Verifier model identifier |
| `verifier_cfg` | `base_url` | string | Verifier model API endpoint (OpenAI-compatible) |

### Single-Model vs Multi-Model Evolution

The evo workflow supports two evolution patterns:

```mermaid
graph TB
    subgraph "Single-Model Evolution"
        SINGLE_POLICY["Policy Model<br/>(qwen3_4b_inst)"]
        SINGLE_VERIFIER["Verifier Model<br/>(qwen3_4b_inst)"]
        SINGLE_SAME["Same model used for<br/>both policy and verification"]
        
        SINGLE_POLICY -.->|"same instance"| SINGLE_SAME
        SINGLE_VERIFIER -.->|"same instance"| SINGLE_SAME
    end
    
    subgraph "Multi-Model Evolution"
        MULTI_POLICY["Policy Model<br/>(e.g., qwen_7b)"]
        MULTI_VERIFIER["Verifier Model<br/>(e.g., qwen_14b)"]
        MULTI_DIFF["Different models for<br/>generation and verification"]
        
        MULTI_POLICY --> MULTI_DIFF
        MULTI_VERIFIER --> MULTI_DIFF
    end
    
    subgraph "Execution Pattern"
        GENERATE["Generate solution<br/>(policy_model_cfg)"]
        VERIFY["Verify solution<br/>(verifier_cfg)"]
        REFINE["Refine based on feedback"]
        
        GENERATE --> VERIFY
        VERIFY --> REFINE
        REFINE -.->|"iterate"| GENERATE
    end
    
    SINGLE_SAME -.-> GENERATE
    MULTI_DIFF -.-> GENERATE
```

Sources: [README.md:109-122]()

## Workflow API Architecture

The following diagram shows how workflow APIs interact with core systems:

```mermaid
graph TB
    subgraph "Public API Layer (alphaapollo/__init__.py)"
        API_TEST["test()"]
        API_SFT["sft()"]
        API_RL["rl()"]
        API_EVO["evo()"]
    end
    
    subgraph "Workflow Implementation (alphaapollo.workflows.*)"
        IMPL_TEST["alphaapollo.workflows.test"]
        IMPL_SFT["alphaapollo.workflows.sft"]
        IMPL_RL["alphaapollo.workflows.rl"]
        IMPL_EVO["alphaapollo.workflows.evo"]
    end
    
    subgraph "Data Preprocessing Layer"
        PREP_DEFAULT["Default preprocessing"]
        PREP_CUSTOM["prepare_custom_data"]
        PREP_SINGLE["prepare_single_question"]
    end
    
    subgraph "Core Infrastructure"
        ENV_MGR["Environment Managers<br/>(make_envs factory)"]
        VERL["verl subsystem"]
        TOOLS["Tool Systems"]
        MEMORY["Memory Systems"]
    end
    
    subgraph "Environment Implementations"
        ENV_TRAIN["InformalMathTrainingEnvironmentManager"]
        ENV_EVOLVE["InformalMathEvolvingEnvironmentManager"]
    end
    
    API_TEST --> IMPL_TEST
    API_SFT --> IMPL_SFT
    API_RL --> IMPL_RL
    API_EVO --> IMPL_EVO
    
    IMPL_TEST --> PREP_DEFAULT
    IMPL_TEST --> PREP_CUSTOM
    IMPL_TEST --> PREP_SINGLE
    
    IMPL_SFT --> PREP_DEFAULT
    IMPL_RL --> PREP_DEFAULT
    IMPL_EVO --> PREP_DEFAULT
    
    IMPL_TEST --> ENV_MGR
    IMPL_SFT --> ENV_MGR
    IMPL_RL --> ENV_MGR
    IMPL_EVO --> ENV_MGR
    
    ENV_MGR --> ENV_TRAIN
    ENV_MGR --> ENV_EVOLVE
    
    ENV_TRAIN --> TOOLS
    ENV_TRAIN --> MEMORY
    ENV_EVOLVE --> TOOLS
    ENV_EVOLVE --> MEMORY
    
    IMPL_SFT --> VERL
    IMPL_RL --> VERL
```

Sources: [alphaapollo/__init__.py:1-4](), [README.md:56-122]()

## Common Configuration Patterns

### Model Specification

All workflows accept model paths in HuggingFace format:

```bash
--model.path=Qwen/Qwen2.5-3B-Instruct
--model.partial_pretrain=Qwen/Qwen2.5-3B-Instruct
```

For evo workflow, models are referenced by served model IDs:

```bash
--policy_model_cfg.model_name=qwen3_4b_inst
--policy_model_cfg.base_url=http://localhost:8000/v1
```

### Dataset Specification

Datasets are specified using HuggingFace dataset paths:

```bash
--preprocess.data_source=math-ai/aime24
--preprocess.data_source=AI-MO/NuminaMath-TIR
--preprocess.data_source=HuggingFaceH4/MATH-500
```

### Environment Configuration

Environment parameters control reasoning behavior:

```bash
--env.max_steps=4                                    # Maximum reasoning steps
--env.informal_math.enable_python_code=true         # Enable Python tool
--env.informal_math.enable_local_rag=false          # Disable RAG tool
```

Sources: [README.md:56-122]()

## Workflow Selection Guide

| Use Case | Workflow | Key Parameters |
|----------|----------|----------------|
| Evaluate model reasoning | `test` | `model.path`, `preprocess.data_source`, `env.max_steps` |
| Single question evaluation | `test` | `preprocess.module=prepare_single_question`, `preprocess.question_text` |
| Tool-augmented evaluation | `test` | `env.informal_math.enable_python_code`, `env.informal_math.enable_local_rag` |
| Fine-tune base model | `sft` | `model.partial_pretrain`, `preprocess.data_source` |
| RL training | `rl` | `model.path`, `algorithm.adv_estimator` |
| Iterative self-improvement | `evo` | `policy_model_cfg`, `verifier_cfg` |

Sources: [README.md:32-47](), [README.md:56-122]()

---