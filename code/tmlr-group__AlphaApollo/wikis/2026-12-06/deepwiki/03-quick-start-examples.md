# Quick Start Examples

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphaapollo/__init__.py](alphaapollo/__init__.py)

</details>



## Purpose and Scope

This page provides minimal working examples for each of AlphaApollo's four main workflows: test, sft, rl, and evo. Each example includes the command-line invocation, key configuration parameters, and expected behavior. These examples use default configurations to help users quickly validate their installation and understand basic usage patterns.

For detailed installation instructions, see [Installation](#2.1). For comprehensive workflow documentation including advanced configuration options, see [Workflows](#3). For environment setup and data preprocessing, see [Environment System](#5) and [Environment Factory](#5.2).

---

## Workflow Entry Points

AlphaApollo exposes four workflow APIs that can be invoked either as Python modules or programmatically. The following diagram shows the relationship between the public API and the executable workflow modules:

**Workflow Module Architecture**

```mermaid
graph TB
    subgraph "Public API (alphaapollo/__init__.py)"
        API["alphaapollo package"]
        TEST_API["test()"]
        SFT_API["sft()"]
        RL_API["rl()"]
        EVO_API["evo()"]
    end
    
    subgraph "Workflow Modules"
        TEST_MODULE["alphaapollo.workflows.test<br/>CLI: python3 -m alphaapollo.workflows.test"]
        SFT_MODULE["alphaapollo.workflows.sft<br/>CLI: python3 -m alphaapollo.workflows.sft"]
        RL_MODULE["alphaapollo.workflows.rl<br/>CLI: python3 -m alphaapollo.workflows.rl"]
        EVO_MODULE["alphaapollo.workflows.evo<br/>CLI: python3 -m alphaapollo.workflows.evo"]
    end
    
    API --> TEST_API
    API --> SFT_API
    API --> RL_API
    API --> EVO_API
    
    TEST_API -.->|implements| TEST_MODULE
    SFT_API -.->|implements| SFT_MODULE
    RL_API -.->|implements| RL_MODULE
    EVO_API -.->|implements| EVO_MODULE
```

Sources: [alphaapollo/__init__.py:1-4](), [README.md:56-122]()

---

## Test Workflow: Agentic Reasoning

The test workflow evaluates models on reasoning tasks with optional tool integration. It supports two primary modes: no-tool reasoning (direct model inference) and tool-integrated reasoning (with Python execution, RAG, and verification tools).

### Basic No-Tool Reasoning

This example evaluates a model on the AIME 2024 dataset without any tool augmentation:

```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24
```

**Key Parameters:**
| Parameter | Value | Purpose |
|-----------|-------|---------|
| `model.path` | `Qwen/Qwen2.5-3B-Instruct` | HuggingFace model identifier or local path |
| `preprocess.data_source` | `math-ai/aime24` | Dataset identifier for evaluation |

This configuration uses the default environment settings with `max_steps=1` (single-turn reasoning) and no tools enabled.

Sources: [README.md:56-61]()

### Tool-Integrated Reasoning

This example enables the Python code execution tool and sets multi-turn reasoning with up to 4 steps:

```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24 \
  --env.informal_math.enable_python_code=true \
  --env.informal_math.enable_local_rag=false \
  --env.max_steps=4
```

**Key Parameters:**
| Parameter | Value | Purpose |
|-----------|-------|---------|
| `env.informal_math.enable_python_code` | `true` | Enables Python interpreter tool |
| `env.informal_math.enable_local_rag` | `false` | Disables RAG retrieval (requires setup) |
| `env.max_steps` | `4` | Maximum reasoning turns per question |

**Note:** To enable the RAG tool, you must first follow the setup instructions documented in the tools documentation. Set `enable_local_rag=true` only after completing RAG service setup.

Sources: [README.md:63-70]()

### Single-Question Evaluation

AlphaApollo supports two methods for evaluating individual questions:

#### From Dataset Sample

Select a specific sample by index from an existing dataset:

```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.module=alphaapollo.data_preprocess.prepare_custom_data \
  --preprocess.data_source=math-ai/aime24 \
  --preprocess.splits=test \
  --preprocess.sample_indices=0 \
  --data.path=~/data/custom_data/test.parquet
```

**Key Parameters:**
| Parameter | Value | Purpose |
|-----------|-------|---------|
| `preprocess.module` | `alphaapollo.data_preprocess.prepare_custom_data` | Custom data preparation module |
| `preprocess.splits` | `test` | Dataset split to sample from |
| `preprocess.sample_indices` | `0` | Zero-indexed sample number |
| `data.path` | `~/data/custom_data/test.parquet` | Output path for prepared data |

#### From Plain Text

Directly evaluate a text question with ground truth:

```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.module=alphaapollo.data_preprocess.prepare_single_question \
  --preprocess.question_text="What is the sum of integers from 1 to 1000?" \
  --preprocess.ground_truth="500500" \
  --data.path=~/data/single_question/test.parquet
```

**Key Parameters:**
| Parameter | Value | Purpose |
|-----------|-------|---------|
| `preprocess.module` | `alphaapollo.data_preprocess.prepare_single_question` | Single-question preparation module |
| `preprocess.question_text` | Question string | The mathematical problem to evaluate |
| `preprocess.ground_truth` | Answer string | Expected correct answer |

Sources: [README.md:72-91]()

---

## SFT Workflow: Supervised Fine-Tuning

The SFT workflow performs multi-turn supervised fine-tuning on models using prepared datasets. This example trains on the NuminaMath-TIR dataset:

```bash
python3 -m alphaapollo.workflows.sft \
  --model.partial_pretrain=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=AI-MO/NuminaMath-TIR
```

**Key Parameters:**
| Parameter | Value | Purpose |
|-----------|-------|---------|
| `model.partial_pretrain` | `Qwen/Qwen2.5-3B-Instruct` | Base model to fine-tune |
| `preprocess.data_source` | `AI-MO/NuminaMath-TIR` | Training dataset with tool-integrated reasoning traces |

The SFT workflow automatically:
1. Loads the base model and prepares the dataset
2. Configures the training environment for multi-turn interactions
3. Performs supervised fine-tuning with the specified data
4. Saves checkpoints and training metrics

Sources: [README.md:95-99]()

---

## RL Workflow: Reinforcement Learning

The RL workflow trains models using reinforcement learning algorithms. This example uses GRPO (Group Relative Policy Optimization) on the MATH-500 dataset:

```bash
python3 -m alphaapollo.workflows.rl \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=HuggingFaceH4/MATH-500 \
  --algorithm.adv_estimator=grpo
```

**Key Parameters:**
| Parameter | Value | Purpose |
|-----------|-------|---------|
| `model.path` | `Qwen/Qwen2.5-3B-Instruct` | Initial policy model |
| `preprocess.data_source` | `HuggingFaceH4/MATH-500` | Training dataset |
| `algorithm.adv_estimator` | `grpo` | Advantage estimator algorithm |

**Supported Algorithms:**
| Algorithm | Description |
|-----------|-------------|
| `grpo` | Group Relative Policy Optimization |
| `ppo` | Proximal Policy Optimization |
| `dapo` | Distribution-Aware Policy Optimization |

The RL workflow:
1. Initializes environments with the specified dataset
2. Performs multi-turn rollouts to collect trajectories
3. Computes rewards using the evaluation system (see [Evaluation and Scoring](#7))
4. Updates the policy model using the selected RL algorithm

Sources: [README.md:101-106]()

---

## Evo Workflow: Self-Evolution

The Evo workflow implements iterative solution refinement using separate policy and verifier models. This workflow requires pre-started model servers.

### Model Server Setup

Before running evolution, start the required model servers using Ray Serve:

```bash
python alphaapollo/utils/ray_serve_llm.py \
  --model_path Qwen/Qwen3-4B-Instruct-2507 \
  --gpus "0,1" \
  --port 8000 \
  --model_id "qwen3_4b_inst"
```

**Key Parameters:**
| Parameter | Value | Purpose |
|-----------|-------|---------|
| `model_path` | `Qwen/Qwen3-4B-Instruct-2507` | Model to serve |
| `gpus` | `"0,1"` | GPU device IDs |
| `port` | `8000` | HTTP service port |
| `model_id` | `"qwen3_4b_inst"` | Identifier for API requests |

### Single-Model Evolution

Run self-evolution using a single model for both policy and verification:

```bash
python3 -m alphaapollo.workflows.evo \
  --preprocess.data_source=math-ai/aime24 \
  --run.dataset_name=aime24 \
  --policy_model_cfg.model_name=qwen3_4b_inst \
  --policy_model_cfg.base_url=http://localhost:8000/v1 \
  --verifier_cfg.model_name=qwen3_4b_inst \
  --verifier_cfg.base_url=http://localhost:8000/v1
```

**Key Parameters:**
| Parameter | Value | Purpose |
|-----------|-------|---------|
| `preprocess.data_source` | `math-ai/aime24` | Evaluation dataset |
| `run.dataset_name` | `aime24` | Dataset identifier for tracking |
| `policy_model_cfg.model_name` | `qwen3_4b_inst` | Policy model identifier (matches server) |
| `policy_model_cfg.base_url` | `http://localhost:8000/v1` | Policy model API endpoint |
| `verifier_cfg.model_name` | `qwen3_4b_inst` | Verifier model identifier |
| `verifier_cfg.base_url` | `http://localhost:8000/v1` | Verifier model API endpoint |

**Multi-Model Evolution:** To use separate policy and verifier models, start two model servers on different ports and update the configuration to point to different endpoints.

Sources: [README.md:109-122]()

---

## Workflow Parameter Configuration

The following diagram illustrates how command-line parameters map to system components:

**Parameter Flow from CLI to Components**

```mermaid
graph LR
    subgraph "CLI Parameters"
        MODEL_PATH["--model.path<br/>--model.partial_pretrain"]
        DATA_SOURCE["--preprocess.data_source<br/>--preprocess.module"]
        ENV_CONFIG["--env.max_steps<br/>--env.informal_math.*"]
        ALGO_CONFIG["--algorithm.adv_estimator"]
        POLICY_CONFIG["--policy_model_cfg.*"]
    end
    
    subgraph "System Components"
        MODEL_LOADER["Model Loader"]
        DATA_PREP["Data Preprocessor"]
        ENV_FACTORY["Environment Factory"]
        RL_ALGO["RL Algorithm"]
        MODEL_SERVER["Ray Serve LLM"]
    end
    
    subgraph "Runtime Instantiation"
        ENV_MANAGER["EnvironmentManager"]
        TOOLS["ToolGroup"]
        MEMORY["Memory System"]
    end
    
    MODEL_PATH --> MODEL_LOADER
    DATA_SOURCE --> DATA_PREP
    DATA_PREP --> ENV_FACTORY
    
    ENV_CONFIG --> ENV_FACTORY
    ENV_FACTORY --> ENV_MANAGER
    
    ENV_MANAGER --> TOOLS
    ENV_MANAGER --> MEMORY
    
    ALGO_CONFIG --> RL_ALGO
    POLICY_CONFIG --> MODEL_SERVER
    
    MODEL_LOADER -.->|inference| ENV_MANAGER
    RL_ALGO -.->|uses| ENV_MANAGER
```

Sources: [README.md:56-122]()

---

## Workflow Execution Patterns

Each workflow follows a distinct execution pattern while sharing common infrastructure:

**Workflow Execution Comparison**

```mermaid
graph TB
    subgraph "Test Workflow"
        T1["Load model + dataset"]
        T2["Initialize environment"]
        T3["Generate responses<br/>with optional tools"]
        T4["Evaluate accuracy"]
        T1 --> T2 --> T3 --> T4
    end
    
    subgraph "SFT Workflow"
        S1["Load base model + dataset"]
        S2["Initialize training env"]
        S3["Supervised fine-tuning<br/>on multi-turn traces"]
        S4["Save checkpoints"]
        S1 --> S2 --> S3 --> S4
    end
    
    subgraph "RL Workflow"
        R1["Load policy model + dataset"]
        R2["Initialize RL environment"]
        R3["Collect trajectories<br/>with tool interactions"]
        R4["Compute rewards"]
        R5["Update policy"]
        R1 --> R2 --> R3 --> R4 --> R5
        R5 -.->|iterate| R3
    end
    
    subgraph "Evo Workflow"
        E1["Connect to model servers"]
        E2["Initialize evolution env"]
        E3["Policy generates solution"]
        E4["Verifier provides feedback"]
        E5["Refine solution"]
        E1 --> E2 --> E3 --> E4 --> E5
        E5 -.->|iterate| E3
    end
    
    subgraph "Shared Infrastructure"
        FACTORY["make_envs factory"]
        ENV_BASE["EnvironmentManagerBase"]
        TOOL_GROUP["InformalMathToolGroup"]
    end
    
    T2 -.->|uses| FACTORY
    S2 -.->|uses| FACTORY
    R2 -.->|uses| FACTORY
    E2 -.->|uses| FACTORY
    
    FACTORY --> ENV_BASE
    ENV_BASE --> TOOL_GROUP
```

Sources: [README.md:32-43](), [README.md:56-122]()

---

## Common Configuration Patterns

### Dataset Selection

All workflows support standard dataset identifiers via `preprocess.data_source`:

| Dataset | Identifier | Use Case |
|---------|------------|----------|
| AIME 2024 | `math-ai/aime24` | Competition-level math problems |
| MATH-500 | `HuggingFaceH4/MATH-500` | Diverse math problems (500 samples) |
| NuminaMath-TIR | `AI-MO/NuminaMath-TIR` | Tool-integrated reasoning traces |

### Model Selection

Models can be specified as:
- **HuggingFace identifiers**: `Qwen/Qwen2.5-3B-Instruct`
- **Local paths**: `/path/to/model/checkpoint`
- **Ray Serve endpoints**: Configured via `base_url` and `model_name` for evo workflow

### Environment Configuration

Common environment parameters:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `env.max_steps` | 1 | Maximum turns per reasoning episode |
| `env.informal_math.enable_python_code` | false | Enable Python interpreter tool |
| `env.informal_math.enable_local_rag` | false | Enable RAG retrieval tool |
| `env.informal_math.enable_verify` | false | Enable verification tool |

Sources: [README.md:56-122]()

---

## Next Steps

After completing these quick start examples:

1. **Explore Advanced Configuration**: See [Workflows](#3) for detailed workflow documentation including algorithm selection, hyperparameter tuning, and distributed training setup.

2. **Customize Environments**: See [Environment System](#5) to understand the environment architecture and create custom environments.

3. **Configure Tools**: See [Tools and Memory Systems](#6) to enable and configure the Python interpreter, RAG retrieval, and verification tools.

4. **Understand Evaluation**: See [Evaluation and Scoring](#7) for details on how solutions are evaluated and rewards are computed.

Sources: [README.md:1-183]()

---