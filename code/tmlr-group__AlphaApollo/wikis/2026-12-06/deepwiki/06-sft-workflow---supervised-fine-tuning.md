# SFT Workflow - Supervised Fine-tuning

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphaapollo/__init__.py](alphaapollo/__init__.py)

</details>



## Purpose and Scope

This page documents the **Supervised Fine-tuning (SFT) workflow** in AlphaApollo, which enables multi-turn supervised fine-tuning of language models for agentic reasoning tasks. The SFT workflow trains models to perform iterative, tool-augmented reasoning by learning from demonstration trajectories that include tool interactions and multi-step reasoning paths.

For information about:
- Testing trained models with agentic reasoning, see [Test Workflow](#3.1)
- Reinforcement learning-based training, see [RL Workflow](#3.3)
- Self-evolution approaches, see [Evo Workflow](#3.4)
- Environment system details, see [Environment System](#5)

## Overview

The SFT workflow trains language models using supervised learning on multi-turn conversation trajectories. Unlike traditional single-turn fine-tuning, this workflow enables models to learn complex reasoning patterns that involve:

- **Multi-turn interactions**: Models learn to reason across multiple conversation turns
- **Tool integration**: Training on trajectories that include tool calls (Python execution, RAG retrieval)
- **Memory-augmented reasoning**: Learning to maintain and utilize conversation context
- **Iterative refinement**: Training on demonstrations of iterative problem-solving

The workflow is exposed through the public API and can be invoked via command-line or programmatically.

**Sources:** [README.md:36-38](), [alphaapollo/__init__.py:1]()

## Workflow Entry Point

The SFT workflow is accessible through the `alphaapollo.workflows.sft` module, which is exposed in the package's public API.

```mermaid
graph LR
    USER["User / Script"]
    CLI["python -m alphaapollo.workflows.sft"]
    API["alphaapollo.sft()"]
    WORKFLOW["SFT Workflow Implementation"]
    
    USER -->|"command-line"| CLI
    USER -->|"programmatic"| API
    CLI --> WORKFLOW
    API --> WORKFLOW
    
    WORKFLOW -->|"uses"| ENV["Environment Manager"]
    WORKFLOW -->|"uses"| CORE["Core Infrastructure"]
```

**Diagram: SFT Workflow Entry Points**

The workflow can be invoked in two ways:
1. **Command-line**: `python3 -m alphaapollo.workflows.sft`
2. **Programmatic**: `import alphaapollo; alphaapollo.sft(...)`

**Sources:** [alphaapollo/__init__.py:1](), [README.md:95-99]()

## Architecture Integration

The SFT workflow integrates with AlphaApollo's core infrastructure through the environment management system and the verl subsystem.

```mermaid
graph TB
    subgraph "SFT Workflow Layer"
        SFT_MAIN["sft workflow"]
        CONFIG["Configuration Parser"]
        DATA_PREP["Data Preprocessing"]
    end
    
    subgraph "Core Infrastructure"
        ENV_MGR["EnvironmentManagerBase<br/>(make_envs factory)"]
        VERL["verl subsystem<br/>(aliasing & patching)"]
        TOOLS["InformalMathToolGroup"]
        MEMORY["Memory Systems"]
    end
    
    subgraph "Training Environment"
        TRAIN_ENV["InformalMathTrainingEnvironmentManager"]
        MULTI_ENV["InformalMathTrainingMultiProcessEnv"]
        SINGLE_ENV["InformalMathTrainingEnv"]
    end
    
    subgraph "Model Layer"
        BASE_MODEL["Base Model<br/>(e.g., Qwen2.5-3B-Instruct)"]
        FINETUNED["Fine-tuned Model"]
    end
    
    SFT_MAIN --> CONFIG
    SFT_MAIN --> DATA_PREP
    SFT_MAIN --> ENV_MGR
    SFT_MAIN --> VERL
    
    ENV_MGR -->|"instantiates"| TRAIN_ENV
    TRAIN_ENV -->|"manages"| MULTI_ENV
    MULTI_ENV -->|"vectorized"| SINGLE_ENV
    
    SINGLE_ENV -->|"uses"| TOOLS
    SINGLE_ENV -->|"uses"| MEMORY
    
    SFT_MAIN -->|"loads"| BASE_MODEL
    SFT_MAIN -->|"produces"| FINETUNED
```

**Diagram: SFT Workflow Architecture Integration**

The SFT workflow orchestrates multiple components:
- **Configuration parsing** to set up training parameters
- **Data preprocessing** to prepare training datasets
- **Environment management** via the factory pattern
- **verl subsystem** for distributed training infrastructure
- **Training environments** that provide multi-turn interaction interfaces

**Sources:** [README.md:95-99](), [README.md:134-152]()

## Execution Flow

The SFT workflow follows a structured execution pattern from initialization to model checkpointing.

```mermaid
sequenceDiagram
    participant User
    participant SFT_Workflow as "SFT Workflow"
    participant DataPrep as "Data Preprocessing"
    participant EnvFactory as "make_envs Factory"
    participant EnvMgr as "TrainingEnvironmentManager"
    participant VERL as "verl Training System"
    participant Model as "Language Model"
    
    User->>SFT_Workflow: "Launch with config"
    SFT_Workflow->>DataPrep: "preprocess.data_source"
    DataPrep-->>SFT_Workflow: "Prepared dataset"
    
    SFT_Workflow->>EnvFactory: "Create training environment"
    EnvFactory->>EnvMgr: "Instantiate InformalMathTrainingEnvironmentManager"
    EnvMgr-->>SFT_Workflow: "Environment manager ready"
    
    SFT_Workflow->>Model: "Load base model (model.partial_pretrain)"
    Model-->>SFT_Workflow: "Model loaded"
    
    loop "Multi-turn Training Loop"
        SFT_Workflow->>EnvMgr: "reset() with training sample"
        EnvMgr-->>SFT_Workflow: "Initial observation"
        
        loop "Per-turn Training"
            SFT_Workflow->>Model: "Forward pass on observation"
            Model-->>SFT_Workflow: "Generated action"
            SFT_Workflow->>EnvMgr: "step(action)"
            EnvMgr-->>SFT_Workflow: "next_obs, reward, done"
            SFT_Workflow->>VERL: "Accumulate training data"
        end
        
        SFT_Workflow->>VERL: "Compute loss & backprop"
        VERL-->>SFT_Workflow: "Updated weights"
    end
    
    SFT_Workflow->>Model: "Save fine-tuned checkpoint"
    Model-->>User: "Fine-tuned model"
```

**Diagram: SFT Workflow Execution Sequence**

The execution flow involves:
1. **Initialization**: Load configuration, preprocess data, create environments
2. **Environment setup**: Instantiate training environment managers
3. **Model loading**: Load the base model specified in configuration
4. **Training loop**: Iterate through multi-turn episodes with supervised signals
5. **Checkpointing**: Save the fine-tuned model

**Sources:** [README.md:95-99]()

## Configuration Parameters

The SFT workflow accepts configuration through command-line arguments organized into namespaced groups.

| Parameter Group | Key Parameter | Description | Example Value |
|----------------|---------------|-------------|---------------|
| `model` | `partial_pretrain` | Base model path or HuggingFace identifier | `Qwen/Qwen2.5-3B-Instruct` |
| `preprocess` | `data_source` | Dataset source identifier | `AI-MO/NuminaMath-TIR` |
| `preprocess` | `module` | Data preprocessing module | `alphaapollo.data_preprocess.prepare_*` |
| `data` | `path` | Local path for preprocessed data | `~/data/sft_data/train.parquet` |
| `env` | `max_steps` | Maximum reasoning steps per episode | `4` (default) |
| `env.informal_math` | `enable_python_code` | Enable Python code execution tool | `true` / `false` |
| `env.informal_math` | `enable_local_rag` | Enable RAG retrieval tool | `true` / `false` |

### Example Configuration

```bash
python3 -m alphaapollo.workflows.sft \
  --model.partial_pretrain=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=AI-MO/NuminaMath-TIR \
  --env.max_steps=4 \
  --env.informal_math.enable_python_code=true \
  --env.informal_math.enable_local_rag=false
```

**Sources:** [README.md:95-99](), [README.md:56-69]()

## Dataset Requirements and Preprocessing

The SFT workflow requires datasets containing multi-turn reasoning trajectories. The data preprocessing pipeline transforms raw datasets into the format expected by training environments.

```mermaid
graph LR
    subgraph "Data Sources"
        RAW["Raw Dataset<br/>(e.g., AI-MO/NuminaMath-TIR)"]
    end
    
    subgraph "Preprocessing Pipeline"
        PREP_MODULE["Data Preprocessing Module<br/>(alphaapollo.data_preprocess)"]
        EXTRACT["Extract Questions & Solutions"]
        FORMAT["Format Multi-turn Trajectories"]
        VALIDATE["Validate Tool Calls & Answers"]
    end
    
    subgraph "Processed Data"
        PARQUET["Parquet File<br/>(data.path)"]
        SCHEMA["Schema:<br/>- question<br/>- ground_truth<br/>- trajectory<br/>- metadata"]
    end
    
    RAW -->|"preprocess.data_source"| PREP_MODULE
    PREP_MODULE --> EXTRACT
    EXTRACT --> FORMAT
    FORMAT --> VALIDATE
    VALIDATE --> PARQUET
    PARQUET --> SCHEMA
```

**Diagram: Data Preprocessing Pipeline**

### Expected Dataset Schema

Training datasets should include:
- **question**: The problem statement or query
- **ground_truth**: The correct answer for evaluation
- **trajectory**: Multi-turn conversation including tool calls (if applicable)
- **metadata**: Additional context (difficulty, topic, etc.)

**Sources:** [README.md:95-99](), [README.md:128-131]()

## Multi-turn Training Process

The SFT workflow trains models on multi-turn interaction sequences, where each sequence represents a complete reasoning episode.

```mermaid
graph TB
    subgraph "Episode Structure"
        RESET["reset(question, ground_truth)"]
        OBS1["Observation 1<br/>(Initial prompt)"]
        ACTION1["Action 1<br/>(Model response)"]
        OBS2["Observation 2<br/>(Tool result + context)"]
        ACTION2["Action 2<br/>(Next reasoning step)"]
        OBS_N["Observation N<br/>(Final context)"]
        ACTION_N["Action N<br/>(Final answer)"]
        TERMINAL["Terminal State<br/>(Reward computation)"]
    end
    
    subgraph "Training Signal"
        LOSS["Cross-entropy Loss"]
        GT_TRAJ["Ground-truth Trajectory"]
        BACKPROP["Backpropagation"]
    end
    
    RESET --> OBS1
    OBS1 --> ACTION1
    ACTION1 --> OBS2
    OBS2 --> ACTION2
    ACTION2 --> OBS_N
    OBS_N --> ACTION_N
    ACTION_N --> TERMINAL
    
    ACTION1 -->|"supervised signal"| GT_TRAJ
    ACTION2 -->|"supervised signal"| GT_TRAJ
    ACTION_N -->|"supervised signal"| GT_TRAJ
    
    GT_TRAJ --> LOSS
    LOSS --> BACKPROP
```

**Diagram: Multi-turn Training Episode**

### Training Procedure

1. **Episode Reset**: Environment initialized with a training question
2. **Multi-turn Generation**: Model generates actions for each turn
3. **Supervision**: Actions are compared against ground-truth trajectory
4. **Loss Computation**: Cross-entropy loss calculated for each turn
5. **Optimization**: Model weights updated via backpropagation

The training process uses supervised signals at each turn, enabling the model to learn both:
- **Tool usage patterns**: When and how to invoke tools
- **Reasoning strategies**: Multi-step problem decomposition
- **Context utilization**: Leveraging historical conversation and tool outputs

**Sources:** [README.md:36-38]()

## Tool Integration During Training

When tool-enabled training is configured, the SFT workflow trains models to generate appropriate tool calls within their responses.

```mermaid
graph TB
    subgraph "Model Output"
        RESPONSE["Model Response Text"]
        PROJECTION["Projection Function<br/>(Parse XML-like tags)"]
        TOOL_CALL["Extracted Tool Call<br/>e.g., <python_code>...</python_code>"]
        TEXT_CONTENT["Regular Text Content"]
    end
    
    subgraph "Tool Execution"
        TOOL_GROUP["InformalMathToolGroup"]
        PYTHON["python_code tool"]
        RAG["local_rag tool"]
        RESULT["Tool Execution Result"]
    end
    
    subgraph "Next Observation"
        CONTEXT["Conversation Context"]
        TOOL_OUTPUT["Tool Output"]
        MEMORY["Memory System<br/>(Historical interactions)"]
        NEXT_OBS["Next Observation Prompt"]
    end
    
    RESPONSE --> PROJECTION
    PROJECTION --> TOOL_CALL
    PROJECTION --> TEXT_CONTENT
    
    TOOL_CALL --> TOOL_GROUP
    TOOL_GROUP --> PYTHON
    TOOL_GROUP --> RAG
    PYTHON --> RESULT
    RAG --> RESULT
    
    TEXT_CONTENT --> CONTEXT
    RESULT --> TOOL_OUTPUT
    CONTEXT --> NEXT_OBS
    TOOL_OUTPUT --> NEXT_OBS
    MEMORY --> NEXT_OBS
```

**Diagram: Tool-Integrated Training Flow**

### Tool Configuration for SFT

Tools are enabled via environment configuration:
- `env.informal_math.enable_python_code=true`: Enables Python code execution
- `env.informal_math.enable_local_rag=false`: Disables RAG retrieval

During training, the model learns to:
1. Generate tool calls with correct syntax
2. Interpret tool execution results
3. Continue reasoning based on tool outputs

**Sources:** [README.md:95-99](), [README.md:163-165]()

## Memory Systems in SFT

The training environment maintains conversation history through configurable memory systems, which affect how observations are constructed during training.

| Memory Type | Behavior | Use Case |
|-------------|----------|----------|
| `SimpleMemory` | FIFO buffer, no sorting | Basic sequential history |
| `EvolvingMemory` | Sorted by reward/score | Prioritize successful trajectories |
| `NDimensionalMemory` | 2D indexing (complexity × performance) | Diverse trajectory sampling |

The memory system stores and retrieves:
- Previous observations and actions
- Tool execution results
- Intermediate rewards (if computed)
- Metadata for trajectory analysis

For detailed memory system documentation, see [Memory Systems](#6.2).

**Sources:** [README.md:134-152]()

## Environment Manager for SFT

The SFT workflow uses `InformalMathTrainingEnvironmentManager` to orchestrate multi-turn training interactions.

```mermaid
graph TB
    subgraph "Environment Manager"
        MGR["InformalMathTrainingEnvironmentManager"]
        RESET_FN["reset(question, ground_truth)"]
        STEP_FN["step(action)"]
        EVAL_FN["evaluate_success()"]
    end
    
    subgraph "Vectorized Environments"
        MULTI_ENV["InformalMathTrainingMultiProcessEnv"]
        ENV1["InformalMathTrainingEnv (Process 1)"]
        ENV2["InformalMathTrainingEnv (Process 2)"]
        ENV_N["InformalMathTrainingEnv (Process N)"]
    end
    
    subgraph "Base Environment Interface"
        BASE["BaseTextEnv"]
        TEXT_IN["text_in: str"]
        TEXT_OUT["text_out: str"]
    end
    
    MGR --> RESET_FN
    MGR --> STEP_FN
    MGR --> EVAL_FN
    
    MGR -->|"manages"| MULTI_ENV
    MULTI_ENV -->|"parallelizes"| ENV1
    MULTI_ENV -->|"parallelizes"| ENV2
    MULTI_ENV -->|"parallelizes"| ENV_N
    
    ENV1 -.->|"inherits"| BASE
    ENV2 -.->|"inherits"| BASE
    ENV_N -.->|"inherits"| BASE
    
    BASE --> TEXT_IN
    BASE --> TEXT_OUT
```

**Diagram: Environment Manager Architecture for SFT**

The environment manager provides:
- **Vectorization**: Parallel training across multiple environment instances
- **Multi-process execution**: Efficient CPU utilization during tool execution
- **Text-based interface**: String input/output for language model integration
- **Automatic evaluation**: Success metrics computed at episode termination

For detailed environment documentation, see [Informal Math Training Environment](#5.3).

**Sources:** [README.md:155-157]()

## Output and Model Checkpointing

The SFT workflow produces a fine-tuned language model checkpoint that can be used for:
- Inference via the test workflow
- Further training via RL workflow
- Deployment as a policy model in evolution workflow

### Output Structure

```
output_directory/
├── checkpoint-{step}/
│   ├── pytorch_model.bin
│   ├── config.json
│   ├── tokenizer_config.json
│   ├── special_tokens_map.json
│   └── tokenizer.json
├── training_logs/
│   ├── tensorboard_events
│   └── metrics.json
└── final_model/
    └── (same structure as checkpoint)
```

### Using Fine-tuned Models

The fine-tuned model can be loaded for evaluation:

```bash
python3 -m alphaapollo.workflows.test \
  --model.path=/path/to/checkpoint-{step} \
  --preprocess.data_source=math-ai/aime24
```

Or used as initialization for RL training:

```bash
python3 -m alphaapollo.workflows.rl \
  --model.path=/path/to/checkpoint-{step} \
  --preprocess.data_source=HuggingFaceH4/MATH-500
```

**Sources:** [README.md:95-106]()

## Integration with verl Subsystem

The SFT workflow leverages the `verl` subsystem for distributed training infrastructure. The verl integration provides:

- **Module aliasing**: Ensures consistent import paths across training components
- **DataProto compatibility**: Handles data protocol objects across distributed workers
- **Worker group management**: Coordinates parallel training processes
- **Type guard patching**: Maintains type safety across module boundaries

The compatibility layer ensures that SFT training can seamlessly integrate with the broader AlphaApollo infrastructure while using verl's distributed training capabilities.

For detailed information on the verl subsystem, see [Module Aliasing System](#4.1) and [Compatibility and Patching Layer](#4.2).

**Sources:** [README.md:168-169]()

## Comparison with Other Workflows

| Aspect | SFT Workflow | RL Workflow | Test Workflow |
|--------|--------------|-------------|---------------|
| **Training Signal** | Supervised (ground-truth trajectory) | Reward-based (environment feedback) | N/A (evaluation only) |
| **Optimization** | Cross-entropy loss | Policy gradient algorithms | N/A |
| **Data Requirements** | Demonstration trajectories | Questions with ground-truth answers | Test dataset |
| **Tool Usage** | Learned from demonstrations | Learned through exploration | Configured for inference |
| **Output** | Fine-tuned model | RL-optimized model | Evaluation metrics |
| **Use Case** | Bootstrapping from demonstrations | Improving via interaction | Model evaluation |

The SFT workflow is typically used as the first stage in a multi-stage training pipeline:
1. **SFT**: Learn basic reasoning patterns from demonstrations
2. **RL**: Refine through environmental interaction
3. **Test**: Evaluate final performance

**Sources:** [README.md:32-42]()

## Summary

The SFT workflow provides supervised fine-tuning for multi-turn agentic reasoning:

- **Multi-turn training**: Models learn to reason across multiple conversation turns
- **Tool integration**: Training on trajectories with tool calls and executions
- **Memory-augmented**: Leverages conversation history for context-aware generation
- **Environment-based**: Uses the same environment abstraction as RL and test workflows
- **verl-powered**: Distributed training infrastructure for efficient scaling

The workflow integrates seamlessly with AlphaApollo's environment system, tool groups, and memory management, enabling models to learn complex reasoning strategies from demonstration data.

**Sources:** [README.md:1-183](), [alphaapollo/__init__.py:1]()

---