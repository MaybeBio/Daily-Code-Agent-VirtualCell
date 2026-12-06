# RL Workflow - Reinforcement Learning

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphaapollo/__init__.py](alphaapollo/__init__.py)

</details>



## Purpose and Scope

This document describes the **RL (Reinforcement Learning) Workflow** in AlphaApollo, which enables multi-turn reinforcement learning training for language models with tool-augmented environments. The RL workflow trains models through interaction with environments that provide sparse rewards based on solution correctness.

For supervised fine-tuning without RL, see [SFT Workflow](#3.2). For evaluation-only agentic reasoning, see [Test Workflow](#3.1). For self-evolution with policy-verifier architectures, see [Evo Workflow](#3.4).

**Sources:** [README.md:1-183](), [alphaapollo/__init__.py:1-5]()

---

## Overview

The RL workflow implements multi-turn reinforcement learning where agents learn to solve mathematical problems through trial and error. Unlike supervised fine-tuning which learns from fixed trajectories, RL enables the model to explore different reasoning paths and receive reward signals based on final solution correctness.

**Key characteristics:**
- **Multi-turn interaction**: Agents can take multiple reasoning steps per problem
- **Tool integration**: Supports Python code execution, RAG, and verification tools
- **Sparse rewards**: Rewards computed only at terminal states using mathematical evaluation
- **Multiple algorithms**: Supports GRPO, PPO, DAPO, and other RL algorithms
- **Memory-enhanced**: Maintains conversation history across turns

The workflow is exposed through the public API at `alphaapollo.workflows.rl` and can be invoked directly via the `rl` function.

**Sources:** [README.md:36-39](), [README.md:101-106](), [alphaapollo/__init__.py:1-5]()

---

## Workflow Architecture

### High-Level Components

```mermaid
graph TB
    subgraph "Public API"
        RL_API["rl()<br/>(alphaapollo.workflows.rl)"]
    end
    
    subgraph "Configuration Layer"
        MODEL_CFG["model.path<br/>Model configuration"]
        DATA_CFG["preprocess.data_source<br/>Dataset configuration"]
        ALGO_CFG["algorithm.adv_estimator<br/>Algorithm selection"]
        ENV_CFG["env.* parameters<br/>Environment settings"]
    end
    
    subgraph "Core Infrastructure"
        VERL["verl subsystem<br/>(alphaapollo.core.verl)"]
        ENV_FACTORY["make_envs()<br/>Environment factory"]
        ROLLOUT["multi_turn_rollout<br/>Episode collection"]
    end
    
    subgraph "Environment System"
        ENV_MGR["InformalMathTrainingEnvironmentManager"]
        MULTI_ENV["InformalMathTrainingMultiProcessEnv"]
        SINGLE_ENV["InformalMathTrainingEnv"]
    end
    
    subgraph "Training Loop"
        COLLECT["Rollout Collection<br/>Generate episodes"]
        ADVANTAGE["Advantage Estimation<br/>GRPO/PPO/DAPO"]
        UPDATE["Policy Update<br/>Gradient optimization"]
    end
    
    subgraph "Supporting Systems"
        TOOLS["Tool Groups<br/>(python_code, local_rag, verify)"]
        MEMORY["Memory Systems<br/>(Evolving, NDimensional, Simple)"]
        EVAL["Evaluation System<br/>(Qwen2.5-Math)"]
    end
    
    RL_API --> MODEL_CFG
    RL_API --> DATA_CFG
    RL_API --> ALGO_CFG
    RL_API --> ENV_CFG
    
    MODEL_CFG --> VERL
    DATA_CFG --> ENV_FACTORY
    ALGO_CFG --> VERL
    ENV_CFG --> ENV_FACTORY
    
    ENV_FACTORY --> ENV_MGR
    ENV_MGR --> MULTI_ENV
    MULTI_ENV --> SINGLE_ENV
    
    VERL --> COLLECT
    COLLECT --> ADVANTAGE
    ADVANTAGE --> UPDATE
    UPDATE --> COLLECT
    
    SINGLE_ENV --> TOOLS
    SINGLE_ENV --> MEMORY
    SINGLE_ENV --> EVAL
    
    ROLLOUT --> COLLECT
```

**Diagram: RL Workflow Component Architecture**

This diagram shows how the RL workflow integrates configuration, core infrastructure, environments, and the training loop.

**Sources:** [README.md:101-106](), [alphaapollo/__init__.py:1-5]()

---

## RL Algorithms

AlphaApollo supports multiple reinforcement learning algorithms through the `algorithm.adv_estimator` configuration parameter:

| Algorithm | Description | Use Case |
|-----------|-------------|----------|
| **GRPO** | Group Relative Policy Optimization | Default choice; efficient for multi-turn reasoning |
| **PPO** | Proximal Policy Optimization | Standard RL algorithm with clipped objectives |
| **DAPO** | Data-Augmented Policy Optimization | Enhanced with data augmentation strategies |

### Algorithm Selection

The algorithm is configured via the `--algorithm.adv_estimator` parameter:

```bash
python3 -m alphaapollo.workflows.rl \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=HuggingFaceH4/MATH-500 \
  --algorithm.adv_estimator=grpo  # or ppo, dapo
```

All algorithms share the same environment interface but differ in how they compute advantages and perform policy updates within the verl subsystem.

**Sources:** [README.md:36-39](), [README.md:101-106]()

---

## Environment Integration

### Environment Manager Selection

The RL workflow uses `InformalMathTrainingEnvironmentManager` for training scenarios. The environment is created through the factory pattern:

```mermaid
graph LR
    subgraph "Factory Pattern"
        MAKE_ENVS["make_envs()<br/>(environments/__init__.py)"]
        CONFIG["Environment Config<br/>(env.* parameters)"]
    end
    
    subgraph "Manager Layer"
        TRAIN_MGR["InformalMathTrainingEnvironmentManager"]
    end
    
    subgraph "Execution Layer"
        MULTI_PROC["InformalMathTrainingMultiProcessEnv<br/>(Vectorized execution)"]
    end
    
    subgraph "Single Environment"
        BASE_ENV["InformalMathTrainingEnv<br/>(BaseTextEnv)"]
        PROJECTION["Projection Functions<br/>(Parse actions, extract tools)"]
        OBS_BUILD["Observation Builder<br/>(Construct prompts)"]
    end
    
    CONFIG --> MAKE_ENVS
    MAKE_ENVS --> TRAIN_MGR
    TRAIN_MGR --> MULTI_PROC
    MULTI_PROC --> BASE_ENV
    BASE_ENV --> PROJECTION
    BASE_ENV --> OBS_BUILD
```

**Diagram: Environment Creation and Management in RL Workflow**

**Sources:** [README.md:155-157]()

### Multi-Turn Episode Structure

Each RL episode consists of multiple turns where the agent interacts with the environment:

```mermaid
sequenceDiagram
    participant Policy as "Policy Model"
    participant Env as "InformalMathTrainingEnv"
    participant Tools as "InformalMathToolGroup"
    participant Memory as "Memory System"
    participant Eval as "Evaluation (compute_score)"
    
    Note over Policy,Eval: Episode Start
    Env->>Memory: reset()
    Env->>Policy: Initial observation<br/>(question + prompt)
    
    loop Multi-turn (max_steps)
        Policy->>Env: action (text)
        
        alt Action contains tool call
            Env->>Tools: execute_tool()
            Tools-->>Env: tool_result
        end
        
        Env->>Memory: store(obs, action, reward)
        Env->>Memory: fetch(history_length)
        Memory-->>Env: historical_context
        Env->>Env: build_observation(context)
        
        alt Terminal state
            Env->>Eval: compute_score(solution, ground_truth)
            Eval-->>Env: reward (0 or 1)
            Env->>Policy: obs, reward, done=True
        else Continue
            Env->>Policy: obs, reward=0, done=False
        end
    end
    
    Note over Policy,Eval: Episode End (collect trajectory)
```

**Diagram: Multi-Turn RL Episode Execution Flow**

Key characteristics:
- **Sparse rewards**: Non-zero rewards only at terminal states
- **Tool augmentation**: Optional Python code, RAG, verification
- **Memory context**: Historical turns included in observations
- **Episode termination**: Either max_steps reached or solution found

**Sources:** [README.md:32-35]()

---

## Configuration Parameters

### Model Configuration

| Parameter | Description | Example |
|-----------|-------------|---------|
| `--model.path` | HuggingFace model path or local directory | `Qwen/Qwen2.5-3B-Instruct` |
| `--model.partial_pretrain` | Alternative parameter for model specification | Same as above |

### Data Configuration

| Parameter | Description | Example |
|-----------|-------------|---------|
| `--preprocess.data_source` | HuggingFace dataset identifier | `HuggingFaceH4/MATH-500` |
| `--preprocess.module` | Custom data preprocessing module | `alphaapollo.data_preprocess.prepare_custom_data` |
| `--data.path` | Path to preprocessed data | `~/data/custom_data/train.parquet` |

### Algorithm Configuration

| Parameter | Description | Example Values |
|-----------|-------------|----------------|
| `--algorithm.adv_estimator` | RL algorithm selection | `grpo`, `ppo`, `dapo` |

### Environment Configuration

| Parameter | Description | Default |
|-----------|-------------|---------|
| `--env.informal_math.enable_python_code` | Enable Python code execution tool | `false` |
| `--env.informal_math.enable_local_rag` | Enable RAG tool | `false` |
| `--env.max_steps` | Maximum turns per episode | Varies |

**Sources:** [README.md:101-106](), [README.md:56-91]()

---

## Execution Flow

### Complete Training Pipeline

```mermaid
graph TD
    START["Start RL Training"] --> LOAD_DATA["Load Dataset<br/>(preprocess.data_source)"]
    LOAD_DATA --> INIT_MODEL["Initialize Model<br/>(model.path)"]
    INIT_MODEL --> CREATE_ENV["Create Environment<br/>(make_envs)"]
    CREATE_ENV --> INIT_ALGO["Initialize Algorithm<br/>(adv_estimator)"]
    
    INIT_ALGO --> TRAIN_LOOP{"Training Loop"}
    
    TRAIN_LOOP --> ROLLOUT["Collect Rollouts<br/>(multi_turn_rollout)"]
    ROLLOUT --> GEN_ACTIONS["Generate Actions<br/>(Policy forward)"]
    GEN_ACTIONS --> EXEC_TOOLS["Execute Tools<br/>(if enabled)"]
    EXEC_TOOLS --> UPDATE_MEM["Update Memory<br/>(store history)"]
    UPDATE_MEM --> BUILD_OBS["Build Observation<br/>(with context)"]
    BUILD_OBS --> CHECK_DONE{"Episode Done?"}
    
    CHECK_DONE -->|"No"| GEN_ACTIONS
    CHECK_DONE -->|"Yes"| COMPUTE_REW["Compute Reward<br/>(Qwen2.5-Math eval)"]
    
    COMPUTE_REW --> COLLECT_TRAJ["Collect Trajectory"]
    COLLECT_TRAJ --> ENOUGH{"Enough<br/>Episodes?"}
    
    ENOUGH -->|"No"| ROLLOUT
    ENOUGH -->|"Yes"| COMPUTE_ADV["Compute Advantages<br/>(GRPO/PPO/DAPO)"]
    
    COMPUTE_ADV --> UPDATE_POLICY["Update Policy<br/>(Gradient step)"]
    UPDATE_POLICY --> SAVE_CKPT["Save Checkpoint"]
    SAVE_CKPT --> CONVERGED{"Converged?"}
    
    CONVERGED -->|"No"| TRAIN_LOOP
    CONVERGED -->|"Yes"| END["Training Complete"]
```

**Diagram: Complete RL Training Pipeline**

**Sources:** [README.md:101-106]()

---

## Tool-Integrated RL Training

### Enabling Tools

Tools can be enabled during RL training to augment agent capabilities:

```bash
# RL with Python code execution
python3 -m alphaapollo.workflows.rl \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=HuggingFaceH4/MATH-500 \
  --algorithm.adv_estimator=grpo \
  --env.informal_math.enable_python_code=true \
  --env.max_steps=4

# RL with RAG (requires RAG service setup)
python3 -m alphaapollo.workflows.rl \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=HuggingFaceH4/MATH-500 \
  --algorithm.adv_estimator=grpo \
  --env.informal_math.enable_local_rag=true \
  --env.max_steps=4
```

### Tool Execution in RL Context

```mermaid
graph TB
    subgraph "Agent Action Generation"
        POLICY["Policy Model Output"]
        PARSE["Action Projection<br/>(Parse XML tags)"]
    end
    
    subgraph "Tool System"
        DETECT["Detect Tool Call"]
        PYTHON["python_code<br/>(Execute code)"]
        RAG["local_rag<br/>(Retrieve knowledge)"]
        VERIFY["informalmath_verify<br/>(Check solution)"]
    end
    
    subgraph "State Update"
        APPEND["Append to Chat History"]
        MEMORY_STORE["Store in Memory System"]
        OBS_REBUILD["Rebuild Observation<br/>(with tool results)"]
    end
    
    subgraph "Reward Signal"
        TERMINAL{"Terminal<br/>State?"}
        EVAL["Evaluate Solution<br/>(compute_score)"]
        REWARD["Assign Reward<br/>(0 or 1)"]
    end
    
    POLICY --> PARSE
    PARSE --> DETECT
    
    DETECT --> PYTHON
    DETECT --> RAG
    DETECT --> VERIFY
    
    PYTHON --> APPEND
    RAG --> APPEND
    VERIFY --> APPEND
    
    APPEND --> MEMORY_STORE
    MEMORY_STORE --> OBS_REBUILD
    
    OBS_REBUILD --> TERMINAL
    TERMINAL -->|"Yes"| EVAL
    TERMINAL -->|"No"| POLICY
    EVAL --> REWARD
```

**Diagram: Tool Execution and State Update in RL Episodes**

Tools enhance the agent's ability to solve complex problems by providing computational capabilities (Python), knowledge access (RAG), and verification (informalmath_verify). All tool interactions are recorded in memory and included in subsequent observations.

**Sources:** [README.md:44-47](), [README.md:164-165]()

---

## Memory Systems in RL

The RL workflow supports three memory configurations for managing conversation history:

| Memory Type | Class | Behavior | Use Case |
|-------------|-------|----------|----------|
| **Evolving** | `EvolvingMemory` | Sorted by score | Prioritize high-reward trajectories |
| **N-Dimensional** | `NDimensionalMemory` | Complexity × Performance matrix | Balance exploration and exploitation |
| **Simple** | `SimpleMemory` | FIFO queue | Basic chronological history |

Memory configuration affects how historical context is presented to the policy during training, influencing exploration patterns and learning efficiency.

For detailed memory system documentation, see [Memory Systems](#6.2).

**Sources:** Based on high-level architecture diagrams

---

## Example Usage Patterns

### Basic RL Training

```bash
# Standard GRPO training on MATH-500
python3 -m alphaapollo.workflows.rl \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=HuggingFaceH4/MATH-500 \
  --algorithm.adv_estimator=grpo
```

### Tool-Augmented RL

```bash
# RL with Python execution and extended episodes
python3 -m alphaapollo.workflows.rl \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=HuggingFaceH4/MATH-500 \
  --algorithm.adv_estimator=grpo \
  --env.informal_math.enable_python_code=true \
  --env.max_steps=6
```

### Custom Dataset RL

```bash
# First prepare custom data
python3 -m alphaapollo.data_preprocess.prepare_custom_data \
  --data_source=custom/dataset \
  --output_path=~/data/custom_rl/train.parquet

# Then run RL training
python3 -m alphaapollo.workflows.rl \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.module=alphaapollo.data_preprocess.prepare_custom_data \
  --data.path=~/data/custom_rl/train.parquet \
  --algorithm.adv_estimator=ppo
```

**Sources:** [README.md:101-106](), [README.md:56-91]()

---

## Integration with Core Systems

### Verl Subsystem

The RL workflow relies on the verl subsystem for:
- **Distributed training**: Multi-GPU and multi-node RL execution
- **Algorithm implementations**: GRPO, PPO, DAPO algorithms
- **Policy updates**: Efficient gradient computation and optimization
- **DataProto handling**: Type-safe data passing between components

For details on module aliasing and compatibility patches, see [Module Aliasing System](#4.1) and [Compatibility and Patching Layer](#4.2).

### Environment Factory

The `make_envs()` factory function creates appropriate environment managers based on configuration:

```python
# Simplified conceptual flow (not actual code)
# In alphaapollo/core/environments/__init__.py
def make_envs(config):
    if config.mode == 'training':
        return InformalMathTrainingEnvironmentManager(config)
    elif config.mode == 'evolving':
        return InformalMathEvolvingEnvironmentManager(config)
```

The RL workflow always uses `InformalMathTrainingEnvironmentManager` since it operates in training mode.

For detailed environment system documentation, see [Environment System](#5).

**Sources:** [README.md:134-151]()

---

## Evaluation and Rewards

### Reward Computation

Rewards are computed at terminal states using the Qwen2.5-Math evaluation system:

```mermaid
graph LR
    subgraph "Terminal State Detection"
        FINAL_OBS["Final Observation<br/>(Agent's solution)"]
        EXTRACT["Extract Solution<br/>(Parse answer)"]
    end
    
    subgraph "Answer Processing"
        NORMALIZE["Normalize Answer<br/>(Remove formatting)"]
        BOXED["Extract Boxed Content<br/>(LaTeX handling)"]
    end
    
    subgraph "Comparison"
        SYMBOLIC["Symbolic Equality Check<br/>(SymPy)"]
        NUMERIC["Numerical Comparison<br/>(Float tolerance)"]
        STRING["String Matching<br/>(Case-insensitive)"]
    end
    
    subgraph "Reward Assignment"
        CORRECT["Match Found"]
        INCORRECT["No Match"]
        REWARD_1["Reward = 1"]
        REWARD_0["Reward = 0"]
    end
    
    FINAL_OBS --> EXTRACT
    EXTRACT --> NORMALIZE
    NORMALIZE --> BOXED
    
    BOXED --> SYMBOLIC
    BOXED --> NUMERIC
    BOXED --> STRING
    
    SYMBOLIC --> CORRECT
    NUMERIC --> CORRECT
    STRING --> CORRECT
    
    SYMBOLIC -.-> INCORRECT
    NUMERIC -.-> INCORRECT
    STRING -.-> INCORRECT
    
    CORRECT --> REWARD_1
    INCORRECT --> REWARD_0
```

**Diagram: Reward Computation Pipeline**

The evaluation system employs multiple comparison strategies to handle different answer formats (symbolic expressions, numerical values, text answers).

For detailed evaluation documentation, see [Qwen2.5-Math Evaluation](#7.1) and [Mathematical Answer Comparison](#7.2).

**Sources:** Based on evaluation system described in high-level diagrams

---

## Differences from Other Workflows

| Aspect | RL Workflow | SFT Workflow | Test Workflow | Evo Workflow |
|--------|-------------|--------------|---------------|--------------|
| **Purpose** | Train via reinforcement | Train via supervision | Evaluate only | Self-improve via feedback |
| **Reward Signal** | Sparse (terminal only) | Dense (per-token loss) | N/A (metrics only) | Verifier feedback |
| **Exploration** | Policy-driven | None (fixed data) | Greedy/sampling | Iterative refinement |
| **Environment** | Training environments | Training environments | Training/evolving | Evolving environments |
| **Output** | Trained model | Fine-tuned model | Evaluation results | Evolved solutions |
| **Algorithm** | GRPO/PPO/DAPO | Supervised loss | N/A | Policy-verifier loop |

**Sources:** [README.md:32-43](), [alphaapollo/__init__.py:1-5]()

---

## Code Entry Points

### Main Workflow Function

- **Module**: `alphaapollo.workflows.rl`
- **Function**: `rl()`
- **Exported via**: [alphaapollo/__init__.py:1-5]()

### Invocation

```bash
# Command-line invocation
python3 -m alphaapollo.workflows.rl [OPTIONS]

# Programmatic invocation (conceptual)
from alphaapollo import rl
rl(model_path="...", data_source="...", algorithm="grpo")
```

### Related Environment Code

- **Training Environment**: [alphaapollo/core/environments/informal_math_training/]()
- **Prompts**: [alphaapollo/core/environments/prompts/informal_math_training.py]()
- **Tools**: [alphaapollo/core/tools/python_code.py](), [alphaapollo/core/tools/rag/]()

**Sources:** [README.md:101-106](), [README.md:155-165](), [alphaapollo/__init__.py:1-5]()

---