# Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [LICENSE](LICENSE)
- [Notice.txt](Notice.txt)
- [README.md](README.md)
- [alphaapollo/__init__.py](alphaapollo/__init__.py)

</details>



## Purpose and Scope

This page provides a comprehensive introduction to AlphaApollo, explaining its purpose as an agentic reasoning framework, its core paradigms, and its high-level architecture. This overview maps system concepts to concrete code entities and establishes context for deeper exploration of specific subsystems.

For installation instructions and initial setup, see [Getting Started](#2). For detailed documentation of individual workflows, see [Workflows](#3). For implementation details of specific components, see [Core Architecture](#4), [Environment System](#5), and [Tools and Memory Systems](#6).

**Sources:** [README.md:1-183](), [alphaapollo/__init__.py:1-5]()

## What is AlphaApollo?

AlphaApollo is an agentic reasoning framework designed to orchestrate multiple models and tools for iterative, verifiable, and self-evolving reasoning. The system addresses the challenge of enabling large language models (LLMs) to perform complex multi-step reasoning tasks that require tool integration, memory management, and iterative refinement.

The framework supports three primary paradigms:

| Paradigm | Description | Primary Use Case |
|----------|-------------|------------------|
| **Tool-Integrated Reasoning** | LLM reasoning augmented with external tools (Python execution, RAG) | Evaluation and inference on complex problems |
| **Agentic Post-Training** | Multi-turn supervised fine-tuning (SFT) and reinforcement learning (RL) | Training models to improve reasoning capabilities |
| **Agentic Self-Evolution** | Multi-round solution refinement using policy and verifier models | Iterative improvement of solutions without human feedback |

The system is built on a modular architecture that separates workflows, environments, tools, and memory systems, enabling easy customization and extension for different reasoning tasks.

**Sources:** [README.md:1-11](), [README.md:31-43]()

## Core Workflows and Entry Points

AlphaApollo exposes four primary workflows through its public API. Each workflow corresponds to a specific paradigm and use case:

```mermaid
graph TB
    subgraph "Public API (alphaapollo/__init__.py)"
        API["alphaapollo package"]
        TEST_FN["test()"]
        SFT_FN["sft()"]
        RL_FN["rl()"]
        EVO_FN["evo()"]
    end
    
    subgraph "Workflow Implementations"
        TEST_WF["alphaapollo/workflows/test<br/>Agentic reasoning evaluation"]
        SFT_WF["alphaapollo/workflows/sft<br/>Multi-turn supervised fine-tuning"]
        RL_WF["alphaapollo/workflows/rl<br/>Multi-turn reinforcement learning"]
        EVO_WF["alphaapollo/workflows/evo<br/>Self-evolution with policy/verifier"]
    end
    
    subgraph "Shared Infrastructure"
        CORE["alphaapollo/core<br/>Core systems and utilities"]
        ENV["alphaapollo/core/environments<br/>Training and evolving environments"]
        TOOLS["alphaapollo/core/tools<br/>Python, RAG, verification"]
    end
    
    API --> TEST_FN
    API --> SFT_FN
    API --> RL_FN
    API --> EVO_FN
    
    TEST_FN -.->|"implements"| TEST_WF
    SFT_FN -.->|"implements"| SFT_WF
    RL_FN -.->|"implements"| RL_WF
    EVO_FN -.->|"implements"| EVO_WF
    
    TEST_WF --> CORE
    SFT_WF --> CORE
    RL_WF --> CORE
    EVO_WF --> CORE
    
    CORE --> ENV
    CORE --> TOOLS
```

### Workflow Descriptions

| Workflow | Module Path | CLI Entry Point | Purpose |
|----------|-------------|-----------------|---------|
| `test` | `alphaapollo.workflows.test` | `python3 -m alphaapollo.workflows.test` | Evaluate models on reasoning tasks with optional tool integration |
| `sft` | `alphaapollo.workflows.sft` | `python3 -m alphaapollo.workflows.sft` | Train models using multi-turn supervised fine-tuning |
| `rl` | `alphaapollo.workflows.rl` | `python3 -m alphaapollo.workflows.rl` | Train models using reinforcement learning algorithms (GRPO, PPO, DAPO) |
| `evo` | `alphaapollo.workflows.evo` | `python3 -m alphaapollo.workflows.evo` | Iteratively refine solutions using policy and verifier models |

For detailed information on each workflow, including configuration options and execution patterns, see [Workflows](#3).

**Sources:** [alphaapollo/__init__.py:1-5](), [README.md:49-122]()

## System Architecture Overview

The following diagram illustrates the high-level architecture of AlphaApollo, mapping system components to their actual file paths and package structure:

```mermaid
graph TB
    subgraph "Data Layer"
        PREPROCESS["alphaapollo/data_preprocess/<br/>Dataset preparation modules"]
        DATASETS["External datasets<br/>(HuggingFace, custom)"]
    end
    
    subgraph "Workflow Layer"
        W_TEST["alphaapollo/workflows/test"]
        W_SFT["alphaapollo/workflows/sft"]
        W_RL["alphaapollo/workflows/rl"]
        W_EVO["alphaapollo/workflows/evo"]
        W_API["alphaapollo/workflows/api.py<br/>Public function exports"]
    end
    
    subgraph "Core Infrastructure Layer"
        CORE_INIT["alphaapollo/core/__init__.py<br/>Module aliasing & patching"]
        GENERATION["alphaapollo/core/generation/<br/>verl subsystem integration"]
    end
    
    subgraph "Environment Layer"
        ENV_FACTORY["make_envs()<br/>Environment factory"]
        ENV_BASE["EnvironmentManagerBase<br/>Abstract interface"]
        ENV_TRAIN["informal_math_training/<br/>Training environment"]
        ENV_EVOLVE["informal_math_evolving/<br/>Evolving environment"]
    end
    
    subgraph "Tool and Memory Layer"
        TOOLS_GROUP["InformalMathToolGroup<br/>Tool orchestration"]
        TOOL_PYTHON["alphaapollo/core/tools/python_code.py"]
        TOOL_RAG["alphaapollo/core/tools/rag/"]
        TOOL_VERIFY["informalmath_verify tool"]
        
        MEMORY["alphaapollo/core/environments/memory/"]
        MEM_EVOLVING["EvolvingMemory"]
        MEM_NDIM["NDimensionalMemory"]
        MEM_SIMPLE["SimpleMemory"]
    end
    
    DATASETS --> PREPROCESS
    PREPROCESS --> W_TEST
    PREPROCESS --> W_SFT
    PREPROCESS --> W_RL
    PREPROCESS --> W_EVO
    
    W_TEST --> W_API
    W_SFT --> W_API
    W_RL --> W_API
    W_EVO --> W_API
    
    W_API --> CORE_INIT
    CORE_INIT --> GENERATION
    GENERATION --> ENV_FACTORY
    
    ENV_FACTORY --> ENV_BASE
    ENV_BASE --> ENV_TRAIN
    ENV_BASE --> ENV_EVOLVE
    
    ENV_TRAIN --> TOOLS_GROUP
    ENV_EVOLVE --> TOOLS_GROUP
    
    TOOLS_GROUP --> TOOL_PYTHON
    TOOLS_GROUP --> TOOL_RAG
    TOOLS_GROUP --> TOOL_VERIFY
    
    ENV_TRAIN --> MEMORY
    ENV_EVOLVE --> MEMORY
    
    MEMORY --> MEM_EVOLVING
    MEMORY --> MEM_NDIM
    MEMORY --> MEM_SIMPLE
```

### Architecture Layers

**Data Layer**: Handles dataset preparation and loading. The `alphaapollo/data_preprocess/` package contains modules for preparing data from various sources, including HuggingFace datasets and custom formats. See [Getting Started](#2) for data preparation details.

**Workflow Layer**: Implements the four primary workflows exposed through `alphaapollo/workflows/api.py`. Each workflow module can be executed as a standalone script via `python3 -m alphaapollo.workflows.<workflow_name>`.

**Core Infrastructure Layer**: Provides foundational systems including the `verl` subsystem integration and module aliasing. The `alphaapollo/core/__init__.py` module establishes compatibility through sophisticated module aliasing and patching. See [Core Architecture](#4) for details.

**Environment Layer**: Implements the environment abstraction through `EnvironmentManagerBase` and concrete implementations for training and evolution scenarios. Environments are created via the `make_envs()` factory function. See [Environment System](#5) for comprehensive documentation.

**Tool and Memory Layer**: Provides tool execution capabilities (Python, RAG, verification) through `InformalMathToolGroup` and memory management through three memory types. See [Tools and Memory Systems](#6) for implementation details.

**Sources:** [README.md:124-166](), diagrams provided in context

## Package Structure and File Organization

The codebase follows a hierarchical structure with clear separation of concerns:

```mermaid
graph LR
    subgraph "Root Level"
        ROOT["AlphaApollo/"]
        LICENSE["LICENSE<br/>Apache 2.0"]
        NOTICE["Notice.txt<br/>Attribution"]
        README["README.md<br/>Documentation"]
    end
    
    subgraph "alphaapollo/ Package"
        INIT["__init__.py<br/>Exports: test, sft, rl, evo"]
        
        subgraph "workflows/"
            WF_API["api.py"]
            WF_TEST["test/"]
            WF_SFT["sft/"]
            WF_RL["rl/"]
            WF_EVO["evo/"]
        end
        
        subgraph "core/"
            CORE_INIT["__init__.py<br/>Module aliasing"]
            
            subgraph "environments/"
                ENV_INIT["__init__.py"]
                ENV_TRAIN["informal_math_training/"]
                ENV_EVOLVE["informal_math_evolving/"]
                ENV_MEM["memory/"]
                ENV_PROMPTS["prompts/"]
            end
            
            subgraph "tools/"
                TOOLS_INIT["__init__.py"]
                TOOLS_PYTHON["python_code.py"]
                TOOLS_RAG["rag/"]
            end
            
            subgraph "generation/"
                GEN_VERL["verl/"]
            end
        end
        
        subgraph "data_preprocess/"
            DATA_PREP["Preparation modules"]
        end
        
        subgraph "utils/"
            UTILS["Utility functions"]
        end
    end
    
    ROOT --> LICENSE
    ROOT --> NOTICE
    ROOT --> README
    ROOT --> INIT
    
    INIT --> WF_API
    WF_API --> WF_TEST
    WF_API --> WF_SFT
    WF_API --> WF_RL
    WF_API --> WF_EVO
    
    WF_TEST --> CORE_INIT
    WF_SFT --> CORE_INIT
    WF_RL --> CORE_INIT
    WF_EVO --> CORE_INIT
    
    CORE_INIT --> ENV_INIT
    CORE_INIT --> TOOLS_INIT
    CORE_INIT --> GEN_VERL
    
    ENV_INIT --> ENV_TRAIN
    ENV_INIT --> ENV_EVOLVE
    ENV_INIT --> ENV_MEM
    ENV_INIT --> ENV_PROMPTS
    
    TOOLS_INIT --> TOOLS_PYTHON
    TOOLS_INIT --> TOOLS_RAG
```

### Key Directories

| Directory | Purpose | Key Files |
|-----------|---------|-----------|
| `alphaapollo/` | Root package | `__init__.py` exports public API |
| `alphaapollo/workflows/` | Workflow implementations | `api.py`, `test/`, `sft/`, `rl/`, `evo/` |
| `alphaapollo/core/` | Core infrastructure | `__init__.py` (module aliasing) |
| `alphaapollo/core/environments/` | Environment implementations | `informal_math_training/`, `informal_math_evolving/` |
| `alphaapollo/core/tools/` | Tool implementations | `python_code.py`, `rag/` |
| `alphaapollo/core/generation/` | verl subsystem | Module aliasing and patching |
| `alphaapollo/data_preprocess/` | Data preparation | Dataset loading and preprocessing |
| `alphaapollo/utils/` | Utility functions | Helper functions and utilities |

**Sources:** [alphaapollo/__init__.py:1-5](), [README.md:124-166]()

## Environment Implementations

AlphaApollo provides two specialized environment implementations for informal mathematics reasoning tasks:

### Training Environment

**Location**: `alphaapollo/core/environments/informal_math_training/`

**Purpose**: Supports supervised fine-tuning and reinforcement learning workflows. Implements multi-turn reasoning with tool integration and memory management.

**Key Components**:
- `InformalMathTrainingEnvironmentManager`: Manages vectorized training environments
- `InformalMathTrainingMultiProcessEnv`: Provides multi-process execution
- `InformalMathTrainingEnv`: Single environment instance implementing `BaseTextEnv`
- Prompts in `alphaapollo/core/environments/prompts/informal_math_training.py`

### Evolving Environment

**Location**: `alphaapollo/core/environments/informal_math_evolving/`

**Purpose**: Supports self-evolution workflows where policy and verifier models iteratively refine solutions.

**Key Components**:
- `InformalMathEvolvingEnvironmentManager`: Manages vectorized evolving environments
- `InformalMathEvolvingMultiProcessEnv`: Provides multi-process execution
- `InformalMathEvolvingEnv`: Single environment instance with verifier integration
- Prompts in `alphaapollo/core/environments/prompts/informal_math_evolving.py`

Both environments inherit from `BaseTextEnv` and integrate with the tool and memory systems. For detailed documentation, see [Informal Math Training Environment](#5.3) and [Informal Math Evolving Environment](#5.4).

**Sources:** [README.md:155-161]()

## Tool System

AlphaApollo provides three built-in tools orchestrated through the `InformalMathToolGroup` class:

| Tool | Implementation | Purpose |
|------|----------------|---------|
| `python_code` | `alphaapollo/core/tools/python_code.py` | Execute Python code in isolated environment |
| `local_rag` | `alphaapollo/core/tools/rag/` | Retrieve relevant information from knowledge base |
| `informalmath_verify` | Built into tool group | Verify mathematical solutions |

Tools are invoked through XML-like tags in agent actions and executed synchronously within the environment step. Results are appended to chat history and used to build subsequent observations. For implementation details, see [Tool Groups](#6.1).

**Sources:** [README.md:44-47](), [README.md:163-165]()

## Memory Systems

Three memory types are available for maintaining conversation history and context:

| Memory Type | Class | Behavior |
|-------------|-------|----------|
| Evolving | `EvolvingMemory` | Maintains sorted buffer by score, evicts lowest-scoring entries |
| N-Dimensional | `NDimensionalMemory` | Tracks complexity × performance, maintains diverse examples |
| Simple | `SimpleMemory` | FIFO buffer, no sorting or filtering |

Memory type is configured per environment and affects how historical context is retrieved and presented to the agent. For detailed documentation, see [Memory Systems](#6.2).

**Sources:** High-level diagrams in context

## Evaluation and Scoring

AlphaApollo uses specialized mathematical evaluation based on the Qwen2.5-Math criteria:

- **Answer Extraction**: Parses solutions to extract final answers from boxed expressions
- **Normalization**: Standardizes mathematical notation and formatting
- **Comparison**: Supports symbolic equality checking and numerical comparison
- **Reward Computation**: Terminal states trigger `compute_score()` for reward signals

The evaluation system is integrated into environments and provides sparse rewards at episode completion. For implementation details, see [Evaluation and Scoring](#7).

**Sources:** High-level diagrams in context

## Compatibility and Module Aliasing

The `alphaapollo/core/__init__.py` module implements a sophisticated compatibility layer that:

1. **Module Aliasing**: Ensures `verl` can be imported from multiple paths (`verl`, `alphaapollo.core.verl`, `alphaapollo.core.generation.verl`) while maintaining object identity
2. **Type Guard Patching**: Handles DataProto objects from different import paths using duck typing
3. **Worker Group Compatibility**: Patches dispatch methods for enum-based compatibility

This system solves complex Python module import scenarios where the same module needs to be accessible via different paths. For technical details, see [Module Aliasing System](#4.1) and [Compatibility and Patching Layer](#4.2).

**Sources:** High-level diagrams in context, [alphaapollo/core/__init__.py]() (not shown but referenced in diagrams)

## Quick Start Example

The following demonstrates basic usage of the test workflow for agentic reasoning:

```bash
# No-tool reasoning evaluation
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24

# Tool-integrated reasoning with Python execution
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24 \
  --env.informal_math.enable_python_code=true \
  --env.max_steps=4
```

For comprehensive examples of all workflows, see [Quick Start Examples](#2.2).

**Sources:** [README.md:49-91]()

## License and Attribution

AlphaApollo is licensed under the Apache License 2.0. The project builds upon several open-source projects including:

- **verl**: Core RL infrastructure (Bytedance Ltd.)
- **verl-agent (GiGPO)**: Agent extensions (NTU Singapore)
- **vllm**: Model serving
- **sglang**: Generation backend

Original contributions and modifications are copyright 2025-2026 Hong Kong Baptist University (HKBU) and TMLR Group.

**Sources:** [LICENSE:1-202](), [Notice.txt:1-11](), [README.md:168-169]()

## Next Steps

- **Installation**: Follow [Installation](#2.1) for detailed setup instructions
- **Quick Start**: Try the examples in [Quick Start Examples](#2.2) to familiarize yourself with workflows
- **Workflows**: Explore [Workflows](#3) for comprehensive documentation of test, sft, rl, and evo paradigms
- **Architecture**: Dive into [Core Architecture](#4) and [Environment System](#5) for implementation details
- **API Reference**: Consult [API Reference](#9) for detailed function and class documentation

---