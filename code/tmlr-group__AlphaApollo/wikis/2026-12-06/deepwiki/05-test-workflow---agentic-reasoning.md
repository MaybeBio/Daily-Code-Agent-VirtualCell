# Test Workflow - Agentic Reasoning

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [alphaapollo/__init__.py](alphaapollo/__init__.py)
- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)

</details>



## Purpose and Scope

The test workflow provides an evaluation framework for agentic reasoning with language models. It enables multi-turn reasoning episodes where models can iteratively solve problems, optionally using tools like Python code execution and retrieval-augmented generation (RAG). The workflow supports both no-tool reasoning (direct question-answering) and tool-integrated reasoning (agentic problem-solving with external resources).

This page documents the test workflow execution pattern, its integration with environment managers, and how it orchestrates multi-turn reasoning episodes. For training workflows using similar environments, see [SFT Workflow](#3.2) and [RL Workflow](#3.3). For self-evolution workflows, see [Evo Workflow](#3.4). For detailed environment architecture, see [Environment System](#5).

**Sources:** [README.md:32-91](), [alphaapollo/__init__.py:1-4]()

---

## Workflow Entry Point

The test workflow is exposed as a module entry point at `alphaapollo.workflows.test`. It is imported and exposed through the public API in the `alphaapollo` package.

```
alphaapollo/
├── __init__.py                    # Exports: test, sft, rl, evo
└── workflows/
    ├── api.py                     # Workflow function definitions
    └── test.py                    # Test workflow module (runnable)
```

The workflow is executed via Python's module interface:

```bash
python3 -m alphaapollo.workflows.test [OPTIONS]
```

**Sources:** [alphaapollo/__init__.py:1-4](), [README.md:56-91]()

---

## Execution Modes

The test workflow supports three primary execution modes, controlled via command-line configuration:

| Mode | Description | Configuration |
|------|-------------|---------------|
| **No-tool reasoning** | Direct question-answering without external tools | Default mode (no tool flags) |
| **Tool-integrated reasoning** | Multi-turn reasoning with Python execution and/or RAG | `--env.informal_math.enable_python_code=true`<br/>`--env.informal_math.enable_local_rag=true` |
| **Single-question evaluation** | Evaluate specific dataset samples or custom questions | `--preprocess.sample_indices=0`<br/>or `--preprocess.module=prepare_single_question` |

### No-Tool Reasoning Example

```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24
```

### Tool-Integrated Reasoning Example

```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.data_source=math-ai/aime24 \
  --env.informal_math.enable_python_code=true \
  --env.informal_math.enable_local_rag=false \
  --env.max_steps=4
```

### Single-Question Evaluation Example

```bash
python3 -m alphaapollo.workflows.test \
  --model.path=Qwen/Qwen2.5-3B-Instruct \
  --preprocess.module=alphaapollo.data_preprocess.prepare_single_question \
  --preprocess.question_text="What is the sum of integers from 1 to 1000?" \
  --preprocess.ground_truth="500500" \
  --data.path=~/data/single_question/test.parquet
```

**Sources:** [README.md:56-91]()

---

## Test Workflow Architecture

The test workflow orchestrates interactions between the language model, environment manager, tool systems, and evaluation components.

### Component Overview

```mermaid
graph TB
    subgraph "Test Workflow Entry"
        TEST["alphaapollo.workflows.test<br/>(Module Entry Point)"]
        API["test() function<br/>in workflows/api.py"]
    end
    
    subgraph "Environment Layer"
        FACTORY["make_envs()<br/>env_manager.py:412"]
        ENV_MGR["InformalMathTrainingEnvironmentManager<br/>env_manager.py:281"]
        MULTI_ENV["InformalMathTrainingMultiProcessEnv<br/>Vectorized environments"]
    end
    
    subgraph "Single Environment Instance"
        BASE_ENV["InformalMathTrainingEnv<br/>inherits BaseTextEnv"]
        PROJECTION["informal_math_training_projection<br/>Parses tool calls from text"]
    end
    
    subgraph "Augmentation Systems"
        TOOLS["InformalMathToolGroup<br/>python_code, local_rag, verify"]
        MEMORY["Memory Systems<br/>EvolvingMemory/NDimensional/Simple"]
    end
    
    subgraph "Evaluation"
        SCORE["compute_score()<br/>Qwen2.5-Math evaluation"]
    end
    
    TEST --> API
    API --> FACTORY
    FACTORY --> ENV_MGR
    ENV_MGR --> MULTI_ENV
    MULTI_ENV --> BASE_ENV
    
    ENV_MGR --> MEMORY
    ENV_MGR --> PROJECTION
    BASE_ENV --> TOOLS
    BASE_ENV --> SCORE
    
    style TEST fill:#e1f5ff
    style ENV_MGR fill:#e8f5e9
    style TOOLS fill:#ffe1e1
    style MEMORY fill:#f3e5f5
```

The `make_envs()` factory function instantiates the appropriate environment manager based on configuration. For test workflows, this is typically `InformalMathTrainingEnvironmentManager`, which wraps vectorized multi-process environments containing individual `InformalMathTrainingEnv` instances.

**Sources:** [alphaapollo/core/environments/env_manager.py:412-454](), [alphaapollo/core/environments/env_manager.py:281-408]()

---

## Data Flow: Question to Evaluation

The following sequence diagram illustrates how a question progresses through the test workflow to produce evaluation results.

### Multi-Turn Reasoning Sequence

```mermaid
sequenceDiagram
    participant User
    participant Test_Workflow
    participant ENV_MGR as "InformalMathTrainingEnvironmentManager<br/>env_manager.py:281"
    participant BaseEnv as "InformalMathTrainingEnv<br/>(BaseTextEnv)"
    participant Memory as "Memory System<br/>(Simple/Evolving/NDimensional)"
    participant Projection as "informal_math_training_projection<br/>Parses tool calls"
    participant Tools as "InformalMathToolGroup<br/>python_code, local_rag, verify"
    participant LLM as "Language Model<br/>(vLLM/sglang)"
    
    User->>Test_Workflow: "Submit question + config"
    Test_Workflow->>ENV_MGR: "make_envs(config)"
    
    ENV_MGR->>BaseEnv: "reset(kwargs={question, ground_truth})"
    BaseEnv->>Memory: "reset(batch_size)"
    Memory-->>ENV_MGR: "Initialized"
    
    ENV_MGR->>ENV_MGR: "build_text_obs(obs, init=True)"
    Note over ENV_MGR: "Uses get_policy_training_prompt()<br/>Includes tool instructions if enabled"
    ENV_MGR-->>Test_Workflow: "Initial observation"
    
    loop "Multi-turn Loop (max_steps)"
        Test_Workflow->>LLM: "Generate action from observation"
        LLM-->>Test_Workflow: "text_action (may contain tool tags)"
        
        Test_Workflow->>ENV_MGR: "step(text_actions)"
        ENV_MGR->>Projection: "projection_f(text_actions)"
        Projection-->>ENV_MGR: "actions, valids (parsed actions)"
        
        ENV_MGR->>BaseEnv: "step(actions, text_actions)"
        
        alt "Tool call detected"
            BaseEnv->>Tools: "execute_tool(name, input)"
            Tools-->>BaseEnv: "tool_response"
        end
        
        BaseEnv-->>ENV_MGR: "next_obs, rewards, dones, infos"
        
        ENV_MGR->>Memory: "store(text_obs, action, score)"
        Memory-->>ENV_MGR: "Stored"
        
        ENV_MGR->>Memory: "fetch(history_length)"
        Memory-->>ENV_MGR: "memory_context (historical actions/obs)"
        
        ENV_MGR->>ENV_MGR: "build_text_obs(next_obs, init=False)"
        Note over ENV_MGR: "Includes memory_context and step_count"
        
        alt "Episode done"
            BaseEnv->>BaseEnv: "compute_score(solution, ground_truth)"
            ENV_MGR-->>Test_Workflow: "obs, reward, done=True, infos"
        else "Continue"
            ENV_MGR-->>Test_Workflow: "obs, reward=0, done=False, infos"
        end
    end
    
    Test_Workflow-->>User: "Evaluation metrics (success rate, etc.)"
```

**Sources:** [alphaapollo/core/environments/env_manager.py:299-342](), [alphaapollo/core/environments/env_manager.py:344-388]()

---

## Environment Manager Integration

The `InformalMathTrainingEnvironmentManager` class is the primary interface between the test workflow and the underlying environments.

### Class Structure

```mermaid
graph TB
    subgraph "Manager Initialization"
        INIT["__init__(envs, projection_f, config)<br/>env_manager.py:285-297"]
        MEM_SELECT{"Memory Type Selection<br/>config.env.informal_math.memory_type"}
        EVOLVING["EvolvingMemory<br/>Sorted by score"]
        NDIM["NDimensionalMemory<br/>complexity × performance"]
        SIMPLE["SimpleMemory<br/>FIFO"]
    end
    
    subgraph "Core Methods"
        RESET["reset(kwargs)<br/>env_manager.py:299-311<br/>Returns: observations, infos"]
        STEP["step(text_actions)<br/>env_manager.py:313-342<br/>Returns: observations, rewards, dones, infos"]
        BUILD["build_text_obs(text_obs, init)<br/>env_manager.py:344-388<br/>Constructs prompts with history"]
    end
    
    subgraph "Helper Methods"
        PROCESS["_process_batch()<br/>env_manager.py:391-408<br/>Calculates success metrics"]
    end
    
    INIT --> MEM_SELECT
    MEM_SELECT -->|"'score'"| EVOLVING
    MEM_SELECT -->|"'ndimensional'"| NDIM
    MEM_SELECT -->|"'simple'"| SIMPLE
    
    RESET --> BUILD
    STEP --> BUILD
    STEP --> PROCESS
    
    style INIT fill:#e1f5ff
    style RESET fill:#e8f5e9
    style STEP fill:#e8f5e9
```

### Key Methods

**`reset(kwargs)`** [alphaapollo/core/environments/env_manager.py:299-311]()
- Initializes environments with question and ground truth
- Resets memory for all batch instances
- Calls `build_text_obs()` with `init=True` to generate initial prompts
- Returns observations dictionary with `text`, `image`, and `anchor` fields

**`step(text_actions)`** [alphaapollo/core/environments/env_manager.py:313-342]()
- Projects text actions to extract tool calls via `projection_f`
- Executes environment step with parsed actions
- Stores observations and actions in memory with scores
- Builds next observations with memory context
- Returns observations, rewards, dones, and info dictionaries

**`build_text_obs(text_obs, init)`** [alphaapollo/core/environments/env_manager.py:344-388]()
- Fetches memory context using `memory.fetch(history_length)`
- Selects appropriate prompt template based on configuration
- Injects tool instructions if `enable_python_code` or `enable_local_rag` are enabled
- Formats prompts with question, memory context, and step count
- Returns list of formatted observation strings

**Sources:** [alphaapollo/core/environments/env_manager.py:281-408]()

---

## Multi-Turn Reasoning Loop

The test workflow executes a multi-turn reasoning loop where the model generates actions, the environment processes them, and observations are updated with historical context.

### Reasoning Loop Flow

```mermaid
graph TB
    START["Episode Start<br/>reset(kwargs)"]
    OBS_INIT["Initial Observation<br/>build_text_obs(init=True)"]
    
    subgraph "Turn Loop (max_steps)"
        GEN["LLM Generation<br/>text_action = model(observation)"]
        PROJ["Action Projection<br/>projection_f(text_action)<br/>→ Extract tool calls"]
        EXEC["Environment Step<br/>envs.step(actions, text_actions)"]
        TOOL_CHECK{"Tool Call<br/>Detected?"}
        TOOL_EXEC["Execute Tool<br/>python_code/local_rag/verify"]
        STORE["Memory Store<br/>memory.store(obs, action, score)"]
        FETCH["Memory Fetch<br/>memory.fetch(history_length)"]
        BUILD["Build Next Observation<br/>build_text_obs(init=False)<br/>+ memory_context + step_count"]
        DONE_CHECK{"Episode<br/>Done?"}
        SCORE["Compute Score<br/>compute_score(solution, ground_truth)"]
    end
    
    END["Episode End<br/>Return metrics"]
    
    START --> OBS_INIT
    OBS_INIT --> GEN
    GEN --> PROJ
    PROJ --> EXEC
    EXEC --> TOOL_CHECK
    TOOL_CHECK -->|Yes| TOOL_EXEC
    TOOL_CHECK -->|No| STORE
    TOOL_EXEC --> STORE
    STORE --> FETCH
    FETCH --> BUILD
    BUILD --> DONE_CHECK
    DONE_CHECK -->|No| GEN
    DONE_CHECK -->|Yes| SCORE
    SCORE --> END
    
    style START fill:#e1f5ff
    style END fill:#e1f5ff
    style TOOL_EXEC fill:#ffe1e1
```

### Turn Execution Details

Each turn in the reasoning loop consists of:

1. **Action Generation**: LLM receives current observation and generates text action
2. **Action Projection**: `projection_f` parses action text for tool tags (e.g., `<python_code>`, `<local_rag>`)
3. **Environment Step**: Parsed actions are executed in environment
4. **Tool Execution**: If tool calls detected, corresponding tools execute and return results
5. **Memory Storage**: Observation, action, and reward stored in memory system
6. **Context Retrieval**: Historical context fetched from memory (up to `history_length` turns)
7. **Observation Building**: Next observation constructed with memory context and step count
8. **Termination Check**: Episode ends when `done=True` or `max_steps` reached
9. **Score Computation**: Terminal states trigger reward calculation via `compute_score()`

**Sources:** [alphaapollo/core/environments/env_manager.py:313-342](), [alphaapollo/core/environments/env_manager.py:344-388]()

---

## Memory and Context Management

The environment manager maintains conversation history using configurable memory systems. Memory enables multi-turn reasoning by providing historical context to the model at each step.

### Memory System Selection

```mermaid
graph LR
    CONFIG["config.env.informal_math.memory_type"]
    
    CONFIG -->|"'score'"| EVOLVING["EvolvingMemory<br/>Sorted by score (descending)<br/>Best experiences first"]
    CONFIG -->|"'ndimensional'"| NDIM["NDimensionalMemory<br/>2D: complexity × performance<br/>Pareto frontier selection"]
    CONFIG -->|"'simple'"| SIMPLE["SimpleMemory<br/>FIFO order<br/>Most recent experiences"]
    
    EVOLVING --> FETCH["memory.fetch(history_length)<br/>→ Returns context string"]
    NDIM --> FETCH
    SIMPLE --> FETCH
    
    style CONFIG fill:#e1f5ff
```

### Memory Operations

**Initialization** [alphaapollo/core/environments/env_manager.py:286-296]()
```python
if config.env.informal_math.memory_type == "score":
    self.memory = EvolvingMemory(sort_key="score", descending=True)
elif config.env.informal_math.memory_type == "ndimensional":
    self.memory = NDimensionalMemory(
        dimensions=["complexity", "performance"],
        performance_key="score", complexity_key="action"
    )
elif config.env.informal_math.memory_type == "simple":
    self.memory = SimpleMemory()
```

**Storage** [alphaapollo/core/environments/env_manager.py:316-328]()
```python
if self.config.env.informal_math.memory_type == "score" or \
   self.config.env.informal_math.memory_type == "ndimensional":
    self.memory.store({
        "text_obs": next_obs,
        "action": text_actions,
        "meta_info": {"score": rewards},
    })
else:
    self.memory.store({
        "text_obs": next_obs,
        "action": text_actions,
    })
```

**Retrieval** [alphaapollo/core/environments/env_manager.py:356-361]()
```python
memory_ctx, _ = self.memory.fetch(
    history_length,
    obs_key="text_obs",
    action_key="action"
)
```

The fetched memory context is injected into prompts via the `{memory_context}` placeholder, providing the model with relevant historical information for the current reasoning step.

**Sources:** [alphaapollo/core/environments/env_manager.py:286-296](), [alphaapollo/core/environments/env_manager.py:316-328](), [alphaapollo/core/environments/env_manager.py:356-361]()

---

## Tool Integration

Tools augment the model's reasoning capabilities by enabling code execution, knowledge retrieval, and solution verification. Tool calls are extracted from model-generated text via projection functions.

### Tool Enabling Configuration

| Tool | Configuration Flag | Purpose |
|------|-------------------|---------|
| **python_code** | `--env.informal_math.enable_python_code=true` | Execute Python code for computation |
| **local_rag** | `--env.informal_math.enable_local_rag=true` | Retrieve relevant knowledge from local corpus |
| **informalmath_verify** | Always available | Verify solution correctness |

### Tool Call Flow

```mermaid
graph TB
    ACTION["Model Text Action<br/>(may contain tool tags)"]
    PROJ["informal_math_training_projection<br/>Parses XML-like tags"]
    
    subgraph "Tool Tag Examples"
        PY_TAG["&lt;python_code&gt;code&lt;/python_code&gt;"]
        RAG_TAG["&lt;local_rag&gt;query&lt;/local_rag&gt;"]
        VERIFY_TAG["&lt;informalmath_verify&gt;answer&lt;/informalmath_verify&gt;"]
    end
    
    EXTRACT["Extract tool name and input"]
    VALIDATE["Validate tool is enabled"]
    
    subgraph "Tool Execution"
        TOOL_GROUP["InformalMathToolGroup"]
        PY_EXEC["python_code tool<br/>Execute in sandbox"]
        RAG_EXEC["local_rag tool<br/>Query vector store"]
        VERIFY_EXEC["informalmath_verify tool<br/>Check answer"]
    end
    
    RESULT["Tool Response<br/>Appended to observation"]
    
    ACTION --> PROJ
    PROJ --> EXTRACT
    EXTRACT --> VALIDATE
    VALIDATE --> TOOL_GROUP
    
    TOOL_GROUP --> PY_EXEC
    TOOL_GROUP --> RAG_EXEC
    TOOL_GROUP --> VERIFY_EXEC
    
    PY_EXEC --> RESULT
    RAG_EXEC --> RESULT
    VERIFY_EXEC --> RESULT
    
    style ACTION fill:#e1f5ff
    style TOOL_GROUP fill:#ffe1e1
```

### Prompt Construction with Tools

The `build_text_obs()` method constructs prompts that include tool instructions based on enabled flags [alphaapollo/core/environments/env_manager.py:366-376]():

```python
enable_python_code = bool(OmegaConf.select(self.config, "env.informal_math.enable_python_code") or False)
enable_local_rag = bool(OmegaConf.select(self.config, "env.informal_math.enable_local_rag") or False)

tool_config = {
    "enable_python_code": enable_python_code,
    "enable_local_rag": enable_local_rag,
}

template = get_policy_training_prompt(use_history=False, max_steps=self.config.env.max_steps, tool_config=tool_config)
```

The template includes instructions for available tools, enabling the model to generate properly formatted tool calls.

**Sources:** [alphaapollo/core/environments/env_manager.py:366-376](), [alphaapollo/core/environments/env_manager.py:344-388]()

---

## Evaluation and Scoring

The test workflow evaluates model-generated solutions against ground truth answers using mathematical comparison techniques.

### Evaluation Pipeline

```mermaid
graph TB
    TERMINAL["Terminal State<br/>done=True"]
    EXTRACT["Extract Solution<br/>From conversation history"]
    
    subgraph "Qwen2.5-Math Evaluation"
        NORMALIZE["Answer Normalization<br/>- Strip whitespace<br/>- Extract boxed expressions<br/>- Convert to canonical form"]
        COMPARE["Mathematical Comparison<br/>- Symbolic equality check<br/>- Numerical comparison<br/>- String matching"]
    end
    
    SCORE["compute_score()<br/>Returns reward (0.0 or 1.0)"]
    WON["info['won']<br/>Success indicator"]
    METRICS["Aggregate Metrics<br/>success_rate, per-source rates"]
    
    TERMINAL --> EXTRACT
    EXTRACT --> NORMALIZE
    NORMALIZE --> COMPARE
    COMPARE --> SCORE
    SCORE --> WON
    WON --> METRICS
    
    style TERMINAL fill:#e1f5ff
    style SCORE fill:#fff4e1
```

### Success Rate Calculation

The `_process_batch()` method aggregates success metrics across episodes [alphaapollo/core/environments/env_manager.py:391-408]():

```python
def _process_batch(self, batch_idx, total_batch_list, total_infos, success):
    # Find the last entry with active masks
    for i in reversed(range(len(total_batch_list[batch_idx]))):
        batch_item = total_batch_list[batch_idx][i]
        if batch_item['active_masks']:
            info = total_infos[batch_idx][i]
            won_value = float(info['won'])
            success['success_rate'].append(won_value)
            
            data_source = info.get("data_source")
            if data_source is None:
                tool_infos = info.get("tool_infos")
                if isinstance(tool_infos, dict):
                    data_source = tool_infos.get("data_source", "unknown")
                else:
                    data_source = "unknown"
            success[f"{data_source}_success_rate"].append(won_value)
            return
```

The evaluation produces:
- **Overall success_rate**: Percentage of correctly solved problems
- **Per-source success_rate**: Success rates broken down by data source

**Sources:** [alphaapollo/core/environments/env_manager.py:391-408]()

---

## Configuration Options

The test workflow accepts extensive configuration via command-line arguments. Key parameters control model selection, data preprocessing, environment behavior, and tool integration.

### Essential Configuration Parameters

| Parameter | Type | Description | Example |
|-----------|------|-------------|---------|
| `--model.path` | str | HuggingFace model identifier or local path | `Qwen/Qwen2.5-3B-Instruct` |
| `--preprocess.data_source` | str | Dataset identifier for evaluation | `math-ai/aime24` |
| `--preprocess.module` | str | Data preprocessing module path | `alphaapollo.data_preprocess.prepare_custom_data` |
| `--data.path` | str | Output path for processed data | `~/data/custom_data/test.parquet` |
| `--env.max_steps` | int | Maximum reasoning turns per episode | `4` (default varies) |
| `--env.history_length` | int | Number of previous turns in memory context | Configuration dependent |
| `--env.informal_math.enable_python_code` | bool | Enable Python code execution tool | `true` or `false` |
| `--env.informal_math.enable_local_rag` | bool | Enable RAG retrieval tool | `true` or `false` |
| `--env.informal_math.memory_type` | str | Memory system type | `simple`, `score`, or `ndimensional` |

### Environment-Specific Configuration

For test workflows using `InformalMathTrainingEnvironmentManager`, the following configurations apply [alphaapollo/core/environments/env_manager.py:285-297]():

```python
# Memory type selection
config.env.informal_math.memory_type = "simple"  # or "score" or "ndimensional"

# Tool enablement
config.env.informal_math.enable_python_code = True  # Enable Python execution
config.env.informal_math.enable_local_rag = False   # Disable RAG

# Episode limits
config.env.max_steps = 4  # Maximum turns per episode
```

### Data Preprocessing Modules

| Module | Purpose | Required Parameters |
|--------|---------|---------------------|
| `prepare_custom_data` | Load specific dataset samples | `--preprocess.splits`, `--preprocess.sample_indices` |
| `prepare_single_question` | Evaluate a single custom question | `--preprocess.question_text`, `--preprocess.ground_truth` |
| Default | Load full dataset | `--preprocess.data_source` |

**Sources:** [README.md:56-91](), [alphaapollo/core/environments/env_manager.py:285-297](), [alphaapollo/core/environments/env_manager.py:366-376]()

---

## Code Entity Reference

The following table maps high-level concepts to specific code entities in the test workflow:

| Concept | Code Entity | Location |
|---------|-------------|----------|
| Workflow Entry | `alphaapollo.workflows.test` module | [alphaapollo/__init__.py:1]() |
| Environment Factory | `make_envs(config)` | [alphaapollo/core/environments/env_manager.py:412-454]() |
| Training Environment Manager | `InformalMathTrainingEnvironmentManager` | [alphaapollo/core/environments/env_manager.py:281-408]() |
| Evolving Environment Manager | `InformalMathEvolvingEnvironmentManager` | [alphaapollo/core/environments/env_manager.py:53-259]() |
| Memory Systems | `EvolvingMemory`, `NDimensionalMemory`, `SimpleMemory` | [alphaapollo/core/environments/env_manager.py:31]() |
| Action Projection | `informal_math_training_projection` | Referenced in [alphaapollo/core/environments/env_manager.py:432]() |
| Prompt Generation | `get_policy_training_prompt` | Referenced in [alphaapollo/core/environments/env_manager.py:380]() |
| Success Metric Aggregation | `_process_batch()` | [alphaapollo/core/environments/env_manager.py:391-408]() |

**Sources:** [alphaapollo/__init__.py:1-4](), [alphaapollo/core/environments/env_manager.py:412-454](), [alphaapollo/core/environments/env_manager.py:281-408](), [alphaapollo/core/environments/env_manager.py:53-259]()

---