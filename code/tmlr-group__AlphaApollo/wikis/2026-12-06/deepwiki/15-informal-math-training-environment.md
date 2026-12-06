# Informal Math Training Environment

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)
- [alphaapollo/core/environments/informal_math_training/__init__.py](alphaapollo/core/environments/informal_math_training/__init__.py)
- [alphaapollo/core/environments/informal_math_training/base_text_env.py](alphaapollo/core/environments/informal_math_training/base_text_env.py)
- [alphaapollo/core/environments/informal_math_training/core.py](alphaapollo/core/environments/informal_math_training/core.py)
- [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py](alphaapollo/core/environments/informal_math_training/utils/qwen_math.py)

</details>



This document describes the informal math training environment system used for supervised fine-tuning (SFT) and reinforcement learning (RL) workflows. The training environment provides a multi-turn, tool-augmented reasoning interface for solving mathematical problems.

For information about the evolving environment used in self-evolution workflows, see [Informal Math Evolving Environment](#5.4). For the base classes and factory system, see [Environment Manager Base](#5.1) and [Environment Factory](#5.2).

## Purpose and Scope

The informal math training environment implements a complete reasoning loop for mathematical problem-solving:
- Multi-turn agent-environment interaction with configurable step limits
- Tool integration (Python code execution, RAG, verification)
- Memory systems for maintaining conversation history
- Qwen2.5-Math evaluation for scoring solutions
- Multi-process vectorized execution for training efficiency

Sources: [alphaapollo/core/environments/env_manager.py:281-408]()

## Architecture Overview

The training environment follows a layered architecture that separates concerns across manager, vectorized wrapper, and single-instance environment layers.

```mermaid
graph TB
    subgraph "Manager Layer"
        MGR["InformalMathTrainingEnvironmentManager"]
    end
    
    subgraph "Memory System"
        MEM_SIMPLE["SimpleMemory"]
        MEM_EVOLVING["EvolvingMemory"]
        MEM_NDIM["NDimensionalMemory"]
    end
    
    subgraph "Vectorized Layer"
        MULTI["InformalMathTrainingMultiProcessEnv"]
    end
    
    subgraph "Single Environment"
        BASE["BaseTextEnv"]
        SINGLE["InformalMathTrainingEnv"]
    end
    
    subgraph "Tools"
        TOOLS["InformalMathToolGroup"]
        PYTHON["python_code"]
        RAG["local_rag"]
        VERIFY["informalmath_verify"]
    end
    
    subgraph "Evaluation"
        EVAL["compute_score"]
        EXTRACT["extract_answer"]
        COMPARE["math_equal"]
    end
    
    subgraph "Projection"
        PROJ["informal_math_training_projection"]
    end
    
    MGR --> MEM_SIMPLE
    MGR --> MEM_EVOLVING
    MGR --> MEM_NDIM
    MGR --> MULTI
    MGR --> PROJ
    
    MULTI --> SINGLE
    SINGLE -.inherits.- BASE
    
    SINGLE --> TOOLS
    TOOLS --> PYTHON
    TOOLS --> RAG
    TOOLS --> VERIFY
    
    SINGLE --> EVAL
    EVAL --> EXTRACT
    EVAL --> COMPARE
    
    PROJ -.validates.- SINGLE
```

**Manager Layer**: `InformalMathTrainingEnvironmentManager` handles reset, step, observation building, and memory management.

**Memory System**: Configurable memory types (simple, evolving, n-dimensional) store conversation history.

**Vectorized Layer**: Multi-process wrapper enables parallel environment execution.

**Single Environment**: `InformalMathTrainingEnv` inherits from `BaseTextEnv` and implements the core step logic.

**Tools**: Tool groups provide augmented capabilities (code execution, retrieval, verification).

**Evaluation**: Qwen2.5-Math evaluation suite computes rewards at terminal states.

**Projection**: Projection functions validate and normalize agent actions.

Sources: [alphaapollo/core/environments/env_manager.py:281-408](), [alphaapollo/core/environments/informal_math_training/base_text_env.py:17-87]()

## InformalMathTrainingEnvironmentManager

The `InformalMathTrainingEnvironmentManager` class manages the training environment lifecycle, including initialization, stepping, observation building, and success evaluation.

### Class Initialization

```mermaid
graph LR
    INIT["__init__"]
    CONFIG["config.env.informal_math.memory_type"]
    
    INIT --> CONFIG
    
    CONFIG -->|"score"| MEM_EVOLVING["EvolvingMemory<br/>sort by score"]
    CONFIG -->|"ndimensional"| MEM_NDIM["NDimensionalMemory<br/>complexity × performance"]
    CONFIG -->|"simple"| MEM_SIMPLE["SimpleMemory<br/>FIFO"]
    
    INIT --> BASE["EnvironmentManagerBase.__init__"]
```

The manager initializes with one of three memory types based on configuration. Memory selection occurs at [alphaapollo/core/environments/env_manager.py:286-296]().

| Memory Type | Class | Behavior |
|-------------|-------|----------|
| `"score"` | `EvolvingMemory` | Sorts entries by score (descending) |
| `"ndimensional"` | `NDimensionalMemory` | Maintains Pareto frontier across complexity and performance dimensions |
| `"simple"` | `SimpleMemory` | First-in-first-out without sorting |

Sources: [alphaapollo/core/environments/env_manager.py:285-297]()

### Reset Method

The `reset` method initializes environments with problem instances and prepares initial observations.

```mermaid
sequenceDiagram
    participant Caller
    participant Manager as InformalMathTrainingEnvironmentManager
    participant Envs as InformalMathTrainingMultiProcessEnv
    participant Memory
    participant Builder as build_text_obs
    
    Caller->>Manager: reset(kwargs)
    Manager->>Envs: reset(kwargs=kwargs)
    Envs-->>Manager: obs, infos
    Manager->>Manager: self.tasks = obs
    Manager->>Memory: reset(batch_size=len(obs))
    Manager->>Builder: build_text_obs(obs, init=True)
    Builder-->>Manager: text_observations
    Manager-->>Caller: observations dict, infos
    
    Note over Manager: observations = {<br/>"text": [...],<br/>"image": None,<br/>"anchor": obs.copy()<br/>}
```

The method performs the following steps:
1. Calls underlying vectorized environment's reset with problem kwargs
2. Stores tasks (questions) for later observation building
3. Resets memory buffers for each environment in the batch
4. Builds initial text observations using the policy training prompt
5. Returns observations dictionary with text, image (None), and anchor fields

Sources: [alphaapollo/core/environments/env_manager.py:299-311]()

### Step Method

The `step` method processes agent actions, executes environment transitions, stores results in memory, and builds next observations.

```mermaid
graph TB
    START["step(text_actions)"]
    PROJ["projection_f(text_actions)"]
    ENV_STEP["envs.step(actions, text_actions)"]
    STORE["memory.store(...)"]
    BUILD["build_text_obs(next_obs)"]
    VALID["Add is_action_valid to infos"]
    CONVERT["Convert rewards, dones to numpy"]
    
    START --> PROJ
    PROJ -->|"actions, valids"| ENV_STEP
    ENV_STEP -->|"next_obs, rewards, dones, infos"| STORE
    STORE --> BUILD
    BUILD --> VALID
    VALID --> CONVERT
    CONVERT --> RETURN["return next_observations,<br/>rewards, dones, infos"]
```

**Projection**: Validates and extracts structured actions from text using `informal_math_training_projection`.

**Environment Step**: Executes actions in parallel across vectorized environments.

**Memory Store**: Stores observations and actions, along with score metadata if using score-based memory.

**Observation Building**: Constructs next observations with historical context from memory.

**Validation Tracking**: Adds `is_action_valid` flag to info dictionaries for each environment.

The memory storage logic differs based on memory type [alphaapollo/core/environments/env_manager.py:316-328]():

```python
if self.config.env.informal_math.memory_type == "score" or 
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

Sources: [alphaapollo/core/environments/env_manager.py:313-342]()

### Observation Building

The `build_text_obs` method constructs prompts by combining the current question, historical context from memory, and appropriate tool instructions.

```mermaid
graph TB
    START["build_text_obs(text_obs, init=False)"]
    
    CHECK_INIT{"init?"}
    CHECK_HISTORY{"history_length > 0?"}
    FETCH_MEM["memory.fetch(history_length)"]
    EMPTY_CTX["memory_ctx = [''] * len(text_obs)"]
    
    GET_FLAGS["Get enable_python_code,<br/>enable_local_rag,<br/>execution_mode<br/>from config"]
    BUILD_TOOL_CONFIG["tool_config = {<br/>  enable_python_code,<br/>  enable_local_rag<br/>}"]
    
    LOOP_START["for i in range(len(text_obs))"]
    
    INIT_TEMPLATE["get_policy_training_prompt(<br/>use_history=False,<br/>max_steps=...,<br/>tool_config=tool_config)"]
    HISTORY_TEMPLATE["get_policy_training_prompt(<br/>use_history=True,<br/>max_steps=...,<br/>tool_config=tool_config)"]
    
    FORMAT_INIT["template.format(<br/>question=self.tasks[i])"]
    FORMAT_HISTORY["template.format(<br/>question=self.tasks[i],<br/>memory_context=memory_entry,<br/>step_count=len(self.memory[i]))"]
    
    START --> GET_FLAGS
    GET_FLAGS --> BUILD_TOOL_CONFIG
    BUILD_TOOL_CONFIG --> CHECK_INIT
    
    CHECK_INIT -->|Yes| INIT_TEMPLATE
    CHECK_INIT -->|No| CHECK_HISTORY
    
    CHECK_HISTORY -->|Yes| FETCH_MEM
    CHECK_HISTORY -->|No| EMPTY_CTX
    
    FETCH_MEM --> HISTORY_TEMPLATE
    EMPTY_CTX --> HISTORY_TEMPLATE
    
    INIT_TEMPLATE --> LOOP_START
    HISTORY_TEMPLATE --> LOOP_START
    
    LOOP_START --> FORMAT_INIT
    LOOP_START --> FORMAT_HISTORY
    
    FORMAT_INIT --> APPEND["postprocess_text_obs.append(obs_i)"]
    FORMAT_HISTORY --> APPEND
    
    APPEND --> RETURN["return postprocess_text_obs"]
```

**Configuration Extraction**: Reads tool enablement flags from `config.env.informal_math` [alphaapollo/core/environments/env_manager.py:366-376]().

**Memory Fetching**: If not the initial step and history_length > 0, fetches historical context from memory [alphaapollo/core/environments/env_manager.py:356-363]().

**Template Selection**: Uses `get_policy_training_prompt` with `use_history=False` for initialization or `use_history=True` for subsequent steps.

**Tool Configuration**: Passes `tool_config` dict to prompt template with Python code and RAG enablement flags.

**Step Counting**: Includes current step count from memory length for multi-turn awareness.

Sources: [alphaapollo/core/environments/env_manager.py:344-388]()

### Success Evaluation

The `_process_batch` method evaluates success for completed episodes by examining the last active step.

```mermaid
graph LR
    START["_process_batch(batch_idx, ...)"]
    REVERSE["Iterate reversed<br/>total_batch_list[batch_idx]"]
    CHECK["Check active_masks"]
    EXTRACT["Extract won value<br/>from info"]
    APPEND["Append to success dict<br/>by data_source"]
    
    START --> REVERSE
    REVERSE --> CHECK
    CHECK -->|"Found active"| EXTRACT
    EXTRACT --> APPEND
    APPEND --> RETURN["return"]
```

The method processes batches from the end backwards to find the last step with `active_masks=True`, then extracts the `won` value and categorizes it by `data_source` field [alphaapollo/core/environments/env_manager.py:391-408]().

Sources: [alphaapollo/core/environments/env_manager.py:391-408]()

## BaseTextEnv

`BaseTextEnv` is the abstract base class for all text-in/text-out environments, providing the core interface and tool execution capabilities.

### Class Structure

```mermaid
classDiagram
    class Env~ObsType_ActType~ {
        <<Generic>>
        +step(action) EnvStepOutput
        +init(*kwargs) Tuple[ObsType, Dict]
        +close()
    }
    
    class BaseTextEnv {
        +int turns
        +int max_turns
        +List tool_groups
        +Dict tool_to_toolgroup
        
        +init_tool_groups(tool_groups)
        +_execute_tool(tool_group_name, tool_name, tool_input) str
        +step(action: str) BaseTextEnvStepOutput
        +init(prompt) Tuple[ConversationType, Dict]
        +close()
    }
    
    class InformalMathTrainingEnv {
        +step(action: str) BaseTextEnvStepOutput
        +init(prompt) Tuple[ConversationType, Dict]
    }
    
    Env <|-- BaseTextEnv : "inherits (str, str)"
    BaseTextEnv <|-- InformalMathTrainingEnv : implements
```

**Generic Type Parameters**: `Env[ObsType, ActType]` is instantiated as `Env[str, str]` for text environments.

**Tool Management**: `tool_groups` list stores initialized tool groups; `tool_to_toolgroup` dict maps tool names to their containing groups.

**Metadata Tracking**: `turns` and `max_turns` track episode progress.

Sources: [alphaapollo/core/environments/informal_math_training/base_text_env.py:17-87](), [alphaapollo/core/environments/informal_math_training/core.py:19-97]()

### Tool Initialization and Execution

Tool groups are initialized via `init_tool_groups` and executed via `_execute_tool`.

```mermaid
sequenceDiagram
    participant Env as BaseTextEnv
    participant Group as ToolGroup
    participant Tool as Individual Tool
    
    Note over Env: Initialization Phase
    Env->>Env: init_tool_groups(tool_groups)
    Env->>Group: get_tool_to_group_mapping()
    Group-->>Env: {"tool_name": "group_name", ...}
    Env->>Env: Update tool_to_toolgroup dict
    
    Note over Env: Execution Phase
    Env->>Env: _execute_tool(group_name, tool_name, tool_input)
    Env->>Group: Find group by name
    Env->>Group: execute_tool(tool_name, tool_input)
    Group->>Tool: Execute specific tool
    Tool-->>Group: result
    Group-->>Env: result string
```

**Tool Group Mapping**: During initialization, `init_tool_groups` builds a reverse mapping from tool names to their containing groups [alphaapollo/core/environments/informal_math_training/base_text_env.py:40-48]().

**Input Handling**: `_execute_tool` supports both dict and tuple/list inputs for tool arguments [alphaapollo/core/environments/informal_math_training/base_text_env.py:50-62]().

**Error Handling**: Raises `ValueError` if the requested tool group is not found.

Sources: [alphaapollo/core/environments/informal_math_training/base_text_env.py:40-62]()

### Step Output Format

The `BaseTextEnvStepOutput` typed dict defines the structure returned by environment steps.

| Field | Type | Description |
|-------|------|-------------|
| `observations` | `List[Dict[str, str]]` | OpenAI API message format conversations |
| `reward` | `float` | Scalar reward for the step |
| `done` | `bool` | Episode termination flag |
| `metadata` | `Dict[str, Any]` | Auxiliary diagnostic information |
| `postprocessed_action` | `Optional[str]` | Normalized action after projection |

The observations field uses OpenAI message format with `role` and `content` keys [alphaapollo/core/environments/informal_math_training/base_text_env.py:9-14]().

Sources: [alphaapollo/core/environments/informal_math_training/base_text_env.py:9-14]()

## Projection Functions

Projection functions parse and validate agent text actions, extracting structured tool calls or terminal answers.

### Action Validation Pipeline

```mermaid
graph TB
    START["informal_math_training_projection(text_actions)"]
    
    LOOP["For each action in batch"]
    
    PARSE_TOOL["Parse tool call<br/>(e.g., python_code, local_rag)"]
    PARSE_ANSWER["Parse answer tag<br/>(e.g., answer)"]
    
    CHECK_TOOL{"Tool call<br/>detected?"}
    CHECK_ANSWER{"Answer tag<br/>detected?"}
    
    EXTRACT_TOOL["Extract tool name<br/>and arguments"]
    EXTRACT_ANSWER["Extract answer content"]
    
    VALID["Mark as valid<br/>Return extracted action"]
    INVALID["Mark as invalid<br/>Return original text"]
    
    START --> LOOP
    LOOP --> PARSE_TOOL
    LOOP --> PARSE_ANSWER
    
    PARSE_TOOL --> CHECK_TOOL
    PARSE_ANSWER --> CHECK_ANSWER
    
    CHECK_TOOL -->|Yes| EXTRACT_TOOL
    CHECK_TOOL -->|No| CHECK_ANSWER
    
    CHECK_ANSWER -->|Yes| EXTRACT_ANSWER
    CHECK_ANSWER -->|No| INVALID
    
    EXTRACT_TOOL --> VALID
    EXTRACT_ANSWER --> VALID
    
    VALID --> COLLECT["Collect actions and validity flags"]
    INVALID --> COLLECT
    
    COLLECT --> RETURN["return actions, valids"]
```

**Tool Call Parsing**: Identifies XML-like tags such as `<python_code>`, `<local_rag>`, `<informalmath_verify>`.

**Answer Parsing**: Identifies terminal answer tags like `<answer>...</answer>`.

**Validity Tracking**: Returns parallel lists of extracted actions and boolean validity flags.

**Fallback Behavior**: Invalid actions return the original text and are marked with validity flag `0`.

Sources: [alphaapollo/core/environments/informal_math_training/projection.py]() (file referenced in [alphaapollo/core/environments/informal_math_training/__init__.py:15]())

### Integration with Environment Manager

```mermaid
sequenceDiagram
    participant Manager as InformalMathTrainingEnvironmentManager
    participant Projection as informal_math_training_projection
    participant Env as InformalMathTrainingMultiProcessEnv
    
    Manager->>Manager: step(text_actions)
    Manager->>Projection: projection_f(text_actions)
    Projection->>Projection: Parse each action
    Projection-->>Manager: actions, valids
    Manager->>Env: step(actions, text_actions)
    Env-->>Manager: next_obs, rewards, dones, infos
    Manager->>Manager: Add is_action_valid to infos
    Note over Manager: infos[i]["is_action_valid"] = valids[i]
```

The manager stores validity flags in the `infos` dictionary at [alphaapollo/core/environments/env_manager.py:336-337](), enabling downstream tracking of invalid action rates.

Sources: [alphaapollo/core/environments/env_manager.py:313-342]()

## Evaluation and Scoring

The training environment uses the Qwen2.5-Math evaluation suite for computing rewards when episodes terminate.

### Qwen2.5-Math Evaluation Pipeline

```mermaid
graph TB
    START["compute_score(solution_str, ground_truth)"]
    
    EXTRACT["extract_answer(solution_str)"]
    
    CHECK_BOX["Check for boxed answer<br/>\\boxed{...}"]
    CHECK_GSM["Check for GSM8K format<br/>#### number"]
    CHECK_TEXT["Check for 'The answer is'"]
    LAST_LINE["Take last line as fallback"]
    
    EXTRACT --> CHECK_BOX
    CHECK_BOX -->|Found| PRED["pred_answer"]
    CHECK_BOX -->|Not found| CHECK_GSM
    CHECK_GSM -->|Found| PRED
    CHECK_GSM -->|Not found| CHECK_TEXT
    CHECK_TEXT -->|Found| PRED
    CHECK_TEXT -->|Not found| LAST_LINE
    LAST_LINE --> PRED
    
    PRED --> COMPARE["math_equal(pred_answer, ground_truth)"]
    
    STRIP["strip_string(pred)<br/>strip_string(ref)"]
    
    COMPARE --> STRIP
    
    CHECK_STR{"String<br/>equality?"}
    CHECK_NUM{"Both<br/>numeric?"}
    CHECK_TUPLE{"Both<br/>tuple/list?"}
    CHECK_SYM{"Symbolic<br/>equality?"}
    
    STRIP --> CHECK_STR
    CHECK_STR -->|Yes| RETURN_TRUE["return 1.0"]
    CHECK_STR -->|No| CHECK_NUM
    
    CHECK_NUM -->|Yes| NUM_CMP["isclose(pred, ref,<br/>rel_tol=1e-4)"]
    CHECK_NUM -->|No| CHECK_TUPLE
    NUM_CMP -->|True| RETURN_TRUE
    NUM_CMP -->|False| CHECK_TUPLE
    
    CHECK_TUPLE -->|Yes| SORT_CMP["sorted(pred_parts) ==<br/>sorted(ref_parts)"]
    CHECK_TUPLE -->|No| CHECK_SYM
    SORT_CMP -->|True| RETURN_TRUE
    SORT_CMP -->|False| CHECK_SYM
    
    CHECK_SYM -->|Yes| RETURN_TRUE
    CHECK_SYM -->|No| RETURN_FALSE["return 0.0"]
```

**Answer Extraction**: Multi-strategy extraction prioritizes boxed LaTeX format, then GSM8K format, then natural language patterns [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:147-169]().

**String Normalization**: `strip_string` removes LaTeX commands, units, degree symbols, and whitespace [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:91-134]().

**Comparison Strategies**: Four fallback comparison strategies ensure robust matching across formats [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:223-288]():
1. Direct string equality after normalization
2. Numerical comparison with relative tolerance
3. Unordered tuple/list comparison (sorted)
4. Symbolic equality using SymPy

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:31-301]()

### Normalization Details

The `strip_string` function performs comprehensive normalization to handle inconsistencies across answer formats.

| Normalization Type | Pattern | Replacement/Action |
|-------------------|---------|-------------------|
| Text/unit LaTeX | `\text{...}`, `\mbox{...}` | Extract inner content |
| Degree symbols | `^{\circ}`, `\circ`, `°` | Remove |
| Percentage | `\%`, `%` | Remove |
| Unit text | `degrees`, `inches^2`, `square inches` | Remove (case-insensitive) |
| Newlines | `\n` | Remove |
| Trailing period | Final `.` | Remove |
| LaTeX spacing | `\!`, `\ `, `\\` | Normalize or remove |
| Fraction variants | `tfrac`, `dfrac` | Convert to `frac` |
| Brackets | `\left`, `\right` | Remove |
| Dollar signs | `$` | Remove |
| Zero-width space | `\u200b` | Remove |

Additional fixup functions handle malformed LaTeX:
- `_fix_fracs`: Ensures proper brace formatting for `\frac` commands [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:54-83]()
- `_fix_sqrt`: Wraps arguments to `\sqrt` in braces [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:86-88]()

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:91-134]()

### Symbolic Equality

The `symbolic_equal` function attempts symbolic comparison using either `latex2sympy2` (if available) or plain SymPy parsing.

```mermaid
graph TB
    START["symbolic_equal(a, b)"]
    
    CHECK_LIB{"latex2sympy<br/>available?"}
    
    LATEX_PARSE["latex2sympy(a)<br/>latex2sympy(b)"]
    EXPR_PARSE["parse_expr(a)<br/>parse_expr(b)"]
    
    SIMPLIFY["simplify(parsed_a - parsed_b)"]
    CHECK_ZERO{"result == 0?"}
    
    TIMEOUT["Set 10s timeout<br/>using signal.alarm"]
    
    START --> CHECK_LIB
    
    CHECK_LIB -->|No| TIMEOUT
    TIMEOUT --> SIMPLIFY
    
    CHECK_LIB -->|Yes| LATEX_PARSE
    LATEX_PARSE --> SIMPLIFY
    LATEX_PARSE -->|"Fallback on error"| EXPR_PARSE
    EXPR_PARSE --> SIMPLIFY
    
    SIMPLIFY --> CHECK_ZERO
    CHECK_ZERO -->|Yes| RETURN_TRUE["return True"]
    CHECK_ZERO -->|No| RETURN_FALSE["return False"]
    
    SIMPLIFY -->|"Exception"| RETURN_FALSE
```

**Timeout Protection**: For non-LaTeX parsing, a 10-second timeout prevents indefinite hangs on complex expressions [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:192-204]().

**Fallback Parsing**: If `latex2sympy` fails, falls back to SymPy's `parse_expr` [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:206-220]().

**Simplification Check**: Compares expressions by simplifying their difference and checking for zero.

Sources: [alphaapollo/core/environments/informal_math_training/utils/qwen_math.py:186-220]()

## Multi-Process Environment Wrapper

The vectorized environment wrapper enables parallel execution of multiple environments across processes for training efficiency.

### Instantiation

The `build_informal_math_training_envs` function creates the multi-process wrapper with specified configuration.

```mermaid
graph LR
    FACTORY["build_informal_math_training_envs"]
    PARAMS["seed, env_num,<br/>group_n, is_train,<br/>env_config"]
    
    CREATE["InformalMathTrainingMultiProcessEnv"]
    
    WORKER["Create env_num environments"]
    PROCESS["Distribute across group_n processes"]
    
    FACTORY --> PARAMS
    PARAMS --> CREATE
    CREATE --> WORKER
    WORKER --> PROCESS
    PROCESS --> RETURN["return multi_process_env"]
```

**Parameters**:
- `seed`: Random seed for environment initialization
- `env_num`: Number of parallel environments (typically matches batch size)
- `group_n`: Number of process groups for distribution (from `config.env.rollout.n`)
- `is_train`: Training vs. validation mode flag
- `env_config`: Configuration object with tool and memory settings

**Process Distribution**: Environments are distributed across `group_n` worker processes for parallel execution.

The factory is called from `make_envs` at [alphaapollo/core/environments/env_manager.py:429-430]() for training and [alphaapollo/core/environments/env_manager.py:431]() for validation.

Sources: [alphaapollo/core/environments/env_manager.py:426-435](), [alphaapollo/core/environments/informal_math_training/__init__.py:16]()

### Reset and Step Operations

The multi-process wrapper parallelizes reset and step operations across worker processes.

```mermaid
sequenceDiagram
    participant Manager
    participant Wrapper as MultiProcessEnv
    participant Workers as Worker Processes
    participant Envs as Single Environments
    
    Note over Manager,Envs: Reset Operation
    Manager->>Wrapper: reset(kwargs=[...])
    Wrapper->>Workers: Distribute kwargs to workers
    Workers->>Envs: Initialize each env with kwargs
    Envs-->>Workers: obs, info
    Workers-->>Wrapper: Collect obs, infos
    Wrapper-->>Manager: batch_obs, batch_infos
    
    Note over Manager,Envs: Step Operation
    Manager->>Wrapper: step(actions, text_actions)
    Wrapper->>Workers: Distribute actions to workers
    Workers->>Envs: Execute action in each env
    Envs-->>Workers: obs, reward, done, info
    Workers-->>Wrapper: Collect results
    Wrapper-->>Manager: batch_obs, batch_rewards,<br/>batch_dones, batch_infos
```

**Batch Distribution**: Actions and kwargs are distributed to worker processes based on environment indices.

**Result Collection**: Worker processes execute environments in parallel and return results synchronously.

**Synchronization**: The wrapper ensures all workers complete before returning batched results to the manager.

Sources: [alphaapollo/core/environments/env_manager.py:299-342]()

## Configuration

The training environment supports extensive configuration through the config hierarchy under `config.env.informal_math`.

### Configuration Schema

| Configuration Key | Type | Default | Description |
|------------------|------|---------|-------------|
| `memory_type` | `str` | `"simple"` | Memory type: `"simple"`, `"score"`, or `"ndimensional"` |
| `enable_python_code` | `bool` | `False` | Enable Python code execution tool |
| `enable_local_rag` | `bool` | `False` | Enable local RAG retrieval tool |
| `execution_mode` | `str` | `"agentic"` | Execution mode (for future extension) |
| `history_length` | `int` | `0` | Number of historical steps to include in observations |
| `max_steps` | `int` | `10` | Maximum number of turns per episode |

### Configuration Access Pattern

```mermaid
graph TB
    CONFIG["OmegaConf Config Object"]
    
    SELECT["OmegaConf.select(config, key_path)"]
    
    MEMORY["config.env.informal_math.memory_type"]
    PYTHON["config.env.informal_math.enable_python_code"]
    RAG["config.env.informal_math.enable_local_rag"]
    MODE["config.env.informal_math.execution_mode"]
    HISTORY["config.env.history_length"]
    STEPS["config.env.max_steps"]
    
    CONFIG --> SELECT
    SELECT --> MEMORY
    SELECT --> PYTHON
    SELECT --> RAG
    SELECT --> MODE
    SELECT --> HISTORY
    SELECT --> STEPS
    
    MEMORY --> INIT["__init__ memory selection"]
    PYTHON --> PROMPT["build_text_obs prompt selection"]
    RAG --> PROMPT
    MODE --> PROMPT
    HISTORY --> MEMORY_FETCH["Memory fetch length"]
    STEPS --> PROMPT
```

**Safe Access**: Uses `OmegaConf.select` with fallback defaults to handle missing configuration keys gracefully [alphaapollo/core/environments/env_manager.py:366-370]().

**Tool Configuration**: Tool flags are bundled into a `tool_config` dict for prompt generation [alphaapollo/core/environments/env_manager.py:372-376]().

Sources: [alphaapollo/core/environments/env_manager.py:286-296](), [alphaapollo/core/environments/env_manager.py:352-376]()

## Integration with Workflows

The training environment integrates with SFT and RL workflows through the environment manager interface.

### Workflow Integration Points

```mermaid
graph TB
    subgraph "Workflow Layer"
        SFT["SFT Workflow"]
        RL["RL Workflow"]
    end
    
    subgraph "Environment Layer"
        FACTORY["make_envs(config)"]
        MANAGER["InformalMathTrainingEnvironmentManager"]
    end
    
    subgraph "Data Layer"
        DATASET["Training Dataset"]
        VAL_DATASET["Validation Dataset"]
    end
    
    subgraph "Model Layer"
        POLICY["Policy Model"]
    end
    
    SFT --> FACTORY
    RL --> FACTORY
    
    FACTORY -->|"env_name='informal_math_training'"| MANAGER
    
    MANAGER --> DATASET
    MANAGER --> VAL_DATASET
    
    POLICY -->|"text_actions"| MANAGER
    MANAGER -->|"observations,<br/>rewards, dones"| POLICY
```

**Factory Selection**: Workflows call `make_envs` with `config.env.env_name="informal_math_training"` to instantiate training environments [alphaapollo/core/environments/env_manager.py:425-435]().

**Batch Processing**: Environments process batches matching `config.data.train_batch_size` for training and `config.data.val_batch_size` for validation.

**Policy Interface**: Policy models receive text observations and return text actions, which the environment validates and executes.

**Reward Computation**: Sparse rewards (0 or 1) are computed only at terminal states using Qwen2.5-Math evaluation.

Sources: [alphaapollo/core/environments/env_manager.py:412-454]()

---