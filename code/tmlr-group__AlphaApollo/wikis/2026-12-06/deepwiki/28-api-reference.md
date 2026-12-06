# API Reference

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/__init__.py](alphaapollo/__init__.py)
- [alphaapollo/core/environments/base.py](alphaapollo/core/environments/base.py)
- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)

</details>



This document provides comprehensive API documentation for all public classes, functions, and interfaces in the AlphaApollo framework. It covers the primary entry points for workflows, environment management systems, and utility functions. For conceptual overviews of the architecture, see [Core Architecture](#4). For detailed implementation guides for specific environments, see [Environment System](#5).

---

## Public API Surface

The AlphaApollo package exposes four workflow functions as its primary public API. These workflows represent different paradigms for working with agentic reasoning systems.

```mermaid
graph TB
    subgraph "alphaapollo/__init__.py"
        API["alphaapollo package"]
    end
    
    subgraph "Public Workflows"
        TEST["test()"]
        SFT["sft()"]
        RL["rl()"]
        EVO["evo()"]
    end
    
    subgraph "Internal APIs"
        ENV_MGR["Environment Managers"]
        FACTORY["make_envs()"]
        BASE["EnvironmentManagerBase"]
    end
    
    API --> TEST
    API --> SFT
    API --> RL
    API --> EVO
    
    TEST -.-> ENV_MGR
    SFT -.-> ENV_MGR
    RL -.-> ENV_MGR
    EVO -.-> ENV_MGR
    
    ENV_MGR --> FACTORY
    ENV_MGR --> BASE
    
    style API fill:#f9f9f9
    style TEST fill:#f0f0f0
    style SFT fill:#f0f0f0
    style RL fill:#f0f0f0
    style EVO fill:#f0f0f0
```

**Public Workflow Functions**

| Function | Purpose | Module Path |
|----------|---------|-------------|
| `test` | Agentic reasoning evaluation with tool integration | `alphaapollo.workflows.api` |
| `sft` | Supervised fine-tuning workflow | `alphaapollo.workflows.api` |
| `rl` | Reinforcement learning workflow | `alphaapollo.workflows.api` |
| `evo` | Self-evolution workflow with policy-verifier paradigm | `alphaapollo.workflows.api` |

**Sources:** [alphaapollo/__init__.py:1-5]()

---

## Environment Manager Base API

The `EnvironmentManagerBase` class defines the core interface that all environment managers must implement. This abstract base class establishes the contract for environment lifecycle management, observation building, and success evaluation.

### Class: `EnvironmentManagerBase`

**Location:** `alphaapollo.core.environments.base`

#### Constructor

```python
def __init__(self, envs, projection_f, config)
```

**Parameters:**
- `envs`: Vectorized environment instance containing multiple sub-environments
- `projection_f`: Function that maps text actions to environment-specific actions
- `config`: Configuration object containing environment and workflow settings

**Sources:** [alphaapollo/core/environments/base.py:36-48]()

#### Method: `reset`

```python
def reset(self, kwargs) -> Dict[str, Any]
```

Resets all environments and returns initial observations.

**Parameters:**
- `kwargs` (Dict): Additional keyword arguments for environment reset

**Returns:**
- `Dict[str, Any]` with keys:
  - `'text'` (None or List[str]): Textual observations
  - `'image'` (np.ndarray or torch.Tensor): Image observations
  - `'anchor'` (None or Any): Anchor observation without histories

**Sources:** [alphaapollo/core/environments/base.py:50-63]()

#### Method: `step`

```python
def step(self, text_actions: List[str]) -> Tuple[Dict, np.ndarray, np.ndarray, List[Dict]]
```

Executes text actions and returns next state, rewards, done flags, and info.

**Parameters:**
- `text_actions` (List[str]): List of text actions to execute

**Returns:**
- `next_observations` (Dict): Dictionary with `'text'`, `'image'`, `'anchor'` keys
- `rewards` (np.ndarray or torch.Tensor): Reward values for each environment
- `dones` (np.ndarray or torch.Tensor): Boolean flags indicating episode completion
- `infos` (List[Dict]): Per-environment information dictionaries, includes `'is_action_valid'`

**Sources:** [alphaapollo/core/environments/base.py:65-99]()

#### Method: `build_text_obs`

```python
def build_text_obs(self) -> List[str]
```

Builds text observations for the agent. This method must be implemented by subclasses.

**Returns:**
- `List[str]`: Processed text observations for each environment

**Sources:** [alphaapollo/core/environments/base.py:101-108]()

#### Method: `success_evaluator`

```python
def success_evaluator(self, *args, **kwargs) -> Dict[str, np.ndarray]
```

Evaluates episode success by checking `info['won']` in the last step with active masks.

**Keyword Arguments:**
- `total_infos`: List of information dictionaries from all steps
- `total_batch_list`: List of batch items with active masks

**Returns:**
- `Dict[str, np.ndarray]`: Dictionary containing `'success_rate'` and per-source success rates

**Sources:** [alphaapollo/core/environments/base.py:116-145]()

#### Method: `close`

```python
def close(self) -> None
```

Closes the environment and releases resources.

**Sources:** [alphaapollo/core/environments/base.py:110-114]()

---

## Environment Manager Implementations

AlphaApollo provides two concrete environment manager implementations for informal mathematics tasks.

```mermaid
classDiagram
    class EnvironmentManagerBase {
        +envs
        +projection_f
        +config
        +__init__(envs, projection_f, config)
        +reset(kwargs) Dict
        +step(text_actions) Tuple
        +build_text_obs() List[str]
        +success_evaluator(**kwargs) Dict
        +close() None
    }
    
    class InformalMathTrainingEnvironmentManager {
        +memory: Memory
        +tasks: List[str]
        +__init__(envs, projection_f, config)
        +reset(kwargs) Tuple
        +step(text_actions) Tuple
        +build_text_obs(text_obs, init, verifier) List[str]
    }
    
    class InformalMathEvolvingEnvironmentManager {
        +memory: Memory
        +tasks: List[str]
        +policy_solutions: Dict
        +__init__(envs, projection_f, config)
        +reset(kwargs, verifier, use_previous_solutions) Tuple
        +step(text_actions, store_full_action, verifier, ...) Tuple
        +build_text_obs(text_obs, init, verifier, ...) List[str]
        +_sanitize_action_for_memory(action, reason) str
    }
    
    EnvironmentManagerBase <|-- InformalMathTrainingEnvironmentManager
    EnvironmentManagerBase <|-- InformalMathEvolvingEnvironmentManager
```

**Sources:** [alphaapollo/core/environments/base.py:36-176](), [alphaapollo/core/environments/env_manager.py:281-409](), [alphaapollo/core/environments/env_manager.py:53-279]()

### Class: `InformalMathTrainingEnvironmentManager`

**Location:** `alphaapollo.core.environments.env_manager`

This manager handles training scenarios for informal mathematics tasks with memory management.

#### Constructor

```python
def __init__(self, envs, projection_f, config)
```

Initializes memory system based on `config.env.informal_math.memory_type`:
- `"score"`: Creates `EvolvingMemory` sorted by score (descending)
- `"ndimensional"`: Creates `NDimensionalMemory` with complexity and performance dimensions
- `"simple"`: Creates `SimpleMemory` with no sorting

**Sources:** [alphaapollo/core/environments/env_manager.py:285-297]()

#### Method: `reset`

```python
def reset(self, kwargs) -> Tuple[Dict[str, Any], List[Dict]]
```

Resets environments and initializes memory for batch processing.

**Parameters:**
- `kwargs`: Reset parameters passed to underlying environments

**Returns:**
- `observations` (Dict): Contains `'text'`, `'image'`, `'anchor'` keys
- `infos` (List[Dict]): Environment information

**Internal State:**
- Sets `self.tasks` to observation list
- Resets `self.memory` with batch size

**Sources:** [alphaapollo/core/environments/env_manager.py:299-311]()

#### Method: `step`

```python
def step(self, text_actions: List[str]) -> Tuple[Dict, np.ndarray, np.ndarray, List[Dict]]
```

Executes actions and stores results in memory.

**Memory Storage:**
- For `"score"` or `"ndimensional"` memory: stores `text_obs`, `action`, and `meta_info.score`
- For `"simple"` memory: stores only `text_obs` and `action`

**Sources:** [alphaapollo/core/environments/env_manager.py:313-342]()

#### Method: `build_text_obs`

```python
def build_text_obs(self, text_obs: List[str], init: bool = False, verifier: bool = False) -> List[str]
```

Builds text observations with optional history context.

**Parameters:**
- `text_obs` (List[str]): Raw text observations from environment
- `init` (bool): Whether this is initial observation (no history)
- `verifier` (bool): Unused in training manager

**Behavior:**
- Fetches historical context from memory if `config.env.history_length > 0`
- Retrieves `enable_python_code` and `enable_local_rag` flags from config
- Uses prompt templates from `get_policy_training_prompt()`
- Formats prompts with question, memory context, and step count

**Sources:** [alphaapollo/core/environments/env_manager.py:344-388]()

---

### Class: `InformalMathEvolvingEnvironmentManager`

**Location:** `alphaapollo.core.environments.env_manager`

This manager handles self-evolution scenarios with policy and verifier agents.

#### Constructor

```python
def __init__(self, envs, projection_f, config)
```

Initializes memory based on `config.env.informal_math_evolving.memory_type`:
- `"score"`: `EvolvingMemory` sorted by score
- `"ndimensional"`: `NDimensionalMemory` with complexity/performance dimensions
- `"simple"`: `SimpleMemory`

**Sources:** [alphaapollo/core/environments/env_manager.py:57-69]()

#### Method: `reset`

```python
def reset(self, kwargs, verifier: bool = False, use_previous_solutions: bool = False) -> Tuple[Dict[str, Any], List[Dict]]
```

Resets environments with additional verifier and previous solution support.

**Parameters:**
- `kwargs`: Reset parameters including question data
- `verifier` (bool): Whether to use verifier prompts
- `use_previous_solutions` (bool): Whether to include previous solutions in prompt

**Behavior:**
- Extracts `self.tasks` from `kwargs` using `"question"` key
- Resets memory with batch size
- Builds initial observations with appropriate prompt template

**Sources:** [alphaapollo/core/environments/env_manager.py:80-99]()

#### Method: `step`

```python
def step(
    self, 
    text_actions: List[str], 
    store_full_action: bool = False,
    verifier: bool = False, 
    use_previous_solutions: bool = False,
    previous_solutions: str = "",
    env_dones: List[bool] | None = None,
) -> Tuple[Dict, np.ndarray, np.ndarray, List[Dict]]
```

Executes actions with special handling for empty actions and report blocks.

**Special Behavior:**
- Forces episode termination for empty actions (sets `done_reasons[idx] = "empty_action"`)
- Forces termination when `<report>` tags detected (sets `done_reasons[idx] = "report"`)
- Sanitizes actions before storing in memory using `_sanitize_action_for_memory()`
- Respects `env_dones` parameter to maintain already-completed environments

**Memory Storage:**
- Stores sanitized actions to prevent empty or report blocks in history
- Can store either full action or projected action based on `store_full_action` flag

**Info Dictionary Additions:**
- `'is_action_valid'`: Validity flag for each action
- `'forced_done'`: True if episode was forcibly terminated
- `'done_reason'`: Reason for forced termination
- `'already_done'`: True if environment was already done before this step

**Sources:** [alphaapollo/core/environments/env_manager.py:101-184]()

#### Static Method: `_sanitize_action_for_memory`

```python
@staticmethod
def _sanitize_action_for_memory(action: str, reason: str | None) -> str
```

Ensures empty actions or report blocks are not persisted into memory.

**Parameters:**
- `action` (str): The action string to sanitize
- `reason` (str | None): Reason for sanitization (`"empty_action"`, `"report"`, or None)

**Returns:**
- Sanitized action string:
  - `"[EMPTY_ACTION]"` if reason is `"empty_action"`
  - `"[REPORT_REDACTED]"` if reason is `"report"`
  - `"[UNSPECIFIED_ACTION]"` if action is empty
  - Original action otherwise

**Sources:** [alphaapollo/core/environments/env_manager.py:71-78]()

#### Method: `build_text_obs`

```python
def build_text_obs(
    self,
    text_obs: List[str],
    init: bool = False,
    verifier: bool = False,
    use_previous_solutions: bool = False,
    previous_solutions: str = ""
) -> List[str]
```

Builds observations with policy/verifier-specific prompts.

**Prompt Selection:**
- If `verifier=True` and `init=True`: Uses `get_verifier_prompt()` without history
- If `verifier=True` and `init=False`: Uses `get_verifier_prompt()` with history and stored policy solutions
- If `verifier=False`: Uses `get_policy_prompt()` with appropriate history

**Configuration:**
- `enable_python_code`: From `config.env.informal_math_evolving.enable_python_code`
- `enable_local_rag`: From `config.env.informal_math_evolving.enable_local_rag`

**Sources:** [alphaapollo/core/environments/env_manager.py:186-258]()

---

## Environment Factory API

The `make_envs` factory function creates appropriate environment managers based on configuration.

```mermaid
graph LR
    CONFIG["config.env.env_name"]
    FACTORY["make_envs(config)"]
    
    subgraph "Training Path"
        TRAIN_CHECK{"contains<br/>'informal_math_training'?"}
        TRAIN_BUILD["build_informal_math_training_envs()"]
        TRAIN_PROJ["informal_math_training_projection()"]
        TRAIN_MGR["InformalMathTrainingEnvironmentManager"]
    end
    
    subgraph "Evolving Path"
        EVO_CHECK{"contains<br/>'informal_math_evolving'?"}
        EVO_BUILD["build_informal_math_evolving_envs()"]
        EVO_PROJ["informal_math_evolving_projection()"]
        EVO_MGR["InformalMathEvolvingEnvironmentManager"]
    end
    
    CONFIG --> FACTORY
    FACTORY --> TRAIN_CHECK
    FACTORY --> EVO_CHECK
    
    TRAIN_CHECK -->|yes| TRAIN_BUILD
    TRAIN_BUILD --> TRAIN_PROJ
    TRAIN_PROJ --> TRAIN_MGR
    
    EVO_CHECK -->|yes| EVO_BUILD
    EVO_BUILD --> EVO_PROJ
    EVO_PROJ --> EVO_MGR
    
    TRAIN_MGR --> RETURN["return envs, val_envs"]
    EVO_MGR --> RETURN
```

### Function: `make_envs`

```python
def make_envs(config) -> Tuple[EnvironmentManagerBase, EnvironmentManagerBase]
```

**Location:** `alphaapollo.core.environments.env_manager`

Creates training and validation environment managers based on configuration.

**Parameters:**
- `config`: Configuration object with the following required fields:
  - `config.env.env_name`: Environment type identifier
  - `config.env.rollout.n`: Number of worker groups (must be integer)
  - `config.env.seed`: Random seed
  - `config.data.train_batch_size`: Training batch size
  - `config.data.val_batch_size`: Validation batch size
  - `config.env.resources_per_worker`: Resource allocation per worker

**Returns:**
- `envs` (EnvironmentManagerBase): Training environment manager
- `val_envs` (EnvironmentManagerBase): Validation environment manager

**Supported Environments:**

| Environment Name Pattern | Manager Class | Projection Function | Build Function |
|-------------------------|---------------|---------------------|----------------|
| `"informal_math_training"` | `InformalMathTrainingEnvironmentManager` | `informal_math_training_projection` | `build_informal_math_training_envs` |
| `"informal_math_evolving"` | `InformalMathEvolvingEnvironmentManager` | `informal_math_evolving_projection` | `build_informal_math_evolving_envs` |

**Validation:**
- Raises `ValueError` if `config.env.rollout.n` is not an integer
- Raises `ValueError` if environment name is not supported

**Behavior:**
- Training environments use `group_n = config.env.rollout.n` (or 1 if ≤ 0)
- Validation environments always use `group_n = 1`
- Validation seed is offset by 1000: `config.env.seed + 1000`

**Sources:** [alphaapollo/core/environments/env_manager.py:412-454]()

---

## Data Flow: Reset and Step Lifecycle

This diagram shows how data flows through the environment manager APIs during typical usage.

```mermaid
sequenceDiagram
    participant Client as "Workflow"
    participant Factory as "make_envs()"
    participant Manager as "EnvironmentManager"
    participant Memory as "Memory System"
    participant Envs as "Vectorized Envs"
    participant Projection as "projection_f()"
    
    Client->>Factory: "make_envs(config)"
    Factory->>Manager: "create manager instance"
    Factory->>Client: "return envs, val_envs"
    
    Client->>Manager: "reset(kwargs)"
    Manager->>Envs: "envs.reset()"
    Envs-->>Manager: "obs, infos"
    Manager->>Memory: "memory.reset(batch_size)"
    Manager->>Manager: "build_text_obs(obs, init=True)"
    Manager-->>Client: "observations={'text': [...], 'image': None, 'anchor': obs}, infos"
    
    loop "Each Step"
        Client->>Manager: "step(text_actions)"
        Manager->>Projection: "projection_f(text_actions)"
        Projection-->>Manager: "actions, valids"
        Manager->>Envs: "envs.step(actions)"
        Envs-->>Manager: "next_obs, rewards, dones, infos"
        Manager->>Memory: "memory.store({text_obs, action, meta_info})"
        Manager->>Memory: "memory.fetch(history_length)"
        Memory-->>Manager: "memory_context"
        Manager->>Manager: "build_text_obs(next_obs, init=False)"
        Manager->>Manager: "to_numpy(rewards, dones)"
        Manager-->>Client: "next_observations, rewards, dones, infos"
    end
    
    Client->>Manager: "success_evaluator(total_infos, total_batch_list)"
    Manager->>Manager: "_process_batch() for each batch"
    Manager-->>Client: "{'success_rate': [...], ...}"
    
    Client->>Manager: "close()"
    Manager->>Envs: "envs.close()"
```

**Sources:** [alphaapollo/core/environments/base.py:36-176](), [alphaapollo/core/environments/env_manager.py:281-409](), [alphaapollo/core/environments/env_manager.py:53-279]()

---

## Utility Functions

### Function: `to_numpy`

```python
def to_numpy(data) -> np.ndarray
```

**Location:** `alphaapollo.core.environments.base`

Converts various data types to NumPy arrays.

**Parameters:**
- `data`: Input data of type `torch.Tensor`, `np.ndarray`, `int`, `float`, `bool`, `Tuple`, or `List`

**Returns:**
- `np.ndarray`: NumPy array representation of input

**Behavior:**
- `torch.Tensor`: Detaches, moves to CPU, converts to NumPy
- `np.ndarray`: Returns as-is
- Scalar types (`int`, `float`, `bool`): Wraps in `np.array()`
- Collections (`Tuple`, `List`): Wraps in `np.array()`
- Other types: Raises `ValueError`

**Sources:** [alphaapollo/core/environments/base.py:25-34]()

### Function: `parse_gamefile` and `set_gamefile`

```python
def parse_gamefile(infos: List[Dict]) -> List[Optional[str]]
def set_gamefile(infos: List[Dict], gamefile: List[Optional[str]]) -> List[Dict]
```

**Location:** `alphaapollo.core.environments.env_manager`

Helper functions for extracting and setting gamefile information in info dictionaries.

**`parse_gamefile`:**
- Extracts `'extra.gamefile'` from each info dict
- Returns list with `None` for missing entries

**`set_gamefile`:**
- Sets `'extra.gamefile'` in each info dict from gamefile list
- Sets to `None` if key doesn't exist in original info

**Sources:** [alphaapollo/core/environments/env_manager.py:35-50]()

---

## Configuration Schema for Environment Managers

The following table summarizes configuration keys used by environment managers:

| Configuration Path | Type | Used By | Purpose |
|-------------------|------|---------|---------|
| `env.env_name` | str | `make_envs` | Determines environment type |
| `env.rollout.n` | int | `make_envs` | Number of worker groups |
| `env.seed` | int | `make_envs` | Random seed |
| `env.history_length` | int | Both managers | Number of history entries to fetch |
| `env.max_steps` | int | Training manager | Maximum steps per episode |
| `env.informal_math.memory_type` | str | Training manager | `"score"`, `"ndimensional"`, or `"simple"` |
| `env.informal_math.enable_python_code` | bool | Training manager | Enable Python code execution tool |
| `env.informal_math.enable_local_rag` | bool | Training manager | Enable local RAG tool |
| `env.informal_math.execution_mode` | str | Training manager | Execution mode (default: `"agentic"`) |
| `env.informal_math_evolving.memory_type` | str | Evolving manager | Memory type selection |
| `env.informal_math_evolving.enable_python_code` | bool | Evolving manager | Enable Python code tool |
| `env.informal_math_evolving.enable_local_rag` | bool | Evolving manager | Enable local RAG tool |
| `data.train_batch_size` | int | `make_envs` | Training batch size |
| `data.val_batch_size` | int | `make_envs` | Validation batch size |

**Sources:** [alphaapollo/core/environments/env_manager.py:53-454]()

---

## API Usage Example Pattern

The typical usage pattern for AlphaApollo APIs follows this structure:

```python
# 1. Import public workflow
from alphaapollo import rl  # or test, sft, evo

# 2. Workflow handles environment creation internally via make_envs()
# 3. Environment manager lifecycle:
#    - make_envs(config) creates managers
#    - manager.reset(kwargs) initializes episodes
#    - manager.step(text_actions) executes actions
#    - manager.build_text_obs() constructs prompts
#    - manager.success_evaluator() computes metrics
#    - manager.close() releases resources
```

For detailed workflow-specific APIs, see [Workflow APIs](#9.1). For environment-specific implementation details, see [Environment Manager APIs](#9.2) and [Environment Core APIs](#9.3).

**Sources:** [alphaapollo/__init__.py:1-5](), [alphaapollo/core/environments/env_manager.py:412-454]()

---