# Environment Manager APIs

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/base.py](alphaapollo/core/environments/base.py)
- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)

</details>



## Purpose and Scope

This document provides comprehensive API documentation for the Environment Manager system in AlphaApollo. Environment Managers act as the bridge between high-level workflows and low-level environment implementations, handling observation construction, action projection, memory management, and success evaluation.

For conceptual information about the environment system architecture, see [Environment System](#5). For details on the underlying environment implementations (single and multi-process), see [Environment Core APIs](#9.3). For tool and memory subsystems used by these managers, see [Tools and Memory Systems](#6).

## Architecture Overview

Environment Managers follow a three-layer architecture: a factory function creates managers based on configuration, managers inherit from an abstract base class, and each manager wraps vectorized multi-process environments.

```mermaid
graph TB
    subgraph Factory["Factory Layer"]
        make_envs["make_envs(config)"]
    end
    
    subgraph Base["Abstract Layer"]
        EnvironmentManagerBase["EnvironmentManagerBase"]
    end
    
    subgraph Concrete["Concrete Implementations"]
        TrainingMgr["InformalMathTrainingEnvironmentManager"]
        EvolvingMgr["InformalMathEvolvingEnvironmentManager"]
    end
    
    subgraph Wrapped["Wrapped Environments"]
        TrainingEnv["InformalMathTrainingMultiProcessEnv"]
        EvolvingEnv["InformalMathEvolvingMultiProcessEnv"]
    end
    
    subgraph Memory["Memory Systems"]
        EvolvingMemory["EvolvingMemory"]
        NDimensionalMemory["NDimensionalMemory"]
        SimpleMemory["SimpleMemory"]
    end
    
    make_envs -->|"creates"| TrainingMgr
    make_envs -->|"creates"| EvolvingMgr
    
    EnvironmentManagerBase -->|"inherited by"| TrainingMgr
    EnvironmentManagerBase -->|"inherited by"| EvolvingMgr
    
    TrainingMgr -->|"wraps"| TrainingEnv
    EvolvingMgr -->|"wraps"| EvolvingEnv
    
    TrainingMgr -->|"uses"| EvolvingMemory
    TrainingMgr -->|"uses"| NDimensionalMemory
    TrainingMgr -->|"uses"| SimpleMemory
    
    EvolvingMgr -->|"uses"| EvolvingMemory
    EvolvingMgr -->|"uses"| NDimensionalMemory
    EvolvingMgr -->|"uses"| SimpleMemory
```

**Sources:** [alphaapollo/core/environments/base.py:36-176](), [alphaapollo/core/environments/env_manager.py:53-454]()

## EnvironmentManagerBase

The abstract base class defining the Environment Manager interface. All concrete implementations must implement or override these methods.

### Class Definition

```mermaid
classDiagram
    class EnvironmentManagerBase {
        +envs: MultiProcessEnv
        +projection_f: Callable
        +config: Config
        +__init__(envs, projection_f, config)
        +reset(kwargs) Dict~str,Any~
        +step(text_actions) Tuple
        +build_text_obs() List~str~
        +close() None
        +success_evaluator(**kwargs) Dict~str,ndarray~
        +save_image(image, step) None
        #_process_batch(batch_idx, total_batch_list, total_infos, success)
    }
```

**Sources:** [alphaapollo/core/environments/base.py:36-176]()

### Constructor

```python
__init__(self, envs, projection_f, config)
```

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `envs` | Vectorized Environment | Environment instance containing multiple sub-environments |
| `projection_f` | Callable | Function mapping text actions to environment actions |
| `config` | Config | Configuration object |

**Sources:** [alphaapollo/core/environments/base.py:37-48]()

### reset

```python
def reset(self, kwargs) -> Dict[str, Any]
```

Resets all environments and returns initial observations.

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `kwargs` | Dict | Additional keyword arguments for environment reset |

**Returns:**

| Key | Type | Description |
|-----|------|-------------|
| `text` | None or List[str] | Textual observation (base implementation returns None) |
| `image` | np.ndarray or torch.Tensor | Image observation |
| `anchor` | None or Any | Anchor observation without histories or additional info |

**Additional Returns:** `infos` (List[Dict]) - Environment metadata

**Sources:** [alphaapollo/core/environments/base.py:50-63]()

### step

```python
def step(self, text_actions: List[str]) -> Tuple[Dict[str, Any], np.ndarray, np.ndarray, List[Dict]]
```

Executes text actions and returns the next state.

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `text_actions` | List[str] | List of text actions to execute |

**Returns:**

| Return Value | Type | Description |
|--------------|------|-------------|
| `next_observations` | Dict[str, Any] | Observations with keys 'text', 'image', 'anchor' |
| `rewards` | np.ndarray or torch.Tensor | Rewards from environment |
| `dones` | np.ndarray or torch.Tensor | Done flags for each environment |
| `infos` | List[Dict] | Additional information including 'is_action_valid' |

**Processing Flow:**

```mermaid
sequenceDiagram
    participant Manager as "EnvironmentManagerBase"
    participant Projection as "projection_f"
    participant Env as "envs"
    participant Helper as "to_numpy"
    
    Manager->>Projection: "text_actions"
    Projection-->>Manager: "actions, valids"
    Manager->>Env: "step(actions)"
    Env-->>Manager: "next_obs, rewards, dones, infos"
    Manager->>Helper: "convert rewards, dones"
    Helper-->>Manager: "numpy arrays"
    Manager->>Manager: "add is_action_valid to infos"
    Manager-->>Manager: "return observations, rewards, dones, infos"
```

**Sources:** [alphaapollo/core/environments/base.py:65-99]()

### build_text_obs

```python
def build_text_obs(self) -> List[str]
```

Abstract method to build text observations for the agent. Must be implemented by subclasses.

**Returns:** List of processed text observations

**Sources:** [alphaapollo/core/environments/base.py:101-108]()

### success_evaluator

```python
def success_evaluator(self, *args, **kwargs) -> Dict[str, np.ndarray]
```

Evaluates if episodes are successful by checking `info['won']` of the last active step.

**Keyword Arguments:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `total_infos` | List[List[Dict]] | Info dictionaries from all steps and batches |
| `total_batch_list` | List[List[Dict]] | Batch data including active_masks |

**Returns:**

| Key | Type | Description |
|-----|------|-------------|
| `success_rate` | np.ndarray | 1 if episode successful, 0 otherwise |

**Sources:** [alphaapollo/core/environments/base.py:116-145]()

### Utility Methods

#### close

```python
def close(self) -> None
```

Closes the environment and releases resources.

**Sources:** [alphaapollo/core/environments/base.py:110-114]()

#### save_image

```python
def save_image(self, image, step)
```

Saves an image to disk for debugging or visualization.

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `image` | np.ndarray or torch.Tensor | Image to save |
| `step` | int | Step number for filename |

**Sources:** [alphaapollo/core/environments/base.py:146-176]()

## InformalMathTrainingEnvironmentManager

Environment manager for training scenarios with informal mathematics tasks. Manages multi-turn reasoning with tool execution and memory-enhanced observations.

### Class Structure

```mermaid
graph LR
    subgraph Initialization["Initialization"]
        Config["config.env.informal_math"]
        MemoryType["memory_type"]
    end
    
    subgraph MemorySelection["Memory System Selection"]
        Score["score → EvolvingMemory"]
        NDim["ndimensional → NDimensionalMemory"]
        Simple["simple → SimpleMemory"]
    end
    
    subgraph CoreMethods["Core Methods"]
        Reset["reset(kwargs)"]
        Step["step(text_actions)"]
        BuildObs["build_text_obs(text_obs, init)"]
    end
    
    subgraph Components["Components Used"]
        Projection["informal_math_training_projection"]
        Prompts["get_policy_training_prompt"]
        Memory["self.memory"]
    end
    
    Config -->|"reads"| MemoryType
    MemoryType -->|"selects"| Score
    MemoryType -->|"selects"| NDim
    MemoryType -->|"selects"| Simple
    
    Reset -->|"initializes"| Memory
    Step -->|"uses"| Projection
    Step -->|"stores to"| Memory
    BuildObs -->|"fetches from"| Memory
    BuildObs -->|"uses"| Prompts
```

**Sources:** [alphaapollo/core/environments/env_manager.py:281-408]()

### Constructor

```python
def __init__(self, envs, projection_f, config)
```

Initializes the training environment manager with appropriate memory system based on configuration.

**Memory Type Selection:**

| Config Value | Memory Class | Description |
|--------------|--------------|-------------|
| `"score"` | `EvolvingMemory` | Sorted by score, descending |
| `"ndimensional"` | `NDimensionalMemory` | 2D sorting by complexity and performance |
| `"simple"` | `SimpleMemory` | No sorting (FIFO) |

**Sources:** [alphaapollo/core/environments/env_manager.py:285-297]()

### reset

```python
def reset(self, kwargs) -> Tuple[Dict[str, Any], List[Dict]]
```

Resets training environments and initializes memory.

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `kwargs` | List[Dict] | List of environment initialization parameters |

**Returns:**

| Key | Type | Description |
|-----|------|-------------|
| `observations['text']` | List[str] | Initial text observations with prompts |
| `observations['image']` | None | Not used for text environments |
| `observations['anchor']` | List[str] | Copy of raw observations |
| `infos` | List[Dict] | Environment metadata |

**Implementation Details:**
- Stores tasks from observations at [alphaapollo/core/environments/env_manager.py:301]()
- Resets memory with batch size at [alphaapollo/core/environments/env_manager.py:303]()
- Builds initial observations with `init=True` at [alphaapollo/core/environments/env_manager.py:306]()

**Sources:** [alphaapollo/core/environments/env_manager.py:299-311]()

### step

```python
def step(self, text_actions: List[str]) -> Tuple[Dict[str, Any], np.ndarray, np.ndarray, List[Dict]]
```

Executes actions, updates memory, and builds next observations.

**Processing Pipeline:**

```mermaid
flowchart TD
    Input["text_actions: List[str]"]
    Project["projection_f(text_actions)"]
    EnvStep["envs.step(actions, text_actions)"]
    MemStore["memory.store(...)"]
    BuildObs["build_text_obs(next_obs)"]
    AddValid["Add is_action_valid to infos"]
    Convert["Convert to numpy"]
    Output["Return observations, rewards, dones, infos"]
    
    Input --> Project
    Project --> EnvStep
    EnvStep --> MemStore
    MemStore --> BuildObs
    BuildObs --> AddValid
    AddValid --> Convert
    Convert --> Output
```

**Memory Storage:**

The method stores different data based on memory type:
- For `"score"` or `"ndimensional"`: stores `text_obs`, `action`, and `meta_info` with scores at [alphaapollo/core/environments/env_manager.py:316-323]()
- For `"simple"`: stores only `text_obs` and `action` at [alphaapollo/core/environments/env_manager.py:325-328]()

**Sources:** [alphaapollo/core/environments/env_manager.py:313-342]()

### build_text_obs

```python
def build_text_obs(self, text_obs: List[str], init: bool = False, verifier: bool = False) -> List[str]
```

Constructs text observations with memory context and task instructions.

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `text_obs` | List[str] | Required | Raw text observations from environment |
| `init` | bool | False | Whether this is initial observation |
| `verifier` | bool | False | Whether in verifier mode (unused in training) |

**Returns:** List of formatted prompt strings

**Configuration Reading:**

The method reads several configuration flags:
- `history_length`: How many past steps to include at [alphaapollo/core/environments/env_manager.py:352-353]()
- `enable_python_code`: Whether to enable Python tool at [alphaapollo/core/environments/env_manager.py:366]()
- `enable_local_rag`: Whether to enable RAG tool at [alphaapollo/core/environments/env_manager.py:368]()
- `execution_mode`: Execution mode (defaults to "agentic") at [alphaapollo/core/environments/env_manager.py:370]()
- `max_steps`: Maximum steps for episode at [alphaapollo/core/environments/env_manager.py:380,385]()

**Observation Construction Logic:**

```mermaid
flowchart TD
    Start["build_text_obs called"]
    CheckInit{"init == True?"}
    NoHistory["No memory context"]
    CheckHistLen{"history_length > 0?"}
    FetchMem["memory.fetch(history_length)"]
    EmptyMem["Empty memory context"]
    
    CheckTool["Read tool_config flags"]
    BuildToolConfig["Build tool_config dict"]
    
    InitPrompt["get_policy_training_prompt(use_history=False)"]
    HistPrompt["get_policy_training_prompt(use_history=True)"]
    
    FormatInit["Format with question only"]
    FormatHist["Format with question, memory, step_count"]
    
    Output["Return formatted prompts"]
    
    Start --> CheckInit
    CheckInit -->|"Yes"| NoHistory
    CheckInit -->|"No"| CheckHistLen
    CheckHistLen -->|"Yes"| FetchMem
    CheckHistLen -->|"No"| EmptyMem
    
    NoHistory --> CheckTool
    FetchMem --> CheckTool
    EmptyMem --> CheckTool
    
    CheckTool --> BuildToolConfig
    BuildToolConfig --> CheckInit
    CheckInit -->|"Yes"| InitPrompt
    CheckInit -->|"No"| HistPrompt
    
    InitPrompt --> FormatInit
    HistPrompt --> FormatHist
    
    FormatInit --> Output
    FormatHist --> Output
```

**Sources:** [alphaapollo/core/environments/env_manager.py:344-388]()

## InformalMathEvolvingEnvironmentManager

Environment manager for self-evolution scenarios, supporting both policy and verifier agents with advanced memory management and forced termination on illegal actions.

### Class Structure and Differences

```mermaid
graph TB
    subgraph Common["Common with Training Manager"]
        MemSystems["Memory System Selection"]
        BaseInterface["EnvironmentManagerBase Interface"]
    end
    
    subgraph Unique["Unique Features"]
        VerifierMode["Verifier Mode Support"]
        PrevSolutions["Previous Solutions Tracking"]
        ForcedTermination["Forced Termination Logic"]
        ActionSanitization["Action Sanitization"]
        PolicyStorage["Policy Solution Storage"]
    end
    
    subgraph SpecialMethods["Special Methods"]
        SanitizeAction["_sanitize_action_for_memory"]
        ProcessBatch["_process_batch with data_source tracking"]
    end
    
    Common -.->|"extends"| Unique
    Unique --> SpecialMethods
```

**Sources:** [alphaapollo/core/environments/env_manager.py:53-279]()

### Constructor

```python
def __init__(self, envs, projection_f, config)
```

Similar to training manager but reads from `config.env.informal_math_evolving` instead of `config.env.informal_math`.

**Sources:** [alphaapollo/core/environments/env_manager.py:57-69]()

### _sanitize_action_for_memory

```python
@staticmethod
def _sanitize_action_for_memory(action: str, reason: str | None) -> str
```

Static method ensuring illegal or empty actions are never persisted as-is into memory.

**Sanitization Rules:**

| Reason | Input | Output |
|--------|-------|--------|
| `"empty_action"` | Empty string | `"[EMPTY_ACTION]"` |
| `"report"` | Contains `<report>` | `"[REPORT_REDACTED]"` |
| `None` | Any string | Original action or `"[UNSPECIFIED_ACTION]"` if empty |

**Sources:** [alphaapollo/core/environments/env_manager.py:72-78]()

### reset

```python
def reset(self, kwargs, verifier: bool = False, use_previous_solutions: bool = False) -> Tuple[Dict[str, Any], List[Dict]]
```

Resets evolving environments with support for verifier mode and previous solutions.

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `kwargs` | List[Dict] | Required | Environment initialization parameters |
| `verifier` | bool | False | Whether to use verifier prompt |
| `use_previous_solutions` | bool | False | Whether to include previous solutions in prompt |

**Key Differences from Training Reset:**

1. Extracts tasks from `kwargs` instead of observations: [alphaapollo/core/environments/env_manager.py:83]()
2. Passes verifier and previous solutions flags to `build_text_obs`: [alphaapollo/core/environments/env_manager.py:88-94]()
3. Retrieves previous solutions from `kwargs[0]` if available: [alphaapollo/core/environments/env_manager.py:93]()

**Sources:** [alphaapollo/core/environments/env_manager.py:80-99]()

### step

```python
def step(
    self, 
    text_actions: List[str], 
    store_full_action: bool = False,
    verifier: bool = False, 
    use_previous_solutions: bool = False,
    previous_solutions: str = "",
    env_dones: List[bool] | None = None,
) -> Tuple[Dict[str, Any], np.ndarray, np.ndarray, List[Dict]]
```

Enhanced step method with forced termination logic and action sanitization.

**Additional Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `store_full_action` | bool | False | Store full text action vs. projected action |
| `verifier` | bool | False | Verifier mode flag |
| `use_previous_solutions` | bool | False | Include previous solutions |
| `previous_solutions` | str | "" | Previous solution text |
| `env_dones` | List[bool] or None | None | Pre-existing done flags to preserve |

**Forced Termination Logic:**

```mermaid
flowchart TD
    Start["Process each action"]
    CheckEmpty{"Is action empty?"}
    CheckReport{"Contains <report>?"}
    SetEmptyDone["force_done[i] = True<br/>reason = 'empty_action'<br/>valids[i] = 0"]
    SetReportDone["force_done[i] = True<br/>reason = 'report'"]
    NoForce["force_done[i] = False"]
    
    Sanitize["sanitize action for memory"]
    EnvStep["envs.step()"]
    
    CheckEnvDones{"env_dones provided?"}
    PreserveDone["Keep dones[i] = True<br/>rewards[i] = 0"]
    
    ApplyForce["Apply force_done flags<br/>Add 'forced_done' to infos"]
    
    StoreMemory["memory.store()"]
    BuildObs["build_text_obs()"]
    Return["Return observations, rewards, dones, infos"]
    
    Start --> CheckEmpty
    CheckEmpty -->|"Yes"| SetEmptyDone
    CheckEmpty -->|"No"| CheckReport
    CheckReport -->|"Yes"| SetReportDone
    CheckReport -->|"No"| NoForce
    
    SetEmptyDone --> Sanitize
    SetReportDone --> Sanitize
    NoForce --> Sanitize
    
    Sanitize --> EnvStep
    EnvStep --> CheckEnvDones
    CheckEnvDones -->|"Yes"| PreserveDone
    CheckEnvDones -->|"No"| ApplyForce
    PreserveDone --> ApplyForce
    
    ApplyForce --> StoreMemory
    StoreMemory --> BuildObs
    BuildObs --> Return
```

**Implementation Details:**

1. **Empty Action Detection**: At [alphaapollo/core/environments/env_manager.py:123-126](), empty actions trigger forced termination and mark step as invalid
2. **Report Detection**: At [alphaapollo/core/environments/env_manager.py:127-129](), `<report>` tags trigger forced termination (verifier's final response)
3. **Action Sanitization**: Both projected and full actions are sanitized at [alphaapollo/core/environments/env_manager.py:131-136]()
4. **Pre-existing Done Preservation**: At [alphaapollo/core/environments/env_manager.py:141-149](), already-done environments remain done
5. **Forced Termination Application**: At [alphaapollo/core/environments/env_manager.py:152-156](), forced done flags are applied and logged

**Sources:** [alphaapollo/core/environments/env_manager.py:101-184]()

### build_text_obs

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

Builds text observations with support for policy and verifier modes.

**Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `text_obs` | List[str] | Required | Raw observations |
| `init` | bool | False | Initial observation flag |
| `verifier` | bool | False | Use verifier prompt |
| `use_previous_solutions` | bool | False | Include previous solutions |
| `previous_solutions` | str | "" | Previous solution text |

**Prompt Selection Logic:**

```mermaid
flowchart TD
    Start["build_text_obs"]
    
    CheckInit{"init?"}
    CheckVerifier1{"verifier?"}
    CheckVerifier2{"verifier?"}
    
    VerifierInit["get_verifier_prompt<br/>(use_history=False)"]
    PolicyInit["get_policy_prompt<br/>(use_history=False)"]
    
    VerifierHist["get_verifier_prompt<br/>(use_history=True)"]
    PolicyHist["get_policy_prompt<br/>(use_history=True)"]
    
    FormatVerInit["Format with:<br/>question, policy_solution"]
    FormatPolInit["Format with:<br/>question, previous_solutions"]
    
    FormatVerHist["Format with:<br/>question, policy_solution,<br/>memory_context, step_count"]
    FormatPolHist["Format with:<br/>question, memory_context,<br/>step_count, previous_solutions"]
    
    StorePolicy["Store policy_solutions[i]"]
    
    Start --> CheckInit
    CheckInit -->|"Yes"| CheckVerifier1
    CheckInit -->|"No"| CheckVerifier2
    
    CheckVerifier1 -->|"Yes"| VerifierInit
    CheckVerifier1 -->|"No"| PolicyInit
    
    CheckVerifier2 -->|"Yes"| VerifierHist
    CheckVerifier2 -->|"No"| PolicyHist
    
    VerifierInit --> FormatVerInit
    PolicyInit --> FormatPolInit
    
    VerifierHist --> FormatVerHist
    PolicyHist --> FormatPolHist
    
    FormatVerInit --> StorePolicy
    StorePolicy --> FormatVerInit
```

**Verifier Mode Details:**

- Stores policy solutions in `self.policy_solutions` dict at [alphaapollo/core/environments/env_manager.py:223-225]()
- Retrieves stored policy solution for subsequent steps at [alphaapollo/core/environments/env_manager.py:237]()
- Includes policy solution in verifier prompt at [alphaapollo/core/environments/env_manager.py:220,238]()

**Configuration Flags:**

- `enable_python_code`: Read from `config.env.informal_math_evolving.enable_python_code` at [alphaapollo/core/environments/env_manager.py:210]()
- `enable_local_rag`: Read from `config.env.informal_math_evolving.enable_local_rag` at [alphaapollo/core/environments/env_manager.py:211]()

**Sources:** [alphaapollo/core/environments/env_manager.py:186-258]()

### _process_batch

```python
def _process_batch(self, batch_idx, total_batch_list, total_infos, success)
```

Enhanced batch processing with per-data-source success tracking.

**Additional Tracking:**

Beyond the base `success_rate`, this method tracks success by data source:
- Extracts `data_source` from info or tool_infos at [alphaapollo/core/environments/env_manager.py:270-276]()
- Adds `{data_source}_success_rate` metric at [alphaapollo/core/environments/env_manager.py:277]()

**Sources:** [alphaapollo/core/environments/env_manager.py:261-278]()

## Factory Function: make_envs

The factory function that instantiates appropriate environment managers based on configuration.

### Function Signature

```python
def make_envs(config) -> Tuple[EnvironmentManager, EnvironmentManager]
```

**Parameters:**

| Parameter | Type | Description |
|-----------|------|-------------|
| `config` | Config | Configuration object with env.env_name field |

**Returns:**

| Return Value | Description |
|--------------|-------------|
| `envs` | Training environment manager instance |
| `val_envs` | Validation environment manager instance |

### Selection Logic

```mermaid
flowchart TD
    Start["make_envs(config)"]
    
    ValidateN{"config.env.rollout.n<br/>is integer?"}
    Error1["Raise ValueError"]
    
    CalcGroupN["group_n = rollout.n if > 0 else 1"]
    ExtractRes["resources_per_worker from config"]
    
    CheckEnvName{"env_name contains?"}
    
    Training["'informal_math_training'"]
    Evolving["'informal_math_evolving'"]
    Unknown["else"]
    
    BuildTraining["build_informal_math_training_envs<br/>for train and val"]
    BuildEvolving["build_informal_math_evolving_envs<br/>for train and val"]
    Error2["Raise ValueError"]
    
    CreateTrainingMgr["InformalMathTrainingEnvironmentManager"]
    CreateEvolvingMgr["InformalMathEvolvingEnvironmentManager"]
    
    Return["Return envs, val_envs"]
    
    Start --> ValidateN
    ValidateN -->|"No"| Error1
    ValidateN -->|"Yes"| CalcGroupN
    CalcGroupN --> ExtractRes
    ExtractRes --> CheckEnvName
    
    CheckEnvName --> Training
    CheckEnvName --> Evolving
    CheckEnvName --> Unknown
    
    Training --> BuildTraining
    Evolving --> BuildEvolving
    Unknown --> Error2
    
    BuildTraining --> CreateTrainingMgr
    BuildEvolving --> CreateEvolvingMgr
    
    CreateTrainingMgr --> Return
    CreateEvolvingMgr --> Return
```

### Implementation Details

**Validation:**
- Checks if `config.env.rollout.n` is an integer at [alphaapollo/core/environments/env_manager.py:417-418]()
- Calculates `group_n` with fallback to 1 at [alphaapollo/core/environments/env_manager.py:419]()

**Training Environment Creation:**
- Condition: `"informal_math_training"` in env_name at [alphaapollo/core/environments/env_manager.py:425]()
- Imports from `.informal_math_training` module at [alphaapollo/core/environments/env_manager.py:426-428]()
- Creates training envs with `train_batch_size` and `group_n` at [alphaapollo/core/environments/env_manager.py:429]()
- Creates validation envs with `val_batch_size` and `group_n=1` at [alphaapollo/core/environments/env_manager.py:430]()
- Uses `informal_math_training_projection` function at [alphaapollo/core/environments/env_manager.py:432]()

**Evolving Environment Creation:**
- Condition: `"informal_math_evolving"` in env_name at [alphaapollo/core/environments/env_manager.py:440]()
- Imports from `.informal_math_evolving` module at [alphaapollo/core/environments/env_manager.py:441-443]()
- Creates training envs with `train_batch_size` and `group_n` at [alphaapollo/core/environments/env_manager.py:444]()
- Creates validation envs with `val_batch_size` and `group_n=1` at [alphaapollo/core/environments/env_manager.py:445]()
- Uses `informal_math_evolving_projection` function at [alphaapollo/core/environments/env_manager.py:447]()

**Sources:** [alphaapollo/core/environments/env_manager.py:412-454]()

## Key Data Structures

### Observation Dictionary Format

All manager `reset` and `step` methods return observations in this format:

| Key | Type | Description |
|-----|------|-------------|
| `text` | List[str] or None | Formatted text observations with prompts and history |
| `image` | np.ndarray or None | Image observations (unused for text environments) |
| `anchor` | List[str] or None | Raw observations without formatting |

### Info Dictionary Fields

The `infos` list contains dictionaries with these common fields:

| Field | Type | Description | Added By |
|-------|------|-------------|----------|
| `is_action_valid` | np.ndarray | Whether action was valid | All managers |
| `won` | float | Success indicator (0 or 1) | Environment |
| `forced_done` | bool | Episode terminated by manager | Evolving manager |
| `done_reason` | str | Reason for forced termination | Evolving manager |
| `already_done` | bool | Environment was already done | Evolving manager |
| `data_source` | str | Source dataset name | Environment |
| `tool_infos` | Dict | Tool execution metadata | Environment |

### Memory Entry Format

Memory systems store entries with these fields:

**For score/ndimensional memory:**

```python
{
    "text_obs": List[str],      # Observations
    "action": List[str],         # Actions (sanitized in evolving)
    "meta_info": {
        "score": np.ndarray      # Rewards/scores
    }
}
```

**For simple memory:**

```python
{
    "text_obs": List[str],      # Observations
    "action": List[str],         # Actions (sanitized in evolving)
}
```

**Sources:** [alphaapollo/core/environments/env_manager.py:158-170](), [alphaapollo/core/environments/env_manager.py:316-328]()

## Utility Functions

### to_numpy

```python
def to_numpy(data) -> np.ndarray
```

Converts various data types to numpy arrays.

**Supported Types:**

| Input Type | Conversion |
|------------|------------|
| `torch.Tensor` | `.detach().cpu().numpy()` |
| `np.ndarray` | No conversion |
| `int, float, bool, Tuple, List` | `np.array(data)` |
| Other | Raises `ValueError` |

**Sources:** [alphaapollo/core/environments/base.py:25-34]()

### parse_gamefile / set_gamefile

Helper functions for managing gamefile metadata in infos:

```python
def parse_gamefile(infos: List[Dict]) -> List[str | None]
def set_gamefile(infos: List[Dict], gamefile: List[str | None]) -> List[Dict]
```

Extract and set `extra.gamefile` field from/to info dictionaries.

**Sources:** [alphaapollo/core/environments/env_manager.py:35-50]()

## Usage Examples

### Creating Environment Managers

```python
from omegaconf import OmegaConf
from alphaapollo.core.environments.env_manager import make_envs

# Load configuration
config = OmegaConf.load("config.yaml")

# Create training and validation environment managers
train_envs, val_envs = make_envs(config)
```

### Basic Episode Execution

```python
# Reset environments
kwargs = [{"question": "Solve x^2 = 4"}]
observations, infos = train_envs.reset(kwargs)

# Execute actions
text_actions = ["Let me use python to solve this."]
next_obs, rewards, dones, infos = train_envs.step(text_actions)

# Build text observations for next step
text_obs_list = train_envs.build_text_obs(next_obs["anchor"])

# Close when done
train_envs.close()
```

### Verifier Mode in Evolving Environment

```python
# Reset in verifier mode
kwargs = [{
    "question": "Verify: x = 2 solves x^2 = 4",
    "previous_solutions": "x = -2"
}]
observations, infos = evolving_envs.reset(
    kwargs, 
    verifier=True, 
    use_previous_solutions=True
)

# Step with verifier flag
text_actions = ["I will verify the solution."]
next_obs, rewards, dones, infos = evolving_envs.step(
    text_actions,
    verifier=True,
    use_previous_solutions=True,
    previous_solutions="x = -2"
)
```

## Summary

The Environment Manager API provides a clean abstraction for managing RL environments in AlphaApollo:

- **EnvironmentManagerBase** defines the interface with `reset`, `step`, `build_text_obs`, and `success_evaluator`
- **InformalMathTrainingEnvironmentManager** implements training scenarios with configurable memory and tools
- **InformalMathEvolvingEnvironmentManager** extends training with verifier mode, forced termination, and action sanitization
- **make_envs** factory function selects the appropriate manager based on configuration

All managers handle observation construction, action projection, memory management, and success evaluation, enabling workflows to focus on high-level training logic.

**Sources:** [alphaapollo/core/environments/base.py:1-176](), [alphaapollo/core/environments/env_manager.py:1-454]()

---