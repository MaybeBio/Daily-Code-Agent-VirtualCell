# Environment Manager Base

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/__init__.py](alphaapollo/core/environments/__init__.py)
- [alphaapollo/core/environments/base.py](alphaapollo/core/environments/base.py)

</details>



## Purpose and Scope

This document describes the `EnvironmentManagerBase` class, which serves as the abstract base class for all environment managers in AlphaApollo. It defines the standard interface for managing vectorized environments, handling text-to-action projection, building observations, and evaluating episode success. Concrete implementations (training and evolving environment managers) inherit from this class and implement domain-specific behavior.

For information about the factory that instantiates environment managers, see [Environment Factory](#5.2). For concrete implementations, see [Informal Math Training Environment](#5.3) and [Informal Math Evolving Environment](#5.4).

## Overview

The `EnvironmentManagerBase` class provides a uniform interface for managing multiple parallel environments in AlphaApollo's workflows. It abstracts the complexity of:

- Resetting and stepping through vectorized environments
- Projecting text actions (from language models) into executable environment actions
- Building structured observations that combine text, image, and anchor data
- Evaluating episode success based on environment feedback
- Managing environment lifecycle (initialization, execution, cleanup)

The base class is defined in [alphaapollo/core/environments/base.py:36-176]() and exported through [alphaapollo/core/environments/__init__.py:18]().

Sources: [alphaapollo/core/environments/base.py:36-176](), [alphaapollo/core/environments/__init__.py:18]()

## Architecture Context

```mermaid
graph TB
    subgraph "Factory Layer"
        FACTORY["make_envs()"]
    end
    
    subgraph "Abstract Base"
        BASE["EnvironmentManagerBase"]
        BASE_INIT["__init__(envs, projection_f, config)"]
        BASE_RESET["reset(kwargs)"]
        BASE_STEP["step(text_actions)"]
        BASE_BUILD["build_text_obs()"]
        BASE_SUCCESS["success_evaluator()"]
        BASE_CLOSE["close()"]
    end
    
    subgraph "Concrete Implementations"
        TRAIN["InformalMathTrainingEnvironmentManager"]
        EVOLVE["InformalMathEvolvingEnvironmentManager"]
    end
    
    subgraph "Wrapped Environments"
        VENV["Vectorized Multi-Process Environments"]
        SINGLE["Individual Environment Instances"]
    end
    
    subgraph "Supporting Components"
        PROJ["projection_f<br/>(text → actions)"]
        CONFIG["Configuration Object"]
    end
    
    FACTORY -->|"instantiates"| TRAIN
    FACTORY -->|"instantiates"| EVOLVE
    
    BASE <|--|"inherits"| TRAIN
    BASE <|--|"inherits"| EVOLVE
    
    BASE --> BASE_INIT
    BASE --> BASE_RESET
    BASE --> BASE_STEP
    BASE --> BASE_BUILD
    BASE --> BASE_SUCCESS
    BASE --> BASE_CLOSE
    
    BASE_INIT -->|"receives"| VENV
    BASE_INIT -->|"receives"| PROJ
    BASE_INIT -->|"receives"| CONFIG
    
    BASE_STEP -->|"uses"| PROJ
    BASE_STEP -->|"calls"| VENV
    
    VENV -->|"contains"| SINGLE
```

Sources: [alphaapollo/core/environments/base.py:36-176]()

## Core Responsibilities

The `EnvironmentManagerBase` class has four primary responsibilities:

| Responsibility | Methods | Description |
|---------------|---------|-------------|
| **Lifecycle Management** | `reset()`, `close()` | Initialize and cleanup vectorized environments |
| **Action Execution** | `step()`, `projection_f` | Project text actions and execute in environments |
| **Observation Building** | `build_text_obs()` | Construct observations for agent consumption |
| **Success Evaluation** | `success_evaluator()`, `_process_batch()` | Determine episode outcomes |

Sources: [alphaapollo/core/environments/base.py:36-176]()

## Class Structure and Initialization

### Constructor Parameters

The `EnvironmentManagerBase` constructor accepts three parameters, as defined in [alphaapollo/core/environments/base.py:37-48]():

```mermaid
graph LR
    INIT["__init__()"]
    
    ENVS["envs<br/>(Vectorized environment)"]
    PROJ["projection_f<br/>(Function: text → actions)"]
    CONF["config<br/>(Configuration object)"]
    
    INIT -->|"stores"| ENVS
    INIT -->|"stores"| PROJ
    INIT -->|"stores"| CONF
    
    ENVS_DESC["Contains multiple<br/>sub-environments"]
    PROJ_DESC["Maps text actions<br/>to environment actions"]
    CONF_DESC["Holds workflow<br/>configuration"]
    
    ENVS -.-> ENVS_DESC
    PROJ -.-> PROJ_DESC
    CONF -.-> CONF_DESC
```

- **`envs`**: A vectorized environment instance that manages multiple parallel sub-environments. Typically an instance like `InformalMathTrainingMultiProcessEnv` or `InformalMathEvolvingMultiProcessEnv`.

- **`projection_f`**: A function that maps text actions (strings produced by language models) to structured environment actions. Also returns validation flags indicating whether actions are well-formed.

- **`config`**: A configuration object containing workflow parameters, environment settings, and other hyperparameters.

Sources: [alphaapollo/core/environments/base.py:37-48]()

## Environment Lifecycle

### Reset Method

The `reset()` method initializes all sub-environments and returns the initial observations, as defined in [alphaapollo/core/environments/base.py:50-63]():

```mermaid
sequenceDiagram
    participant Caller
    participant Manager as "EnvironmentManagerBase"
    participant Envs as "self.envs"
    
    Caller->>Manager: reset(kwargs)
    Manager->>Envs: reset()
    Envs-->>Manager: obs, infos
    Manager->>Manager: Build observation dict
    Manager-->>Caller: next_observations, infos
    
    Note over Manager: next_observations = {<br/>'text': None,<br/>'image': obs,<br/>'anchor': None<br/>}
```

**Parameters:**
- `kwargs` (Dict): Additional keyword arguments for environment reset

**Returns:**
- `next_observations` (Dict): Structured observation with three keys:
  - `'text'` (None or List[str]): Textual observations (typically None in base class)
  - `'image'` (np.ndarray or torch.Tensor): Image/state observations from environment
  - `'anchor'` (None or Any): Anchor observations without history (typically None in base class)
- `infos` (List[Dict]): Additional information from each sub-environment

Sources: [alphaapollo/core/environments/base.py:50-63]()

### Step Method

The `step()` method executes text actions and advances the environment state, as defined in [alphaapollo/core/environments/base.py:65-99]():

```mermaid
sequenceDiagram
    participant Caller
    participant Manager as "EnvironmentManagerBase"
    participant ProjF as "self.projection_f"
    participant Envs as "self.envs"
    participant ToNumpy as "to_numpy()"
    
    Caller->>Manager: step(text_actions)
    Manager->>ProjF: projection_f(text_actions)
    ProjF-->>Manager: actions, valids
    Manager->>Envs: step(actions)
    Envs-->>Manager: next_obs, rewards, dones, infos
    Manager->>Manager: Build next_observations dict
    
    loop For each info
        Manager->>Manager: Add 'is_action_valid' = valids[i]
    end
    
    Manager->>ToNumpy: to_numpy(rewards)
    ToNumpy-->>Manager: rewards (np.ndarray)
    Manager->>ToNumpy: to_numpy(dones)
    ToNumpy-->>Manager: dones (np.ndarray)
    
    Manager-->>Caller: next_observations, rewards, dones, infos
```

**Parameters:**
- `text_actions` (List[str]): Text actions to execute (one per sub-environment)

**Returns:**
- `next_observations` (Dict): Same structure as `reset()` return value
- `rewards` (np.ndarray): Rewards for each sub-environment
- `dones` (np.ndarray): Boolean flags indicating episode termination
- `infos` (List[Dict]): Environment info, enriched with `'is_action_valid'` flag

**Key Implementation Details:**

1. **Action Projection**: Text actions are converted via `self.projection_f`, which returns both projected actions and validation flags
2. **Validation Tracking**: The validation flags are added to `infos` as `'is_action_valid'` for downstream tracking
3. **Type Normalization**: Rewards and dones are converted to numpy arrays via `to_numpy()` for consistency

Sources: [alphaapollo/core/environments/base.py:65-99]()

### Close Method

The `close()` method releases environment resources, as defined in [alphaapollo/core/environments/base.py:110-114]():

```python
def close(self) -> None:
    """Close the environment and release resources."""
    self.envs.close()
```

This delegates to the wrapped vectorized environment's cleanup mechanism.

Sources: [alphaapollo/core/environments/base.py:110-114]()

## Observation Structure

AlphaApollo uses a three-component observation structure to support multi-modal environments:

```mermaid
graph TB
    OBS["Observation Dictionary"]
    
    TEXT["'text' key<br/>(None or List[str])"]
    IMAGE["'image' key<br/>(np.ndarray or torch.Tensor)"]
    ANCHOR["'anchor' key<br/>(None or Any)"]
    
    OBS --> TEXT
    OBS --> IMAGE
    OBS --> ANCHOR
    
    TEXT_DESC["Textual context<br/>Built by build_text_obs()<br/>in concrete classes"]
    IMAGE_DESC["Raw environment state<br/>Directly from env.step()<br/>or env.reset()"]
    ANCHOR_DESC["Clean observation<br/>without history/hints<br/>Used for specific tasks"]
    
    TEXT -.-> TEXT_DESC
    IMAGE -.-> IMAGE_DESC
    ANCHOR -.-> ANCHOR_DESC
```

### Observation Keys

| Key | Type | Purpose | Source |
|-----|------|---------|--------|
| `'text'` | None or List[str] | Agent-facing textual observations with history and context | `build_text_obs()` in subclasses |
| `'image'` | np.ndarray or torch.Tensor | Raw environment state (named 'image' for historical reasons, but represents any state) | Direct from `envs.step()` or `envs.reset()` |
| `'anchor'` | None or Any | Clean observations without history, used for specific evaluation scenarios | Subclass-specific |

In the base class, `'text'` and `'anchor'` are set to `None`, as shown in [alphaapollo/core/environments/base.py:63]() and [alphaapollo/core/environments/base.py:88-90](). Concrete subclasses override `build_text_obs()` to populate the `'text'` field with meaningful content.

Sources: [alphaapollo/core/environments/base.py:50-99]()

## Action Projection

Action projection is the process of converting text actions (produced by language models) into structured actions that environments can execute:

```mermaid
graph LR
    TEXT["Text Action<br/>(String from LLM)"]
    PROJ["projection_f()"]
    ACTION["Environment Action<br/>(Structured format)"]
    VALID["Validation Flag<br/>(Boolean)"]
    
    TEXT -->|"input"| PROJ
    PROJ -->|"returns"| ACTION
    PROJ -->|"returns"| VALID
    
    ACTION -->|"passed to"| ENV["envs.step()"]
    VALID -->|"stored in"| INFO["infos['is_action_valid']"]
```

The `projection_f` function is provided during initialization and serves two purposes:

1. **Transformation**: Parses text actions (e.g., tool calls in XML-like tags) into structured environment actions
2. **Validation**: Returns boolean flags indicating whether each action was well-formed

The validation flags are added to the `infos` dictionary as `'is_action_valid'`, as shown in [alphaapollo/core/environments/base.py:93-94]():

```python
for i, info in enumerate(infos):
    info['is_action_valid'] = to_numpy(valids[i])
```

This allows downstream components to track and potentially penalize malformed actions.

Sources: [alphaapollo/core/environments/base.py:84](), [alphaapollo/core/environments/base.py:93-94]()

## Text Observation Building

The `build_text_obs()` method is an abstract method that concrete subclasses must implement, as defined in [alphaapollo/core/environments/base.py:101-108]():

```python
def build_text_obs(self,) -> List[str]:
    """
    This function builds the text observation for the agent.
    
    Returns:
    - postprocess_text_obs (List[str]): A list of processed text observations.
    """
    pass
```

Concrete implementations (see [Informal Math Training Environment](#5.3) and [Informal Math Evolving Environment](#5.4)) use this method to:

- Fetch historical context from memory systems
- Format questions and previous interactions
- Include tool usage instructions
- Build prompts for the next agent action

Sources: [alphaapollo/core/environments/base.py:101-108]()

## Success Evaluation

### Success Evaluator Method

The `success_evaluator()` method determines whether episodes were successful, as defined in [alphaapollo/core/environments/base.py:116-135]():

```mermaid
graph TB
    EVAL["success_evaluator()"]
    
    INPUT["Input kwargs:<br/>- total_infos<br/>- total_batch_list"]
    PROC["_process_batch()"]
    
    LOOP["For each batch (bs)"]
    CHECK["Check last step<br/>with active_masks=True"]
    EXTRACT["Extract info['won']"]
    STORE["Append to success['success_rate']"]
    
    OUTPUT["Return:<br/>{key: np.array(value)}"]
    
    EVAL --> INPUT
    INPUT --> LOOP
    LOOP --> PROC
    PROC --> CHECK
    CHECK --> EXTRACT
    EXTRACT --> STORE
    STORE --> OUTPUT
```

**Parameters** (via `kwargs`):
- `total_infos`: List of info dictionaries for each batch and timestep
- `total_batch_list`: List of batch data with `'active_masks'` indicating valid steps

**Returns:**
- Dictionary with `'success_rate'` key containing a numpy array of success indicators (1 for success, 0 for failure)

**Default Implementation:**

The base class implementation checks the `'won'` field in the info dictionary of the last active step, as shown in [alphaapollo/core/environments/base.py:137-144]():

```python
def _process_batch(self, batch_idx, total_batch_list, total_infos, success):
    for i in reversed(range(len(total_batch_list[batch_idx]))):
        batch_item = total_batch_list[batch_idx][i]
        if batch_item['active_masks']:
            info = total_infos[batch_idx][i]
            won_value = float(info['won'])
            success['success_rate'].append(won_value)
            return
```

This iterates backward through the episode to find the last active step, then extracts the `'won'` value from the corresponding info dictionary.

Sources: [alphaapollo/core/environments/base.py:116-144]()

## Utility Functions

### Data Type Conversion

The `to_numpy()` utility function converts various data types to numpy arrays, as defined in [alphaapollo/core/environments/base.py:25-34]():

```mermaid
graph LR
    INPUT["Input Data"]
    
    TORCH["torch.Tensor"]
    NUMPY["np.ndarray"]
    PYTHON["int, float, bool,<br/>Tuple, List"]
    OTHER["Other types"]
    
    INPUT --> TORCH
    INPUT --> NUMPY
    INPUT --> PYTHON
    INPUT --> OTHER
    
    TORCH -->|"detach().cpu().numpy()"| OUT["np.ndarray"]
    NUMPY -->|"pass through"| OUT
    PYTHON -->|"np.array()"| OUT
    OTHER -->|"ValueError"| ERROR["Unsupported type"]
```

**Supported Types:**
- `torch.Tensor`: Detached, moved to CPU, converted to numpy
- `np.ndarray`: Passed through unchanged
- `int`, `float`, `bool`, `Tuple`, `List`: Converted via `np.array()`
- Other types: Raises `ValueError`

This function is used throughout the class to ensure consistent numpy array outputs for rewards, dones, and validation flags.

Sources: [alphaapollo/core/environments/base.py:25-34]()

### Image Saving

The `save_image()` method saves image observations to disk for debugging, as defined in [alphaapollo/core/environments/base.py:146-176]():

**Key Features:**
- Saves images to `images/<env_name>/step<N>.png`
- Handles both torch tensors and numpy arrays
- Supports batched images (extracts first image)
- Converts channel-first to channel-last format if needed
- Normalizes values from [0, 1] to [0, 255] if needed
- Converts to uint8 and saves via PIL

Sources: [alphaapollo/core/environments/base.py:146-176]()

## Integration with Concrete Implementations

Concrete environment managers inherit from `EnvironmentManagerBase` and implement:

1. **Custom `reset()` methods**: Override to provide domain-specific initialization
2. **Custom `build_text_obs()` methods**: Populate the `'text'` observation field with formatted prompts
3. **Domain-specific projection functions**: Provide appropriate `projection_f` during initialization
4. **Memory integration**: Access memory systems to include historical context in observations
5. **Tool integration**: Configure and manage tool groups for agent use

```mermaid
graph TB
    BASE["EnvironmentManagerBase<br/>(Abstract)"]
    
    TRAIN["InformalMathTraining<br/>EnvironmentManager"]
    EVOLVE["InformalMathEvolving<br/>EnvironmentManager"]
    
    BASE -->|"implements"| TRAIN
    BASE -->|"implements"| EVOLVE
    
    BASE_M1["reset()"]
    BASE_M2["step()"]
    BASE_M3["build_text_obs()<br/>(abstract)"]
    BASE_M4["success_evaluator()"]
    
    TRAIN_M1["reset()<br/>(override)"]
    TRAIN_M2["build_text_obs()<br/>(implement)"]
    TRAIN_M3["+ training-specific<br/>methods"]
    
    EVOLVE_M1["reset()<br/>(override)"]
    EVOLVE_M2["build_text_obs()<br/>(implement)"]
    EVOLVE_M3["+ evolution-specific<br/>methods"]
    
    BASE --> BASE_M1
    BASE --> BASE_M2
    BASE --> BASE_M3
    BASE --> BASE_M4
    
    TRAIN --> TRAIN_M1
    TRAIN --> TRAIN_M2
    TRAIN --> TRAIN_M3
    
    EVOLVE --> EVOLVE_M1
    EVOLVE --> EVOLVE_M2
    EVOLVE --> EVOLVE_M3
```

For detailed information on concrete implementations, see:
- [Informal Math Training Environment](#5.3) for training scenarios
- [Informal Math Evolving Environment](#5.4) for self-evolution scenarios

Sources: [alphaapollo/core/environments/base.py:36-176](), [alphaapollo/core/environments/__init__.py:18]()

## Summary

The `EnvironmentManagerBase` class provides a standardized interface for managing vectorized environments in AlphaApollo. Its key features include:

| Feature | Purpose |
|---------|---------|
| **Vectorized Environment Management** | Wraps multiple parallel environments with uniform API |
| **Text-to-Action Projection** | Converts LLM text outputs to executable actions with validation |
| **Structured Observations** | Provides text, image, and anchor components for flexible agent input |
| **Success Evaluation** | Determines episode outcomes based on environment feedback |
| **Type Normalization** | Ensures consistent numpy array outputs across different input types |

Concrete implementations extend this base to provide domain-specific behavior for training and self-evolution workflows.

Sources: [alphaapollo/core/environments/base.py:36-176]()

---