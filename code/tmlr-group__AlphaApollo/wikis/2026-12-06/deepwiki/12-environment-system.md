# Environment System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/__init__.py](alphaapollo/core/environments/__init__.py)
- [alphaapollo/core/environments/base.py](alphaapollo/core/environments/base.py)
- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)

</details>



## Purpose and Scope

The Environment System provides the execution runtime for agent-environment interaction across all AlphaApollo workflows. It manages vectorized environments, coordinates tool execution, maintains interaction history through memory systems, and computes rewards for reinforcement learning scenarios.

This document covers the environment management infrastructure located in `alphaapollo/core/environments/`. For details on specific tool implementations, see [Tools and Memory Systems](#6). For workflow-specific usage patterns, see [Workflows](#3).

**Sources:** [alphaapollo/core/environments/__init__.py:1-18](), [alphaapollo/core/environments/base.py:1-176](), [alphaapollo/core/environments/env_manager.py:1-455]()

## Architecture Overview

The Environment System follows a layered architecture with clear separation of concerns:

```mermaid
graph TB
    subgraph "Factory Layer"
        make_envs["make_envs(config)"]
    end
    
    subgraph "Manager Layer"
        EnvironmentManagerBase["EnvironmentManagerBase<br/>(base.py)"]
        InformalMathTrainingEnvironmentManager["InformalMathTrainingEnvironmentManager<br/>(env_manager.py:281-408)"]
        InformalMathEvolvingEnvironmentManager["InformalMathEvolvingEnvironmentManager<br/>(env_manager.py:53-279)"]
    end
    
    subgraph "Memory Systems"
        EvolvingMemory["EvolvingMemory<br/>(sort by score)"]
        NDimensionalMemory["NDimensionalMemory<br/>(complexity × performance)"]
        SimpleMemory["SimpleMemory<br/>(FIFO)"]
    end
    
    subgraph "Vectorized Environments"
        TrainingEnvs["InformalMathTrainingMultiProcessEnv<br/>(vectorized)"]
        EvolvingEnvs["InformalMathEvolvingMultiProcessEnv<br/>(vectorized)"]
    end
    
    subgraph "Single Environments"
        TrainingSingle["InformalMathTrainingEnv"]
        EvolvingSingle["InformalMathEvolvingEnv"]
    end
    
    subgraph "Projection Functions"
        TrainingProj["informal_math_training_projection"]
        EvolvingProj["informal_math_evolving_projection"]
    end
    
    make_envs -->|"config.env.env_name"| InformalMathTrainingEnvironmentManager
    make_envs -->|"config.env.env_name"| InformalMathEvolvingEnvironmentManager
    
    EnvironmentManagerBase <|-- InformalMathTrainingEnvironmentManager
    EnvironmentManagerBase <|-- InformalMathEvolvingEnvironmentManager
    
    InformalMathTrainingEnvironmentManager -->|"manages"| TrainingEnvs
    InformalMathEvolvingEnvironmentManager -->|"manages"| EvolvingEnvs
    
    TrainingEnvs -->|"contains multiple"| TrainingSingle
    EvolvingEnvs -->|"contains multiple"| EvolvingSingle
    
    InformalMathTrainingEnvironmentManager -->|"uses"| TrainingProj
    InformalMathEvolvingEnvironmentManager -->|"uses"| EvolvingProj
    
    InformalMathTrainingEnvironmentManager -->|"config.env.informal_math.memory_type"| EvolvingMemory
    InformalMathTrainingEnvironmentManager -->|"config.env.informal_math.memory_type"| NDimensionalMemory
    InformalMathTrainingEnvironmentManager -->|"config.env.informal_math.memory_type"| SimpleMemory
    
    InformalMathEvolvingEnvironmentManager -->|"config.env.informal_math_evolving.memory_type"| EvolvingMemory
    InformalMathEvolvingEnvironmentManager -->|"config.env.informal_math_evolving.memory_type"| NDimensionalMemory
    InformalMathEvolvingEnvironmentManager -->|"config.env.informal_math_evolving.memory_type"| SimpleMemory
```

**Sources:** [alphaapollo/core/environments/base.py:36-176](), [alphaapollo/core/environments/env_manager.py:53-455]()

## Base Abstraction: EnvironmentManagerBase

The `EnvironmentManagerBase` class defines the core interface for all environment managers. It wraps vectorized environments and provides uniform methods for interaction.

### Core Interface

| Method | Purpose | Key Parameters | Returns |
|--------|---------|----------------|---------|
| `__init__` | Initialize with vectorized env, projection function, config | `envs`, `projection_f`, `config` | None |
| `reset` | Reset all environments to initial state | `kwargs` (per-env initialization data) | `Dict[str, Any]` (observations), `List[Dict]` (infos) |
| `step` | Execute actions and transition state | `text_actions: List[str]` | `observations`, `rewards`, `dones`, `infos` |
| `build_text_obs` | Construct text observations with context | Implementation-specific | `List[str]` |
| `success_evaluator` | Compute success metrics from episode data | `total_infos`, `total_batch_list` | `Dict[str, np.ndarray]` |
| `close` | Release environment resources | None | None |

**Sources:** [alphaapollo/core/environments/base.py:36-176]()

### Observation Structure

The `reset` and `step` methods return observations as dictionaries with three keys:

```python
{
    'text': None or List[str],      # Textual observation (usually None in base)
    'image': np.ndarray or Tensor,  # Image observation (primary in base)
    'anchor': Any                    # Raw observation without history
}
```

For text-based environments like informal math, the `'text'` field is populated by concrete implementations through `build_text_obs()`, while `'image'` remains `None`.

**Sources:** [alphaapollo/core/environments/base.py:50-99]()

### Success Evaluation

The `success_evaluator` method processes episode trajectories to compute metrics. The default implementation searches for the last step with `active_masks=True` and extracts the `'won'` field from infos:

**Sources:** [alphaapollo/core/environments/base.py:116-145]()

## Factory Pattern: make_envs

The `make_envs` factory function instantiates appropriate environment managers based on configuration:

```mermaid
graph LR
    config["config.env.env_name"]
    make_envs["make_envs(config)<br/>(env_manager.py:412)"]
    
    check_training{"contains<br/>'informal_math_training'?"}
    check_evolving{"contains<br/>'informal_math_evolving'?"}
    
    build_train["build_informal_math_training_envs<br/>(seed, env_num, group_n, env_config)"]
    build_evolve["build_informal_math_evolving_envs<br/>(seed, env_num, group_n, env_config)"]
    
    train_mgr["InformalMathTrainingEnvironmentManager"]
    evolve_mgr["InformalMathEvolvingEnvironmentManager"]
    
    train_proj["informal_math_training_projection"]
    evolve_proj["informal_math_evolving_projection"]
    
    result["Return:<br/>(envs, val_envs)"]
    
    config --> make_envs
    make_envs --> check_training
    check_training -->|"Yes"| build_train
    check_training -->|"No"| check_evolving
    check_evolving -->|"Yes"| build_evolve
    
    build_train --> train_mgr
    build_evolve --> evolve_mgr
    
    train_proj --> train_mgr
    evolve_proj --> evolve_mgr
    
    train_mgr --> result
    evolve_mgr --> result
```

### Implementation Details

The factory creates both training and validation environments with different seeds and batch sizes:

- Training environments: `config.data.train_batch_size` instances, seed `config.env.seed`, parallelism `config.env.rollout.n`
- Validation environments: `config.data.val_batch_size` instances, seed `config.env.seed + 1000`, parallelism `1`

**Sources:** [alphaapollo/core/environments/env_manager.py:412-454]()

## Concrete Implementations

### InformalMathTrainingEnvironmentManager

The training environment manager supports supervised fine-tuning and reinforcement learning workflows for informal mathematics problems.

#### Initialization

Memory type is selected based on `config.env.informal_math.memory_type`:

| Memory Type | Class | Behavior |
|-------------|-------|----------|
| `"score"` | `EvolvingMemory` | Sorts by score (descending) |
| `"ndimensional"` | `NDimensionalMemory` | 2D indexing by complexity and performance |
| `"simple"` | `SimpleMemory` | FIFO queue, no sorting |

**Sources:** [alphaapollo/core/environments/env_manager.py:281-297]()

#### Step Method

The step method:
1. Projects text actions using `projection_f(text_actions)`
2. Executes actions via `self.envs.step(actions, text_actions)`
3. Stores observations and actions in memory (with scores if using `EvolvingMemory` or `NDimensionalMemory`)
4. Builds new text observations via `build_text_obs()`
5. Converts rewards and dones to numpy arrays via `to_numpy()`

**Sources:** [alphaapollo/core/environments/env_manager.py:313-342]()

#### Observation Building

The `build_text_obs` method constructs prompts using templates from `alphaapollo/core/environments/prompts.py`. Behavior varies based on initialization state:

**Initial Observation (init=True):**
```python
template = get_policy_training_prompt(use_history=False, max_steps=..., tool_config=...)
obs_i = template.format(question=self.tasks[i])
```

**Subsequent Observations (init=False):**
```python
memory_ctx, _ = self.memory.fetch(history_length, obs_key="text_obs", action_key="action")
template = get_policy_training_prompt(use_history=True, max_steps=..., tool_config=...)
obs_i = template.format(question=self.tasks[i], memory_context=memory_ctx[i], step_count=len(self.memory[i]))
```

Tool configuration enables/disables Python code execution and RAG retrieval:
- `enable_python_code`: Controlled by `config.env.informal_math.enable_python_code`
- `enable_local_rag`: Controlled by `config.env.informal_math.enable_local_rag`

**Sources:** [alphaapollo/core/environments/env_manager.py:344-388]()

### InformalMathEvolvingEnvironmentManager

The evolving environment manager supports self-evolution workflows with separate policy and verifier agents.

#### Initialization

Similar memory selection as training manager, but uses `config.env.informal_math_evolving.memory_type`:

**Sources:** [alphaapollo/core/environments/env_manager.py:53-69]()

#### Reset Method

The reset method supports verifier mode and previous solution injection:

```python
def reset(self, kwargs, verifier: bool = False, use_previous_solutions: bool = False)
```

- `verifier=True`: Uses verifier prompts instead of policy prompts
- `use_previous_solutions=True`: Includes previous solution context in prompts
- Tasks are extracted from `kwargs[i].get("question", "")`

**Sources:** [alphaapollo/core/environments/env_manager.py:80-99]()

#### Action Sanitization

The evolving manager implements strict action validation to prevent memory corruption:

| Invalid Action Type | Detection | Sanitized Value | Force Done |
|---------------------|-----------|-----------------|------------|
| Empty action | `not projected_str.strip()` | `"[EMPTY_ACTION]"` | Yes, `valids[idx]=0` |
| Report response | Contains `<report>` and `</report>` tags | `"[REPORT_REDACTED]"` | Yes |
| Unspecified | Action is `None` or empty string | `"[UNSPECIFIED_ACTION]"` | No |

The `_sanitize_action_for_memory` static method ensures memory never stores empty or malformed actions:

**Sources:** [alphaapollo/core/environments/env_manager.py:72-78](), [alphaapollo/core/environments/env_manager.py:110-156]()

#### Step Method with Forced Termination

The step method supports additional control flow:

```python
def step(
    self,
    text_actions: List[str],
    store_full_action: bool = False,  # Store raw vs projected action
    verifier: bool = False,            # Use verifier prompts
    use_previous_solutions: bool = False,
    previous_solutions: str = "",
    env_dones: List[bool] | None = None,  # Pre-existing done flags
)
```

**Forced termination logic:**
1. Empty actions → `force_done[idx]=True`, `valids[idx]=0`, `done_reasons[idx]="empty_action"`
2. Report tags → `force_done[idx]=True`, `done_reasons[idx]="report"`
3. Pre-existing dones → Keep `dones[i]=True`, set `infos[i]["already_done"]=True`

**Sources:** [alphaapollo/core/environments/env_manager.py:101-184]()

#### Observation Building for Verifier Mode

The `build_text_obs` method supports dual-agent operation:

**Policy Agent (verifier=False):**
```python
# Initial
template = get_policy_prompt(enable_python_code, use_history=False, use_previous_solutions, enable_local_rag)
obs_i = template.format(question=self.tasks[i], previous_solutions=previous_solutions)

# Subsequent
template = get_policy_prompt(enable_python_code, use_history=True, use_previous_solutions, enable_local_rag)
obs_i = template.format(question=..., memory_context=..., step_count=..., previous_solutions=...)
```

**Verifier Agent (verifier=True):**
```python
# Initial (stores policy solution for later steps)
template = get_verifier_prompt(enable_python_code, use_history=False)
obs_i = template.format(question=self.tasks[i], policy_solution=text_obs[i])
self.policy_solutions[i] = text_obs[i]  # Store for subsequent steps

# Subsequent
template = get_verifier_prompt(enable_python_code, use_history=True)
obs_i = template.format(question=..., policy_solution=self.policy_solutions[i], memory_context=..., step_count=...)
```

Tool flags are controlled by:
- `config.env.informal_math_evolving.enable_python_code`
- `config.env.informal_math_evolving.enable_local_rag`

**Sources:** [alphaapollo/core/environments/env_manager.py:186-258]()

## Lifecycle and Data Flow

The following diagram illustrates the complete execution flow from reset to termination:

```mermaid
sequenceDiagram
    participant Workflow
    participant EnvManager["EnvironmentManager<br/>(InformalMath*EnvironmentManager)"]
    participant Memory["Memory System<br/>(EvolvingMemory/NDimensionalMemory/SimpleMemory)"]
    participant VectorizedEnv["Vectorized Environment<br/>(InformalMath*MultiProcessEnv)"]
    participant ProjectionF["projection_f<br/>(informal_math_*_projection)"]
    participant PromptBuilder["build_text_obs"]
    
    Workflow->>EnvManager: "reset(kwargs)"
    EnvManager->>VectorizedEnv: "reset(kwargs=kwargs)"
    VectorizedEnv-->>EnvManager: "obs, infos"
    EnvManager->>Memory: "reset(batch_size=len(obs))"
    EnvManager->>PromptBuilder: "build_text_obs(obs, init=True)"
    PromptBuilder-->>EnvManager: "List[str] (initial prompts)"
    EnvManager-->>Workflow: "observations={'text': prompts, 'image': None, 'anchor': obs}, infos"
    
    loop "Multi-turn interaction (until done)"
        Workflow->>EnvManager: "step(text_actions)"
        EnvManager->>ProjectionF: "projection_f(text_actions)"
        ProjectionF-->>EnvManager: "actions, valids"
        
        alt "Evolving Environment: Validate Actions"
            EnvManager->>EnvManager: "_sanitize_action_for_memory<br/>Check for empty/report"
            Note over EnvManager: "force_done[idx]=True<br/>if invalid"
        end
        
        EnvManager->>VectorizedEnv: "step(actions, text_actions)"
        VectorizedEnv-->>EnvManager: "next_obs, rewards, dones, infos"
        
        alt "Pre-existing dones (evolving only)"
            EnvManager->>EnvManager: "Keep dones[i]=True<br/>Set rewards[i]=0<br/>infos[i]['already_done']=True"
        end
        
        EnvManager->>Memory: "store({<br/>  'text_obs': next_obs,<br/>  'action': actions,<br/>  'meta_info': {'score': rewards}<br/>})"
        
        EnvManager->>Memory: "fetch(history_length,<br/>  obs_key='text_obs',<br/>  action_key='action')"
        Memory-->>EnvManager: "memory_ctx, _"
        
        EnvManager->>PromptBuilder: "build_text_obs(next_obs,<br/>  init=False,<br/>  verifier=...)"
        Note over PromptBuilder: "Format prompt with:<br/>- question<br/>- memory_context<br/>- step_count"
        PromptBuilder-->>EnvManager: "List[str] (prompts with history)"
        
        EnvManager->>EnvManager: "to_numpy(rewards), to_numpy(dones)"
        EnvManager-->>Workflow: "observations={'text': prompts, ...}, rewards, dones, infos"
    end
    
    Workflow->>EnvManager: "success_evaluator(total_infos, total_batch_list)"
    EnvManager->>EnvManager: "_process_batch for each batch"
    Note over EnvManager: "Find last step with active_masks<br/>Extract info['won']<br/>Compute data_source-specific success"
    EnvManager-->>Workflow: "{'success_rate': np.ndarray, <br/> '<data_source>_success_rate': np.ndarray}"
    
    Workflow->>EnvManager: "close()"
    EnvManager->>VectorizedEnv: "close()"
```

**Sources:** [alphaapollo/core/environments/base.py:50-145](), [alphaapollo/core/environments/env_manager.py:299-342](), [alphaapollo/core/environments/env_manager.py:101-184]()

## Configuration-Driven Behavior

Environment managers use configuration objects to control behavior dynamically:

### Training Environment Configuration

| Configuration Path | Type | Purpose | Default |
|--------------------|------|---------|---------|
| `config.env.informal_math.memory_type` | `str` | Memory implementation selection | Required |
| `config.env.informal_math.enable_python_code` | `bool` | Enable Python code execution tool | `False` |
| `config.env.informal_math.enable_local_rag` | `bool` | Enable local RAG retrieval tool | `False` |
| `config.env.informal_math.execution_mode` | `str` | Execution mode (agentic, etc.) | `"agentic"` |
| `config.env.history_length` | `int` | Number of past steps to include in memory context | `0` |
| `config.env.max_steps` | `int` | Maximum steps per episode | Required |
| `config.env.seed` | `int` | Random seed for environment initialization | Required |
| `config.env.rollout.n` | `int` | Parallelism factor (group_n) | Required |
| `config.data.train_batch_size` | `int` | Number of training environment instances | Required |
| `config.data.val_batch_size` | `int` | Number of validation environment instances | Required |

**Sources:** [alphaapollo/core/environments/env_manager.py:281-388]()

### Evolving Environment Configuration

| Configuration Path | Type | Purpose | Default |
|--------------------|------|---------|---------|
| `config.env.informal_math_evolving.memory_type` | `str` | Memory implementation selection | Required |
| `config.env.informal_math_evolving.enable_python_code` | `bool` | Enable Python code execution tool | `False` |
| `config.env.informal_math_evolving.enable_local_rag` | `bool` | Enable local RAG retrieval tool | `False` |
| `config.env.history_length` | `int` | Number of past steps to include in memory context | `0` |

**Sources:** [alphaapollo/core/environments/env_manager.py:53-258]()

## Utility Functions

### to_numpy

Converts various data types to numpy arrays for consistent output format:

```python
def to_numpy(data):
    if isinstance(data, torch.Tensor):
        data = data.detach().cpu().numpy()
    elif isinstance(data, np.ndarray):
        pass
    elif isinstance(data, (int, float, bool, Tuple, List)):
        data = np.array(data)
    else:
        raise ValueError(f"Unsupported type: {type(data)})")
    return data
```

Used to normalize rewards and dones in the `step` method.

**Sources:** [alphaapollo/core/environments/base.py:25-34]()

### Gamefile Parsing

Helper functions for managing game file metadata in infos:

- `parse_gamefile(infos)`: Extracts `'extra.gamefile'` from each info dict
- `set_gamefile(infos, gamefile)`: Sets `'extra.gamefile'` in each info dict

**Sources:** [alphaapollo/core/environments/env_manager.py:35-50]()

## Success Evaluation with Data Source Tracking

Both environment managers override `_process_batch` to track success rates per data source:

```python
def _process_batch(self, batch_idx, total_batch_list, total_infos, success):
    for i in reversed(range(len(total_batch_list[batch_idx]))):
        batch_item = total_batch_list[batch_idx][i]
        if batch_item['active_masks']:
            info = total_infos[batch_idx][i]
            won_value = float(info['won'])
            success['success_rate'].append(won_value)
            
            # Extract data source from info or tool_infos
            data_source = info.get("data_source")
            if data_source is None:
                tool_infos = info.get("tool_infos")
                if isinstance(tool_infos, dict):
                    data_source = tool_infos.get("data_source", "unknown")
                else:
                    data_source = "unknown"
            success[f"{data_source}_success_rate"].append(won_value)
            return  # Exit after finding first active mask
```

This enables tracking performance across different problem sources (e.g., MATH, GSM8K, etc.).

**Sources:** [alphaapollo/core/environments/env_manager.py:261-279](), [alphaapollo/core/environments/env_manager.py:391-408]()

## Integration with Workflows

Environment managers are instantiated by workflows through the `make_envs` factory:

```python
from alphaapollo.core.environments import make_envs

# In workflow initialization
envs, val_envs = make_envs(config)

# Reset with dataset examples
kwargs = [{"question": q, "ground_truth": gt} for q, gt in zip(questions, ground_truths)]
observations, infos = envs.reset(kwargs)

# Multi-turn interaction
for step in range(max_steps):
    text_actions = model.generate(observations['text'])
    observations, rewards, dones, infos = envs.step(text_actions)
    if dones.all():
        break

# Evaluate success
success_metrics = envs.success_evaluator(total_infos=..., total_batch_list=...)
```

The factory pattern allows workflows to remain agnostic to specific environment implementations.

**Sources:** [alphaapollo/core/environments/__init__.py:1-18](), [alphaapollo/core/environments/env_manager.py:412-454]()

---