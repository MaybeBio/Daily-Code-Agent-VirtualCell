# Environment Factory

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/__init__.py](alphaapollo/core/environments/__init__.py)
- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)

</details>



The Environment Factory is responsible for instantiating and configuring environment managers based on runtime configuration. The factory function `make_envs` serves as the central entry point for creating both training and validation environments, selecting the appropriate implementation based on the environment name specified in configuration.

For details about the environment managers themselves and their interfaces, see [Environment Manager Base](#5.1). For implementation details of specific environments, see [Informal Math Training Environment](#5.3) and [Informal Math Evolving Environment](#5.4).

## Purpose and Scope

The `make_envs` factory function abstracts the complexity of environment creation by:

- Parsing configuration to determine which environment type to instantiate
- Creating both training and validation environment instances with appropriate batch sizes
- Configuring multi-process execution settings
- Wrapping low-level environments with the appropriate manager class
- Associating projection functions that parse agent actions

This factory pattern ensures that different workflows (test, sft, rl, evo) can request environments without knowing the implementation details of how they are constructed.

Sources: [alphaapollo/core/environments/env_manager.py:412-454]()

## Factory Function Structure

```mermaid
graph TD
    subgraph "Input"
        CONFIG["config object"]
        ENV_NAME["config.env.env_name"]
        TRAIN_BS["config.data.train_batch_size"]
        VAL_BS["config.data.val_batch_size"]
        GROUP_N["config.env.rollout.n"]
        SEED["config.env.seed"]
    end
    
    subgraph "make_envs Factory"
        PARSE["Parse config parameters"]
        DECISION{"Environment name check"}
        VALIDATE["Validate group_n is int"]
    end
    
    subgraph "Training Path"
        IMPORT_TRAIN["Import build_informal_math_training_envs<br/>Import informal_math_training_projection"]
        BUILD_TRAIN["Call builder:<br/>seed, env_num=train_batch_size,<br/>group_n, is_train=True"]
        BUILD_VAL_TRAIN["Call builder:<br/>seed+1000, env_num=val_batch_size,<br/>group_n=1, is_train=False"]
        WRAP_TRAIN["Wrap in InformalMathTrainingEnvironmentManager"]
    end
    
    subgraph "Evolving Path"
        IMPORT_EVO["Import build_informal_math_evolving_envs<br/>Import informal_math_evolving_projection"]
        BUILD_EVO["Call builder:<br/>seed, env_num=train_batch_size,<br/>group_n, is_train=True"]
        BUILD_VAL_EVO["Call builder:<br/>seed+1000, env_num=val_batch_size,<br/>group_n=1, is_train=False"]
        WRAP_EVO["Wrap in InformalMathEvolvingEnvironmentManager"]
    end
    
    subgraph "Output"
        ENVS["envs: EnvironmentManager"]
        VAL_ENVS["val_envs: EnvironmentManager"]
        ERROR["ValueError: Environment not supported"]
    end
    
    CONFIG --> PARSE
    ENV_NAME --> PARSE
    TRAIN_BS --> PARSE
    VAL_BS --> PARSE
    GROUP_N --> VALIDATE
    SEED --> PARSE
    
    VALIDATE --> DECISION
    PARSE --> DECISION
    
    DECISION -->|"contains 'informal_math_training'"| IMPORT_TRAIN
    DECISION -->|"contains 'informal_math_evolving'"| IMPORT_EVO
    DECISION -->|"no match"| ERROR
    
    IMPORT_TRAIN --> BUILD_TRAIN
    IMPORT_TRAIN --> BUILD_VAL_TRAIN
    BUILD_TRAIN --> WRAP_TRAIN
    BUILD_VAL_TRAIN --> WRAP_TRAIN
    WRAP_TRAIN --> ENVS
    WRAP_TRAIN --> VAL_ENVS
    
    IMPORT_EVO --> BUILD_EVO
    IMPORT_EVO --> BUILD_VAL_EVO
    BUILD_EVO --> WRAP_EVO
    BUILD_VAL_EVO --> WRAP_EVO
    WRAP_EVO --> ENVS
    WRAP_EVO --> VAL_ENVS
```

**Factory Decision Flow**: The `make_envs` function extracts configuration parameters and routes to the appropriate environment builder based on string matching against `config.env.env_name`. Both training and validation environments are created with different seeds and batch sizes.

Sources: [alphaapollo/core/environments/env_manager.py:412-454]()

## Configuration Parameters

The factory function extracts and validates several configuration parameters before creating environments:

| Parameter | Config Path | Type | Description | Validation |
|-----------|-------------|------|-------------|------------|
| `group_n` | `config.env.rollout.n` | `int` | Number of worker groups for parallel execution; defaults to 1 if ≤ 0 | Must be integer, raises `ValueError` otherwise |
| `resources_per_worker` | `config.env.resources_per_worker` | Container | Resource allocation per worker process | Converted to container via `OmegaConf.to_container` |
| `train_batch_size` | `config.data.train_batch_size` | `int` | Number of training environments to create | Used as `env_num` for training builders |
| `val_batch_size` | `config.data.val_batch_size` | `int` | Number of validation environments to create | Used as `env_num` for validation builders |
| `seed` | `config.env.seed` | `int` | Random seed for training environments | Validation uses `seed + 1000` |
| `env_name` | `config.env.env_name` | `str` | Environment type identifier | Determines which builder to invoke |

Sources: [alphaapollo/core/environments/env_manager.py:416-420]()

## Environment Type Selection

The factory uses string matching on the lowercased environment name to determine which environment implementation to instantiate:

```mermaid
graph LR
    subgraph "String Matching Logic"
        INPUT["config.env.env_name.lower()"]
        
        MATCH_TRAIN{"Contains<br/>'informal_math_training'?"}
        MATCH_EVO{"Contains<br/>'informal_math_evolving'?"}
        
        TRAIN_IMPL["Training Implementation"]
        EVO_IMPL["Evolving Implementation"]
        ERROR_IMPL["ValueError:<br/>Environment not supported"]
    end
    
    subgraph "Training Components"
        TRAIN_BUILDER["build_informal_math_training_envs"]
        TRAIN_PROJ["informal_math_training_projection"]
        TRAIN_MGR["InformalMathTrainingEnvironmentManager"]
    end
    
    subgraph "Evolving Components"
        EVO_BUILDER["build_informal_math_evolving_envs"]
        EVO_PROJ["informal_math_evolving_projection"]
        EVO_MGR["InformalMathEvolvingEnvironmentManager"]
    end
    
    INPUT --> MATCH_TRAIN
    MATCH_TRAIN -->|"Yes"| TRAIN_IMPL
    MATCH_TRAIN -->|"No"| MATCH_EVO
    MATCH_EVO -->|"Yes"| EVO_IMPL
    MATCH_EVO -->|"No"| ERROR_IMPL
    
    TRAIN_IMPL --> TRAIN_BUILDER
    TRAIN_IMPL --> TRAIN_PROJ
    TRAIN_IMPL --> TRAIN_MGR
    
    EVO_IMPL --> EVO_BUILDER
    EVO_IMPL --> EVO_PROJ
    EVO_IMPL --> EVO_MGR
```

**Environment Selection Logic**: The factory performs case-insensitive substring matching on the environment name. The first match wins; if no matches are found, a `ValueError` is raised.

Sources: [alphaapollo/core/environments/env_manager.py:425-453]()

## Training Environment Creation Path

When the environment name contains `"informal_math_training"`, the factory executes the following sequence:

1. **Dynamic Import**: Imports `build_informal_math_training_envs` and `informal_math_training_projection` from `.informal_math_training` module
2. **Training Environment Build**: Calls `build_informal_math_training_envs(seed=config.env.seed, env_num=config.data.train_batch_size, group_n=group_n, is_train=True, env_config=config.env)`
3. **Validation Environment Build**: Calls `build_informal_math_training_envs(seed=config.env.seed + 1000, env_num=config.data.val_batch_size, group_n=1, is_train=False, env_config=config.env)`
4. **Projection Function Creation**: Creates a partial function from `informal_math_training_projection`
5. **Manager Wrapping**: Wraps both environments in `InformalMathTrainingEnvironmentManager` instances
6. **Return**: Returns tuple of `(envs, val_envs)`

Key differences between training and validation:
- Validation uses seed offset by +1000
- Validation always uses `group_n=1` (no parallelism)
- Validation sets `is_train=False`

Sources: [alphaapollo/core/environments/env_manager.py:425-435]()

## Evolving Environment Creation Path

When the environment name contains `"informal_math_evolving"`, the factory follows a parallel structure:

1. **Dynamic Import**: Imports `build_informal_math_evolving_envs` and `informal_math_evolving_projection` from `.informal_math_evolving` module
2. **Training Environment Build**: Calls `build_informal_math_evolving_envs(seed=config.env.seed, env_num=config.data.train_batch_size, group_n=group_n, is_train=True, env_config=config.env)`
3. **Validation Environment Build**: Calls `build_informal_math_evolving_envs(seed=config.env.seed + 1000, env_num=config.data.val_batch_size, group_n=1, is_train=False, env_config=config.env)`
4. **Projection Function Creation**: Creates a partial function from `informal_math_evolving_projection`
5. **Manager Wrapping**: Wraps both environments in `InformalMathEvolvingEnvironmentManager` instances
6. **Return**: Returns tuple of `(envs, val_envs)`

The same seed offset and parallelism differences apply as in the training path.

Sources: [alphaapollo/core/environments/env_manager.py:440-450]()

## Component Dependencies

```mermaid
graph TB
    subgraph "Factory Layer"
        MAKE_ENVS["make_envs(config)"]
    end
    
    subgraph "Import Layer"
        TRAIN_MOD[".informal_math_training module"]
        EVO_MOD[".informal_math_evolving module"]
    end
    
    subgraph "Builder Functions"
        TRAIN_BUILDER["build_informal_math_training_envs"]
        EVO_BUILDER["build_informal_math_evolving_envs"]
    end
    
    subgraph "Projection Functions"
        TRAIN_PROJ["informal_math_training_projection"]
        EVO_PROJ["informal_math_evolving_projection"]
    end
    
    subgraph "Manager Classes"
        TRAIN_MGR["InformalMathTrainingEnvironmentManager"]
        EVO_MGR["InformalMathEvolvingEnvironmentManager"]
        BASE_MGR["EnvironmentManagerBase"]
    end
    
    subgraph "Low-Level Environments"
        TRAIN_MP_ENV["InformalMathTrainingMultiProcessEnv"]
        EVO_MP_ENV["InformalMathEvolvingMultiProcessEnv"]
    end
    
    MAKE_ENVS -->|"dynamic import"| TRAIN_MOD
    MAKE_ENVS -->|"dynamic import"| EVO_MOD
    
    TRAIN_MOD --> TRAIN_BUILDER
    TRAIN_MOD --> TRAIN_PROJ
    EVO_MOD --> EVO_BUILDER
    EVO_MOD --> EVO_PROJ
    
    TRAIN_BUILDER -->|"returns"| TRAIN_MP_ENV
    EVO_BUILDER -->|"returns"| EVO_MP_ENV
    
    MAKE_ENVS -->|"instantiates"| TRAIN_MGR
    MAKE_ENVS -->|"instantiates"| EVO_MGR
    
    TRAIN_MGR -->|"inherits from"| BASE_MGR
    EVO_MGR -->|"inherits from"| BASE_MGR
    
    TRAIN_MGR -->|"wraps"| TRAIN_MP_ENV
    EVO_MGR -->|"wraps"| EVO_MP_ENV
    
    TRAIN_MGR -->|"uses"| TRAIN_PROJ
    EVO_MGR -->|"uses"| EVO_PROJ
```

**Component Dependency Graph**: The factory orchestrates multiple layers of abstraction. Builder functions create low-level multi-process environments, which are wrapped by manager instances that inherit from `EnvironmentManagerBase`. Projection functions are injected into managers to parse agent actions.

Sources: [alphaapollo/core/environments/env_manager.py:425-450]()

## Return Values

The `make_envs` function returns a tuple of two environment managers:

```python
(envs, val_envs) = make_envs(config)
```

| Return Value | Type | Purpose | Configuration |
|--------------|------|---------|---------------|
| `envs` | `InformalMathTrainingEnvironmentManager` or `InformalMathEvolvingEnvironmentManager` | Training environment manager | Uses `train_batch_size` environments, `group_n` workers, `seed`, `is_train=True` |
| `val_envs` | Same as `envs` | Validation environment manager | Uses `val_batch_size` environments, always 1 worker group, `seed + 1000`, `is_train=False` |

Both managers conform to the `EnvironmentManagerBase` interface, providing methods like `reset()`, `step()`, `build_text_obs()`, and `_process_batch()`.

Sources: [alphaapollo/core/environments/env_manager.py:412-454]()

## Manager Construction

The factory constructs each manager instance by passing three arguments:

```mermaid
graph LR
    subgraph "Constructor Arguments"
        ENVS_ARG["_envs<br/>(MultiProcessEnv instance)"]
        PROJ_ARG["projection_f<br/>(partial function)"]
        CONFIG_ARG["config<br/>(OmegaConf object)"]
    end
    
    subgraph "Manager Constructor"
        CONSTRUCT["InformalMath[Training|Evolving]EnvironmentManager<br/>(__init__)"]
    end
    
    subgraph "Manager Initialization"
        MEMORY_INIT["Initialize memory system<br/>(EvolvingMemory, NDimensionalMemory, or SimpleMemory)"]
        SUPER_INIT["Call super().__init__<br/>(EnvironmentManagerBase)"]
    end
    
    ENVS_ARG --> CONSTRUCT
    PROJ_ARG --> CONSTRUCT
    CONFIG_ARG --> CONSTRUCT
    
    CONSTRUCT --> MEMORY_INIT
    MEMORY_INIT --> SUPER_INIT
```

**Manager Instantiation Flow**: The factory passes the multi-process environment, projection function, and config to the manager constructor. The manager initializes its memory system based on config, then calls the base class constructor.

Sources: [alphaapollo/core/environments/env_manager.py:429-434](), [alphaapollo/core/environments/env_manager.py:444-449](), [alphaapollo/core/environments/env_manager.py:57-69](), [alphaapollo/core/environments/env_manager.py:285-297]()

## Memory Type Configuration

Both manager types initialize their memory systems during construction based on configuration:

**Training Environment Memory Selection**:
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
else:
    raise ValueError(f"Invalid memory type: {config.env.informal_math.memory_type}")
```

**Evolving Environment Memory Selection**:
```python
if config.env.informal_math_evolving.memory_type == "score":
    self.memory = EvolvingMemory(sort_key="score", descending=True)
elif config.env.informal_math_evolving.memory_type == "ndimensional":
    self.memory = NDimensionalMemory(
        dimensions=["complexity", "performance"],
        performance_key="score", complexity_key="action"
    )
elif config.env.informal_math_evolving.memory_type == "simple":
    self.memory = SimpleMemory()
else:
    raise ValueError(f"Invalid memory type: {config.env.informal_math_evolving.memory_type}")
```

The memory type is configured via `config.env.informal_math.memory_type` or `config.env.informal_math_evolving.memory_type` respectively.

Sources: [alphaapollo/core/environments/env_manager.py:58-68](), [alphaapollo/core/environments/env_manager.py:286-296]()

## Public API Export

The factory function is exported through the package's public API:

```python
# alphaapollo/core/environments/__init__.py
from alphaapollo.core.environments.env_manager import EnvironmentManagerBase, make_envs
```

This makes `make_envs` available as:
- `alphaapollo.core.environments.make_envs`
- `from alphaapollo.core.environments import make_envs`

The base class `EnvironmentManagerBase` is also exported alongside the factory, allowing users to understand the interface that all created managers conform to.

Sources: [alphaapollo/core/environments/__init__.py:18]()

## Error Handling

The factory implements validation and error handling at multiple stages:

### Invalid Group Count

```python
if not isinstance(config.env.rollout.n, int):
    raise ValueError("config.env.rollout.n should be an integer")
```

Raised when `config.env.rollout.n` is not an integer type (e.g., string, float, None).

### Unsupported Environment

```python
else:
    raise ValueError(f"Environment {config.env.env_name} not supported")
```

Raised when `config.env.env_name` does not match any known environment type patterns.

### Memory Type Errors

Raised during manager construction if the configured memory type is not one of: `"score"`, `"ndimensional"`, or `"simple"`.

Sources: [alphaapollo/core/environments/env_manager.py:417-418](), [alphaapollo/core/environments/env_manager.py:452-453](), [alphaapollo/core/environments/env_manager.py:68](), [alphaapollo/core/environments/env_manager.py:296]()

## Usage Example

Typical usage within a workflow:

```python
from alphaapollo.core.environments import make_envs
from omegaconf import OmegaConf

# Load configuration
config = OmegaConf.load("config.yaml")

# Create environments
envs, val_envs = make_envs(config)

# Use training environments
obs, infos = envs.reset(kwargs=train_data)
next_obs, rewards, dones, infos = envs.step(actions)

# Use validation environments
val_obs, val_infos = val_envs.reset(kwargs=val_data)
```

The factory abstracts environment creation complexity, allowing workflows to focus on training logic rather than environment instantiation details.

Sources: [alphaapollo/core/environments/env_manager.py:412-454]()

---