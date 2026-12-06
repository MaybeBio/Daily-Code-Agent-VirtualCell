# Memory Systems

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)

</details>



## Purpose and Scope

This document describes the memory systems used in AlphaApollo to maintain historical context during multi-turn reasoning episodes. Memory systems store observations, actions, and metadata across steps, enabling agents to reference past attempts when generating new actions. This page covers memory type selection, configuration, storage patterns, and retrieval mechanisms.

For information about how memory context is used in observation building, see [Environment Manager Base](#5.1). For details on the environments that use these memory systems, see [Informal Math Training Environment](#5.3) and [Informal Math Evolving Environment](#5.4).

---

## Memory Type Overview

AlphaApollo provides three distinct memory implementations, each with different organizational and retrieval strategies:

| Memory Type | Class Name | Sorting Strategy | Use Case |
|-------------|------------|------------------|----------|
| **Score-based** | `EvolvingMemory` | Sorts entries by score (descending) | Prioritizes high-performing historical attempts |
| **Multi-dimensional** | `NDimensionalMemory` | Sorts by complexity and performance dimensions | Balances solution complexity with performance |
| **Simple FIFO** | `SimpleMemory` | No sorting, maintains insertion order | Sequential historical context without prioritization |

**Memory Type Selection Diagram**

```mermaid
graph TD
    Config["config.env.*.memory_type<br/>(configuration string)"]
    
    Score["memory_type == 'score'"]
    NDim["memory_type == 'ndimensional'"]
    Simple["memory_type == 'simple'"]
    Invalid["Invalid memory_type"]
    
    EvolvingMem["EvolvingMemory<br/>sort_key='score'<br/>descending=True"]
    NDimMem["NDimensionalMemory<br/>dimensions=['complexity', 'performance']<br/>performance_key='score'<br/>complexity_key='action'"]
    SimpleMem["SimpleMemory<br/>No sorting"]
    
    Error["ValueError raised"]
    
    Config --> Score
    Config --> NDim
    Config --> Simple
    Config --> Invalid
    
    Score --> EvolvingMem
    NDim --> NDimMem
    Simple --> SimpleMem
    Invalid --> Error
    
    EvolvingMem --> Assignment["self.memory = instance"]
    NDimMem --> Assignment
    SimpleMem --> Assignment
```

Sources: [alphaapollo/core/environments/env_manager.py:58-68](), [alphaapollo/core/environments/env_manager.py:286-296]()

---

## Memory Configuration and Initialization

Memory types are configured through the environment configuration and instantiated in environment manager constructors.

### Training Environment Configuration

The `InformalMathTrainingEnvironmentManager` initializes memory based on `config.env.informal_math.memory_type`:

```python
# From InformalMathTrainingEnvironmentManager.__init__()
if config.env.informal_math.memory_type == "score":
    self.memory = EvolvingMemory(sort_key="score", descending=True)
elif config.env.informal_math.memory_type == "ndimensional":
    self.memory = NDimensionalMemory(
        dimensions=["complexity", "performance"],
        performance_key="score", 
        complexity_key="action"
    )
elif config.env.informal_math.memory_type == "simple":
    self.memory = SimpleMemory()
else:
    raise ValueError(f"Invalid memory type: {config.env.informal_math.memory_type}")
```

### Evolving Environment Configuration

The `InformalMathEvolvingEnvironmentManager` uses an identical pattern but reads from `config.env.informal_math_evolving.memory_type`:

```python
# From InformalMathEvolvingEnvironmentManager.__init__()
if config.env.informal_math_evolving.memory_type == "score":
    self.memory = EvolvingMemory(sort_key="score", descending=True)
elif config.env.informal_math_evolving.memory_type == "ndimensional":
    self.memory = NDimensionalMemory(
        dimensions=["complexity", "performance"],
        performance_key="score", 
        complexity_key="action"
    )
elif config.env.informal_math_evolving.memory_type == "simple":
    self.memory = SimpleMemory()
```

**Configuration Parameters**

| Parameter | Purpose | Example Values |
|-----------|---------|----------------|
| `memory_type` | Selects memory implementation | `"score"`, `"ndimensional"`, `"simple"` |
| `sort_key` | Key used for EvolvingMemory sorting | `"score"` |
| `descending` | Sort order for EvolvingMemory | `True` (highest first) |
| `dimensions` | Axes for NDimensionalMemory | `["complexity", "performance"]` |
| `performance_key` | Metadata key for performance dimension | `"score"` |
| `complexity_key` | Data key for complexity dimension | `"action"` |

Sources: [alphaapollo/core/environments/env_manager.py:58-68](), [alphaapollo/core/environments/env_manager.py:286-296]()

---

## Memory Lifecycle

Memory systems follow a reset-store-fetch lifecycle synchronized with environment episodes.

**Memory Lifecycle Sequence**

```mermaid
sequenceDiagram
    participant EnvMgr as "EnvironmentManager"
    participant Memory as "Memory System<br/>(Evolving/NDim/Simple)"
    participant Obs as "Observation Builder"
    
    Note over EnvMgr,Memory: Episode Start
    EnvMgr->>Memory: reset(batch_size=N)
    Note over Memory: Initialize N empty<br/>memory buffers
    
    Note over EnvMgr,Memory: Episode Steps (loop)
    EnvMgr->>EnvMgr: Agent produces action
    EnvMgr->>Memory: store(text_obs, action, meta_info)
    Note over Memory: Append to buffer<br/>Apply sorting if configured
    
    EnvMgr->>Memory: fetch(history_length, obs_key, action_key)
    Memory-->>EnvMgr: memory_context, metadata
    EnvMgr->>Obs: build_text_obs(text_obs, memory_context)
    Obs-->>EnvMgr: Next observation with history
    
    Note over EnvMgr,Memory: Episode End
    EnvMgr->>Memory: reset(batch_size=N)
    Note over Memory: Clear all buffers<br/>for next episode
```

### Reset Phase

Memory buffers are initialized at the start of each episode:

```python
# Called in EnvironmentManager.reset()
self.memory.reset(batch_size=len(obs))
```

This creates `batch_size` independent memory buffers, one for each parallel environment instance.

### Store Phase

After each environment step, observations and actions are stored:

```python
# For score-based or ndimensional memory
self.memory.store({
    "text_obs": next_obs,
    "action": actions,
    "meta_info": {
        "score": rewards
    },
})

# For simple memory (no metadata)
self.memory.store({
    "text_obs": next_obs,
    "action": actions,
})
```

### Fetch Phase

When building the next observation, historical context is retrieved:

```python
memory_ctx, _ = self.memory.fetch(
    history_length,
    obs_key="text_obs",
    action_key="action"
)
```

The `history_length` parameter determines how many past steps to include. The returned `memory_ctx` is a list of formatted history strings, one per batch element.

Sources: [alphaapollo/core/environments/env_manager.py:85](), [alphaapollo/core/environments/env_manager.py:159-170](), [alphaapollo/core/environments/env_manager.py:317-328](), [alphaapollo/core/environments/env_manager.py:201-205](), [alphaapollo/core/environments/env_manager.py:357-361]()

---

## Storage Patterns and Data Sanitization

Different storage patterns apply depending on memory type and environment mode.

### Training Environment Storage

The training environment stores full text actions without sanitization:

```python
# InformalMathTrainingEnvironmentManager.step()
actions, valids = self.projection_f(text_actions)
next_obs, rewards, dones, infos = self.envs.step(actions, text_actions)

if self.config.env.informal_math.memory_type == "score" or \
   self.config.env.informal_math.memory_type == "ndimensional":
    self.memory.store({
        "text_obs": next_obs,
        "action": text_actions,  # Full text actions
        "meta_info": {
            "score": rewards
        },
    })
else:
    self.memory.store({
        "text_obs": next_obs,
        "action": text_actions,
    })
```

### Evolving Environment Storage with Sanitization

The evolving environment includes sanitization logic to handle invalid actions:

**Action Sanitization Logic**

```mermaid
graph TD
    TextAction["text_actions<br/>(agent output)"]
    Project["projection_f(text_actions)"]
    Projected["projected_action"]
    
    CheckEmpty{"Is projected<br/>action empty?"}
    CheckReport{"Contains<br/>&lt;report&gt; tags?"}
    
    MarkEmpty["force_done = True<br/>done_reason = 'empty_action'<br/>valids = 0"]
    MarkReport["force_done = True<br/>done_reason = 'report'"]
    Normal["No special handling"]
    
    SanitizeEmpty["Sanitize to<br/>'[EMPTY_ACTION]'"]
    SanitizeReport["Sanitize to<br/>'[REPORT_REDACTED]'"]
    SanitizeNormal["Use original action"]
    
    Store["memory.store(sanitized_action)"]
    
    TextAction --> Project
    Project --> Projected
    Projected --> CheckEmpty
    
    CheckEmpty -->|Yes| MarkEmpty
    CheckEmpty -->|No| CheckReport
    
    CheckReport -->|Yes| MarkReport
    CheckReport -->|No| Normal
    
    MarkEmpty --> SanitizeEmpty
    MarkReport --> SanitizeReport
    Normal --> SanitizeNormal
    
    SanitizeEmpty --> Store
    SanitizeReport --> Store
    SanitizeNormal --> Store
```

The sanitization method prevents empty or invalid actions from polluting memory:

```python
@staticmethod
def _sanitize_action_for_memory(action: str, reason: str | None) -> str:
    """Ensure we never persist empty actions or raw <report> blocks into memory."""
    if reason == "empty_action":
        return "[EMPTY_ACTION]"
    if reason == "report":
        return "[REPORT_REDACTED]"
    return action if action else "[UNSPECIFIED_ACTION]"
```

This sanitization ensures that memory only contains meaningful historical context.

### Storage Variants: Projected vs Full Actions

The evolving environment supports storing either projected actions (parsed tool calls) or full raw actions:

```python
# InformalMathEvolvingEnvironmentManager.step()
self.memory.store({
    "text_obs": next_obs,
    "action": sanitized_full_actions if store_full_action else sanitized_proj_actions,
    "meta_info": {
        "score": rewards
    },
})
```

When `store_full_action=True`, the complete agent output is stored. Otherwise, only the projected (parsed) action is stored.

Sources: [alphaapollo/core/environments/env_manager.py:72-78](), [alphaapollo/core/environments/env_manager.py:110-136](), [alphaapollo/core/environments/env_manager.py:159-170](), [alphaapollo/core/environments/env_manager.py:313-328]()

---

## Memory Integration with Observation Building

Memory systems integrate with observation building to provide historical context in agent prompts.

**Memory-Enhanced Observation Flow**

```mermaid
graph LR
    subgraph "Build Text Obs Call"
        Input["text_obs: List[str]<br/>init: bool<br/>verifier: bool"]
    end
    
    subgraph "History Configuration"
        CheckInit{"init == True?"}
        CheckLength{"history_length > 0?"}
        ConfigLength["config.env.history_length"]
    end
    
    subgraph "Memory Fetch"
        FetchCall["memory.fetch(<br/>history_length,<br/>obs_key='text_obs',<br/>action_key='action')"]
        MemoryCtx["memory_ctx: List[str]<br/>(formatted history)"]
        EmptyCtx["memory_ctx = [''] * batch_size"]
    end
    
    subgraph "Template Population"
        GetTemplate["get_policy_prompt() or<br/>get_verifier_prompt()"]
        Format["template.format(<br/>question=task,<br/>memory_context=memory_ctx[i],<br/>step_count=len(memory[i]))"]
        Output["Final observation with<br/>embedded history"]
    end
    
    Input --> CheckInit
    CheckInit -->|Yes| EmptyCtx
    CheckInit -->|No| CheckLength
    CheckLength --> ConfigLength
    ConfigLength -->|> 0| FetchCall
    ConfigLength -->|== 0| EmptyCtx
    FetchCall --> MemoryCtx
    MemoryCtx --> GetTemplate
    EmptyCtx --> GetTemplate
    GetTemplate --> Format
    Format --> Output
```

### History Length Configuration

The amount of historical context is controlled by `config.env.history_length`:

```python
history_length = 0
if hasattr(self.config, 'env') and hasattr(self.config.env, 'history_length'):
    history_length = self.config.env.history_length
```

- When `history_length = 0`: No historical context is included
- When `history_length > 0`: The most recent `history_length` steps are fetched

### Memory Context Retrieval

For non-initial steps with history enabled:

```python
if not init and history_length > 0:
    memory_ctx, _ = self.memory.fetch(
        history_length,
        obs_key="text_obs",
        action_key="action"
    )
```

The `fetch()` method returns:
- `memory_ctx`: List of formatted history strings (one per batch element)
- Second return value (unused in current code): Additional metadata

### Template Integration

The memory context is injected into prompt templates:

```python
# For policy agent with history
template = get_policy_prompt(enable_python_code, use_history=True, ...)
obs_i = template.format(
    question=self.tasks[i],
    memory_context=memory_entry,  # Retrieved from memory
    step_count=len(self.memory[i]),  # Current step number
    previous_solutions=previous_solutions
)
```

The `step_count` provides agents with awareness of how many reasoning steps have been taken.

Sources: [alphaapollo/core/environments/env_manager.py:195-208](), [alphaapollo/core/environments/env_manager.py:232-256](), [alphaapollo/core/environments/env_manager.py:351-363](), [alphaapollo/core/environments/env_manager.py:378-386]()

---

## Memory System Architecture

**Complete Memory System Integration**

```mermaid
graph TB
    subgraph "Configuration Layer"
        Config["config.env.*.memory_type<br/>config.env.history_length"]
    end
    
    subgraph "Environment Managers"
        TrainMgr["InformalMathTrainingEnvironmentManager<br/>__init__(envs, projection_f, config)"]
        EvolveMgr["InformalMathEvolvingEnvironmentManager<br/>__init__(envs, projection_f, config)"]
    end
    
    subgraph "Memory Instances"
        MemInstance["self.memory<br/>(EvolvingMemory | NDimensionalMemory | SimpleMemory)"]
    end
    
    subgraph "Memory Operations"
        Reset["memory.reset(batch_size)"]
        Store["memory.store({text_obs, action, meta_info})"]
        Fetch["memory.fetch(history_length, obs_key, action_key)"]
        Index["len(memory[i])"]
    end
    
    subgraph "Usage Contexts"
        EnvReset["EnvironmentManager.reset()"]
        EnvStep["EnvironmentManager.step()"]
        BuildObs["EnvironmentManager.build_text_obs()"]
    end
    
    Config --> TrainMgr
    Config --> EvolveMgr
    TrainMgr --> MemInstance
    EvolveMgr --> MemInstance
    
    MemInstance --> Reset
    MemInstance --> Store
    MemInstance --> Fetch
    MemInstance --> Index
    
    EnvReset --> Reset
    EnvStep --> Store
    BuildObs --> Fetch
    BuildObs --> Index
```

### Batch-Level Organization

Memory systems maintain separate buffers for each environment in the batch:

```python
# Reset initializes batch_size independent buffers
self.memory.reset(batch_size=len(obs))

# Fetch returns history for each batch element
memory_ctx, _ = self.memory.fetch(...)  # Returns List[str] of length batch_size

# Indexing accesses individual batch memories
step_count = len(self.memory[i])  # Get step count for batch element i
```

This organization enables parallel execution of multiple reasoning episodes with independent memory contexts.

### Memory Type Selection Strategy

| Memory Type | When to Use | Key Characteristic |
|-------------|-------------|-------------------|
| `EvolvingMemory` | When high-performing attempts should be prioritized in context | Sorts by score, shows best attempts first |
| `NDimensionalMemory` | When balancing multiple factors (complexity, performance) | Multi-axis Pareto frontier selection |
| `SimpleMemory` | When temporal order is most important | FIFO, no reordering |

Sources: [alphaapollo/core/environments/env_manager.py:31](), [alphaapollo/core/environments/env_manager.py:53-69](), [alphaapollo/core/environments/env_manager.py:281-297]()

---

## Memory System Comparison Table

| Feature | EvolvingMemory | NDimensionalMemory | SimpleMemory |
|---------|----------------|-------------------|--------------|
| **Sort Strategy** | Single-key sorting | Multi-dimensional Pareto | No sorting (FIFO) |
| **Metadata Required** | Yes (`score`) | Yes (`score` + complexity metric) | No |
| **Configuration Complexity** | Low | Medium | Minimal |
| **Use Case** | Prioritize best solutions | Balance multiple objectives | Sequential context |
| **History Representation** | Sorted by performance | Non-dominated solutions | Chronological order |
| **Typical `history_length`** | 3-5 (top performers) | 5-10 (diverse set) | 5-10 (recent history) |

Sources: [alphaapollo/core/environments/env_manager.py:58-68](), [alphaapollo/core/environments/env_manager.py:286-296]()

---

## Code Entity Reference

### Key Classes and Methods

| Entity | Type | Purpose | Location |
|--------|------|---------|----------|
| `EvolvingMemory` | Class | Score-sorted memory implementation | `alphaapollo.core.environments.memory` |
| `NDimensionalMemory` | Class | Multi-dimensional Pareto memory | `alphaapollo.core.environments.memory` |
| `SimpleMemory` | Class | FIFO memory implementation | `alphaapollo.core.environments.memory` |
| `memory.reset()` | Method | Initialize batch-level memory buffers | Memory classes |
| `memory.store()` | Method | Store observation, action, and metadata | Memory classes |
| `memory.fetch()` | Method | Retrieve formatted historical context | Memory classes |
| `len(memory[i])` | Operation | Get step count for batch element `i` | Memory classes |
| `_sanitize_action_for_memory()` | Method | Clean invalid actions before storage | [env_manager.py:72-78]() |

### Configuration Keys

| Configuration Key | Type | Valid Values | Default |
|------------------|------|--------------|---------|
| `config.env.informal_math.memory_type` | str | `"score"`, `"ndimensional"`, `"simple"` | Required |
| `config.env.informal_math_evolving.memory_type` | str | `"score"`, `"ndimensional"`, `"simple"` | Required |
| `config.env.history_length` | int | `0` (no history) or positive integer | Context-dependent |

Sources: [alphaapollo/core/environments/env_manager.py:31](), [alphaapollo/core/environments/env_manager.py:58-68](), [alphaapollo/core/environments/env_manager.py:286-296](), [alphaapollo/core/environments/env_manager.py:195-197](), [alphaapollo/core/environments/env_manager.py:351-353]()

---