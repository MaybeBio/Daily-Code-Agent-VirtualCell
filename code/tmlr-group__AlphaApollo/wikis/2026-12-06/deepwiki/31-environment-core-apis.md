# Environment Core APIs

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/informal_math_evolving/base_text_env.py](alphaapollo/core/environments/informal_math_evolving/base_text_env.py)
- [alphaapollo/core/environments/informal_math_evolving/core.py](alphaapollo/core/environments/informal_math_evolving/core.py)
- [alphaapollo/core/environments/informal_math_training/base_text_env.py](alphaapollo/core/environments/informal_math_training/base_text_env.py)
- [alphaapollo/core/environments/informal_math_training/core.py](alphaapollo/core/environments/informal_math_training/core.py)

</details>



## Purpose and Scope

This page documents the core environment interface APIs that define the contract for all reinforcement learning environments in AlphaApollo. These APIs include the generic `Env[ObsType, ActType]` interface, the text-specialized `BaseTextEnv` class, and their associated output types and lifecycle methods.

For information about concrete environment implementations (training and evolving), see [Informal Math Training Environment](#5.3) and [Informal Math Evolving Environment](#5.4). For higher-level environment management, see [Environment Manager Base](#5.1).

---

## Core Environment Interface

The `Env[ObsType, ActType]` generic class serves as the foundation for all environments in AlphaApollo. It defines a minimal contract with three primary methods: `init`, `step`, and `close`.

### Generic Type Parameters

The `Env` class is parameterized by two type variables:

| Type Variable | Purpose | Example |
|---------------|---------|---------|
| `ObsType` | Type of observations returned by the environment | `str`, `List[Dict[str, str]]`, custom types |
| `ActType` | Type of actions accepted by the environment | `str`, `int`, custom action types |

Sources: [alphaapollo/core/environments/informal_math_training/core.py:1-98](), [alphaapollo/core/environments/informal_math_evolving/core.py:1-98]()

### Class Hierarchy and Type Specialization

```mermaid
classDiagram
    class Env~ObsType,ActType~ {
        <<interface>>
        +step(action: ActType) EnvStepOutput
        +init(*kwargs) Tuple[ObsType, Dict]
        +close() void
        +__enter__() Env
        +__exit__(*args) bool
    }
    
    class BaseTextEnv {
        +turns: int
        +max_turns: int
        +tool_groups: List
        +tool_to_toolgroup: Dict
        +init_tool_groups(tool_groups: List) void
        +_execute_tool(tool_group_name: str, tool_name: str, tool_input: Any) str
        +step(action: str) BaseTextEnvStepOutput
        +init(prompt: ConversationType) Tuple[ConversationType, Dict]
        +close() void
    }
    
    class InformalMathTrainingEnv {
        +step(action: str) BaseTextEnvStepOutput
        +init(prompt: ConversationType) Tuple[ConversationType, Dict]
    }
    
    class InformalMathEvolvingEnv {
        +step(action: str) BaseTextEnvStepOutput
        +init(prompt: ConversationType) Tuple[ConversationType, Dict]
    }
    
    Env~ObsType,ActType~ <|-- BaseTextEnv : "specializes to Env[str, str]"
    BaseTextEnv <|-- InformalMathTrainingEnv : implements
    BaseTextEnv <|-- InformalMathEvolvingEnv : implements
    
    note for Env~ObsType,ActType~ "Generic interface for all environments.<br/>ObsType and ActType are customizable."
    note for BaseTextEnv "Text-in/text-out specialization.<br/>Both ObsType and ActType are str.<br/>Adds tool execution capabilities."
```

Sources: [alphaapollo/core/environments/informal_math_training/core.py:19-98](), [alphaapollo/core/environments/informal_math_training/base_text_env.py:17-88]()

---

## Step Output Types

### EnvStepOutput

The generic `EnvStepOutput` TypedDict defines the structure returned by the `step` method of the base `Env` interface.

| Field | Type | Description |
|-------|------|-------------|
| `observations` | `ObsType` | The resulting observation after executing the action |
| `reward` | `SupportsFloat` | Numerical reward for the action taken |
| `done` | `bool` | Whether the episode has terminated |
| `metadata` | `Optional[Dict[str, Any]]` | Auxiliary diagnostic information |

Sources: [alphaapollo/core/environments/informal_math_training/core.py:12-16]()

### BaseTextEnvStepOutput

The `BaseTextEnvStepOutput` TypedDict extends the generic output for text-based environments:

| Field | Type | Description |
|-------|------|-------------|
| `observations` | `List[Dict[str, str]]` | OpenAI API message format (list of message dicts) |
| `reward` | `float` | Numerical reward (float, not generic SupportsFloat) |
| `done` | `bool` | Episode termination flag |
| `metadata` | `Dict[str, Any]` | Metadata dictionary (not Optional) |
| `postprocessed_action` | `Optional[str]` | Action after parsing/validation (e.g., extracted tool calls) |

The key distinction is that `observations` are structured as OpenAI API messages (`[{"role": "user", "content": "..."}]`) and there is an additional `postprocessed_action` field for action parsing results.

Sources: [alphaapollo/core/environments/informal_math_training/base_text_env.py:9-14]()

---

## Environment Lifecycle

All environments follow a three-phase lifecycle: initialization, stepping, and cleanup.

### Lifecycle Flow Diagram

```mermaid
sequenceDiagram
    participant Client
    participant Env
    participant ToolGroups
    participant External as "External Resources"
    
    Client->>Env: "__enter__()" or direct instantiation
    activate Env
    
    Client->>Env: "init(*kwargs)"
    Env->>Env: "Initialize state"
    Env-->>Client: "(observation: ObsType, metadata: Dict)"
    
    loop "Multi-turn episode (while not done)"
        Client->>Env: "step(action: ActType)"
        
        alt "Action requires tool execution"
            Env->>ToolGroups: "_execute_tool(group, tool, input)"
            ToolGroups->>External: "Execute tool logic"
            External-->>ToolGroups: "Tool result"
            ToolGroups-->>Env: "Tool output: str"
        end
        
        Env->>Env: "Update state, compute reward"
        Env-->>Client: "EnvStepOutput{obs, reward, done, metadata}"
    end
    
    Client->>Env: "close()" or "__exit__()"
    Env->>External: "Clean up resources"
    deactivate Env
```

Sources: [alphaapollo/core/environments/informal_math_training/core.py:35-79](), [alphaapollo/core/environments/informal_math_training/base_text_env.py:64-87]()

### Method Specifications

#### init(*kwargs) → Tuple[ObsType, Dict[str, Any]]

Initializes the environment to its initial state. Must be called before the first `step` call.

**Returns:**
- `observation` (ObsType): Initial observation of the environment state
- `info` (Dict[str, Any]): Auxiliary information (metrics, debug info, etc.)

For `BaseTextEnv`, the signature is specialized to:
```python
def init(prompt: ConversationType) -> Tuple[ConversationType, Dict[str, Any]]
```
where `ConversationType = List[Dict[str, str]]` (OpenAI message format).

Sources: [alphaapollo/core/environments/informal_math_training/core.py:60-69](), [alphaapollo/core/environments/informal_math_training/base_text_env.py:77-81]()

#### step(action: ActType) → EnvStepOutput

Parses and executes one step of action in the environment.

**Arguments:**
- `action` (ActType): Action to execute (e.g., LLM-generated text response)

**Returns:**
- `EnvStepOutput` with fields:
  - `observation`: New observation after executing the action
  - `reward`: Reward obtained from the action
  - `done`: Whether the episode has terminated
  - `info`/`metadata`: Diagnostic information

**Important:** Calling `step` after `done=True` returns undefined results.

Sources: [alphaapollo/core/environments/informal_math_training/core.py:35-58](), [alphaapollo/core/environments/informal_math_training/base_text_env.py:64-75]()

#### close()

Performs cleanup after the environment is no longer needed. Critical for releasing external resources like rendering windows, database connections, or HTTP connections.

**Behavior:**
- Calling `close` on an already closed environment has no effect and does not raise an error
- Automatically called when using the environment as a context manager (`with` statement)

Sources: [alphaapollo/core/environments/informal_math_training/core.py:71-78](), [alphaapollo/core/environments/informal_math_training/base_text_env.py:83-87]()

---

## BaseTextEnv: Text-In/Text-Out Specialization

The `BaseTextEnv` class specializes `Env[str, str]` for text-based interactions, adding support for tool calling and multi-turn trajectories.

### Core Attributes

| Attribute | Type | Purpose |
|-----------|------|---------|
| `turns` | `int` | Current turn count in the episode |
| `max_turns` | `int` | Maximum number of turns allowed |
| `tool_groups` | `List` | List of registered `ToolGroup` instances |
| `tool_to_toolgroup` | `Dict` | Mapping from tool name to its parent `ToolGroup` |

Sources: [alphaapollo/core/environments/informal_math_training/base_text_env.py:29-38]()

### Tool Integration Architecture

```mermaid
graph TB
    subgraph "BaseTextEnv"
        INIT["init_tool_groups(tool_groups: List)"]
        MAPPING["tool_to_toolgroup: Dict[str, ToolGroup]"]
        EXECUTE["_execute_tool(group_name, tool_name, tool_input)"]
    end
    
    subgraph "ToolGroup Instances"
        TG1["InformalMathToolGroup"]
        TOOLS["Tools: python_code,<br/>local_rag,<br/>informalmath_verify"]
    end
    
    subgraph "Step Execution Flow"
        ACTION["action: str<br/>(LLM output)"]
        PARSE["Parse action for<br/>tool calls"]
        TOOL_CALL["Tool call detected"]
        EXEC_RESULT["tool output: str"]
        OBS["Build observation<br/>with tool result"]
    end
    
    INIT -->|"populates"| MAPPING
    INIT -->|"registers"| TG1
    TG1 --> TOOLS
    
    ACTION --> PARSE
    PARSE --> TOOL_CALL
    TOOL_CALL -->|"lookup ToolGroup"| MAPPING
    MAPPING --> EXECUTE
    EXECUTE -->|"delegates to"| TG1
    TG1 --> EXEC_RESULT
    EXEC_RESULT --> OBS
    
    note1["BaseTextEnv._execute_tool<br/>finds the right ToolGroup<br/>and executes the named tool"]
```

Sources: [alphaapollo/core/environments/informal_math_training/base_text_env.py:40-62]()

### Tool Execution Method

#### init_tool_groups(tool_groups: List = [])

Registers tool groups with the environment and builds a mapping from tool names to their parent groups.

**Process:**
1. Stores the list of `ToolGroup` instances in `self.tool_groups`
2. Iterates through each tool group
3. Calls `tool_group.get_tool_to_group_mapping()` to obtain tool name → group mappings
4. Aggregates all mappings into `self.tool_to_toolgroup`

Sources: [alphaapollo/core/environments/informal_math_training/base_text_env.py:40-48]()

#### _execute_tool(tool_group_name: str, tool_name: str, tool_input: Any) → str

Executes a tool by finding its parent `ToolGroup` and delegating execution.

**Arguments:**
- `tool_group_name`: Name of the `ToolGroup` containing the tool
- `tool_name`: Name of the specific tool to execute
- `tool_input`: Input for the tool (dict, tuple, or list)

**Returns:**
- `str`: The tool's output as a string

**Behavior:**
- If `tool_input` is a dict, passes it as a single argument
- Otherwise, unpacks `tool_input` (must be tuple or list) using `*tool_input`
- Raises `ValueError` if the specified `ToolGroup` is not found

Sources: [alphaapollo/core/environments/informal_math_training/base_text_env.py:50-62]()

---

## Context Manager Support

Both `Env` and `BaseTextEnv` support the context manager protocol, enabling clean resource management:

```python
with env_instance as env:
    obs, info = env.init(prompt)
    while not done:
        output = env.step(action)
        done = output['done']
# env.close() is automatically called
```

### Context Manager Implementation

| Method | Purpose |
|--------|---------|
| `__enter__()` | Returns `self` to enable `with` statement binding |
| `__exit__(*args)` | Calls `close()` and propagates exceptions (returns `False`) |

Sources: [alphaapollo/core/environments/informal_math_training/core.py:89-97]()

---

## Type Definitions and Aliases

### Message and Conversation Types

For text-based environments, the following type aliases are defined:

```python
MessageType = Dict[str, str]
ConversationType = List[MessageType]
```

These represent the OpenAI API message format:
- **MessageType**: A single message with keys like `"role"` and `"content"`
- **ConversationType**: A conversation history (list of messages)

Example structure:
```python
[
    {"role": "system", "content": "You are a helpful assistant."},
    {"role": "user", "content": "Solve this problem..."},
    {"role": "assistant", "content": "Let me think..."}
]
```

Sources: [alphaapollo/core/environments/informal_math_training/base_text_env.py:5-6]()

---

## Summary Table: Key API Contracts

| Component | Key Methods | Input Types | Output Types |
|-----------|-------------|-------------|--------------|
| `Env[ObsType, ActType]` | `init`, `step`, `close` | `ActType` for step | `Tuple[ObsType, Dict]` for init, `EnvStepOutput` for step |
| `BaseTextEnv` | Same as `Env`, plus tool methods | `str` (actions), `ConversationType` (init) | `BaseTextEnvStepOutput`, `Tuple[ConversationType, Dict]` |
| Tool Integration | `init_tool_groups`, `_execute_tool` | `List[ToolGroup]`, tool parameters | `str` (tool output) |
| Context Manager | `__enter__`, `__exit__` | None | `Env` instance |

Sources: [alphaapollo/core/environments/informal_math_training/core.py:19-98](), [alphaapollo/core/environments/informal_math_training/base_text_env.py:17-88]()

---