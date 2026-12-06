# Informal Math Evolving Environment

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)
- [alphaapollo/core/environments/informal_math_evolving/__init__.py](alphaapollo/core/environments/informal_math_evolving/__init__.py)
- [alphaapollo/core/environments/informal_math_evolving/base_text_env.py](alphaapollo/core/environments/informal_math_evolving/base_text_env.py)
- [alphaapollo/core/environments/informal_math_evolving/core.py](alphaapollo/core/environments/informal_math_evolving/core.py)
- [alphaapollo/core/environments/informal_math_evolving/env.py](alphaapollo/core/environments/informal_math_evolving/env.py)
- [alphaapollo/core/environments/informal_math_evolving/envs.py](alphaapollo/core/environments/informal_math_evolving/envs.py)
- [alphaapollo/core/environments/informal_math_evolving/projection.py](alphaapollo/core/environments/informal_math_evolving/projection.py)

</details>



## Purpose and Scope

This document covers the **Informal Math Evolving Environment** system, which implements self-evolution capabilities for mathematical problem-solving through policy and verifier agents. This environment supports the `evo` workflow where agents iteratively refine solutions based on feedback.

For the training environment used in supervised fine-tuning and reinforcement learning, see [Informal Math Training Environment](#5.3). For the base environment manager interface, see [Environment Manager Base](#5.1). For the factory function that instantiates these environments, see [Environment Factory](#5.2).

## System Architecture

The Informal Math Evolving Environment consists of four architectural layers:

```mermaid
graph TD
    subgraph "Layer 1: Manager"
        MANAGER["InformalMathEvolvingEnvironmentManager<br/>(env_manager.py:53-279)"]
    end
    
    subgraph "Layer 2: Vectorization"
        MULTI["InformalMathEvolvingMultiProcessEnv<br/>(envs.py:28-200)"]
    end
    
    subgraph "Layer 3: Single Environment"
        ENV["InformalMathEvolvingEnv<br/>(env.py:12-267)"]
    end
    
    subgraph "Layer 4: Base Classes"
        BASE_TEXT["BaseTextEnv<br/>(base_text_env.py:17-88)"]
        CORE["Env[ObsType, ActType]<br/>(core.py:19-98)"]
    end
    
    subgraph "Supporting Components"
        PROJ["informal_math_evolving_projection<br/>(projection.py:69-141)"]
        MEM["Memory Systems<br/>EvolvingMemory<br/>NDimensionalMemory<br/>SimpleMemory"]
        TOOLS["InformalMathToolGroup<br/>python_code<br/>informalmath_verify<br/>local_rag"]
    end
    
    MANAGER -->|"manages"| MULTI
    MANAGER -->|"uses"| MEM
    MANAGER -->|"calls"| PROJ
    MULTI -->|"contains batch_size of"| ENV
    ENV -->|"inherits from"| BASE_TEXT
    BASE_TEXT -->|"inherits from"| CORE
    ENV -->|"uses"| TOOLS
```

**Sources:** [alphaapollo/core/environments/env_manager.py:53-279](), [alphaapollo/core/environments/informal_math_evolving/envs.py:28-200](), [alphaapollo/core/environments/informal_math_evolving/env.py:12-267](), [alphaapollo/core/environments/informal_math_evolving/base_text_env.py:17-88]()

## InformalMathEvolvingEnvironmentManager

The `InformalMathEvolvingEnvironmentManager` class implements the manager interface for the evolving environment. It coordinates multi-process environments, manages memory systems, and builds observations with historical context.

### Class Structure

| Component | Type | Description |
|-----------|------|-------------|
| `envs` | `InformalMathEvolvingMultiProcessEnv` | Vectorized multi-process environments |
| `projection_f` | `Callable` | Function to parse LLM actions into structured commands |
| `memory` | `EvolvingMemory` \| `NDimensionalMemory` \| `SimpleMemory` | Episode memory system |
| `config` | `DictConfig` | Configuration object |

**Sources:** [alphaapollo/core/environments/env_manager.py:53-69]()

### Memory Initialization

The manager selects a memory system based on configuration:

```mermaid
graph LR
    CONFIG["config.env.informal_math_evolving.memory_type"]
    
    SCORE["EvolvingMemory<br/>sort_key='score'<br/>descending=True"]
    NDIM["NDimensionalMemory<br/>dimensions=[complexity, performance]"]
    SIMPLE["SimpleMemory<br/>no sorting"]
    
    CONFIG -->|"'score'"| SCORE
    CONFIG -->|"'ndimensional'"| NDIM
    CONFIG -->|"'simple'"| SIMPLE
```

**Sources:** [alphaapollo/core/environments/env_manager.py:58-68]()

### Reset Method

The `reset()` method initializes environments and builds initial observations:

```python
def reset(
    self, 
    kwargs, 
    verifier: bool = False, 
    use_previous_solutions: bool = False
) -> Tuple[Dict[str, Any], List[Dict]]
```

**Parameters:**
- `kwargs`: List of dictionaries containing `question`, `ground_truth`, `gt_traj`, `data_source`, etc.
- `verifier`: If `True`, uses verifier prompts instead of policy prompts
- `use_previous_solutions`: If `True`, includes previous solutions in the prompt

**Returns:**
- `observations`: Dictionary with keys `text`, `image`, `anchor`
- `infos`: List of info dictionaries from individual environments

**Key Operations:**
1. Calls `self.envs.reset(kwargs=kwargs)` to reset vectorized environments
2. Extracts questions from kwargs and stores in `self.tasks`
3. Resets memory with `self.memory.reset(batch_size=len(obs))`
4. Builds text observations via `build_text_obs()` with appropriate prompts

**Sources:** [alphaapollo/core/environments/env_manager.py:80-99]()

### Step Method

The `step()` method processes actions, executes tools, updates memory, and computes rewards:

```mermaid
sequenceDiagram
    participant Manager as "EnvironmentManager"
    participant Projection as "projection_f"
    participant Envs as "MultiProcessEnv"
    participant Memory as "Memory System"
    
    Manager->>Projection: text_actions
    Projection-->>Manager: actions, valids
    
    Manager->>Manager: Check empty actions<br/>Check report tags<br/>Sanitize for memory
    
    Manager->>Envs: step(actions, text_actions)
    Envs-->>Manager: next_obs, rewards, dones, infos
    
    Manager->>Manager: Force termination if needed
    
    Manager->>Memory: store(text_obs, action, score)
    
    Manager->>Manager: build_text_obs(next_obs)
    
    Manager-->>Manager: Return observations,<br/>rewards, dones, infos
```

**Sources:** [alphaapollo/core/environments/env_manager.py:101-184]()

### Action Sanitization

The manager ensures clean memory by sanitizing invalid actions:

```python
@staticmethod
def _sanitize_action_for_memory(action: str, reason: str | None) -> str:
    if reason == "empty_action":
        return "[EMPTY_ACTION]"
    if reason == "report":
        return "[REPORT_REDACTED]"
    return action if action else "[UNSPECIFIED_ACTION]"
```

This prevents empty strings or raw `<report>` blocks from polluting memory.

**Sources:** [alphaapollo/core/environments/env_manager.py:72-78]()

### Observation Building

The `build_text_obs()` method constructs prompts with history:

```mermaid
graph TD
    INPUT["text_obs: List[str]<br/>init: bool<br/>verifier: bool"]
    
    CHECK_INIT{"init == True?"}
    CHECK_VERIFIER{"verifier?"}
    FETCH_MEM["memory.fetch(history_length)"]
    
    VER_INIT["get_verifier_prompt(use_history=False)"]
    POL_INIT["get_policy_prompt(use_history=False)"]
    
    VER_HIS["get_verifier_prompt(use_history=True)"]
    POL_HIS["get_policy_prompt(use_history=True)"]
    
    FORMAT["Format with question,<br/>memory_context,<br/>policy_solution, etc."]
    
    OUTPUT["List[str] prompts"]
    
    INPUT --> CHECK_INIT
    CHECK_INIT -->|"True"| CHECK_VERIFIER
    CHECK_VERIFIER -->|"True"| VER_INIT
    CHECK_VERIFIER -->|"False"| POL_INIT
    
    CHECK_INIT -->|"False"| FETCH_MEM
    FETCH_MEM --> CHECK_VERIFIER
    CHECK_VERIFIER -->|"True"| VER_HIS
    CHECK_VERIFIER -->|"False"| POL_HIS
    
    VER_INIT --> FORMAT
    POL_INIT --> FORMAT
    VER_HIS --> FORMAT
    POL_HIS --> FORMAT
    
    FORMAT --> OUTPUT
```

**Sources:** [alphaapollo/core/environments/env_manager.py:186-258]()

## InformalMathEvolvingEnv (Single Environment)

`InformalMathEvolvingEnv` implements the single-environment logic for tool execution, reward computation, and termination.

### Initialization

The environment initializes tool groups with configuration:

```python
def __init__(self, env_config: DictConfig):
    super().__init__()
    
    tool_config = {
        "enable_python_code": getattr(env_config, "enable_python_code", True),
        "enable_local_rag": getattr(env_config, "enable_local_rag", False),
        "python_code_timeout": getattr(env_config, "python_code_timeout", 30),
        "rag_cfg": getattr(env_config, "rag", None),
    }
    
    self.tool_group = InformalMathToolGroup(
        log_requests=getattr(env_config, "log_requests", False),
        vllm_cfg=getattr(env_config, "vllm", None),
        verifier_cfg=getattr(env_config, "verifier", None),
        tool_config=tool_config,
    )
    self.init_tool_groups([self.tool_group])
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:17-35]()

### Reset Method

The `reset()` method initializes episode state:

| Field | Type | Source |
|-------|------|--------|
| `question` | `str` | `extras["question"]` |
| `ground_truth` | `str` | `extras["ground_truth"]` |
| `max_steps` | `int` | `extras.get("max_steps", 3)` |
| `data_source` | `str` | `extras.get("data_source", "unknown")` |
| `policy_solution` | `str | None` | `extras.get("policy_solution", None)` (verifier only) |
| `chat_history` | `List[Dict]` | `[]` (cleared) |
| `done` | `bool` | `False` |
| `turns` | `int` | `0` |

The ground truth is also set in the tool group for Python verification.

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:37-60]()

### Termination Logic

The `_is_done()` method implements termination rules:

```mermaid
graph TD
    ACTION["Action string"]
    
    MAX_STEPS{"turns >= max_steps?"}
    EMPTY{"action empty?"}
    ANSWER{"Contains <answer>?"}
    REPORT{"Contains <report>?"}
    
    DONE["done=True<br/>Set done_reason"]
    CONTINUE["done=False"]
    
    ACTION --> MAX_STEPS
    MAX_STEPS -->|"Yes"| DONE
    MAX_STEPS -->|"No"| EMPTY
    EMPTY -->|"Yes"| DONE
    EMPTY -->|"No"| ANSWER
    ANSWER -->|"Yes"| DONE
    ANSWER -->|"No"| REPORT
    REPORT -->|"Yes"| DONE
    REPORT -->|"No"| CONTINUE
    
    DONE -.->|"done_reason:<br/>max_steps<br/>empty_action<br/>answer<br/>report"| DONE
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:75-99]()

### Reward Computation

Rewards are computed only at terminal states:

```python
def _get_reward(self, done: bool) -> float:
    if done:
        chat_history_str = "".join([item["text_actions"] for item in self.chat_history])
        solution_str = chat_history_str
        return compute_score(solution_str=solution_str, ground_truth=self.ground_truth)
    else:
        return 0
```

The `compute_score()` function uses Qwen2.5-Math evaluation for answer comparison.

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:62-72]()

### Tool Execution

The environment parses and executes multiple tool types:

```mermaid
graph TD
    ACTION["LLM Action Text"]
    
    PARSE["_parse_action(action)"]
    
    PYTHON{"python_code?"}
    VERIFY{"informalmath_verify?"}
    RAG{"local_rag?"}
    
    EXEC_PYTHON["Execute code in sandbox<br/>Return stdout/stderr"]
    EXEC_VERIFY["Run verifier model<br/>Return feedback"]
    EXEC_RAG["Search local knowledge<br/>Return retrieved docs"]
    
    OBS["Wrap as tool_response<br/>Append to chat_history"]
    
    ACTION --> PARSE
    PARSE --> PYTHON
    PARSE --> VERIFY
    PARSE --> RAG
    
    PYTHON -->|"Yes"| EXEC_PYTHON
    VERIFY -->|"Yes"| EXEC_VERIFY
    RAG -->|"Yes"| EXEC_RAG
    
    EXEC_PYTHON --> OBS
    EXEC_VERIFY --> OBS
    EXEC_RAG --> OBS
```

**Tool Patterns:**
- `<python_code>...</python_code>`: Execute Python code
- `<informalmath_verify>...</informalmath_verify>`: Run verifier
- `<local_rag>...</local_rag>`: Search local knowledge base

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:101-141](), [alphaapollo/core/environments/informal_math_evolving/env.py:176-257]()

### Step Method Flow

```mermaid
sequenceDiagram
    participant Env as "InformalMathEvolvingEnv"
    participant Parser as "_parse_action"
    participant Tools as "InformalMathToolGroup"
    participant Eval as "compute_score"
    
    Env->>Env: Increment turns
    Env->>Env: Append action to chat_history
    Env->>Parser: Parse action for tool calls
    Parser-->>Env: List of (tool_name, tool_input)
    
    Env->>Env: Check termination with _is_done()
    Env->>Eval: If done, compute_score()
    Eval-->>Env: reward
    
    alt Not Done
        loop For each tool call
            Env->>Tools: execute_tool(name, input)
            Tools-->>Env: tool_response
            Env->>Env: Append to chat_history
        end
    end
    
    Env-->>Env: Return BaseTextEnvStepOutput
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:142-266]()

## Multi-Process Vectorization

`InformalMathEvolvingMultiProcessEnv` provides parallel execution across multiple environment instances.

### Configuration

| Parameter | Type | Description |
|-----------|------|-------------|
| `env_num` | `int` | Number of environment groups (logical sharding) |
| `group_n` | `int` | Number of environments per group |
| `batch_size` | `int` | `env_num * group_n` (total environments) |
| `seed` | `int` | Random seed for reproducibility |

**Sources:** [alphaapollo/core/environments/informal_math_evolving/envs.py:35-68]()

### Parallel Execution

The environment uses `ThreadPoolExecutor` and `asyncio` for parallel execution:

```python
max_workers = min(self.batch_size, 256)
self._executor = concurrent.futures.ThreadPoolExecutor(max_workers=max_workers)
self._loop = asyncio.new_event_loop()
```

**Reset Execution:**
```python
tasks = [
    self._loop.run_in_executor(self._executor, self._sync_reset, env, kw)
    for env, kw in zip(self.envs, padded_kwargs)
]
results = self._loop.run_until_complete(asyncio.gather(*tasks))
```

**Step Execution:**
```python
tasks = [
    self._loop.run_in_executor(self._executor, self._sync_step, env, act, text_acts)
    for env, act, text_acts in zip(self.envs, padded_actions, text_actions)
]
results = self._loop.run_until_complete(asyncio.gather(*tasks))
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/envs.py:64-67](), [alphaapollo/core/environments/informal_math_evolving/envs.py:133-137](), [alphaapollo/core/environments/informal_math_evolving/envs.py:158-162]()

### Padding and Masking

When batch size is less than total environments, padding is applied:

```python
pad_n = self.batch_size - len(kwargs)
dummy_kw = {
    "question": "",
    "ground_truth": "",
    "gt_traj": "",
    "max_steps": self.max_steps,
    "data_source": "unknown",
}
padded_kwargs = list(kwargs) + [dummy_kw] * pad_n
valid_mask = [True] * len(kwargs) + [False] * pad_n
```

Results are filtered using the mask before returning:
```python
obs_list = [o for o, keep in zip(obs_list, valid_mask) if keep]
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/envs.py:122-131](), [alphaapollo/core/environments/informal_math_evolving/envs.py:141-142]()

### Step Counter Management

The environment tracks per-instance step counts:

```python
self._step_counts = np.zeros(self.batch_size, dtype=int)

# In step()
for i in range(self.batch_size):
    if not valid_mask[i]:
        continue
    self._step_counts[i] += 1
    if self._step_counts[i] >= self.max_steps and not done_list[i]:
        done_list[i] = True
        cur_r = float(reward_list[i])
        reward_list[i] = cur_r
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/envs.py:70-71](), [alphaapollo/core/environments/informal_math_evolving/envs.py:167-175]()

## Verifier Mode

The evolving environment supports a **verifier mode** where a verifier agent critiques policy solutions.

### Verifier Initialization

When `reset()` is called with `verifier=True`:
1. The initial observation is the **policy solution** (not the question)
2. A different prompt template is used
3. The policy solution is stored for subsequent steps

```python
if verifier:
    template = get_verifier_prompt(enable_python_code, use_history=False)
    obs_i = template.format(
        question=self.tasks[i],
        policy_solution=text_obs[i],
    )
    # Store policy solution
    if not hasattr(self, 'policy_solutions'):
        self.policy_solutions = {}
    self.policy_solutions[i] = text_obs[i]
```

**Sources:** [alphaapollo/core/environments/env_manager.py:215-225]()

### Verifier Tool Usage

In verifier mode, the agent can call `informalmath_verify` tool:

```python
elif tool_name == "informalmath_verify":
    observation = self._execute_tool(
        "InformalMathToolGroup",
        "informalmath_verify",
        {
            "question": self.question,
            "policy_solution": self.policy_solution,
        },
    )
```

This tool runs a verifier model to provide feedback on the policy solution.

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:199-214]()

### Verifier Termination

Verifier episodes terminate when `<report>` tags are detected:

```python
if "<report>" in action and "</report>" in action:
    self.done_reason = "report"
    return True
```

The projection function also prioritizes `<report>` extraction over other tags.

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:95-97](), [alphaapollo/core/environments/informal_math_evolving/projection.py:42-44]()

## Action Projection

The `informal_math_evolving_projection()` function parses LLM text actions into structured commands.

### Extraction Priority

```mermaid
graph TD
    ACTION["Raw LLM Action"]
    
    PREPROCESS["_postprocess_action()<br/>Trim after first closing tag"]
    
    REPORT{"<report>...?"}
    ANSWER{"<answer>...?"}
    TOOLS{"Tool tag?<br/>python_code<br/>informalmath_verify<br/>local_rag"}
    
    EXTRACT_REPORT["Extract <report> block"]
    EXTRACT_ANSWER["Extract <answer> block"]
    EXTRACT_TOOL["Extract first tool block"]
    EMPTY["Return empty string<br/>Set valid=0"]
    
    ACTION --> PREPROCESS
    PREPROCESS --> REPORT
    REPORT -->|"Yes"| EXTRACT_REPORT
    REPORT -->|"No"| ANSWER
    ANSWER -->|"Yes"| EXTRACT_ANSWER
    ANSWER -->|"No"| TOOLS
    TOOLS -->|"Yes"| EXTRACT_TOOL
    TOOLS -->|"No"| EMPTY
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/projection.py:33-66](), [alphaapollo/core/environments/informal_math_evolving/projection.py:102-126]()

### Validity Rules

The function sets `valids[i] = 0` when:
1. Action contains **both** a tool tag and an `<answer>` or `<report>` tag
2. Action contains **multiple** instances of the same tag type

```python
n_tool_calling = sum(len(re_tool_calling_tags[token].findall(original_action)) 
                     for token in TOOL_CALLING_TOKENS)
n_answer = len(re_answer_tag.findall(original_action))
n_report = len(re_report_tag.findall(original_action))

# Both tool calling and answer/report present
if n_tool_calling and (n_answer or n_report):
    valids[i] = 0
    continue
# Multiple identical tags
if n_tool_calling > 1 or n_answer > 1 or n_report > 1:
    valids[i] = 0
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/projection.py:129-139]()

### Supported Tool Tokens

```python
TOOL_CALLING_TOKENS = [
    "python_code",
    "local_rag",
    "rag_search",
    "web_search",
    "informalmath_verify",
]
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/projection.py:25-31]()

## Configuration

The evolving environment is configured through the `env.informal_math_evolving` section:

| Configuration Key | Type | Description |
|-------------------|------|-------------|
| `memory_type` | `str` | Memory system: `"score"`, `"ndimensional"`, or `"simple"` |
| `enable_python_code` | `bool` | Enable Python code execution tool |
| `enable_local_rag` | `bool` | Enable local knowledge retrieval |
| `python_code_timeout` | `int` | Timeout for Python execution (seconds) |
| `log_requests` | `bool` | Log tool requests for debugging |
| `max_steps` | `int` | Maximum steps per episode |

**Example Configuration:**
```yaml
env:
  env_name: "informal_math_evolving"
  informal_math_evolving:
    memory_type: "score"
    enable_python_code: true
    enable_local_rag: false
    python_code_timeout: 30
    log_requests: false
  max_steps: 3
  history_length: 2
```

**Sources:** [alphaapollo/core/environments/env_manager.py:58-68](), [alphaapollo/core/environments/informal_math_evolving/env.py:17-35]()

## Factory Integration

The environment is instantiated via `make_envs()`:

```python
elif "informal_math_evolving" in config.env.env_name.lower():
    from .informal_math_evolving import (
        build_informal_math_evolving_envs,
        informal_math_evolving_projection)
    _envs = build_informal_math_evolving_envs(
        seed=config.env.seed, 
        env_num=config.data.train_batch_size, 
        group_n=group_n, 
        is_train=True, 
        env_config=config.env
    )
    _val_envs = build_informal_math_evolving_envs(
        seed=config.env.seed + 1000, 
        env_num=config.data.val_batch_size, 
        group_n=1, 
        is_train=False, 
        env_config=config.env
    )

    projection_f = partial(informal_math_evolving_projection)
    envs = InformalMathEvolvingEnvironmentManager(_envs, projection_f, config)
    val_envs = InformalMathEvolvingEnvironmentManager(_val_envs, projection_f, config)
    return envs, val_envs
```

**Sources:** [alphaapollo/core/environments/env_manager.py:440-450]()

---