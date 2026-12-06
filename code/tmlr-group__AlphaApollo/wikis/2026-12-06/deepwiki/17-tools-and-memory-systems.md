# Tools and Memory Systems

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/env_manager.py](alphaapollo/core/environments/env_manager.py)
- [alphaapollo/core/environments/informal_math_evolving/env.py](alphaapollo/core/environments/informal_math_evolving/env.py)
- [alphaapollo/core/environments/informal_math_evolving/projection.py](alphaapollo/core/environments/informal_math_evolving/projection.py)

</details>



## Purpose and Scope

This page documents the tool execution systems and memory management infrastructure that augment agent capabilities in AlphaApollo. The tool systems enable agents to execute Python code, retrieve knowledge via RAG, and verify mathematical solutions. The memory systems maintain conversation history and contextual information across multi-turn reasoning episodes.

For information about how these systems integrate into the environment lifecycle, see [Environment System](#5). For details on how environment managers orchestrate these components, see [Environment Manager Base](#5.1).

## Overview

AlphaApollo implements a separation of concerns between tool execution and memory management. Tools provide external capabilities (code execution, knowledge retrieval, verification) that agents can invoke via structured XML-like tags in their text actions. Memory systems store interaction history and enable context-aware observation building. The projection system parses agent outputs to extract tool calls and validate action correctness.

```mermaid
graph TB
    subgraph "Agent Action Flow"
        AGENT["Agent/LLM<br/>Text Output"]
        PROJECTION["informal_math_evolving_projection<br/>Parse & Validate"]
    end
    
    subgraph "Tool Execution"
        TOOLGROUP["InformalMathToolGroup"]
        PYTHON["python_code<br/>Code Execution"]
        RAG["local_rag<br/>Knowledge Retrieval"]
        VERIFY["informalmath_verify<br/>Solution Verification"]
    end
    
    subgraph "Memory Management"
        MEMTYPE["Memory Type Selection<br/>(from config)"]
        EVOLVING["EvolvingMemory<br/>sorted by score"]
        NDIM["NDimensionalMemory<br/>complexity × performance"]
        SIMPLE["SimpleMemory<br/>FIFO storage"]
    end
    
    subgraph "Environment State"
        HISTORY["chat_history<br/>Conversation Context"]
        OBS["build_text_obs<br/>Observation Builder"]
    end
    
    AGENT --> PROJECTION
    PROJECTION -->|"extract tool calls"| TOOLGROUP
    
    TOOLGROUP --> PYTHON
    TOOLGROUP --> RAG
    TOOLGROUP --> VERIFY
    
    PYTHON -->|"results"| HISTORY
    RAG -->|"results"| HISTORY
    VERIFY -->|"results"| HISTORY
    
    MEMTYPE -->|"config-driven"| EVOLVING
    MEMTYPE -->|"config-driven"| NDIM
    MEMTYPE -->|"config-driven"| SIMPLE
    
    HISTORY -->|"store"| EVOLVING
    HISTORY -->|"store"| NDIM
    HISTORY -->|"store"| SIMPLE
    
    EVOLVING -->|"fetch history"| OBS
    NDIM -->|"fetch history"| OBS
    SIMPLE -->|"fetch history"| OBS
    
    OBS -->|"next observation"| AGENT
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:1-267](), [alphaapollo/core/environments/env_manager.py:1-455](), [alphaapollo/core/environments/informal_math_evolving/projection.py:1-169]()

## Tool Groups

### InformalMathToolGroup Architecture

The `InformalMathToolGroup` class provides three specialized tools for mathematical reasoning tasks. It is initialized in the environment's `__init__` method and registered via the `init_tool_groups` method inherited from `BaseTextEnv`.

```mermaid
graph TB
    subgraph "Initialization"
        ENV["InformalMathEvolvingEnv.__init__"]
        TOOLCONFIG["tool_config dict<br/>enable_python_code<br/>enable_local_rag<br/>python_code_timeout<br/>rag_cfg"]
        ENVCONFIG["env_config: DictConfig"]
    end
    
    subgraph "Tool Group"
        TOOLGROUP["InformalMathToolGroup"]
        REGISTER["init_tool_groups<br/>(from BaseTextEnv)"]
    end
    
    subgraph "Individual Tools"
        PYTHON["python_code<br/>Execute Python code<br/>with timeout"]
        RAG["local_rag<br/>RAG-based retrieval<br/>from knowledge base"]
        VERIFY["informalmath_verify<br/>Verifier-based<br/>solution checking"]
    end
    
    subgraph "Configuration Sources"
        VLLM["vllm_cfg<br/>VLLM server config"]
        VERIFIER["verifier_cfg<br/>Verifier model config"]
        RAGCFG["rag_cfg<br/>RAG system config"]
    end
    
    ENVCONFIG -->|"extract params"| TOOLCONFIG
    ENV --> TOOLCONFIG
    TOOLCONFIG --> TOOLGROUP
    TOOLGROUP --> REGISTER
    
    VLLM -->|"optional"| TOOLGROUP
    VERIFIER -->|"optional"| TOOLGROUP
    RAGCFG -->|"optional"| TOOLCONFIG
    
    TOOLGROUP --> PYTHON
    TOOLGROUP --> RAG
    TOOLGROUP --> VERIFY
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:17-35]()

### Tool Configuration

Tools are configured via a `tool_config` dictionary built from the environment configuration. The configuration determines which tools are enabled and their operational parameters:

| Configuration Key | Type | Purpose | Default |
|------------------|------|---------|---------|
| `enable_python_code` | `bool` | Enable Python code execution tool | `True` |
| `enable_local_rag` | `bool` | Enable local RAG retrieval tool | `False` |
| `python_code_timeout` | `int` | Timeout for Python execution (seconds) | `30` |
| `rag_cfg` | `DictConfig` | RAG system configuration | `None` |

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:20-26]()

### Tool Execution Flow

Tools are executed via the `_execute_tool` method, which wraps the base implementation to format results with `<tool_response>` tags:

```mermaid
sequenceDiagram
    participant ENV as InformalMathEvolvingEnv
    participant PARSE as _parse_action
    participant EXEC as _execute_tool
    participant TOOLGROUP as InformalMathToolGroup
    participant HISTORY as chat_history
    
    ENV->>PARSE: action text
    PARSE-->>ENV: List[(tool_name, tool_input)]
    
    loop For each tool call
        alt python_code
            ENV->>EXEC: ("InformalMathToolGroup", "python_code", {"code": ...})
        else informalmath_verify
            ENV->>EXEC: ("InformalMathToolGroup", "informalmath_verify", {...})
        else local_rag
            ENV->>EXEC: ("InformalMathToolGroup", "local_rag", {"repo_name": ..., "query": ...})
        end
        
        EXEC->>TOOLGROUP: execute tool
        TOOLGROUP-->>EXEC: {"text_result": ..., "score": ...}
        EXEC-->>ENV: "<tool_response>...</tool_response>"
        ENV->>HISTORY: append observation
    end
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:101-108](), [alphaapollo/core/environments/informal_math_evolving/env.py:142-266]()

### python_code Tool

The `python_code` tool executes arbitrary Python code in a sandboxed environment with timeout protection. It is invoked when the agent includes `<python_code>...</python_code>` tags in its action.

**Invocation Pattern:**
```xml
<python_code>
# Python code here
result = 2 + 2
print(result)
</python_code>
```

**Execution Details:**
- Code is extracted and passed to the tool group
- Execution respects `python_code_timeout` configuration
- Results (stdout/stderr) are wrapped in `<tool_response>` tags
- Ground truth is available via `self.tool_group.set_ground_truth()` for verification

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:119-122](), [alphaapollo/core/environments/informal_math_evolving/env.py:186-198]()

### local_rag Tool

The `local_rag` tool performs retrieval-augmented generation by querying a local knowledge base. It accepts JSON-formatted input specifying the repository and query.

**Invocation Pattern:**
```xml
<local_rag>
{"repo_name": "mathematics", "query": "What is the Pythagorean theorem?"}
</local_rag>
```

**Execution Details:**
- JSON input is parsed to extract `repo_name` and `query` parameters
- Falls back to using raw input as query if JSON parsing fails
- RAG system configuration is provided via `rag_cfg` in tool_config
- Returns relevant knowledge base excerpts

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:131-134](), [alphaapollo/core/environments/informal_math_evolving/env.py:215-240]()

### informalmath_verify Tool

The `informalmath_verify` tool uses a verifier model to assess solution quality. It is typically used in the evolving environment where a verifier agent reviews policy solutions.

**Invocation Pattern:**
```xml
<informalmath_verify>
[Optional verification request text]
</informalmath_verify>
```

**Execution Details:**
- Requires `question` and `policy_solution` from environment state
- Uses `verifier_cfg` configuration for model settings
- Returns verification feedback and optionally a score

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:125-128](), [alphaapollo/core/environments/informal_math_evolving/env.py:199-214]()

### Tool Metadata Tracking

Each tool execution generates metadata stored in the step output:

| Metadata Field | Type | Description |
|---------------|------|-------------|
| `tool_calling` | `bool` | Whether a tool was called |
| `tool_group` | `str` | Always "InformalMathToolGroup" |
| `tool_name` | `str` | One of: `python_code`, `local_rag`, `informalmath_verify` |
| `tool_input` | `str` | Raw input passed to the tool |
| `data_source` | `str` | Source dataset identifier |

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:192-198](), [alphaapollo/core/environments/informal_math_evolving/env.py:208-214](), [alphaapollo/core/environments/informal_math_evolving/env.py:234-240]()

## Memory Systems

### Memory Type Selection

AlphaApollo provides three memory implementations selected via configuration. Environment managers instantiate the appropriate memory type during initialization:

```mermaid
graph LR
    CONFIG["config.env.<env_name>.memory_type"]
    
    SCORE["memory_type == 'score'"]
    NDIM["memory_type == 'ndimensional'"]
    SIMPLE["memory_type == 'simple'"]
    
    EVOLVING["EvolvingMemory<br/>sort_key='score'<br/>descending=True"]
    NDMEM["NDimensionalMemory<br/>dimensions=['complexity', 'performance']<br/>performance_key='score'<br/>complexity_key='action'"]
    SIMPLEMEM["SimpleMemory<br/>No sorting"]
    
    CONFIG --> SCORE
    CONFIG --> NDIM
    CONFIG --> SIMPLE
    
    SCORE --> EVOLVING
    NDIM --> NDMEM
    SIMPLE --> SIMPLEMEM
```

**Sources:** [alphaapollo/core/environments/env_manager.py:58-68](), [alphaapollo/core/environments/env_manager.py:286-296]()

### Memory Interface

All memory types implement a consistent interface with three core methods:

| Method | Parameters | Returns | Purpose |
|--------|-----------|---------|---------|
| `reset` | `batch_size: int` | `None` | Initialize/clear memory for batch_size environments |
| `store` | `data: Dict[str, Any]` | `None` | Store observations, actions, and metadata |
| `fetch` | `history_length: int, obs_key: str, action_key: str` | `Tuple[List[str], Any]` | Retrieve formatted history |

**Sources:** [alphaapollo/core/environments/env_manager.py:85-170](), [alphaapollo/core/environments/env_manager.py:303-328]()

### EvolvingMemory Implementation

`EvolvingMemory` maintains a sorted history based on a score metric. It is useful for prioritizing high-quality past interactions.

**Initialization:**
```python
self.memory = EvolvingMemory(sort_key="score", descending=True)
```

**Storage Format:**
- Requires `meta_info` dict with score values
- Stores `text_obs`, `action`, and `meta_info` fields
- Automatically sorts entries by score in descending order

**Fetch Behavior:**
- Returns top `history_length` entries sorted by score
- Formats as: `"Observation: {obs}\nAction: {action}\n"`

**Sources:** [alphaapollo/core/environments/env_manager.py:58-59](), [alphaapollo/core/environments/env_manager.py:158-165]()

### NDimensionalMemory Implementation

`NDimensionalMemory` organizes history along two dimensions: complexity and performance. It maintains a Pareto-optimal frontier of diverse, high-quality interactions.

**Initialization:**
```python
self.memory = NDimensionalMemory(
    dimensions=["complexity", "performance"],
    performance_key="score",
    complexity_key="action"
)
```

**Storage Format:**
- Requires `meta_info` dict with score values
- Complexity is computed from action (e.g., length or structural complexity)
- Maintains entries that are non-dominated on both dimensions

**Fetch Behavior:**
- Returns diverse entries spanning the complexity-performance space
- Prioritizes both high performance and variety in complexity

**Sources:** [alphaapollo/core/environments/env_manager.py:60-64](), [alphaapollo/core/environments/env_manager.py:289-292]()

### SimpleMemory Implementation

`SimpleMemory` provides basic FIFO (First-In-First-Out) storage without sorting or filtering.

**Initialization:**
```python
self.memory = SimpleMemory()
```

**Storage Format:**
- Stores `text_obs` and `action` fields
- No metadata required
- Maintains insertion order

**Fetch Behavior:**
- Returns last `history_length` entries in chronological order
- Formats as: `"Observation: {obs}\nAction: {action}\n"`

**Sources:** [alphaapollo/core/environments/env_manager.py:65-66](), [alphaapollo/core/environments/env_manager.py:166-170]()

### Memory Usage in Environment Managers

Memory is used in the observation building process to provide historical context:

```mermaid
sequenceDiagram
    participant MGR as Environment Manager
    participant MEM as Memory System
    participant BUILD as build_text_obs
    participant PROMPT as Prompt Template
    
    MGR->>MEM: reset(batch_size)
    Note over MEM: Clear all histories
    
    loop Each Step
        MGR->>MEM: store({"text_obs": [...], "action": [...], "meta_info": {...}})
        Note over MEM: Append to history
        
        MGR->>BUILD: build_text_obs(text_obs, init=False)
        BUILD->>MEM: fetch(history_length, obs_key="text_obs", action_key="action")
        MEM-->>BUILD: memory_ctx (formatted history strings)
        BUILD->>PROMPT: format(question, memory_context, step_count, ...)
        PROMPT-->>BUILD: formatted observation
        BUILD-->>MGR: postprocess_text_obs
    end
```

**Sources:** [alphaapollo/core/environments/env_manager.py:85-98](), [alphaapollo/core/environments/env_manager.py:196-207](), [alphaapollo/core/environments/env_manager.py:232-256]()

### Action Sanitization for Memory

The evolving environment manager sanitizes actions before storing them in memory to prevent invalid or sensitive data persistence:

| Condition | Reason | Sanitized Action |
|-----------|--------|------------------|
| Empty or whitespace-only action | `empty_action` | `"[EMPTY_ACTION]"` |
| Contains `<report>` tags | `report` | `"[REPORT_REDACTED]"` |
| Valid action | `None` | Original action |

**Sources:** [alphaapollo/core/environments/env_manager.py:72-78](), [alphaapollo/core/environments/env_manager.py:116-136]()

### Memory Configuration

The history length is controlled via configuration:

```python
history_length = self.config.env.history_length  # default: 0
```

When `history_length` is 0, no historical context is provided in observations. When greater than 0, the specified number of past interactions are fetched and included in the prompt.

**Sources:** [alphaapollo/core/environments/env_manager.py:195-197](), [alphaapollo/core/environments/env_manager.py:351-353]()

## Action Projection and Parsing

### Projection Function Overview

The `informal_math_evolving_projection` function parses agent text actions to extract structured tool calls and validate action correctness. It returns both extracted content and validity flags.

**Function Signature:**
```python
def informal_math_evolving_projection(actions: List[str]) -> Tuple[List[str], List[int]]
```

**Returns:**
- `results`: Extracted tool calls or answer blocks (one per action)
- `valids`: Binary flags (1 = valid, 0 = invalid)

**Sources:** [alphaapollo/core/environments/informal_math_evolving/projection.py:69-84]()

### Action Preprocessing

Before extraction, actions are preprocessed by `_postprocess_action` to handle LLM hallucinations where multiple XML blocks are concatenated:

```mermaid
graph TB
    ACTION["Raw Action Text"]
    CHECK_REPORT["Check for </report>"]
    CHECK_ANSWER["Check for </answer>"]
    CHECK_TOOLS["Find earliest tool closing tag"]
    TRIM["Trim at closing tag"]
    RETURN["Return preprocessed action"]
    
    ACTION --> CHECK_REPORT
    CHECK_REPORT -->|"found"| TRIM
    CHECK_REPORT -->|"not found"| CHECK_ANSWER
    CHECK_ANSWER -->|"found"| TRIM
    CHECK_ANSWER -->|"not found"| CHECK_TOOLS
    CHECK_TOOLS -->|"found"| TRIM
    CHECK_TOOLS -->|"not found"| RETURN
    TRIM --> RETURN
```

**Priority Order:**
1. `</report>` - Verifier termination (highest priority)
2. `</answer>` - Policy solution
3. First tool closing tag among `TOOL_CALLING_TOKENS`

**Sources:** [alphaapollo/core/environments/informal_math_evolving/projection.py:33-66]()

### Tool Calling Tokens

The projection system recognizes the following tool calling tokens:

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

### Extraction Logic

The projection function applies extraction logic in priority order:

```mermaid
graph TD
    START["Preprocessed Action"]
    
    REPORT["Match <report>...</report>"]
    ANSWER["Match <answer>...</answer>"]
    TOOLS["Match first tool block"]
    EMPTY["Return empty string"]
    
    REPORT_RESULT["Extract: <report>{content}</report>"]
    ANSWER_RESULT["Extract: <answer>{content}</answer>"]
    TOOL_RESULT["Extract: <tool>{content}</tool>"]
    EMPTY_RESULT["Result: ''<br/>Valid: 0"]
    
    START --> REPORT
    REPORT -->|"found"| REPORT_RESULT
    REPORT -->|"not found"| ANSWER
    ANSWER -->|"found"| ANSWER_RESULT
    ANSWER -->|"not found"| TOOLS
    TOOLS -->|"found"| TOOL_RESULT
    TOOLS -->|"not found"| EMPTY
    EMPTY --> EMPTY_RESULT
```

**Extraction Rules:**
1. Extract first complete `<report>...</report>` block (case-insensitive)
2. If absent, extract first complete `<answer>...</answer>` block
3. If absent, extract first complete tool calling block
4. If none found, store empty string and mark invalid

**Sources:** [alphaapollo/core/environments/informal_math_evolving/projection.py:102-126]()

### Validation Rules

The validity flag is computed independently from extraction:

| Validation Rule | Condition | Valid Flag |
|----------------|-----------|------------|
| Mixed tags | Action contains both tool calling and answer/report tags | `0` |
| Duplicate tags | More than one tag of the same type | `0` |
| Valid action | Single tool call, answer, or report block | `1` |
| No extraction | No recognizable block found | `0` |

**Implementation:**
```python
n_tool_calling = sum(len(re_tool_calling_tags[token].findall(original_action)) 
                     for token in TOOL_CALLING_TOKENS)
n_answer = len(re_answer_tag.findall(original_action))
n_report = len(re_report_tag.findall(original_action))

# Both tool calling and answer/report present
if n_tool_calling and (n_answer or n_report):
    valids[i] = 0
# Multiple identical tags
if n_tool_calling > 1 or n_answer > 1 or n_report > 1:
    valids[i] = 0
```

**Sources:** [alphaapollo/core/environments/informal_math_evolving/projection.py:128-140]()

### Regular Expression Patterns

The projection function uses pre-compiled regex patterns for efficiency:

```python
# Tool calling patterns (per token)
re_tool_calling_blocks[token] = re.compile(
    f"<{token}>(.*?)</{token}>", 
    re.IGNORECASE | re.DOTALL
)
re_tool_calling_tags[token] = re.compile(f"<{token}>", re.IGNORECASE)

# Answer patterns
re_answer_block = re.compile(r"<answer>(.*?)</answer>", re.IGNORECASE | re.DOTALL)
re_answer_tag = re.compile(r"<answer>", re.IGNORECASE)

# Report patterns
re_report_block = re.compile(r"<report>(.*?)</report>", re.IGNORECASE | re.DOTALL)
re_report_tag = re.compile(r"<report>", re.IGNORECASE)
```

All patterns are case-insensitive and use non-greedy matching (`.*?`) after preprocessing ensures no concatenated blocks.

**Sources:** [alphaapollo/core/environments/informal_math_evolving/projection.py:89-100]()

### Environment-Level Parsing

In addition to the projection function, environments implement `_parse_action` to extract multiple tool calls from a single action:

```mermaid
graph TB
    ACTION["Agent Action Text"]
    
    CHECK_PYTHON["Check <python_code> tags"]
    CHECK_VERIFY["Check <informalmath_verify> tags"]
    CHECK_RAG["Check <local_rag> tags"]
    
    PYTHON_MATCH["Extract with regex:<br/>r'<python_code>(.*?)</python_code>'"]
    VERIFY_MATCH["Extract with regex:<br/>r'<informalmath_verify>(.*?)</informalmath_verify>'"]
    RAG_MATCH["Extract with regex:<br/>r'<local_rag>(.*?)</local_rag>'"]
    
    RESULT["Return List[(tool_name, tool_input)]"]
    NONE["Return [(None, None)]"]
    
    ACTION --> CHECK_PYTHON
    ACTION --> CHECK_VERIFY
    ACTION --> CHECK_RAG
    
    CHECK_PYTHON -->|"found"| PYTHON_MATCH
    CHECK_VERIFY -->|"found"| VERIFY_MATCH
    CHECK_RAG -->|"found"| RAG_MATCH
    
    PYTHON_MATCH --> RESULT
    VERIFY_MATCH --> RESULT
    RAG_MATCH --> RESULT
    
    CHECK_PYTHON -->|"not found"| NONE
    CHECK_VERIFY -->|"not found"| NONE
    CHECK_RAG -->|"not found"| NONE
```

**Return Format:**
- List of tuples: `[(tool_name, tool_input), ...]`
- Returns `[(None, None)]` if no tool calls detected
- Supports multiple tool calls in a single action

**Sources:** [alphaapollo/core/environments/informal_math_evolving/env.py:111-140]()

### Projection Integration in Environment Step

The projection function is called during the environment manager's step method to validate actions:

```mermaid
sequenceDiagram
    participant STEP as EnvironmentManager.step
    participant PROJ as informal_math_evolving_projection
    participant ENV as InformalMathEvolvingEnv
    participant PARSE as _parse_action
    
    STEP->>PROJ: text_actions
    PROJ-->>STEP: (actions, valids)
    Note over STEP: actions = extracted tool calls/answers
    Note over STEP: valids = validity flags
    
    STEP->>ENV: envs.step(actions, text_actions)
    ENV->>PARSE: action (single)
    PARSE-->>ENV: [(tool_name, tool_input), ...]
    
    Note over ENV: Execute tools,<br/>build observations
    
    ENV-->>STEP: (next_obs, rewards, dones, infos)
    
    loop For each info
        STEP->>STEP: info["is_action_valid"] = valids[i]
    end
```

**Sources:** [alphaapollo/core/environments/env_manager.py:110-184](), [alphaapollo/core/environments/informal_math_evolving/env.py:142-266]()

---