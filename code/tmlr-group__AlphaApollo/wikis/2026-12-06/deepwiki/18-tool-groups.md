# Tool Groups

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [alphaapollo/core/environments/informal_math_evolving/env.py](alphaapollo/core/environments/informal_math_evolving/env.py)
- [alphaapollo/core/environments/informal_math_evolving/projection.py](alphaapollo/core/environments/informal_math_evolving/projection.py)

</details>



## Purpose and Scope

Tool Groups provide external capabilities that augment agent reasoning in AlphaApollo. This document describes the `InformalMathToolGroup` class, which implements three specialized tools for mathematical problem-solving: code execution (`python_code`), knowledge retrieval (`local_rag`), and solution verification (`informalmath_verify`). 

For information about how tool calls are parsed from agent actions, see [Action Projection and Parsing](#6.3). For details on how tools integrate with the environment lifecycle, see [Informal Math Training Environment](#5.3) and [Informal Math Evolving Environment](#5.4).

---

## Tool Group Architecture

The `InformalMathToolGroup` class serves as the central registry and executor for tools available to agents during mathematical reasoning tasks. It manages tool initialization, configuration, and execution, while maintaining separation between the environment logic and tool implementations.

**Architecture Diagram: Tool Group Structure**

```mermaid
graph TB
    subgraph "Environment Layer"
        ENV["InformalMathEvolvingEnv"]
        INIT["__init__(env_config)"]
    end
    
    subgraph "Tool Group Layer"
        TG["InformalMathToolGroup"]
        TG_INIT["__init__(log_requests, vllm_cfg, verifier_cfg, tool_config)"]
        SET_GT["set_ground_truth(ground_truth)"]
    end
    
    subgraph "Tool Implementations"
        PYTHON["python_code tool"]
        RAG["local_rag tool"]
        VERIFY["informalmath_verify tool"]
    end
    
    subgraph "Tool Configuration"
        TC["tool_config dict"]
        TC_PYTHON["enable_python_code: bool"]
        TC_RAG["enable_local_rag: bool"]
        TC_TIMEOUT["python_code_timeout: int"]
        TC_RAG_CFG["rag_cfg: DictConfig"]
    end
    
    subgraph "External Dependencies"
        VLLM["vllm_cfg"]
        VERIFIER["verifier_cfg"]
    end
    
    INIT -->|"builds tool_config"| TC
    TC --> TC_PYTHON
    TC --> TC_RAG
    TC --> TC_TIMEOUT
    TC --> TC_RAG_CFG
    
    INIT -->|"creates"| TG
    TG_INIT -->|"receives"| TC
    TG_INIT -->|"receives"| VLLM
    TG_INIT -->|"receives"| VERIFIER
    
    TG -->|"registers"| PYTHON
    TG -->|"registers"| RAG
    TG -->|"registers"| VERIFY
    
    ENV -->|"calls init_tool_groups()"| TG
    ENV -->|"calls set_ground_truth()"| SET_GT
    
    SET_GT -.->|"updates verification context"| VERIFY
```

Sources: [alphaapollo/core/environments/informal_math_evolving/env.py:17-35]()

---

## Tool Initialization and Configuration

Tools are initialized during environment construction through a two-stage process: configuration building and tool group instantiation.

**Configuration Structure**

The environment builds a `tool_config` dictionary from `env_config` parameters:

| Configuration Key | Type | Default | Purpose |
|------------------|------|---------|---------|
| `enable_python_code` | `bool` | `True` | Enable/disable Python code execution |
| `enable_local_rag` | `bool` | `False` | Enable/disable local RAG retrieval |
| `python_code_timeout` | `int` | `30` | Timeout in seconds for code execution |
| `rag_cfg` | `DictConfig` | `None` | RAG service configuration |

**Initialization Sequence**

```mermaid
sequenceDiagram
    participant EC as env_config
    participant ENV as InformalMathEvolvingEnv
    participant TG as InformalMathToolGroup
    participant TOOLS as Tool Implementations
    
    EC->>ENV: __init__(env_config)
    ENV->>ENV: Build tool_config dict
    Note over ENV: enable_python_code<br/>enable_local_rag<br/>python_code_timeout<br/>rag_cfg
    
    ENV->>TG: __init__(log_requests, vllm_cfg, verifier_cfg, tool_config)
    TG->>TOOLS: Register python_code tool
    TG->>TOOLS: Register local_rag tool
    TG->>TOOLS: Register informalmath_verify tool
    
    TG-->>ENV: Tool group ready
    ENV->>ENV: init_tool_groups([tool_group])
    
    Note over ENV,TG: Tool group now available<br/>for execution
```

Sources: [alphaapollo/core/environments/informal_math_evolving/env.py:17-35]()

---

## Tool Catalog

The `InformalMathToolGroup` provides three tools, each identified by XML-like tags that agents include in their text actions.

### python_code Tool

Executes Python code in a sandboxed environment and returns the result.

**Tag Syntax**: `<python_code>...</python_code>`

**Input**: Python code as a string

**Configuration**:
- `enable_python_code`: Controls availability
- `python_code_timeout`: Execution timeout in seconds

**Execution Flow**:

```mermaid
graph LR
    ACTION["Agent action with<br/>&lt;python_code&gt;code&lt;/python_code&gt;"]
    PARSE["_parse_action()"]
    EXTRACT["Extract code string"]
    EXECUTE["_execute_tool(<br/>'InformalMathToolGroup',<br/>'python_code',<br/>{'code': code_str})"]
    RESULT["Tool output with<br/>text_result"]
    FORMAT["Format as<br/>&lt;tool_response&gt;...&lt;/tool_response&gt;"]
    
    ACTION --> PARSE
    PARSE --> EXTRACT
    EXTRACT --> EXECUTE
    EXECUTE --> RESULT
    RESULT --> FORMAT
```

**Example Usage**:
```
<python_code>
import math
result = math.sqrt(144)
print(result)
</python_code>
```

Sources: [alphaapollo/core/environments/informal_math_evolving/env.py:119-122](), [alphaapollo/core/environments/informal_math_evolving/env.py:186-198]()

### local_rag Tool

Retrieves relevant information from a local knowledge base using RAG (Retrieval-Augmented Generation).

**Tag Syntax**: `<local_rag>...</local_rag>`

**Input**: JSON string containing:
- `repo_name`: Repository/knowledge base identifier
- `query`: Search query text

**Configuration**:
- `enable_local_rag`: Controls availability
- `rag_cfg`: RAG service configuration (endpoints, models, etc.)

**Execution Flow**:

```mermaid
graph TB
    ACTION["Agent action with<br/>&lt;local_rag&gt;JSON&lt;/local_rag&gt;"]
    PARSE["_parse_action()"]
    EXTRACT["Extract JSON string"]
    DECODE["Parse JSON:<br/>repo_name, query"]
    EXECUTE["_execute_tool(<br/>'InformalMathToolGroup',<br/>'local_rag',<br/>{'repo_name': repo,<br/>'query': q})"]
    RESULT["Tool output with<br/>text_result"]
    FORMAT["Format as<br/>&lt;tool_response&gt;...&lt;/tool_response&gt;"]
    
    ACTION --> PARSE
    PARSE --> EXTRACT
    EXTRACT --> DECODE
    DECODE --> EXECUTE
    EXECUTE --> RESULT
    RESULT --> FORMAT
```

**Example Usage**:
```
<local_rag>{"repo_name": "math_proofs", "query": "What is the Pythagorean theorem?"}</local_rag>
```

Sources: [alphaapollo/core/environments/informal_math_evolving/env.py:131-134](), [alphaapollo/core/environments/informal_math_evolving/env.py:216-240]()

### informalmath_verify Tool

Verifies a proposed solution against the problem statement using a specialized verifier model. Used primarily in the evolution workflow.

**Tag Syntax**: `<informalmath_verify>...</informalmath_verify>`

**Input**: Implicitly uses environment state (question, policy_solution)

**Configuration**:
- `vllm_cfg`: VLLM service configuration for verifier model
- `verifier_cfg`: Verifier-specific parameters

**Execution Flow**:

```mermaid
graph TB
    ACTION["Agent action with<br/>&lt;informalmath_verify&gt;...&lt;/informalmath_verify&gt;"]
    PARSE["_parse_action()"]
    EXECUTE["_execute_tool(<br/>'InformalMathToolGroup',<br/>'informalmath_verify',<br/>{'question': question,<br/>'policy_solution': solution})"]
    VERIFY["Verifier model<br/>evaluates solution"]
    RESULT["Tool output with<br/>verification feedback"]
    FORMAT["Format as<br/>&lt;tool_response&gt;...&lt;/tool_response&gt;"]
    
    ACTION --> PARSE
    PARSE --> EXECUTE
    EXECUTE --> VERIFY
    VERIFY --> RESULT
    RESULT --> FORMAT
```

**Context Setup**: The environment calls `set_ground_truth()` during reset to provide verification context.

Sources: [alphaapollo/core/environments/informal_math_evolving/env.py:125-128](), [alphaapollo/core/environments/informal_math_evolving/env.py:199-214](), [alphaapollo/core/environments/informal_math_evolving/env.py:52]()

---

## Tool Invocation and Execution

Tool invocation follows a consistent pattern across all tools, with parsing, execution, and response formatting stages.

**Complete Tool Execution Flow**

```mermaid
sequenceDiagram
    participant AGENT as Agent/LLM
    participant ENV as Environment
    participant PARSE as _parse_action()
    participant TG as InformalMathToolGroup
    participant EXEC as _execute_tool()
    participant TOOL as Tool Implementation
    participant HIST as chat_history
    
    AGENT->>ENV: step(action, text_actions)
    ENV->>ENV: Append action to chat_history
    ENV->>PARSE: _parse_action(action)
    
    Note over PARSE: Scan for:<br/>&lt;python_code&gt;<br/>&lt;local_rag&gt;<br/>&lt;informalmath_verify&gt;
    
    PARSE-->>ENV: List[(tool_name, tool_input)]
    
    loop For each tool_call in tool_calls
        alt tool_name == "python_code"
            ENV->>EXEC: tool_name, tool_inputs={'code': input}
        else tool_name == "local_rag"
            ENV->>EXEC: tool_name, tool_inputs={'repo_name': r, 'query': q}
        else tool_name == "informalmath_verify"
            ENV->>EXEC: tool_name, tool_inputs={'question': q, 'policy_solution': s}
        end
        
        EXEC->>TG: Execute tool
        TG->>TOOL: Run tool logic
        TOOL-->>TG: Raw result
        TG-->>EXEC: tool_output dict
        
        Note over EXEC: tool_output contains:<br/>- text_result<br/>- score (optional)
        
        EXEC->>EXEC: Format: "&lt;tool_response&gt;{text_result}&lt;/tool_response&gt;"
        EXEC-->>ENV: observation string
        
        ENV->>HIST: Append {"role": "user", "content": observation}
        ENV-->>ENV: Build metadata for logging
    end
    
    ENV-->>AGENT: BaseTextEnvStepOutput(observations, reward, done, metadata)
```

Sources: [alphaapollo/core/environments/informal_math_evolving/env.py:101-108](), [alphaapollo/core/environments/informal_math_evolving/env.py:111-140](), [alphaapollo/core/environments/informal_math_evolving/env.py:176-266]()

---

## Tool Call Parsing

Tool calls are extracted from agent actions using regex patterns defined in the projection module.

**Supported Tool Tags**

The following tool calling tokens are recognized:

```python
TOOL_CALLING_TOKENS = [
    "python_code",
    "local_rag",
    "rag_search",
    "web_search",
    "informalmath_verify",
]
```

Note: Only `python_code`, `local_rag`, and `informalmath_verify` are actively implemented in `InformalMathToolGroup`.

**Parsing Logic**

The `_parse_action()` method in the environment scans for complete XML-like tag pairs:

```mermaid
graph TB
    INPUT["action: str"]
    CHECK_PYTHON["Check for<br/>&lt;python_code&gt;...&lt;/python_code&gt;"]
    CHECK_VERIFY["Check for<br/>&lt;informalmath_verify&gt;...&lt;/informalmath_verify&gt;"]
    CHECK_RAG["Check for<br/>&lt;local_rag&gt;...&lt;/local_rag&gt;"]
    EXTRACT["Extract tag content<br/>using re.search()"]
    APPEND["Append (tool_name, tool_input)<br/>to tool_calls list"]
    RETURN["Return tool_calls"]
    
    INPUT --> CHECK_PYTHON
    CHECK_PYTHON -->|"match found"| EXTRACT
    CHECK_PYTHON -->|"no match"| CHECK_VERIFY
    
    CHECK_VERIFY -->|"match found"| EXTRACT
    CHECK_VERIFY -->|"no match"| CHECK_RAG
    
    CHECK_RAG -->|"match found"| EXTRACT
    CHECK_RAG -->|"no match"| RETURN
    
    EXTRACT --> APPEND
    APPEND --> RETURN
```

**Multiple Tool Calls**: The parser supports multiple tool calls in a single action, returning a list of `(tool_name, tool_input)` tuples.

Sources: [alphaapollo/core/environments/informal_math_evolving/env.py:111-140](), [alphaapollo/core/environments/informal_math_evolving/projection.py:25-31]()

---

## Tool Output Format

All tools return outputs through a consistent structure that includes both the result text and optional metadata.

**Tool Output Dictionary**

Each `_execute_tool()` call returns a dictionary with:

| Field | Type | Description |
|-------|------|-------------|
| `text_result` | `str` | Human-readable tool output |
| `score` | `float` (optional) | Numeric score for verification tools |

**Response Formatting**

Tool results are wrapped in `<tool_response>` tags before being added to chat history:

```
<tool_response>{text_result}</tool_response>
```

This formatting:
1. Clearly delimits tool output from agent reasoning
2. Allows agents to parse tool responses in subsequent turns
3. Maintains consistency across different tool types

**Metadata Structure**

Each tool execution generates metadata for logging and analysis:

```python
{
    "tool_calling": True,           # Whether a tool was invoked
    "tool_group": "InformalMathToolGroup",
    "tool_name": "python_code",     # Specific tool used
    "tool_input": "code_string",    # Input provided to tool
    "data_source": "dataset_name",  # Origin of the problem
}
```

Sources: [alphaapollo/core/environments/informal_math_evolving/env.py:101-108](), [alphaapollo/core/environments/informal_math_evolving/env.py:192-256]()

---

## Integration with Environment System

Tool groups integrate with the environment through the `BaseTextEnv` interface, which manages tool registration and execution delegation.

**Tool Group Registration**

Environments call `init_tool_groups()` to register tool groups:

```mermaid
graph LR
    ENV["InformalMathEvolvingEnv"]
    INIT["init_tool_groups([tool_group])"]
    BASE["BaseTextEnv"]
    REGISTRY["Tool registry"]
    
    ENV -->|"instantiates"| TG["InformalMathToolGroup"]
    ENV -->|"calls"| INIT
    INIT -->|"inherited from"| BASE
    BASE -->|"stores in"| REGISTRY
    
    REGISTRY -.->|"accessed by"| EXEC["_execute_tool()"]
```

**Tool Execution Context**

When `_execute_tool()` is called with a tool group name and tool name, the environment:

1. Looks up the tool group in the registry
2. Delegates execution to the appropriate tool
3. Retrieves the output dictionary
4. Formats and returns the result

**Ground Truth Management**

The `set_ground_truth()` method updates verification context during environment reset:

```mermaid
sequenceDiagram
    participant MGR as EnvironmentManager
    participant ENV as InformalMathEvolvingEnv
    participant TG as InformalMathToolGroup
    participant VERIFY as informalmath_verify
    
    MGR->>ENV: reset(extras={'question': q, 'ground_truth': gt})
    ENV->>ENV: self.ground_truth = gt
    ENV->>TG: set_ground_truth(gt)
    TG->>VERIFY: Update verification context
    
    Note over VERIFY: Future verifications<br/>compare against<br/>this ground truth
```

This ensures that verification tools have access to the correct reference answer throughout the episode.

Sources: [alphaapollo/core/environments/informal_math_evolving/env.py:35](), [alphaapollo/core/environments/informal_math_evolving/env.py:37-52]()

---

## Summary

The `InformalMathToolGroup` provides a modular, extensible tool system for mathematical reasoning tasks:

- **Three Core Tools**: Code execution, knowledge retrieval, and solution verification
- **Consistent Interface**: XML-like tags for tool invocation, standardized output format
- **Flexible Configuration**: Per-tool enable/disable flags, timeout controls, external service configs
- **Environment Integration**: Seamless integration through `BaseTextEnv` tool registry and execution delegation
- **Metadata Tracking**: Comprehensive logging of tool usage for analysis and debugging

This architecture supports both training and evolution workflows by providing agents with augmented capabilities while maintaining clean separation between environment logic and tool implementations.

---