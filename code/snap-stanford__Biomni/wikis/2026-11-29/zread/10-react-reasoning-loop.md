

This page provides an architectural deep dive into the **ReAct reasoning loop** implemented by the `react` class in `biomni/agent/react.py`. This class is Biomni's canonical Reason–Act–Observe agent: a LangGraph state machine that binds the entire biomedical tool library to an LLM, executes tool calls natively, feeds observations back into the model, and terminates when the model stops requesting tools. It serves both as a standalone research agent and as a benchmark backend sharing a common interface with simpler baselines.

Unlike the graph-based orchestration covered in [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) (which adds planning, verification, and know-how nodes), the `react` class is a **minimal two-node cycle** — useful for understanding the irreducible core of Biomni's agentic reasoning before layering on sophistication.

## Position in the Agent Framework

The `react` class is deliberately decoupled from the rest of the system through dependency injection at construction time. It pulls tool schemas from the registry layer, LLM bindings from the provider abstraction, environment descriptions from the data-lake catalog, and defaults from the central configuration object. Everything flows inward toward one artifact: a compiled LangGraph application stored as `self.app`.

```mermaid
flowchart LR
    CFG["biomni.config<br/>default_config"] --> R["react<br/>biomni/agent/react.py"]
    LLM["biomni.llm<br/>get_llm"] --> R
    UTIL["biomni.utils<br/>schema converters"] --> R
    REG["ToolRegistry"] --> R
    RET["ToolRetriever"] --> R
    ENV["biomni.env_desc<br/>data_lake_dict"] --> R
    R --> G["LangGraph StateGraph<br/>agent node ⇄ tools node"]
```

Sources: [react.py](biomni/agent/react.py#L17-L27), [config.py](biomni/config.py#L32-L50)

Notably, the class name is lowercase `react` — it is not a LangChain `create_react_agent` wrapper but a hand-rolled `StateGraph`, giving full control over node semantics and termination logic.

## The Agent Contract: configure / go / result_formatting

The `react` class exposes a three-method duck-typed contract that makes it interchangeable with the `qa_llm` baseline (a tool-less step-by-step reasoner used for benchmark comparisons):

| Method | Responsibility | Consumers |
|---|---|---|
| `configure(...)` | Build system prompt, assemble tool set, compile the graph | Called once per task configuration |
| `go(prompt)` | Run the full ReAct loop, return `(log, final_answer)` | Called per benchmark instance |
| `result_formatting(output_class, task_intention)` | Extract a structured answer from the log via LLM | Called by the scoring pipeline |

This contract mirrors `qa_llm` exactly, and `base_task` defines the complementary task-side interface (`get_example`, `evaluate`, `output_class`). The pairing is what lets [Biomni-Eval1 Benchmark](22-biomni-eval1-benchmark) score identical task instances against agents of radically different capability tiers.

```mermaid
flowchart LR
    subgraph Agent Contract
        C["configure<br/>flags"] --> G["go<br/>prompt"]
        G --> RF["result_formatting<br/>output_class"]
    end
    RF --> SCORE["Task evaluate<br/>reward 0.0–1.0"]
```

Sources: [react.py](biomni/agent/react.py#L166-L175), [react.py](biomni/agent/react.py#L347-L353), [react.py](biomni/agent/react.py#L447-L465), [qa_llm.py](biomni/agent/qa_llm.py#L22-L30), [base_task.py](biomni/task/base_task.py#L1-L19)

## Core Loop Topology: A Two-Node State Machine

The heart of the implementation is `_create_custom_react_agent`, which compiles a `StateGraph` over a single-message-stream state. The state type uses LangGraph's `add_messages` reducer, meaning every node return value is **appended** to the conversation rather than replacing it — this is what accumulates the thought/action/observation trace.

```mermaid
stateDiagram-v2
    [*] --> agent
    agent --> tools: last message has tool_calls
    agent --> [*]: no tool_calls
    tools --> agent: ToolMessages appended
```

| Graph Element | Implementation | Behavior |
|---|---|---|
| State | `AgentState` TypedDict | `messages` with `add_messages` reducer |
| `agent` node | `call_model` | Prepends `SystemMessage`, invokes tool-bound LLM |
| `tools` node | `tool_node` | Executes every tool call from the last AI message |
| Conditional edge | `should_continue` | Routes to `tools` or `END` based on `tool_calls` presence |
| Cycle edge | `tools → agent` | Unconditional return with observations |
| Entry point | `agent` | Set via `set_entry_point` |

Sources: [react.py](biomni/agent/react.py#L31-L35), [react.py](biomni/agent/react.py#L268-L345)

Three semantic details matter for advanced readers:

1. **`call_model` re-injects the system prompt on every invocation** rather than relying on prompt-template state — the system message is reconstructed from `self.system_prompt` at each node entry ([react.py](biomni/agent/react.py#L277-L282)).
2. **`tool_node` iterates over all tool calls in a single AI message**, so parallel tool requests are executed sequentially within one observation step, and each result is JSON-serialized into a `ToolMessage` keyed by `tool_call_id` ([react.py](biomni/agent/react.py#L285-L307)).
3. **Errors become observations, not exceptions**: any tool failure is caught and returned as `{"error": ...}` JSON in a `ToolMessage`, keeping the loop alive so the LLM can debug or re-plan ([react.py](biomni/agent/react.py#L298-L306)).

> [!TIP]
> The error-as-observation design is load-bearing: a crashing tool does not crash the agent. The LLM sees the error string as ordinary context and can revise its next action — effectively giving the loop self-healing behavior without any dedicated reflection node.

## Termination Semantics

The loop has exactly two exit conditions, and understanding their interplay is essential for cost and recursion control:

| Condition | Mechanism | Consequence |
|---|---|---|
| Model stops emitting `tool_calls` | `should_continue` returns `"end"` | Clean semantic termination — the model has decided it has the answer |
| Graph step budget exhausted | `config = {"recursion_limit": 50}` in `go()` | Hard safety cap; graph execution raises rather than looping forever |

The 50-step recursion limit is the loop's only non-semantic guard. Because termination is LLM-controlled, prompt design (see [Prompt Design and Self-Critique](12-prompt-design-and-self-critique)) carries most of the responsibility for convergence.

Sources: [react.py](biomni/agent/react.py#L310-L319), [react.py](biomni/agent/react.py#L438)

## Execution Hardening: Per-Tool Process Isolation

Before the graph is ever built, every tool function is wrapped by `_add_timeout_to_tools`. Each invocation runs in a **separate `multiprocessing.Process`**, joined against the configured timeout (default 600 s from `default_config.timeout_seconds`). On expiry, the wrapper escalates `terminate()` → `SIGKILL` and — critically — returns a timeout message **as the tool result**, which flows into the loop as a normal observation the model can react to.

| Stage | Action | On Failure |
|---|---|---|
| 1. Spawn | `Process` runs tool → result `Queue` | Exception caught, `("error", msg)` queued |
| 2. Join | `proc.join(timeout)` | — |
| 3. Escalate | `proc.terminate()`, then `os.kill(pid, SIGKILL)` | Returns "timed out... try simpler inputs" string |
| 4. Collect | Read queue | Returns result or error string to `ToolMessage` |

The wrapper is applied uniformly: constructor-time tools ([react.py](biomni/agent/react.py#L86)) and dynamically added tools via `add_tool` ([react.py](biomni/agent/react.py#L154-L164)) both pass through the same factory. The full sandbox architecture is covered in [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts); here the relevant point is that **timeout errors are observation-injected**, preserving the loop's resilience contract.

Sources: [react.py](biomni/agent/react.py#L90-L152), [config.py](biomni/config.py#L32-L33)

## Behavior Configuration via configure()

`configure()` is where the loop's *reasoning style* is shaped. Five boolean flags select the tool subset and inject prompt modifiers — all evaluated before the graph is compiled:

| Flag | Tool Effect | Prompt Effect |
|---|---|---|
| `react_code_search=True` | Restricts to `run_python_repl` + `search_google` only | Minimal two-tool problem-solving preamble |
| `plan=True` | Full tool set | Adds "Research Plan and Status" tracking instructions (revisable plan, step progress, confirmed results only) |
| `reflect=True` | Full tool set | Adds per-round reflection: interpret observations, diagnose errors, plan debug |
| `plan=True, reflect=True` | Full tool set | Both modifiers combined, plus explicit encouragement to write custom Python when built-in tools fail |
| `data_lake=True` | — | Injects data-lake path + formatted dataset catalog into system prompt |
| `library_access=True` | — | Injects software library descriptions with a "don't forget the import statement" reminder |

Sources: [react.py](biomni/agent/react.py#L166-L266), [react.py](biomni/agent/react.py#L178-L216), [react.py](biomni/agent/react.py#L218-L250)

Because planning and reflection are implemented as **prompt modifiers rather than graph nodes**, this loop remains structurally two-node regardless of configuration. The heavier, node-based planning pipeline belongs to the A1 agent — see [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) for that comparison, and [Prompt Design and Self-Critique](12-prompt-design-and-self-critique) for the full prompt engineering rationale.

> [!TIP]
> Observe the asymmetry: `configure()` compiles the graph once with the full (or code-search) tool set, while `go()` may recompile it per query when the retriever is enabled. This means the tool-binding on the LLM — and therefore the model's action space — is a per-invocation artifact, not a constructor artifact. Any code holding a stale reference to the compiled app between calls will silently use outdated bindings.

## The go() Entry Point: Retrieval-Gated Execution

`go(prompt)` orchestrates the complete run. When `use_tool_retriever=True` (the default from `default_config`), it does not trust the constructor-time tool set; instead it assembles the full resource inventory, retrieves a task-relevant subset via LLM-based prompting, and rebuilds the graph:

```mermaid
flowchart TD
    A["go(prompt)"] --> B{"use_tool_retriever?"}
    B -- "yes" --> C["Assemble resources:<br/>tools + data lake + libraries"]
    C --> D["retriever.prompt_based_retrieval<br/>with agent LLM"]
    D --> E["Resolve names to tool objects"]
    E --> F["Guarantee run_python_repl<br/>is always included"]
    F --> G["Recompile graph with subset"]
    B -- "no" --> H["Use graph from configure"]
    G --> I["app.stream<br/>recursion_limit = 50"]
    H --> I
    I --> J["Append pretty_printed<br/>messages to self.log"]
    J --> K["Return log + final message content"]
```

Three details deserve attention:

1. **The coding tool is non-negotiable**: even if retrieval drops it, `run_python_repl` is unconditionally re-appended ([react.py](biomni/agent/react.py#L427-L431)) — the design assumes the agent may always need to fall back to writing custom code.
2. **Streaming captures the full trace**: `stream_mode="values"` yields the entire message list at each step; the last message of each snapshot is pretty-printed and appended to `self.log`, which becomes the audit trail for `result_formatting` ([react.py](biomni/agent/react.py#L440-L444)).
3. **The return signature is `(log, answer)`**: `self.log` is a list of formatted strings for evaluation/inspection, and the second element is the raw content of the final assistant message ([react.py](biomni/agent/react.py#L445)).

Sources: [react.py](biomni/agent/react.py#L347-L445), [react.py](biomni/agent/react.py#L354-L435), [config.py](biomni/config.py#L40)

The retrieval machinery itself — embedding vs. prompt-based selection strategies — is documented in [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection).

## Result Formatting Contract

After `go()` completes, `result_formatting(output_class, task_intention)` closes the loop with the evaluation pipeline. It builds an "evaluateGPT" prompt containing the task's output requirement, pipes the full conversation log through `llm.with_structured_output(output_class)`, and returns a typed dictionary. This is how free-form agentic traces are converted into machine-checkable answers for exact-match scoring (e.g., gene symbols, variant IDs, multiple-choice letters) in [Biomni-Eval1 Benchmark](22-biomni-eval1-benchmark).

```mermaid
flowchart LR
    LOG["self.log<br/>full ReAct trace"] --> P["evaluateGPT prompt<br/>+ task_intention"]
    P --> LLM["llm.with_structured_output<br/>output_class"]
    LLM --> DICT["Typed result dict"]
    DICT --> EVAL["Benchmark scoring"]
```

Sources: [react.py](biomni/agent/react.py#L447-L465), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L41-L69)

## react vs qa_llm: Baseline Comparison

The repository ships `react` alongside `qa_llm` as a controlled experiment pair — identical contract, radically different capability:

| Dimension | `react` | `qa_llm` |
|---|---|---|
| Tool access | Full library, retrieval-gated, timeout-wrapped | None |
| Reasoning structure | LangGraph ReAct cycle (multi-turn) | Single `llm.invoke` call |
| Observation feedback | Yes — ToolMessages re-enter context | None |
| Config surface | `plan`/`reflect`/`data_lake`/`library_access` flags | `lab_bench_reproduce` prompt toggle only |
| Self-correction | Error strings as observations enable recovery | None |
| Log | Full thought/action/observation trace | User + assistant pair only |

Sources: [react.py](biomni/agent/react.py#L38-L88), [qa_llm.py](biomni/agent/qa_llm.py#L6-L51)

## Key Design Patterns Summary

Three patterns define this implementation for advanced readers:

- **Native tool-calling over text parsing**: the loop never parses "Action:" strings from model output; `bind_tools` + `tool_calls` attributes provide structured, provider-level action extraction, eliminating the classic ReAct parsing failure mode ([react.py](biomni/agent/react.py#L273-L282)).
- **Graph-per-configuration**: the compiled `StateGraph` is an artifact of both `configure()` (tool-set + prompt style) and `go()` (retrieved subset), making tool binding a dynamic, per-run property ([react.py](biomni/agent/react.py#L266), [react.py](biomni/agent/react.py#L435)).
- **Failure normalization**: timeouts, tool exceptions, and missing results are all flattened into string observations, so every failure mode is uniformly visible to the reasoning model ([react.py](biomni/agent/react.py#L132), [react.py](biomni/agent/react.py#L298-L306)).

## Suggested Reading Progression

Having covered the minimal ReAct core, the natural next steps in the Deep Dive arc are:

- [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) — how the same LangGraph foundation scales to multi-node planning, verification, and know-how injection
- [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts) — full mechanics of the process-isolation wrapper summarized above
- [Prompt Design and Self-Critique](12-prompt-design-and-self-critique) — the prompt-modifier system (`plan`/`reflect`) in depth
- [Tool Registry and Descriptions](13-tool-registry-and-descriptions) — where `read_module2api` and `api_schema_to_langchain_tool` source their data
- [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection) — the retrieval strategy invoked inside `go()`