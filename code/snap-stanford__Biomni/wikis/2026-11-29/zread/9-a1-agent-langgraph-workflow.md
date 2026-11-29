

The A1 agent (`biomni.agent.a1.A1`) is Biomni's general-purpose biomedical problem-solving agent, orchestrated as a **LangGraph `StateGraph`**. Rather than a linear chain, A1 implements a cyclical reasoning-and-execution loop in which an LLM node (`generate`) emits either executable code or a final solution, and a sandbox node (`execute`) returns observations that feed back into the loop until termination. This page dissects the graph topology, the state contract, node internals, routing logic, and the two public entry points (`go` / `go_stream`). For the prompt engineering behind these nodes, see [Prompt Design and Self-Critique](12-prompt-design-and-self-critique); for sandbox mechanics, see [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts).

Sources: [a1.py](biomni/agent/a1.py#L14-L15), [a1.py](biomni/agent/a1.py#L51-L56)

## Graph Topology and State Contract

The entire workflow is defined inside `configure()`, which constructs a `StateGraph(AgentState)` with three possible nodes and compiles it into `self.app`. The state contract is deliberately minimal — a single `TypedDict` carrying the full conversation transcript plus a routing hint:

| Field | Type | Role |
|---|---|---|
| `messages` | `list[BaseMessage]` | Append-only transcript of `HumanMessage` / `AIMessage` (system prompt is injected per-call, not stored) |
| `next_step` | `str \| None` | Routing signal set by `generate` / `self_critic`; values are `"execute"`, `"generate"`, or `"end"` |

The graph is wired with one unconditional edge and conditional edges: `START → generate`, `execute → generate`, and a conditional fan-out from `generate` resolved by `routing_function`. A `MemorySaver` checkpointer is attached post-compilation, enabling the fixed thread identity (`thread_id: 42`) used at invocation time. The `recursion_limit` of 500 effectively caps the number of loop iterations per run.

```mermaid
flowchart TD
    S([START]) --> G["generate<br/>LLM invoke + tag parsing"]
    G -- "next_step == execute" --> E["execute<br/>Python / R / Bash sandbox"]
    E --> G
    G -- "next_step == generate<br/>(think-only turn)" --> G
    G -- "next_step == end" --> T([END])
    style G fill:#e8f0fe,stroke:#1a73e8
    style E fill:#e6f4ea,stroke:#188038
    style T fill:#fce8e6,stroke:#d93025
```

Sources: [a1.py](biomni/agent/a1.py#L51-L53), [a1.py](biomni/agent/a1.py#L1606-L1643), [a1.py](biomni/agent/a1.py#L1773-L1784)

## The `generate` Node: LLM Invocation and Tag-Protocol Parsing

The `generate` node is the decision-making core. It reconstructs the full message list as `[SystemMessage(self.system_prompt)] + state["messages"]` on every turn — meaning the system prompt is never persisted in state, only re-injected, which allows it to be swapped per-query by retrieval. For GPT/OpenAI models, an extra instruction is appended forcing XML-tag usage over markdown fences. After the LLM responds, the node performs defensive normalization: Responses-API content blocks (lists of dicts) are flattened to text, and unclosed `<execute>`, `<solution>`, or `<think>` tags are auto-repaired by appending the closing tag.

Parsing then follows a strict priority ladder that doubles as the routing logic:

| Priority | Pattern matched | `next_step` | Outcome |
|---|---|---|---|
| 1 | `<solution>...</solution>` | `"end"` | Answer accepted, loop terminates |
| 2 | `<execute>...</execute>` (or markdown fence fallback if no solution present) | `"execute"` | Code handed to sandbox |
| 3 | `<think>...</think>` only | `"generate"` | Reasoning-only turn, loop self-continues |
| 4 | No tags at all | — | Parsing-error recovery path |

The recovery path counts prior correction attempts by scanning the transcript for the correction boilerplate; after **two** failed retries the conversation is force-terminated with an explanatory `AIMessage`, preventing infinite correction loops. Note that code-fence fallback is intentionally asymmetric — a ` ```python ` block is treated as `<execute>` only when no `<solution>` is present, a pragmatic accommodation for models that ignore the XML protocol.

Sources: [a1.py](biomni/agent/a1.py#L1381-L1469)

## The `execute` Node: Polyglot Sandbox Dispatch

The `execute` node re-extracts code from the last AI message and dispatches it to one of three backends based on source markers, all wrapped in `run_with_timeout` using the constructor's `timeout_seconds` (10-minute default). Results are truncated to 10,000 characters before re-entering the transcript, wrapped in `<observation>` tags and appended as an `AIMessage` — an unusual but deliberate choice so observations visually and structurally resemble agent output in logs.

| Code marker | Backend | Execution path |
|---|---|---|
| `#!R`, `# R code`, `# R script` | R runtime | `run_with_timeout(run_r_code, [r_code], timeout)` |
| `#!BASH`, `#!CLI`, `# Bash script` | Shell | `run_with_timeout(run_bash_script, [script], timeout)` |
| *(none — default)* | Python REPL | `run_with_timeout(run_python_repl, [code], timeout)` |

Before Python dispatch, the node clears captured matplotlib plots, injects registered custom functions into the REPL namespace (via `builtins._biomni_custom_functions`, set by `add_tool`), and after execution harvests any newly captured plots into an `_execution_results` log keyed by the triggering message and timestamp — this is what later powers step-by-step Markdown report generation with embedded images.

Sources: [a1.py](biomni/agent/a1.py#L1471-L1553), [a1.py](biomni/agent/a1.py#L316-L335)

## Self-Critic Topology Variant

Calling `configure(self_critic=True, test_time_scale_round=N)` rewrites the graph's exit path. Instead of routing `end` directly to `END`, the `generate` node routes to a third node, `self_critic`, which gates termination behind N rounds of harsh self-evaluation. The critic node invokes the LLM with a feedback prompt referencing the original user task, appends the critique as a `HumanMessage` ("Wait... this is not enough to solve the task..."), and sends the agent back to `generate` — until `critic_count` reaches `test_time_scale_round`, at which point `next_step` becomes `"end"`. The counter is reset in every `go()` invocation, making the budget per-query rather than per-agent.

```mermaid
flowchart TD
    G["generate"] -- "execute" --> E["execute"] --> G
    G -- "generate" --> G
    G -- "end" --> SC["self_critic<br/>critique + feedback injection"]
    SC -- "count < rounds" --> G
    SC -- "budget exhausted" --> T([END])
    style SC fill:#fff4e5,stroke:#e8710a
    style G fill:#e8f0fe,stroke:#1a73e8
```

> [!TIP]
> The two topologies share node implementations but differ only in edge wiring — `routing_function`'s `path_map` maps `"end"` to `self_critic` or `END` depending on the flag. This means toggling test-time scaling requires no node changes, just `configure()` re-invocation (which also regenerates the system prompt with critic-aware instructions).

Sources: [a1.py](biomni/agent/a1.py#L1555-L1604), [a1.py](biomni/agent/a1.py#L1613-L1629), [a1.py](biomni/agent/a1.py#L1146-L1149)

## Entry Points: `go()` and `go_stream()`

Both entry points follow an identical pre-flight sequence: reset `critic_count`, store `self.user_task`, and — if `use_tool_retriever` was enabled at construction — run `_prepare_resources_for_retrieval(prompt)` and rewrite the system prompt with only the query-relevant subset of tools, datasets, libraries, and know-how documents. Retrieval itself uses the agent's own LLM via `retriever.prompt_based_retrieval(prompt, resources, llm=self.llm)` rather than a separate embedding model, scoring four resource pools in one pass.

Invocation then streams the compiled graph with `stream_mode="values"`, yielding the full state after each super-step. The config pins `recursion_limit: 500` and a constant `thread_id: 42` (required because the `MemorySaver` checkpointer makes `configurable.thread_id` mandatory). `go()` accumulates `pretty_print`-ed messages into `self.log` and returns `(log, final_content)`; `go_stream()` is a generator yielding `{"output": out}` per step for real-time UIs, e.g. the Gradio interface.

| Aspect | `go()` | `go_stream()` |
|---|---|---|
| Return type | `(self.log, str)` tuple | `Generator[dict]` yielding `{"output": ...}` |
| Retrieval pre-step | Yes (if enabled) | Yes (if enabled) |
| Report state | Stores `_conversation_state` for Markdown/PDF export | Same |
| Typical consumer | CLI / batch / evaluation harness | Gradio web interface |

> [!TIP]
> Because `thread_id` is hardcoded to 42 and the `MemorySaver` persists across invocations, successive `go()` calls on the same agent instance append to the same logical thread — but since `inputs` always carries a fresh single-message list, each query effectively starts a new conversation branch rather than continuing prior context. Treat each `go()` as an independent session.

Sources: [a1.py](biomni/agent/a1.py#L1646-L1757), [a1.py](biomni/agent/a1.py#L1759-L1827)

## Retrieval-Augmented Prompt Injection

`_prepare_resources_for_retrieval` assembles candidate pools from four sources: the `ToolRegistry` (built from `module2api`), files on disk under `data_lake/` (descriptions resolved from `data_lake_dict`), `library_content_dict` (Python/R/software packages), and `KnowHowLoader` summaries. After LLM-scored selection, `update_system_prompt_with_selected_resources` regenerates the system prompt with `is_retrieval=True`, which changes the intro phrasing ("Based on your query, I've identified...") and tightens the import instructions. Custom resources added via `add_tool` / `add_data` / `add_software` are prioritized in a dedicated highlighted section of the prompt. This design keeps the base graph topology static while varying only the system prompt — a clean separation between *control flow* (LangGraph) and *knowledge scope* (prompt content).

Sources: [a1.py](biomni/agent/a1.py#L1646-L1757), [a1.py](biomni/agent/a1.py#L1829-L1899), [a1.py](biomni/agent/a1.py#L1246-L1257)

## Position in the Architecture

The A1 workflow is the composition point of several subsystems documented elsewhere: the LLM instance is obtained through the provider abstraction `get_llm()` with stop sequences `["</execute>", "</solution>"]` tuned to the tag protocol (see [LLM Provider Abstraction](21-llm-provider-abstraction)); the `ToolRetriever` and `ToolRegistry` are covered in [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection); and the `react.py` module offers an alternative streaming ReAct loop outside LangGraph (see [ReAct Reasoning Loop](10-react-reasoning-loop)). The base system prompt mandates a plan-checklist discipline (numbered `[ ]` / `[✓]` / `[✗]` steps) that makes the graph's internal loop observable in the agent's own output — a debugging aid worth knowing when tracing long runs.

Sources: [a1.py](biomni/agent/a1.py#L197-L204), [a1.py](biomni/agent/a1.py#L1102-L1143)

**Where to go next**: For the node-level prompt contracts and critic prompt wording, continue to [Prompt Design and Self-Critique](12-prompt-design-and-self-critique). For timeout enforcement, REPL isolation, and output truncation internals, see [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts). To understand how the retrieval pre-step selects tools and datasets, read [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection).