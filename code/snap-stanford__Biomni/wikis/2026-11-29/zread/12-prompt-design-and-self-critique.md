

This page dissects how Biomni's agents construct their reasoning context and police the quality of their own outputs. Prompting in Biomni is not a static string — it is a **layered, dynamically assembled artifact** that changes with retrieval results, custom resources, and model provider, and it is paired with a closed-loop **self-critique mechanism** that re-opens a "finished" solution for harsh review. We examine two distinct implementations: the A1 agent's `LangGraph`-based prompt composition with test-time self-critique, and the lighter-weight `react` agent's modular prompt modifiers. All evidence is drawn from the agent source files.

## The Layered Anatomy of the A1 System Prompt

The A1 agent builds its system prompt through a single pipeline — `_generate_system_prompt` — that stitches independent semantic layers into one prompt. The composition follows a deliberate priority order: identity and behavioral rules first, then user-injected custom resources (highlighted as mandatory first-choice), and finally the general environment catalog (tools, data lake, software libraries). This ordering is an explicit attention-management strategy: the `PRIORITY CUSTOM RESOURCES` block instructs the model to "PRIORITIZE using these resources" and "Always consider these FIRST", while emoji anchors (📚 know-how, 🔧 tools, 📊 data, ⚙️ software) segment the prompt into visually scannable sections.

The assembly flow looks like this:

```mermaid
flowchart TD
    A[Base Prompt<br/>identity + checklist plan + tag protocol] --> B{self_critic enabled?}
    B -- yes --> C[Append human-feedback<br/>anticipation clause]
    B -- no --> D[Keep base only]
    C --> E[Append PROTOCOL<br/>GENERATION instructions]
    D --> E
    E --> F{Custom resources<br/>exist?}
    F -- yes --> G[Insert PRIORITY CUSTOM<br/>RESOURCES block<br/>know-how / tools / data / software]
    F -- no --> H[Skip]
    G --> I[Append Environment Resources<br/>function dict + data lake + libraries]
    H --> I
    I --> J{Retrieval mode?}
    J -- is_retrieval --> K[Query-aware intros<br/>+ mandatory import instruction]
    J -- initial --> L[General intros]
    K --> M[format &#40;**format_dict&#41;<br/>final system prompt]
    L --> M
```

Two compositional details deserve attention. First, **know-how documents are injected in full** into the initial system prompt — not as retrieval placeholders — with an explicit instruction that the documents are "ALREADY AVAILABLE in your context" and require no separate retrieval step, eliminating a common failure mode where models hallucinate a lookup ritual. Second, the intro sentences adapt to context: in post-retrieval mode the intros become query-aware ("Based on your query, I've identified the following most relevant functions...") and a mandatory import instruction is injected, whereas the initial prompt uses generic guidance.

Sources: [a1.py](biomni/agent/a1.py#L1097-L1143), [a1.py](biomni/agent/a1.py#L1145-L1210), [a1.py](biomni/agent/a1.py#L1213-L1257), [a1.py](biomni/agent/a1.py#L1285-L1287), [a1.py](biomni/agent/a1.py#L1351-L1378)

## Behavioral Contract: Checklists, Tags, and Language Markers

The base prompt encodes a precise behavioral contract that goes far beyond a persona statement. It mandates a **visible, self-maintaining plan** rendered as a checkbox checklist (`1. [ ]`, `1. [✓]`, `1. [✗]` with failure reasons) that must be re-displayed after every step — effectively converting the model's internal plan into an inspectable progress artifact. It then defines a strict turn structure: reasoning first, followed by exactly one of two actions. Either execute code inside `<execute>...</execute>` (with `#!R` and `#!BASH` markers dispatching to R and shell runtimes), or emit a final answer inside `<solution>...</solution>`. The "EITHER... Not both at the same time" constraint, combined with "No empty messages", gives the parser an unambiguous state machine to route on.

| Element | Syntax | Runtime Effect |
|---|---|---|
| Python execution | `<execute> print(...) </execute>` | Routed to Python REPL |
| R execution | `<execute> #!R\n... </execute>` | R marker stripped, run via `run_r_code` |
| Bash / CLI | `<execute> #!BASH\n... </execute>` | Run via `run_bash_script` |
| Final answer | `<solution> ... </solution>` | Triggers `end` routing |
| Observation injection | `<observation>...</observation>` | Environment output appended as message |
| Generation stops | — | LLM initialized with `stop_sequences=["</execute>", "</solution>"]` |

One subtle but consequential choice: the LLM is constructed with `stop_sequences=["</execute>", "</solution>"]`, so generation halts at the closing tag rather than continuing to hallucinate post-action text. On the environment side, observations are wrapped in `<observation>` tags and **truncated to 10,000 characters** ("The output is too long to be added to context..."), protecting the context window from long tool outputs while telling the model explicitly that truncation occurred.

Sources: [a1.py](biomni/agent/a1.py#L1101-L1143), [a1.py](biomni/agent/a1.py#L197-L199), [a1.py](biomni/agent/a1.py#L1477-L1517), [a1.py](biomni/agent/a1.py#L1521-L1551)

## Parsing Resilience: Prompt-Level Self-Correction

Because the tag protocol is a convention (not a native function-calling API), the `generate` node implements a defensive parsing layer that repairs and enforces the contract at runtime. Before regex routing, unclosed tags are auto-terminated (`<execute>` without `</execute>` gets the closer appended). For GPT-family models, an extra suffix is appended to the system prompt warning against markdown code fences; as a fallback, a fenced code block with no `<solution>` present is *promoted* to an `<execute>` match.

When the model violates the contract entirely (no recognizable tags), the agent doesn't fail silently — it injects a corrective `HumanMessage`: *"Each response must include thinking process followed by either <execute> or <solution> tag. But there are no tags in the current response. Please follow the instruction, fix and regenerate the response again."* and routes back to `generate`. This correction loop is bounded: after **two** failed correction attempts, the conversation terminates with an explanatory message, preventing infinite re-prompt spirals. This is prompt-based error recovery with an explicit retry budget — a pattern intermediate between naive re-asking and hard failure.

```mermaid
stateDiagram-v2
    [*] --> generate
    generate --> execute : <execute> parsed
    generate --> generate : no tags → inject correction<br/>(max 2 retries)
    generate --> self_critic : <solution> parsed
    execute --> generate : <observation> appended
    self_critic --> generate : critic_count < test_time_scale_round<br/>feedback injected
    self_critic --> [*] : budget exhausted
```

> [!TIP]
> The stop-sequences initialization (`["</execute>", "</solution>"]`) works together with the auto-repair logic: the LLM never *emits* a closing tag (it stops before it), so the parser's "append missing closer" branch is the mechanism that actually completes well-formed blocks. Reading the stop sequences and the repair logic together is essential to understanding the tag lifecycle.

Sources: [a1.py](biomni/agent/a1.py#L1381-L1469), [a1.py](biomni/agent/a1.py#L1428-L1433), [a1.py](biomni/agent/a1.py#L1447-L1468)

## The Self-Critic Node: Test-Time Scaling as a Prompt Loop

A1's self-critique is implemented as a **conditional graph node**, not a prompt suffix. When the agent is constructed with `configure(self_critic=True, test_time_scale_round=N)`, the workflow rewires: what would normally be the terminal transition after a `<solution>` is redirected into a `self_critic` node, which loops back to `generate` until an iteration budget is spent.

The critic itself is a fresh LLM invocation over the full message history, prompted with a short but sharply-phrased instruction:

> *"Examine the previous executions, reasoning, and solutions. Critic harshly on what could be improved? Be specific and constructive. Think hard what are missing to solve the task. No question asked, just feedbacks."*

The critic's output is then re-injected into the conversation as a **user-role message** with a deliberately provocative frame: *"Wait... this is not enough to solve the task. Here are some feedbacks for improvement: ..."*. Framing critique as user pushback (rather than system meta-commentary) exploits the model's stronger compliance with direct user dissatisfaction. A `critic_count` counter — reset to zero at the start of every `go()` run — enforces the `test_time_scale_round` budget, after which `routing_function_self_critic` routes to `END`.

The companion base-prompt clause (appended when `self_critic=True`) prepares the generator for this loop: *"You may or may not receive feedbacks from human. If so, address the feedbacks by following the same procedure of multiple rounds of thinking, execution, and then coming up with a new solution."* Together, the anticipation clause and the injected "not enough" message form a coherent revision protocol.

| Self-Critique Component | Implementation | Design Rationale |
|---|---|---|
| Critic prompt | Harsh-review instruction, "no questions, just feedbacks" | Forces actionable output, blocks interrogative dead-ends |
| Feedback delivery | `HumanMessage`: "Wait... this is not enough to solve the task." | User-pushback framing drives stronger revision behavior |
| Budget control | `critic_count < test_time_scale_round`, reset per `go()` | Bounded test-time compute scaling |
| Graph rewiring | `end` edge → `self_critic` node instead of `END` | Zero prompt-cost enablement; purely topological |
| Generator preparation | "You may or may not receive feedbacks from human..." clause | Pre-arms revision behavior in base prompt |

> [!TIP]
> The self-critic is pure **test-time scaling**: `test_time_scale_round` trades extra inference passes for answer refinement without touching model weights or tools. Setting it to 0 yields the plain generate→execute→end loop; note that enabling `self_critic=True` with the default `test_time_scale_round=0` rewires the graph but the critic immediately exhausts its budget, so both parameters must be set for the loop to engage.

Sources: [a1.py](biomni/agent/a1.py#L1145-L1149), [a1.py](biomni/agent/a1.py#L1289-L1298), [a1.py](biomni/agent/a1.py#L1555-L1643), [a1.py](biomni/agent/a1.py#L1766-L1774)

## The ReAct Agent: Modular Prompt Modifiers

The standalone `react` agent takes a different architectural stance: instead of one compositional prompt builder, its `configure()` method accepts five boolean flags — `plan`, `reflect`, `data_lake`, `react_code_search`, `library_access` — and **selects a prompt modifier variant** from a small decision matrix, then optionally appends resource catalog blocks. This is prompt design as combinatorial configuration: each flag independently contributes a semantic fragment, and the fragments concatenate into the final system prompt.

The plan/reflect matrix implements graduated reasoning depth:

| plan | reflect | Prompt Modifier Behavior |
|---|---|---|
| ✗ | ✗ | Persona only: "helpful biologist and expert geneticist" — plain tool loop |
| ✓ | ✗ | Adds **Research Plan and Status** discipline: track high-level plan, completed/in-progress steps, and per-step conclusions; only record results "directly confirmed by the previous observation" |
| ✗ | ✓ | Adds per-round **reflection**: after each tool use, interpret the observation's meaning; on errors, diagnose cause and debugging strategy |
| ✓ | ✓ | Full combination: plan bookkeeping + per-round reflection + fallback code-writing guidance |

Two further modifiers extend the prompt with environment knowledge. `data_lake=True` appends the data lake path plus the full dataset catalog with descriptions (so the model can write exploratory code against it), and `library_access=True` appends the software library catalog with an explicit "Don't forget the import statement" reminder. A special `react_code_search=True` mode bypasses the matrix entirely and swaps the toolset down to just `run_python_repl` and `search_google` with a minimal two-tool prompt — a stripped profile for code-search evaluation workloads.

Unlike A1's persistent `self.system_prompt` string, the react agent re-injects the system prompt as a fresh `SystemMessage` on every `call_model` invocation inside its LangGraph agent — the prompt is reconstructed at the head of each message list rather than stored in state. Critique here is architecturally lighter than A1's: `reflect` embeds the reflective step *inside the generation prompt* per round, whereas A1's self-critic is a separate LLM call evaluating whole solutions.

Sources: [react.py](biomni/agent/react.py#L166-L216), [react.py](biomni/agent/react.py#L218-L254), [react.py](biomni/agent/react.py#L268-L282)

## Summary: Two Philosophies of Prompt Control

A1 and react embody two coherent design points on the prompt-engineering spectrum. **A1** uses a monolithic composition pipeline with defensive parsing, tag-based state routing, bounded self-correction, and an explicit critic node — maximizing reliability for long, multi-step biomedical problem solving, at the cost of prompt bulk (full know-how content always in context). **react** uses combinatorial modifiers with reflection folded into generation — minimizing machinery for simpler tool loops. Both share the same underlying insight: the prompt is a *control surface* for the reasoning loop, and features like planning checklists, priority highlighting, and critique injection are graph-level behaviors expressed in prose.

| Dimension | A1 Agent | react Agent |
|---|---|---|
| Prompt construction | Layered builder (`_generate_system_prompt`) | Flag-selected modifier variants |
| Plan representation | Visible checkbox checklist, updated per step | "Research Plan and Status" prose tracking |
| Reflection | Separate critic node + injected feedback | In-prompt per-round reflection instruction |
| Output contract | `<execute>`/`<solution>` tags + stop sequences | Native LangChain tool-call bindings |
| Error recovery | Auto-repair + corrective re-ask (budget 2) | Tool-node try/except returning error JSON |
| Resource grounding | Priority custom block + full know-how injection | Optional data lake / library catalog append |

To continue through the agent framework, the natural next steps are the workflow mechanics underlying these prompts — see [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) for graph topology details, [ReAct Reasoning Loop](10-react-reasoning-loop) for the tool-cycle implementation, and [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts) for how executed code is isolated. For how the resources referenced inside these prompts get selected, proceed to [Tool Registry and Descriptions](13-tool-registry-and-descriptions) and [Know-How Library Retrieval](19-know-how-library-retrieval).
