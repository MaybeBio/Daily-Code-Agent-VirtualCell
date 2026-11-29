

Biomni-R0 is the project's first purpose-built reasoning model for biology. This page covers what the model is, how to serve it locally, how it wires into the A1 agent through the `Custom` LLM source, the recommended dual-LLM deployment pattern, and how it can be evaluated. It assumes familiarity with the A1 agent workflow covered in [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) and the provider layer covered in [LLM Provider Abstraction](21-llm-provider-abstraction).

## What Biomni-R0 Is

Biomni-R0 is described by the project as **the first reasoning model for biology**, built on a Qwen-32B base and trained with **reinforcement learning from agent interaction data**. Its design targets three capabilities that dominate agent workloads: tool use, multi-step reasoning, and complex biological problem-solving through **iterative self-correction** — the model learns the reason → act → observe → revise rhythm of the agent loop rather than only single-shot question answering. The public release is the Hugging Face checkpoint `biomni/Biomni-R0-32B-Preview`, and the design rationale is documented in the project's technical report at `biomni.stanford.edu/blog/biomni-r0-technical-report`.

| Attribute | Value |
|---|---|
| Model family | Biomni-R0 (first reasoning model for biology) |
| Base architecture | Qwen-32B |
| Training method | Reinforcement learning from agent interaction data |
| Design targets | Tool use, multi-step reasoning, iterative self-correction |
| Public checkpoint | `biomni/Biomni-R0-32B-Preview` (Hugging Face) |
| Recommended inference server | SGLang (OpenAI-compatible API) |
| Technical report | biomni.stanford.edu/blog/biomni-r0-technical-report |

Sources: [README.md](README.md#L275-L281)

## Deployment Architecture

Biomni-R0 is not served by a hosted API provider in the standard setup; instead you run it **locally behind SGLang**, which exposes an OpenAI-compatible HTTP endpoint. The launch command in the README starts the server on port 30000 with `--mem-fraction-static 0.8`, `--tp 2` (tensor parallelism across two GPUs), and `--trust-remote-code`, then injects model configuration via `--json-model-override-args`. The override enables **YaRN rope scaling** (`"rope_type": "yarn"`) anchored at `original_max_position_embeddings: 32768`, extending the usable context window beyond the base Qwen 32K positions — important because agent transcripts (tool schemas, observations, critique rounds) grow large quickly. Note that the serving example loads the weights from a local path (`RyanLi0802/Biomni-R0-Preview`), while the release page points to the `biomni/Biomni-R0-32B-Preview` checkpoint; consult the README command for the full argument list before adapting it.

The graph below shows the deployment topology. Prerequisites: rectangles are runtime components, solid arrows are OpenAI-compatible HTTP calls from the agent's reasoning loop, and the dashed arrow is the separate LLM channel used for database/retrieval queries (explained in the next section).

```mermaid
flowchart LR
    U["User task"] --> A1["A1 Agent<br/>(LangGraph reasoning loop)"]
    subgraph LOCAL["Local GPU host"]
        SG["SGLang server<br/>port 30000, tp=2<br/>YaRN context scaling"]
    end
    A1 -- "OpenAI-compatible call<br/>model=Biomni-R0-32B-Preview<br/>source=Custom" --> SG
    SG -- "generation stops at<br/>&lt;/execute&gt; / &lt;/solution&gt;" --> A1
    A1 -- "sandboxed code execution" --> SB["Tool sandbox"]
    A1 -.-> "database queries,<br/>retrieval" .-> CL["default_config LLM<br/>(e.g., Claude)"]
    A1 --> OUT["Final solution"]
```

Sources: [README.md](README.md#L284-L288), [llm.py](biomni/llm.py#L253-L270)

## Integrating R0 into the A1 Agent

The integration follows a **dual-LLM pattern**: agent reasoning runs on Biomni-R0, while every *non-agent* LLM call — database query construction, retrieval, indexing — stays on your hosted provider through `default_config`. In the recommended setup you set `default_config.llm = "claude-3-5-sonnet-20241022"` with `source = "Anthropic"` for the query path, then construct the agent with `A1(llm="biomni/Biomni-R0-32B-Preview", source="Custom", base_url="http://localhost:30000/v1", api_key="EMPTY")`. The constructor parameters exist for exactly this purpose: `A1.__init__` accepts `llm`, `source`, `base_url`, and `api_key`, falling back to `default_config` values for anything unspecified and defaulting `api_key` to `"EMPTY"` — which is why a local SGLang server needs no real key. The agent even prints both channels at startup, labeling `default_config` as the *database LLM* and constructor overrides as the *agent LLM*, so you can visually confirm the split took effect.

| Role | Configured via | Typical model | Used for |
|---|---|---|---|
| Agent reasoning | `A1(llm=..., source="Custom", base_url=...)` | Biomni-R0 | Plan / execute / self-critique loop, solution generation |
| Database & retrieval | `default_config.llm` + `default_config.source` | Claude (or any provider) | Query payload generation, tool indexing, retrieval calls |

```python
from biomni.config import default_config
from biomni.agent import A1

# Database queries (indexes, retrieval, etc.) use default_config
default_config.llm = "claude-3-5-sonnet-20241022"
default_config.source = "Anthropic"

# Agent reasoning uses Biomni-R0 served via SGLang (OpenAI-compatible API)
agent = A1(
    llm="biomni/Biomni-R0-32B-Preview",
    source="Custom",
    base_url="http://localhost:30000/v1",
    api_key="EMPTY",
)

agent.go("Plan a CRISPR screen to identify genes regulating T cell exhaustion")
```

Sources: [README.md](README.md#L290-L309), [a1.py](biomni/agent/a1.py#L57-L98), [a1.py](biomni/agent/a1.py#L124-L147)

## Under the Hood: The Custom Source Path

When you pass `source="Custom"`, `get_llm()` in `biomni/llm.py` instantiates a LangChain `ChatOpenAI` client pointed at your `base_url` — the code comment states explicitly that this branch exists for **custom LLM serving such as SGLang, which must expose an OpenAI-compatible API**. The branch asserts that `base_url` is provided, fixes `max_tokens=8192` for every completion, and forwards `api_key` verbatim (falling back to the literal string `"EMPTY"` when unset). Two details from A1's construction matter for R0 specifically: the agent requests generation with **stop sequences `"</execute>"` and `"</solution>"`**, which are the protocol tags bounding each code-execution round and the final answer in the reasoning loop — so generation halts server-side the moment R0 emits a complete tool block, and the sandbox takes over; and any *unspecified* parameter is filled from `default_config`, meaning an env-var-based setup (`BIOMNI_LLM`, `BIOMNI_SOURCE`, `BIOMNI_CUSTOM_BASE_URL`, `BIOMNI_CUSTOM_API_KEY`) can fully express the same dual-LLM topology without code changes.

> [!TIP]
> Do not omit `source="Custom"` and `base_url` casually: `get_llm()`'s auto-detection matches `"biomni/Biomni-R0-32B-Preview"` against its open-source heuristics — any model containing `/` or `qwen` resolves to the **Ollama** adapter before the `Custom` branch is considered. `Custom` is only auto-selected when a `base_url` is present; otherwise R0 would silently route to a local Ollama runtime that doesn't have the checkpoint.

| Setting | Location | Purpose | Value for R0 setup |
|---|---|---|---|
| `llm` | `A1(...)` constructor | Agent reasoning model | `biomni/Biomni-R0-32B-Preview` |
| `source` | `A1(...)` constructor | Provider adapter selection | `"Custom"` |
| `base_url` | `A1(...)` or `BIOMNI_CUSTOM_BASE_URL` | SGLang endpoint | `http://localhost:30000/v1` |
| `api_key` | `A1(...)` or `BIOMNI_CUSTOM_API_KEY` | Placeholder for local serving | `"EMPTY"` (implicit default) |
| `max_tokens` | fixed in `Custom` branch | Completion cap | `8192` |
| Stop sequences | fixed in `A1` | End of execute/solution turns | `</execute>`, `</solution>` |
| `default_config.llm` / `source` | global config | Database + retrieval channel | Claude / `Anthropic` |

Sources: [llm.py](biomni/llm.py#L253-L270), [llm.py](biomni/llm.py#L53-L54), [llm.py](biomni/llm.py#L73-L89), [a1.py](biomni/agent/a1.py#L197-L204), [config.py](biomni/config.py#L71-L76)

## Evaluating Biomni-R0

Evaluation can proceed on two levels, both already supported in the codebase. **Agent-level evaluation** uses the `BiomniEval1` harness, which loads 433 instances across 10 biological reasoning tasks from the Hugging Face dataset `biomni/Eval1`, indexes them by `(task_name, task_instance_id)`, and scores any submitted answer with task-specific reward functions in `[0.0, 1.0]` — mostly exact-match checks (gene names uppercased and compared, variants string-compared, multiple-choice letters compared case-insensitively). Plug an A1 agent running on R0 into this harness to measure end-to-end tool-use performance; the benchmark structure, tasks, and usage are detailed in [Biomni-Eval1 Benchmark](22-biomni-eval1-benchmark). **Direct-QA evaluation** bypasses tools entirely via the `qa_llm` wrapper, which instantiates any model through the same `get_llm()` layer and, in `lab_bench_reproduce` mode, prepends a *"Think step by step"* instruction before a single invoke — the minimal harness for probing R0's raw chain-of-thought behavior without the agent loop.

```mermaid
sequenceDiagram
    participant U as User
    participant A1 as A1 Agent
    participant R0 as SGLang (Biomni-R0)
    participant T as Tool sandbox
    participant Q as default_config LLM (queries)
    U->>A1: agent.go(task)
    loop Reason → Act → Self-correct
        A1->>R0: prompt + tool descriptions
        R0-->>A1: plan + execute block (stops at tag)
        A1->>T: run code with timeout
        A1->>Q: data/retrieval queries
        A1->>R0: observation + critique round
    end
    A1->>R0: consolidation request
    R0-->>A1: solution block (stops at tag)
    A1-->>U: answer + execution log
```

The sequence diagram prerequisites: R0 and the query LLM are independent HTTP targets; the loop is the RL-trained iterative self-correction rhythm the model was optimized for.

Sources: [biomni_eval1.py](biomni/eval/biomni_eval1.py#L14-L39), [biomni_eval1.py](biomni/eval/biomni_eval1.py#L41-L88), [qa_llm.py](biomni/agent/qa_llm.py#L6-L30), [README.md](README.md#L311-L332)

## Where to Go Next

To go deeper on the infrastructure behind this page, the natural progression is: [Biomni-Eval1 Benchmark](22-biomni-eval1-benchmark) for the full task catalog and scoring details, [LLM Provider Abstraction](21-llm-provider-abstraction) for how all eight sources (including `Custom`) are adapted, [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts) for what happens to the code blocks R0 emits, and [ReAct Reasoning Loop](10-react-reasoning-loop) for the reasoning protocol whose tags shape generation stops. If you instead want to contribute tooling or data that R0 can leverage at inference time, continue with [Contributing New Tools](24-contributing-new-tools) and [Adding Data and Software](25-adding-data-and-software).