

Biomni is a general-purpose biomedical AI agent that autonomously executes research tasks—CRISPR screen planning, scRNA-seq annotation, ADMET prediction—by fusing LLM reasoning with retrieval-augmented planning and code-based execution. This page maps the repository's architectural landscape: the layers, the core components within them, and how a natural-language query travels through the system. It is the entry point to the Deep Dive section; each subsystem examined here gets its own dedicated page downstream.

![Biomni Logo](<snap-stanford/Biomni>/blob/main/figs/biomni_logo.png?raw=true)

Sources: [README.md](README.md#L25-L30), [a1.py](biomni/agent/a1.py#L57-L81)

## Design Philosophy: Agentic TAO

Biomni's architecture decomposes around a single principle: the agent should **Think** (LLM reasoning), **Act** (tool and code execution), and **Observe** (environment feedback) in a controlled loop. Everything in the repository serves this triad:

- **Think** is powered by a provider-agnostic LLM abstraction and a dynamically generated system prompt containing tool schemas, data lake catalogs, software library descriptions, and know-how documents.
- **Act** is implemented through a sandboxed code execution loop supporting Python, R, and Bash, plus a registry of domain-specific biomedical tools (genomics, immunology, pharmacology, and more) that can be extended with custom functions or external MCP servers.
- **Observe** feeds execution results back into the conversation state until the model emits a final solution.

The public API surface is deliberately minimal—two lines of Python instantiate the full system—while the internals orchestrate hundreds of tools and gigabytes of data.

```python
from biomni.agent import A1

agent = A1(path='./data', llm='claude-sonnet-4-20250514')
agent.go("Plan a CRISPR screen to identify genes that regulate T cell exhaustion")
```

Sources: [README.md](README.md#L135-L149), [a1.py](biomni/agent/a1.py#L1381-L1469)

## High-Level Architecture

The repository follows a four-layer architecture. Dependencies flow strictly downward: the agent layer orchestrates everything; the tool and knowledge layers supply capabilities; the infrastructure layer provides configuration and LLM access.

```mermaid
graph TB
    subgraph "Interface Layer"
        GO["A1.go() entry point"]
        UI["Gradio Web UI<br/>(streaming chat history)"]
    end

    subgraph "Agent Orchestration Layer"
        A1["A1 Agent<br/>(biomni/agent/a1.py)"]
        LG["LangGraph StateGraph<br/>generate ⇄ execute loop"]
        SP["System Prompt Generator<br/>(tools + data + libraries + know-how)"]
    end

    subgraph "Tool & Retrieval Layer"
        TR["ToolRegistry<br/>(schema-validated catalog)"]
        RTV["ToolRetriever<br/>(LLM prompt-based selection)"]
        DOM["Domain Tool Library<br/>(genomics, immunology, pharma...)"]
        MCP["MCP Integration<br/>(external tool servers)"]
    end

    subgraph "Knowledge & Environment Layer"
        KH["KnowHowLoader<br/>(best-practice documents)"]
        DL["Data Lake<br/>(S3 auto-download, ~11GB)"]
        SW["Software Library Catalog"]
    end

    subgraph "Infrastructure Layer"
        CFG["BiomniConfig<br/>(dataclass + env overrides)"]
        LLM["get_llm()<br/>(provider abstraction)"]
        UTIL["utils.py<br/>(parsing, timeouts, execution)"]
    end

    PROVIDERS["LLM Providers<br/>Anthropic / OpenAI / Azure / Ollama<br/>Gemini / Bedrock / Groq / Custom"]

    GO --> A1
    UI --> A1
    A1 --> LG
    A1 --> SP
    A1 --> TR
    A1 --> RTV
    A1 --> KH
    A1 --> DL
    TR --> DOM
    TR --> MCP
    A1 --> LLM
    A1 --> CFG
    LLM --> PROVIDERS
    LG --> UTIL
```

Sources: [a1.py](biomni/agent/a1.py#L17-L44), [tool_registry.py](biomni/tool/tool_registry.py#L6-L30), [retriever.py](biomni/model/retriever.py#L8-L26)

> [!TIP]
> The four layers are enforced by import direction, not by packaging. `biomni/agent/a1.py` imports from `biomni.config`, `biomni.llm`, `biomni.model.retriever`, `biomni.tool.tool_registry`, and `biomni.know_how`—but none of those modules import the agent. This one-way dependency makes the agent layer the single integration point, which is why nearly all extension methods (`add_tool`, `add_mcp`, `add_data`, `add_software`) live on the `A1` class.

## Repository Structure at a Glance

The directory tree mirrors the layer model exactly. The `biomni/` package is the runtime system; `biomni_env/` supplies the massive conda environment (the project warns the software environment is "massive"); `tutorials/` and `tests/` are user-facing adjuncts.

| Directory | Layer | Role |
|---|---|---|
| `biomni/agent/` | Agent Orchestration | A1 agent, LangGraph workflow, ReAct variant, env collections |
| `biomni/tool/` | Tool & Retrieval | ~20 domain tool modules, registry, protocols, schema DB |
| `biomni/model/` | Tool & Retrieval | Tool retriever |
| `biomni/know_how/` | Knowledge | Protocol guides (sgRNA design, single-cell annotation) |
| `biomni/eval/`, `biomni/task/` | Evaluation | Biomni-Eval1 benchmark harness, task definitions |
| `biomni/config.py`, `biomni/llm.py`, `biomni/utils.py` | Infrastructure | Configuration, provider abstraction, execution utilities |
| `biomni_env/` | Environment | setup.sh, conda YAMLs, R packages, CLI tool installers |
| `biomni/env_desc.py` / `env_desc_cm.py` | Knowledge | Data lake + library catalogs (academic vs. commercial mode) |
| `docs/`, `tutorials/` | Documentation | Sphinx source, MCP/cloning/lab-robot examples |

Sources: [a1.py](biomni/agent/a1.py#L17-L22), [README.md](README.md#L36-L38)

## The Agent Orchestration Layer

The `A1` class (3,002 lines in `biomni/agent/a1.py`) is the system's conductor. Its `__init__` performs five setup duties in sequence: resolve defaults from `default_config`, select the dataset catalog (academic `env_desc` vs. commercial `env_desc_cm`), auto-download the data lake and benchmarks from S3 if missing, instantiate the LLM via `get_llm()`, and wire up the `ToolRegistry`, `ToolRetriever`, and `KnowHowLoader`.

```mermaid
sequenceDiagram
    participant U as User
    participant A1 as A1 Agent
    participant G as LLM (generate node)
    participant E as Sandbox (execute node)
    U->>A1: go("biomedical task")
    A1->>G: system_prompt + conversation
    G-->>A1: <think> reasoning + <execute> code
    A1->>E: run Python / R / Bash (timeout)
    E-->>A1: <observation> output
    A1->>G: append observation, continue
    Note over G,E: Loop repeats until...
    G-->>A1: <solution> final answer
    A1-->>U: formatted result (markdown/PDF)
```

The workflow is a LangGraph `StateGraph` over an `AgentState` TypedDict holding `messages` and `next_step`. The **generate** node invokes the LLM and parses three XML-style tags from the response: `<think>` (loop back to generation), `<execute>` (hand off to execution), `<solution>` (terminate). The node also repairs incomplete tags and corrects models that emit markdown code fences instead of execute tags—after two failed parse attempts it terminates gracefully rather than looping forever.

Sources: [a1.py](biomni/agent/a1.py#L51-L56), [a1.py](biomni/agent/a1.py#L82-L113), [a1.py](biomni/agent/a1.py#L1381-L1469), [a1.py](biomni/agent/a1.py#L2750-L2790)

## The Tool and Retrieval Subsystem

Biomni's tool surface is too large to fit in any prompt, so it is organized as a **catalog → retrieval → injection** pipeline. The `ToolRegistry` stores tool schemas (validated for `name`, `description`, `required_parameters`) in a flat list plus a pandas `document_df` for retrieval; persistence uses pickle. The `ToolRetriever` then performs LLM-based selection: it formats all available resources—tools, data lake items, software libraries, know-how docs—into a prompt and asks the model to return relevant indices per category.

| Component | Mechanism | Extension Point |
|---|---|---|
| Domain tool library | ~20 Python modules of biomedical APIs loaded via `module2api` | Add a function to a domain module |
| `ToolRegistry` | Schema validation + ID-indexed catalog + DataFrame | `register_tool()`, `save_registry()` |
| `ToolRetriever` | LLM prompt returns indices per resource category | Automatic; toggled by `use_tool_retriever` |
| Custom tools | `add_tool()` → LLM generates API schema → registry + builtins | `agent.add_tool(my_function)` |
| MCP servers | `add_mcp()` reads YAML config, wraps async MCP calls synchronously | `agent.add_mcp(config.yaml)` |

Every resource category follows the same dictionary pattern: a name→description mapping (`module2api`, `data_lake_dict`, `library_content_dict`) that `configure()` compiles into the system prompt. Adding a tool, dataset, or piece of software via the `add_*` methods updates the corresponding dictionary and immediately regenerates the prompt, keeping the agent's self-description in sync with reality.

Sources: [tool_registry.py](biomni/tool/tool_registry.py#L6-L34), [retriever.py](biomni/model/retriever.py#L14-L80), [a1.py](biomni/agent/a1.py#L225-L348), [a1.py](biomni/agent/a1.py#L350-L587)

> [!TIP]
> Custom functions registered through `add_tool()` are injected into `builtins._biomni_custom_functions` (a1.py L330-L335), not into a module namespace. This is why generated tool-call code can invoke custom functions by bare name inside the sandbox—the execution environment is Python's builtins, which every code block can see without imports.

## The Knowledge and Environment Layer

Three asset classes ground the agent in biomedical reality:

1. **Data Lake**: ~11GB of datasets mirrored on S3 (`biomni-release.s3.amazonaws.com`), auto-downloaded on first `A1` instantiation into `{path}/biomni_data/data_lake/`. Each file has a description from `env_desc.py` (or `env_desc_cm.py` in commercial mode, which filters out non-commercially licensed datasets and know-how).
2. **Know-How Library**: curated markdown protocol documents (e.g., sgRNA design guide, single-cell annotation) loaded by `KnowHowLoader`. Notably, *all* know-how documents are injected into the system prompt at configuration time, not retrieved on demand—best practices are always in context.
3. **Software Library Catalog**: descriptions of pre-installed scientific packages, letting the model write correct imports for the conda environment defined in `biomni_env/`.

Sources: [a1.py](biomni/agent/a1.py#L100-L113), [a1.py](biomni/agent/a1.py#L155-L193), [a1.py](biomni/agent/a1.py#L1351-L1366), [a1.py](biomni/agent/a1.py#L876-L896)

## The Infrastructure Layer

Two small modules carry disproportionate architectural weight:

**Configuration** (`config.py`) is a single dataclass, `BiomniConfig`, holding data path, timeout (600s default), model (`claude-sonnet-4-5` default), temperature, retrieval toggle, commercial mode, and custom-serving endpoints. Its `__post_init__` applies `BIOMNI_*` environment variable overrides, and a module-level `default_config` singleton feeds every constructor default across the codebase—`A1.__init__` resolves each `None` parameter from it before doing anything else.

**LLM abstraction** (`llm.py`) exposes one function, `get_llm()`, returning a LangChain `BaseChatModel`. Its notable behavior is *source auto-detection*: given no explicit provider, it infers one from the model name (`claude-*` → Anthropic, `gpt-*` → OpenAI, `azure-*` → AzureOpenAI, `gemini-*` → Gemini, Ollama-style names, Bedrock ARNs), falling back to `Custom` when a `base_url` is present. It even patches provider quirks—gpt-5 models get a subclass that strips the unsupported `stop` parameter.

| Setting | Default | Override Mechanism |
|---|---|---|
| `path` | `./data` | `BIOMNI_PATH` / `BIOMNI_DATA_PATH` env var |
| `timeout_seconds` | `600` | `BIOMNI_TIMEOUT_SECONDS` env var |
| `llm` | `claude-sonnet-4-5` | `BIOMNI_LLM` env var / constructor |
| `source` | auto-detected | `LLM_SOURCE` env var / constructor |
| `use_tool_retriever` | `True` | `BIOMNI_USE_TOOL_RETRIEVER` env var |
| `commercial_mode` | `False` | `BIOMNI_COMMERCIAL_MODE` env var |
| API keys | — | `.env` file / shell env vars (Anthropic, OpenAI, Gemini, Groq, Bedrock) |

Sources: [config.py](biomni/config.py#L12-L50), [config.py](biomni/config.py#L55-L99), [llm.py](biomni/llm.py#L9-L10), [llm.py](biomni/llm.py#L55-L95), [README.md](README.md#L76-L110)

## How a Query Flows End-to-End

Tracing `agent.go("Predict ADMET properties for this compound...")` through the architecture:

1. **Prompt assembly** — `configure()` merges tool schemas (minus the internal `run_python_repl`), data lake file listings with descriptions, software library names, and all know-how documents into one system prompt.
2. **Reasoning** — the generate node sends system prompt + conversation to the LLM; the model reasons in `<think>` and proposes analysis code in `<execute>`.
3. **Retrieval** — if `use_tool_retriever` is enabled, `ToolRetriever` narrows hundreds of candidate tools, datasets, and libraries down to a task-relevant subset before or during prompt construction.
4. **Execution** — the execute node detects the language (R via `#!R` shebang, Bash via `#!BASH`, else Python) and runs the code under `run_with_timeout` at the configured limit.
5. **Iteration** — observations append to the message state; the loop repeats until a `<solution>` tag appears or parse-error retries are exhausted.
6. **Delivery** — the answer is extracted, formatted (with markdown-to-PDF conversion available), and streamed through the Gradio interface when the web UI is active.

Sources: [a1.py](biomni/agent/a1.py#L1300-L1378), [a1.py](biomni/agent/a1.py#L1381-L1443), [a1.py](biomni/agent/a1.py#L1471-L1499)

## Where to Go Next

This page gave you the map; the following pages take you into the territory. The recommended progression mirrors the system's dependency order:

- **Agent internals** — Understand the workflow graph in depth: [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow), then the [ReAct Reasoning Loop](10-react-reasoning-loop) and [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts). For the prompt engineering behind step 1, see [Prompt Design and Self-Critique](12-prompt-design-and-self-critique).
- **Tool system** — Deep-dive the pipeline from step 3: [Tool Registry and Descriptions](13-tool-registry-and-descriptions), [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection), and [MCP External Tool Integration](17-mcp-external-tool-integration).
- **Assets and infrastructure** — The knowledge layer is covered in [Data Lake and Environment Catalog](18-data-lake-and-environment-catalog) and [Know-How Library Retrieval](19-know-how-library-retrieval); the infrastructure layer in [Configuration System Reference](20-configuration-system-reference) and [LLM Provider Abstraction](21-llm-provider-abstraction).
- **Hands-on** — If you'd rather run code first, return to [Quick Start](2-quick-start) or [Biomni 101 Notebook](4-biomni-101-notebook).
