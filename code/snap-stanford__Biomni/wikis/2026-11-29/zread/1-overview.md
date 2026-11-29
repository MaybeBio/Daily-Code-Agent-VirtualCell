

This page is the entry point to the Biomni documentation. It explains what Biomni is, how its major pieces fit together at an architectural level, and where to go next as you start using it. Everything here is introductory by design — deeper mechanics (the agent workflow, tool retrieval internals, evaluation benchmarks) live in the Deep Dive sections linked at the bottom.

![Biomni Logo](<https://github.com/snap-stanford/Biomni/blob/main/figs/biomni_logo.png?raw=true>)

## What is Biomni?

Biomni is a **general-purpose biomedical AI agent** designed to autonomously execute a wide range of research tasks across diverse biomedical subfields — from planning CRISPR screens and annotating single-cell RNA-seq data to predicting ADMET properties of compounds. Its core approach integrates three ingredients: cutting-edge **large language model (LLM) reasoning**, **retrieval-augmented planning**, and **code-based execution** ([README.md](README.md#L27-L30)).

In practice, you interact with Biomni through natural language. You initialize an agent and hand it a research task in plain English; the agent plans the work, selects appropriate tools and data, writes and runs code against those resources, and returns results with a full execution trace:

```python
from biomni.agent import A1

agent = A1(path='./data', llm='claude-sonnet-4-20250514')
agent.go("Plan a CRISPR screen to identify genes that regulate T cell exhaustion")
```

Sources: [README.md](README.md#L135-L149), [biomni/agent/a1.py](biomni/agent/a1.py#L56-L68)

## How Biomni Works: Architecture at a Glance

Before reading the diagram: a **LangGraph StateGraph** is a framework for building LLM workflows as directed graphs of steps (nodes) connected by conditional logic (edges). Biomni's `A1` agent is built on this foundation — each user query flows through a graph of reasoning and execution steps ([biomni/agent/a1.py](biomni/agent/a1.py#L14-L15), [biomni/agent/a1.py](biomni/agent/a1.py#L51-L56)).

When you call `agent.go("...")`, the following pipeline runs. The agent first consults a **ToolRetriever** that narrows down which of the available resources are relevant to your query, drawing from four resource categories: **tools**, the **data lake**, **software libraries**, and **know-how documents** ([biomni/model/retriever.py](biomni/model/retriever.py#L14-L24)). It then reasons with your configured LLM, writes Python code against the selected tools, and executes it in a sandboxed Python REPL.

```mermaid
flowchart TB
    User["👤 Researcher<br/>(natural language task)"] --> A1["🤖 A1 Agent<br/>(LangGraph StateGraph)"]
    A1 --> Retriever["🔎 ToolRetriever<br/>(selects relevant resources)"]
    Retriever --> TR["📋 ToolRegistry<br/>(schema-validated tool catalog)"]
    Retriever --> DL["🗄️ Data Lake<br/>(~11GB biomedical datasets)"]
    Retriever --> KH["📚 Know-How Library<br/>(protocols & best practices)"]
    Retriever --> LIB["📦 Software Libraries"]
    TR --> Reason["🧠 LLM Reasoning Loop"]
    KH --> Reason
    DL --> Reason
    LIB --> Reason
    Reason --> Sandbox["⚡ Code Execution Sandbox<br/>(Python REPL with timeout)"]
    Sandbox --> Result["📄 Results + Conversation Trace<br/>(PDF export supported)"]
    LLM["☁️ LLM Providers<br/>Anthropic · OpenAI · Azure · Gemini<br/>Bedrock · Groq · Ollama · Custom"] -.-> A1
    LLM -.-> Retriever
```

The components feeding the retriever come from distinct subsystems, each documented separately in the Deep Dive chapters. The **ToolRegistry** stores tools as validated records containing a name, description, and required parameters, indexed for retrieval ([biomni/tool/tool_registry.py](biomni/tool/tool_registry.py#L6-L18), [biomni/tool/tool_registry.py](biomni/tool/tool_registry.py#L32-L34)).

Sources: [biomni/agent/a1.py](biomni/agent/a1.py#L17-L44), [biomni/model/retriever.py](biomni/model/retriever.py#L14-L24)

## Repository Layout

The repository separates the installable Python package (`biomni/`) from environment provisioning (`biomni_env/`), documentation (`docs/`), and learning material (`tutorials/`). The package itself is organized into the six subsystems shown in the architecture diagram above:

```
Biomni/
├── biomni/                  # The installable Python package
│   ├── agent/               # A1 agent, ReAct loop, LangGraph workflow
│   ├── model/               # Tool retriever
│   ├── tool/                # 20+ domain tool libraries + registry + MCP
│   ├── know_how/            # Curated protocols & best-practice guides
│   ├── eval/                # Biomni-Eval1 benchmark harness
│   ├── llm.py               # Multi-provider LLM abstraction
│   ├── config.py            # Centralized configuration
│   └── env_desc.py          # Data lake & library catalogs
├── biomni_env/              # Conda environment + setup.sh provisioning
├── tutorials/               # Biomni 101 notebook + examples
├── docs/                    # Sphinx documentation source
└── tests/                   # Test suite
```

> [!TIP]
> The `biomni/tool/` directory contains one Python module per biomedical domain — `genomics.py`, `immunology.py`, `pharmacology.py`, and ~20 more. Each module holds tool functions that get registered into the ToolRegistry at agent startup, which is why one agent can span so many subfields.

Sources: [pyproject.toml](pyproject.toml#L1-L25), [biomni/agent/a1.py](biomni/agent/a1.py#L17-L22)

## Core Building Blocks

The following table maps each architectural component to its location in the codebase and its role. As a beginner, you only interact with the first two rows directly — everything else works behind the scenes.

| Component | Code Location | What It Does |
|---|---|---|
| **A1 Agent** | `biomni/agent/a1.py` | Main entry point; LangGraph workflow orchestrating reasoning and execution ([biomni/agent/a1.py](biomni/agent/a1.py#L56-L68)) |
| **ToolRetriever** | `biomni/model/retriever.py` | Selects relevant tools/data/know-how per query ([biomni/model/retriever.py](biomni/model/retriever.py#L8-L24)) |
| **ToolRegistry** | `biomni/tool/tool_registry.py` | Catalog of validated tool schemas, indexed for retrieval ([biomni/tool/tool_registry.py](biomni/tool/tool_registry.py#L6-L18)) |
| **Domain Tool Library** | `biomni/tool/*.py` | 20+ biomedical domains: genomics, immunology, pharmacology, lab automation, etc. (from repo structure) |
| **Know-How Library** | `biomni/know_how/` | Protocols and best practices, retrieved automatically when relevant ([README.md](README.md#L335-L343)) |
| **Data Lake** | `biomni/env_desc.py` | Curated biomedical datasets, ~11GB, auto-downloaded on first run ([README.md](README.md#L142-L153)) |
| **LLM Abstraction** | `biomni/llm.py` | Single interface across 8+ providers ([biomni/agent/a1.py](biomni/agent/a1.py#L74)) |
| **Configuration** | `biomni/config.py` | Centralized defaults with environment-variable overrides ([biomni/config.py](biomni/config.py#L12-L53)) |

Sources: [biomni/agent/a1.py](biomni/agent/a1.py#L17-L44), [biomni/config.py](biomni/config.py#L12-L53)

## Key Capabilities and Features

Biomni ships with a set of capabilities that extend the basic agent loop into a complete research platform.

**Multi-provider LLM support** means you are not locked into one vendor. The agent accepts a `source` parameter covering Anthropic, OpenAI, Azure OpenAI, Ollama, Gemini, Bedrock, Groq, and custom OpenAI-compatible endpoints ([biomni/agent/a1.py](biomni/agent/a1.py#L74)). API keys are configured via a `.env` file or shell environment variables ([README.md](README.md#L58-L128)).

**Biomni-R0** is the project's own reasoning model — built on Qwen-32B with reinforcement learning from agent interaction data, designed for tool use and multi-step biological reasoning, and served locally via SGLang ([README.md](README.md#L275-L282)).

**Biomni-Eval1** is the accompanying benchmark: 433 instances spanning 10 biological reasoning tasks, from GWAS causal gene identification to rare disease diagnosis ([README.md](README.md#L311-L323)).

**MCP integration** lets you attach external tool servers to the agent with a single call — `agent.add_mcp(config_path="./mcp_config.yaml")` ([README.md](README.md#L259-L272)).

**Gradio web interface** provides a no-code UI on port 7860 via `agent.launch_gradio_demo()`, with optional public sharing and access-code verification ([README.md](README.md#L166-L189)).

| Feature | How You Use It | Where Documented |
|---|---|---|
| Natural language tasks | `agent.go("...")` | [Quick Start](2-quick-start) |
| Interactive web UI | `agent.launch_gradio_demo()` | [Gradio Web Interface](3-gradio-web-interface) |
| Reasoning trace export | `agent.save_conversation_history("report.pdf")` ([README.md](README.md#L211-L226)) | [Biomni 101 Notebook](4-biomni-101-notebook) |
| External tool servers | `agent.add_mcp(config_path=...)` | [MCP External Tool Integration](17-mcp-external-tool-integration) |
| Local reasoning model | SGLang + `A1(llm="Biomni-R0-32B-Preview", source="Custom")` ([README.md](README.md#L290-L306)) | [Biomni-R0 Reasoning Model](23-biomni-r0-reasoning-model) |
| Benchmark evaluation | `from biomni.eval import BiomniEval1` ([README.md](README.md#L326-L332)) | [Biomni-Eval1 Benchmark](22-biomni-eval1-benchmark) |

Sources: [README.md](README.md#L166-L189), [README.md](README.md#L259-L332)

## Licensing Modes and Configuration Defaults

One design decision worth knowing upfront: Biomni ships with a **dual licensing mode**. In the default *academic mode*, the agent loads the full data lake catalog including non-commercial datasets; setting `commercial_mode=True` switches to a separate commercial-only catalog, filtering out datasets that require special licensing ([biomni/agent/a1.py](biomni/agent/a1.py#L100-L108), [biomni/config.py](biomni/config.py#L43)).

> [!TIP]
> The defaults live in a single dataclass — `biomni/config.py`. Every `A1(...)` parameter falls back to `default_config` when unspecified ([biomni/agent/a1.py](biomni/agent/a1.py#L82-L98)), and environment variables like `BIOMNI_DATA_PATH` and `BIOMNI_TIMEOUT_SECONDS` override those defaults at load time ([README.md](README.md#L105-L109)). Changing `default_config` once, before constructing agents, applies everywhere.

| Setting | Default | Purpose |
|---|---|---|
| `path` | `./data` | Data lake storage location ([biomni/config.py](biomni/config.py#L32)) |
| `timeout_seconds` | `600` | Code execution timeout ([biomni/config.py](biomni/config.py#L33)) |
| `llm` | `claude-sonnet-4-5` | Reasoning model ([biomni/config.py](biomni/config.py#L36)) |
| `use_tool_retriever` | `True` | Enable resource retrieval before each task ([biomni/config.py](biomni/config.py#L40)) |
| `commercial_mode` | `False` | Exclude non-commercial datasets ([biomni/config.py](biomni/config.py#L43)) |

Sources: [biomni/config.py](biomni/config.py#L31-L53), [biomni/agent/a1.py](biomni/agent/a1.py#L82-L108)

## Installation at a Glance

Biomni's scientific software environment is deliberately large (it powers the code-execution sandbox), so provisioning is scripted. The sequence is: run `biomni_env/setup.sh` to build the `biomni_e1` conda environment, then install the package with `pip install biomni` (or from GitHub source for the latest version), then configure API keys ([README.md](README.md#L35-L56)). One known-issues caveat: a handful of Python packages are excluded from the default environment due to dependency conflicts and must be installed manually if needed ([README.md](README.md#L131-L133)).

Also note that the data lake (~11GB) downloads automatically on first agent initialization. For quick experimentation you can skip it with `expected_data_lake_files=[]`, which is useful for limited-storage setups or when your task only needs tools that don't require datalake files ([README.md](README.md#L151-L163)).

Sources: [README.md](README.md#L35-L56), [README.md](README.md#L131-L163)

## Project Maturity

Biomni is an **open-science initiative** from the Stanford SNAP group, currently at version **0.0.8** ([biomni/version.py](biomni/version.py#L1)), licensed under **Apache-2.0** ([pyproject.toml](pyproject.toml#L8)), and requires **Python ≥ 3.11** ([pyproject.toml](pyproject.toml#L14)). Its core dependencies are deliberately lean — `pydantic`, `langchain`, and `python-dotenv` — with the heavy scientific stack provisioned separately through the environment scripts ([pyproject.toml](pyproject.toml#L15)). The project is actively expanding: a community-driven next-generation environment (**Biomni-E2**) is under construction, with significant contributors credited on upcoming publications ([README.md](README.md#L374-L388)).

Sources: [biomni/version.py](biomni/version.py#L1), [pyproject.toml](pyproject.toml#L8-L15), [README.md](README.md#L374-L388)

## Where to Go Next

The catalog is organized so that hands-on material comes before internals. The recommended progression:

1. **[Quick Start](2-quick-start)** — install the environment, configure API keys, and run your first `agent.go(...)` task end-to-end.
2. **[Gradio Web Interface](3-gradio-web-interface)** — if you prefer clicking over coding, launch the browser UI without writing Python.
3. **[Biomni 101 Notebook](4-biomni-101-notebook)** — a guided notebook covering basic concepts and first steps ([README.md](README.md#L391-L395)).
4. **[Architecture Overview](8-architecture-overview)** — when you're ready to look under the hood, this expands the diagram above into component-level detail.

After those, the *Agent Framework* chapters ([A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow), [ReAct Reasoning Loop](10-react-reasoning-loop)) explain how tasks actually execute, while *Tool and Retrieval System* ([Tool Registry and Descriptions](13-tool-registry-and-descriptions), [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection)) covers how the agent picks its instruments. If you eventually want to extend the platform yourself, jump to [Contributing New Tools](24-contributing-new-tools).
