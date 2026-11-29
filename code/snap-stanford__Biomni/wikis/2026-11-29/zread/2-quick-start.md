

This page gets you from a fresh machine to your first executed biomedical task with **Biomni** — a general-purpose biomedical AI agent that combines LLM reasoning, retrieval-augmented planning, and code execution. You will set up an environment, install the package, configure an LLM provider, and run an agent on a real research task. For conceptual background on what Biomni is, see [Overview](1-overview); this page focuses purely on the practical path to a working setup.

![Biomni Logo](https://github.com/snap-stanford/Biomni/blob/main/figs/biomni_logo.png?raw=true)

The entire journey follows four steps, visualized below. Each step is detailed in the sections that follow.

```mermaid
flowchart TD
    S0["Prerequisites<br/>conda + Python ≥ 3.11"] --> S1{"Choose environment profile"}
    S1 -->|"Full E1<br/>(30GB+, hours)"| S2a["bash setup.sh"]
    S1 -->|"Basic agent<br/>(lightweight)"| S2b["conda env create -f environment.yml"]
    S1 -->|"Reduced, no R/CLI<br/>(13GB)"| S2c["conda env create -f fixed_env.yml"]
    S2a --> S3["conda activate biomni_e1"]
    S2b --> S3
    S2c --> S3
    S3 --> S4["pip install biomni --upgrade"]
    S4 --> S5["Configure API keys<br/>(.env or shell exports)"]
    S5 --> S6["Run your first task<br/>A1(path, llm) → agent.go(...)"]
```

Sources: [README.md](/README.md#L33-L62), [biomni_env/README.md](/biomni_env/README.md#L1-L53), [pyproject.toml](/pyproject.toml#L8-L13)

## Prerequisites

Before starting, confirm you have **conda** installed (used for all environment profiles) and meet the package requirement of **Python ≥ 3.11**. The pip package itself is intentionally light — its core dependencies are `pydantic`, `langchain`, and `python-dotenv` — because the heavy lifting (bioinformatics packages, R, CLI tools) lives in the conda environment you build in the next step. Disk space requirements vary by environment profile and are summarized in the table below.

Sources: [pyproject.toml](/pyproject.toml#L8-L13), [README.md](/README.md#L35-L38)

## Step 1: Set Up the Environment

Biomni's execution environment is massive, so the project ships several setup profiles in the `biomni_env/` directory. Clone the repository first, then pick the profile that matches your goal:

```bash
git clone https://github.com/snap-stanford/Biomni.git
cd Biomni/biomni_env
```

| Profile | Command | Disk / Time | Best for |
|---|---|---|---|
| **Full E1** | `bash setup.sh` | ≥ 30 GB, > 10 hours | The complete tool ecosystem (tested on Ubuntu 22.04, 64-bit) |
| **Basic** | `conda env create -f environment.yml` | Lightweight | Trying the basic agent or installing your own software |
| **Reduced** | `conda env create -f fixed_env.yml` | ≥ 13 GB | Most packages, but without R or CLI tools |
| **Python 3.10 variant** | `conda env create -f bio_env_py310.yml` | — | Specifically the `analyze_copy_number_purity_ploidy_and_focal_events` function |

After the profile completes, activate the environment with `conda activate biomni_e1` (or `conda activate biomni_py310` for the Python 3.10 variant). If you previously installed an older release and only want the newly added packages, an incremental script such as `new_software_v008.sh` can top up your existing environment instead of rebuilding from scratch.

> [!TIP]
> **You do not need the full 10-hour E1 build to try Biomni.** The lightweight `environment.yml` profile is enough to run the basic agent end-to-end; heavyweight domain software can be layered on later with the incremental update script. This is the fastest path to a first successful `agent.go()` call.

Sources: [biomni_env/README.md](/biomni_env/README.md#L3-L53), [README.md](/README.md#L37-L44)

## Step 2: Install the Biomni Package

With the environment active, install the official pip package. Two options exist: the stable release from PyPI, or the latest code directly from the `main` branch of this repository.

```bash
# Stable release
pip install biomni --upgrade

# Latest version from GitHub source
pip install git+https://github.com/snap-stanford/Biomni.git@main
```

Sources: [README.md](/README.md#L46-L56)

## Step 3: Configure LLM API Keys

Biomni reasons through a large language model, so at least one provider key is required. The default reasoning model is `claude-sonnet-4-5`, which makes an **Anthropic key the only mandatory credential**; all other providers are optional and activated only when you select their models. Keys can be supplied two ways — both are read automatically at import time, since the agent calls `load_dotenv(".env")` when a `.env` file is present in your working directory.

| Provider | Environment variable(s) | When needed |
|---|---|---|
| Anthropic | `ANTHROPIC_API_KEY` | Required (default LLM family) |
| OpenAI / Azure OpenAI | `OPENAI_API_KEY`, `OPENAI_ENDPOINT` | Only if using OpenAI or Azure models |
| Google Gemini | `GEMINI_API_KEY` | Only if using Gemini models |
| Groq | `GROQ_API_KEY`, `LLM_SOURCE=Groq` | Only if serving models via Groq |
| AWS Bedrock | `AWS_BEARER_TOKEN_BEDROCK`, `AWS_REGION` | Only if using Bedrock models |
| Custom/self-hosted | `CUSTOM_MODEL_BASE_URL`, `CUSTOM_MODEL_API_KEY` | Local OpenAI-compatible servers |

**Option 1 — `.env` file (recommended):** copy the example file and fill in your keys:

```bash
cp .env.example .env
# then edit .env with your actual keys
```

**Option 2 — shell environment variables:** export keys in your `~/.bashrc`:

```bash
export ANTHROPIC_API_KEY="YOUR_API_KEY"
export OPENAI_API_KEY="YOUR_API_KEY"        # optional if you just use Claude
export GEMINI_API_KEY="YOUR_GEMINI_API_KEY" # optional
```

You can also pin your provider globally with `LLM_SOURCE` (one of `"OpenAI"`, `"AzureOpenAI"`, `"Anthropic"`, `"Ollama"`, `"Gemini"`, `"Bedrock"`, `"Groq"`, `"Custom"`), though it is usually simpler to pass the `source` parameter directly to the agent (see the constructor reference below).

Sources: [README.md](/README.md#L58-L128), [biomni/agent/a1.py](/biomni/agent/a1.py#L46-L48)

## Step 4: Run Your First Biomedical Task

This is the entire working example — three lines that initialize the agent and dispatch a natural-language research task:

```python
from biomni.agent import A1

# Initialize the agent; the data lake downloads automatically on first run (~11GB)
agent = A1(path='./data', llm='claude-sonnet-4-20250514')

# Execute biomedical tasks using natural language
agent.go("Plan a CRISPR screen to identify genes that regulate T cell exhaustion, generate 32 genes that maximize the perturbation effect.")
```

The constructor call does more than it appears to. On creation, the agent prints its resolved configuration, selects the dataset catalog for your licensing mode (academic vs. commercial), then checks your `path` folder against the S3 release bucket (`https://biomni-release.s3.amazonaws.com`) and **downloads any missing data lake files (~11 GB total)** plus the benchmark folder. Only after this provisioning does `agent.go(...)` begin the reasoning loop. The agent will then retrieve relevant tools and know-how documents, plan, write executable code (Python, R via `Rscript`, or Bash), and iterate on observations until it produces a solution.

> [!TIP]
> **The ~11 GB download triggers at `A1()` construction — not at `agent.go()`.** During development, pass `expected_data_lake_files=[]` to skip provisioning entirely and initialize in seconds; note that some tools will then lack their required data files. This is documented as the recommended mode for faster testing and bandwidth-limited environments.

Sources: [README.md](/README.md#L134-L163), [biomni/agent/a1.py](/biomni/agent/a1.py#L151-L190), [biomni/agent/a1.py](/biomni/agent/a1.py#L56-L81)

## What Happens at Runtime: Architecture Overview

Understanding the initialization and execution flow helps you interpret what the agent prints and where failures occur. The diagram below maps the verified component wiring: the constructor resolves defaults from the central config, provisions the data lake, then assembles a tool registry, a semantic tool retriever, and the know-how loader. Task execution runs as a **LangGraph state machine** (`StateGraph` with a `MemorySaver` checkpointer), where the LLM plans, executes code, observes results, and loops until a solution emerges.

```mermaid
flowchart LR
    subgraph INIT["A1() Construction"]
        C[default_config<br/>resolved defaults] --> DL{Data lake<br/>complete?}
        DL -->|missing files| S3[Auto-download from<br/>biomni-release S3 bucket]
        DL -->|complete| ASSM
        S3 --> ASSM[Assemble: ToolRegistry +<br/>ToolRetriever + KnowHowLoader<br/>+ LLM client]
    end
    ASSM --> GO
    subgraph RUN["agent.go(task)"]
        GO[Retrieve relevant tools,<br/>datasets & know-how] --> PLAN[LLM plans & writes code<br/>Python / R / Bash]
        PLAN --> EXEC[Execute code<br/>sandboxed, timeout-guarded]
        EXEC --> OBS[Observe results]
        OBS -->|needs more steps| PLAN
        OBS -->|sufficient| SOL[Final solution]
    end
```

Two licensing modes govern what gets loaded: with `commercial_mode=False` (the default, academic mode) the full dataset catalog is imported; with `commercial_mode=True` a commercial-only catalog is substituted and non-commercial know-how documents are filtered out. The mode is selected at construction time and announced in the startup banner.

Sources: [biomni/agent/a1.py](/biomni/agent/a1.py#L14-L22), [biomni/agent/a1.py](/biomni/agent/a1.py#L51-L56), [biomni/agent/a1.py](/biomni/agent/a1.py#L115-L123), [biomni/agent/a1.py](/biomni/agent/a1.py#L163-L190)

## A1 Constructor Reference

Every `A1` parameter is optional — unspecified values fall back to the global `default_config` singleton, which in turn reads `BIOMNI_*` environment variables. The defaults below are the shipped values; see [Configuration System Reference](20-configuration-system-reference) for the full override chain.

| Parameter | Default | Purpose |
|---|---|---|
| `path` | `"./data"` | Root folder for the data lake; created on demand |
| `llm` | `"claude-sonnet-4-5"` | Reasoning model name |
| `source` | `None` (auto-detected) | Provider: `"OpenAI"`, `"AzureOpenAI"`, `"Anthropic"`, `"Ollama"`, `"Gemini"`, `"Bedrock"`, or `"Custom"` |
| `use_tool_retriever` | `True` | Semantic selection of relevant tools per task instead of loading the full library |
| `timeout_seconds` | `600` | Maximum wall-clock time for a single code execution block |
| `base_url` / `api_key` | `None` / `"EMPTY"` | Point the agent at a custom OpenAI-compatible endpoint (e.g., a local server) |
| `commercial_mode` | `False` | Exclude datasets requiring commercial licenses or restricted to non-commercial use |
| `expected_data_lake_files` | `None` (all) | Restrict which data lake files are provisioned; pass `[]` to skip downloading |

A notable behavior: parameters passed directly to `A1()` affect only that agent's reasoning, while database queries and tools read from `default_config`. If you need uniform behavior across all operations, set the global defaults instead:

```python
from biomni.config import default_config
from biomni.agent import A1

default_config.llm = "gpt-4"
default_config.timeout_seconds = 1200
agent = A1()  # uses gpt-4 with 1200s timeout everywhere
```

Sources: [biomni/agent/a1.py](/biomni/agent/a1.py#L56-L95), [biomni/config.py](/biomni/config.py#L31-L53), [biomni/config.py](/biomni/config.py#L98-L100), [README.md](/README.md#L190-L207)

## Repository Layout at a Glance

Knowing where things live makes the rest of the documentation easier to navigate. Only the directories relevant to a beginner's first week are annotated:

```
Biomni/
├── biomni/                  # Core Python package (what pip installs)
│   ├── agent/               # A1 — your single entry point (agent/__init__.py exports A1)
│   ├── tool/                # Domain tool libraries: genomics, immunology, pharmacology, ...
│   ├── know_how/            # Curated biomedical protocols and best-practice guides
│   ├── model/retriever.py   # Semantic tool retriever
│   ├── config.py            # Central configuration (default_config singleton)
│   └── llm.py               # Multi-provider LLM abstraction
├── biomni_env/              # Environment setup scripts and profiles
│   ├── setup.sh             # Full E1 environment builder
│   └── environment.yml      # Lightweight basic profile
├── tutorials/               # biomni_101.ipynb notebook + runnable examples
└── docs/                    # Advanced docs: configuration, MCP, known conflicts
```

Sources: [biomni/agent/__init__.py](/biomni/agent/__init__.py#L1-L2), [pyproject.toml](/pyproject.toml#L35-L37)

## Troubleshooting Common First-Run Issues

The issues below account for nearly all friction in a first session. Each fix is drawn from the repository's own guidance rather than speculation.

| Symptom | Cause | Fix |
|---|---|---|
| Script hangs for a long time at `A1(...)` | First-run data lake download (~11 GB) | Wait, or pass `expected_data_lake_files=[]` to skip |
| `ImportError` / missing package at tool runtime | Known dependency conflicts — some packages are deliberately not installed | See `docs/known_conflicts.md`; install manually and uncomment relevant code |
| Gradio interface fails to launch | Gradio 6.x API incompatibility | `pip install "gradio>=5.0,<6.0"` (it is an optional extra, not a core dependency) |
| Azure model not found | Azure models require a name prefix | Use `llm='azure-gpt-4o'` — always prefix with `azure-` |
| `setup.sh` fails mid-build | Platform support | The script is tested on Ubuntu 22.04, 64-bit only |
| Extra langchain provider errors | Only OpenAI/Anthropic/Ollama adapters ship by default | e.g., `pip install langchain-aws` for Bedrock or `langchain-google-genai` for Gemini |

Sources: [README.md](/README.md#L130-L132), [README.md](/README.md#L163-L188), [biomni_env/README.md](/biomni_env/README.md#L22-L75)

## Optional: Interactive Web Interface

If you prefer exploring without writing Python, the agent exposes a one-line Gradio UI: call `agent.launch_gradio_demo()` on an initialized agent (installing the optional `gradio>=5.0,<6.0` extra first). The interface serves at `http://localhost:7860` and supports options like `share=True` for a public link and `require_verification=True` for access-code protection. This is covered in depth on the next page.

Sources: [README.md](/README.md#L165-L188), [pyproject.toml](/pyproject.toml#L25-L26)

## Where to Go Next

With a working installation, the recommended progression deepens your understanding in the order below — moving from interactive usage toward the internals you will eventually customize.

| Next step | Page | Why read it |
|---|---|---|
| Run the guided tutorial notebook | [Biomni 101 Notebook](4-biomni-101-notebook) | Executable walkthrough of core concepts (`tutorials/biomni_101.ipynb`) |
| Prefer a no-code interface | [Gradio Web Interface](3-gradio-web-interface) | Full options for the web UI you met above |
| Understand the reasoning loop | [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) | What `agent.go()` actually executes, step by step |
| See what tools exist | [Tool Registry and Descriptions](13-tool-registry-and-descriptions) | How the 17+ domain tool libraries are organized and described |
| Tune behavior | [Configuration System Reference](20-configuration-system-reference) | Environment variables, global defaults, and override precedence |
| Use other LLM providers | [LLM Provider Abstraction](21-llm-provider-abstraction) | The `source` parameter, custom endpoints, and self-hosted models |

If you have not yet read the conceptual introduction, start with [Overview](1-overview) — everything above assumes the vocabulary it establishes.
