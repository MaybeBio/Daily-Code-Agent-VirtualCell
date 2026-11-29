

The **Biomni 101 Notebook** (`tutorials/biomni_101.ipynb`) is the canonical first-run tutorial for the Biomni package. It contains just two executable cells — one that instantiates the A1 agent, and one that submits a real biomedical research task — but their captured outputs form a complete, end-to-end demonstration of what the agent does: initializing its environment, downloading the data lake, retrieving tools, writing and executing Python code, observing results, self-correcting when a tool fails, and producing a final scientific report. This page walks through the notebook cell by cell, explaining what each line does and what happens behind the scenes.

![Biomni Logo](https://github.com/snap-stanford/Biomni/blob/main/figs/biomni_logo.png?raw=true)

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L4-L16), [README.md](README.md#L391-L395)

## The Notebook at a Glance

The notebook is deliberately minimal: a title, a welcome note, and two code cells with their full execution outputs preserved. The welcome note states the contract plainly — *after you installed the environment, you can simply initialize the agent, which will automatically download the raw data lake files*, and then "simply start prompting the agent with the desired biomedical research task."

| Cell | Type | What it does | Key line |
|---|---|---|---|
| 1 | Code | Initializes the A1 agent | `agent = A1(path="./biomni_data", llm="claude-sonnet-4-5-20250929")` |
| 2 | Code | Runs a CRISPR screen planning task | `log = agent.go("Plan a CRISPR screen … Generate 32 genes…")` |

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L109-L117), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L1041-L1046), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L10-L16)

## Prerequisites Before Opening the Notebook

The notebook assumes the standard Biomni environment is already active: the conda environment (`conda activate biomni_e1`), the pip package (`pip install biomni --upgrade`), and an LLM API key configured — typically `ANTHROPIC_API_KEY` in a `.env` file or shell environment. Cell 1 also adds the repository root to `sys.path` (`sys.path.append("../")`) so it can import the in-repo version of `biomni` rather than the pip-installed one, which is why the traceback in the saved output points to files under `~/Desktop/Biomni/tutorials/../biomni/`. The kernel metadata confirms it was run on Python 3.11 in the `biomni_fixed` environment.

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L109-L117), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L1049-L1066), [README.md](README.md#L42-L56), [README.md](README.md#L58-L78)

## Cell 1 — Initializing the Agent

The entire first cell reduces to two imports and one constructor call. When `A1(...)` executes, the saved output shows a sequence of events that is worth reading carefully, because it is the same every time you bootstrap a Biomni workspace:

```mermaid
flowchart TD
    A["Cell 1: agent = A1(...)"] --> B["Prints BIOMNI CONFIGURATION banner"]
    B --> C["Creates ./biomni_data directory tree"]
    C --> D["Downloads missing data lake files from S3"]
    D --> E["Instantiates LLM with stop sequences"]
    E --> F["Builds ToolRegistry + ToolRetriever"]
    F --> G["Ready for agent.go(task)"]
```

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L109-L117), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L26-L46)

### Reading the Configuration Banner

The first printed block (`🔧 BIOMNI CONFIGURATION`) is generated inside `A1.__init__` and reports the resolved settings: the default config used for database queries (path `./data`, timeout 600 seconds, temperature 0.7, tool retriever enabled), plus an `🤖 AGENT LLM (Constructor Override)` section because the notebook explicitly passes `claude-sonnet-4-5-20250929`, which differs from the global default. The banner also shows `🎓 Academic mode: Using all datasets (including non-commercial)` — the constructor selects `biomni.env_desc` (all datasets) or `biomni.env_desc_cm` (commercial-licensed only) depending on the `commercial_mode` flag.

| Banner field | Meaning | Controlled by |
|---|---|---|
| Path | Directory that will hold `biomni_data/` | `path` argument |
| Timeout Seconds | Max seconds per tool execution | `timeout_seconds` / `BIOMNI_TIMEOUT_SECONDS` |
| Llm (default config) | Model used for database queries | `default_config.llm` |
| Temperature | Sampling temperature | `default_config.temperature` |
| Use Tool Retriever | Whether relevant tools are retrieved per task | `use_tool_retriever` |
| Commercial Mode | Academic vs commercial-licensed dataset catalog | `commercial_mode` |
| Agent LLM (override) | Model used for agent reasoning | `llm` constructor argument |

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L26-L46), [a1.py](biomni/agent/a1.py#L100-L147)

### The Data Lake Auto-Download

After printing the banner, the constructor creates the directory tree (`biomni_data/`, `biomni_data/data_lake/`, `biomni_data/benchmark/`) and then starts "Checking and downloading missing data lake files…". The captured output shows individual parquet files arriving quickly (`affinity_capture-ms.parquet` at 5.59 MB, `affinity_capture-rna.parquet` at 43 KB), followed by a much larger file — `BindingDB_All_202409.tsv`, a 6.25 GB download — which the original author interrupted with a `KeyboardInterrupt` after ~43 seconds. This is the notebook's most important practical lesson: **the full data lake is roughly 11 GB**, and the first `A1()` initialization will stream every missing file from the `biomni-release` S3 bucket with tqdm progress bars. Files already present locally are skipped, so later runs resume where you left off.

> [!TIP]
> If the ~11 GB download is impractical on your machine or network, initialize with `A1(path='./data', llm='…', expected_data_lake_files=[])` to skip the download entirely — useful for fast testing — but be aware that tools requiring data lake files (like the sgRNA designer in Cell 2) will fail without them.

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L43-L105), [a1.py](biomni/agent/a1.py#L149-L192), [utils.py](biomni/utils.py#L940-L1018), [README.md](README.md#L151-L163)

## Cell 2 — Your First Biomedical Task

The second cell is a single call wrapped in a variable so the full transcript is captured:

```python
log = agent.go("""Plan a CRISPR screen to identify genes that regulate T cell exhaustion,
        measured by the change in T cell receptor (TCR) signaling between acute
        (interleukin-2 [IL-2] only) and chronic (anti-CD3 and IL-2) stimulation conditions.
        Generate 32 genes that maximize the perturbation effect.""")
```

The prompt is a genuinely non-trivial research question — it mixes domain knowledge (T cell exhaustion biology), an experimental constraint (differential readout between acute and chronic stimulation), and a concrete deliverable (32 genes). The same example appears in the README's Basic Usage section, making it the reference "hello world" for Biomni.

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L1041-L1046), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L136-L141), [README.md](README.md#L139-L149)

### The Reasoning Loop You Are Watching

Before reasoning begins, the output prints `Using prompt-based retrieval with the agent's LLM`, indicating that the agent selected relevant tools by prompting its own LLM rather than an embedding retriever. What follows in the transcript is a repeated cycle, visible through the agent's structured vocabulary of tags and checklist updates:

```mermaid
flowchart LR
    Q["Task prompt (Human Message)"] --> P["Plan with checklist"]
    P --> X["&lt;execute&gt;: write Python code"]
    X --> O["&lt;observation&gt;: captured tool output"]
    O --> C{"Objective satisfied?"}
    C -- "No: revise plan / next step" --> P
    C -- "Yes" --> S["&lt;solution&gt;: final report"]
```

| Trace element | Role in the notebook output |
|---|---|
| `Human Message` | Your task prompt, echoed at the start |
| `Ai Message` + plan checklist | Numbered steps with `[ ]` → `[✓]` / `[✗]` status markers, updated live |
| `<execute>` | Python code the agent writes, importing real tools (`biomni.tool.database`, `biomni.tool.genomics`, `biomni.tool.molecular_biology`) plus `pandas`/`numpy` |
| `<observation>` | The tool's printed output; oversized outputs are truncated to the first 10K characters to protect context |
| `<solution>` | The final structured scientific report |

The `stop_sequences=["</execute>", "</solution>"]` passed when the LLM is constructed is what makes this loop possible: generation halts exactly at those tags so the sandbox can run the code and feed back the observation.

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L136-L179), [a1.py](biomni/agent/a1.py#L197-L204)

### Watching the Agent Work: The CRISPR Screen

The transcript shows a six-step plan: research T cell exhaustion biology → query databases → identify candidate genes → select genes with differential acute/chronic effects → design sgRNAs → validate and produce experimental recommendations. Execution follows the plan faithfully:

1. **Database queries.** The agent calls `query_reactome(...)` twice — once for T cell exhaustion/TCR signaling pathways and once for immune checkpoint pathways (PD-1, CTLA-4) — importing the functions directly from `biomni.tool.database`. The first observation is so large it is truncated to 10K characters; the second reports "Checkpoint pathways found: 10".
2. **Candidate generation.** It assembles 38 candidate genes across four literature-grounded categories: immune checkpoint receptors (PDCD1, CTLA4, HAVCR2, LAG3, TIGIT…), exhaustion transcription factors (TOX, EOMES, BATF, TBX21…), metabolic regulators (HIF1A, MYC, MTOR, PRKAA1…), and TCR signaling components (LCK, ZAP70, LAT…).
3. **Prioritization.** It scores each gene 5–10 on priority (literature evidence, expected differential effect, therapeutic relevance) and sorts to select the final 32.
4. **sgRNA design attempt.** It calls `design_knockout_sgrna(...)` for five key genes — and every call fails, because the sgRNA library file (`sgRNA/KO_SP_human.txt`) is absent from the data lake on the machine where the notebook was recorded.

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L146-L173), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L176-L195), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L202-L292), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L307-L412), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L424-L479)

### Self-Correction in Action

The sgRNA failure is the notebook's most instructive moment, because it shows the agent behaving like a scientist rather than a code generator. The checklist item flips to `[✗]`, the agent inspects the data lake directory with `os.listdir`, confirms the `sgRNA` directory does not exist, and **revises its plan** — replacing the failed step with "Provide theoretical sgRNA design recommendations and validate gene selection." It then produces the final `<solution>` report: the 32 genes grouped into five functional categories (8 checkpoints, 8 transcription factors, 8 metabolic regulators, 7 TCR signaling components, 1 cytokine signaling gene), the experimental protocol (CD8+ T cell isolation, Cas9 RNP electroporation, 7–14 day acute vs chronic stimulation), readouts (phospho-flow for pZAP70/pERK/pS6, exhaustion markers, cytokines, RNA-seq), key controls, and sgRNA design recommendations (3–4 guides per gene, early exon targeting, non-targeting and positive controls).

> [!TIP]
> This failure-and-adapt behavior is intentional design, not a staged example: tool observations feed back into the plan checklist each turn, and the agent's self-critique loop marks steps `[✓]`, `[✗]`, or rewrites them. When you read your own `agent.go()` logs, scan the checklist evolution first — it is the fastest way to understand what the agent decided and why.

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L424-L526), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L524-L586), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L861-L946)

## How the Notebook Fits in the Repository

The notebook lives in `tutorials/` alongside the `examples/` folder (MCP servers, cloning, pylabrobot, server exposure). It exercises the core `biomni/` package surfaces highlighted below:

```
tutorials/biomni_101.ipynb        ← this tutorial
biomni/
├── agent/a1.py                   ← A1 class your notebook instantiates
├── env_desc.py / env_desc_cm.py  ← academic vs commercial dataset catalogs
├── tool/database.py              ← query_reactome, query_uniprot, …
├── tool/molecular_biology.py     ← design_knockout_sgrna
├── tool/tool_registry.py         ← ToolRegistry built at init
└── utils.py                      ← S3 data lake downloader
```

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L109-L117), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L157-L163), [a1.py](biomni/agent/a1.py#L195-L210)

## Troubleshooting Common First-Run Issues

| Symptom | Likely cause | Fix |
|---|---|---|
| First init stalls on a multi-GB file | Normal: data lake is ~11 GB, downloaded file-by-file from S3 | Let it finish, or re-run later — existing files are skipped |
| `KeyboardInterrupt` mid-download (as in the saved output) | User stopped the kernel | Re-run Cell 1; download resumes for missing files only |
| `design_knockout_sgrna` fails with "Library file … not found" | sgRNA library missing from data lake (exactly what the notebook shows) | Ensure full data lake downloaded, or expect the agent to adapt with theoretical guidance |
| Tools require datalake files after fast init | You used `expected_data_lake_files=[]` | Re-initialize without the flag to download needed files |
| Model name errors on Azure | Model not prefixed | Prefix model with `azure-` (e.g. `llm='azure-gpt-4o'`) |

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L465-L479), [utils.py](biomni/utils.py#L1001-L1018), [README.md](README.md#L151-L164)

## Key Takeaways

The Biomni 101 Notebook teaches three things in about ten lines of user code. First, **initialization is heavyweight**: constructing `A1` resolves configuration, prints it, builds the workspace directory, and streams the data lake — plan for the ~11 GB first run or skip it explicitly. Second, **the interface is one method**: `agent.go(your_task_in_english)` handles tool retrieval, planning, code execution, and reporting. Third, **the transcript is the product**: reading the `<execute>` / `<observation>` / `<solution>` stream and checklist evolution gives you full visibility into the agent's scientific reasoning, including how it recovers from missing resources.

Sources: [biomni_101.ipynb](tutorials/biomni_101.ipynb#L109-L117), [biomni_101.ipynb](tutorials/biomni_101.ipynb#L1041-L1046), [a1.py](biomni/agent/a1.py#L163-L204)

## Where to Go Next

Once you have run the notebook, deepen your understanding in this order:

- [Quick Start](2-quick-start) — installation and API key setup that precede this notebook
- [Gradio Web Interface](3-gradio-web-interface) — the no-code alternative to running `agent.go()` yourself
- [Architecture Overview](8-architecture-overview) — how the pieces you just watched fit together
- [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow) — the graph behind the loop you saw in Cell 2
- [ReAct Reasoning Loop](10-react-reasoning-loop) — the `<execute>`/`<observation>` mechanics in depth
- [Tool Registry and Descriptions](13-tool-registry-and-descriptions) — how `query_reactome` and friends are discovered
- [Data Lake and Environment Catalog](18-data-lake-and-environment-catalog) — what those S3 downloads actually contain
- [Configuration System Reference](20-configuration-system-reference) — mastering the banner fields from Cell 1