

This page explains how Biomni selects which tools, datasets, software libraries, and know-how documents enter an agent's context for a given query. When the A1 agent starts, it faces a combinatorial problem: the environment ships with a large tool registry, ~78 data lake datasets, over a hundred software packages, and curated know-how guides. Rather than stuffing everything into the system prompt, Biomni uses a **prompt-based LLM retriever** to filter resources down to those relevant to the user's request — a deliberate "LLM-as-retriever" design instead of traditional embedding search. You will learn the retriever's architecture, the resource corpora it operates over, how the A1 agent wires it in, and how custom resources flow into the selection pool.

Sources: [retriever.py](biomni/model/retriever.py#L8-L12), [a1.py](biomni/agent/a1.py#L206-L210), [env_desc.py](biomni/env_desc.py#L1-L79)

## Architectural Overview

The retrieval subsystem sits between the resource corpora (the "what exists" layer) and the agent's system prompt (the "what the LLM sees" layer). Its contract is simple: receive a query plus a dictionary of candidate resources organized into four categories — `tools`, `data_lake`, `libraries`, and `know_how` — and return the same dictionary filtered to relevant entries.

```mermaid
flowchart LR
    subgraph Corpora["Resource Corpora"]
        TR[ToolRegistry<br/>module2api schemas]
        DL[data_lake_dict<br/>~78 datasets]
        LIB[library_content_dict<br/>Python / R / CLI]
        KH[KnowHowLoader<br/>guides &amp; protocols]
    end

    subgraph Retrieval["Selection Layer"]
        F[Format resources as<br/>indexed name: description list]
        P[Selection prompt<br/>with 9 relevance guidelines]
        LLM[LLM invocation<br/>default gpt-4o]
        RX[Regex index parser<br/>per category]
    end

    Q[User Query] --> P
    TR --> F
    DL --> F
    LIB --> F
    KH --> F
    F --> P
    P --> LLM
    LLM --> RX
    RX --> SEL[Filtered resources dict]
    SEL --> SP[System Prompt Generator<br/>is_retrieval=True]
    SP --> AGENT[A1 ReAct Loop]
```

Three properties define this architecture. **First**, selection happens once per query, before the reasoning loop begins — the retriever is a front-loading filter, not a mid-loop advisor. **Second**, the retrieval is generative: an LLM reads formatted name-description pairs and outputs index lists, which keeps the mechanism model-agnostic and independent of any vector store. **Third**, the output preserves the input schema (same four keys), so downstream prompt generation treats retrieved and non-retrieved resource lists identically, differentiated only by the `is_retrieval` flag.

Sources: [retriever.py](biomni/model/retriever.py#L14-L33), [retriever.py](biomni/model/retriever.py#L104-L132), [a1.py](biomni/agent/a1.py#L899-L925)

## Inside ToolRetriever: The LLM-as-Retriever Design

The entire retrieval mechanism lives in a single class, `ToolRetriever`, exposing one public method, `prompt_based_retrieval(query, resources, llm)`. The implementation follows a four-step pipeline: format the candidates, build the selection prompt, invoke the LLM, and parse index lists back into a resource dictionary.

**Step 1 — Candidate formatting.** `_format_resources_for_prompt` renders each resource as `"{index}. {name}: {description}"`. It tolerates three input shapes: dictionaries with `name`/`description` keys (from the tool registry or data lake), plain strings (simple library names), and arbitrary objects exposing `name` and `description` attributes. This polymorphism lets one formatter serve all four resource categories.

**Step 2 — Prompt construction.** The prompt opens with a role statement ("expert biomedical research assistant"), embeds the raw user query, and then lists each category under a labeled section header. Critically, the prompt instructs the model to be **generous**: "Be generous in your selection — include resources that might be useful for the task, even if they're not explicitly mentioned in the query. It's better to include slightly more resources than to miss potentially useful ones."

**Step 3 — LLM invocation.** If no LLM is passed, the retriever instantiates `ChatOpenAI(model="gpt-4o")` as a fallback. The invoke path supports two interface styles: LangChain-style LLMs via `llm.invoke([HumanMessage(...)])` and generic callables via `str(llm(prompt))`.

**Step 4 — Response parsing.** `_parse_llm_response` extracts selections with regexes per category (`TOOLS`, `DATA_LAKE`, `LIBRARIES`, `KNOW_HOW`), converts them to integers, and gracefully tolerates malformed responses using `contextlib.suppress(ValueError)`. It also normalizes Responses-API-style content-block lists into plain text before parsing, so newer OpenAI response formats don't break extraction.

| Pipeline Stage | Implementation | Failure Behavior |
|---|---|---|
| Format candidates | `_format_resources_for_prompt` | Falls back to `str(resource)` for unknown types |
| Build prompt | Sections + response format template | — |
| Invoke LLM | `llm.invoke(...)` or `str(llm(prompt))` | Defaults to `gpt-4o` if `llm=None` |
| Parse response | Per-category regex + int conversion | Suppresses malformed indices; missing categories → empty list |
| Materialize output | Index into original resource lists | Out-of-range indices silently dropped |

> [!TIP]
> The parser accepts both `KNOW_HOW:` and `KNOW-HOW:` (the regex uses `KNOW[-_]HOW`), and it strips text-block wrappers from Responses API outputs before regex matching. If you swap the retrieval LLM for a non-OpenAI model, the only hard requirement is that it emits the literal `CATEGORY: [indices]` format — everything else degrades to empty selections rather than crashes.

Sources: [retriever.py](biomni/model/retriever.py#L14-L45), [retriever.py](biomni/model/retriever.py#L91-L102), [retriever.py](biomni/model/retriever.py#L134-L152), [retriever.py](biomni/model/retriever.py#L154-L203)

## The Selection Prompt's Domain Heuristics

Beyond generic relevance, the prompt encodes **biomedical-specific selection policy** as a numbered guideline list. These guidelines are the retriever's tuning surface — they encode judgments about which resource types are high-recall priorities:

| Guideline Theme | Policy |
|---|---|
| Database tools | ALWAYS prioritize for general queries; include as many as possible; when in doubt, include |
| Literature search | Include all literature search tools |
| Wet-lab sequences | ALWAYS include molecular biology tools |
| Data lake | Include datasets that could provide useful information |
| Libraries | Include those providing functions needed for analysis |
| Know-how | Include relevant protocols, best practices, and troubleshooting guidance |
| Implicit relevance | Don't exclude resources not explicitly mentioned in the query |

This bias profile reflects the system's experience that database and literature tools are broadly useful across biomedical queries, while missing them mid-task is expensive — the agent can't invoke a tool it never saw. The "generous but not excessive" instruction (guideline 1) attempts to balance this recall bias against context-window bloat.

The response format mirrors the four categories with worked examples (`TOOLS: [0, 3, 5, 7, 9]`), and instructs empty lists for irrelevant categories — which the regex parser then faithfully maps back.

Sources: [retriever.py](biomni/model/retriever.py#L53-L87)

## Resource Corpora: What Feeds the Selection

The retriever's quality depends on the descriptions in its candidate lists. Biomni maintains these corpora as declarative dictionaries in `env_desc.py` (academic mode) or `env_desc_cm.py` (commercial mode):

| Corpus | Module Location | Content Shape | Role in Retrieval |
|---|---|---|---|
| **Data lake** | `data_lake_dict` | filename → one-line scientific description (e.g., `"DisGeNET.parquet": "Gene-disease associations from multiple sources."`) | The `data_lake` category |
| **Software libraries** | `library_content_dict` | name → description with type tag (`[Python Package]`, `[R Package]`, `[CLI Tool]`) and invocation hints for R/CLI | The `libraries` category |
| **Tools** | `ToolRegistry` built from `module2api` | Full API schemas with `name`, `description`, `required_parameters` | The `tools` category |
| **Know-how** | `KnowHowLoader` documents | Markdown guides (e.g., sgRNA design, single-cell annotation) | The `know_how` category (optional — included only if non-empty) |

The library descriptions embed operational knowledge: R and CLI entries specify exactly how they must be executed (`Use with subprocess.run(['Rscript', '-e', 'library(...)'])`), so the selection LLM and the downstream agent both see invocation constraints at selection time. Notably, commented-out entries in `library_content_dict` (e.g., `scvi-tools`, `pymol`) are excluded from retrieval — the dictionary is the single source of truth for what is selectable.

The `ToolRegistry` corpus is richer than plain name-description pairs: each tool carries its full API schema (parameters, types, defaults) stored in a `document_df` indexed by `docid`. The registry validates every tool on registration — a tool missing `name`, `description`, or `required_parameters` raises a `ValueError` — guaranteeing the retriever always has minimal, well-formed descriptions to rank against.

> [!TIP]
> The know-how category is conditionally included: `_format_resources_for_prompt` renders "None available" for empty lists, and `prompt_based_retrieval` only appends the KNOW_HOW section and response-format line when the list is non-empty. This conditional templating keeps the prompt compact when know-how is unavailable rather than wasting tokens on an empty category.

Sources: [env_desc.py](biomni/env_desc.py#L2-L79), [env_desc.py](biomni/env_desc.py#L82-L110), [env_desc.py](biomni/env_desc.py#L173-L221), [tool_registry.py](biomni/tool/tool_registry.py#L6-L34), [retriever.py](biomni/model/retriever.py#L47-L51)

## Agent Integration: How A1 Wires the Retriever In

Retrieval is opt-in via the `use_tool_retriever` constructor flag on `A1`, which defaults from `default_config.use_tool_retriever`. When enabled, the agent's constructor performs three setup actions that build the corpora and instantiate the retriever:

```python
self.module2api = module2api          # tool schemas grouped by module
self.use_tool_retriever = use_tool_retriever
if self.use_tool_retriever:
    self.tool_registry = ToolRegistry(module2api)
    self.retriever = ToolRetriever()
self.know_how_loader = KnowHowLoader()
```

```mermaid
sequenceDiagram
    participant User
    participant A1 as A1 Agent
    participant R as ToolRetriever
    participant LLM as Retrieval LLM
    participant SP as System Prompt Builder
    participant Loop as ReAct Loop

    User->>A1: go(query)
    A1->>R: prompt_based_retrieval(query, resources)
    R->>R: Format 4 categories as indexed lists
    R->>LLM: Selection prompt with guidelines
    LLM-->>R: TOOLS: [...] DATA_LAKE: [...] LIBRARIES: [...] KNOW_HOW: [...]
    R->>R: Parse indices, materialize filtered dict
    R-->>A1: Selected resources
    A1->>SP: Generate prompt (is_retrieval=True, filtered lists)
    SP-->>Loop: Tailored system prompt
    Loop->>Loop: Reason, execute tools, self-critique
```

The system prompt generator distinguishes two modes through its `is_retrieval` parameter: initial configuration (no retrieval, full resource lists) versus retrieval-based configuration (filtered lists from the selection step). In both modes, **custom resources registered by the user are separated from defaults and visually highlighted** with emoji markers (`🔧` tools, `📊` data, `⚙️` software, `📚` know-how), so user-supplied assets stand out in the agent's context regardless of selection outcome.

Sources: [a1.py](biomni/agent/a1.py#L57-L90), [a1.py](biomni/agent/a1.py#L195-L223), [a1.py](biomni/agent/a1.py#L899-L926), [a1.py](biomni/agent/a1.py#L1053-L1095)

## Custom Resources as First-Class Retrieval Candidates

The retriever's corpora are not static — A1 exposes mutator methods that inject user resources into the same dictionaries the retriever reads:

- **`add_tool(api)`** — generates an API schema from the function source via LLM (`function_to_api_schema`), registers it in the `ToolRegistry`, appends it to `module2api`, and rebuilds the registry's `document_df` so the new tool is immediately retrievable.
- **`add_data(data)`** — stores the file path and description in `_custom_data` and merges the description into `data_lake_dict`, then re-runs `configure()`.
- **`add_software(software)`** — mirrors data registration for libraries, merging into `library_content_dict`.

This design means custom resources participate in selection under the same prompt guidelines as built-ins — the retrieval LLM cannot distinguish them. MCP-integrated tools follow the same path: each discovered server tool is registered into `self.tool_registry` and `module2api`, so external tools compete equally with native ones for selection.

| Extension API | Mutates | Registry Update | Retrieval Impact |
|---|---|---|---|
| `add_tool(api)` | `module2api`, `ToolRegistry` | Schema generated + `document_df` rebuilt | New tool selectable immediately |
| `add_data(dict)` | `_custom_data`, `data_lake_dict` | `configure()` re-run | New dataset in `data_lake` category |
| `add_software(dict)` | `_custom_software`, `library_content_dict` | `configure()` re-run | New library in `libraries` category |
| MCP registration | `module2api`, `ToolRegistry` | `register_tool` per discovered tool | External tools selectable alongside native |

Sources: [a1.py](biomni/agent/a1.py#L225-L320), [a1.py](biomni/agent/a1.py#L676-L721), [a1.py](biomni/agent/a1.py#L777-L819), [a1.py](biomni/agent/a1.py#L570-L587)

## Mode-Aware Corpora and Data Lake Provisioning

Corpus selection is also sensitive to licensing mode. When `commercial_mode=True`, the constructor imports `data_lake_dict` and `library_content_dict` from `env_desc_cm` (commercial-licensed datasets only) instead of `env_desc`, and know-how documents are additionally filtered via `_filter_know_how_for_commercial_mode()`. Since retrieval operates on these dictionaries, the licensing filter is enforced at the corpus level — the retriever structurally cannot select a non-commercial dataset it was never shown.

Because the data lake files themselves live in S3 (not the repository), A1's constructor provisions them before any retrieval can happen: it calls `check_and_download_s3_files` against `https://biomni-release.s3.amazonaws.com` for every key in `data_lake_dict` (or the caller-provided `expected_data_lake_files` subset). This download-then-retrieve ordering guarantees that any dataset the selection LLM picks is locally present when the agent later executes code referencing it.

Sources: [a1.py](biomni/agent/a1.py#L100-L113), [a1.py](biomni/agent/a1.py#L151-L194), [a1.py](biomni/agent/a1.py#L212-L219)

## Trade-offs: Prompt-Based vs. Embedding Retrieval

For intermediate developers evaluating this design, the table below summarizes the pattern trade-offs as implemented here:

| Dimension | Prompt-Based (chosen) | Embedding Index (alternative) |
|---|---|---|
| Corpus size scaling | Prompt grows with candidate count; suits hundreds of items | Scales to millions via ANN search |
| Description sensitivity | LLM reasons over full semantic descriptions | Fixed encoder may miss domain nuance |
| Domain heuristics | Native — guidelines like "always include database tools" expressible directly | Requires reranking layer or metadata filters |
| Dependency footprint | None beyond an LLM call | Vector DB + embedding model infrastructure |
| Latency/cost | One LLM call per query | Fast lookup, but index build/maintenance |
| Failure mode | Malformed output → graceful empty/partial selections | Stale index → silent misses |

The choice fits Biomni's scale (≈100 tools, ~78 datasets, ~150 libraries) and its need for domain-tuned recall in biomedical contexts, where a heuristic like "prioritize database tools" is trivially expressed in prose but awkward in similarity search.

Sources: [retriever.py](biomni/model/retriever.py#L77-L87), [retriever.py](biomni/model/retriever.py#L104-L132)

## Where to Go Next

- Understand how tool descriptions themselves are structured and validated: [Tool Registry and Descriptions](13-tool-registry-and-descriptions)
- Browse the domain tool library that populates the retrievable corpus: [Domain Tool Library Tour](15-domain-tool-library-tour)
- Deep-dive into the know-how documents that form the fourth selection category: [Know-How Library Retrieval](19-know-how-library-retrieval)
- Explore the datasets surfaced through `data_lake` selection: [Data Lake and Environment Catalog](18-data-lake-and-environment-catalog)
- Tune `use_tool_retriever`, LLM defaults, and licensing mode: [Configuration System Reference](20-configuration-system-reference)
- See how the selected tools are executed downstream: [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts)
