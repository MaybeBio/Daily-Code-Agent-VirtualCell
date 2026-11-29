

Every biomedical research task carries domain judgment that no Python function can encode — when to prefer a validated sgRNA over a computationally designed one, how to annotate a single-cell dataset without double-counting cell types. Biomni packages this judgment as a **Know-How Library**: a small collection of curated markdown protocol guides that the A1 agent retrieves per-query, alongside tools, datasets, and software. This page explains how those documents are structured, loaded, filtered, and selected — the complete path from a markdown file on disk to injected guidance inside an agent run. For the broader retrieval picture covering tools and datasets, see [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection).

Sources: [loader.py](biomni/know_how/loader.py#L1-L9), [retriever.py](biomni/model/retriever.py#L19-L24)

## What Lives in the Library

The library is a plain directory of markdown files shipped inside the package at `biomni/know_how/`. Two representative documents define the pattern: `sgRNA_design_guide.md`, a three-tiered protocol for finding or designing guide RNAs (validated database first, then CRISPick pre-computed datasets, then de novo design), and `single_cell_annotation.md`, a best-practices guide for cell type annotation. Guides may also reference bundled data assets — for example, the sgRNA guide points to a curated CSV of 300+ validated Addgene sgRNAs and a file of CRISPick download links, both stored in the `biomni/know_how/resource/` subdirectory. This is a deliberate design: **documents carry procedures, resources carry the data those procedures operate on**, so a guide can instruct the agent to `pd.read_csv` a local file during task execution.

Sources: [sgRNA_design_guide.md](biomni/know_how/sgRNA_design_guide.md#L1-L17), [sgRNA_design_guide.md](biomni/know_how/sgRNA_design_guide.md#L46-L50), [sgRNA_design_guide.md](biomni/know_how/sgRNA_design_guide.md#L168-L170)

## The Document Format Contract

Every know-how document follows an informal but consistently parsed markdown convention, which the loader depends on. The file begins with a single `# ` H1 title, followed by a `## Metadata` section of `**Field**: value` lines, and a `## Overview` section whose first paragraph doubles as the document description. Here is the exact structure from the sgRNA guide:

| Region | Markdown Form | What the Loader Extracts |
|---|---|---|
| Title | `# sgRNA Design Guide: ...` | Document display name (first H1 wins; filename is fallback) |
| Metadata | `## Metadata` with `**Authors**:`, `**Version**:`, `**License**:`, etc. | Structured dict; `Short Description` overrides auto-extracted description |
| Description | `## Overview` first paragraph | Retrieval-facing summary, truncated to 200 characters |
| Body | Everything after metadata | Full guidance, delivered with metadata stripped out |

The metadata contract matters beyond documentation hygiene: fields like `License` and `Commercial Use` are actively consumed by the agent's commercial-mode filter, discussed below.

> [!TIP]
> The loader skips any document whose filename is ALL-CAPS (e.g., `README.MD`, `QUICK_START.MD`) — an intentional guard so meta-documentation never leaks into agent retrieval. When adding a new guide, use lowercase or mixed-case filenames or it will be silently invisible.

Sources: [loader.py](biomni/know_how/loader.py#L37-L39), [loader.py](biomni/know_how/loader.py#L64-L86), [loader.py](biomni/know_how/loader.py#L130-L161), [sgRNA_design_guide.md](biomni/know_how/sgRNA_design_guide.md#L5-L17)

## Inside KnowHowLoader

`KnowHowLoader` (in `biomni/know_how/loader.py`) is the ingestion engine. On construction it defaults to its own package directory, globs every `*.md` file, and builds an in-memory dictionary keyed by document ID (the filename without extension). Each entry stores both the raw content and a **metadata-stripped variant** produced by `_strip_metadata`, which removes the `## Metadata` block and its surrounding `---` separators so the agent reads clean procedural content rather than licensing boilerplate.

```mermaid
flowchart LR
    subgraph Disk["biomni/know_how/"]
        M1["sgRNA_design_guide.md"]
        M2["single_cell_annotation.md"]
        SKIP["README.md etc. — skipped (ALL-CAPS)"]
        R["resource/*.csv, *.txt"]
    end
    subgraph KL["KnowHowLoader"]
        G["_load_documents()<br/>glob *.md, skip meta files"]
        E["_extract_metadata()<br/>title + description + fields"]
        S["_strip_metadata()<br/>clean body content"]
        D["documents dict<br/>id → name, description,<br/>content, metadata"]
    end
    A1["A1 agent"]
    M1 --> G
    M2 --> G
    SKIP -.->|"excluded"| G
    G --> E --> D
    G --> S --> D
    D -->|"get_document_summaries()"| A1
```

The public API is small and beginner-friendly:

| Method | Purpose |
|---|---|
| `get_all_documents()` | Full document dicts (id, name, description, content, metadata) |
| `get_document_by_id(doc_id)` | Single document lookup, `None` if missing |
| `get_document_summaries()` | Lightweight id/name/description triples — this is what retrieval sees |
| `add_custom_document(...)` | Register a document programmatically, no file on disk required |
| `get_document_metadata(doc_id)` | Inspect fields like authors, license, version |
| `remove_document(doc_id)` / `reload()` | Lifecycle management |

Note the deliberate two-tier design: `get_document_summaries()` returns short descriptions suitable for stuffing into a selection prompt, while full `content` is only needed for documents that actually get selected — an economical pattern when the selection LLM must scan the whole catalog.

Sources: [loader.py](biomni/know_how/loader.py#L11-L26), [loader.py](biomni/know_how/loader.py#L28-L62), [loader.py](biomni/know_how/loader.py#L165-L224), [loader.py](biomni/know_how/loader.py#L226-L279), [loader.py](biomni/know_how/loader.py#L345-L348)

## The Retrieval Mechanism: LLM-as-Selector

Know-how retrieval shares one mechanism with every other resource category: `ToolRetriever.prompt_based_retrieval` in `biomni/model/retriever.py`. There are no embeddings and no vector store here — selection is **LLM-as-selector**. The retriever receives a dictionary whose keys are `tools`, `data_lake`, `libraries`, and `know_how`, formats each category as an index-numbered list (`0. name: description`), and asks a single LLM call (defaulting to `gpt-4o` via LangChain) to return the indices of relevant items per category in a strict response format like `KNOW_HOW: [0, 1]`.

The prompt engineering is worth studying. Selection is deliberately **generous rather than precise** — the instructions say "include resources that might be useful... even if they're not explicitly mentioned in the query," and guideline 7 specifically tells the selector to include know-how documents that "provide relevant protocols, best practices, or troubleshooting guidance." This bias toward recall over precision makes sense for a biomedical agent: missing a relevant protocol guide costs more than carrying an unused one. Responses are parsed with a tolerant regex (`KNOW[-_]HOW:`), accepting either hyphen or underscore, and out-of-range indices are safely dropped.

> [!TIP]
> The parser normalizes Responses-API content-block lists before regex matching, so retrieval works across LangChain chat models and raw callable LLMs alike. If you swap in a custom LLM, you only need it to return text containing the index-list format — the retriever handles both `llm.invoke([HumanMessage(...)])` and plain `llm(prompt)` call styles.

Sources: [retriever.py](biomni/model/retriever.py#L14-L26), [retriever.py](biomni/model/retriever.py#L47-L51), [retriever.py](biomni/model/retriever.py#L77-L89), [retriever.py](biomni/model/retriever.py#L92-L102), [retriever.py](biomni/model/retriever.py#L124-L132), [retriever.py](biomni/model/retriever.py#L196-L200)

## End-to-End Retrieval Flow

Putting the pieces together, here is the complete lifecycle of a know-how document, from file to guidance, and how it interleaves with the A1 agent's construction and query handling:

```mermaid
sequenceDiagram
    participant D as know_how/*.md files
    participant KL as KnowHowLoader
    participant A1 as A1 Agent
    participant TR as ToolRetriever
    participant LLM as Selection LLM
    participant SP as System Prompt

    Note over D,KL: Agent initialization (A1.__init__)
    D->>KL: parse markdown, extract metadata
    KL->>A1: documents loaded (+ commercial-mode filter)
    Note over A1: prints "Loaded N know-how documents"

    Note over A1,LLM: Per query (when use_tool_retriever=True)
    A1->>TR: query + summaries {tools, data_lake, libraries, know_how}
    TR->>LLM: formatted selection prompt
    LLM-->>TR: "KNOW_HOW: [0, 2]"
    TR-->>A1: filtered know_how subset
    A1->>SP: inject selected guidance
```

Two integration details in the A1 constructor anchor this flow. First, `self.know_how_loader = KnowHowLoader()` runs unconditionally at agent startup — know-how is always available, even when the tool retriever itself is disabled. Second, when `commercial_mode=True`, the agent calls `_filter_know_how_for_commercial_mode()`, which removes any document whose metadata restricts commercial use, mirroring how the agent swaps in `env_desc_cm.py` for commercial-safe datasets. The loader's metadata contract is thus not decorative — it is the enforcement point for license compliance across the whole resource stack.

Sources: [a1.py](biomni/agent/a1.py#L18-L20), [a1.py](biomni/agent/a1.py#L208-L219), [a1.py](biomni/agent/a1.py#L876-L880), [retriever.py](biomni/model/retriever.py#L19-L24)

## Pattern Comparison: Know-How vs. Other Resource Categories

It helps beginners to see how know-how retrieval compares to the sibling retrieval systems you'll meet elsewhere in the Deep Dive section:

| Dimension | Know-How Documents | Data Lake | Software Libraries | Tools |
|---|---|---|---|---|
| Source format | Markdown in package directory | Parquet/CSV files on S3 | Package name + description dict | Python functions + API schemas |
| Selection unit | Document summary | Dataset name + description | Library name + description | Tool name + description |
| Selection mechanism | Same LLM-as-selector call | Same | Same | Same |
| License gating | `Commercial Use` metadata field | `env_desc_cm.py` swap | `env_desc_cm.py` swap | N/A |
| Consumed as | Procedural guidance text | Executable data files | Importable code | Callable functions |

The uniformity is the architectural insight: **everything the agent knows about is normalized to a `name: description` pair, and one retrieval prompt selects across all four categories simultaneously**, so relevance decisions are made with global context rather than per-category silos.

Sources: [retriever.py](biomni/model/retriever.py#L28-L45), [a1.py](biomni/agent/a1.py#L100-L113)

## Extending the Library

You can contribute know-how in two ways. The durable path is adding a markdown file following the format contract above — H1 title, `## Metadata` with `**Short Description**`, `**License**`, and `**Commercial Use**` fields, `## Overview`, then the body — and it will be picked up on the next agent construction. The programmatic path is `add_custom_document(doc_id, name, description, content, metadata)`, which injects a document at runtime without touching disk; useful for dynamically generated guidance or testing. If your guide references data assets, place them under `biomni/know_how/resource/` and reference them by relative path from the guide body, as the sgRNA guide does.

Sources: [loader.py](biomni/know_how/loader.py#L258-L279), [sgRNA_design_guide.md](biomni/know_how/sgRNA_design_guide.md#L46-L51)

## Where to Go Next

Know-how retrieval is one lane of a broader resource-selection highway. To understand the full retrieval prompt and its treatment of tools and datasets, continue to [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection), then survey what those tools actually do in [Domain Tool Library Tour](15-domain-tool-library-tour). To see how the agent's overall LangGraph workflow consumes retrieved resources, read [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow). For license-related configuration that interacts with commercial-mode filtering, see [Configuration System Reference](20-configuration-system-reference), and for contributing your own resources beyond know-how, follow [Adding Data and Software](25-adding-data-and-software).
