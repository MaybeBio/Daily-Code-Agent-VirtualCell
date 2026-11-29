

Every biomedical capability Biomni's agent can invoke — from single-cell annotation to literature search — exists in the codebase as a *pair*: a plain Python function that does the work, and a structured description that lets the LLM reason about it. This page explains the description schema contract, the `ToolRegistry` class that validates and indexes those descriptions, and the runtime path by which new tools join the catalog. Retrieval mechanics over the registry are covered in [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection); the individual domains are toured in [Domain Tool Library Tour](15-domain-tool-library-tour).

## Two Data Structures, One Catalog

The A1 agent maintains tool knowledge in two complementary structures. The first is `module2api`, a dictionary mapping each domain module to its list of API schema dicts, assembled at agent initialization via `read_module2api()`. The second is the `ToolRegistry`, a flat, integer-indexed collection instantiated from that same mapping — but only when tool retrieval is enabled. The agent constructs the registry from `module2api`, then pairs it with a `ToolRetriever` so tools can be selected on demand rather than dumped into every prompt.

```
if self.use_tool_retriever:
    self.tool_registry = ToolRegistry(module2api)
    self.retriever = ToolRetriever()
```

This dual representation is a deliberate division of labor: the nested `module2api` dict preserves domain grouping (useful for prompt organization and execution binding by module), while the registry flattens everything into a uniform, addressable index. Custom tools injected at runtime are appended to *both* structures, keeping them consistent.

Sources: [a1.py](biomni/agent/a1.py#L195-L210), [a1.py](biomni/agent/a1.py#L20-L44)

## Architecture Overview

The following diagram traces how tool descriptions flow from static files into the runtime registry and out to both the LLM-facing prompt and the retrieval subsystem:

```mermaid
flowchart LR
    subgraph Static["Static Artifacts (per domain)"]
        TD["biomni/tool/*.py<br/>Python implementations"]
        DESC["biomni/tool/tool_description/*.py<br/>description = [schema dicts]"]
    end
    subgraph Assembly["Agent Initialization"]
        RM2A["read_module2api()"] --> M2A["module2api dict<br/>{module: [schemas]}"]
    end
    subgraph Runtime["Runtime Catalog"]
        REG["ToolRegistry<br/>validate → id → document_df"]
        RET["ToolRetriever"]
        ADD["agent.add_tool(fn)<br/>LLM schema generation"]
    end
    subgraph Consumers
        PROMPT["System prompt<br/>(tool catalog for LLM)"]
        EXEC["Tool execution layer<br/>(function binding)"]
    end
    DESC --> RM2A
    M2A --> REG
    REG --> RET
    RET --> PROMPT
    ADD --> M2A
    ADD --> REG
    M2A --> EXEC
```

> [!TIP]
> Notice that the registry's `document_df` is not merely bookkeeping — its `(docid, document_content)` shape is a retrieval corpus in disguise, with each full schema dict stored as the "document." This is what makes the registry directly consumable by information-retrieval machinery downstream.

Sources: [a1.py](biomni/agent/a1.py#L205-L210), [tool_registry.py](biomni/tool/tool_registry.py#L15-L18)

## The Tool Schema Contract

Every tool — curated or dynamically added — must conform to one schema shape. The `ToolRegistry` enforces its minimal form: a tool dict must contain `name`, `description`, and `required_parameters`, or registration raises `ValueError("Invalid tool format")`. The curated descriptions in `tool_description/` extend this with `optional_parameters`, and each parameter itself carries `name`, `type`, `description`, and `default`.

| Field | Required | Contents | Purpose |
|---|---|---|---|
| `name` | Yes | Function identifier, e.g. `annotate_celltype_scRNA` | Lookup key for execution and registry queries |
| `description` | Yes | Concise summary of what the tool does | Primary signal for LLM tool selection |
| `required_parameters` | Yes | List of param dicts (`name`, `type`, `description`, `default`) | Mandatory arguments the LLM must supply |
| `optional_parameters` | Curated only | Same param dict shape | Tunable arguments with defaults |
| `id` | Assigned | Sequential integer set by the registry | Stable reference for retrieval hits |
| `module` | Custom tools only | Source module name | Execution-time function binding |

A concrete curated entry illustrates the pattern — a schema for the `annotate_celltype_scRNA` tool with four required parameters (AnnData filename, data directory, data info, data lake path) and three optional ones (clustering method, LLM choice, composition DataFrame), each with typed defaults like `"leiden"` and `"claude-3-5-sonnet-20241022"`:

```python
{
    "description": "Annotate cell types based on gene markers and transferred "
                   "labels using LLM. After leiden clustering, annotate clusters "
                   "using differentially expressed genes and optionally "
                   "incorporate transferred labels from reference datasets.",
    "name": "annotate_celltype_scRNA",
    "required_parameters": [
        {"name": "adata_filename", "type": "str", "default": None, ...},
        ...
    ],
}
```

Sources: [tool_registry.py](biomni/tool/tool_registry.py#L24-L34), [tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L1-L54)

## Description–Implementation Separation

Biomni's tool catalog strictly separates *what a tool is* from *what a tool does*. The 22 domain modules under `biomni/tool/` (e.g., `genomics.py`, `immunology.py`, `pharmacology.py`) contain ordinary Python functions with fully typed signatures — for example, `unsupervised_celltype_transfer_between_scRNA_datasets` in `genomics.py` is a standard function importing scanpy and popv internally, with no registration decorator. Their LLM-facing counterparts live in `biomni/tool/tool_description/`, where each file exports a bare `description` list of schema dicts, carrying no executable logic at all.

This one-to-one mirroring across 22 domains (biochemistry through systems biology, plus `database.py`, `protocols.py`, and `support_tools.py` on both sides) yields three practical benefits:

| Concern | Implementation module | Description module |
|---|---|---|
| Audience | Python runtime / developer | LLM prompt / retrieval index |
| Heavy dependencies | Imported eagerly (torch, esm, scanpy) | Never imported |
| Source of truth for signatures | Type hints + docstrings | Hand-curated schema dicts |
| Change cadence | Algorithmic fixes | Prompt-quality tuning |

> [!TIP]
> The schema text in `tool_description/` is effectively prompt engineering surface area: because descriptions are data rather than docstring reflections, description quality can be iterated without touching — or re-importing — the scientific stack behind each tool.

Sources: [tool/genomics.py](biomni/tool/genomics.py#L18-L37), [tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L1-L54)

## Inside ToolRegistry

`ToolRegistry` is a deliberately small class (~90 lines, no external dependencies beyond pandas and pickle). Its constructor flattens the incoming `{module: [tools]}` dict, validates and registers each tool, then materializes the retrieval corpus. Tools receive monotonically increasing integer IDs from a `next_id` counter, making every tool addressable from four directions.

| Method | Behavior | Lines |
|---|---|---|
| `register_tool(tool)` | Validates schema, assigns `id`, appends | [tool_registry.py](biomni/tool/tool_registry.py#L24-L30) |
| `validate_tool(tool)` | Checks presence of `name`, `description`, `required_parameters` | [tool_registry.py](biomni/tool/tool_registry.py#L32-L34) |
| `get_tool_by_name` / `get_tool_by_id` | Linear-scan lookups returning the full schema dict | [tool_registry.py](biomni/tool/tool_registry.py#L36-L46) |
| `get_id_by_name` / `get_name_by_id` | Cross-mapping between identifiers | [tool_registry.py](biomni/tool/tool_registry.py#L48-L58) |
| `list_tools()` | Compact `[{name, id}]` summary | [tool_registry.py](biomni/tool/tool_registry.py#L60-L61) |
| `remove_tool_by_id` / `remove_tool_by_name` | Filter-based deletion, returns success flag | [tool_registry.py](biomni/tool/tool_registry.py#L63-L77) |
| `save_registry` / `load_registry` | Pickle persistence of the entire registry object | [tool_registry.py](biomni/tool/tool_registry.py#L79-L89) |

The constructor also builds `self.document_df`, a two-column pandas DataFrame (`docid`, `document_content`) where each row pairs a tool's integer ID with its complete schema dict — the substrate on which retrieval scoring operates.

Sources: [tool_registry.py](biomni/tool/tool_registry.py#L6-L34), [tool_registry.py](biomni/tool/tool_registry.py#L36-L89)

## Adding Tools at Runtime: `agent.add_tool()`

Tools are not limited to the curated catalog. `A1.add_tool(api)` accepts any Python callable and shepherds it through schema generation, registration, and execution binding. The LLM-generated schema is defensive by design: missing fields are backfilled (`name` from the function, a fallback description, empty `required_parameters`), a `module` key is injected for later binding, and the resulting schema flows into *three* destinations — the registry (wrapped in try/except so registry failure doesn't block tool addition), `module2api` (with name-based deduplication so re-adding updates rather than duplicates), and an internal `_custom_functions` store that makes the original callable available to the execution namespace.

```mermaid
flowchart TD
    A["Python callable passed to add_tool()"] --> B["inspect.getsource()"]
    B --> C["function_to_api_schema()<br/>LLM extraction, up to 7 retries,<br/>ast.literal_eval parsing"]
    C --> D{"Schema dict valid?"}
    D -- no --> E["ValueError raised"]
    D -- yes --> F["Backfill defaults:<br/>name / description / required_parameters"]
    F --> G["schema['module'] = source module"]
    G --> H["tool_registry.register_tool(schema)<br/>(non-fatal on failure)"]
    G --> I["module2api[module] append or<br/>update existing by name"]
    H --> J["Rebuild document_df<br/>from registry state"]
    I --> K["_custom_functions[name] = original callable<br/>(enables execution)"]
    J --> K
```

The schema-generation step itself (`function_to_api_schema` in `biomni/utils.py`) is worth noting: it prompts the LLM with an exact target format, applies strict formatting rules (`default: None` rather than `null`, capitalized `True`/`False`, no fabricated optional parameters, no return types), wraps the LLM with structured output, and retries up to seven times on parse failure before giving up.

Sources: [a1.py](biomni/agent/a1.py#L225-L330), [utils.py](biomni/utils.py#L251-L290)

## The `@tool` Decorator Path

For file-based tool collection, `biomni/tool/__init__.py` re-exports `get_tool_decorated_functions` from `biomni.utils`. This utility parses a target file with Python's `ast` module, collects the names of any functions decorated with `@tool` (bare name or call form), then dynamically imports the module and returns the live function objects. It is the lightweight entry point for authors who prefer annotating implementations directly over maintaining a separate description file.

Sources: [tool/__init__.py](biomni/tool/__init__.py#L1), [utils.py](biomni/utils.py#L356-L397)

## From Registry to Selection and Execution

The registry's final consumers split into two paths. On the *selection* path, `process_bio_retrieval_ducoment` (the function name's typo is verbatim in the codebase) flattens each schema dict in `document_df` into a single searchable string — name, description, URL, and JSON-serialized required/optional parameters — producing an IR corpus mapped back to tool names. `ToolRetriever.prompt_based_retrieval` then renders available resources as numbered `index. name: description` lines and asks an LLM to return relevant indices per category (tools, data lake, libraries, know-how), regex-parsing the response into concrete selections. The full retrieval strategy — embedding indexes, prompt heuristics, and resource triage — is detailed in [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection).

On the *execution* path, `api_schema_to_langchain_tool` converts a schema dict into a LangChain `StructuredTool`: it resolves the implementing function from the owning module, wraps it with a safe-execute decorator (exceptions become string returns rather than crashes), builds a dynamic Pydantic input model from the parameter list using a type-name mapping (`"str" → str`, `"pandas" → pd.DataFrame`, `eval` fallback for exotic types), and attaches the schema to a `CustomBaseModel` subclass so that validation failures render a rich, LLM-friendly error message listing required parameters, per-field errors, and any missing inputs.

| Path | Input | Artifact | Consumer |
|---|---|---|---|
| Selection | `document_df` | Flattened IR corpus + numbered resource list | `ToolRetriever` → LLM index parsing |
| Execution | Schema dict + module name | `StructuredTool` with typed Pydantic input model | LLM tool-call → safe function invocation |

Sources: [utils.py](biomni/utils.py#L400-L430), [retriever.py](biomni/model/retriever.py#L14-L152), [utils.py](biomni/utils.py#L532-L579), [utils.py](biomni/utils.py#L466-L519)

## Key Takeaways

The tool registry system is best understood as three layers with clean contracts. Static artifacts establish a strict schema (`name` + `description` + parameter lists) duplicated across 22 implementation/description domain pairs. The `ToolRegistry` turns that nested catalog into a validated, ID-indexed, DataFrame-backed runtime corpus. And two extension mechanisms — LLM-schematized `add_tool()` for ad-hoc callables and the AST-scanned `@tool` decorator for annotated files — funnel new entries through the same validation and indexing path as curated tools, so the retrieval and execution layers never need to distinguish provenance.

Sources: [tool_registry.py](biomni/tool/tool_registry.py#L6-L34), [a1.py](biomni/agent/a1.py#L225-L330), [utils.py](biomni/utils.py#L251-L290)

## Where to Go Next

- [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection) — how `document_df` and the prompt-based retriever decide which tools reach the LLM
- [Domain Tool Library Tour](15-domain-tool-library-tour) — the actual capabilities inside each of the 22 domain modules
- [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts) — how a selected tool call is actually run
- [MCP External Tool Integration](17-mcp-external-tool-integration) — extending the catalog with external MCP servers
- [Contributing New Tools](24-contributing-new-tools) — the contributor workflow for adding entries to both the implementation and description trees