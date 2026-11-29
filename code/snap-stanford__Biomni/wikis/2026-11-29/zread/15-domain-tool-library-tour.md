
![Biomni logo](https://github.com/snap-stanford/Biomni/blob/main/figs/biomni_logo.png?raw=true)

# Domain Tool Library Tour

Biomni's power as a biomedical research agent comes from the ~thousands of domain-specific tools it can invoke. This page is a guided tour of the **domain tool library** — the collection of Python modules under `biomni/tool/`, one per biological discipline — covering how the library is organized, the code/description dual-file pattern every domain follows, and how a plain Python function becomes an agent-callable tool. This page sits between the registry mechanics ([Tool Registry and Descriptions](13-tool-registry-and-descriptions)) and retrieval logic ([Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection)): here we walk the library's shelves themselves.

## Where the Library Lives: One Module per Domain

The library is flat and convention-driven: each biological domain gets a single Python module in `biomni/tool/`, named exactly after the domain (`genomics.py`, `immunology.py`, `pharmacology.py`, ...). Alongside the domain modules sit a few cross-cutting utility modules (`database.py`, `literature.py`, `lab_automation.py`, `protocols.py`, `support_tools.py`), a companion metadata directory `tool_description/`, and the `ToolRegistry` implementation in `tool_registry.py`. The authoritative list of all 22 loadable modules is hard-coded in `read_module2api()`, which imports `biomni.tool.tool_description.<field>` for each field and builds a mapping from `biomni.tool.<field>` (the implementation module) to that module's `description` metadata [utils.py](biomni/utils.py#L845-L876).

The supporting subdirectories round out the library: `protocols/` holds protocol-specific tool packages, `schema_db/` stores structured schemas used by database query tools, and `example_mcp_tools/` contains examples for plugging in external MCP servers ([MCP External Tool Integration](17-mcp-external-tool-integration)). Notably, the package's public surface is minimal — `biomni/tool/__init__.py` does nothing but re-export `get_tool_decorated_functions` from `biomni.utils`, so all tool consumption flows through utilities rather than importing domain modules directly [__init__.py](biomni/tool/__init__.py#L1-L2).

```
biomni/tool/
├── biochemistry.py      ├── genetics.py         ├── physiology.py
├── bioengineering.py    ├── genomics.py         ├── synthetic_biology.py
├── bioimaging.py        ├── glycoengineering.py ├── systems_biology.py
├── biophysics.py        ├── immunology.py       ├── literature.py
├── cancer_biology.py    ├── microbiology.py     ├── lab_automation.py
├── cell_biology.py      ├── molecular_biology.py├── protocols.py
├── database.py          ├── pathology.py        ├── support_tools.py
├── pharmacology.py      ├── tool_registry.py    ├── protocols/
└── tool_description/    ├── schema_db/          └── example_mcp_tools/
```

Sources: [utils.py](biomni/utils.py#L845-L876), [__init__.py](biomni/tool/__init__.py#L1-L2)

## The Dual-File Pattern: Code and Its Description

Every domain follows a strict **two-file contract**. The implementation file (`biomni/tool/<domain>.py`) contains the executable Python functions; the description file (`biomni/tool/tool_description/<domain>.py`) contains a module-level `description` list — structured dictionaries describing each tool's name, purpose, and parameter schema. This separation is the library's central design decision: the agent never reads your source code, it reads the description. For example, `tool_description/genomics.py` exposes `annotate_celltype_scRNA` with four `required_parameters` (`adata_filename`, `data_dir`, `data_info`, `data_lake_path`) and three `optional_parameters` with defaults and types [tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L1-L54).

The schema dictionary shape is uniform across all 22 domains, which is exactly what makes downstream machinery (prompt rendering, retrieval, registry validation) possible without per-domain special cases:

| Schema Key | Purpose | Example (from `annotate_celltype_scRNA`) |
|---|---|---|
| `name` | Unique tool identifier the agent calls by | `"annotate_celltype_scRNA"` |
| `description` | Natural-language summary shown to the LLM | Cell-type annotation from scRNA-seq markers |
| `required_parameters` | List of `{name, type, description, default}` the agent must supply | `adata_filename: str` |
| `optional_parameters` | Same shape, with defaults the agent may override | `cluster: str = "leiden"` |

The one-to-one pairing is enforced by naming convention, not by code: `read_module2api()` maps `"biomni.tool.genomics"` → the `description` list imported from `biomni.tool.tool_description.genomics` [utils.py](biomni/utils.py#L871-L876). The flat dictionary is also rendered to plain text for prompts via `textify_api_dict()`, which formats each tool's name, description, and required/optional parameters into the agent's system context [utils.py](biomni/utils.py#L807-L842).

```mermaid
flowchart LR
    subgraph "Per domain: two files, one contract"
        A["biomni/tool/genomics.py<br/>(executable functions)"] <-->|"name must match"| B["biomni/tool/tool_description/genomics.py<br/>(description list of schemas)"]
    end
    B --> C["read_module2api()<br/>builds module → schema map"]
    C --> D["textify_api_dict()<br/>renders tool catalog for prompts"]
    C --> E["api_schema_to_langchain_tool()<br/>binds schema to function"]
```

> [!TIP]
> The description file is the real API surface. If you rename a function in `biomni/tool/genomics.py` but forget `tool_description/genomics.py`, tool binding breaks silently — `api_schema_to_langchain_tool` resolves implementations by `getattr(module, schema["name"])` at call time, so nothing fails until the agent actually tries to invoke the tool.

Sources: [tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L1-L54), [utils.py](biomni/utils.py#L871-L876), [utils.py](biomni/utils.py#L807-L842)

## Anatomy of a Domain Tool: A Genomics Case Study

Domain tools are deliberately **boring Python functions** — typed arguments in, an LLM-readable string out — wrapping heavyweight scientific packages behind a thin interface. The largest domain, `genomics.py` (2,760 lines), opens by importing its backend stack directly: `scanpy`, `popv` (imported lazily inside functions), `gget`, `gseapy`, `pybiomart`, `esm`, and `torch` [genomics.py](biomni/tool/genomics.py#L1-L16). A representative tool, `unsupervised_celltype_transfer_between_scRNA_datasets`, shows the pattern end to end: it accepts paths to annotated and unannotated `h5ad` files plus method-selection boolean flags (e.g., `SCANVI_POPV=True`, `KNN_SCVI=False`), runs the popV pipeline (`Process_Query` → `annotate_data`), and returns a newline-joined log of `steps` rather than the annotated AnnData object [genomics.py](biomni/tool/genomics.py#L18-L105).

Two details in this example generalize across the whole library. First, boolean method flags are used "to decrease chance of LLM generation and parsing errors" (the code comment says exactly this) — flat named booleans are safer for an LLM to emit correctly than nested config structures [genomics.py](biomni/tool/genomics.py#L78-L89). Second, the return value is a narrative execution trace ("Loading reference annotated dataset from...", "Annotation completed. Results saved to..."), because tool outputs flow back into the LLM's reasoning context as text — not into a human-facing UI. A second tool, `interspecies_gene_conversion`, illustrates the API-wrapping flavor: it converts ENSEMBL gene IDs across species using BioMart homology mappings [genomics.py](biomni/tool/genomics.py#L108-L120).

> [!TIP]
> When reading (or writing) a domain tool, look for three signatures of the house style: (1) lazy imports of heavy packages inside the function body to keep module load fast, (2) flat primitive-typed parameters with defaults instead of complex objects, and (3) string returns that narrate what happened. Any tool violating these conventions will still register — but the agent will handle it less reliably.

Sources: [genomics.py](biomni/tool/genomics.py#L1-L16), [genomics.py](biomni/tool/genomics.py#L18-L105), [genomics.py](biomni/tool/genomics.py#L108-L120)

## From Python Functions to Agent-Callable Tools

The bridge from description schema to executable tool is `api_schema_to_langchain_tool()`. Given a schema dict, it imports the implementation module, resolves the function by name, wraps it with `safe_execute_decorator` (which converts any raised exception into a returned error string instead of crashing the agent loop [utils.py](biomni/utils.py#L522-L529)), dynamically builds a Pydantic input model from the schema's parameter types via a `type_mapping` table (`"str"`→`str`, `"bool"`→`bool`, `"List[str]"`→`list[str]`, etc.), and finally constructs a LangChain `StructuredTool` with `return_direct=True` [utils.py](biomni/utils.py#L532-L586). The end-to-end flow a tool takes from shelf to agent:

```mermaid
flowchart TD
    A["tool_description/&lt;domain&gt;.py<br/>description list"] --> B["read_module2api()<br/>22 fields loaded via importlib"]
    B --> C["api_schema_to_langchain_tool()<br/>getattr(module, schema name)"]
    C --> D["safe_execute_decorator<br/>exceptions → error strings"]
    C --> E["Pydantic Input model<br/>from type_mapping"]
    D --> F["StructuredTool<br/>name + description + args_schema"]
    E --> F
    F --> G["ToolRegistry<br/>flat integer IDs + document_df"]
    G --> H["A1 agent / retriever<br/>tool selection & execution"]
```

> [!TIP]
> The `return_direct=True` flag on every StructuredTool means tool output goes to the conversation verbatim — which is why the "return a narrative string" convention matters. A tool returning a raw DataFrame forces the framework to stringify it in whatever shape it happens to be; returning a curated step-log keeps the agent's context clean and parseable.

Sources: [utils.py](biomni/utils.py#L522-L529), [utils.py](biomni/utils.py#L532-L586)

## The ToolRegistry: Flat IDs for Retrieval

`tool_registry.py` implements the in-memory index over the whole library. Its constructor consumes the module→tool-list dictionary produced upstream, flattens every tool into a single list with sequential integer IDs, validates each entry against three required keys (`name`, `description`, `required_parameters`), and builds a `document_df` DataFrame of `(docid, document_content)` pairs — the retrieval-ready view that the tool retriever consumes ([Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection)) [tool_registry.py](biomni/tool/tool_registry.py#L6-L30). The class is a straightforward CRUD facade over that list, with pickle-based persistence for reuse across sessions:

| Method | Behavior | Lines |
|---|---|---|
| `register_tool` / `validate_tool` | Enforces `{name, description, required_parameters}` keys; assigns next integer ID | [tool_registry.py](biomni/tool/tool_registry.py#L24-L34) |
| `get_tool_by_name` / `get_tool_by_id` / `get_id_by_name` / `get_name_by_id` | Linear-scan bidirectional lookups | [tool_registry.py](biomni/tool/tool_registry.py#L36-L58) |
| `list_tools` | Returns `[{"name", "id"}]` summaries | [tool_registry.py](biomni/tool/tool_registry.py#L60-L61) |
| `remove_tool_by_id` / `remove_tool_by_name` | Filters the tool list in place | [tool_registry.py](biomni/tool/tool_registry.py#L63-L77) |
| `save_registry` / `load_registry` | Pickle serialization of the whole registry | [tool_registry.py](biomni/tool/tool_registry.py#L79-L89) |

Sources: [tool_registry.py](biomni/tool/tool_registry.py#L6-L30), [tool_registry.py](biomni/tool/tool_registry.py#L24-L89)

## Domain Catalog at a Glance

The 22 loadable modules divide into seventeen life-science domains and five cross-cutting utility libraries. Each domain module aggregates the standard computational tasks of its field — the kinds of routines `PaperTaskExtractor` is designed to harvest from papers as "extremely common, generalizable computational tasks implementable with Python or Linux code" ([env_collection.py](biomni/agent/env_collection.py#L44-L60)). Since every module follows the same dual-file pattern, exploring any of them is identical: read the functions in `biomni/tool/<domain>.py` and the schema list in `biomni/tool/tool_description/<domain>.py` (e.g., genomics' description file alone carries 841 lines of tool metadata) [tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L1-L54).

| Module | Category | Focus |
|---|---|---|
| `genomics`, `molecular_biology`, `genetics`, `cell_biology` | Omics & molecular | Sequence/variant analysis, gene conversion, single-cell annotation (verified: popV, scanpy, gget, pybiomart backends) |
| `immunology`, `microbiology`, `cancer_biology` | Organismal & disease | Immune, microbial, and oncology analyses |
| `biochemistry`, `biophysics`, `pharmacology`, `glycoengineering` | Molecular sciences | Protein/chemical interaction and drug analyses |
| `systems_biology`, `synthetic_biology`, `bioengineering` | Engineering-flavored | Network modeling and bio-design workflows |
| `bioimaging`, `pathology`, `physiology` | Measurement sciences | Image and physiological data processing |
| `database` | Utility | Structured queries over the bundled biomedical data lake ([Biomedical Database Query Tools](16-biomedical-database-query-tools)) |
| `literature` | Utility | Search and retrieval over scientific literature |
| `lab_automation`, `protocols` | Utility | Lab robotics (see the pylabrobot tutorial) and protocol knowledge |
| `support_tools` | Utility | Agent-support primitives (code execution helpers like `run_python_repl`) |

Sources: [utils.py](biomni/utils.py#L846-L869), [tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L1-L54)

## Where the Backend Packages Come From

Domain tools lean heavily on an enormous preinstalled scientific stack, and that stack is documented — not just installed. `env_desc.py` maintains a `library_content_dict` describing every available Python/R package for the agent: bioinformatics cores (`biopython`, `scanpy`, `anndata`, `gget`, `gseapy`, `pysam`), cheminformatics and structural tools (`rdkit`, `openbabel`, `openmm`, `deeppurpose`), imaging and deep-learning frameworks (`opencv-python`, `scikit-image`, `nnunet`), and data-science staples (`pandas`, `scikit-learn`, `faiss-cpu`) [env_desc.py](biomni/env_desc.py#L82-L150). These are the exact packages the domain modules import — `genomics.py` imports `scanpy`, `gget`, `gseapy`, `esm`, and `torch` in its header, matching the documented catalog [genomics.py](biomni/tool/genomics.py#L1-L16). The same file also catalogs the ~79 bundled data-lake datasets (DepMap, MSigDB, DisGeNET, GTEx, DDInter, ...) that database tools and tools like `annotate_celltype_scRNA` (whose schema includes a `data_lake_path` parameter) operate on [env_desc.py](biomni/env_desc.py#L2-L79) — a deeper treatment belongs to [Data Lake and Environment Catalog](18-data-lake-and-environment-catalog).

Sources: [env_desc.py](biomni/env_desc.py#L82-L150), [genomics.py](biomni/tool/genomics.py#L1-L16), [env_desc.py](biomni/env_desc.py#L2-L79)

## Navigating Further

You have now walked the library's shelves: one module per domain, a mirrored description file per module, string-returning functions over a massive preinstalled scientific stack, and a flat-ID registry as the index. Natural next steps by dependency order: understand how the registry and descriptions drive agent prompts in [Tool Registry and Descriptions](13-tool-registry-and-descriptions), then how relevant tools are selected per query in [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection). If you want to go deep on one shelf, [Biomedical Database Query Tools](16-biomedical-database-query-tools) dissects the `database` module; to connect shelves outside the repository, see [MCP External Tool Integration](17-mcp-external-tool-integration); and to add your own shelf, follow [Contributing New Tools](24-contributing-new-tools) — the dual-file pattern you just learned is exactly what you'll extend.
