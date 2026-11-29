

Tools are the functional backbone of Biomni: every capability the A1 agent exhibits — annotating single-cell data, querying biomedical databases, running enrichment analyses — is a Python function surfaced through a structured description system. This page is the definitive how-to guide for extending that surface area. It covers the **two-file contract** every community tool must satisfy, the exact schema the tool registry enforces, the LLM-assisted description generator, the end-to-end submission workflow, and a session-scoped runtime alternative (`A1.add_tool`) for tools you don't intend to merge upstream. Material specific to data sources and software environments is out of scope here and covered in [Adding Data and Software](25-adding-data-and-software).

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L15-L34), [biomni/tool/tool_registry.py](biomni/tool/tool_registry.py#L1-L31)

## The Two-File Contract: How Tools Are Organized

Every Biomni tool consists of two artifacts that live in mirrored, domain-partitioned directories. The **implementation** is a top-level Python function in `biomni/tool/<domain>.py` (e.g., `genomics.py`, `pharmacology.py`, `database.py` — about 20 domain modules). The **description** is a dictionary entry appended to the module-level `description` list in the corresponding `biomni/tool/tool_description/<domain>.py` file. This separation is deliberate: the implementation is what the sandbox executes, while the description is what the agent reads and the retriever indexes. At agent startup, `A1.__init__` calls `read_module2api()` to load all description files into a `module2api` mapping, validates each entry through `ToolRegistry`, and — when the tool retriever is enabled — builds a search corpus over the descriptions so the agent can semantically select relevant tools for a task.

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L15-L23), [biomni/tool/tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L1-L80), [biomni/agent/a1.py](biomni/agent/a1.py#L194-L210)

```mermaid
flowchart LR
    A["Implementation<br/>biomni/tool/&lt;domain&gt;.py"] -->|"paired with"| B["Description<br/>biomni/tool/tool_description/&lt;domain&gt;.py"]
    B -->|"read_module2api()"| C["module2api<br/>domain → schema list"]
    C --> D["ToolRegistry<br/>validate + assign IDs"]
    D --> E["ToolRetriever<br/>semantic tool selection"]
    E --> F["A1 Agent<br/>prompt + sandbox execution"]
    A -->|"executed at runtime"| F
```

The retrieval layer indexes each description by concatenating its `name`, `description`, and serialized parameters into a corpus document — which means the *quality of your description text directly determines whether the agent ever discovers your tool*. A precise, specific description is not documentation decoration; it is the tool's search engine optimization.

Sources: [biomni/utils.py](biomni/utils.py#L400-L423), [biomni/tool/tool_registry.py](biomni/tool/tool_registry.py#L12-L18)

## Contribution Workflow at a Glance

The canonical five-step workflow, as specified in the repository's contribution guide, proceeds from local implementation through description authoring to a reviewed pull request:

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L15-L34)

```mermaid
flowchart TD
    S1["1. Implement & test<br/>function locally"] --> S2{"Needs extra<br/>software?"}
    S2 -->|"Yes"| S2a["Append install script to<br/>biomni_env/new_software_VERSION.sh"] --> S3
    S2 -->|"No"| S3["2. Choose the domain category<br/>e.g. genomics, database"]
    S3 --> S4["3. Create tool description in<br/>tool_description/&lt;domain&gt;.py"]
    S4 --> S4a["Tip: auto-generate via<br/>function_to_api_schema + LLM"]
    S4a --> S5["4. Create a test prompt and<br/>verify the agent end-to-end"]
    S5 --> S6["5. Submit a pull request<br/>including your test prompt"]
```

Before starting, the guide asks that you have tested changes locally, follow existing code style, and include appropriate documentation; significant contributions are acknowledged with co-authorship invitations on resulting publications.

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L1-L13)

## Step 1: Implement the Tool Function

Implementations follow a consistent, observable pattern across the domain libraries. Study a real example — `unsupervised_celltype_transfer_between_scRNA_datasets` in the genomics module — and you'll find four conventions worth imitating: (1) the function is a **top-level `def` with type-hinted parameters**, so the schema generator and AST utilities can parse it; (2) it returns a **plain `str`**, typically a newline-joined progress log; (3) it **accumulates a `steps` list** describing each processing stage, giving the agent visibility into execution progress; and (4) **heavy imports happen inside the function body**, not at module top level, which keeps agent startup fast and isolates missing-dependency failures to tool invocation time.

Sources: [biomni/tool/genomics.py](biomni/tool/genomics.py#L20-L110)

```python
def my_new_tool(
    input_file: str,           # required parameter: type-hinted, no default
    method: str = "default",   # optional parameter: default value
) -> str:
    """One-line summary of what the tool does."""
    steps = []
    steps.append(f"Loading data from {input_file}")
    import scanpy as sc        # heavy imports inside the body
    # ... domain logic ...
    steps.append("Processing complete")
    return "\n".join(steps)
```

One further implementation nuance from the genomics example: method-selection boolean flags are passed as individually named arguments and gathered into a dictionary *before* branching — the code comments that this "passing arguments this way decreases chance of LLM generation and parsing errors." Prefer explicit, simply-typed parameters over nested config objects, because the agent must generate your call signature syntactically from the description alone.

Sources: [biomni/tool/genomics.py](biomni/tool/genomics.py#L95-L110), [biomni/utils.py](biomni/utils.py#L293-L315)

> [!TIP]
> The AST-based helper `get_all_functions_from_file` extracts every top-level function while **skipping any name beginning with an underscore** — prefix internal helpers with `_` and they will never be mistaken for tools or accidentally enter the description pipeline.

## Step 2: Write the Tool Description

The description file is not code that runs — it is a module-level `description = [...]` list of schema dictionaries. Each entry describes one tool using exactly the structure shown in the production example below, taken from the genomics descriptions file where every tool (e.g., `annotate_celltype_scRNA`) declares its `name`, `description`, `required_parameters`, and `optional_parameters`:

Sources: [biomni/tool/tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L1-L80)

```python
description = [
    {
        "name": "my_new_tool",
        "description": "Given an input file, performs X and returns Y.",
        "required_parameters": [
            {
                "name": "input_file",
                "type": "str",
                "description": "Path to the input data file",
                "default": None,
            },
        ],
        "optional_parameters": [
            {
                "name": "method",
                "type": "str",
                "description": "Algorithm variant to use",
                "default": "default",
            },
        ],
    },
]
```

### Schema Field Reference

| Container key | Required by registry? | Purpose |
| --- | --- | --- |
| `name` | **Yes** | Unique function identifier, matched 1:1 to the implementation |
| `description` | **Yes** | Natural-language capability summary; feeds retrieval indexing |
| `required_parameters` | **Yes** | Inputs the agent must always supply |
| `optional_parameters` | No | Inputs with defaults the agent may omit |

Sources: [biomni/tool/tool_registry.py](biomni/tool/tool_registry.py#L28-L31), [biomni/tool/tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L1-L80)

| Parameter field | Meaning | Authoring rule |
| --- | --- | --- |
| `name` | Parameter name | Must match the implementation's signature exactly |
| `type` | String type hint | `str`, `int`, `bool`, `List[str]`, `pd.DataFrame`, etc. |
| `description` | What the parameter means | One sentence; consumed by the retriever corpus |
| `default` | Fallback value | Use `None` (never JSON `null`) and capitalized `True`/`False` |

Sources: [biomni/tool/tool_description/genomics.py](biomni/tool/tool_description/genomics.py#L5-L80), [biomni/utils.py](biomni/utils.py#L251-L290)

The `default: None` and capitalized-boolean rules are not stylistic preferences — they are enforced by the schema-generation prompt itself, which instructs the LLM: *"For variable without default values, set them as None, not null. For variable with boolean values, use capitalized True or False"* and *"Strictly follow the input from the function — don't create fake optional parameters."*

Sources: [biomni/utils.py](biomni/utils.py#L251-L290)

### Auto-Generating the Description

You do not have to hand-write the schema. The contribution guide recommends the LLM-assisted generator `function_to_api_schema`, which formats your function's source code into a prompt, forces the LLM through a Pydantic `api_schema` structured-output model, retries parsing up to **seven times** on failure, and returns the schema as a Python dict via `ast.literal_eval`:

```python
from biomni.utils import function_to_api_schema
from biomni.llm import get_llm

llm = get_llm("claude-sonnet-4-20250514")
desc = function_to_api_schema(function_code, llm)
```

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L24-L33), [biomni/utils.py](biomni/utils.py#L251-L290)

| | Manual authoring | LLM-assisted generation |
| --- | --- | --- |
| Effort | Full dict transcribed by hand | One function call |
| Type fidelity | You control every field | Derived from signature; may need review |
| Parsing risk | None | Retries 7×, then returns an error string |
| Best for | Final commit polish | First draft; bulk conversion of many functions |

Sources: [biomni/utils.py](biomni/utils.py#L251-L290), [CONTRIBUTION.md](CONTRIBUTION.md#L24-L33)

If the generator returns `"Error: Could not parse the API schema"`, simplify your function signature and retry — the error path is the documented failure mode after exhausting the seven-attempt loop.

Sources: [biomni/utils.py](biomni/utils.py#L279-L290)

## Step 3: Handle Extra Software Dependencies

If your tool requires additional software beyond the base environment, the workflow requires you to create an installation script and **append it to `biomni_env/new_software_{VERSION}.sh`** in the same PR. This is the only step that touches the environment layer; how that script is structured and how software entries are registered in `library_content_dict` are detailed in [Adding Data and Software](25-adding-data-and-software), which shares this installation-script mechanism.

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L19-L21), [biomni/env_desc.py](biomni/env_desc.py#L96-L99)

## Step 4: Test with an Agent Prompt

The workflow's fourth step is distinct from unit-testing the function: you must write a **task prompt in natural language** that a user would realistically issue, instantiate the agent, and verify it *retrieves and correctly invokes* your tool end-to-end. This validates the full path from your description text through retrieval into execution — and the contribution guide explicitly requires that you **include the test prompt in your pull request** so reviewers can reproduce the verification.

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L33-L34)

## Step 5: Submit a Pull Request

The general submission process applies: fork the repository, create a feature branch from `main`, make your changes, test thoroughly, and open a pull request with a clear description. The Biomni team reviews all PRs and may request changes for code quality and consistency; for bug fixes and enhancements to existing tools, the guide asks that you open an issue to discuss with the team first.

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L95-L130)

## Registry Validation: What Gets Enforced at Load Time

When the agent initializes with the tool retriever enabled, every description dict flows through `ToolRegistry.register_tool`, which calls `validate_tool` and **raises `ValueError("Invalid tool format")` if any of the three required keys is missing**. Valid tools are assigned sequential integer `id`s and compiled into a `document_df` of `(docid, document_content)` pairs that backs the retriever's search corpus. For LangChain-based execution paths, `api_schema_to_langchain_tool` later maps your declared string types (`str`, `int`, `bool`, `List[str]`, `pd.DataFrame`, ...) onto concrete Python annotations when constructing `StructuredTool` wrappers, falling back to `Any` for unmapped types.

Sources: [biomni/tool/tool_registry.py](biomni/tool/tool_registry.py#L19-L31), [biomni/utils.py](biomni/utils.py#L527-L577)

## Runtime Alternative: `A1.add_tool` for Session-Scoped Tools

Not every useful tool belongs in the upstream library. For experimentation, private workflows, or pre-contribution prototyping, `A1` exposes an `add_tool` method that performs the entire two-file pipeline in memory at runtime. You pass a plain function; the agent reads its source with `inspect.getsource`, generates the schema via the same `function_to_api_schema` used for permanent tools, registers it in the live `ToolRegistry`, and injects it into `module2api` (updating an existing entry if a tool of the same name is already present, to avoid duplicates). Nothing touches the repository — the tool disappears when the agent instance does.

```python
from biomni.agent import A1

agent = A1(path="./")
agent.add_tool(my_new_tool)  # schema auto-generated with the agent's own LLM
```

Sources: [biomni/agent/a1.py](biomni/agent/a1.py#L225-L300)

| Dimension | Pull-request tool (persistent) | `A1.add_tool` (session-scoped) |
| --- | --- | --- |
| Visibility to users | All users after merge | Current agent instance only |
| Description authoring | Manual dict or generator helper | Fully automatic schema generation |
| Registration target | `tool_description/<domain>.py` file | Live `tool_registry` + `module2api` in memory |
| Review & testing | Team review + required test prompt | None — your responsibility |
| Persists across restarts | Yes | No |

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L15-L34), [biomni/agent/a1.py](biomni/agent/a1.py#L225-L300)

> [!TIP]
> Use `A1.add_tool` as your **staging environment** for a future PR: generate the schema at runtime, inspect the produced dict, then copy the reviewed schema into your `tool_description` entry. You get the generator's speed with the deterministic quality of a hand-verified description.

## Troubleshooting Guide

| Symptom | Root cause | Fix |
| --- | --- | --- |
| `ValueError: Invalid tool format` at agent startup | Description dict missing one of `name` / `description` / `required_parameters` | Add all three required keys before registering |
| `"Error: Could not parse the API schema"` | LLM output failed `ast.literal_eval` after 7 attempts | Simplify the function signature; retry generation |
| Agent invents parameters that don't exist | Schema generator hallucinating | Prompt forbids fake optional params — verify the generated dict against the real signature |
| `null` or lowercase `true`/`false` in defaults | JSON conventions leaking into the schema | Use `None` and capitalized `True`/`False` per generator prompt rules |
| Import errors / slow agent startup | Heavy third-party imports at module top level | Move imports inside the tool function body |
| Tool never retrieved for relevant tasks | Vague `description` text weakening the retriever corpus | Rewrite with specific inputs, outputs, and domain terms |

Sources: [biomni/tool/tool_registry.py](biomni/tool/tool_registry.py#L28-L31), [biomni/utils.py](biomni/utils.py#L279-L290), [biomni/utils.py](biomni/utils.py#L251-L290), [biomni/tool/genomics.py](biomni/tool/genomics.py#L20-L110)

## Pre-Submission Checklist

- Function implemented and tested locally as a typed, top-level, string-returning function
- Installation script appended to `biomni_env/new_software_{VERSION}.sh`, if new software is required
- Appropriate domain module chosen (existing ~20 categories; `database.py` for API-based data sources)
- Description dict added to the matching `tool_description/<domain>.py`, validated against the three registry keys
- Test prompt written and verified end-to-end against a live agent instance
- Pull request opened from a feature branch, including the test prompt for reviewers

Sources: [CONTRIBUTION.md](CONTRIBUTION.md#L15-L34), [CONTRIBUTION.md](CONTRIBUTION.md#L95-L130)

## Where to Go Next

To understand what happens to your tool *after* the merge, continue with [Tool Registry and Descriptions](13-tool-registry-and-descriptions) for the registry mechanics and [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection) for how descriptions become searchable corpus documents. If your contribution is a data source rather than a computation, follow the data-specific paths in [Adding Data and Software](25-adding-data-and-software); for wrapping external MCP servers as tools instead of writing Python functions, see [MCP External Tool Integration](17-mcp-external-tool-integration). To survey the domain libraries your tool will join, browse the [Domain Tool Library Tour](15-domain-tool-library-tour).