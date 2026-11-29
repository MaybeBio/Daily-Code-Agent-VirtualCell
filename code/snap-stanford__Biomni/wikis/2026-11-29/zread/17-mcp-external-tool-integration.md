

Biomni's MCP (Model Context Protocol) integration is a **bidirectional bridge** to the broader AI tooling ecosystem. You can pull external MCP servers into Biomni so their tools become first-class citizens of the A1 agent's tool registry, or push Biomni's internal biomedical tools outward as a standard MCP server consumable by any MCP client. This page explains both directions, the configuration surface, and the runtime mechanics that make imported tools execute seamlessly inside Biomni's sandbox.

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L1-L12)

## The Two Integration Directions

MCP is a standard protocol for AI applications to communicate with external tools and services. Biomni treats it symmetrically: as a **consumer**, it launches and discovers tools from external servers (GitHub via Docker, a local PubMed server via Python, NPM-packaged servers, or native binaries); as a **provider**, it wraps its internal tool library behind a `FastMCP` server over stdio transport. In both cases the goal is interoperability without sacrificing Biomni's retrieval and execution architecture.

```mermaid
flowchart LR
    subgraph External["External MCP Ecosystem"]
        GH["GitHub MCP Server<br/>(Docker)"]
        PM["PubMed MCP Server<br/>(local Python)"]
        CLIENT["Any MCP Client"]
    end

    subgraph Biomni["Biomni A1 Agent"]
        CFG["mcp_config.yaml"]
        ADDMCP["add_mcp()"]
        CREATE["create_mcp_server()"]
        REG["Tool Registry<br/>+ module2api"]
        CF["_custom_functions"]
        REPL["Python REPL<br/>Sandbox"]
        FMCP["FastMCP Server<br/>(stdio)"]
    end

    CFG --> ADDMCP
    ADDMCP -->|"1. launch server<br/>2. discover tools<br/>3. async→sync wrap"| REG
    ADDMCP --> CF
    CF -->|"inject at execution"| REPL
    REG -->|"select for prompt"| CREATE
    CREATE -->|"wrap + register<br/>mcp.tool()"| FMCP
    FMCP <--> CLIENT
    GH -.-> ADDMCP
    PM -.-> ADDMCP
```

The asymmetry in the diagram is deliberate: inbound tools must survive Biomni's synchronous, sandboxed execution model, while outbound tools must be re-signatured to match MCP's parameter-validation expectations. Both transformations are handled by dedicated wrapper logic in the agent.

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L14-L20), [biomni/agent/a1.py](biomni/agent/a1.py#L1995-L2010)

## Pattern 1: Importing External MCP Servers

External servers are declared in a YAML configuration file where each entry specifies how to *launch* the server process (`command`), how to *authenticate* it (`env`), and optionally which tools to *expose* (`tools`). The command format follows the server's packaging: Docker images run via `docker run`, NPM packages via `npx -y`, Python modules via `python -m`, or native binaries invoked directly.

```yaml
mcp_servers:
  # Docker-packaged server — all tools imported via discovery
  github:
    command: ["docker", "run", "-i", "--rm", "-e", "GITHUB_PERSONAL_ACCESS_TOKEN", "ghcr.io/github/github-mcp-server"]
    enabled: true
    description: "Official GitHub MCP server for repository and issue management"
    env:
      GITHUB_PERSONAL_ACCESS_TOKEN: "${GITHUB_TOKEN}"

  # Local Python server — only the listed tools are registered
  pubmed:
    command: ["python", "-m", "biomni.tool.example_mcp_tools.pubmed_mcp"]
    enabled: true
    tools:
      - biomni_name: search_pubmed
        description: "Search PubMed"
        parameters:
          query:       {type: str, required: true,  description: "PubMed search term"}
          max_results: {type: int, required: false, default: 10, description: "Maximum number of hits"}
      - biomni_name: get_article_abstract
        description: "Fetch PubMed abstract"
        parameters:
          pmid: {type: str, required: true, description: "PubMed ID"}
```

The `enabled` flag (default `true`) lets you keep servers declared but dormant. When an explicit `tools` list is provided, only those tools are registered — a useful containment mechanism for servers that expose more surface than you need.

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L25-L52), [tutorials/examples/add_mcp_server/mcp_config.yaml](tutorials/examples/add_mcp_server/mcp_config.yaml#L1-L26)

### Configuration Reference

| Field | Location | Purpose | Example |
|---|---|---|---|
| `command` | per server | Process launch spec (list form) | `["npx", "-y", "@modelcontextprotocol/server"]` |
| `env` | per server | Environment variables, supports `${VAR}` substitution | `API_KEY: "${MY_API_KEY}"` |
| `enabled` | per server | Toggle server participation (default `true`) | `enabled: false` |
| `description` | per server | Human/server-readable context | `"Official GitHub MCP server"` |
| `tools` | per server | Whitelist of tools to register (omit for full discovery) | list of `biomni_name` / `parameters` entries |
| `${VAR}` | env values | Replaced with `os.getenv("VAR")` at load time | `"${OPENAI_API_KEY}"` |

Environment variable substitution means secrets never live in the config file — set `GITHUB_TOKEN` via a `.env` file or shell export, and the agent resolves it at startup (the A1 constructor loads `.env` automatically with `load_dotenv`).

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L33-L52), [docs/mcp_integration.md](docs/mcp_integration.md#L120-L138), [biomni/agent/a1.py](biomni/agent/a1.py#L46-L48)

### Activation and Usage

Integrating a configured server is a single call. After `add_mcp()` completes, the imported tools are indistinguishable from native Biomni tools — the agent's retriever can select them, the system prompt advertises them, and generated code can import and call them like any library function.

```python
from biomni.agent import A1

agent = A1()
agent.add_mcp(config_path="./mcp_config.yaml")

# MCP tools now coexist with Biomni's ~200 biomedical tools
result = agent.go("""
Please list all repositories in the github account of the user.
Then use Biomni's genetics tools to analyze any bioinformatics repositories found.
""")
```

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L54-L71), [docs/mcp_integration.md](docs/mcp_integration.md#L214-L228)

### The Registration Pipeline

When `add_mcp()` executes, Biomni walks a five-stage pipeline per enabled server:

```mermaid
flowchart TB
    A["Load YAML config"] --> B{"enabled?"}
    B -->|yes| C["Spawn server process<br/>(command + substituted env)"]
    B -->|no| Z["Skip"]
    C --> D["Tool discovery<br/>(or explicit tools list)"]
    D --> E["Create synchronous wrapper<br/>(async-to-sync bridge)"]
    E --> F{"Name conflict?"}
    F -->|yes| G["Skip with warning"]
    F -->|no| H["Register in 3 stores:<br/>• tool registry (retrieval)<br/>• module2api (system prompt)<br/>• _custom_functions (execution)"]
    H --> I["Namespaced module<br/>e.g. mcp_servers.github"]
```

Three design decisions deserve attention. First, **namespacing**: each server gets its own module namespace (e.g., `mcp_servers.github`), which prevents cross-server collisions and lets the retriever treat the server as a coherent tool family. Second, **on-demand connections**: MCP servers are created per tool call rather than held open, trading a small latency cost for simpler lifecycle management. Third, **discovery timing**: tool discovery happens once during `add_mcp()`, not at every query, so the retrieval index is stable.

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L73-L98), [docs/mcp_integration.md](docs/mcp_integration.md#L140-L155)

> [!TIP]
> MCP tools ride the exact same pathway as user-defined tools added via `add_tool()`: registration into `tool_registry` (for retrieval), `module2api` (for system prompt generation), and `_custom_functions` (for REPL injection). This is why imported MCP tools require no special-casing anywhere else in the agent — the custom-functions abstraction is the universal extension point.

### Runtime Execution Path

Understanding how an MCP tool actually *runs* clarifies why the triple registration matters. During a `go()` session, the agent's LangGraph execute node runs generated code through `run_python_repl` — but first it injects `_custom_functions` into that REPL environment via `_inject_custom_functions_to_repl()`. When the LLM's generated code references `search_pubmed(...)`, the call lands on the async-to-sync wrapper created during registration, which spawns a connection to the MCP server, invokes the remote tool, blocks for the result, and returns it to the sandbox as a plain Python value.

```mermaid
sequenceDiagram
    participant LLM as A1 Agent (LLM)
    participant EX as Execute Node
    participant REPL as Python REPL
    participant W as Sync Wrapper
    participant S as External MCP Server

    LLM->>EX: <execute> code calling search_pubmed()
    EX->>EX: _inject_custom_functions_to_repl()
    EX->>REPL: run_python_repl(code)
    REPL->>W: search_pubmed(query=...)
    W->>S: MCP call (async, on-demand connection)
    S-->>W: Tool result
    W-->>REPL: Synchronous return value
    REPL-->>EX: <observation> output
    EX-->>LLM: Observation appended to state
```

Sources: [biomni/agent/a1.py](biomni/agent/a1.py#L1471-L1553), [biomni/agent/a1.py](biomni/agent/a1.py#L1988-L1993), [biomni/agent/a1.py](biomni/agent/a1.py#L1962-L1986)

## Building a Custom MCP Server for Biomni

The repository ships a minimal but complete example of a custom server in `biomni/tool/example_mcp_tools/pubmed_mcp.py`. It demonstrates the canonical FastMCP pattern: instantiate a named `FastMCP` server, decorate plain functions with `@mcp.tool()`, and use Pydantic models to give structured output schemas — which Biomni's discovery then translates into tool descriptions for the retriever.

```python
from mcp.server.fastmcp import FastMCP
from pydantic import BaseModel

mcp = FastMCP("pubmed-live")

class Article(BaseModel):
    pmid: str
    title: str | None = None
    journal: str | None = None
    year: str | None = None
    abstract: str | None = None

@mcp.tool()
def search_pubmed(query: str, max_results: int = 10) -> list[Article]:
    ids = Entrez.read(Entrez.esearch(db="pubmed", term=query, retmax=max_results))["IdList"]
    summaries = Entrez.read(Entrez.esummary(db="pubmed", id=",".join(ids))) if ids else []
    ...

if __name__ == "__main__":
    mcp.run()
```

The config entry launches it as a module (`python -m biomni.tool.example_mcp_tools.pubmed_mcp`), and because the server runs locally over stdio, no network exposure is required.

Sources: [biomni/tool/example_mcp_tools/pubmed_mcp.py](biomni/tool/example_mcp_tools/pubmed_mcp.py#L1-L39), [tutorials/examples/add_mcp_server/mcp_config.yaml](tutorials/examples/add_mcp_server/mcp_config.yaml#L15-L26)

## Pattern 2: Exposing Biomni as an MCP Server

The outbound direction inverts the flow. `create_mcp_server()` builds a `FastMCP("BiomniTools")` instance and registers tools from whichever Biomni modules you specify (defaulting to everything in `module2api`). This makes Biomni's biomedical tool library — database queries, genetics, cell biology, and more — callable from Claude Desktop, other agent frameworks, or any MCP-compliant client.

```python
from biomni.agent.a1 import A1

agent = A1()

# Expose selected modules, or omit tool_modules for the full library
mcp = agent.create_mcp_server(tool_modules=[
    "biomni.tool.genetics",
    "biomni.tool.database",
    "biomni.tool.cell_biology",
])

if __name__ == "__main__":
    print("Starting Biomni MCP server...")
    mcp.run(transport="stdio")
```

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L80-L108), [biomni/agent/a1.py](biomni/agent/a1.py#L1995-L2059)

### Schema Translation: The Wrapper Generator

Biomni's internal tools are described by an API-schema format (`required_parameters` / `optional_parameters` lists with `name`, `type`, `description` keys), not native Python signatures. MCP clients, however, introspect function signatures for parameter validation. `create_mcp_server()` therefore delegates to `_generate_mcp_wrapper_from_biomni_schema()`, which performs a schema→signature translation:

1. **Parameter reconstruction** — each schema entry becomes an `inspect.Parameter`, with required params as keyword-only arguments and optional params receiving `None` defaults with `type | None` annotations.
2. **Type mapping** — schema type strings (`"str"`, `"int"`, `"float"`, `"bool"`, `"List[str]"`, `"dict"`) map to concrete Python annotations.
3. **Error containment** — exceptions inside the tool are caught and returned as `{"error": str(e)}` dicts, so a failing tool degrades gracefully rather than crashing the MCP session.
4. **Result normalization** — non-dict returns are wrapped as `{"result": ...}` to give MCP clients a consistent response envelope.

Sources: [biomni/agent/a1.py](biomni/agent/a1.py#L2541-L2625), [biomni/agent/a1.py](biomni/agent/a1.py#L2037-L2051)

> [!TIP]
> When choosing `tool_modules` for outbound exposure, remember that the module list maps to `module2api` entries — a missing importable module prints a warning and is skipped rather than failing the server build, so partial exposure is safe during migration. Tools resolved from `_custom_functions` (including previously imported MCP tools!) are also eligible, meaning you can relay external tools through Biomni to other clients.

## Pattern Comparison

| Dimension | Inbound (`add_mcp`) | Outbound (`create_mcp_server`) |
|---|---|---|
| Direction | External servers → Biomni registry | Biomni modules → MCP clients |
| Trigger | `agent.add_mcp(config_path=...)` | `agent.create_mcp_server(tool_modules=[...])` |
| Config surface | YAML file (`command`, `env`, `tools`) | Python call (module name list) |
| Transport | Server-dependent (stdio subprocess) | stdio |
| Key transform | Async-to-sync wrapping | Schema-to-signature wrapping |
| Namespacing | Per-server module (e.g., `mcp_servers.github`) | Flat under `BiomniTools` server |
| Discovery timing | Once, during `add_mcp()` | Once, at server construction |
| Connection lifecycle | On-demand per tool call | Persistent for server lifetime |

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L14-L20), [biomni/agent/a1.py](biomni/agent/a1.py#L1995-L2011), [biomni/agent/a1.py](biomni/agent/a1.py#L2541-L2546)

## Management and Testing API

The agent exposes a small administrative surface for operating on MCP integrations, complemented by a client-side test harness shipped in the tutorials.

| Method | Purpose | Notes |
|---|---|---|
| `add_mcp(config_path)` | Import servers from YAML | Runs discovery + registration pipeline |
| `create_mcp_server(tool_modules)` | Build outbound FastMCP server | Returns server object; you control `run()` |
| `test_mcp_connection(path)` | Dry-run connectivity check | Returns results dict without registering tools |
| `list_mcp_servers()` | Enumerate servers + their tools | Useful post-registration audit |
| `remove_mcp_tools(server_name)` | Unregister one server's tools | For selective teardown |

```python
# Test connections before committing to registration
test_results = agent.test_mcp_connection("./mcp_config.yaml")
print(test_results)

# Audit what's currently integrated
servers = agent.list_mcp_servers()
print(servers)

# Selective teardown
agent.remove_mcp_tools("pubmed")
```

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L176-L199)

### Verifying the Outbound Server

The `tutorials/examples/expose_biomni_server/` directory includes a client script that connects to the Biomni server over stdio using the official MCP Python SDK, initializes a `ClientSession`, lists available tools, and invokes one with custom arguments — a complete round-trip validation you can adapt for CI:

```python
from mcp import ClientSession
from mcp.client.stdio import StdioServerParameters, stdio_client

server_params = StdioServerParameters(command="python", args=[server_script])
async with stdio_client(server_params) as (reader, writer):
    async with ClientSession(reader, writer) as session:
        await session.initialize()
        response = await session.list_tools()          # discovery check
        result = await session.call_tool(TOOL_TO_TEST, TEST_ARGS)  # invocation check
```

Run it directly: `cd tutorials/examples/expose_biomni_server && python test_mcp_server.py`.

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L242-L330), [docs/mcp_integration.md](docs/mcp_integration.md#L196-L210)

## Operational Guidance

**Performance.** Tool discovery happens once at `add_mcp()`; connections are created on demand per call. Docker-based servers carry container startup overhead on first invocation — acceptable for interactive use, but worth benchmarking if you plan high-frequency programmatic calls. Long tool outputs are also truncated to 10K characters by the shared execution path, which applies equally to MCP-sourced observations.

**Security.** Never hardcode credentials: the `${VAR}` substitution exists precisely so API keys stay in `.env` or shell exports. Prefer official Docker images from trusted registries, and audit network requirements — a GitHub server needs PAT scope, a PubMed server should set `NCBI_EMAIL` for NCBI courtesy policy.

**Hygiene.** Ensure tool names are unique across servers (duplicates are skipped with a warning, so a collision silently shrinks your toolset). Test server connections with `test_mcp_connection()` before production use.

| Symptom | Likely Cause | Remedy |
|---|---|---|
| Connection failure on `add_mcp()` | Docker daemon not running | Start Docker; verify with `docker ps` |
| Tools missing after registration | Name collision with existing tool | Rename via `biomni_name` or check warnings |
| Auth errors mid-session | `${VAR}` unresolved | Export the variable or populate `.env` |
| Tool discovery empty | Server requires env vars not passed | Add to `env:` block in YAML |
| PubMed tools warn about email | `NCBI_EMAIL` unset | `os.environ.setdefault("NCBI_EMAIL", ...)` |

Sources: [docs/mcp_integration.md](docs/mcp_integration.md#L140-L155), [docs/mcp_integration.md](docs/mcp_integration.md#L156-L174), [docs/mcp_integration.md](docs/mcp_integration.md#L56-L58)

## Where This Fits in the Architecture

MCP integration is the interop layer of Biomni's tool system: internally, tools are governed by the registry and retriever ([Tool Registry and Descriptions](13-tool-registry-and-descriptions), [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection)), and imported MCP tools simply enter that same machinery through the custom-functions extension point. If your goal is to add bespoke Python functions without a server, the lighter-weight path is documented in [Contributing New Tools](24-contributing-new-tools); if you want to understand what happens to a tool call after the LLM emits it, see [Tool Execution Sandbox and Timeouts](11-tool-execution-sandbox-and-timeouts). For a hands-on walkthrough, open `tutorials/examples/add_mcp_server/mcp_example.ipynb`, and for sharing a live Biomni instance, see [Gradio Web Interface](3-gradio-web-interface).
