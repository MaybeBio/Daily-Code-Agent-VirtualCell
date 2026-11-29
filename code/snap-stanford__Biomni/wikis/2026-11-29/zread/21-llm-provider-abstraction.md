

Biomni decouples its biomedical agents from any single LLM vendor through a thin dispatch layer in `biomni/llm.py`. The entire abstraction is one factory function — `get_llm()` — that resolves a model name, provider source, and connection parameters into a LangChain `BaseChatModel` instance. Because every agent component (A1, ReAct, QA harnesses) consumes models through this uniform LangChain contract, swapping providers is a configuration change, not a code change. This page explains the factory's resolution pipeline, its per-provider branches, and how configuration flows into it. For the broader settings surface (paths, timeouts, data modes), see [Configuration System Reference](20-configuration-system-reference).

## Architecture: A Single Factory over LangChain Foundations

The design is deliberately minimal: there is no provider plugin registry or class hierarchy. `get_llm()` is a pure dispatch function — it inspects its inputs, applies a resolution chain, and instantiates the matching LangChain client via a lazy import. The return type is always `BaseChatModel` ([llm.py](/biomni/llm.py#L4)), which is what makes the abstraction transparent to consumers: LangChain's base class already provides `.invoke()`, structured output, and tool-binding, so provider differences are absorbed inside the factory.

```mermaid
flowchart TD
    A["Caller: A1 / react / qa_llm"] --> B["get_llm() factory<br/>biomni/llm.py"]
    C["BiomniConfig<br/>(default_config singleton)"] -.->|"fills unspecified params"| B
    D["Environment<br/>(LLM_SOURCE, provider API keys)"] -.-> B
    B --> E{"Source resolution"}
    E -->|"explicit source param"| F["Provider dispatch"]
    E -->|"LLM_SOURCE env var"| F
    E -->|"model-name auto-detection"| F
    F --> G["OpenAI<br/>ChatOpenAI"]
    F --> H["AzureOpenAI<br/>AzureChatOpenAI"]
    F --> I["Anthropic<br/>ChatAnthropic"]
    F --> J["Gemini / Groq / Custom<br/>ChatOpenAI at compatible endpoint"]
    F --> K["Ollama<br/>ChatOllama"]
    F --> L["Bedrock<br/>ChatBedrock"]
    G & H & I & J & K & L --> M["BaseChatModel<br/>uniform LangChain interface"]
    M --> N["Agent reasoning loop,<br/>structured output, tool calls"]
```

Two structural decisions define the layer's character. First, the valid provider set is declared as a `Literal` type — `"OpenAI" | "AzureOpenAI" | "Anthropic" | "Ollama" | "Gemini" | "Bedrock" | "Groq" | "Custom"` — and `ALLOWED_SOURCES` is derived from it programmatically, so adding a provider means touching exactly one type declaration and one dispatch branch ([llm.py](/biomni/llm.py#L9-L10)). Second, every provider import is nested inside its branch; `langchain-openai`, `langchain-anthropic`, `langchain-ollama`, and `langchain-aws` are only imported when needed, each with an actionable `ImportError` message telling you the exact `pip install` command ([llm.py](/biomni/llm.py#L99-L104)).

## The Resolution Pipeline of get_llm

`get_llm()` accepts `model`, `temperature`, `stop_sequences`, `source`, `base_url`, `api_key`, and an optional `config: BiomniConfig` ([llm.py](/biomni/llm.py#L13-L34)). Parameters are filled through a four-tier priority chain: **explicit arguments → BiomniConfig → hardcoded fallbacks → auto-detection**. When a `config` is supplied, any argument left as `None` is pulled from it (`model` from `config.llm_model`, `temperature` from `config.temperature`, etc.) ([llm.py](/biomni/llm.py#L36-L46)). Anything still unset falls to hardcoded defaults: `claude-3-5-sonnet-20241022`, temperature `0.7`, and `api_key="EMPTY"` ([llm.py](/biomni/llm.py#L49-L54)).

The documented operational priority matches this layering — direct parameters beat runtime config, which beats environment variables, which beat defaults ([configuration.md](/docs/configuration.md#L128-L133)). Note a subtlety: `BiomniConfig.llm` defaults to `claude-sonnet-4-5` ([config.py](/biomni/config.py#L36-L37)), which shadows the factory's older hardcoded fallback in normal usage — the hardcoded value only applies when `get_llm()` is called with no config at all.

> [!TIP]
> `biomni/llm.py` reads `config.llm_model` ([llm.py](/biomni/llm.py#L38)) while `BiomniConfig` declares the field as `llm` ([config.py](/biomni/config.py#L36)). Calling `get_llm(config=default_config)` with `model=None` will therefore raise `AttributeError` rather than falling back. All in-repo callers pass `model` explicitly (e.g., [a1.py](/biomni/agent/a1.py#L197-L204)), which is why this path is dormant — but external callers should always pass `model` directly.

## Source Auto-Detection: Model Names as Routing Keys

If `source` is neither passed nor present in config, the factory infers it — first checking the `LLM_SOURCE` environment variable against `ALLOWED_SOURCES`, then applying prefix and substring heuristics to the model name ([llm.py](/biomni/llm.py#L55-L95)). The detection cascade runs in a strict order where earlier patterns win:

```mermaid
flowchart TD
    S0["source not specified?"] -->|"No"| USE["Use given source"]
    S0 -->|"Yes"| ENV["Check LLM_SOURCE env var"]
    ENV -->|"valid value"| USE
    ENV -->|"unset"| P{"Inspect model name"}
    P -->|"claude-*"| ANT["Anthropic"]
    P -->|"gpt-oss*"| O1["Ollama"]
    P -->|"gpt-*"| OAI["OpenAI"]
    P -->|"azure-*"| AZ["AzureOpenAI<br/>(prefix stripped later)"]
    P -->|"gemini-*"| GEM["Gemini"]
    P -->|"contains 'groq'"| GRQ["Groq"]
    P -->|"base_url is set"| CUS["Custom"]
    P -->|"'/' or llama/mistral/qwen/<br/>deepseek/... names"| OLL["Ollama"]
    P -->|"anthropic.claude-*, amazon.titan-*,<br/>meta.llama-*, us.* prefixes"| BDR["Bedrock"]
    P -->|"no match"| ERR["ValueError:<br/>'specify source parameter'"]
```

The ordering encodes real-world ambiguity: `gpt-oss` must be checked before the generic `gpt-` prefix because open-weight GPT models run locally via Ollama, not OpenAI's API ([llm.py](/biomni/llm.py#L63-L66)). Open-weight naming conventions (`/`-separated HF-style names like `meta-llama/...`, plus a curated keyword list) route to Ollama, while Bedrock's ARN-style model IDs (`anthropic.claude-…`, `amazon.titan-…`, `meta.llama-…`) are matched only after the Ollama heuristics so they don't get misrouted ([llm.py](/biomni/llm.py#L75-L93)). If nothing matches, the function fails fast with a `ValueError` directing you to pass `source` explicitly — there is no silent default ([llm.py](/biomni/llm.py#L94-L95)).

## Provider Implementations

Each dispatch branch constructs a provider-specific client. The table summarizes the full matrix — every branch ends by returning a `BaseChatModel`:

| Source | LangChain client | Required package | Credentials | Endpoint / notes |
|---|---|---|---|---|
| `OpenAI` | `ChatOpenAI` | `langchain-openai` | `OPENAI_API_KEY` | `gpt-5*` models force the Responses API |
| `AzureOpenAI` | `AzureChatOpenAI` | `langchain-openai` | `OPENAI_API_KEY` + `OPENAI_ENDPOINT` | `azure-` prefix stripped; API version `2024-12-01-preview` |
| `Anthropic` | `ChatAnthropic` | `langchain-anthropic` | `ANTHROPIC_API_KEY` | `max_tokens` fixed at 8192 |
| `Gemini` | `ChatOpenAI` | `langchain-openai` | `GEMINI_API_KEY` | Google's OpenAI-compatible endpoint `generativelanguage.googleapis.com/v1beta/openai/` |
| `Groq` | `ChatOpenAI` | `langchain-openai` | `GROQ_API_KEY` | `api.groq.com/openai/v1` |
| `Ollama` | `ChatOllama` | `langchain-ollama` | none (local daemon) | local serving |
| `Bedrock` | `ChatBedrock` | `langchain-aws` | AWS credentials | region from `AWS_REGION`, default `us-east-1` |
| `Custom` | `ChatOpenAI` | `langchain-openai` | `api_key` (default `"EMPTY"`) | any OpenAI-compatible server (e.g., SGLang); `base_url` required |

Three branches deserve close attention. The **Gemini and Groq branches do not use native SDK clients** — they point `ChatOpenAI` at each vendor's OpenAI-compatible gateway ([llm.py](/biomni/llm.py#L204-L225)), a pragmatic choice that reuses one dependency (`langchain-openai`) and keeps parameter semantics like `stop_sequences` uniform; the docstring notes that the native `ChatGoogleGenerativeAI` route was deliberately avoided due to stop-sequence handling differences ([llm.py](/biomni/llm.py#L191-L197)). The **Azure branch** strips the `azure-` routing prefix before constructing the deployment name and reads endpoint/key from `OPENAI_ENDPOINT`/`OPENAI_API_KEY` ([llm.py](/biomni/llm.py#L142-L157)). The **Custom branch** asserts that `base_url` is present, enabling any self-hosted OpenAI-compatible server ([llm.py](/biomni/llm.py#L253-L270)) — this is the escape hatch for reasoning models like Biomni-R0 served on your own infrastructure ([Biomni-R0 Reasoning Model](23-biomni-r0-reasoning-model)).

**gpt-5 Responses API handling.** OpenAI's `gpt-5` family rejects legacy Chat Completions parameters — specifically `stop` and non-default `temperature` — so the OpenAI branch detects the prefix and, rather than failing at request time, generates an inline subclass `_ChatOpenAIResponsesNoStop` that overrides `_get_request_payload` to strip `stop` and `temperature` from the payload whenever the Responses API is active ([llm.py](/biomni/llm.py#L105-L134)). The defensive `except` block guarantees stripping even if the API-detection helper is absent ([llm.py](/biomni/llm.py#L122-L125)). This is the only place in the abstraction where a provider-specific quirk forces behavioral specialization above the constructor call.

> [!TIP]
> The Anthropic branch contains an OS-level resilience measure: if `ANTHROPIC_API_KEY` is absent from the environment, it shells out to `bash -c "source ~/.bash_profile && echo $ANTHROPIC_API_KEY"` with a 5-second timeout to recover the key from a login shell ([llm.py](/biomni/llm.py#L167-L182)). This rescues macOS desktop users whose GUI-launched processes never sourced their profile — but it is a silent no-op in containers and on systems without bash, so CI pipelines must export the key explicitly.

## Configuration Integration: BiomniConfig

The abstraction's configuration backbone is the `BiomniConfig` dataclass ([config.py](/biomni/config.py#L12-L53)). A module-level singleton, `default_config`, is instantiated at import time and shared by every consumer ([config.py](/biomni/config.py#L98-L99)). The LLM-relevant fields and their environment-variable overrides:

| Config field | Env var override | Default | Role in `get_llm()` |
|---|---|---|---|
| `llm` | `BIOMNI_LLM` / `BIOMNI_LLM_MODEL` | `claude-sonnet-4-5` | `model` |
| `temperature` | `BIOMNI_TEMPERATURE` | `0.7` | `temperature` |
| `source` | `BIOMNI_SOURCE` | `None` → auto-detect | `source` |
| `base_url` | `BIOMNI_CUSTOM_BASE_URL` | `None` | Custom serving endpoint |
| `api_key` | `BIOMNI_CUSTOM_API_KEY` | `None` → `"EMPTY"` | Custom serving key |

Environment overrides are applied in `__post_init__` at dataclass construction, supporting both new (`BIOMNI_LLM`) and legacy (`BIOMNI_LLM_MODEL`) variable names for backward compatibility ([config.py](/biomni/config.py#L55-L76)). Beyond config-file variables, the factory and its branches consult provider-scoped environment variables directly — `LLM_SOURCE` for forcing a source ([llm.py](/biomni/llm.py#L57-L59)), plus `ANTHROPIC_API_KEY`, `OPENAI_API_KEY`, `OPENAI_ENDPOINT`, `GEMINI_API_KEY`, `GROQ_API_KEY`, and `AWS_REGION` inside the respective branches. The full operational list, including `AWS_BEARER_TOKEN_BEDROCK`, is catalogued in the configuration guide ([configuration.md](/docs/configuration.md#L89-L110)). Agents additionally load a local `.env` file via `python-dotenv` at import time, so keys placed there work without shell exports ([a1.py](/biomni/agent/a1.py#L46-L48)).

A cost-optimization pattern documented for operators exploits the config/parameter split: set a cheap model in `default_config` for auxiliary LLM calls, and pass a stronger model per-agent for reasoning ([configuration.md](/docs/configuration.md#L66-L74)). Because database-query tooling always reads `default_config` while agent constructors accept direct overrides, the two tiers can diverge intentionally.

## Consumer Integration Patterns

All agent entry points construct their LLM through the same factory call, differing only in the policy they layer on top:

| Consumer | Call site | Invocation | Added policy |
|---|---|---|---|
| `A1` (main agent) | [a1.py](/biomni/agent/a1.py#L197-L204) | `get_llm(llm, stop_sequences=["</execute>", "</solution>"], source=…, base_url=…, api_key=…, config=default_config)` | Stop sequences delimit the agent's structured output blocks |
| `react` agent | [react.py](/biomni/agent/react.py#L66) | `get_llm(llm, config=default_config)` | None — inherits config defaults |
| `qa_llm` (QA harness) | [qa_llm.py](/biomni/agent/qa_llm.py#L7-L9) | `get_llm(llm)` with `claude-3-haiku-20240307` default | Uses `.with_structured_output()` for graded evaluation parsing |

The class interaction pattern is consistent: agents resolve constructor arguments against `default_config` themselves, then delegate to `get_llm()` with `config=default_config` as the backstop. The stored instance (`self.llm`) is then used throughout the agent lifecycle — for A1, it appears in tool-schema generation during `add_tool()` ([a1.py](/biomni/agent/a1.py#L232-L239)) as well as the LangGraph reasoning nodes. Because the factory returns `BaseChatModel`, components like the QA harness can freely compose LangChain runnables (`prompt | llm.with_structured_output(...)`) without knowing which vendor is underneath ([qa_llm.py](/biomni/agent/qa_llm.py#L33-L50)).

```mermaid
flowchart LR
    subgraph Construction
        KV["Constructor args<br/>(llm, source, base_url…)"] --> AG["Agent __init__"]
        DC["default_config<br/>(env-var hydrated)"] --> AG
    end
    AG --> GL["get_llm(...)"]
    GL --> BM["BaseChatModel instance"]
    BM --> R1["Reasoning nodes<br/>(LangGraph)"]
    BM --> R2["Schema generation<br/>(add_tool)"]
    BM --> R3["Structured output<br/>(QA eval)"]
```

## Extending and Operating the Abstraction

Operationally, three extension paths exist, in increasing order of permanence. **Environment-only**: set `LLM_SOURCE` to force a provider regardless of model-name heuristics — useful when a model name doesn't match any pattern ([llm.py](/biomni/llm.py#L57-L59)). **Config-driven Custom serving**: point `BIOMNI_CUSTOM_BASE_URL` at any OpenAI-compatible endpoint; this covers vLLM, SGLang, and self-hosted fine-tunes without code changes ([llm.py](/biomni/llm.py#L260-L269)). **New provider source**: add a member to the `SourceType` literal, extend `ALLOWED_SOURCES` implicitly, add a detection pattern if auto-routing is desired, and append one dispatch branch with a lazy import ([llm.py](/biomni/llm.py#L9-L10)).

The abstraction's contract worth preserving when extending it: every branch must return a `BaseChatModel`, must import its SDK lazily with an instructive `ImportError`, and must source credentials from environment variables — never hardcoded values. The `stop_sequences` parameter is passed through verbatim to every native client, so agents retain output-delimiting control across all eight sources ([llm.py](/biomni/llm.py#L128-L140)).

## Next Steps

- Tune model, temperature, and timeouts across the whole system in [Configuration System Reference](20-configuration-system-reference)
- See how the returned `BaseChatModel` drives graph nodes in [A1 Agent LangGraph Workflow](9-a1-agent-langgraph-workflow)
- Understand the prompt-layer stop sequences that `A1` injects via this factory in [Prompt Design and Self-Critique](12-prompt-design-and-self-critique)
- Run the abstraction against a served reasoning checkpoint in [Biomni-R0 Reasoning Model](23-biomni-r0-reasoning-model)