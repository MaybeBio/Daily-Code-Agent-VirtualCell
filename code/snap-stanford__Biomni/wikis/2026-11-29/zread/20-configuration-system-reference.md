

Biomni's configuration system is deliberately minimal: a single `@dataclass` (`BiomniConfig`) acts as the canonical source of truth, a module-level singleton (`default_config`) propagates it across the codebase, and consumers resolve values through a fallback chain of direct parameters → runtime config → environment variables → dataclass defaults. This page is the complete reference for every configuration field, environment variable, provider-credential mapping, and precedence rule — the deep-dive companion to the setup covered in [Quick Start](2-quick-start).

Sources: [config.py](biomni/config.py#L1-L6), [configuration.md](docs/configuration.md#L1-L20)

## Configuration Architecture

Biomni's configuration flows through four layers. At import time, `biomni/config.py` constructs a `BiomniConfig` instance whose `__post_init__` hook seeds values from `BIOMNI_*` environment variables, producing the `default_config` singleton. At runtime, consumers like the `A1` agent and the `get_llm` factory read from this singleton — never from files. There is no YAML/TOML config file for runtime settings; the entire system is Python-native by design ("Simple configuration class for centralizing common settings. Maintains full backward compatibility").

A prerequisite for reading the diagram below: `load_dotenv(".env")` runs at `biomni/agent/a1.py` import time, so a `.env` file in your working directory feeds environment variables *before* `BiomniConfig` instances are constructed — this is why the `.env` file works despite the config system having no file-loading logic of its own.

```mermaid
flowchart TD
    subgraph Bootstrap["Bootstrap (import time)"]
        ENV[".env file / shell env"] -->|load_dotenv| A1_INIT["a1.py module import"]
        A1_INIT --> POST["BiomniConfig.__post_init__"]
        DEFAULTS["Dataclass defaults<br/>(path, llm, temperature...)"] --> POST
        POST --> SINGLETON["default_config singleton"]
    end

    subgraph Resolution["Resolution (agent construction)"]
        SINGLETON --> FALLBACK["A1.__init__ fallback chain"]
        PARAMS["Constructor params<br/>(llm, path, source...)"] --> FALLBACK
        FALLBACK --> GETLLM["get_llm(config=default_config)"]
        FALLBACK --> ATTRS["Instance attributes:<br/>self.timeout_seconds, self.path"]
    end

    subgraph Persistent["Singleton consumers"]
        SINGLETON -->|"always reads default_config"| DB["Tool/database layer<br/>_query_llm_for_api"]
        SINGLETON -->|"startup banner"| BANNER["Configuration printout"]
    end

    GETLLM --> PROVIDER["LangChain provider client"]
```

Sources: [config.py](biomni/config.py#L12-L99), [a1.py](biomni/agent/a1.py#L46-L48), [a1.py](biomni/agent/a1.py#L82-L98)

## The BiomniConfig Dataclass

`BiomniConfig` is a plain Python dataclass — every field is optional with a sensible default, and it requires no constructor arguments. The class is intentionally dumb: it holds values, applies environment overrides once at instantiation, and serializes itself via `to_dict()`. The `default_config` singleton at module bottom (line 99) is the instance almost all of Biomni reads.

| Field | Type | Default | Purpose |
|---|---|---|---|
| `path` | `str` | `"./data"` | Root data directory; expanded to `<path>/biomni_data` by agents |
| `timeout_seconds` | `int` | `600` | Code-execution timeout for the tool sandbox |
| `llm` | `str` | `"claude-sonnet-4-5"` | Default model for the agent *and* database queries |
| `temperature` | `float` | `0.7` | Generation temperature |
| `use_tool_retriever` | `bool` | `True` | Enable embedding-based tool retrieval over the registry |
| `commercial_mode` | `bool` | `False` | `True` excludes non-commercial-licensed datasets |
| `base_url` | `str \| None` | `None` | OpenAI-compatible endpoint for custom/self-served LLMs |
| `api_key` | `str \| None` | `None` | API key **only for custom models** — not provider keys |
| `source` | `str \| None` | `None` | Provider name; auto-detected from model name if `None` |
| `protocols_io_access_token` | `str \| None` | `None` | Token for protocols.io tool integration |

Sources: [config.py](biomni/config.py#L31-L53), [config.py](biomni/config.py#L83-L99)

One field deserves special attention: the `api_key` docstring distinction ("Only for custom models, not provider API keys") reflects a deliberate design boundary. Provider credentials (Anthropic, OpenAI, Gemini, Groq, Bedrock) are *always* read from environment variables directly inside `get_llm`'s provider branches, bypassing the config object entirely. The config `api_key` field exists solely to authenticate against your own OpenAI-compatible endpoint. Setting `default_config.api_key` will never affect a standard provider call.

Sources: [config.py](biomni/config.py#L46-L47), [llm.py](biomni/llm.py#L98-L270)

## Environment Variable Reference

`__post_init__` maps environment variables onto config fields at instantiation time. The system accepts both current and legacy names for backward compatibility, and `__post_init__` is also your only chance to inject env-based values — it runs exactly once per `BiomniConfig()` construction, and is *not* re-evaluated when you later mutate `default_config` attributes.

| Environment Variable | Config Field | Legacy Alias | Default |
|---|---|---|---|
| `BIOMNI_PATH` | `path` | `BIOMNI_DATA_PATH` | `./data` |
| `BIOMNI_TIMEOUT_SECONDS` | `timeout_seconds` | — | `600` |
| `BIOMNI_LLM` | `llm` | `BIOMNI_LLM_MODEL` | `claude-sonnet-4-5` |
| `BIOMNI_TEMPERATURE` | `temperature` | — | `0.7` |
| `BIOMNI_USE_TOOL_RETRIEVER` | `use_tool_retriever` | — | `true` |
| `BIOMNI_COMMERCIAL_MODE` | `commercial_mode` | — | `false` |
| `BIOMNI_CUSTOM_BASE_URL` | `base_url` | — | `None` |
| `BIOMNI_CUSTOM_API_KEY` | `api_key` | — | `None` |
| `BIOMNI_SOURCE` | `source` | — | auto-detect |
| `PROTOCOLS_IO_ACCESS_TOKEN` | `protocols_io_access_token` | `BIOMNI_PROTOCOLS_IO_ACCESS_TOKEN` | `None` |
| `LLM_SOURCE` | *(get_llm only)* | — | auto-detect |

Sources: [config.py](biomni/config.py#L55-L81), [llm.py](biomni/llm.py#L57-L59)

Boolean parsing is strict string comparison: `"true"` (case-insensitive) enables, anything else — including `"1"` or `"yes"` — evaluates to `False`. Numeric fields are cast via `int()`/`float()`, so malformed values raise at import time rather than silently degrading.

Sources: [config.py](biomni/config.py#L65-L70)

### Provider Credential Variables

These are read directly by `get_llm`'s provider branches and are *not* part of `BiomniConfig`. At least one provider key is required (the default model is Anthropic-hosted, so `ANTHROPIC_API_KEY` alone suffices for out-of-the-box operation).

| Variable | Provider | Read At |
|---|---|---|
| `ANTHROPIC_API_KEY` | Anthropic | `ChatAnthropic` construction |
| `OPENAI_API_KEY` | OpenAI / AzureOpenAI | Both OpenAI branches |
| `OPENAI_ENDPOINT` | AzureOpenAI | Azure deployment endpoint |
| `GEMINI_API_KEY` | Gemini (via OpenAI-compat API) | `ChatOpenAI` with Google base URL |
| `GROQ_API_KEY` | Groq (via OpenAI-compat API) | `ChatOpenAI` with Groq base URL |
| `AWS_REGION` | Bedrock | Defaults to `us-east-1` if unset |
| `AWS_BEARER_TOKEN_BEDROCK` | Bedrock | Bedrock auth |

Sources: [llm.py](biomni/llm.py#L142-L157), [llm.py](biomni/llm.py#L191-L225), [llm.py](biomni/llm.py#L239-L251), [configuration.md](docs/configuration.md#L87-L110)

## LLM Source Auto-Detection

When `source` is `None` (the default), `get_llm` resolves the provider by pattern-matching the model name through a fixed priority chain. The first match wins; the chain falls back to `LLM_SOURCE` env var before any pattern matching occurs. This is the resolution order:

| Priority | Model Name Pattern | Resolved Source |
|---|---|---|
| 0 | `LLM_SOURCE` env var (if valid) | Explicit override |
| 1 | `claude-*` | `Anthropic` |
| 2 | `gpt-oss*` | `Ollama` |
| 3 | `gpt-*` | `OpenAI` |
| 4 | `azure-*` | `AzureOpenAI` |
| 5 | `gemini-*` | `Gemini` |
| 6 | contains `groq` | `Groq` |
| 7 | `base_url` is set | `Custom` |
| 8 | contains `/` or `llama`, `mistral`, `qwen`, `gemma`, `phi`, `dolphin`, `orca`, `vicuna`, `deepseek` | `Ollama` |
| 9 | `anthropic.claude-*`, `amazon.titan-*`, `meta.llama-*`, `mistral.`, `cohere.`, `ai21.`, `us.` prefixes | `Bedrock` |
| 10 | no match | `ValueError` raised |

Sources: [llm.py](biomni/llm.py#L55-L95)

Note the priority subtleties: `gpt-oss*` is checked *before* the general `gpt-*` pattern (Ollama-hosted GPT models would otherwise be misrouted to OpenAI), and a configured `base_url` short-circuits all remaining name heuristics into `Custom`. The valid `SourceType` domain is `Literal["OpenAI", "AzureOpenAI", "Anthropic", "Ollama", "Gemini", "Bedrock", "Groq", "Custom"]` — there is no string-based escape hatch outside these eight.

> [!TIP]
> The `AzureOpenAI` branch strips the `azure-` prefix from the model name before constructing the client — so the config value must be `azure-gpt-4o`, not `gpt-4o`, or Azure deployment resolution fails. Conversely, when *manually* setting `source="AzureOpenAI"` you must keep the prefix for the strip to produce the right deployment name.

Sources: [llm.py](biomni/llm.py#L9-L10), [llm.py](biomni/llm.py#L150)

### Provider Branch Behaviors

Each provider branch constructs a LangChain chat model with slightly different wiring, which affects what your config controls downstream:

| Source | Client | `max_tokens` | Notes |
|---|---|---|---|
| `OpenAI` | `ChatOpenAI` | provider default | `gpt-5*` models force the Responses API and strip `stop`/`temperature` from payloads |
| `AzureOpenAI` | `AzureChatOpenAI` | provider default | Fixed API version `2024-12-01-preview` |
| `Anthropic` | `ChatAnthropic` | `8192` | Hardcoded fallback: sources key from `~/.bash_profile` via subprocess if env is empty |
| `Gemini` | `ChatOpenAI` | provider default | Routed through Google's OpenAI-compatible endpoint |
| `Groq` | `ChatOpenAI` | provider default | Routed through Groq's OpenAI-compatible endpoint |
| `Ollama` | `ChatOllama` | provider default | `stop_sequences` not forwarded |
| `Bedrock` | `ChatBedrock` | provider default | Region from `AWS_REGION`, default `us-east-1` |
| `Custom` | `ChatOpenAI` | `8192` | `base_url` **required** (asserted), OpenAI-compatible API assumed |

Sources: [llm.py](biomni/llm.py#L97-L270)

> [!TIP]
> If your temperature or stop-sequence settings appear to be "ignored" on `gpt-5*` models, this is not a config bug — the OpenAI branch deliberately strips both fields from the request payload because those models reject them with 400 errors. Config consumers of `gpt-5` effectively run at provider-default temperature regardless of `default_config.temperature`.

Sources: [llm.py](biomni/llm.py#L105-L134)

## Configuration Precedence

Biomni resolves settings through a well-defined fallback chain, formally documented in the repo guide: **Direct params > Runtime config > Env vars > Defaults**. Mechanically, this emerges from three independent mechanisms rather than a central resolver:

1. **Env vars → singleton**: `BiomniConfig.__post_init__` overwrites dataclass defaults at instantiation, so `default_config` already carries your environment settings before any consumer touches it.
2. **Runtime mutation → singleton**: Code that sets `default_config.llm = "gpt-4"` mutates the shared instance; every consumer constructed *afterward* sees it. Agents already constructed are unaffected.
3. **Constructor params → instance**: `A1.__init__` accepts all settings as `None`-defaulted parameters and applies `if x is None: x = default_config.x` — so an explicitly passed parameter wins over the singleton for that agent only.

Sources: [configuration.md](docs/configuration.md#L128-L132), [a1.py](biomni/agent/a1.py#L82-L98)

The critical asymmetry — and the most common source of user confusion — is the **split-brain LLM configuration**: constructor parameters override the singleton only for *agent reasoning*. The tool/database layer (`_query_llm_for_api` and its siblings) imports `default_config` directly and never sees agent-level overrides. This is a feature, not a defect: it enables the cost-optimization pattern where a frontier model reasons while a cheaper model executes database queries.

| Configuration Method | Affects Agent Reasoning | Affects Database Queries | Persistence |
|---|---|---|---|
| `A1(llm=...)` constructor param | ✅ | ❌ | That instance only |
| `default_config.llm = ...` at runtime | ✅ (agents created after) | ✅ (immediately) | Process lifetime |
| `BIOMNI_LLM` env var | ✅ | ✅ | Until env changes |
| Dataclass default | Fallback only | Fallback only | Source code |

Sources: [tool/database.py](biomni/tool/database.py#L52-L60), [configuration.md](docs/configuration.md#L49-L74)

A subtle implementation detail in `A1.__init__`: the `get_llm` call passes *both* the resolved explicit values *and* `config=default_config` simultaneously. Since `get_llm` itself applies `if x is None: x = config.x`, this creates a double-fallback — the constructor's resolution feeds non-`None` values that always win, while `config=default_config` covers the edge where the agent constructor itself was called with no overrides at all.

Sources: [a1.py](biomni/agent/a1.py#L197-L204), [llm.py](biomni/llm.py#L35-L46)

## Commercial Mode

`commercial_mode` is the one config field that changes *code paths*, not just parameters. When `True`, `A1.__init__` swaps its import of `biomni/env_desc.py` (academic: all datasets) for `biomni/env_desc_cm.py` (commercial-licensed datasets only), and subsequently filters the know-how document library. The choice is made at agent construction and printed in the startup banner — `🏢 Commercial mode` vs `🎓 Academic mode`.

```mermaid
flowchart LR
    CM["commercial_mode"] -->|True| CMOD["env_desc_cm<br/>licensed datasets only"] --> A1C["A1 environment"]
    CM -->|False| AMOD["env_desc<br/>all datasets"] --> A1C
    A1C --> KH["KnowHowLoader"]
    CM -->|True| FILTER["_filter_know_how_for_commercial_mode"] --> KH
```

Sources: [a1.py](biomni/agent/a1.py#L100-L113), [a1.py](biomni/agent/a1.py#L212-L217)

## Data Path Behavior

The `path` config does more than set a string. At agent construction, the resolved path is created if missing, then expanded into a fixed `biomni_data` sub-structure (`biomni_data/benchmark/` and `biomni_data/data_lake/`), which is auto-populated from the `biomni-release` S3 bucket when `expected_data_lake_files` is not supplied. The agent then stores the *expanded* path — `os.path.join(path, "biomni_data")` — so downstream tools always operate on the nested directory regardless of what you configured. The `expected_data_lake_files` constructor parameter is the opt-out valve for this download behavior.

Sources: [a1.py](biomni/agent/a1.py#L151-L194)

## The Environment Layer: cli_tools_config.json

Distinct from the runtime config, `biomni_env/cli_tools_config.json` is a declarative manifest describing bioinformatics CLI binaries (PLINK 2.0, IQ-TREE, GCTA, BWA, FastTree, MUSCLE, HOMER) installed by `biomni_env/install_cli_tools.sh` during environment setup. Each entry specifies per-platform download URLs, the installed binary path, and a version-check command. This file is consumed by the setup pipeline, not by the Python runtime — it never appears in `BiomniConfig` and editing it changes what the *installer* deploys, not what a running agent does.

| Entry Field | Role |
|---|---|
| `name` / `description` | Human-readable tool identity |
| `function_name` | Installer function to invoke |
| `downloads.{linux, macos_intel, macos_arm64}` | Per-platform artifact URLs |
| `binary_path` | Where the binary lands on `PATH` |
| `version_command` | Command to verify installation |

Sources: [cli_tools_config.json](biomni_env/cli_tools_config.json#L1-L15)

## Startup Introspection

Every `A1` construction prints a full configuration banner (`🔧 BIOMNI CONFIGURATION`) rendering `default_config.to_dict()` field-by-field, plus a separate `🤖 AGENT LLM` block when constructor overrides diverge from the singleton. API keys are masked to their last four characters. Use this banner as ground truth when debugging precedence questions — it shows exactly what the singleton held at construction time versus what the constructor overrode.

Sources: [a1.py](biomni/agent/a1.py#L115-L147), [config.py](biomni/config.py#L83-L95)

## Next Steps

- For provider-branch internals beyond configuration (responses-API workarounds, model registries), see [LLM Provider Abstraction](21-llm-provider-abstraction).
- For how `use_tool_retriever` and `path` interact with tool selection, see [Tool Retriever and Resource Selection](14-tool-retriever-and-resource-selection).
- For where downloaded data-lake files under `path` are consumed, see [Data Lake and Environment Catalog](18-data-lake-and-environment-catalog).
- For minimal first-run setup (API keys, `.env`), see [Quick Start](2-quick-start).