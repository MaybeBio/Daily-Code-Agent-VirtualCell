

CellGym's `LlamaCppCellGemmaBackend` is the HTTP bridge between the RL environment and a locally served, quantized GGUF build of the CellGemma model. Instead of loading Transformers weights into your Python process, you launch a `llama.cpp llama-server` process hosting a gene-token-preserving GGUF conversion (e.g. `Sandeep4235/cellgemma-e4b-GGUF:Q8_0`), and the backend speaks to it over plain HTTP — health probing, gene-tokenization audits, raw completion requests, retry handling, and residual decoding are all encapsulated behind the same `CellGemmaBackend` interface used everywhere else in CellGym. This page covers the backend's architecture, its strict prompt-and-payload contract, configuration, a hands-on run walkthrough, and the mock-transport test strategy that pins all of these behaviors down.

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L1-L11), [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L1-L10)

## Position in the Backend Architecture

The backend subclasses the abstract `CellGemmaBackend` from `cellgym.backends.base`, so `BioLabEnv` can treat it interchangeably with the mock and HuggingFace backends — it only has to implement the `config` property and `predict()`. Everything specific to llama.cpp lives inside one module: `LlamaCppConfig` (validated settings), `strip_leading_bos` (prompt hygiene), the backend class itself, and module-level constants declaring the recommended GGUF repository, the official count of 20,256 added gene tokens, and the supported quantizations. Collaborators are injectable: a `CellGemmaPromptBuilder` formats and validates the prompt, and an `ExpressionDecoder` (defaulting to `RankDecayExpressionDecoder`) converts ranked residual tokens into continuous LFC vectors.

```mermaid
flowchart TB
    CALLER["BioLabEnv and example scripts"]

    subgraph BACKEND["LlamaCppCellGemmaBackend"]
        PB["CellGemmaPromptBuilder<br/>turn wrapper + strict section order"]
        BOS["strip_leading_bos<br/>remove leading BOS markers"]
        PAY["build_completion_payload<br/>sampler chain: temperature, top_k, top_p"]
        HTTP["httpx.Client<br/>Bearer auth, 120 s timeout"]
        PARSE["parse_cellgemma_output<br/>ranked plus/minus gene tokens"]
        DEC["RankDecayExpressionDecoder<br/>residuals to continuous LFC"]
    end

    subgraph SERVER["llama.cpp llama-server hosting GGUF"]
        H["GET /health"]
        T["POST /tokenize"]
        C["POST /completion"]
    end

    CALLER -->|"PerturbationQuery"| PB
    PB --> BOS --> PAY --> HTTP
    HTTP -->|"raw completion endpoint only"| C
    CALLER -.->|"pre-flight readiness"| H
    CALLER -.->|"gene-token audit"| T
    C -->|"content"| PARSE --> DEC
    DEC -->|"CellGemmaPrediction"| CALLER
```

Two module exports make the backend a first-class citizen of the public API: `LlamaCppCellGemmaBackend` and `LlamaCppConfig` are re-exported from `cellgym.backends` (and from the package root, as the runnable example imports them directly from `cellgym`), alongside `RECOMMENDED_GGUF_REPO` and `strip_leading_bos` for downstream introspection.

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L85-L114), [base.py](/src/cellgym/backends/base.py#L80-L87), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L34-L38), [__init__.py](/src/cellgym/backends/__init__.py#L27-L33), [llamacpp_cellgemma_run.py](/examples/llamacpp_cellgemma_run.py#L16-L23)

## Why Raw `/completion` (and Not the Chat API)

The class docstring states the two non-negotiable design rules: **never** use `/v1/chat/completions`, and **always** strip leading `<bos>` markers. The chat-completions route would let the server re-template the prompt, destroying the exact `CellGemma` turn format the prompt builder enforces; the backend instead POSTs the verbatim prompt to llama.cpp's raw `/completion` endpoint, and the test suite asserts the endpoint path is `/completion` with no `/v1/chat/completions` anywhere. BOS stripping matters because llama.cpp prepends its own BOS token automatically — sending a prompt that still contains `<bos>` (or `<s>`) would produce a double-BOS sequence known to degrade model output. `strip_leading_bos` loops until no leading BOS marker remains, so even doubly-prefixed prompts are cleaned.

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L85-L90), [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L80-L84), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L72-L82), [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L18-L23)

The other pillar is **gene-token preservation**. The compatible GGUF conversions carry 20,256 added gene-symbol tokens marked `USER_DEFINED`, so symbols like `GPNMB` tokenize as a single unit instead of fragmenting into subwords — a property the ranked-residual output format depends on. `verify_gene_tokenization()` turns this into a runtime audit: it POSTs `" GPNMB"` (with the leading space, exactly as it appears in prompts) to `/tokenize` and reports success only if the server returns one token, tolerating an optional prepended BOS token (id 1 or 2). Calling this once after startup — as the example script does — catches a wrongly-converted GGUF before it silently corrupts an episode.

> [!TIP]
> Run `verify_gene_tokenization()` before any long RL run: if a generic (non-gene-token) GGUF is loaded, gene names will split into subword fragments and every downstream residual parse will be garbage — the check costs one HTTP round-trip and prevents hours of silent misbehavior.

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L1-L11), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L164-L177), [llamacpp_cellgemma_run.py](/examples/llamacpp_cellgemma_run.py#L53-L54)

## LlamaCppConfig Reference

`LlamaCppConfig` is a frozen, slotted dataclass validated eagerly in `__post_init__`, so a mis-typed sampling setting fails at construction rather than mid-episode. Defaults mirror CellGemma's official sampling recipe: temperature 0.7, `top_k` 64, `top_p` 0.95 — and notably `min_p` 0.0, because the sampler chain (`temperature → top_k → top_p`) is passed to llama.cpp explicitly and min-p filtering is disabled by default.

| Field | Type / Default | Constraint | Role |
|---|---|---|---|
| `base_url` | `str`, `"http://127.0.0.1:8080"` | trailing `/` stripped at client build | llama-server address |
| `n_predict` | `int`, `1024` | `1 ≤ n ≤ 8192` | max generated tokens per rollout |
| `temperature` | `float`, `0.7` | non-negative | sampling temperature |
| `top_k` | `int`, `64` | non-negative | top-k filtering |
| `top_p` | `float`, `0.95` | `(0, 1]` | nucleus filtering |
| `min_p` | `float`, `0.0` | `[0, 1]` | min-p filtering (disabled by default) |
| `samplers` | `tuple`, `("temperature", "top_k", "top_p")` | order sent verbatim | explicit sampler chain |
| `timeout_seconds` | `float`, `120.0` | applied to the `httpx.Client` | per-request timeout |
| `max_retries` | `int`, `2` | non-negative; attempts = `max_retries + 1` | retry budget for `/completion` |
| `model_repo` | `str`, `Sandeep4235/cellgemma-e4b-GGUF` | recorded in prediction metadata | provenance tracking |
| `api_key` | `str | None`, `None` | emitted as `Authorization: Bearer …` | secured/gateway deployments |

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L41-L69)

The config also drives the backend's `CellGemmaInferenceConfig` view: `model_id` is set to `model_repo`, `temperature` and `max_new_tokens` are mirrored from the llama.cpp settings, and `add_special_tokens` stays `False` as the base interface mandates. This dual view is what lets shared machinery (e.g. ensemble uncertainty rollouts in `predict_stochastic_ensemble`) read consistent hyperparameters no matter which backend is installed.

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L101-L106), [base.py](/src/cellgym/backends/base.py#L17-L38), [base.py](/src/cellgym/backends/base.py#L89-L104)

## The `predict()` Pipeline

`predict()` is the only abstract method the backend implements, and its body is a straight-line pipeline. It resolves the `mean_shift_baseline` (zero vector if absent), derives the `Source:` and `Mean Global prediction:` gene lists by ranking the top 1,000 strictly-positive genes (unless the query supplies precomputed lists), delegates prompt assembly to the prompt builder — which wraps the body in `<|turn>user … <|turn>model` and validates section order before returning — and then hands the prompt to `build_completion_payload`. Seeds are deterministic by construction: `None` becomes `0`. After the HTTP round-trip, the raw `content` string flows through `parse_cellgemma_output` and the decoder into a `CellGemmaPrediction` whose metadata pins down provenance: `backend: "llamacpp"`, the base URL, model repo, `n_predict`, and the server-reported `tokens_predicted`.

```mermaid
sequenceDiagram
    autonumber
    participant Env as BioLabEnv
    participant B as LlamaCppCellGemmaBackend
    participant PB as CellGemmaPromptBuilder
    participant S as llama-server

    Env->>B: predict(PerturbationQuery, seed)
    B->>B: resolve mean_shift, rank top 1000 genes
    B->>PB: build_prompt(...)
    PB-->>B: validated turn-formatted prompt
    B->>B: strip_leading_bos, assemble payload
    B->>S: POST /completion (seed, samplers, n_predict, stop)
    S-->>B: JSON with content field
    B->>B: parse_cellgemma_output, decoder.decode
    B-->>Env: CellGemmaPrediction (residuals, LFC, metadata)
```

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L232-L291), [prompt.py](/src/cellgym/backends/prompt.py#L304-L356)

The payload itself is deliberately minimal and explicit. Beyond the stripped prompt and sampler settings, two details are worth internalizing: `stop` sequences (`"<|turn>"` and `"<end_of_turn>"`) terminate generation at the first turn boundary so the server never rambles past one rollout, and a `seed` key is only present when one was provided. The HTTP call is wrapped by `_post_completion`, which retries up to `max_retries + 1` attempts, validates that a 200 response contains a JSON object, and raises a `RuntimeError` carrying the HTTP status and the first 300 characters of the error body — the exact message the non-200 test matches against.

| Payload key | Source | Purpose |
|---|---|---|
| `prompt` | BOS-stripped, format-validated prompt | exact CellGemma turn structure |
| `temperature` / `top_k` / `top_p` / `min_p` | `LlamaCppConfig` (or call-level override) | sampling controls |
| `samplers` | config `samplers` tuple | explicit chain order to the server |
| `n_predict` | config, clamped `[1, 8192]` | generation length cap |
| `stop` | hardcoded `["<|turn>", "<end_of_turn>"]` | single-rollout termination |
| `seed` | call argument, default `0` | reproducible rollouts |

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L179-L204), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L206-L230)

Parsing is deliberately tolerant of noisy model output: a regular expression captures `+GENE` / `-GENE` tokens, strips numbering prefixes and trailing punctuation, preserves first-seen rank order, and deduplicates repeats. The decoder then maps those ranked residuals onto the environment's gene universe, producing sign-correct LFC values (the tests assert `+GPNMB` yields a positive LFC entry while `-MYC` yields a negative one). The decoder's internal math is covered in [Expression Decoder Architectures](13-expression-decoder-architectures); here it suffices to know the backend hands it `(ranked_residuals, mean_shift, gene_names, baseline_expression)` verbatim.

Sources: [decoder.py](/src/cellgym/backends/decoder.py#L19-L107), [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L93-L96), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L269-L275)

## Running Local GGUF Inference

The only extra dependency is `httpx` (>= 0.27), available via the `gguf` extra; the backend imports it lazily and raises an actionable `RuntimeError` pointing at `cellgym[gguf]` if it is missing. The client is built lazily on first use, with the base URL's trailing slash stripped, the configured timeout, and an optional `Authorization: Bearer` header when `api_key` is set — which also makes the backend usable behind authenticated inference gateways, not just localhost.

Sources: [pyproject.toml](/pyproject.toml#L43-L47), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L116-L134), [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L136-L169)

Launch the server first. The module docstring's reference command uses `-ngl 99` (full GPU offload), while the example script's docstring recommends `-ngl 20` — partial CPU offload — for 4 GB GPUs, with `-c 8192` providing enough context for the 2,000-gene prompt blocks:

```bash
llama-server -hf Sandeep4235/cellgemma-e4b-GGUF:Q8_0 -ngl 20 -c 8192
```

| Choice | Options | Guidance |
|---|---|---|
| Quantization | `Q8_0` (default in docs), `Q6_K`, `BF16` | all three declared in `SUPPORTED_GGUF_QUANTIZATIONS`; `Q8_0` is the documented sweet spot |
| GPU layers (`-ngl`) | `99` full offload, `20` partial | `20` fits ~4 GB VRAM cards per the example docstring |
| Context (`-c`) | `8192` | accommodates top-1,000-gene prompt sections |
| Source | `-hf Sandeep4235/cellgemma-e4b-GGUF` | the gene-token-preserving conversion (`RECOMMENDED_GGUF_REPO`) |

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L1-L11), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L34-L38), [llamacpp_cellgemma_run.py](/examples/llamacpp_cellgemma_run.py#L1-L9)

With the server up, `examples/llamacpp_cellgemma_run.py` exercises the full path against a real episode:

```mermaid
flowchart LR
    A["pip install cellgym with gguf extra"] --> B["launch llama-server<br/>Q8_0, -ngl 20, -c 8192"]
    B --> C["run examples/llamacpp_cellgemma_run.py"]
    C --> D{"health_check()"}
    D -- "unreachable" --> E["print launch hint and exit"]
    D -- "ok" --> F["verify_gene_tokenization GPNMB"]
    F --> G["BioLabEnv reset seed=0"]
    G --> H["step_custom: trametinib at 0.55<br/>TARGETED_PANEL_50 assay"]
    H --> I["save JSON rollout artifact"]
```

The script loads the `sensitization` task config and pins `cfg.backend.n_rollouts_uncertainty = 1`, so a single live rollout per step keeps local iteration fast rather than paying for the 3-rollout uncertainty ensemble. It aborts early with the exact launch command if `/health` is unreachable, prints the gene-tokenization audit result, then steps the environment with a small-molecule intervention (trametinib at normalized dosage 0.55, targeted 50-gene panel readout), reporting reward, residual count, and task metrics. Optionally it writes a JSON artifact containing the model repo, the tokenization check, the intervention parameters, reward, metrics, and the top-50 ranked residuals — a compact evidence record for a live model run.

Sources: [llamacpp_cellgemma_run.py](/examples/llamacpp_cellgemma_run.py#L38-L51), [llamacpp_cellgemma_run.py](/examples/llamacpp_cellgemma_run.py#L53-L69), [llamacpp_cellgemma_run.py](/examples/llamacpp_cellgemma_run.py#L71-L88)

## Operational Behaviors

| Behavior | Implementation | Guarantee |
|---|---|---|
| Health probing | `GET /health`, status checked against `{ok, healthy, ready}` | returns `False` on any failure; never raises |
| Gene-token audit | `POST /tokenize` with `" GPNMB"` | single-token check; raises on non-200 |
| Retries | `max_retries + 1` attempts around `/completion` | final `RuntimeError` chains the last error |
| Timeouts | `httpx.Client(timeout=timeout_seconds)` | hung servers fail after 120 s by default |
| Auth | `Authorization: Bearer <api_key>` header | gateway/remote deployments supported |
| Lifecycle | `close()` + context-manager protocol | owned clients are closed on `__exit__` |
| Determinism | `seed` defaults to `0`; passed through to `/completion` | reproducible rollouts per seed |
| Ensemble uncertainty | inherited `predict_stochastic_ensemble` | seeds `base_seed + i` per rollout |

The context-manager contract is ownership-aware: if you inject your own `http_client` (as the tests do), the backend will not close it; only clients it constructed itself are torn down. This keeps test fixtures and shared clients safe while giving scripts a one-liner `with` block for cleanup.

> [!TIP]
> The seed contract composes upward: because `predict()` maps `None → 0` and the ensemble uses `base_seed + i`, identical query + seed pairs against the same server are bitwise reproducible — which is exactly what the OOD guard's variance-based uncertainty estimation relies on when it perturbs seeds across rollouts.

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L136-L162), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L206-L230), [base.py](/src/cellgym/backends/base.py#L89-L104), [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L136-L169)

## Verification Without a Live Server

The test suite replaces llama-server with `httpx.MockTransport` handlers injected through the `http_client` parameter, so every network behavior is pinned down deterministically in CI. The main payload test captures the outgoing request and asserts the full contract at once: the endpoint is `/completion` (never the chat API), the prompt carries no leading `<bos>` but does start with `<|turn>user\n` and end with `\n<|turn>model\n`, every sampler field matches the config, the sampler chain order is `["temperature", "top_k", "top_p"]`, the seed is propagated verbatim, the mock content parses into the expected residual ranking, and metadata reports `backend == "llamacpp"`.

| Test | Scenario | Proves |
|---|---|---|
| `test_strip_leading_bos_prevents_double_bos` | `<bos>`- and `<s>`-prefixed prompts | BOS stripping loops until clean |
| `test_llamacpp_payload_sampling_and_completion_parsing` | healthy mock server | payload contract, endpoint choice, parse + decode + metadata |
| `test_llamacpp_non_200_error_handling` | `/health` 503, `/completion` 500 | `health_check` → `False`; `predict` → `RuntimeError` with HTTP status |
| `test_llamacpp_context_manager_close_and_bearer_auth` | injected client + `api_key` | Bearer header sent; owned client closed on exit |

Sources: [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L24-L96), [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L99-L113), [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L18-L23)

The tokenization audit is tested the same way — the mock handler returns a single token id `256100` for `" GPNMB"`, and the test asserts `intact is True` with that id surfaced — demonstrating that `verify_gene_tokenization` reads the `tokens` array in both integer and `{"id": …}` object forms.

Sources: [test_llamacpp_backend.py](/tests/test_llamacpp_backend.py#L40-L45), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L164-L177)

## Troubleshooting Quick Reference

| Symptom | Likely cause | Fix |
|---|---|---|
| `health_check()` returns `False` | server not started, still loading (503), or wrong `base_url` | start llama-server; wait for ready status; verify the URL/port |
| `RuntimeError: … requires 'cellgym[gguf]'` | `httpx` not installed | `pip install "cellgym[gguf]"` |
| `RuntimeError: … HTTP 500` after retries | server-side failure | inspect llama-server logs; raise `max_retries` for flaky endpoints |
| `verify_gene_tokenization` → `intact=False` | GGUF lacks `USER_DEFINED` gene tokens | use the gene-token-preserving repo (`Sandeep4235/cellgemma-e4b-GGUF`) |
| Slow rollouts on small GPUs | full offload thrashing | reduce `-ngl` (e.g. `20`) for partial CPU offload; keep `n_rollouts_uncertainty = 1` while iterating |

Sources: [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L116-L124), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L150-L162), [llamacpp_cellgemma_run.py](/examples/llamacpp_cellgemma_run.py#L1-L9)

## How It Compares With the Other Backends

All three backends satisfy the same `CellGemmaBackend` contract, so swapping them is a constructor choice at `BioLabEnv` creation. The llama.cpp backend occupies the middle ground: real model weights and real tokenization without the Python-side GPU stack that `HuggingFaceCellGemmaBackend` requires (`torch`, `accelerate`, `bitsandbytes` in the `gpu` extra), and without the mock's synthetic priors.

| Aspect | Mock backend | llama.cpp GGUF | HuggingFace backend |
|---|---|---|---|
| Weights | none (stochastic priors) | quantized GGUF file served by llama-server | `google/cellgemma-e4b` safetensors |
| Runtime dependency | none | external server process + `httpx` | `torch` + `transformers` + `accelerate` |
| Real gene tokenization | simulated | yes (`USER_DEFINED` tokens, auditable via `/tokenize`) | yes |
| Hardware floor | CPU only | CPU; GPU optional via `-ngl` | CUDA/accelerate recommended |
| Determinism | seeded | seeded via `/completion` `seed` | seeded |
| Intended use | CI, unit tests, offline dev | local inference on modest hardware | reference-fidelity runs |

Sources: [base.py](/src/cellgym/backends/base.py#L79-L87), [llamacpp_backend.py](/src/cellgym/backends/llamacpp_backend.py#L85-L90), [pyproject.toml](/pyproject.toml#L43-L75)

Interface compliance subtleties shared across backends — the `PerturbationQuery` structure, `CellGemmaInferenceConfig` invariants such as `add_special_tokens=False`, and how `BioLabEnv` consumes predictions — are detailed in [CellGemma Interface Compliance](11-cellgemma-interface-compliance) and [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend).

Sources: [base.py](/src/cellgym/backends/base.py#L17-L53)

## Next Steps

- [CellGemma Interface Compliance](11-cellgemma-interface-compliance) — the prompt format and inference config contract this backend validates and serves.
- [Expression Decoder Architectures](13-expression-decoder-architectures) — how the ranked residuals returned by `/completion` become continuous LFC and expression vectors.
- [OOD Guard & Uncertainty Estimation](8-ood-guard-and-uncertainty-estimation) — how multi-seed ensemble rollouts over this backend drive hallucination detection.
- [Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark) — the task context used by the example script's `sensitization` configuration.
- [Quick Start](2-quick-start) — installation and first-run instructions covering the `gguf` extra.
