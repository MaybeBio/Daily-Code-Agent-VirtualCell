

This page explains how CellGym ships its interactive RL virtual lab to production on Vercel's serverless platform. It covers the single-file FastAPI entrypoint (`api/index.py`), the `vercel.json` bundle strategy, pre-trained PPO weight serving, backend selection with graceful degradation, concurrency handling under serverless constraints, and the contract test suite that keeps the deployment verifiable. For the browser experience itself, see [Interactive Web Lab & API](3-interactive-web-lab-and-api).

The deployed instance lives at **[cellgym-gamma.vercel.app](https://cellgym-gamma.vercel.app)**, paired with a lazy-mounted Hugging Face ZeroGPU Studio.
Sources: [README.md](/README.md#L7), [api/index.py](/api/index.py#L1-L47)

## Serverless Constraints Drive the Architecture

Vercel's Python runtime imposes three hard constraints, and every design decision in the API layer traces back to them: a **250 MB unpacked bundle limit**, **60-second function timeouts**, and **no persistent in-process state across cold starts**. The project answers these with aggressive dependency discipline — the core install in `requirements.txt` contains only `fastapi`, `pydantic`, `numpy`, `gymnasium`, `pyyaml`, and `httpx`. The `pyproject.toml` comments state the rationale explicitly: core dependencies stay lean (under 60 MB unzipped) so serverless deployments fit Vercel's 250 MB limit, while heavy packages (`torch`, `transformers`, `anndata`, `pandas`, `pyarrow`) are relegated to optional extras like `gpu` and `export` that the API never imports.

The second defense is bundle exclusion. `vercel.json` strips `tests/**`, `examples/**`, `.github/**`, `docs/**`, `*.md`, `artifacts/**`, and `outputs/**` from the deployed function, and sets `maxDuration: 60` — the maximum Vercel allows, chosen because a PPO fallback train plus simulation must fit inside one invocation. The entrypoint is declared twice for clarity: `"api/index.py"` in `vercel.json`'s functions map and `api.index:app` under `[tool.vercel]` in `pyproject.toml`.

| Vercel Constraint | Design Adaptation | Implementation |
| :--- | :--- | :--- |
| 250 MB bundle limit | Lean core deps + optional extras | [requirements.txt](/requirements.txt#L1-L6), [pyproject.toml](/pyproject.toml#L36-L44) |
| Bundle size (file bloat) | `excludeFiles` glob stripping non-runtime paths | [vercel.json](/vercel.json#L6) |
| 60 s max execution | Pre-trained `.npz` weights; fallback training on Mock only | [api/index.py](/api/index.py#L217-L238) |
| Cold starts / ephemeral state | Module-level caches + thread locks rebuilt per instance | [api/index.py](/api/index.py#L49-L54) |

Sources: [pyproject.toml](/pyproject.toml#L36-L44), [requirements.txt](/requirements.txt#L1-L6), [vercel.json](/vercel.json#L1-L9)

Because the API runs without GPU packages, it cannot host CellGemma inference itself. Instead it acts as an orchestrator: the mock backend runs in-process, while live CellGemma inference is delegated to a remote llama.cpp server or the HF Space. This split is covered in [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend) and [llama.cpp GGUF Inference](12-llama-cpp-gguf-inference).

## Deployment Architecture

The request flow through the deployment is a single serverless function serving both the editorial UI and the JSON API. On cold start, `api/index.py` performs a `sys.path` bootstrap — inserting the repository's `src/` directory — so the uninstalled `cellgym` package resolves correctly inside Vercel's lambda, then eagerly caches the HTML template into memory to avoid per-request filesystem reads.

```mermaid
flowchart TB
    subgraph VERCEL["Vercel Serverless Function (maxDuration: 60s)"]
        FASTAPI["FastAPI app — api/index.py"]
        CACHE["Module-level caches<br/>_PPO_CACHE (32 entries) · _PRETRAINED_TEMPLATE_CACHE<br/>_LLAMACPP_BACKEND_CACHE"]
        W["api/weights/*.npz<br/>Pre-trained PPO checkpoints"]
        FASTAPI --- CACHE
    end

    subgraph REQUEST["POST /api/simulate Pipeline"]
        VAL["Pydantic validation<br/>SimulateRequest / ManualActionSpec"]
        ENV["BioLabEnv<br/>(task + noise + budget config)"]
        AGENT["BaselinePPOAgent / RandomAgent / Manual"]
        FASTAPI --> VAL --> ENV --> AGENT
    end

    subgraph BACKENDS["Backend Selection"]
        BK["LlamaCppCellGemmaBackend<br/>(CELLGEMMA_SERVER_URL + health check)"]
        MOCK["MockCellGemmaBackend<br/>(fallback, CPU-only)"]
        BK -->|"unreachable"| MOCK
    end

    UI["Browser UI<br/>api/templates/index.html<br/>(cached at import)"] -->|"GET /"| FASTAPI
    UI -->|"POST /api/simulate"| FASTAPI
    W -->|"load_weights_file"| AGENT
    AGENT --> BK
    AGENT --> MOCK
    STUDIO["HF ZeroGPU Studio<br/>(lazy-mounted iframe)"] -.->|"CELLGEMMA_SPACE_URL"| UI
```

Sources: [api/index.py](/api/index.py#L18-L54), [api/index.py](/api/index.py#L264-L268), [vercel.json](/vercel.json#L1-L9), [README.md](/README.md#L98-L125)

> [!TIP]
> The `sys.path.insert(0, str(SRC_DIR))` bootstrap at [api/index.py](/api/index.py#L18-L23) exists because Vercel deploys the raw function file rather than installing the wheel — without it, `import cellgym` would fail entirely on the lambda.

## API Surface & Request Contract

The deployment exposes exactly three routes, all synchronous `def` handlers (Vercel runs them per-invocation). The `POST /api/simulate` contract is fully typed with Pydantic v2: `SimulateRequest` constrains `task` and `cell_line` to `Literal` enums, `seed` to `[0, 99999]`, and `max_steps` to `[1, 10]` — the upper bound aligning with the lab budget's step economy. Responses round every metric to deterministic precision (3–4 decimals) so the UI's KPI strip renders stable values across replays.

| Route | Method | Purpose | Key Behavior |
| :--- | :--- | :--- | :--- |
| `/` | GET | Serves cached editorial UI | `HTMLResponse` from module-cached template; 500 if missing |
| `/api/health` | GET | Backend/version probe | Reports `ok`/`degraded`, backend name, `space_url`, task list |
| `/api/simulate` | POST | Runs a full RL episode | Agent selection, step-by-step trace, outcome label, budget remaining |

The `ManualActionSpec` model demonstrates the validation depth: compound names must match pattern `^[A-Za-z0-9@+\-\[\]()=#$./\\%_:]+$` (blocking injection payloads), dosage is clamped to `[0, 100]`, and `assay` is restricted to the four `AssayReadoutType` enum values. A special compound string `DECLARE_RESISTANT` is whitelisted in the simulate handler and routed to `InterventionType.DECLARE_RESISTANT` via `env.step_custom`.

| Request Field | Type / Constraint | Default |
| :--- | :--- | :--- |
| `task` | `Literal["thyroid_gpnmb", "sensitization", "pathway_discovery"]` | `thyroid_gpnmb` |
| `cell_line` | `Literal["random_blinded", "B-CPAP", "IHH-4", "TPC-1"]` | `random_blinded` |
| `agent` | `Literal["ppo", "random", "manual"]` | `ppo` |
| `seed` | `int`, 0–99999 | `42` |
| `max_steps` | `int`, 1–10 | `6` |
| `manual_action` | `ManualActionSpec \| None` | `None` |

Sources: [api/index.py](/api/index.py#L57-L106), [api/index.py](/api/index.py#L264-L297), [api/index.py](/api/index.py#L300-L420)

## Backend Selection & Graceful Degradation

Backend resolution follows a two-stage check executed on every request. If the `CELLGEMMA_SERVER_URL` environment variable is set (optionally with `CELLGEMMA_API_KEY` for Bearer auth), the API reuses a module-level `LlamaCppCellGemmaBackend` cached per `(server_url, api_key)` pair — avoiding per-request client construction. It then performs a live `health_check()`; if the remote llama-server is unreachable, the deployment **silently degrades** to `MockCellGemmaBackend` rather than failing the request. Without the env var, the mock backend is used directly, which is why the Vercel deployment runs CPU-only stochastic Perturb-seq priors out of the box.

Degradation is observable rather than hidden: `/api/health` returns `"status": "degraded"` plus a `detail` string explaining the fallback, and the UI renders an amber `degradedBadge` driven by the `backend_degraded` field. This is a deliberate operational contract — users can always simulate, but they're never misled about whether live CellGemma inference is active.

| Environment Variable | Effect | Validation |
| :--- | :--- | :--- |
| `CELLGEMMA_SERVER_URL` | Enables live llama.cpp backend | Stripped; absent/blank → mock |
| `CELLGEMMA_API_KEY` | Bearer token on llama-server requests | Blank → `None` |
| `CELLGEMMA_PPO_WEIGHTS_DIR` | Overrides weight lookup directory | `"none"` disables pretrained path |
| `CELLGEMMA_SPACE_URL` | Overrides Studio iframe target | HTTPS-only; unsafe → default |

Sources: [api/index.py](/api/index.py#L109-L143), [api/index.py](/api/index.py#L284-L297)

> [!TIP]
> When the live llama.cpp backend is active, the PPO fallback-training path in `_get_trained_ppo` deliberately swaps in a `MockCellGemmaBackend` for the 16-episode surrogate training ([api/index.py](/api/index.py#L221-L224)) — training against a live HTTP backend would blow the 60-second serverless budget.

## PPO Policy Serving: Pre-trained Weights & On-Demand Fallback

Serving a trained RL policy inside a 60-second lambda without shipping a GPU is the deployment's central engineering problem, solved with a three-tier resolution strategy in `_get_trained_ppo`. **Tier 1** checks for pre-trained checkpoints: `_find_pretrained_ppo_weights` looks for `{task}_{cell_line}.npz` (then a task-generic fallback) in `CELLGEMMA_PPO_WEIGHTS_DIR` or the bundled `api/weights/` directory. A matching file is loaded once into `_PRETRAINED_TEMPLATE_CACHE` and then forked per-request via `template.fork_for_env(eval_env, seed=seed)` — giving each invocation an isolated agent without re-reading the file. **Tier 2** is the `_PPO_CACHE` keyed by `(task, cell_line, seed, max_steps, backend_name)` — note that `max_steps` and backend are part of the key because they alter the training environment. **Tier 3** trains from scratch: 16 PPO episodes on a reduced 8-cell environment, capped at 32 cache entries with FIFO eviction.

The bundled checkpoints are reproducible artifacts built by `examples/build_vercel_weights.py`, which trains a dedicated PPO policy per UI cohort under fixed seeds and saves compact `.npz` files (printed size in KB) directly into `api/weights/`. The four shipped files match the cohort seeds table exactly.

| Cohort | Train Episodes | Seed | Artifact |
| :--- | :---: | :---: | :--- |
| `B-CPAP` | 80 | 42 | `api/weights/thyroid_gpnmb_B-CPAP.npz` |
| `IHH-4` | 80 | 43 | `api/weights/thyroid_gpnmb_IHH-4.npz` |
| `TPC-1` | 100 | 44 | `api/weights/thyroid_gpnmb_TPC-1.npz` |
| `random_blinded` | 160 | 45 | `api/weights/thyroid_gpnmb_random_blinded.npz` |

The contract test suite proves the fast path: with bundled weights present and `CELLGEMMA_PPO_WEIGHTS_DIR` deleted, a PPO simulate request completes with **zero** calls to `BaselinePPOAgent.train` — inference is instant, no cold-start training penalty.
Sources: [api/index.py](/api/index.py#L177-L242), [examples/build_vercel_weights.py](/examples/build_vercel_weights.py#L12-L59), [tests/test_vercel_app.py](/tests/test_vercel_app.py#L225-L247)

## Concurrency Under Serverless Conditions

Although each lambda invocation is nominally isolated, Vercel reuses warm instances for concurrent requests, so shared mutable state must be protected. The entrypoint uses two `threading.Lock` instances: `_PPO_LOCK` serializes access to both `_PPO_CACHE` and `_PRETRAINED_TEMPLATE_CACHE`, while `_BACKEND_LOCK` guards the llama.cpp client cache. Critically, locks protect only the *cache* — the per-request agent is always a fresh fork with its own RNG and environment, so two simultaneous simulations with identical seeds never share mutable state. The test suite exercises this with a 4-worker `ThreadPoolExecutor` firing six concurrent simulate requests, asserting all return `200`.

Cache eviction follows a simple bounded-FIFO policy: when `_PPO_CACHE` reaches 32 entries, the oldest key is popped. On a serverless instance with a short lifetime this cap is effectively unreachable in practice, but it defensively bounds memory on long-lived warm instances.

Sources: [api/index.py](/api/index.py#L49-L54), [api/index.py](/api/index.py#L209-L242), [tests/test_vercel_app.py](/tests/test_vercel_app.py#L271-L281)

## Security Hardening

The deployment layers four independent defenses. First, **input validation**: the Pydantic `pattern` on `ManualActionSpec.compound` rejects `<script>alert(1)</script>` with a 422, verified directly by a dedicated test. Second, **URL scheme enforcement**: `_resolve_space_url` validates the `CELLGEMMA_SPACE_URL` override by parsing it — only `https://` with a non-empty netloc survives; `javascript:`, `data:text/html`, plain `http://`, URLs containing whitespace, and relative paths all silently fall back to the default HF Space, preventing iframe injection through environment misconfiguration. Third, **DOM safety**: the UI template contains no `.innerHTML` assignments (asserted by tests), so simulation traces are rendered exclusively through safe DOM APIs. Fourth, the health payload derives `space_url` from this validated resolver rather than echoing the raw env var.

Sources: [api/index.py](/api/index.py#L57-L70), [api/index.py](/api/index.py#L271-L281), [tests/test_vercel_app.py](/tests/test_vercel_app.py#L306-L322), [tests/test_vercel_app.py](/tests/test_vercel_app.py#L325-L350)

## Deploying Your Own Instance

Replicating the deployment requires three assets in the repository root: the `api/` directory (entrypoint, template, weights), `vercel.json`, and `requirements.txt`. The workflow below runs entirely on Vercel's Python runtime — no Docker, no build step beyond dependency installation.

```mermaid
flowchart LR
    A["Clone repo"] --> B["Optionally rebuild weights:<br/>python examples/build_vercel_weights.py"]
    B --> C["vercel deploy<br/>(detects api/index.py via vercel.json)"]
    C --> D{"Env vars?"}
    D -->|"CELLGEMMA_SERVER_URL"| E["Live llama.cpp backend<br/>(set llamacpp_server running)"]
    D -->|"unset"| F["Mock backend (default)"]
    E --> G["Verify /api/health<br/>status: ok, backend: llamacpp"]
    F --> G2["Verify /api/health<br/>status: ok, backend: mock"]
    G --> H["POST /api/simulate<br/>assert task_solved"]
    G2 --> H
```

**Step 1 — Provision inference (optional).** To run live CellGemma rather than the mock surrogate, start a llama.cpp server hosting the GGUF quantization of your choice (setup detailed in [llama.cpp GGUF Inference](12-llama-cpp-gguf-inference)) and set `CELLGEMMA_SERVER_URL` (plus `CELLGEMMA_API_KEY` if authenticated) as a Vercel environment variable. Omit it and the deployment self-configures for the mock backend.

**Step 2 — Refresh weights (optional).** The bundled `.npz` files were generated with `build_vercel_weights.py`'s fixed cohort seeds; rerunning it retrains all four checkpoints deterministically and overwrites `api/weights/`. The `--output-dir` flag defaults to exactly that directory, and `--max-steps` controls the trained episode horizon (default 8).

**Step 3 — Deploy and verify.** After `vercel deploy`, hit `/api/health`: expect `"status": "ok"`, the package version `0.2.2`, and your backend name. A degraded status with a `detail` field means `CELLGEMMA_SERVER_URL` is set but the llama-server health check failed — the deployment is still functional on mock. Finally, smoke-test the full episode loop:

```bash
curl -X POST https://your-app.vercel.app/api/simulate \
  -H "Content-Type: application/json" \
  -d '{"task": "thyroid_gpnmb", "cell_line": "B-CPAP", "agent": "manual",
       "max_steps": 2, "seed": 42,
       "manual_action": {"compound": "NVP-BHG712", "dosage": 5.0,
                         "assay": "TARGETED_PANEL_50"}}'
```

Sources: [examples/build_vercel_weights.py](/examples/build_vercel_weights.py#L62-L75), [vercel.json](/vercel.json#L1-L9), [pyproject.toml](/pyproject.toml#L96-L97), [tests/test_vercel_app.py](/tests/test_vercel_app.py#L64-L121)

## Contract Testing Strategy

The deployment is guarded by `tests/test_vercel_app.py`, which treats the FastAPI app as a black box through `fastapi.testclient`. Five test functions cover five distinct contracts, including one that is unusual and important: a **minimal-environment test** that monkeypatches `builtins.__import__` to raise `ImportError` for `torch`, `transformers`, `anndata`, `pandas`, `pyarrow`, and `scipy`, then reloads `api/index.py` and confirms a simulate request still succeeds. This test enforces the serverless dependency discipline as an executable invariant rather than documentation.

| Test | Contract Verified |
| :--- | :--- |
| `test_vercel_editorial_ui_and_health` | Template < 40 KB; health payload schema; no `<iframe`/`<gradio-app` in lab panel; version badge pinned |
| `test_vercel_simulate_contract_ppo_random_and_manual` | Manual NVP-BHG712 protocol solves B-CPAP; blinded cohort returns valid schema; `max_steps > 10` → 422 |
| `test_minimal_environment_without_heavy_optional_packages` | API imports and serves without heavy ML stack |
| `test_vercel_health_degraded_llamacpp_reuse_and_auth` | Unreachable server → `degraded`; reachable → single cached client with Bearer header |
| `test_vercel_ppo_cache_key_thread_safety_pretrained_and_xss_guards` | Bundled weights bypass training; cache key includes `max_steps`; 6 concurrent sims pass; XSS compound → 422 |
| `test_vercel_space_url_validation_and_overrides` | HTTPS-only space URL enforcement with safe fallbacks |

Sources: [tests/test_vercel_app.py](/tests/test_vercel_app.py#L1-L61), [tests/test_vercel_app.py](/tests/test_vercel_app.py#L123-L154), [tests/test_vercel_app.py](/tests/test_vercel_app.py#L157-L211)

The live deployment renders this experience — the RL Virtual Lab panel with KPI strip, trajectory chart, and step-by-step assay traces, all driven by the `/api/simulate` contract described above:

![RL Virtual Lab showing a B-CPAP Marimastat trajectory](https://github.com/Sandeep-Hipparagi/cellgym/blob/main/docs/assets/rl-virtual-lab-bcpap.png?raw=true)

## Next Steps

Continue the Deep Dive along these adjacent pages:

- For the environment the API instantiates per request — the 5-layer POMDP beneath `BioLabEnv` — read [BioLabEnv POMDP Design](14-biolabenv-pomdp-design).
- For the PPO agent whose weights are bundled into `api/weights/`, see [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent) and the surrounding [Training & Evaluation Harness](19-training-and-evaluation-harness).
- For how `load_config` assembles the task/noise/budget YAML that `_build_env` consumes, see [Configuration System](22-configuration-system).
- To understand what the mock backend's "stochastic Perturb-seq priors" actually compute, read [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend).