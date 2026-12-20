

This page covers CellGym's browser-based front door: a hosted two-tab **web lab** you can use with zero installation, and the small **REST API** that powers it. By the end you will know what each tab does, how a simulation request travels from a button click to a JSON response, and how to run the whole lab on your own machine. Deep internals (environment layers, PPO training, deployment pipelines) are deliberately out of scope here — each gets its own page in the catalog.

## One Deployment, Two Ways to Explore

The project ships one live deployment that hosts both experiences: the [RL Virtual Lab on Vercel](https://cellgym-gamma.vercel.app) and the [Live CellGemma Studio on Hugging Face Spaces](https://huggingface.co/spaces/Sandeep4235/cellgym). Both are driven by a single FastAPI application defined in `api/index.py`, so the UI you see in the browser and the API you can call from code are the same system.

| | Tab 1: RL Virtual Lab | Tab 2: Live CellGemma Studio |
| :--- | :--- | :--- |
| **What it runs** | Full multi-step RL episodes (agent + environment) | Single-cell perturbation predictions on real `cellgemma-e4b` weights |
| **Where compute happens** | The FastAPI serverless function | Hugging Face ZeroGPU (~10–15 s per run) |
| **Interaction model** | Configure cohort, policy, seed → run → inspect trace | Pick a cell + drug/CRISPRi → see top 45 UP / 45 DOWN genes |
| **Loading behavior** | Immediate | Iframe mounted only on first tab click (lazy) |

Sources: [README.md](README.md#L7-L7), [index.html](api/templates/index.html#L112-L119), [index.py](api/index.py#L1-L1)

![RL Virtual Lab — B-CPAP rollout solved in 3 steps](https://github.com/Sandeep-Hipparagi/cellgym/blob/main/docs/assets/rl-virtual-lab-bcpap.png?raw=true)

Sources: [README.md](README.md#L10-L14)

## Tab 1 — RL Virtual Lab: Configure, Run, Inspect

The left **Experiment Config** panel is where every episode starts. You choose a **cell line cohort** (`random_blinded`, `B-CPAP`, `IHH-4`, or `TPC-1`), a **policy** (`ppo`, `random`, or `manual`), plus a seed and a step budget. Choosing `manual` reveals a compact protocol builder: pick a compound (including a special `DECLARE_RESISTANT` move), a dosage in µM, and an assay readout — and when "declare resistant" is selected, the dosage and assay controls disable themselves because that action needs neither.

Sources: [index.html](api/templates/index.html#L123-L137), [index.html](api/templates/index.html#L329-L338)

After clicking **Run Virtual Lab Rollout**, the workspace renders three synchronized views of the same episode: a dark **KPI strip** with the five headline numbers (GPNMB fold-change, CAR-T killing, viability, budget saved, and an outcome pill), an **SVG trajectory chart** plotting GPNMB and CAR-T killing across steps with a dashed 0.60 success threshold, and a **step-by-step wet-lab trace table** with a "Copy JSON" button for exporting the raw episode.

Sources: [index.html](api/templates/index.html#L139-L153), [index.html](api/templates/index.html#L364-L392)

Below the workspace sits a reference panel for the **CellGemma E4B GGUF** release — the quantized weights this project serves for local inference. It summarizes the model (8B total / 4.5B active parameters, 20,256 preserved gene tokens), lists downloadable artifacts with sizing guidance, and includes a copyable `llama-server` CLI command plus the environment variable that connects CellGym to it.

| Artifact | Size | Precision | Guidance |
| :--- | :--- | :--- | :--- |
| `cellgemma-e4b-Q8_0.gguf` | 8.6 GB | 8-bit | Default choice — indistinguishable from BF16 within run noise |
| `cellgemma-e4b-Q6_K.gguf` | 6.8 GB | 6-bit | For tight VRAM; same measured quality as Q8_0 |
| `cellgemma-e4b-BF16.gguf` | 15.5 GB | 16-bit | Unquantized reference for custom re-quantization |

Sources: [index.html](api/templates/index.html#L157-L215), [index.html](api/templates/index.html#L197-L203)

## Tab 2 — Live CellGemma Studio: Real Model, Zero Setup

The Studio tab embeds a live Hugging Face ZeroGPU Space running actual `google/cellgemma-e4b` inference — no GPU of your own required. The iframe is **lazily mounted**: nothing loads until you first click the tab, which keeps the main lab page instant. While connecting, an overlay shows a spinner, and if the Space is slow to respond (cold starts are common on free GPU queues), after 12 seconds the status message changes and highlights an "Open Fullscreen" escape hatch.

Sources: [index.html](api/templates/index.html#L248-L263), [index.html](api/templates/index.html#L274-L313)

Security is handled on both sides of the embed. The browser validates the Space URL is a proper `https://` address before mounting (`safeHttpsUrl`), and the server independently rejects any non-HTTPS override of the `CELLGEMMA_SPACE_URL` variable, falling back to the official URL. This matters because the Studio content is rendered inside your page's frame.

Sources: [index.html](api/templates/index.html#L269-L271), [index.py](api/index.py#L271-L281)

![Live CellGemma Studio — A549 + Panobinostat radial shift plot](https://github.com/Sandeep-Hipparagi/cellgym/blob/main/docs/assets/cellgemma-studio-panobinostat.png?raw=true)

Sources: [README.md](README.md#L186-L190)

![Studio CRISPR knockdown mode on K562 targeting TP53](https://github.com/Sandeep-Hipparagi/cellgym/blob/main/docs/assets/cellgemma-studio-crispr-tp53.png?raw=true)

Sources: [README.md](README.md#L192-L196)

## Architecture at a Glance

The diagram below shows the moving parts. Two prerequisites for reading it: **FastAPI** is the Python web framework serving this app (one process, a few route handlers), and a **backend** is CellGym's pluggable adapter that answers "what happens to gene expression after this perturbation?" — the lab defaults to a fast CPU surrogate (`MockCellGemmaBackend`) and can optionally talk to a remote llama.cpp server. Everything the UI needs is generated and served by that one Python file; the frontend itself is vanilla HTML/CSS/JS with zero external libraries, kept under 40 KB.

```mermaid
flowchart TB
    subgraph UI["api/templates/index.html - single-page app, no JS dependencies"]
        T1["Tab 1 - RL Virtual Lab"]
        T2["Tab 2 - Live CellGemma Studio"]
    end
    subgraph API["FastAPI - api/index.py"]
        H["GET /api/health"]
        S["POST /api/simulate"]
        P["Policy loader - npz weights, random, or manual spec"]
    end
    ENV["BioLabEnv - one fresh environment per request"]
    MOCK["MockCellGemmaBackend - CPU surrogate, default"]
    LLAMA["LlamaCppCellGemmaBackend - optional via env var"]
    SPACE["HF ZeroGPU Space - real cellgemma-e4b"]

    T1 -->|"health poll every 30 s"| H
    T1 -->|"POST /api/simulate"| S
    S --> P --> ENV
    ENV --> MOCK
    ENV -.->|"only if CELLGEMMA_SERVER_URL is set"| LLAMA
    T2 -.->|"iframe mounted on first click"| SPACE
    H -->|"space_url"| T2
```

Sources: [index.py](api/index.py#L44-L47), [index.py](api/index.py#L130-L143), [index.py](api/index.py#L264-L268), [test_vercel_app.py](tests/test_vercel_app.py#L18-L20)

## Anatomy of a Simulation Request

When you press **Run**, the browser sends one `POST /api/simulate` request and receives one complete episode back. The sequence below traces that lifecycle. Pydantic (the validation layer built into FastAPI) checks every field's type and range first; invalid input never reaches the simulation and is rejected with HTTP 422.

```mermaid
sequenceDiagram
    autonumber
    participant B as Browser
    participant F as FastAPI handler
    participant E as BioLabEnv
    participant A as Agent policy

    B->>F: POST /api/simulate (JSON config)
    F->>F: Pydantic validation, backend selection
    F->>E: build env, reset(seed, cell_line)
    F->>A: load .npz weights / random / manual protocol
    loop step 1 to max_steps (max 10)
        A->>E: choose compound + dose + assay
        E-->>F: observation, reward, metrics
    end
    F-->>B: SimulateResponse (outcome, KPIs, per-step trace)
```

Sources: [index.py](api/index.py#L300-L331), [index.py](api/index.py#L334-L390), [index.py](api/index.py#L392-L420)

A subtle but important design choice: the environment is **rebuilt per request** with your chosen task, cohort, step limit, and backend, then reset with your seed — so every simulation is reproducible and requests cannot contaminate each other's state. For `thyroid_gpnmb` the requested cohort is passed into `reset()`; in `random_blinded` mode the true cell line is sampled secretly and only revealed in the response's `true_cell_line` field after the episode ends, which is exactly what forces an agent to spend budget on assays to identify its target.

> [!TIP]
> In `random_blinded` mode, `true_cell_line` exists only in the API response — it is never part of the observation the agent sees. The step trace table in the UI and the "Outcome" KPI are therefore your post-hoc verification tools, not information the policy had access to during the episode.

Sources: [index.py](api/index.py#L146-L163), [index.py](api/index.py#L310-L311), [index.py](api/index.py#L410-L411)

## API Reference

The server exposes three endpoints. The UI and any script or notebook can hit the same two API routes.

| Endpoint | Method | Purpose |
| :--- | :--- | :--- |
| `/` | GET | Serves the cached single-page web lab UI |
| `/api/health` | GET | Reports status (`ok`/`degraded`), version, active backend, Studio URL, supported tasks |
| `/api/simulate` | POST | Runs one full episode and returns the complete trace |

Sources: [index.py](api/index.py#L264-L268), [index.py](api/index.py#L284-L297), [index.py](api/index.py#L300-L301)

**Request body for `/api/simulate`:**

| Field | Type | Default | Constraints | Meaning |
| :--- | :--- | :--- | :--- | :--- |
| `task` | enum | `thyroid_gpnmb` | one of 3 tasks | Which experiment to run |
| `cell_line` | enum | `random_blinded` | 4 cohorts | Population to work on; blinded mode hides identity |
| `agent` | enum | `ppo` | `ppo`, `random`, `manual` | Who chooses actions |
| `seed` | int | `42` | 0–99999 | Reproducibility |
| `max_steps` | int | `6` | 1–10 | Episode length cap |
| `manual_action` | object\|null | `null` | see below | Required only when `agent: "manual"` |

Sources: [index.py](api/index.py#L73-L79)

**`manual_action` fields:** `compound` (non-empty string ≤128 chars, symbol-safe regex, default `NVP-BHG712`; also accepts `DECLARE_RESISTANT`), `dosage` (float, 0–100 µM, default 1.0), and `assay` (one of `VIABILITY_ONLY`, `TARGETED_PANEL_50`, `BULK_RNA_SEQ`, `FULL_SCRNA_SEQ`, default `TARGETED_PANEL_50`). Note that `max_steps: 25` is rejected with HTTP 422 — the range constraints are enforced, not decorative.

Sources: [index.py](api/index.py#L57-L70), [test_vercel_app.py](tests/test_vercel_app.py#L116-L120)

**Response fields (`SimulateResponse`):** `version`, `backend`, `cohort_requested`, `true_cell_line`, `task_solved`, `outcome_label`, `total_return`, plus final values `final_gpnmb_fc`, `final_car_t_killing`, `final_viability`, `budget_saved_pct`, and a `steps` array where each entry is a `StepTrace` (step number, action, formatted dosage, assay, GPNMB FC, CAR-T killing, viability, epistemic uncertainty, reward). The `outcome_label` collapses the episode verdict into one of five strings:

| Outcome label | Meaning |
| :--- | :--- |
| `SOLVED` / `UNSOLVED` | Sensitization goal reached (or not) |
| `RESISTANCE DECLARED` | Agent declared resistance and was correct |
| `FALSE RESISTANCE` | Agent declared resistance but the line was actually sensitizable |
| `PROTOCOL VIOLATION` | Action-space rules were broken |

Sources: [index.py](api/index.py#L82-L106), [index.py](api/index.py#L256-L261)

You can drive the API without the UI. The request below is the exact scenario the test suite uses to confirm a manual protocol solves B-CPAP sensitization — the response should report `task_solved: true`, `outcome_label: "SOLVED"`, `final_gpnmb_fc >= 2.0`, and `final_car_t_killing >= 0.60`.

```bash
curl -X POST http://127.0.0.1:8000/api/simulate \
  -H "Content-Type: application/json" \
  -d '{"task": "thyroid_gpnmb", "cell_line": "B-CPAP", "agent": "manual",
       "seed": 42, "max_steps": 2,
       "manual_action": {"compound": "NVP-BHG712", "dosage": 5.0,
                         "assay": "TARGETED_PANEL_50"}}'
```

Sources: [test_vercel_app.py](tests/test_vercel_app.py#L64-L93)

## Run the Lab on Your Machine

Four steps take you from a fresh clone to a running local lab — the same app the live deployment uses, so local behavior mirrors production.

```mermaid
flowchart LR
    S1["1<br/>Install cellgym"] --> S2["2<br/>Start uvicorn server"]
    S2 --> S3["3<br/>Open localhost:8000"]
    S3 --> S4["4<br/>Run via UI or curl the API"]
```

```bash
# 1. Install (includes FastAPI, httpx, and the dev/test extras)
uv venv --python 3.12
uv pip install -e ".[dev,gguf]"

# 2. Launch — uvicorn serves the `app` object exported by api/index.py
uvicorn api.index:app --reload

# 3. Browse to http://127.0.0.1:8000  (or call /api/simulate with curl as shown above)
```

Sources: [README.md](README.md#L131-L140), [test_vercel_app.py](tests/test_vercel_app.py#L14-L14)

Four environment variables tune server behavior without touching code. All are optional; with none set, you get the mock backend, the official Studio URL, and the repo-bundled weights.

| Variable | Effect when set |
| :--- | :--- |
| `CELLGEMMA_SERVER_URL` | Point at a remote llama.cpp server; enables the real-model backend (with mock fallback if unreachable) |
| `CELLGEMMA_API_KEY` | Sent as a Bearer token to that server |
| `CELLGEMMA_SPACE_URL` | Overrides the embedded Studio URL; must be `https://` or it is ignored |
| `CELLGEMMA_PPO_WEIGHTS_DIR` | Custom directory for PPO `.npz` weights; set to `none` to disable pre-trained loading |

Sources: [index.py](api/index.py#L130-L143), [index.py](api/index.py#L271-L281), [index.py](api/index.py#L177-L192)

One production note relevant even locally: the app is built as a **serverless function** — `vercel.json` caps execution at 60 seconds and excludes tests, docs, and examples from the deployment bundle to keep it small.

Sources: [vercel.json](vercel.json#L1-L9)

## Policy Serving: Weights, Caches, and Fallbacks

When you select the `ppo` policy, the server does not train in your browser's waiting time if it can avoid it. It first looks for a **pre-trained checkpoint** matching your task and cohort — the repository ships four compact `.npz` files under `api/weights/` (one per cohort plus a blinded variant), each produced by `examples/build_vercel_weights.py` training a small PPO agent (~32-unit hidden layers) for a fixed episode count.

Sources: [build_vercel_weights.py](examples/build_vercel_weights.py#L12-L59), [index.py](api/index.py#L177-L192)

Checkpoint lookup follows a strict order: the `CELLGEMMA_PPO_WEIGHTS_DIR` override if set, otherwise `api/weights/`, trying `{task}_{cell_line}.npz` before the generic `{task}.npz`. A loaded checkpoint becomes a **cached template agent**, and each request gets a lightweight fork seeded for reproducibility rather than a fresh deserialization — a small but deliberate performance design.

Sources: [index.py](api/index.py#L177-L192), [index.py](api/index.py#L209-L215)

If no checkpoint exists for the requested configuration (say, a different `max_steps`), the server **trains a small agent on the fly** (16 episodes), caches the resulting weights in an LRU cache capped at 32 entries, and serves from memory thereafter. Because serverless functions charge by wall-clock time, this fallback path deliberately trains against the mock backend even when a live llama.cpp server is configured — the surrogate priors are cheap, and waiting on a remote model inside a 60-second function is not.

> [!TIP]
> The on-demand training path uses `MockCellGemmaBackend` even when `CELLGEMMA_SERVER_URL` points at a healthy llama.cpp server. This is a latency guard for serverless timeouts, not an oversight — it means the *policy* is always trained on surrogate priors, while only the *evaluation rollout* touches the live model.

Sources: [index.py](api/index.py#L217-L242)

Resilience is visible in the UI too. The header dot polls `/api/health` every 30 seconds and turns green (`ok`) or amber (`degraded`); a "degraded" badge appears when `CELLGEMMA_SERVER_URL` is configured but unreachable, in which case the server transparently falls back to the mock backend and reports the reason in the health payload. A module-level lock ensures the llama.cpp client is constructed once per URL/key pair and reused across requests.

Sources: [index.py](api/index.py#L284-L297), [index.py](api/index.py#L109-L127), [index.html](api/templates/index.html#L339-L357), [test_vercel_app.py](tests/test_vercel_app.py#L157-L183)

## Inside the api/ Directory

Everything described on this page lives in one small, self-contained folder — a good first read if you are learning how a production ML demo is wired.

```text
api/
├── index.py            # FastAPI app: /, /api/health, /api/simulate + policy serving
├── templates/
│   └── index.html      # Two-tab UI: RL Virtual Lab + lazy CellGemma Studio (<40 KB, no JS deps)
└── weights/            # Pre-trained PPO checkpoints (.npz), one per thyroid cohort
    ├── thyroid_gpnmb_B-CPAP.npz
    ├── thyroid_gpnmb_IHH-4.npz
    ├── thyroid_gpnmb_TPC-1.npz
    └── thyroid_gpnmb_random_blinded.npz
```

Sources: [index.py](api/index.py#L37-L42), [index.html](api/templates/index.html#L1-L1)

Two tests codify this design: the UI template must stay under 40 KB, and the whole app must import and simulate correctly **even when heavy optional packages** (torch, transformers, anndata, pandas, pyarrow, scipy) are absent. That second guarantee is what makes the deployment lightweight enough for a serverless platform — the web lab runs on the pure-NumPy core of CellGym, not on GPU libraries.

Sources: [test_vercel_app.py](tests/test_vercel_app.py#L18-L20), [test_vercel_app.py](tests/test_vercel_app.py#L123-L154)

## Where to Go Next

A natural reading order from here: [Architecture Overview](4-architecture-overview) to see how the API layer connects to the five-layer biological engine; [Thyroid GPNMB Benchmark](16-thyroid-gpnmb-benchmark) to understand the cohorts, compounds, and outcome labels you just saw in the UI; [NumPy PPO Baseline Agent](18-numpy-ppo-baseline-agent) for what the `ppo` policy is actually computing; and [FastAPI & Vercel Deployment](21-fastapi-and-vercel-deployment) for the production deployment details this page only sketched. If you have not yet run the pure-Python path, [Quick Start](2-quick-start) and [Backend Abstraction & Mock Backend](10-backend-abstraction-and-mock-backend) cover the offline equivalents of what this web lab does online.
