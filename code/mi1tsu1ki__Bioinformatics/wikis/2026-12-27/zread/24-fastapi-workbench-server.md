

This page dissects `app/server.py` — the HTTP façade that turns the `scbridge_fm` inference engine into an interactive workbench. It covers how the 255-line module bootstraps the engine at import time, dispatches heavy compute off the event loop, serves the zero-CDN frontend, and how the platform launchers pin the runtime environment. The wire-level request/response schemas live in [REST API Contract](26-rest-api-contract), canvas rendering details in [Zero-CDN Canvas Visualization](25-zero-cdn-canvas-visualization), and the interactive feature tour in [Web Workbench Tour](3-web-workbench-tour).

## Position in the Serving Architecture

The server follows a **single-file façade** pattern: one module owns all routing, while all domain logic is delegated to a `ScBridgePipeline` instance imported from the package. The frontend is not bundled — it is served verbatim from `app/static` — so the server acts as both an API host and a static origin. Understanding the diagram below requires knowing three actors: the browser (plain HTML/JS from `app/static`), the FastAPI application (`app/server.py`), and the pipeline engine (`ScBridgePipeline` from `src/scbridge_fm/pipeline.py`), which itself wraps hardware detection, checkpoint loading, and the optional Ollama client.

```mermaid
flowchart TB
    subgraph Browser["Browser — app/static"]
        UI["index.html + app.js (zero-CDN)"]
    end
    subgraph Server["app/server.py — FastAPI Application"]
        IDX["GET / — index.html (no-store)"]
        STATIC["/static mount"]
        API["/api/status · /api/summary<br/>/api/annotate · /api/attribute<br/>/api/perturb · /api/gptcelltype"]
        FIG["GET /figures/{name}"]
    end
    subgraph Engine["ScBridgePipeline — src/scbridge_fm/pipeline.py"]
        CACHE["_models cache<br/>dataset:tier → (model, meta)"]
        INFER["annotate_h5ad / attribute_cell_type<br/>perturb_genes / name_genes_gptcelltype"]
    end
    subgraph Runtime["Runtime Substrate"]
        HW["HardwareProfile — cuda / mps / cpu"]
        CKPT["checkpoints/*.pt"]
        OLLAMA["Ollama (optional)"]
    end
    UI --> IDX & STATIC & API & FIG
    API --> INFER
    INFER --> CACHE --> CKPT
    INFER --> HW
    INFER --> OLLAMA
```

This layering keeps the server module free of torch imports beyond what `ScBridgePipeline` encapsulates: the endpoint handlers marshal Pydantic models and form fields, then translate pipeline exceptions into HTTP status codes. The full delegation matrix appears later in this page.

Sources: [server.py](app/server.py#L1-L31), [pipeline.py](src/scbridge_fm/pipeline.py#L49-L56)

## Import-Time Bootstrap: One Engine per Process

The module performs three side effects at import time, before any request arrives. First, it registers standard MIME types for `.js` and `.css` — a defensive fix so Windows registry overrides cannot corrupt static file responses ([server.py](app/server.py#L22-L24)). Second, `configure_local_caches()` resolves the project root (honoring `SCBRIDGE_ROOT` if set) and redirects Torch, HuggingFace, Matplotlib, and Numba caches into the workspace-local `.cache` directory ([paths.py](src/scbridge_fm/paths.py#L23-L28), [paths.py](src/scbridge_fm/paths.py#L64-L72)). Third — and most consequential — a module-level `pipeline = ScBridgePipeline()` singleton is constructed, which runs hardware detection immediately ([server.py](app/server.py#L30-L31), [pipeline.py](src/scbridge_fm/pipeline.py#L52-L56)).

> [!TIP]
> The singleton's `_models` dict caches loaded checkpoints keyed by `dataset:tier` ([pipeline.py](src/scbridge_fm/pipeline.py#L87-L101)). The first request touching an atlas pays the checkpoint-load cost; every subsequent request reuses the in-process model. Restarting uvicorn is the only way to evict — there is no TTL or invalidation, which is precisely correct for a single-user workbench.

The HTTP application itself is created with a Chinese-language title/description pair (surfaced in the auto-generated `/docs` schema), version `0.1.0`, and a permissive CORS configuration allowing all origins, methods, and headers ([server.py](app/server.py#L45-L57)). Given the localhost-only bind address enforced by the launchers, this CORS posture trades hardening for frictionless local development. A 100 MB `MAX_UPLOAD_BYTES` guard is defined alongside the static mount, which serves `app/static` under the `/static` prefix after ensuring the directory exists ([server.py](app/server.py#L59-L63)).

Sources: [server.py](app/server.py#L22-L63), [paths.py](src/scbridge_fm/paths.py#L64-L72)

## Lifespan and Browser Handoff

The server uses FastAPI's `lifespan` context manager for startup behavior rather than module-level side effects. When `SCBRIDGE_OPEN_BROWSER=1` is set, it schedules a `threading.Timer` that opens `http://127.0.0.1:{PORT}` after a 1.5-second delay — the delay gives uvicorn time to finish binding the socket before the browser navigates to it ([server.py](app/server.py#L36-L42)). Both launchers set this flag unconditionally, so the double-click launch flow always lands the user directly in the workbench. Note that the timer runs in a daemon-style auxiliary thread and is never cancelled; this is harmless because the lifespan yield occurs immediately afterward and the timer fires only once.

Sources: [server.py](app/server.py#L36-L42), [start_web.sh](start_web.sh#L15-L16), [start_web.bat](start_web.bat#L14-L15)

## Request Dispatch: Keeping the Event Loop Free

The most architecturally important detail is the concurrency model. The `/api/annotate` handler is the only `async def` endpoint — it must be async because it streams the uploaded file via `await file.read()` — and it explicitly offloads the CPU/GPU-bound `pipeline.annotate_h5ad` call using Starlette's `run_in_threadpool` ([server.py](app/server.py#L160-L209)). The remaining POST endpoints (`/api/attribute`, `/api/perturb`, `/api/gptcelltype`) are plain synchronous `def` functions, which FastAPI automatically executes in the same threadpool. Net effect: **no inference workload ever blocks the event loop**, so status polling and static asset serving remain responsive while UMAP or knockout jobs run.

```mermaid
sequenceDiagram
    participant B as Browser
    participant L as Event Loop (uvicorn)
    participant T as Thread Pool
    participant P as ScBridgePipeline
    B->>L: POST /api/annotate (multipart .h5ad)
    L->>L: extension check + size guard
    L->>L: write bytes to temp file in .cache
    L->>T: run_in_threadpool(annotate_h5ad, tmp)
    Note over L: event loop stays responsive
    T->>P: subsample → align vocab → batched AMP inference
    P->>P: UMAP (PCA fallback) + novelty scoring
    P-->>T: points payload + counts
    T-->>L: dict (temp file unlinked in finally)
    L-->>B: 200 JSON
```

Inside the threaded call, `annotate_h5ad` subsamples to `max_cells` via evenly-spaced indices, aligns the expression matrix to the checkpoint's gene vocabulary, then runs batched forward passes under the hardware-appropriate AMP context, stacking embeddings, softmax probabilities, and cosine similarities ([pipeline.py](src/scbridge_fm/pipeline.py#L117-L147)). A 2D projection is computed with UMAP when the `umap` package is available and ≥20 cells exist, degrading gracefully to PCA otherwise ([pipeline.py](src/scbridge_fm/pipeline.py#L149-L161)). The returned `points` payload carries rounded coordinates, predicted/true labels, batch IDs, confidence, and novelty per cell — the raw material the frontend canvas consumes.

Sources: [server.py](app/server.py#L160-L209), [pipeline.py](src/scbridge_fm/pipeline.py#L103-L199)

## Endpoint-to-Engine Delegation Map

Each endpoint is a thin translator between HTTP types and pipeline signatures. The table below maps every route to its engine call and the server-side logic layered on top:

| Endpoint | Method | Handler | Engine Call | Server-Side Logic |
|---|---|---|---|---|
| `/` | GET | sync | — | Reads `index.html`, returns with `Cache-Control: no-store`; HTML fallback if file missing |
| `/api/status` | GET | sync | `pipeline.system_status()` | Joins checkpoint presence per demo dataset with `BENCHMARK_METADATA` to build the `datasets` inventory |
| `/api/summary` | GET | sync | — (file reads) | Loads `experiment_summary.json` and globs `outputs/figures/*.png` into URL list |
| `/figures/{filename}` | GET | sync | — (file serving) | Sanitizes with `Path(filename).name` to block path traversal; 404 if absent |
| `/api/annotate` | POST | **async** | `pipeline.annotate_h5ad` | Extension + size guards, temp-file lifecycle, demo result memoization |
| `/api/attribute` | POST | sync | `pipeline.attribute_cell_type` | Pydantic validation via `AttributeRequest` |
| `/api/perturb` | POST | sync | `pipeline.perturb_genes` | Pydantic validation via `PerturbRequest` (incl. `use_llm`, `ollama_model`) |
| `/api/gptcelltype` | POST | sync | `pipeline.name_genes_gptcelltype` | Strips/uppercases gene symbols; rejects empty lists |

Sources: [server.py](app/server.py#L103-L157), [server.py](app/server.py#L160-L255)

Three delegation details deserve emphasis. `/api/status` composes the hardware profile, available checkpoints, Ollama availability, and filtered model list from `system_status()`, then injects a per-dataset demo/checkpoint availability matrix for the three supported atlases (`hpancreas`, `myeloid`, `ms`) ([server.py](app/server.py#L114-L134), [pipeline.py](src/scbridge_fm/pipeline.py#L338-L348)). `/api/attribute` and `/api/perturb` resolve a demo slice first, then let the engine compute Integrated Gradients blended with attention at a 0.75/0.25 ratio plus canonical-marker validation, or in-silico knockout with a reference UMAP vector field and optional LLM reasoning ([pipeline.py](src/scbridge_fm/pipeline.py#L201-L258), [pipeline.py](src/scbridge_fm/pipeline.py#L260-L328)). `/api/gptcelltype` performs input normalization in the server before delegating, ensuring the engine never sees whitespace-only genes ([server.py](app/server.py#L244-L255), [pipeline.py](src/scbridge_fm/pipeline.py#L330-L336)).

Sources: [server.py](app/server.py#L114-L255), [pipeline.py](src/scbridge_fm/pipeline.py#L201-L348)

## Demo Data Resolution and Memoization

The server resolves demo datasets through a two-stage fallback chain. `_resolve_demo_h5ad` first looks for `data/demo/{dataset}_demo.h5ad`, then consults a hardcoded fallback map pointing at the raw-data test slices used during development (`hpancreas/demo_test.h5ad`, `myeloid/query_adata.h5ad`, `ms/filtered_ms_adata.h5ad`), raising a 404 with a descriptive message if neither exists ([server.py](app/server.py#L88-L100)). This design lets the packaged demo slices serve end users while keeping raw-data paths working for the maintainer's machine.

> [!TIP]
> Demo annotation results are memoized in `_demo_annotate_cache`, a dict keyed by the tuple `(dataset, tier, max_cells)` ([server.py](app/server.py#L33), [server.py](app/server.py#L191-L204)). Because demo slices are immutable, identical repeat requests return instantly without touching the GPU. Uploaded `.h5ad` files deliberately bypass this cache — every upload re-runs inference on fresh bytes written to a temp file under `.cache`, which is unlinked in a `finally` block regardless of success.

Sources: [server.py](app/server.py#L88-L100), [server.py](app/server.py#L191-L209)

## Upload Guards and Error Translation

The annotate endpoint enforces a three-layer safety contract on uploads, and all handlers funnel unexpected pipeline exceptions into structured HTTP errors. The complete guard matrix:

| Condition | Status | Mechanism |
|---|---|---|
| Upload without `.h5ad` extension | 400 | Extension check on `file.filename` ([server.py](app/server.py#L170-L171)) |
| Upload exceeding 100 MB | 413 | Byte-count check against `MAX_UPLOAD_BYTES` ([server.py](app/server.py#L173-L174)) |
| Unknown demo dataset | 404 | `_resolve_demo_h5ad` fallback exhaustion ([server.py](app/server.py#L100)) |
| Unknown cell type in attribute/perturb | 400 | Engine raises `ValueError`, translated in handler ([server.py](app/server.py#L223-L224)) |
| Empty gene list in gptcelltype | 400 | Post-normalization length check ([server.py](app/server.py#L247-L249)) |
| Any other pipeline failure | 400/500 | Catch-all `except Exception` → `HTTPException` with the original message ([server.py](app/server.py#L208-L209), [server.py](app/server.py#L253-L254)) |

The size guard is a module-level constant rather than inline logic, which is exactly what makes it monkeypatchable in tests — the test suite exploits this to verify the 413 path without generating a real 100 MB payload ([tests/test_api.py](tests/test_api.py#L74-L93)). Note the deliberate asymmetry in error codes: user-input problems surface as 400/404/413 with Chinese-language details, while internal engine faults surface as 500 (gptcelltype) or 400 (attribute/perturb) with the raw exception string — the latter is a pragmatic choice that leaks stack messages to a localhost-only audience in exchange for debuggability.

Sources: [server.py](app/server.py#L160-L255), [tests/test_api.py](tests/test_api.py#L74-L93)

## Launch Scripts: The Environment Contract

Both `start_web.sh` and `start_web.bat` implement the same contract: anchor the project root, redirect all framework caches into workspace `.cache`, neutralize proxy variables that would hijack `127.0.0.1` traffic to local API and Ollama services, then exec `python -m uvicorn app.server:app --host 127.0.0.1` on `$PORT` (default 8000) ([start_web.sh](start_web.sh#L1-L31), [start_web.bat](start_web.bat#L1-L27)). The environment variables they pin form an implicit contract with `configure_local_caches()`, which uses `os.environ.setdefault` — launcher values win, but the server remains self-sufficient if started without them.

| Variable | Launcher Value | Effect |
|---|---|---|
| `SCBRIDGE_ROOT` | Repository directory | Anchors `get_project_root()` resolution ([paths.py](src/scbridge_fm/paths.py#L23-L24)) |
| `TORCH_HOME` | `.cache/torch` | Torch Hub weights stay in workspace |
| `HF_HOME` | `.cache/hf` | HuggingFace cache isolation |
| `MPLCONFIGDIR` | `.cache/matplotlib` | Matplotlib config isolation |
| `NUMBA_CACHE_DIR` | `.cache/numba` | JIT compilation cache isolation |
| `PORT` | `8000` (overridable) | uvicorn bind port; also read by lifespan for the browser URL |
| `SCBRIDGE_OPEN_BROWSER` | `1` | Enables the 1.5 s delayed browser open |
| Proxy vars | Unset (sh) / cleared + `NO_PROXY` (bat) | Prevents local proxy tools from intercepting localhost API/Ollama calls |

The two scripts differ mainly in Python resolution strictness. The POSIX script falls back from `.venv/bin/python` to a system `python3`, while the Windows script requires `.venv\Scripts\python.exe` and pauses with an error if absent ([start_web.sh](start_web.sh#L18-L25), [start_web.bat](start_web.bat#L17-L21)). Both bind exclusively to `127.0.0.1` — the server is never network-exposed, which is what justifies the permissive CORS and error-message transparency noted earlier.

Sources: [start_web.sh](start_web.sh#L1-L31), [start_web.bat](start_web.bat#L1-L27), [paths.py](src/scbridge_fm/paths.py#L64-L72)

## Guardrail Tests

`tests/test_api.py` exercises the server through FastAPI's `TestClient` without spawning uvicorn, covering both happy paths and the guard matrix above. The suite doubles as executable documentation of server behavior:

| Test | What It Pins Down |
|---|---|
| `test_index_and_status_endpoints` | `/` returns 200 with `no-store` header; status reports hardware device in `{cuda, mps, cpu}`, tier in `{light, base, large}`, exactly 3 datasets ([tests/test_api.py](tests/test_api.py#L16-L29)) |
| `test_summary_and_figures_endpoint` | ≥7 figure URLs exposed; missing figure yields a safe 404 ([tests/test_api.py](tests/test_api.py#L32-L43)) |
| `test_gptcelltype_offline_kb_across_tissues` | Offline knowledge base resolves pancreas/immune/CNS/lung marker sets with `latency_sec == 0.0` and `mode == "offline_kb"` ([tests/test_api.py](tests/test_api.py#L45-L66)) |
| `test_gptcelltype_rejects_empty_genes` | Whitespace-only input → 400 ([tests/test_api.py](tests/test_api.py#L69-L71)) |
| `test_annotate_upload_validation_and_size_guard` | Non-h5ad → 400; monkeypatched tiny limit → 413 ([tests/test_api.py](tests/test_api.py#L74-L93)) |
| `test_attribute_and_perturb_across_atlases` | Skips gracefully without checkpoints; otherwise validates marker hit counts, nonzero latent shift, and 400 on unknown cell types ([tests/test_api.py](tests/test_api.py#L96-L124)) |

The conditional skip in the atlas test encodes a deliberate deployment property: the server boots and serves status/summary/gptcelltype functionality **even with zero checkpoints installed**, degrading only the model-dependent endpoints. This makes the workbench usable immediately after clone, before `scripts/download_weights.py` runs — the overall test strategy is analyzed further in [Testing Strategy](30-testing-strategy).

Sources: [tests/test_api.py](tests/test_api.py#L1-L156), [tests/test_api.py](tests/test_api.py#L96-L101)

## Where to Go Next

Having understood the server mechanics, continue the serving-layer deep dive in this order: [Zero-CDN Canvas Visualization](25-zero-cdn-canvas-visualization) explains how `app.js` renders the `points` payloads this server emits; [REST API Contract](26-rest-api-contract) documents the complete wire schema of every endpoint described above; and [Ollama GPTCelltype Integration](22-ollama-gptcelltype-integration) details the `use_llm` code path that `/api/perturb` and `/api/gptcelltype` delegate into. To reproduce the artifacts the server serves from `outputs/`, see [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline).