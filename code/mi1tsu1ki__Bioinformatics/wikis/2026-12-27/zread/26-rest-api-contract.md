

This page is the machine-to-machine reference for the scBridge-FM Web Workbench backend: every HTTP endpoint exposed by `app/server.py`, its request encoding, response payload schema, and error semantics. The contract is designed around a single FastAPI process that owns one `ScBridgePipeline` instance, with three discovery endpoints (`GET`), four analysis endpoints (`POST`), and a static-figure route. All payloads are plain JSON except `/api/annotate`, which uses `multipart/form-data` to support `.h5ad` uploads. Intermediate developers can use this page to build third-party clients, script the workbench headlessly, or extend the backend without breaking the frontend in `app/static/app.js`.

Sources: [server.py](/app/server.py#L1-L63), [pipeline.py](/src/scbridge_fm/pipeline.py#L49-L57)

## Contract at a Glance

The server instantiates the pipeline at module import time (lines 30–31 of `server.py`), so model loading and hardware detection happen once per process and are shared across all requests. Requests flow through FastAPI's validation layer (Pydantic models for JSON endpoints, `Form`/`File` for the upload endpoint), then into `ScBridgePipeline` methods, which delegate to the interpretability, marker, and Ollama engines. The response each endpoint returns is the raw `dict` produced by the pipeline layer — the server adds only transport metadata such as `source` on annotation results.

```mermaid
flowchart LR
    C[Client<br/>app.js / cURL / scripts] -->|GET /api/status| S[FastAPI app<br/>server.py]
    C -->|POST JSON| S
    C -->|multipart .h5ad| S
    S --> P[ScBridgePipeline<br/>pipeline.py]
    P --> M[(Checkpoints<br/>*.pt)]
    P --> I[interpret.py<br/>IG + Knockout]
    P --> K[markers.py<br/>Canonical KB]
    P --> O[ollama_bio.py<br/>Local LLM / offline_kb]
    S -->|/figures/*| F[(outputs/figures)]
```

Seven routes form the complete public surface. The table below is the authoritative endpoint index; subsequent sections expand each payload field-by-field.

| Route | Method | Encoding | Purpose | Latency profile |
|---|---|---|---|---|
| `/` | GET | HTML | Workbench UI (no-store cache) | Instant |
| `/api/status` | GET | JSON | Hardware, checkpoints, demo inventory | ~2s (Ollama probe timeout 2.0s) |
| `/api/summary` | GET | JSON | Experiment summary + figure gallery | Instant |
| `/figures/{filename}` | GET | PNG | Serve benchmark figures | Instant |
| `/api/annotate` | POST | multipart | Full-atlas annotation + UMAP | 10–20s first run |
| `/api/attribute` | POST | JSON | Integrated Gradients attribution | Seconds |
| `/api/perturb` | POST | JSON | In-silico knockout simulation | Seconds |
| `/api/gptcelltype` | POST | JSON | Zero-shot cell-type naming | 0.0s (KB) to 2–4min (R1 LLM) |

Sources: [server.py](/app/server.py#L30-L31), [server.py](/app/server.py#L103-L157), [server.py](/app/server.py#L160-L255), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L30-L38)

## Discovery Endpoints: `GET /`, `/api/status`, `/api/summary`, `/figures/{filename}`

The root route returns the workbench HTML from `app/static/index.html` with `Cache-Control: no-store`, guaranteeing that UI updates reach the browser without manual cache eviction; if the file is absent it degrades to a plain health string `"<h1>scBridge-FM API Running</h1>"`. This makes `GET /` usable as a lightweight liveness probe in addition to its UI role.

Sources: [server.py](/app/server.py#L103-L111), [test_api.py](/tests/test_api.py#L16-L21)

`GET /api/status` is the bootstrap endpoint every client should call first. It merges `pipeline.system_status()` — the hardware profile, checkpoint inventory, and Ollama availability — with a server-side `datasets` array covering exactly the three demo atlases (`hpancreas`, `myeloid`, `ms`). Each dataset entry reports `has_demo` (demo `.h5ad` present) and `has_checkpoint` (any checkpoint named `scbridge_{key}_*`), enabling the frontend to gate features before expensive calls. The `hardware` block serializes the full `HardwareProfile` dataclass, including `recommended_tier` (`light`/`base`/`large`) and `recommended_batch_size`.

| `hardware` field | Type | Meaning |
|---|---|---|
| `device` | str | `"cuda"` \| `"mps"` \| `"cpu"` |
| `device_name` | str | Human-readable GPU/CPU identifier |
| `vram_gb` / `system_ram_gb` | float | Memory capacity in GB |
| `recommended_tier` | str | `"large"` \| `"base"` \| `"light"` |
| `recommended_batch_size` | int | Inference batch size |
| `recommended_ollama_model` | str \| null | Suggested local LLM |
| `supports_bf16`, `cpu_count`, `os_name`, `arch`, `notes` | mixed | Environment details |

| `datasets[i]` field | Type | Meaning |
|---|---|---|
| `key` | str | Dataset selector key (`hpancreas`/`myeloid`/`ms`) |
| `display_name`, `tissue`, `description` | str | Metadata from `BENCHMARK_METADATA` |
| `has_demo` | bool | `{key}_demo.h5ad` exists |
| `has_checkpoint` | bool | Fine-tuned checkpoint exists |

Sources: [server.py](/app/server.py#L114-L134), [pipeline.py](/src/scbridge_fm/pipeline.py#L58-L64), [pipeline.py](/src/scbridge_fm/pipeline.py#L338-L348), [hardware.py](/src/scbridge_fm/hardware.py#L16-L32), [hardware.py](/src/scbridge_fm/hardware.py#L93-L130)

`GET /api/summary` returns `{summary, figures}`: the former is the parsed content of `outputs/summary/experiment_summary.json` (empty object if the experiment pipeline has not run yet), and the latter maps every `outputs/figures/*.png` to `{name, url}` where `url` is `/figures/{name}`. The companion route `/figures/{filename}` serves the bytes via `FileResponse` after sanitizing the path with `Path(filename).name` — a deliberate directory-traversal guard that restricts access to the figures directory — and returns `404` for missing files. The test suite pins a floor of seven figures, matching the seven benchmark plots shipped in the repository.

Sources: [server.py](/app/server.py#L137-L157), [test_api.py](/tests/test_api.py#L32-L43), [app.js](/app/static/app.js#L564-L576)

## Analysis Endpoint: `POST /api/annotate` (multipart)

This is the only multipart endpoint. It accepts form fields `dataset` (default `"hpancreas"`), `tier` (optional), `max_cells` (default 1200), and an optional `file` part. When a file is supplied, three guards execute in order: the filename must end in `.h5ad` (**400** otherwise), the payload must not exceed `MAX_UPLOAD_BYTES = 100 MB` (**413** otherwise), and the bytes are written to a temporary file inside the configured cache directory, deleted in a `finally` block regardless of inference outcome. The successful upload response gains `"source": "upload:{filename}"`.

When no file is supplied, the server resolves a demo slice through a two-tier fallback: `data/demo/{dataset}_demo.h5ad` first, then dataset-specific raw test files (e.g., `data_raw/hpancreas/demo_test.h5ad`), raising **404** with a Chinese diagnostic if neither exists. Demo results are memoized in the in-process `_demo_annotate_cache` keyed by `(dataset, tier, max_cells)` — identical repeat requests return the cached dict in microseconds, and the response is tagged `"source": "demo:{dataset}"` so clients can distinguish cold from warm results.

| Status | Trigger | Detail message origin |
|---|---|---|
| 400 | Filename lacks `.h5ad` | `仅支持上传标准 AnnData (.h5ad) 文件。` |
| 404 | No demo slice for `dataset` | `未找到数据集 {dataset} 的演示切片…` |
| 413 | Payload > 100 MB | `超过 100 MB 上限，请抽样后再试。` |
| 500 | Any pipeline exception | `str(exc)` |

Sources: [server.py](/app/server.py#L63-L100), [server.py](/app/server.py#L160-L209), [test_api.py](/tests/test_api.py#L74-L93)

The response schema is the pipeline's annotation report, structurally fixed regardless of demo or upload source. The `points` object carries per-cell parallel arrays — the contract the canvas renderer depends on:

| Field | Type | Meaning |
|---|---|---|
| `n_cells` | int | Cells after `max_cells` subsampling |
| `n_vocab_genes` / `matched_genes` | int | Model vocabulary size / source-gene overlap |
| `gene_overlap_ratio` | float | `matched/n_vocab`, rounded to 4 dp |
| `class_names` | list[str] | Classifier label space |
| `predicted_counts` | dict | Label → cell count, descending |
| `mean_confidence` / `mean_novelty` | float | Averages of per-cell softmax max / prototype distance |
| `source` | str | `upload:{name}` or `demo:{dataset}` (server-added) |
| `points.raw_x, raw_y` | list[float] | PCA-2D of raw expression |
| `points.umap_x, umap_y` | list[float] | UMAP of latent embeddings (PCA fallback if `umap` missing or <20 cells) |
| `points.pred_label, true_label, batch` | list[str] | Per-cell labels |
| `points.confidence, novelty` | list[float] | Per-cell scores (4 dp) |

Sources: [pipeline.py](/src/scbridge_fm/pipeline.py#L103-L199), [app.js](/app/static/app.js#L156-L186)

## Attribution and Perturbation: `POST /api/attribute` and `POST /api/perturb`

Both endpoints accept `application/json` validated by Pydantic models (`AttributeRequest`, `PerturbRequest`) and always operate on the resolved demo slice — neither accepts uploads. Cell-type membership is validated against the checkpoint's `class_names` before any tensor work, so an unknown label short-circuits to **400** with the full available-class list in the detail string. Any downstream exception (missing checkpoint, GPU failure) also maps to **400** on these two endpoints, a coarser policy than `/api/annotate`'s 500.

`AttributeRequest` is `{dataset: str = "hpancreas", cell_type: str, tier: str | None, top_k: int = 15}`. The engine samples up to 32 cells of the requested type, computes Integrated Gradients (10 steps) plus CLS attention, blends them 0.75/0.25, and returns the top-`top_k` genes. `PerturbRequest` adds `genes: list[str]` (the knockout set), `use_llm: bool = False`, and `ollama_model: str | None`.

Sources: [server.py](/app/server.py#L66-L85), [server.py](/app/server.py#L212-L241), [pipeline.py](/src/scbridge_fm/pipeline.py#L201-L215), [pipeline.py](/src/scbridge_fm/pipeline.py#L260-L281)

**`/api/attribute` response** — attribution scores plus independent canonical-marker validation:

| Field | Type | Meaning |
|---|---|---|
| `cell_type` | str | Echoed request label |
| `n_cells` | int | Cells actually attributed |
| `top_genes[i]` | obj | `{gene, score, ig_score, attn_score, mean_expr, pct_expressed, is_canonical}` |
| `marker_validation` | obj | `{cell_type, top_k, canonical_count, hit_count, hits, hit_any, hit_rate, precision_at_k}` |

The `marker_validation` sub-object is computed by `compute_marker_hit_rate`, which intersects the top genes with the curated knowledge base in `markers.py`; the integration test requires `hit_count >= 2` for known atlases, making this a quantitative contract clause rather than a free-form score.

Sources: [pipeline.py](/src/scbridge_fm/pipeline.py#L230-L258), [markers.py](/src/scbridge_fm/markers.py#L141-L161), [test_api.py](/tests/test_api.py#L96-L124)

**`/api/perturb` response** — knockout counterfactual plus a reasoning block:

| Field | Type | Meaning |
|---|---|---|
| `knocked_out_genes` | list[str] | Requested genes that exist in the vocabulary |
| `mean_latent_shift` | float | Mean L2 distance between WT and KO normalized embeddings (> 0 contractually) |
| `mean_prob_wt` / `mean_prob_ko` / `mean_prob_delta` | float | Target-class confidence before/after and delta |
| `umap_vectors` | obj | `{x, y, dx, dy}` parallel arrays for the vector-field canvas |
| `top_affected_genes[i]` | obj | `{gene, delta_expr, abs_delta}` — co-regulated reconstruction shifts, KO genes excluded |
| `cell_type` | str | Echoed request label (pipeline-added) |
| `bio_reasoning` | obj | `{mode, summary_zh[, model]}` — LLM explanation or deterministic offline summary |

When `use_llm` is false, `bio_reasoning` is filled deterministically with mode `"offline_kb"` and a templated Chinese summary built from the shift statistics; when true, the explanation is delegated to `gptcelltype_explain_perturbation` on the local Ollama daemon. Note that knockout genes not present in the vocabulary are silently filtered by `run_in_silico_knockout`, and an *all*-unknown gene list raises a `ValueError` that surfaces as HTTP 400 — so clients should intersect gene lists against the annotate response's vocabulary before calling.

Sources: [interpret.py](/src/scbridge_fm/interpret.py#L139-L199), [pipeline.py](/src/scbridge_fm/pipeline.py#L283-L328), [app.js](/app/static/app.js#L404-L448), [test_api.py](/tests/test_api.py#L113-L124)

## Gene Naming: `POST /api/gptcelltype`

This endpoint is model-agnostic: `GptCellTypeRequest` is `{genes: list[str], tissue: str = "Human Pancreas", model: str | None}`. The server first normalizes the gene list — strips whitespace, uppercases symbols, drops empties — and returns **400** if nothing survives, a clause pinned by the dedicated empty-input test. The `model` field drives three response modes:

| `mode` | Trigger | `model` value | `latency_sec` |
|---|---|---|---|
| `offline_kb` | `model ∈ {offline_kb, offline, kb}` | `"canonical_marker_kb"` | `0.0` (deterministic) |
| `ollama_llm` | Requested model available locally | Chosen model name (preference order `qwen2.5:32b` → `deepseek-r1:32b` → …) | Measured round-trip |
| `offline_kb_fallback` | LLM call failed/timed out | `"fallback({requested})"` | Measured elapsed |

The offline path performs weighted-overlap matching against the canonical marker KB and always includes `offline_candidates` — the top-3 ranked candidates with matched markers and Chinese descriptions — giving clients structured alternatives even on a deterministic hit. The LLM path prompts the model for a strict JSON object (`predicted_cell_type`, `predicted_cell_type_zh`, `confidence`, `key_supporting_genes`, `biological_rationale`), strips DeepSeek-R1 `<think>` blocks before parsing, and degrades gracefully to `offline_kb_fallback` on any transport or parsing failure rather than erroring.

| Response field | Type | Present in modes |
|---|---|---|
| `predicted_cell_type` | str | all (`"Unknown"` if no KB hit) |
| `predicted_cell_type_zh` | str | `ollama_llm` (empty string fallback) |
| `confidence` | str | all — `"high"/"medium"/"low"` |
| `key_supporting_genes` | list[str] | all |
| `biological_rationale` | str | all |
| `offline_candidates` | list[obj] | all |
| `latency_sec` | float | all |
| `error` | str | `offline_kb_fallback` only |

Sources: [server.py](/app/server.py#L82-L85), [server.py](/app/server.py#L244-L255), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L85-L182), [ollama_bio.py](/src/scbridge_fm/ollama_bio.py#L20-L27), [test_api.py](/tests/test_api.py#L45-L71)

## Error Semantics and Transport Guarantees

The contract's error policy is endpoint-specific and worth internalizing before writing a client. Every JSON-consuming frontend call follows the same discipline: parse the body first, check `resp.ok`, then raise with `data.detail` — so error `detail` strings are part of the de-facto contract and are user-displayable (Chinese diagnostics).

| Endpoint | 400 | 404 | 413 | 500 |
|---|---|---|---|---|
| `/api/annotate` | non-`.h5ad` extension | unknown dataset | >100 MB | pipeline exception |
| `/api/attribute` | unknown cell type, missing ckpt | — | — | — |
| `/api/perturb` | unknown cell type, no valid KO genes | — | — | — |
| `/api/gptcelltype` | empty gene list after normalization | — | — | LLM/KB exception |
| `/figures/{filename}` | — | missing file | — | — |

Transport-level guarantees are uniform: CORS is fully open (`allow_origins/methods/headers = ["*"]`), so browser-based clients on any origin can call the API directly; standard JS/CSS MIME types are force-registered to survive Windows registry overrides; and `/api/annotate` runs its blocking inference through `run_in_threadpool`, keeping the event loop responsive for concurrent status polls during long annotation jobs. The `/api/attribute` and `/api/perturb` handlers, by contrast, are plain `def` routes and therefore execute in FastAPI's default threadpool as well.

Sources: [server.py](/app/server.py#L22-L24), [server.py](/app/server.py#L52-L57), [server.py](/app/server.py#L179-L209), [app.js](/app/static/app.js#L169-L171), [app.js](/app/static/app.js#L330-L332)

> [!TIP]
> The demo-annotation cache (`_demo_annotate_cache`) is keyed on `(dataset, tier, max_cells)` but never invalidated — after downloading new checkpoints, restart the server or vary `tier`/`max_cells` to force re-inference, since a cache hit returns the *old model's* result shape with new-weights semantics unavailable.

> [!TIP]
> `GET /api/status` probes Ollama with a hard 2.0-second timeout on every call; when scripting batch pipelines, cache the status response client-side rather than polling it per request, or the daemon probe becomes your throughput bottleneck.

## Contract Verification: Tests as Executable Specification

`tests/test_api.py` exercises the contract through FastAPI's `TestClient` and doubles as living documentation of the guarantees above. The discovery tests pin the status-shape invariants (`device ∈ {cuda, mps, cpu}`, `recommended_tier ∈ {light, base, large}`, exactly three datasets) and the 404 branch of the figure route. The upload tests verify both guards end-to-end, monkeypatching `MAX_UPLOAD_BYTES` down to 16 bytes to trigger 413 deterministically without shipping a real 100 MB fixture.

The analysis tests are checkpoint-conditional: they first inspect `/api/status` and `pytest.skip` when the three `*_base.pt` checkpoints are absent, then assert the quantitative clauses — `marker_validation.hit_count >= 2`, `mean_latent_shift > 0.0`, non-empty `top_affected_genes`, and HTTP 400 for cross-atlas label misuse (asking for `"beta"` in the MS dataset). The gptcelltype tests parametrize four tissue/gene combinations and assert deterministic KB behavior (`mode == "offline_kb"`, `latency_sec == 0.0`, correct cell-type substring in `predicted_cell_type`), making the offline mode's zero-latency, zero-hallucination properties contractually enforceable.

Sources: [test_api.py](/tests/test_api.py#L16-L43), [test_api.py](/tests/test_api.py#L45-L93), [test_api.py](/tests/test_api.py#L96-L124), [test_api.py](/tests/test_api.py#L127-L156)

## Client Integration Recipe

A minimal headless client needs three calls. First, `GET /api/status` to learn the `recommended_tier` and confirm `has_checkpoint` for the target dataset. Second, `POST /api/gptcelltype` with `model: "offline_kb"` for instant, reproducible naming — the parameterized test proves this mode needs no GPU and no daemon. Third, `POST /api/attribute`/`POST /api/perturb` only after verifying checkpoint presence, treating HTTP 400 detail strings as actionable diagnostics (they enumerate valid `class_names`). For uploads, keep `.h5ad` files under 100 MB — the server's own annotation path subsamples to `max_cells` anyway, so pre-sampling client-side preserves identical semantics while avoiding the 413 guard.

```mermaid
sequenceDiagram
    participant Cl as Client
    participant API as FastAPI
    participant Pipe as Pipeline
    Cl->>API: GET /api/status
    API-->>Cl: hardware.tier, has_checkpoint
    Cl->>API: POST /api/annotate (multipart, tier=auto)
    API->>Pipe: annotate_h5ad (threadpool)
    Pipe-->>API: points + counts + source
    API-->>Cl: annotation payload (cached if demo)
    Cl->>API: POST /api/perturb (JSON, genes)
    API->>Pipe: perturb_genes → knockout
    Pipe-->>API: shift/vectors/bio_reasoning
    API-->>Cl: 200 payload
    Note over API,Cl: Unknown cell_type → 400 with class list
```

Sources: [server.py](/app/server.py#L114-L134), [pipeline.py](/src/scbridge_fm/pipeline.py#L66-L101), [test_api.py](/tests/test_api.py#L96-L124)

## Where to Go Next

The transport details on this page sit atop two deeper layers: the server lifecycle, middleware, and hardware-adaptive startup behavior are covered in [FastAPI Workbench Server](24-fastapi-workbench-server), while the rendering of the `points` and `umap_vectors` payloads into dependency-free canvas graphics is detailed in [Zero-CDN Canvas Visualization](25-zero-cdn-canvas-visualization). To understand how the local LLM behind the `ollama_llm` mode is selected, prompted, and benchmarked against the offline KB, continue to [Ollama GPTCelltype Integration](22-ollama-gptcelltype-integration) and [LLM versus Offline Naming Benchmarks](23-llm-versus-offline-naming-benchmarks). For CI-grade guarantees on everything asserted here, see [Testing Strategy](30-testing-strategy).
