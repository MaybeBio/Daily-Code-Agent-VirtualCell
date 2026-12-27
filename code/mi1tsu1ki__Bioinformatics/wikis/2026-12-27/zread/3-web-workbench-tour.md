

The **Web Workbench** is scBridge-FM's zero-install, browser-based front door: a single-page application served directly by the FastAPI backend that wraps the exact same inference pipeline used by the command line. This page tours all five interactive tabs — cross-platform annotation, marker attribution, virtual gene knockout, LLM-assisted cell naming, and the benchmark dashboard — showing what each tab does, which API it calls, and what to expect on screen. No frontend build step, no npm, no CDN: just Python, HTML, and vanilla JavaScript.

Sources: [server.py](app/server.py#L1-L31), [README.md](README.md#L37-L41)

## Launching the Workbench

Two one-click scripts start the server, one per platform: `start_web.bat` for Windows and `start_web.sh` for macOS (Apple Silicon included) and Linux. Both perform the same three jobs before handing off to `uvicorn app.server:app` on `127.0.0.1:8000` (override with the `PORT` environment variable):

1. **Neutralize proxies** — unset `HTTP_PROXY`/`HTTPS_PROXY`/`ALL_PROXY` so local proxy tools cannot hijack requests to the local API or to a local Ollama instance.
2. **Isolate caches inside the project** — point `TORCH_HOME`, `HF_HOME`, `MPLCONFIGDIR`, and `NUMBA_CACHE_DIR` at a project-local `.cache/` directory so nothing pollutes your home folder.
3. **Activate the auto-open flag** — set `SCBRIDGE_OPEN_BROWSER=1`; the FastAPI lifespan hook then launches your default browser at `http://127.0.0.1:<port>` 1.5 seconds after startup.

```mermaid
flowchart LR
    A["Run start_web.bat<br/>or start_web.sh"] --> B["Unset proxy env vars"]
    B --> C["Redirect caches to<br/>project .cache/ dir"]
    C --> D["uvicorn serves<br/>app.server:app on 127.0.0.1:8000"]
    D --> E["Lifespan timer 1.5 s"]
    E --> F["webbrowser.open()<br/>Workbench loads in your browser"]
```

The server binds to loopback only (`--host 127.0.0.1`), so the workbench is a local, single-user tool by design.

> [!TIP]
> If you run behind a system proxy (Clash, V2Ray, corporate proxies), the scripts' proxy-unsetting in step 1 is what keeps `/api/*` calls and local Ollama inference from being silently routed through the proxy and timing out.

Sources: [start_web.sh](start_web.sh#L7-L31), [start_web.bat](start_web.bat#L5-L27), [server.py](app/server.py#L36-L42)

## Architecture at a Glance

The workbench is a **three-layer stack in one process**. The browser loads a static HTML page plus one JavaScript file from the same FastAPI app; JavaScript talks to a small JSON/REST surface; and every analysis endpoint delegates to a single shared `ScBridgePipeline` instance constructed at import time. All visualization is drawn client-side with the HTML5 Canvas 2D API — the server only ever sends numbers, never pre-rendered images for plots.

```mermaid
flowchart LR
    subgraph Browser["Browser · Zero-CDN SPA"]
        UI["index.html<br/>5 tab panels"]
        JS["app.js<br/>fetch + Canvas 2D renderer"]
    end
    subgraph Server["FastAPI · app/server.py"]
        EP["REST endpoints<br/>/api/status · /api/annotate · /api/attribute<br/>/api/perturb · /api/gptcelltype · /api/summary"]
        CACHE["Demo-result cache"]
    end
    subgraph Engine["scbridge_fm · one shared pipeline"]
        PIPE["ScBridgePipeline"]
        DEMO["data/demo/*_demo.h5ad<br/>3 built-in real slices"]
        FIGS["outputs/figures/*.png<br/>7 benchmark figures"]
    end
    UI <--> JS
    JS -- "HTTP JSON / FormData" --> EP
    EP --> CACHE
    EP --> PIPE
    PIPE --> DEMO
    EP -- "/figures/{name}" --> FIGS
```

Relevant project layout for this tour:

```text
├── app/
│   ├── server.py        # FastAPI app: annotation, attribution, knockout, dashboards
│   └── static/
│       ├── index.html   # 5-tab single-page UI
│       ├── app.js       # fetch calls + Canvas scatter/vector renderer
│       └── style.css
├── data/demo/           # hpancreas / myeloid / ms demo .h5ad slices (work out of the box)
├── docs/                # Workbench screenshots (tabs 1, 2, 3, 5)
└── outputs/
    ├── figures/         # fig1–fig7, 300 DPI experiment charts
    └── summary/         # experiment_summary.json powering Tab 5 tables
```

Sources: [server.py](app/server.py#L26-L61), [index.html](app/static/index.html#L7-L8), [app.js](app/static/app.js#L67-L121)

## The Five Tabs

Navigation is five buttons that toggle CSS classes — no router, no page reloads, and no data fetched until you press a run button inside a tab (with two exceptions: hardware status and the benchmark gallery load immediately on page open).

| # | Tab (`data-tab`) | Purpose | Endpoint triggered | Main visual output |
|---|---|---|---|---|
| 1 | `atlas` — Cross-platform atlas annotation | Annotate a query slice and align it into the model's latent space | `POST /api/annotate` | Raw PCA vs. aligned UMAP canvas pair |
| 2 | `markers` — Marker attribution | Rank driver genes per cell type and validate against canonical markers | `POST /api/attribute` | Top-15 attribution bars + hit badge |
| 3 | `perturb` — Virtual knockout lab | Zero out 1–2 genes in silico and measure identity drift | `POST /api/perturb` | Latent-shift vector-field canvas |
| 4 | `gptcelltype` — Novel subtype naming | Name an unknown cluster from its DEG list, offline or via local Ollama | `POST /api/gptcelltype` | Named type + biological rationale |
| 5 | `benchmarks` — Ablation & scaling dashboard | Browse measured benchmark tables and the 7 publication figures | `GET /api/summary`, `GET /figures/{name}` | Tables + lightbox gallery |

Sources: [index.html](app/static/index.html#L36-L44), [app.js](app/static/app.js#L10-L17), [app.js](app/static/app.js#L627-L628)

## Tab 1 — Cross-Platform Atlas Annotation

This is the workbench's core demo: pick one of three built-in atlas slices — **Human Pancreas**, **Pan-Cancer Myeloid**, or **Multiple Sclerosis CNS** — optionally pin a weight tier (`Base` 1024 genes / 6 layers / 6.83M params, `Light` 512 / 4L / 1.22M, `Large` 2048 / 8L / 20.07M, or leave *auto* to let hardware detection decide), and press **Run**. The first run takes roughly 10–20 seconds while the model loads and compiles accelerated kernels; the button disables itself and shows progress text while you wait.

Four KPI cards update from the response: total cells evaluated, vocabulary gene-overlap ratio (with matched/total HVG counts), mean annotation confidence from the cosine prototype head, and mean open-set novelty score. Below them, two side-by-side canvases contrast the **raw HVG PCA projection** with the **Deep CORAL-aligned latent UMAP**, so you can literally see batch/platform mixing disappear.

| Color mode | What it shows |
|---|---|
| Predicted cell type | Model's predicted labels, categorical palette |
| True biological label | Ground-truth labels for agreement checking |
| Sequencing platform / batch | Batch origin — the alignment view |
| Open-set novelty heat | Continuous red-shifted heatmap; redder = farther from known prototypes |

Recoloring is instant: switching the radio re-renders the *same* cached result without calling the server again, and the legend recomputes cluster percentages live.

![Tab 1 — UMAP atlas annotation](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab1_umap.png?raw=true)

> [!TIP]
> Repeat runs on a demo slice are served from an in-memory cache keyed by `(dataset, tier, max_cells)` — a second click is effectively instant. Changing the tier (or uploading a custom file) deliberately bypasses the cache, since it produces a genuinely different result.

Sources: [index.html](app/static/index.html#L47-L161), [app.js](app/static/app.js#L123-L149), [app.js](app/static/app.js#L156-L186), [server.py](app/server.py#L160-L209)

## Tab 2 — Marker Gene Attribution

Select a dataset and a cell type (quick-select pills pre-populate classic subtypes per atlas, e.g. `beta (胰岛β)` for pancreas or `Macro_C1QC (补体巨噬)` for myeloid), then hit **Compute attribution**. The frontend posts to `/api/attribute` with `top_k: 15` and renders a horizontal bar list of the 15 highest-attribution driver genes, each annotated with its attribution score and the percentage of cells where the gene is detected.

The key payoff is the **hit badge**: the response includes a `marker_validation` block, and the UI highlights how many of the Top-10 attributed genes are canonical markers from the built-in knowledge base, starred with a `Marker` tag on each qualifying bar. Genes flagged as canonical render with a distinct accent color so you can verify at a glance that the model's learned drivers coincide with biology.

![Tab 2 — marker attribution with canonical validation](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab2_markers.png?raw=true)

Sources: [index.html](app/static/index.html#L163-L200), [app.js](app/static/app.js#L317-L353), [server.py](app/server.py#L212-L224)

## Tab 3 — In-Silico Gene Knockout Lab

The perturbation lab supports **single- and double-gene knockouts** (comma- or space-separated input, e.g. the preset `IAPP, HADH` for pancreatic β cells). Every dataset ships with curated two-gene presets — pancreas β/α/acinar/ductal/PSC pairs, myeloid `C1QA+C1QB`-style pairs, and MS `MBP+PLP1`-style pairs — one click fills both the cell type and gene fields and runs immediately.

Results appear in four places simultaneously:

| Output | Meaning |
|---|---|
| KPI Δz | Mean L2 latent-state shift between wild-type and knockout embeddings |
| KPI WT / KO probability | Target-subtype confidence before vs. after virtual zeroing |
| KPI Δp | Identity-confidence decay caused by the knockout |
| Vector-field canvas | Blue dots = wild-type positions, red dots = post-knockout positions, connected by drift arrows |
| Downstream bar list | Top co-expression-head (MLM) predictions of collateral affected genes, signed Δreconstruction |

Optionally tick the **local Ollama 32B pathway interpretation** checkbox and the response will include a Chinese-language mechanistic summary alongside the deterministic numbers; without Ollama installed, the box still explains the perturbation from the offline side. The reasoning box always states which mode produced the text.

![Tab 3 — knockout vector field](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab3_knockout.png?raw=true)

Sources: [index.html](app/static/index.html#L202-L259), [app.js](app/static/app.js#L361-L448), [server.py](app/server.py#L227-L241)

## Tab 4 — GPTCelltype Novel-Subtype Naming

Paste (or pill-select) a Top-DEG gene list for an unknown cluster, choose a tissue context, and press **Run**. The tissue selector drives a cascade of curated test presets — pancreas (rare ε cells, Schwann, mast, δ), immune (pDC, C1QC+ macrophage, CD14+ monocyte, cDC1), CNS (oligodendrocyte, astrocyte, microglia, OPC), lung (AT1/AT2, ciliated, secretory), and general tissue — so you always have a known-answer test at hand.

The **inference engine dropdown** is populated dynamically at page load from `/api/status`: the default is the offline canonical-marker knowledge base (`offline_kb`, sub-0.01 s, zero hallucination), and any locally installed Ollama models appear beneath it with honest latency hints (roughly 30–60 s for generic 32B models, 2–4 minutes for R1-style long-chain-of-thought models). The result card reports the mode, engine, wall-clock latency, predicted cell type (with Chinese translation), confidence badge, key supporting genes, and a biological rationale paragraph. Notably, the server upper-cases all incoming gene symbols before inference, so `gCg` and `GCG` behave identically.

Sources: [index.html](app/static/index.html#L261-L305), [app.js](app/static/app.js#L451-L551), [server.py](app/server.py#L244-L255)

## Tab 5 — Ablation & Scaling Dashboard

The dashboard opens with four headline KPI cards (hPancreas cross-platform Macro-F1, canonical-marker Hit@10, α-cell knockout enrichment, Large-tier peak VRAM) and then loads live data from `/api/summary`, which reads `outputs/summary/experiment_summary.json`. The benchmark table lists every method per atlas with Accuracy, Macro-F1, rare-cell recall, scIB composite score, and training time — rows whose method name contains `Pan-Organ` (this project's models) are automatically highlighted.

The **figure gallery** below streams the seven 300 DPI experiment charts (`fig1`–`fig7`) from `outputs/figures/` through the `/figures/{filename}` endpoint with human-readable titles and lazy image loading. Clicking any thumbnail opens a full-screen lightbox closable via the button, clicking the backdrop, or pressing **ESC**. A **Refresh** button re-fetches the summary, so newly regenerated experiments appear without a page reload.

![Tab 5 — benchmark dashboard](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab5_benchmarks.png?raw=true)

Sources: [index.html](app/static/index.html#L307-L356), [app.js](app/static/app.js#L553-L625), [server.py](app/server.py#L137-L157)

## REST Surface Cheat Sheet

Everything the UI does is a plain HTTP call, so you can reproduce any tab's behavior with `curl` or your own scripts:

| Method | Path | Request format | Notes |
|---|---|---|---|
| GET | `/api/status` | — | Hardware, checkpoint inventory, per-dataset demo/checkpoint presence |
| GET | `/api/summary` | — | Experiment summary JSON + figure URL list |
| GET | `/figures/{filename}` | — | Path-sanitized figure file serving |
| POST | `/api/annotate` | `multipart/form-data` | Optional `.h5ad` upload, hard-capped at 100 MB; demo results cached |
| POST | `/api/attribute` | JSON | `dataset`, `cell_type`, optional `tier`, `top_k` (default 15) |
| POST | `/api/perturb` | JSON | `genes` list, optional `use_llm` + `ollama_model` |
| POST | `/api/gptcelltype` | JSON | `genes`, `tissue`, `model`; symbols upper-cased server-side |

Integration tests for this contract live in `tests/test_api.py`, alongside core algorithm unit tests in `tests/test_core.py`.

Sources: [server.py](app/server.py#L63-L63), [server.py](app/server.py#L103-L157), [server.py](app/server.py#L160-L255), [README.md](README.md#L66-L66)

## Where to Go Next

You have now seen every surface the workbench exposes. The logical progression from here:

- Run the same five workflows from a terminal instead of the browser: **[CLI Workflows](4-cli-workflows)**
- Understand what Tab 1's status endpoint actually probes (CUDA / MPS / CPU detection and tier recommendation): **[Architecture Overview](5-architecture-overview)**
- Go one level deeper on each tab's algorithm: **[Integrated Gradients Attribution](18-integrated-gradients-attribution)** for Tab 2, **[In-Silico Knockout Engine](19-in-silico-knockout-engine)** and **[Open-Set Cell Discovery](20-open-set-cell-discovery)** for Tabs 1 & 3, **[Ollama GPTCelltype Integration](22-ollama-gptcelltype-integration)** for Tab 4
- Serve and extend the workbench yourself: **[FastAPI Workbench Server](24-fastapi-workbench-server)**, **[Zero-CDN Canvas Visualization](25-zero-cdn-canvas-visualization)**, and the complete **[REST API Contract](26-rest-api-contract)**
