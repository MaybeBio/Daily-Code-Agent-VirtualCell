

This page explains how the scBridge-FM web workbench renders every scientific plot you see — UMAP cell atlases, perturbation vector fields, attribution bar charts, and benchmark tables — using **zero external dependencies**: no CDN-hosted charting libraries, no npm bundles, no font or icon fetches. The entire visualization layer is three hand-written files (`index.html`, `app.js`, `style.css`) served from the same FastAPI process that runs model inference. By the end, you will understand the two Canvas 2D renderers, the DOM-native chart patterns, and the JSON contracts that connect them to the inference pipeline.

Sources: [README.md](README.md#L16), [index.html](app/static/index.html#L7)

## Why "Zero-CDN"? The Design Rationale

The term "Zero-CDN" describes a deliberate architectural constraint: the browser loads **only local assets**. Check the HTML head — the stylesheet is `/static/style.css?v=9` and the single script is `/static/app.js?v=9`, both served by the local FastAPI server. There is no `<script src="https://...">` anywhere, and the README explicitly lists the "零外部 CDN 交互式生物信息学工作台" (zero-external-CDN workbench) as a core feature, noting that native HTML5 Canvas renders the UMAP atlas and knockout vector fields. The renderer function itself carries the comment `// --- Canvas Scatter Renderer (Zero External CDN Dependency) ---` as a design contract.

Sources: [index.html](app/static/index.html#L5-L8), [index.html](app/static/index.html#L358), [README.md](README.md#L16), [README.md](README.md#L38), [app.js](app/static/app.js#L67-L68)

For bioinformatics tools, this constraint has practical value beyond aesthetics. Genomics work often happens on **air-gapped machines, hospital intranets, or laptops behind institutional firewalls** where CDN requests would fail silently and break the UI. A dependency-free frontend also guarantees the workbench behaves identically months later — no unpinned library version silently changes chart behavior. Here is how the two philosophies compare:

| Dimension | This repo (Canvas 2D + vanilla JS) | Typical CDN stack (Plotly / D3 / Chart.js) |
| :--- | :--- | :--- |
| Offline / air-gapped use | Works fully from first byte | Requires internet on first load (unless vendored) |
| External JS payload | 0 KB | 100s of KB per library |
| Interactivity scope | Re-render on control change (~1,200 points redraw in milliseconds) | Built-in zoom/pan/tooltips out of the box |
| Version stability | Behavior frozen with repo | Governed by CDN pinning discipline |
| Code surface | ~630 lines of app.js | Hidden inside black-box libraries |

Sources: [index.html](app/static/index.html#L7), [app.js](app/static/app.js#L1-L5)

> [!TIP]
> The project structure comment in README — `app/static/ # 零外部 CDN 交互式生物信息学工作台 (HTML/CSS/Canvas JS)` — means the *entire* frontend is auditable in under 1,500 lines across three files. If you want to learn how charting libraries work internally, this codebase is a readable reference implementation.

## Rendering Architecture: From Inference to Pixels

To read the diagrams below, you only need two concepts: the browser's **Canvas 2D API** (a raster drawing surface you paint pixel-by-pixel via JavaScript) and **fetch** (the browser's built-in HTTP client). Everything flows through a single origin — the FastAPI server on `127.0.0.1:8000` serves both the static files *and* the JSON data, so no cross-origin requests ever occur.

```mermaid
flowchart LR
    subgraph Browser["Browser — zero external requests"]
        UI["index.html<br/>3 x canvas + chart DOM shells"] --> JS["app.js<br/>renderScatter / renderPerturbVectors"]
        CSS["style.css<br/>bar charts, tables, lightbox"]
    end
    subgraph Server["FastAPI app/server.py"]
        STATIC["StaticFiles mount<br/>/static"] --> UI
        API["/api/annotate · /api/perturb<br/>/api/attribute · /api/summary"]
    end
    subgraph Core["src/scbridge_fm/pipeline.py"]
        ANNO["annotate_h5ad<br/>→ points payload"]
        PERT["perturb_genes<br/>→ umap_vectors"]
    end
    JS -- "fetch JSON" --> API
    API --> ANNO
    API --> PERT
    ANNO -- "points{raw_x, umap_x, labels...}" --> JS
    PERT -- "umap_vectors{x,y,dx,dy}" --> JS
    JS -- "ctx.arc / ctx.lineTo" --> UI
```

Sources: [server.py](app/server.py#L59-L61), [app.js](app/static/app.js#L156-L186), [pipeline.py](src/scbridge_fm/pipeline.py#L179-L199)

The server side enforces several details that keep this single-origin design robust across operating systems. MIME types for `.js` and `.css` are **explicitly registered** with `mimetypes.add_type(...)` because Windows registry overrides can otherwise serve JavaScript with the wrong content type and break script execution. The index route returns the HTML with `Cache-Control: no-store`, while the `?v=9` query strings on asset URLs act as a manual cache-busting version. Heavy inference runs through `run_in_threadpool` so the async event loop stays responsive while the model computes, and demo annotation results are memoized in `_demo_annotate_cache` keyed by `(dataset, tier, max_cells)`.

Sources: [server.py](app/server.py#L22-L24), [server.py](app/server.py#L103-L111), [server.py](app/server.py#L179-L205)

## Inventory: Three Canvases, Two Renderers

The workbench uses exactly three `<canvas>` elements across five tabs, all driven by two hand-written renderer functions. Everything else visual is DOM/CSS (covered in a later section):

| Canvas ID | Tab | Renderer | Data source | Encodes |
| :--- | :--- | :--- | :--- | :--- |
| `canvasRaw` (540×390) | Atlas Annotation | `renderScatter` | `points.raw_x / raw_y` | PCA projection of raw, pre-correction HVG space |
| `canvasUmap` (540×390) | Atlas Annotation | `renderScatter` | `points.umap_x / umap_y` | UMAP of the Deep CORAL-aligned latent space |
| `canvasPerturb` (540×380) | Knockout Lab | `renderPerturbVectors` | `umap_vectors {x, y, dx, dy}` | Latent state drift arrows: wild-type (blue) → knockout (red) |

Sources: [index.html](app/static/index.html#L138-L153), [index.html](app/static/index.html#L245-L252), [app.js](app/static/app.js#L68), [app.js](app/static/app.js#L361-L364)

## Inside renderScatter: A Scatter Plot from Scratch

`renderScatter(canvasId, xs, ys, labels, isContinuous)` is the workhorse — 54 lines that replace an entire charting library. Follow its execution step by step:

```mermaid
flowchart TD
    A["ctx.clearRect — wipe canvas"] --> B["Compute min/max bounds<br/>epsilon guard: if range < 1e-6, force range = 1"]
    B --> C["Draw 5x5 reference grid<br/>strokeStyle #eaf0f6, lineWidth 1"]
    C --> D{"coloring mode"}
    D -- "Discrete label" --> E["Sort unique labels<br/>assign PALETTE[idx mod 16]"]
    D -- "Continuous value" --> F["Normalize t = (v - min)/(max - min)<br/>red-shifted RGBA ramp"]
    E --> G["Per cell: map data → pixel coords in padded area<br/>ctx.arc(px, py, 2.8, 0, 2π); ctx.fill()"]
    F --> G
    G --> H["Return colorMap<br/>(legend reuses exact same colors)"]
```

Sources: [app.js](app/static/app.js#L68-L121)

A few implementation details deserve attention for beginners. First, the **epsilon guard** at lines 80–81 (`if (maxX - minX < 1e-6) maxX = minX + 1`) prevents division by zero when all cells land at the same coordinate — a common crash source in hand-rolled plotting code. Second, the **coordinate mapping** is a linear interpolation into a padded plot area: `px = pad + ((x - minX) / (maxX - minX)) * (w - 2 * pad)`, with `pad = 28` reserving a margin so dots never touch the frame, and the y-axis is flipped (`h - pad - ...`) because Canvas's y-axis grows *downward* while data coordinates grow *upward*. Third, drawing is imperative: each dot is a `ctx.beginPath(); ctx.arc(px, py, 2.8, 0, Math.PI * 2); ctx.fill()` triple — there is no retained scene graph, so any change requires a full re-render (which is cheap at ~1,200 points).

Sources: [app.js](app/static/app.js#L77-L81), [app.js](app/static/app.js#L104-L119)

The **dual coloring mode** is what makes one function serve four semantic encodings. In discrete mode, each unique label string gets a color from the 16-entry `PALETTE` array; in continuous mode (used only for the open-set novelty heatmap), each cell's numeric value is normalized to `t ∈ [0,1]` and mapped through a hand-computed ramp: `r = 15 + 215t`, `g = 115 − 75t`, `b = 185 − 145t`, meaning low-novelty cells render blue `rgb(15,115,185)` and high-novelty cells render red `rgb(230,40,40)` at alpha 0.84.

| `colorBy` radio value | Mode | Visual encoding | Biological meaning |
| :--- | :--- | :--- | :--- |
| `pred_label` | Discrete (palette) | One color per predicted cell type | Model annotation result |
| `true_label` | Discrete (palette) | One color per ground-truth type | Biological reality |
| `batch` | Discrete (palette) | One color per sequencing platform | Batch structure before/after correction |
| `novelty` | Continuous (red ramp) | Bluer = known, redder = far from known prototypes | Open-set unseen-subtype heat |

Sources: [app.js](app/static/app.js#L1-L5), [app.js](app/static/app.js#L95-L114), [index.html](app/static/index.html#L103-L106)

> [!TIP]
> The subtle but critical design decision: `renderScatter` **returns** its `colorMap` (line 120). The legend builder in `redrawAtlas` consumes this exact object to draw DOM color swatches, so the legend and the canvas can never disagree about which color belongs to which cell type. Deterministic assignment (sorted labels + modulo) makes this mapping stable across re-renders.

![Cross-platform atlas canvas rendering — raw PCA vs aligned UMAP](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab1_umap.png?raw=true)

## Redrawing Without Refetching: Atlas Interactivity

Atlas interactivity demonstrates a state-caching pattern that beginners should internalize. When you click "运行跨平台自动注释与 UMAP 对齐" (run annotation), the handler POSTs form data to `/api/annotate` — a potentially 10–20 second inference — and stores the entire JSON response in the module-level variable `lastAtlasData`. Switching the four "图谱着色维度" (coloring dimension) radio buttons afterwards only triggers `redrawAtlas()`, which re-renders both canvases and rebuilds the legend from the cached payload **without any network request**.

Sources: [app.js](app/static/app.js#L7), [app.js](app/static/app.js#L123-L149), [app.js](app/static/app.js#L156-L186)

The legend itself is computed live from the same labels array: `redrawAtlas` counts occurrences of each label, sorts by count descending, and emits `legend-item` entries containing a CSS color swatch plus the class name, absolute count, and percentage share (e.g. `beta (412, 34.3%)`). In novelty mode, the legend collapses to a single explanatory sentence about the red ramp. The legend container `#atlasLegend` is an ordinary `<div>` styled by `.legend-grid` — no canvas overlay involved.

Sources: [app.js](app/static/app.js#L133-L146), [index.html](app/static/index.html#L155-L158), [style.css](app/static/style.css#L497-L515)

## The Knockout Vector Field: renderPerturbVectors

The second Canvas renderer visualizes in-silico gene knockout as a **quiver plot** (vector field). For each cell, the backend supplies a start coordinate and a displacement, and the renderer draws three primitives per cell: a line segment from start to end, a blue dot at the wild-type position (radius 2.5, color `#0f62b5`), and a red dot at the post-knockout position (radius 3.0, color `#d93025`). Because arrows are short, the renderer scales displacement by 2.5× (`endX = xs.map((v, i) => v + dxs[i] * 2.5)`) to make drift directions legible, and computes the bounding box over **both** start and end points so no arrowhead is clipped.

Sources: [app.js](app/static/app.js#L361-L402), [index.html](app/static/index.html#L245-L252)

The data behind this canvas travels a different path than the atlas points. The knockout handler POSTs gene symbols to `/api/perturb`; the pipeline encodes a reference slice (up to 600 cells) through the model, reduces it to 2D via PCA, and passes those reference coordinates into `run_in_silico_knockout`, which returns per-cell `umap_vectors`. The frontend also renders four KPI cards (`koShift`, `koProbWt`, `koProbKo`, `koProbDelta`) as plain DOM text — a reminder that not every "result" needs a chart. For the mathematical meaning of these vectors, see [In-Silico Knockout Engine](19-in-silico-knockout-engine).

Sources: [app.js](app/static/app.js#L404-L448), [pipeline.py](src/scbridge_fm/pipeline.py#L283-L303)

## Charts Without Canvas: DOM-Native Patterns

A key lesson of the zero-CDN approach is knowing **when not to use Canvas**. Ranked lists, tables, and image galleries are semantic HTML content, so the workbench renders them with plain DOM manipulated via `innerHTML` template strings, styled entirely by CSS. This yields accessible, selectable text with none of the raster-image drawbacks (no blurry text, no hidden data):

| Pattern | Implementation | Where used | Feeding data |
| :--- | :--- | :--- | :--- |
| Horizontal CSS bars | `.bar-track` / `.bar-fill` divs, `width:%` | Tab 2 attribution, Tab 3 downstream genes | `top_genes[].score`, `top_affected_genes[].delta_expr` |
| Benchmark tables | `table.data-table` + `.row-highlight` | Tab 5 | `summary.cross_platform_benchmarks` |
| KPI metric cards | `.kpi-grid` / `.kpi-card` | Tabs 1, 3, 5 | `n_cells`, `mean_confidence`, `mean_latent_shift`, ... |
| Figure gallery + lightbox | `.fig-card` lazy `<img>` + fixed-overlay modal | Tab 5 | `/api/summary` figures list |
| Legend swatches | `.legend-grid` / `.legend-swatch` | Tab 1 | `colorMap` returned by `renderScatter` |

Sources: [app.js](app/static/app.js#L340-L346), [app.js](app/static/app.js#L578-L601), [style.css](app/static/style.css#L545-L549)

The bar construction is instructive: each row normalizes its score against the batch maximum (`width:${(100 * g.score / maxScore).toFixed(1)}%`), and canonical-marker hits receive an extra `canonical` class plus a `Marker` star badge — attribution biology encoded in pure CSS classes. The knockout variant adds a `neg` class when `delta_expr < 0`, letting the stylesheet color down-regulated genes differently with zero JavaScript logic. This mirrors the backend attribution logic described in [Integrated Gradients Attribution](18-integrated-gradients-attribution).

Sources: [app.js](app/static/app.js#L339-L346), [app.js](app/static/app.js#L434-L441)

Even the **lightbox** (the click-to-zoom viewer for 300 DPI experiment figures) is dependency-free: `openLightbox` sets an `<img>` source and removes a `hidden` class; closing is handled by three listeners — the close button, clicking the image or dark backdrop, and a global `Escape` keypress. The gallery uses `loading="lazy"` so seven large PNGs never block initial page load.

Sources: [index.html](app/static/index.html#L347-L356), [app.js](app/static/app.js#L608-L625), [style.css](app/static/style.css#L749-L797)

## The JSON Contracts Behind the Pixels

Every canvas is fed by a compact, deliberately-shaped JSON payload. The annotation endpoint returns a `points` object with **parallel arrays** (coordinate array *i* belongs to label array *i*), rounded to 3 decimal places to shrink transfer size:

| Field | Type | Produced by |
| :--- | :--- | :--- |
| `raw_x`, `raw_y` | float arrays (3 d.p.) | PCA-2D of vocabulary-aligned raw expression |
| `umap_x`, `umap_y` | float arrays (3 d.p.) | UMAP of latent embeddings when ≥ 20 cells, else PCA fallback |
| `pred_label` | string array | Argmax of the cosine-prototype classifier |
| `true_label`, `batch` | string arrays | AnnData ground truth and sequencing platform |
| `confidence`, `novelty` | float arrays (4 d.p.) | Softmax max-probability; 1 − max cosine prototype similarity |

Sources: [pipeline.py](src/scbridge_fm/pipeline.py#L149-L161), [pipeline.py](src/scbridge_fm/pipeline.py#L179-L199)

The `umap_vectors` contract is shape-compatible with `renderScatter`'s bounds logic: `app.js` reads exactly `{x, y, dx, dy}` as four parallel arrays, and the joint min/max computation spans both origins and scaled endpoints before any pixel math begins. Because the demo annotation cache is keyed by `(dataset, tier, max_cells)`, repeated clicks with identical settings return instantly from memory rather than re-running inference — a small caching layer that makes canvas re-rendering feel synchronous even though the underlying computation is not.

Sources: [app.js](app/static/app.js#L361-L374), [server.py](app/server.py#L33), [server.py](app/server.py#L191-L193)

## Layout, Sizing, and Responsive Behavior

Canvas elements carry a **fixed internal resolution** (`width="540" height="390"` attributes) but are stretched by CSS (`canvas { width: 100%; height: auto; border-radius: 8px; background: #fbfdff; }`). This is a pragmatic trade-off: drawing code always works in a stable 540×390 coordinate system regardless of window size, while the browser scales the raster to fill the card — crisp enough at typical widths, and it avoids the resize-listener complexity a resolution-matched canvas would require. The `.canvas-grid` lays paired canvases side-by-side and collapses to a single column below 1080px, as does the control panel layout.

Sources: [index.html](app/static/index.html#L144), [index.html](app/static/index.html#L251), [style.css](app/static/style.css#L482-L495), [style.css](app/static/style.css#L815-L819)

Tab switching completes the rendering model: all five panels exist in the DOM simultaneously, and the navigation handler simply toggles `active` classes — hidden panels cost nothing because their canvases only repaint when their specific API call completes. Startup work is limited to two fetches (`loadStatus()` for the hardware pills and `loadBenchmarks()` for the figure gallery), leaving every heavy visualization lazy until the user acts.

Sources: [app.js](app/static/app.js#L10-L17), [app.js](app/static/app.js#L627-L628), [style.css](app/static/style.css#L167-L173)

## Where to Go Next

You have now seen how raw model outputs become pixels without a single external library. To continue through the Serving and Interface section, read [FastAPI Workbench Server](24-fastapi-workbench-server) for the server lifecycle that mounts these static files, then [REST API Contract](26-rest-api-contract) for the full endpoint schemas referenced above. For the science the canvases visualize, see [Integrated Gradients Attribution](18-integrated-gradients-attribution) and [In-Silico Knockout Engine](19-in-silico-knockout-engine); for a user-level walkthrough of the five tabs, return to [Web Workbench Tour](3-web-workbench-tour), and to verify this frontend end-to-end, see [Testing Strategy](30-testing-strategy).
