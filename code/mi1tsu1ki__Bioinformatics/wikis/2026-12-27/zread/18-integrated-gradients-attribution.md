

This page documents the **Integrated Gradients (IG) attribution engine** — the first of the three biological interpretability mechanisms in `scbridge_fm/interpret.py` (alongside In-Silico Knockout and Open-Set Discovery, covered by their own catalog pages). Here you will learn how per-gene attributions are computed against a cell-type classification logit, how they are fused with the model's final-layer CLS attention, how the ranked genes are quantitatively validated against a curated canonical marker knowledge base, and how the whole chain is exposed end-to-end from a Python pipeline through a REST endpoint to the web workbench.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L1-L18), [pipeline.py](src/scbridge_fm/pipeline.py#L17-L21)

## Position in the Interpretability Stack

Attribution in scBridge-FM is not a post-hoc visualization layer bolted onto the model — it is a **first-class evaluation instrument**. The module imports the `ScBridgeFM` model directly and differentiates through its classification forward pass, then cross-checks the resulting gene rankings against the canonical marker knowledge base. The data flow forms a closed verification loop: the model's own decision path produces the attribution, and an independent, hand-curated biological oracle judges whether the attribution recovered known driver genes.

```mermaid
flowchart LR
    A["Expression matrix\n(n_cells × n_genes)"] --> B["compute_integrated_gradients_scbridge"]
    B -->|"scaled inputs × α"| C["model.forward_classify\n(return_cls_attn=False)"]
    C --> D["∂ logits[target_class] / ∂ x"]
    D --> E["IG = x · mean(∇) · ReLU"]
    B -->|"original inputs, no_grad"| F["model.forward_classify\n(return_cls_attn=True)"]
    F --> G["Final-layer CLS attention\n(B, G)"]
    E --> H["Blend 0.75·IG + 0.25·Attn\n(max-normalized)"]
    G --> H
    H --> I["Top-K gene ranking"]
    I --> J["compute_marker_hit_rate\nvs. CANONICAL_MARKERS"]
    I --> K["REST /api/attribute\nand fig5 output"]
```

Sources: [interpret.py](src/scbridge_fm/interpret.py#L15-L17), [model.py](src/scbridge_fm/model.py#L435-L464), [markers.py](src/scbridge_fm/markers.py#L12-L81)

## The Attribution Algorithm: Zero-Baseline Integrated Gradients

The core function `compute_integrated_gradients_scbridge(model, expr_batch, target_class, device, steps=12, batch_size=32)` implements the discrete Integrated Gradients approximation. Integrated Gradients satisfies the axiomatic property that attributions sum to the difference between the score at the input and the score at a baseline; here the **baseline is implicitly the zero vector** — the input is linearly interpolated as `scaled = sub * alpha` for `alpha ∈ linspace(1/steps, 1.0, steps)`, so the interpolation path runs from the origin to the actual expression vector. Each scaled input is detached, marked `requires_grad_(True)`, pushed through `model.forward_classify`, and the scalar score `logits[:, target_class].sum()` (summed over the batch purely for gradient-efficiency; per-cell gradients are unchanged by summation) is differentiated back to the input.

The per-cell attribution is then assembled as `ig = (sub * (grad_sum / steps)).clamp(min=0.0)` — the classic **input × averaged-gradient** product with a ReLU-style clamp that retains only positive (expression-supporting) attributions. The clamp is a deliberate biological choice: for cell-type identification, up-regulated driver genes are the signal of interest, so negative attributions are discarded rather than reported. Accumulation runs cell-batch by cell-batch (`batch_size=32` default), gradients are accumulated across all `steps` alphas into a single `grad_sum` tensor, and the function returns two per-gene vectors averaged over cells: `ig_mean` (float64 accumulation cast to float32) and `attn_mean` (see next section).

| Parameter | Default | Role |
|---|---|---|
| `model` | — | Trained `ScBridgeFM` with an initialized classifier head |
| `expr_batch` | — | `(n_cells, n_genes)` float expression matrix |
| `target_class` | — | Class index whose logit defines the attribution target |
| `steps` | `12` | Number of Riemann-sum interpolation points |
| `batch_size` | `32` | Cell batch size for the forward/backward loop |

Sources: [interpret.py](src/scbridge_fm/interpret.py#L20-L58), [interpret.py](src/scbridge_fm/interpret.py#L34-L48)

> [!TIP]
> Note the `linspace` starts at `1/steps`, **not** 0 — the exact zero point is deliberately excluded from the Riemann sum. Since the baseline gradient at the origin carries no signal about the trained decision boundary, skipping it avoids wasting a forward/backward pass while the path integral remains an unbiased approximation of the true IG integral.

## The Complementary Attention Signal

Alongside gradients, the engine extracts a second, architecture-native evidence channel: the **final-layer CLS attention**. The model's `encode_tokens` prepends a learnable `[CELL]` CLS token to the gene-token sequence (`torch.cat([cls, gene_tokens], dim=1)`) and, when `return_cls_attn=True`, requests attention output **only from the last transformer block** (`want_attn = return_cls_attn and (idx == n_layers - 1)`). Because gene outputs are sliced as `x[:, 1:, :]`, the returned attention maps cleanly onto the gene axis with shape `(B, G)` — a per-cell distribution of "which genes did the cell-summary token look at last".

This is collected in a `torch.no_grad()` pass per batch immediately after the gradient loop (`out_a["cls_attn"]` summed over cells, then averaged across all cells at the end). The design is defensive: if the model does not expose attention (`cls_attn is None`), `attn_accum` simply stays zero and the downstream fusion degrades gracefully to pure IG. The `(B, G)` contract is enforced by `tests/test_core.py`, which asserts `out_cls["cls_attn"].shape == (8, n_genes)` on a synthetic 64-gene configuration.

Sources: [model.py](src/scbridge_fm/model.py#L388-L419), [interpret.py](src/scbridge_fm/interpret.py#L51-L58), [test_core.py](tests/test_core.py#L63-L68)

## Score Fusion: 0.75 Gradient × 0.25 Attention

Both evidence channels are **max-normalized** (`ig / (ig.max() + 1e-8)`, `attn / (attn.max() + 1e-8)`) and blended with fixed weights: `combined = 0.75 * ig_n + 0.25 * at_n`. This identical blend appears in exactly two places — the batch evaluation suite and the live serving pipeline — so offline benchmarks and interactive API responses rank genes by the same criterion. Max-normalization makes the fusion scale-free (each channel contributes by relative rank structure, not absolute magnitude), and the 3:1 weighting declares gradients the primary evidence with attention as a tie-breaker that captures structural saliency the gradient path may under-weight.

The identical fusion logic exists for the **baseline MLP comparator**: `compute_input_grad_mlp` computes single-point Input×Gradient (`(x * grads).clamp(min=0.0).mean(dim=0)`) for the non-transformer baseline. Its explicit purpose, per the docstring, is *"quantitative Marker Hit Rate comparison"* — i.e., the ablation question "does the foundation model's IG + attention attribution recover canonical markers better than a flat MLP's input-gradient?" is answered with one function call inside the experiment suite.

| Attribution method | Interpolation | Clamp | Averaging | Consumer |
|---|---|---|---|---|
| `compute_integrated_gradients_scbridge` | `steps`-point path integral | ReLU (≥ 0) | Mean over cells | scBridge-FM rankings |
| `compute_input_grad_mlp` | Single point (α = 1) | ReLU (≥ 0) | Mean over cells | Baseline MLP Hit Rate comparison |

Sources: [interpret.py](src/scbridge_fm/interpret.py#L99-L107), [pipeline.py](src/scbridge_fm/pipeline.py#L230-L234), [interpret.py](src/scbridge_fm/interpret.py#L61-L74)

## Quantitative Validation: Marker Hit Rate@K

Raw attribution scores prove nothing about biological correctness — validation comes from `evaluate_marker_attribution_suite`, which iterates over every cell class, samples up to `max_cells_per_class=48` cells, runs the IG + attention fusion with `steps=10` and `batch_size=24`, ranks the **top-15** genes, and scores them against the canonical marker knowledge base via `compute_marker_hit_rate(top_k=10)`. Each canonical set (e.g., `"beta": ["INS", "IAPP", "MAFA", "PDX1", ...]`, `"cd14+ monocytes": ["CD14", "LYZ", "S100A8", ...]`) is a hand-curated, case-normalized gene list covering pancreas, immune/ PBMC, lung, pan-cancer myeloid, and CNS lineages.

The hit-rate scorer is intentionally simple and deterministic: case-fold the top genes, intersect with the canonical set, and report four numbers — `hit_count`, `hit_rate` (hits normalized by `min(top_k, |canonical|)` to prevent small marker sets from inflating the score), `hit_any`, and `precision_at_k`. The suite then aggregates across classes into four headline metrics:

| Metric | Meaning |
|---|---|
| `mean_marker_hit_rate` | Mean Hit Rate@10 across classes that have a knowledge-base entry |
| `any_marker_hit_ratio` | Fraction of classes recovering **at least one** canonical marker |
| `mean_precision_at_k` | Mean fraction of the top-10 list that is canonical |
| `evaluated_classes_with_kb` | Number of classes that could be scored (have non-empty canonical sets) |

The per-class payload preserves full auditability: every top gene carries its fused score and an `is_canonical` boolean, plus the raw `marker_validation` block — so any single claim in the aggregated metrics can be traced back to an individual gene ranking. This entire result is persisted under the `marker_attribution` key of `outputs/summary/experiment_summary.json` by the master experiment suite, and visualized as `fig5_marker_attribution_and_dotplot.png`.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L77-L136), [markers.py](src/scbridge_fm/markers.py#L141-L161), [run_experiments.py](scripts/run_experiments.py#L40-L71)

## Serving Path: Pipeline Facade and REST Endpoint

The interactive path is `ScBridgePipeline.attribute_cell_type(h5ad_path, cell_type, dataset, tier, max_cells=32, top_k=15)`. Cell-group selection has a two-tier strategy: first, cells whose **ground-truth labels** match the requested type are selected from the aligned expression matrix; if none exist (e.g., an uploaded file with unknown labels), the pipeline **falls back to model-predicted membership** — it classifies the first 512 cells under `torch.no_grad()`, takes cells predicted as the target class, and finally degrades to the first `max_cells` cells. This guarantees the endpoint always returns an attribution rather than an empty result.

The output payload is richer than the batch suite: for each top-K gene it reports the fused `score`, the decomposed `ig_score` and `attn_score`, plus the cell-group's `mean_expr` and `pct_expressed` — allowing the client to distinguish "high attribution, high expression" driver genes from "high attribution, rare expression" ones — and finally attaches the same `marker_validation` block used offline. The FastAPI layer exposes this as **`POST /api/attribute`** with a typed `AttributeRequest` body; requests resolve to curated demo slices via `_resolve_demo_h5ad` (with raw-data fallbacks per dataset), and any pipeline exception is surfaced as an HTTP 400 with the original message.

| `AttributeRequest` field | Default | Constraint |
|---|---|---|
| `dataset` | `"hpancreas"` | Resolved via demo slice or raw fallback path |
| `cell_type` | required | Must exist in the checkpoint's `class_names`, else `ValueError` |
| `tier` | `None` | Checkpoint tier; `None` → hardware-aware auto-selection |
| `top_k` | `15` | Number of ranked genes returned |

```mermaid
sequenceDiagram
    participant UI as Web Workbench (Tab 2)
    participant API as POST /api/attribute
    participant Pipe as ScBridgePipeline
    participant IG as interpret.py
    participant KB as markers.py

    UI->>API: dataset, cell_type, tier, top_k
    API->>API: _resolve_demo_h5ad(dataset)
    API->>Pipe: attribute_cell_type(...)
    Pipe->>Pipe: get_model() (cached per dataset:tier)
    Pipe->>Pipe: align to vocab, select true-label cells
    alt no ground-truth cells
        Pipe->>Pipe: predict on first 512 cells, use predicted members
    end
    Pipe->>IG: compute_integrated_gradients_scbridge(steps=10)
    IG->>Pipe: (ig_mean, attn_mean)
    Pipe->>Pipe: 0.75·ig + 0.25·attn, top-K, mean_expr/pct_expressed
    Pipe->>KB: compute_marker_hit_rate(top_genes)
    Pipe-->>API: top_genes + marker_validation
    API-->>UI: JSON attribution report
```

![Marker attribution tab in the web workbench](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/docs/ui_tab2_markers.png?raw=true)

Sources: [pipeline.py](src/scbridge_fm/pipeline.py#L201-L258), [server.py](app/server.py#L66-L71), [server.py](app/server.py#L212-L224), [server.py](app/server.py#L88-L100)

## Runtime Cost and Numerical Notes

IG attribution is the most expensive operation in the interpretability suite because it requires **`steps` full forward + backward passes per cell batch**, in `model.eval()` mode with gradients enabled — deliberately outside any AMP context (in contrast, the knockout engine uses `amp_context`). All tensors are explicitly cast to `float32` (`torch.from_numpy(...).to(dtype=torch.float32)`), and accumulation into `float64` NumPy buffers avoids precision loss across many small batches. Total cost scales as `O(steps × n_cells × forward_cost)`; with the serving defaults (`steps=10`, `max_cells=32`) this is 10 forward/backward sweeps over 32 cells — fast enough for interactive use on the demo slices, while the offline suite's 48-cells-per-class × all-classes sweep remains a batch job executed once by the experiment pipeline. A subtle but consequential detail: `retain_graph=False` on every `autograd.grad` call means each alpha step frees its graph immediately, keeping peak memory bounded to a single scaled-input graph regardless of `steps`.

Sources: [interpret.py](src/scbridge_fm/interpret.py#L29-L49), [interpret.py](src/scbridge_fm/interpret.py#L37-L37), [pipeline.py](src/scbridge_fm/pipeline.py#L207-L230)

> [!TIP]
> Because the fused ranking is **max-normalized before blending**, adding or removing a single extreme-scoring gene reshapes the entire scale of that channel. If you extend the pipeline to conditional attribution (e.g., per-batch attributions), re-run the normalization inside each subset — reusing a global max would silently compress the blend toward whichever subset produced the largest IG value.

## Where the Results Live and What to Read Next

Measured attribution results land in three durable artifacts: the `marker_attribution` section of `outputs/summary/experiment_summary.json` (Hit Rate@10 suite output), the rendered `outputs/figures/fig5_marker_attribution_and_dotplot.png`, and the live JSON returned by `/api/attribute`. The ML comparator side of the story — how these Hit Rate numbers for scBridge-FM stack up against the MLP baseline and against the LLM naming track — is developed on the benchmarking pages. For the two sibling interpretability engines that share this module, continue with:

- [In-Silico Knockout Engine](19-in-silico-knockout-engine) — the perturbation-based counterpart: instead of *explaining* a prediction, it *tests* the attributed genes by removing them and measuring latent drift.
- [Canonical Marker Knowledge Base](21-canonical-marker-knowledge-base) — the validation oracle consumed by `compute_marker_hit_rate` and the offline GPTCelltype fallback.
- [Baseline Benchmark Protocol](15-baseline-benchmark-protocol) — where `compute_input_grad_mlp` results are compared quantitatively.
- [REST API Contract](26-rest-api-contract) — full request/response specification for `/api/attribute`.
- [Figures and Measured Results](29-figures-and-measured-results) — reproduction path for fig5 and the summary JSON.
