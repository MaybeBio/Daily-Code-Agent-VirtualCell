

Expression matrices arrive at spaGFM in unpredictable states: raw UMI counts, log1p-transformed library-normalized values, or fully z-scored log1p data. Since the gene-embedding backbone (scGPT / scConcept) and the downstream graph construction assume a **canonical expression scale**, the pipeline must first detect what scale the input is in, reconstruct raw counts if necessary, and then re-normalize everything to one standard representation. This page explains the detection heuristics, the inversion ladder, and the canonical normalization sequence implemented in `utils/data_build.py`, which is shared by both the pretraining data builder and the zero-shot inference entry point.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L1-L358), [training_build.py](spaGFM/stRoamer/utils/training_build.py#L54-L69)

## Why Scale Normalization Exists: The Two-Scale Problem

The module solves a two-sided problem. On the **input side**, AnnData objects carry expression in `adata.X`, but there is no universal contract for what that matrix contains — some datasets ship raw counts, others ship processed values from a previous Scanpy workflow. On the **output side**, quality filtering (`min_counts`, `min_cells`) is only statistically meaningful on count-scale data, and library-size normalization must be applied to counts to remove sequencing-depth effects before embedding. The normalization stage is therefore a **gatekeeper**: it activates only when `initial_pyG_graph(..., preprocess=True)` is set, and its output (`adata.X` on the canonical log1p scale) is what gets handed to the gene-embedding model that becomes graph node features.

```mermaid
flowchart LR
    A["Input AnnData<br/>(unknown scale)"] --> B{"preprocess<br/>flag?"}
    B -- "False" --> F["adata.X passed<br/>to embedding as-is"]
    B -- "True" --> C["Scale detection<br/>count-like / log1p-like / z-scored"]
    C --> D["Scale inversion<br/>→ raw counts"]
    D --> E["Quality filtering<br/>min_counts / min_cells"]
    E --> G["Canonical renormalization<br/>normalize_total + log1p"]
    G --> H["HVG selection<br/>(seurat flavor)"]
    H --> I["Gene-embedding model<br/>→ node features"]
```

Reading the diagram: the left branch shows the pass-through behavior used by the tutorial demo data (already preprocessed upstream); the right branch is the normalization pipeline documented below. Everything from "Scale detection" to "HVG selection" lives inside `_preprocess_adata`.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L287-L294), [tutorials/01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L186-L198)

## Counts Source Precedence

Before any detection logic runs, `_preprocess_adata` decides *which matrix* to treat as the authoritative counts. The selection order is explicit and deterministic: a user-supplied `counts_layer` name wins; otherwise the pipeline looks for a layer literally named `"counts"`, then `"raw_counts"`; only if none of these exist does it fall back to `adata.X` and enter the detection-and-inversion path. This precedence means you can skip heuristic inference entirely by naming your layer correctly — the safest input contract.

| Priority | Source | Behavior |
|---|---|---|
| 1 | `counts_layer` argument | Must exist in `adata.layers`, else `KeyError` |
| 2 | `layers["counts"]` | Used automatically if present |
| 3 | `layers["raw_counts"]` | Fallback layer name |
| 4 | `adata.X` | Triggers scale detection + inversion |

The fallback path is guarded by validation: the matrix must be numeric, contain only finite values, and have no negative entries — violations raise `TypeError` or `ValueError` immediately rather than silently producing corrupted counts.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L192-L207), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L28-L57)

## Scale Detection Heuristics

When `adata.X` is not a known counts layer, three independent heuristics classify its scale. They exploit statistical fingerprints that each transformation leaves behind:

| Heuristic | Function | Signal | Inferred Scale |
|---|---|---|---|
| Integer fingerprint | `_is_count_like` | All non-zero values ≈ integers (atol `1e-6`) and non-negative | Raw counts |
| Magnitude ceiling | `_is_log1p_like` | Max value ≤ 30.0, non-integer values (or `"log1p"` in `adata.uns`) | log1p-normalized |
| Unit variance check | `_has_unit_gene_std` | Median per-gene std ∈ [0.8, 1.2] | Z-scored log1p |

Two implementation details matter for large datasets. First, `_nonzero_values` caps its statistical sample at 100,000 values via strided subsampling, so detection is O(1)-bounded regardless of matrix size. Second, `_var_array` reads optional `adata.var["std"]` and `adata.var["mean"]` columns — these are the per-gene statistics Scanpy stores during `sc.pp.scale`, and they are what make exact inversion possible; if absent, malformed, or non-finite, inversion degrades gracefully.

> [!TIP]
> The integer-fingerprint check uses `np.allclose(values, np.rint(values), atol=1e-6)` on the sparse `.data` array — stored (non-zero) entries only. A count matrix that was saved after `normalize_total` *without* `log1p` would fail this check and be misclassified as log1p-like only if its max stays ≤ 30; very deep cells (>30k counts) break that ceiling and trigger a hard `ValueError`, which is the intended safety net.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L98-L151), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L112-L122)

## The Inversion Ladder: Reconstructing Raw Counts

`_to_count_scale` composes the heuristics into a prioritized decision ladder. The core insight is that z-scored log1p data (`(x - mean) / std`) can be *exactly* inverted back to log1p space by reversing the arithmetic — `x * std` (then `+ mean` if the offset was applied) — and log1p space can be inverted to counts via `expm1`. The ladder tries the cheapest, most confident inversions first and only raises an error when every hypothesis fails:

```mermaid
flowchart TD
    A["Incoming matrix"] --> B{"count-like?"}
    B -- Yes --> R["Return as-is<br/>(already counts)"]
    B -- No --> C{"var std/mean available<br/>AND unit gene std?"}
    C -- Yes --> D["x * std → log1p-like?"]
    D -- Yes --> E["expm1 → counts"]
    D -- No --> F["x * std + mean → log1p-like?"]
    F -- Yes --> E
    C -- "No" --> G{"already log1p-like?"}
    G -- Yes --> E
    G -- No --> H["x * std (no std check) → log1p-like?"]
    H -- Yes --> E
    H -- No --> I["x * std + mean → log1p-like?"]
    I -- Yes --> E
    I -- No --> X["ValueError:<br/>'Provide raw counts with<br/>counts_layer / layers[counts] /<br/>layers[raw_counts]'"]
```

The error message at the bottom of the ladder is the pipeline's documented contract: if your data is on a scale the heuristics cannot recognize (e.g., normalized-but-not-logged, or scaled without stored statistics), you must supply counts through one of the three layer names. All sparse operations in the ladder are sparse-preserving — `_scale_genes` uses `matrix.multiply(scale)` on CSR data, densifying only when a dense `mean` offset must be added, and `_expm1_matrix` transforms `matrix.data` in place followed by `eliminate_zeros()` to re-tighten sparsity after exponentiation (values that were tiny before can round to zero after `expm1`).

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L153-L189), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L67-L86)

## Canonical Re-Normalization

Once the matrix is verified to be on count scale, `_preprocess_adata` applies the canonical Scanpy sequence that defines spaGFM's internal expression representation. Filtering runs first — on counts, where `min_counts=10` and `min_cells=5` have their intended statistical meaning — then the surviving counts are snapshotted into `layers["counts"]`, any stale `uns["log1p"]` record is cleared, and the scale transformation itself runs: `sc.pp.normalize_total` followed by `sc.pp.log1p`.

The `normalize_total` call uses Scanpy's default behavior (`target_sum=None`), which scales every cell to the **median total count across cells** rather than a fixed 10,000 or 1e6 target. This makes the canonical scale adaptive to each dataset's typical sequencing depth, avoiding the extreme compression that a fixed large target would impose on shallow spatial assays like CosMx. Finally, if the gene count exceeds `n_top_genes=5000`, Highly Variable Gene selection (seurat flavor) trims the matrix — the final `adata.X` therefore has shape `(n_cells, ≤5000)` on the adaptive-median + log1p scale.

| Step | Function | Default | Purpose |
|---|---|---|---|
| Cell QC | `filter_cells` | `min_counts=10` | Drop empty/low-content cells |
| Gene QC | `filter_genes` | `min_cells=5` | Drop genes detected in too few cells |
| Counts snapshot | `layers["counts"]` | — | Preserve untransformed values |
| Depth scaling | `normalize_total` | `target_sum=None` → per-dataset median | Remove library-size effects |
| Compression | `log1p` | — | Stabilize variance, compress dynamic range |
| Feature trim | `highly_variable_genes` | `n_top_genes=5000`, seurat flavor | Bound embedding dimensionality |

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L210-L251), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L234-L249)

## Pipeline Position and Module Interaction

Scale normalization sits at the head of the data pipeline, and its output flows through exactly one path — there is no second normalization downstream. The module interaction below traces a pretraining or zero-shot request end to end:

```mermaid
flowchart TB
    subgraph Entry["Entry points"]
        T["build_training_data<br/>(training_build.py)"]
        Z["initial_pyG_graph<br/>(zero-shot / tutorial)"]
    end
    T -->|"preprocess flag,<br/>min_counts, min_cells,<br/>counts_layer, n_top_genes"| P["initial_pyG_graph"]
    Z --> P
    P -->|"preprocess=True"| N["_preprocess_adata<br/>(scale detection → counts →<br/>filter → normalize_total → log1p → HVG)"]
    P -->|"preprocess=False"| X["adata.X untouched"]
    N --> E["scGPT / scConcept<br/>gene embeddings"]
    X --> E
    E --> G["Delaunay edge_index<br/>+ uns['pyG_graph']"]
    G --> PYG["data_from_adata_pyg_graph<br/>(no further scaling — Data.x = float cast)"]
```

The right-hand branch deserves emphasis for developers integrating their own data: `data_from_adata_pyg_graph` performs only a dtype cast (`torch.float`) — it never rescales `x`. Likewise, the **fine-tuning data path bypasses this entire module**: `CLI_adata2pyg.py` requires a pre-computed representation via `--repr-key` in `adata.obsm` and builds only the spatial graph. In other words, scale normalization is a property of the *pretraining/zero-shot* feature pipeline, not of fine-tuning inputs.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L276-L357), [training_build.py](spaGFM/stRoamer/utils/training_build.py#L54-L69), [pyg_graph.py](spaGFM/stRoamer/utils/pyg_graph.py#L25-L36), [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L34-L38)

## Choosing Your Input Format

Because the pipeline supports four input contracts with different reliability guarantees, the practical question is which one to use. The trade-off table summarizes the options:

| Input Format | Detection Cost | Failure Mode | Recommendation |
|---|---|---|---|
| `counts_layer="your_layer"` | None — explicit | `KeyError` if missing (loud, immediate) | **Best** for full control |
| `layers["counts"]` / `layers["raw_counts"]` | None — conventional naming | Silent use of wrong layer if both exist | Good; follow conventions |
| `adata.X` = raw counts | Integer check (cheap) | None for true counts | Fine — most spatial exporters ship counts |
| `adata.X` = log1p / z-scored | Subsampled heuristics | `ValueError` only when inversion hypotheses all fail | Works, but slower and heuristic |

One operational nuance from the official tutorial: the CosMx demo calls `initial_pyG_graph` **without** `preprocess=True`, so its h5ad files arrive already normalized and flow directly into scGPT embedding. When adapting the tutorial to your own data, decide deliberately — either preprocess upstream yourself and keep the flag off, or ship raw counts and let `_preprocess_adata` own the entire scale contract.

> [!TIP]
> When preprocessing many h5ad files, remember that `normalize_total`'s median-depth target is computed *per dataset*. Preprocessing each replicate separately is therefore the intended behavior for multi-sample studies — batching samples into one AnnData would couple their depth normalization and shift every cell off the per-slide median.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L210-L251), [tutorials/01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L186-L198)

## Continuing the Data Pipeline Journey

Scale normalization is the second stop in the Data Pipeline section. To see what happens to the normalized matrix next, or how the spatial context is layered on, follow the catalog order:

- Understand how the normalized AnnData becomes a graph object: [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion)
- See how spatial neighbors are computed on the standardized `obsm["spatial"]` coordinates: [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-conversion)
- Follow how graph nodes with these features are serialized into model inputs: [Random Walk Pattern Sampling](13-random-watch-pattern-sampling) via [Random Walk Pattern Sampling](13-random-walk-pattern-sampling)
- Review where the embeddings produced from this pipeline are consumed: [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction)