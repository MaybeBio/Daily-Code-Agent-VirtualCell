

This page explains how spaGFM converts single-cell AnnData objects into `torch_geometric.data.Data` graphs — the canonical input format consumed by both the zero-shot inference pipeline and the fine-tuning system. The conversion is implemented across four utility modules: `data_build.py` (feature preparation and orchestration), `graph_build.py` (spatial topology assembly), `pyg_graph.py` (lazy graph materialization), and `CLI_adata2pyg.py` (a batch fine-tuning pathway). Understanding this layer is essential because every downstream stage — random walk sampling, transformer encoding, and embedding extraction — operates exclusively on the PyG `Data` contract established here.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L1-L10), [graph_build.py](spaGFM/stRoamer/utils/graph_build.py#L1-L7), [pyg_graph.py](spaGFM/stRoamer/utils/pyg_graph.py#L1-L4), [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L1-L17)

## Two Conversion Pathways at a Glance

spaGFM deliberately maintains **two distinct conversion pathways** that converge on the same PyG `Data` output. The first is an *embedding-driven in-memory pathway*: `initial_pyG_graph` runs optional preprocessing, computes cell embeddings with a foundation model (scGPT or scConcept), builds the spatial edge index, and stores a lightweight *graph recipe* inside `adata.uns['pyG_graph']` — the actual `Data` object is materialized later by `data_from_adata_pyg_graph`. The second is a *batch serialization pathway*: the CLI (`CLI_adata2pyg.py`) and `build_training_data` read `.h5ad` files from disk, attach the graph, and persist materialized `Data` objects as `.pt` files that training pipelines load directly.

```mermaid
flowchart TB
    subgraph INPUT["AnnData Input"]
        X["adata.X / adata.layers<br/>(expression matrix)"]
        OBSM_SPATIAL["adata.obsm['spatial']<br/>(coordinates)"]
    end

    subgraph PREP["Feature Preparation — data_build.py"]
        PRE["_preprocess_adata<br/>filter → normalize_total → log1p → HVG"]
        EMB["Foundation-model embedding<br/>scGPT / scConcept → obsm"]
    end

    subgraph TOPO["Topology Assembly — graph_build.py"]
        DEL["Delaunay triangulation"]
        FILT["filter_edge<br/>(log-normal quantile)"]
        EI["edge_index_from_delaunay<br/>(undirected edge tensor)"]
    end

    subgraph STORE["Two Storage Formats"]
        UNS["adata.uns['pyG_graph']<br/>{edge_index, x_key}"]
        PT[".pt file<br/>(materialized Data)"]
    end

    D["torch_geometric.data.Data<br/>x = cell features<br/>edge_index = spatial edges"]

    X --> PRE --> EMB
    OBSM_SPATIAL --> DEL --> FILT --> EI
    EMB --> UNS
    EI --> UNS
    EMB --> PT
    EI --> PT
    UNS -->|"pyg_graph.py<br/>lazy materialization"| D
    PT -->|"torch.load"| D
```

The two pathways differ primarily in *where node features come from* and *whether supervision metadata is attached*. The in-memory pathway derives features from a foundation-model embedding computed on the fly, while the batch pathway assumes features already exist in `adata.obsm` under a user-supplied key (`--repr-key`) and additionally encodes labels, assignment masks, and field-of-view information for supervised tasks.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L280-L357), [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L147-L182), [training_build.py](spaGFM/stRoamer/utils/training_build.py#L13-L78)

| Aspect | In-memory pathway (uns recipe) | Batch pathway (CLI / build_training_data) |
|---|---|---|
| Entry function | `initial_pyG_graph` | `build_graph_from_adata` / `build_training_data` |
| Node features | `obsm['X_scGPT']` or `obsm['X_scConcept']` computed internally | Precomputed `adata.obsm[repr_key]` |
| Topology | Delaunay + log-normal edge filter (threshold 0.99) | Delaunay + log-normal edge filter (threshold 0.99) |
| Supervision metadata | None (unsupervised) | `niche`, `y`, `label_mapping`, `is_assigned`, optional `fov`/`pos` |
| Storage | `adata.uns['pyG_graph']` dict inside `.h5ad` | Standalone `.pt` file via `torch.save` |
| Materialization | Deferred to `data_from_adata_pyg_graph` | Immediate at save time |
| Primary consumers | Zero-shot inference (`run_inference.py`) | `RWDataset` pretraining, fine-tuning (`run_train_ft.py`) |

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L257-L271), [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L170-L182)

## The `adata.uns['pyG_graph']` Contract

The in-memory pathway never stores a PyG object inside the AnnData file. Instead, `initial_pyG_graph` writes a plain Python dictionary to `adata.uns['pyG_graph']` containing the edge index as a NumPy array and a *feature key* pointing into `adata.obsm`. Materialization is then a two-step resolution: `_graph_x_from_adata` looks up either an explicit `x` matrix or the `obsm[x_key]` features, raising a descriptive `KeyError` if the recipe demands a key the AnnData does not carry; `data_from_adata_pyg_graph` then validates that `edge_index` exists and assembles `Data(x=torch.float32 features, edge_index=torch.long edges)`, tagging the result with `data.x_key` for provenance.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L344-L357), [pyg_graph.py](spaGFM/stRoamer/utils/pyg_graph.py#L8-L18), [pyg_graph.py](spaGFM/stRoamer/utils/pyg_graph.py#L20-L37)

| Recipe key | Required | Meaning |
|---|---|---|
| `edge_index` | Yes | `[2, E]` NumPy array of undirected spatial edges |
| `x_key` | If `x` absent | `adata.obsm` key holding the `[N, d]` feature matrix |
| `x` | Optional | Explicit feature matrix stored directly in the recipe |

Sources: [pyg_graph.py](spaGFM/stRoamer/utils/pyg_graph.py#L20-L37)

On the consumer side, `graph_from_h5ad` in `run_inference.py` performs the same validation defensively — it checks that `pyG_graph` exists in `adata.uns`, that it is a dictionary, and that it carries `edge_index` plus either `x` or `x_key` before delegating to `data_from_adata_pyg_graph`. This means any `.h5ad` that has been through `initial_pyG_graph` is fully self-describing: opening it with scanpy and calling one function reconstructs a graph ready for inference, with zero re-embedding and zero re-triangulation.

> [!TIP]
> Storing the recipe (NumPy edge index + feature *key*) instead of tensors keeps the `.h5ad` portable — h5ad cannot serialize PyTorch tensors natively, and referencing `obsm` by name means you can swap in a different feature matrix (e.g., re-embed with another model) without ever rebuilding the spatial topology.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L64-L73)

## Expression Matrix Preparation

When `preprocess=True`, `initial_pyG_graph` routes the AnnData through `_preprocess_adata`, which enforces a count-scale starting point before standard scanpy normalization. Input resolution follows a strict priority: an explicit `counts_layer`, then `adata.layers['counts']`, then `adata.layers['raw_counts']`, and finally `adata.X` itself. If the loader must fall back to `adata.X`, the heuristic `_to_count_scale` first classifies the matrix — `_is_count_like` checks that nonzero values are near-integers, `_is_log1p_like` checks magnitude ceilings and non-integrality, and `_has_unit_gene_std` detects already-scaled data using `adata.var['mean']` and `adata.var['std']` — and inverts scaled log1p back to raw counts via `expm1`. Only then are cells filtered (`min_counts=10`), genes filtered (`min_cells=5`), library sizes normalized, log1p-transformed, and the top 5,000 highly variable genes (seurat flavor) retained.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L214-L255), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L153-L189), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L191-L211)

| Parameter | Default | Role in conversion |
|---|---|---|
| `min_counts` | 10 | Drops cells with fewer total counts |
| `min_cells` | 5 | Drops genes detected in fewer cells |
| `n_top_genes` | 5000 | HVG retention (skipped if `None`) |
| `counts_layer` | `None` | Explicit counts layer, overriding all inference |
| `threshold` | 0.99 | Log-normal quantile for Delaunay edge filtering |

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L280-L292)

The rationale for this aggressive scale detection is reproducibility: the model expects the same normalize-total → log1p distribution seen during pretraining, so silently accepting a scaled matrix as if it were counts would corrupt every node feature. If no interpretation succeeds, `_to_count_scale` raises a `ValueError` instructing you to supply raw counts explicitly. The detailed mathematics of scale detection and inversion are covered in [Expression Matrix Scale Normalization](14-expression-matrix-scale-normalization).

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L185-L189)

## Foundation-Model Feature Embedding

`initial_pyG_graph` dispatches on the checkpoint directory name: any path containing `scGPT` invokes `scgpt.tasks.embed_data`, writing cell embeddings to `adata.obsm['X_scGPT']`; any path containing `scConcept` instantiates a `scConcept` model, maps gene symbols to species-aware gene IDs (`adata.var['gene_id']`, defaulting to `hsapiens`), extracts embeddings into `adata.obsm['X_scConcept']`, and falls back to a model-name-based config load if direct checkpoint paths fail. Gene column handling is flexible — if `gene_col` is absent from `adata.var`, the function materializes it from `var_names`, and with `gene_col_case_sensitive=False` all gene identifiers are uppercased for cross-dataset consistency. The chosen embedding key (`feature_key`) is exactly what gets recorded as `x_key` in the graph recipe, closing the loop between feature computation and lazy materialization.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L280-L357)

Both branches seed the RNG with a fixed value (`set_seed(12345)`) before embedding, so the same AnnData and checkpoint reproduce identical node features across runs — a property the inference tutorials rely on for deterministic zero-shot outputs. An unsupported `model_dir` fails fast with a `ValueError` naming the two accepted model families.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L309-L353)

## Spatial Graph Assembly and Serialization

Topology construction is deliberately thin at this layer: `build_delaunay_edge_index` reads coordinates from `adata.obsm['spatial']` (standardized beforehand by `_standardize_spatial_adata`, which synthesizes that key from `obs` columns `coord_x`/`coord_y` if missing), runs `scipy.spatial.Delaunay`, applies `filter_edge` with a 0.99 log-normal quantile to remove spurious long-range edges, and converts surviving simplices into an undirected, coalesced `edge_index` tensor via `edge_index_from_delaunay`. The final assembly step, `pyg_obj`, is a one-line `Data(x, edge_index)` constructor — all geometric complexity is delegated to [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction).

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L257-L271), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L12-L20), [graph_build.py](spaGFM/stRoamer/utils/graph_build.py#L57-L71)

The batch pathway mirrors this topology logic but adds a supervision layer. `build_graph_from_adata` in the CLI validates that `label_key` exists in `adata.obs` and `repr_key` in `adata.obsm`, checks spatial coordinates (2-D array, row count matching `n_obs`, at least three points required for triangulation), then attaches encoded labels to the graph: numeric labels are integer-coded directly, categorical labels through `pd.Categorical`, and a human-readable `label_mapping` dict is preserved. Two fields make supervised training robust — `graph.y` mirrors `graph.niche` for standard PyG loss APIs, and `graph.is_assigned` is a boolean mask marking every cell whose label differs from the sentinel value `UNASSIGNED`.

Sources: [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L109-L182)

| `.pt` graph attribute | Type | Meaning |
|---|---|---|
| `x` | `float32 [N, d]` | Node features from `obsm[repr_key]` |
| `edge_index` | `int64 [2, E]` | Undirected Delaunay edges |
| `niche` / `y` | `int64 [N]` | Encoded node labels |
| `label_mapping` | `dict[int, str]` | Code → original label string |
| `is_assigned` | `bool [N]` | `label != UNASSIGNED` mask |
| `fov`, `pos` | `int64 [N]`, `float32 [N, 2]` | Field-of-view IDs and coordinates (when `--fov-key` given) |
| `source_label_key`, `source_repr_key` | `str` | Provenance back to AnnData keys |

Sources: [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L20-L87), [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L170-L182)

> [!TIP]
> When you pass `--fov-key`, the CLI additionally stores `graph.fov` and `graph.pos` — these fields exist specifically so downstream code can split train/val graphs by field of view rather than by random cells, preventing leakage between spatially overlapping slides during fine-tuning.

The two authoring modules that produce these artifacts are `CLI_adata2pyg.py` (standalone, label-aware, for fine-tuning data) and `training_build.py::build_training_data` (looping over a directory of `.h5ad` files, running the full `initial_pyG_graph` embedding pipeline per file, then saving each materialized graph as `<stem>.pt` with resume support and duplicate-name detection). The module interaction is summarized below.

Sources: [CLI_adata2pyg.py](spaGFM/stRoamer/utils/CLI_adata2pyg.py#L190-L223), [training_build.py](spaGFM/stRoamer/utils/training_build.py#L13-L78)

```mermaid
flowchart LR
    subgraph AUTH["Graph authors"]
        IB["training_build.py<br/>build_training_data"]
        CLI["CLI_adata2pyg.py<br/>build_graph_from_adata"]
    end
    subgraph CORE["Core conversion modules"]
        DB["data_build.py<br/>initial_pyG_graph<br/>_preprocess_adata"]
        GB["graph_build.py<br/>filter_edge<br/>edge_index_from_delaunay<br/>pyg_obj"]
        PG["pyg_graph.py<br/>data_from_adata_pyg_graph"]
    end
    subgraph CONS["Graph consumers"]
        RI["run_inference.py<br/>graph_from_h5ad / load_graph_inputs"]
        DS["dataloader.py<br/>RWDataset (*.pt)"]
        FT["run_train_ft.py<br/>graph + get_patterns"]
    end
    IB --> DB --> GB
    CLI --> GB
    IB --> PG
    RI --> PG
    RI --> DS
    FT --> RI
```

Sources: [training_build.py](spaGFM/stRoamer/utils/training_build.py#L1-L10), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L9-L12), [dataloader.py](spaGFM/stRoamer/utils/dataloader.py#L8-L10)

## Downstream Consumers and the Node-Order Contract

Graph loading at inference time is format-polymorphic: `load_graph_inputs` accepts `.h5ad` paths (loading AnnData, then materializing from the uns recipe), `.pt` files (plain `torch.load`), and lists/tuples of either, returning `(graph, path, adata)` triples where `adata` is `None` for pre-serialized graphs. This is the single entry point through which the zero-shot CLI feeds graphs into `inference_helper`, which immediately generates random-walk `patterns` from the graph before model forward passes.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L86-L99), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L15-L25)

The most important invariant established at conversion time is **row-order preservation**: node `i` in `Data.x` corresponds to cell `i` in the original AnnData, and random-walk patterns are indexed against the same node ordering. `inference.py` explicitly validates `graph.x.size(0) == pattern.size(1)` and raises a dimension-mismatch `ValueError` otherwise, while `attach_h5ad_embeddings` checks embedding row counts against `adata.n_obs` before writing results back to `adata.obsm['X_node_emb_wl_<L>']` and `adata.obsm['X_subgraph_emb_wl_<L>']`. Consequently, never reorder cells between `initial_pyG_graph` and inference — the entire pipeline assumes a stable cell ordering from conversion through embedding extraction.

Sources: [inference.py](spaGFM/stRoamer/inference/inference.py#L30-L39), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L116-L128)

On the training side, `RWDataset` discovers pre-converted graphs by globbing `*.pt` files under its `root` directory — meaning anything produced by `build_training_data` or the CLI is immediately consumable without further configuration — and `run_ft` accepts a materialized graph plus its random-walk patterns directly, so fine-tuning inherits the exact same `Data` contract established by this conversion layer.

Sources: [dataloader.py](spaGFM/stRoamer/utils/dataloader.py#L68-L70), [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L27-L41)

## Where to Go Next

Having understood how AnnData becomes a PyG graph, natural next steps deepen each stage of this pipeline: [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction) details the triangulation and log-normal edge-filtering math that `build_delaunay_edge_index` delegates to; [Expression Matrix Scale Normalization](14-expression-matrix-scale-normalization) expands on the count-scale detection heuristics summarized above; [Random Walk Pattern Sampling](13-random-walk-pattern-sampling) explains how the resulting `edge_index` becomes the walk patterns consumed by the transformer. For hands-on usage, the [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial) and [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial) demonstrate both pathways end to end, while [Data Splitting Strategies](17-data-splitting-strategies) shows how the CLI's `fov`/`is_assigned` fields drive leakage-safe splits, and [Command-Line Tools Reference](21-command-line-tools-reference) documents every flag of `CLI_adata2pyg.py`.