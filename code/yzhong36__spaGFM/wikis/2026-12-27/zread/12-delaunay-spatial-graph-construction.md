

Spatial transcriptomics data lives on a 2-D plane, but the transformer encoder that powers spaGFM consumes *graphs*. The Delaunay construction module is the deterministic bridge between the two worlds: it takes the pixel/cell coordinates stored in an `AnnData` object, triangulates them with `scipy.spatial.Delaunay`, prunes statistically improbable long edges with a log-normal quantile test, and emits a PyTorch Geometric `edge_index` tensor. This page explains the mathematical mechanism, the implementation details in `graph_build.py` and `data_build.py`, and the integration boundaries with the rest of the pipeline. For how these coordinates and expression matrices arrive at this stage in the first place, see [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion).

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L1-L71), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L253-L267)

## Why Delaunay Triangulation as the Spatial Prior

The stRoamer model treats each spatial spot as a graph node, so the choice of adjacency defines what "neighborhood" means biologically. Delaunay triangulation is the dual of the Voronoi tessellation: given a point set, it produces triangles such that no point lies inside the circumcircle of any triangle, yielding a planar graph where every spot connects to its natural geometric neighbors without requiring a hand-tuned radius or k parameter. The construction entry `build_delaunay_edge_index` reads `adata.obsm["spatial"]` and delegates to `scipy.spatial.Delaunay`, making triangulation a one-line, deterministic operation whose output depends only on the coordinate set.

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L253-L259)

Raw triangulation, however, over-connects tissue. Whenever a tissue section has holes, tears, or multiple separated fragments, Qhull happily spans those voids with extremely long triangles, connecting biologically unrelated regions. The pipeline therefore never uses the raw simplex set directly — every construction path routes through `filter_edge` before any edge tensor is materialized, which is the core architectural decision of this module.

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L256-L258), [CLI_adata2pyg.py](/spaGFM/stRoamer/utils/CLI_adata2pyg.py#L168-L170)

The resulting edge index is the substrate for everything downstream: the random-walk sampler reads `graph.edge_index` to produce neighborhood walk patterns, and inference validates that the pattern tensor's node dimension matches `graph.x.size(0)` — i.e., the model never re-derives adjacency, it only consumes what Delaunay construction produced.

Sources: [rw_sampler.py](/spaGFM/stRoamer/utils/rw_sampler.py#L11-L15), [inference.py](/spaGFM/stRoamer/inference/inference.py#L37-L44)

<mermaid>
flowchart TD
    A["AnnData<br/>adata.obsm['spatial']"] --> B["_standardize_spatial_adata<br/>coordinate normalization"]
    B --> C["scipy.spatial.Delaunay<br/>planar triangulation"]
    C --> D["filter_edge<br/>log-normal quantile pruning"]
    D --> E["edge_index_from_delaunay<br/>coalesce + to_undirected"]
    E --> F["PyG Data<br/>x = embeddings, edge_index"]
    F --> G["random-walk sampler<br/>get_patterns"]
    G --> H["stRoamer encoder"]
    style C fill:#e8f0fe
    style D fill:#e8f0fe
</mermaid>

## Coordinate Sourcing and Validation

Before triangulation, coordinates must exist under a known key. The in-memory helper `_standardize_spatial_adata` accepts two sources: if `adata.obsm["spatial"]` is absent, it stacks two columns from `adata.obs` (`coord_x`, `coord_y`) into that slot, raising a `ValueError` when neither source exists. This guarantees that every downstream consumer — `build_delaunay_edge_index`, embedding pipelines, CLI tooling — can rely on `adata.obsm["spatial"]` as the single canonical location.

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L12-L20)

The standalone CLI converter implements a stricter variant of the same contract in `spatial_coordinates`: it requires a 2-D coordinate array with at least two columns, a row count equal to `adata.n_obs`, and — importantly — a minimum of **three observations**, since a planar Delaunay triangulation is undefined for fewer points. It also slices `coords[:, :2]`, forcing a 2-D triangulation even if the obsm array carries more dimensions.

Sources: [CLI_adata2pyg.py](/spaGFM/stRoamer/utils/CLI_adata2pyg.py#L109-L126)

| Source | Mechanism | Dimensions enforced | Failure mode |
|---|---|---|---|
| `build_delaunay_edge_index` | reads `adata.obsm["spatial"]` as-is | none (scipy triangulates in N-D) | `KeyError` if key missing |
| `_standardize_spatial_adata` | backfills from `adata.obs[coord_x]`, `adata.obs[coord_y]` | implicit 2-D (two columns) | `ValueError` if columns absent |
| CLI `spatial_coordinates` | obsm key or two obs columns, then `coords[:, :2]` | explicit 2-D, ≥ 3 points | `ValueError`/`KeyError` per violation |

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L12-L20), [CLI_adata2pyg.py](/spaGFM/stRoamer/utils/CLI_adata2pyg.py#L109-L126)

> [!TIP]
> `build_delaunay_edge_index` passes the full `obsm["spatial"]` array to `Delaunay()` without slicing. A three-column coordinate array produces a 3-D triangulation of tetrahedra; `combinations(i, 2)` then yields six vertex pairs per simplex instead of three, silently densifying the graph. Pin your coordinates to two columns unless you explicitly intend volumetric adjacency.

## The Log-Normal Edge-Length Filter

`filter_edge` is the statistical heart of the module. Its problem statement: Delaunay graphs are complete over the convex hull of the tissue, so edge lengths follow a smooth distribution whose long tail corresponds to connections bridging tissue voids rather than genuine biological neighborhoods. The filter cuts that tail adaptively — no fixed micrometer threshold, no dataset-specific tuning.

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L9-L56)

The algorithm proceeds in three passes. The **first pass** iterates over every triangle and its three vertex pairs, using a set keyed on ordered index tuples to deduplicate shared edges while recording each unique edge's Euclidean length. The **second pass** fits a log-normal distribution: `log_mean` and `log_std` are the mean and standard deviation of `log(length)`, and the cutoff is computed as `stats.lognorm.ppf(threshold, s=log_std, scale=np.exp(log_mean))` — the *inverse CDF* of the fitted distribution. The **third pass** classifies every edge as small or large against this cutoff, then retains only simplices whose all three edges are small.

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L13-L55)

Because the cutoff is a quantile of the data's own length distribution, `threshold=0.99` (the default everywhere in the codebase) means approximately the longest 1% of Delaunay edges are expected to exceed the cutoff. The parameter is explicitly documented in the CLI as "Quantile threshold for Delaunay edge filtering," and it flows unchanged from `initial_pyG_graph` through `build_delaunay_edge_index` into `filter_edge`.

Sources: [CLI_adata2pyg.py](/spaGFM/stRoamer/utils/CLI_adata2pyg.py#L66-L71), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L253-L258)

<mermaid>
flowchart TD
    S["Collect unique edges<br/>from all simplices"] --> L1["Measure each length<br/>np.linalg.norm"]
    L1 --> L2["Fit log-normal<br/>log_mean, log_std of lengths"]
    L2 --> L3["Cutoff = lognorm.ppf(q)<br/>q = threshold (default 0.99)"]
    L3 --> C{"length < cutoff?"}
    C -- yes --> SM["small_edges set"]
    C -- no --> LG["large_edges set"]
    SM --> T{"All 3 edges of<br/>triangle small?"}
    T -- yes --> KEEP["keep simplex"]
    T -- no --> DROP["drop simplex"]
    KEEP --> EI["edge_index built from<br/>surviving simplices only"]
    DROP --> EI
</mermaid>

Note the granularities at work. Filtering is a *triangle-level* decision, not an edge-level one: any triangle touching even one long edge is discarded wholesale, and the final edge tensor is derived from the surviving simplices only. Additionally, `filter_edge` reassigns `delaunay_obj.simplices` in place and returns the mutated object — the input triangulation does not survive the call unmodified.

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L41-L56)

| Threshold value | Cutoff semantics | Practical effect |
|---|---|---|
| `0.99` (default) | 99th percentile of fitted length distribution | ~1% longest edges removed; long triangles collapse |
| Approaching `1.0` | Cutoff → +∞ | All edges classified small; graph approaches raw triangulation |
| Approaching `0.0` | Cutoff → −inf (tail of ppf) | Nearly all simplices dropped; `edge_index` can collapse toward empty |

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L24-L27), [CLI_adata2pyg.py](/spaGFM/stRoamer/utils/CLI_adata2pyg.py#L66-L71)

> [!TIP]
> The threshold is a CDF quantile, not a distance. Two sections with identical layout but different spot density produce *different* absolute cutoffs, which is precisely the point — the filter self-calibrates per tissue. When porting a threshold between datasets, port the quantile, never a measured edge length.

## From Simplices to PyG edge_index

The conversion in `edge_index_from_delaunay` is deliberately minimal. Each surviving triangle contributes `combinations(i, 2)` — its three vertex pairs — into a flat list; the two vertex columns are stacked into a `torch.long` tensor; then `coalesce` removes duplicate directed pairs (each interior Delaunay edge is shared by two triangles) and `to_undirected` materializes the reverse direction. The output is a canonical `2 × E` tensor in COO format, the format `torch_cluster.random_walk` expects as `row, col`.

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L58-L65), [rw_sampler.py](/spaGFM/stRoamer/utils/rw_sampler.py#L13-L28)

The final `pyg_obj` call pairs this edge tensor with a node feature matrix to produce a `torch_geometric.data.Data` object — the single container the whole repository passes around. A triangle of nodes {i, j, k} therefore contributes three directed pairs before deduplication and two directional arcs per unique undirected edge afterward.

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L67-L70)

| Stage | Function | Output shape | Content |
|---|---|---|---|
| Triangulation | `scipy.spatial.Delaunay(coords)` | `T × 3` int array | simplex vertex indices |
| Pair expansion | `combinations(i, 2)` per simplex | `3T` ordered pairs | directed, duplicating shared edges |
| Canonicalization | `coalesce` + `to_undirected` | `2 × E` tensor | unique undirected edges, both arcs |

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L253-L259), [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L58-L65)

## Entry Points and Module Interaction

Three programmatic entry points and one CLI wrap the same core, differing only in what node features they attach. `build_delaunay_edge_index` returns the bare `edge_index` tensor. `build_delaunay_graph` wraps it with features read from `adata.obsm[feature_key]` as a float tensor — typically precomputed foundation-model embeddings. `initial_pyG_graph` is the full orchestration: it optionally preprocesses the expression matrix (see [Expression Matrix Scale Normalization](14-expression-matrix-scale-normalization)), standardizes coordinates, computes scGPT or scConcept embeddings into `obsm`, then stores the edge index together with the feature key inside `adata.uns["pyG_graph"]` so the graph can travel inside the AnnData file itself.

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L253-L267), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L276-L357)

The CLI converter `CLI_adata2pyg.py` mirrors this flow for bulk `.h5ad → .pt` conversion, additionally attaching labels, assignment masks, and optional FOV metadata onto the `Data` object. At consumption time, `data_from_adata_pyg_graph` reconstructs a `Data` object from the `uns["pyG_graph"]` dictionary by resolving the stored `x_key` against `adata.obsm`, which lets a serialized AnnData round-trip without losing graph topology.

Sources: [CLI_adata2pyg.py](/spaGFM/stRoamer/utils/CLI_adata2pyg.py#L149-L184), [pyg_graph.py](/spaGFM/stRoamer/utils/pyg_graph.py#L25-L36)

<mermaid>
graph LR
    subgraph Entry["Entry points"]
        E1["build_delaunay_edge_index"]
        E2["build_delaunay_graph"]
        E3["initial_pyG_graph"]
        E4["CLI_adata2pyg main"]
    end
    subgraph Core["graph_build.py"]
        C1["filter_edge"]
        C2["edge_index_from_delaunay"]
        C3["pyg_obj"]
    end
    E1 --> C1 --> C2
    E2 --> C1
    E2 --> C3
    E3 --> E1
    E3 --> S1["_standardize_spatial_adata"]
    E4 --> C1
    E4 --> C2
    E4 --> C3
</mermaid>

| API | Module | Returns | Node features source | Typical use |
|---|---|---|---|---|
| `build_delaunay_edge_index(adata, threshold)` | `data_build.py` | `edge_index` tensor | none | topology-only reuse |
| `build_delaunay_graph(adata, feature_key, threshold)` | `data_build.py` | PyG `Data` | `adata.obsm[feature_key]` | direct model input |
| `initial_pyG_graph(adata, model_dir, ...)` | `data_build.py` | AnnData with `uns["pyG_graph"]` | scGPT / scConcept embeddings | zero-shot inference prep |
| `build_graph_from_adata(...)` via CLI | `CLI_adata2pyg.py` | `.pt` `Data` file | `--repr-key` obsm key | fine-tuning data prep |

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L253-L267), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L276-L357), [CLI_adata2pyg.py](/spaGFM/stRoamer/utils/CLI_adata2pyg.py#L149-L184)

## Design Trade-offs

Compared with the two classic spatial adjacency alternatives, the Delaunay-plus-log-normal-filter design makes specific, verifiable trade-offs. Fixed-radius graphs fail silently on heterogeneous spot layouts — one radius cannot serve both dense Visium spots and sparse single-cell resolution data. k-nearest-neighbor graphs guarantee uniform degree but fabricate edges across tissue voids exactly where Delaunay pruning excels, while leaving genuinely isolated spots degree-zero, which kNN would hide.

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L9-L56)

| Property | Delaunay + log-normal filter | Fixed-radius graph | kNN graph |
|---|---|---|---|
| Spatial scale parameter | none (quantile, self-calibrating) | radius per dataset | k per dataset |
| Bridging tissue voids | removed via length-tail pruning | bridges any gap ≤ radius | bridges voids by construction |
| Degree uniformity | variable, data-driven | variable | exactly k per node |
| Boundary behavior | hull points naturally sparser | hull points artificially sparse | boundary edges stretch to far nodes |
| Determinism | yes, from coordinates alone | yes | yes |
| Triangulation cost | O(n log n) | O(n²) naive / spatial index | O(n log n) with index |

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L13-L27)

The main engineering caveats are the triangle-level pruning side effect (an edge can vanish because *its containing triangles* were pruned, even if its own length passed the cutoff) and the in-place mutation of the scipy object — both consequences of deriving the edge set from filtered simplices rather than filtering the edge set directly. Neither is a defect, but both are behaviors worth knowing when debugging unexpectedly sparse neighborhoods.

Sources: [graph_build.py](/spaGFM/stRoamer/utils/graph_build.py#L41-L56)

## Where to Go Next

The `edge_index` tensor produced here is immediately consumed by the random-walk sampler: `get_patterns` splits it into `row, col` and launches `torch_cluster.random_walk` walks whose output patterns are what the dual transformer actually attends over. To follow the data forward, continue with [Random Walk Pattern Sampling](13-random-walk-pattern-sampling); to see how the node features paired with this topology are produced, see [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline). For the CLI variant of this construction in the fine-tuning workflow, consult [Command-Line Tools Reference](21-command-line-tools-reference).
