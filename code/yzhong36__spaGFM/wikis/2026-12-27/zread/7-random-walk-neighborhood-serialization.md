

Random-walk neighborhood serialization is the mechanism that converts spaGFM's spatial adjacency structure into ordered token sequences a Transformer can consume. A Transformer encoder is sequence-native, but a spatial transcriptomics graph is a set of spots with irregular, non-Euclidean adjacency; serialization is the bridge between the two. This page explains the conceptual design: how walks are drawn, how node-ID sequences become feature token sequences, and how the model encodes and aggregates them. The lower-level dataset machinery (sharding, caching, coverage strategies) is covered in [Random Walk Pattern Sampling](13-random-walk-pattern-sampling), and the graph substrate itself in [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction).

![spaGFM model architecture](https://github.com/yzhong36/spaGFM/blob/main/fig/model.png?raw=true)

## Why Serialize Neighborhoods as Random Walks

Every spatial spot needs a *variable-shape* context: a dense Visium capture area might have six immediate neighbors, while a sparse single-cell resolution tissue section has chains of neighbors stretching across tens of microns. Fixed-size windows (kNN or radius) would either truncate this context or dilute it with irrelevant spots. spaGFM instead linearizes each spot's neighborhood by tracing unbiased random walks through the Delaunay graph: each walk is a trajectory of spot IDs, and the trajectory becomes the token order fed to the Transformer.

This design has a deliberate simplicity choice: the walk parameters `p=1, q=1` are hard-coded in `get_patterns`, which makes the walk unbiased — at every step, all neighbors of the current node are equally likely. There is no breadth-first/depth-first bias tuning as in node2vec; the *diversity* of context comes instead from drawing `n_total_rw` independent restarts per node, and the *depth* from `walk_length`.

| Aspect | Random-walk serialization (spaGFM) | Fixed-radius / kNN window |
|---|---|---|
| Context shape | Variable, follows tissue topology | Fixed cardinality |
| Reach | Multi-hop, up to `walk_length` steps | Single hop only |
| Coverage of context | Stochastic, tunable via `n_total_rw` restarts | Deterministic but density-biased |
| Dense-area behavior | Walk can escape dense regions outward | Window saturated by dense neighbors |
| Sparse-area behavior | Walk reaches distant connected spots | Window degenerates (few/padded neighbors) |

Sources: [rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L4-L9), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L253-L267)

## The Pattern Tensor Contract

The serialization unit is a 3D integer tensor of node IDs produced by `get_patterns`: shape `[n_total_rw, num_nodes, walk_length + 1]`. Each entry along dim 0 is an independent walk restart; each entry along dim 1 is one spatial spot; each entry along dim 2 is a position in the walk — note the `+1`, because `torch_cluster.random_walk` includes the starting node itself, so a walk of `walk_length` steps visits `walk_length + 1` spots.

Generation is batched (`batch_size=8192` by default) to bound GPU memory: start nodes are repeated `num_patterns` times, walked in one `torch_cluster.random_walk` call, then re-viewed as `[num_patterns, num_cur_nodes, walk_length + 1]` and moved to CPU. The function accepts either all nodes (`torch.arange(graph.num_nodes)`) or an explicit subset, which the inference wrapper exploits to slice patterns per batch.

```mermaid
flowchart TB
    subgraph S["Spatial substrate (see [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction))"]
        A["AnnData + spatial coords"] --> B["PyG Data graph<br/>x: [N, d] spot features<br/>edge_index: [2, E]"]
    end
    B --> C["get_patterns<br/>torch_cluster.random_walk, p=1, q=1"]
    C --> D["pattern tensor<br/>[n_total_rw, N, walk_length+1]"]
    D --> E["feature_gather<br/>flatten node IDs → index into x"]
    E --> F["token sequences<br/>[n_total_rw · N, walk_length+1, d]"]
    F --> G["rw_encoder<br/>(Transformer over each serialized neighborhood)"]
    G --> H["per-neighborhood embedding<br/>start_emb + mean-pooled agg_emb"]
    H --> I["subgraph_encoder<br/>aggregate across walks per spot"]
```

| Axis | Size | Meaning |
|---|---|---|
| dim 0 | `n_total_rw` | Independent walk restarts per spot |
| dim 1 | `num_nodes` | One serialized neighborhood per spatial spot |
| dim 2 | `walk_length + 1` | Token positions, including the starting spot |

The inference entry point enforces this contract explicitly: it validates that `pattern` is 3D, that its dim 1 matches `graph.x.size(0)`, and then consumes `pattern[:, cur_nodes, :]` batch-by-batch — an O(1) slice rather than recomputation.

Sources: [rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L11-L36), [inference.py](spaGFM/stRoamer/inference/inference.py#L36-L50), [inference.py](spaGFM/stRoamer/inference/inference.py#L69-L75)

## The Dataset-Side Serialization Contract: `Data(x, map_index)`

When walks are materialized through the `RWDataset` pipeline (rather than ad-hoc via `get_patterns`), serialization produces a deduplicated representation. After walking, all visited node IDs across the shard are passed through `torch.unique(..., return_inverse=True)`; the shard stores only the *unique* feature rows in `x` and the `map_index` tensor that remaps every (pattern, node, position) slot back into that unique table. This avoids storing `n_total_walks × num_seeds × (walk_length + 1)` copies of feature vectors — a spot visited by many walks appears once in `x` and is referenced by integer index wherever it occurs.

Two edge cases are handled explicitly. First, walk reproducibility: on-the-fly generation wraps the `random_walk` call in `torch.random.fork_rng` with a deterministic per-shard seed, so identical shards can be regenerated. Second, isolated spots: a node with no edges cannot walk, so its pattern degenerates to the seed node repeated `walk_length + 1` times — the serialized neighborhood collapses to the spot itself, which is the correct degenerate case rather than an error.

```mermaid
flowchart LR
    DS["RWDataset<br/>utils/dataloader.py"] -- "Data(x=unique feature rows,<br/>map_index=walk remap indices)" --> TR["stRoamer.pretrain / .inference"]
    RS["get_patterns<br/>utils/rw_sampler.py"] -- "patterns [h, n, k]" --> INF["inference wrapper<br/>inference/inference.py"]
    INF --> TR
    TR -- "feature_gather(nodes)" --> GE["gathered sequences<br/>[h·n, k, d]"]
    GE --> RWE["Transformer_Encoder<br/>(rw_encoder)"]
    TR -- "mask_patterns" --> AUG["augmented patterns<br/>(−1 → dummy zero-feature row)"]
    RWE -- "agg_emb per neighborhood" --> SGE["Transformer_Encoder<br/>(subgraph_encoder)"]
```

Sources: [dataloader.py](spaGFM/stRoamer/utils/dataloader.py#L674-L723), [dataloader.py](spaGFM/stRoamer/utils/dataloader.py#L694-L715)

## From Node IDs to Token Sequences: `feature_gather`

Inside the model, the pattern tensor is converted to dense input by `feature_gather`. The conversion is a single flat index: the `[h, n, k]` pattern tensor is flattened to `h·n·k` node IDs, those IDs index directly into the feature matrix `graph.x` (shape `[N, d]`), and the gathered rows are re-viewed as `[h·n, k, d]`. The result is one token sequence per (walk, spot) pair, where token `t` is the gene-expression embedding of the spot visited at step `t`. Ordering is preserved end-to-end, so the Transformer's self-attention sees the walk's spatial trajectory as positional structure — no positional encoding table is added; the walk *is* the position.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L129-L135)

## How the `rw_encoder` Consumes Serialized Neighborhoods

The `rw_encoder` is the first stage of the [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline), and its configuration is fixed by the serialization design: `pre_projection=True` (the linear `input_dim → hidden_dim` lift applied before attention), `duo_embedding=True`, and `simple_transformer=True` (stRoamer.py L47-49). With `duo_embedding` active, the encoder's forward returns a *pair*: `start_emb = x[:, 0, :]` (the embedding of the walk's first position — the query spot itself) and `agg_emb = x.float().mean(dim=1)` (a mean over all walk positions — the whole serialized neighborhood).

This dual output gives downstream stages two complementary reads of the same serialization. In `pretrain`, the mean-pooled `agg_emb` per (walk, spot) pair is re-viewed as `[num_patterns, num_nodes, hidden]` and transposed to `[num_nodes, num_patterns, hidden]` before entering the `subgraph_encoder` — which then aggregates *across walks* for each spot. In `inference`, both reads are averaged over the pattern axis: `start_emb` becomes the node embedding (per-spot identity, averaged over its walks), while the `subgraph_encoder` output mean becomes the subgraph embedding (contextual, multi-walk summary). Serialization thus feeds a two-level hierarchy: attention *within* each walk sequence, then aggregation *across* walks.

Sources: [encoder.py](spaGFM/stRoamer/models/encoder.py#L15-L22), [encoder.py](spaGFM/stRoamer/models/encoder.py#L59-L76), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L43-L59), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L157-L173), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L198-L221)

> [!TIP]
> The `duo_embedding` mean-pool runs in fp32 even under bf16 autocast (`x.float().mean(dim=1)`, encoder.py L73), and the same upcast guards the pattern-axis means in `stRoamer.inference`. When extending serialization with new aggregation heads, keep the reduction in fp32 — bf16 variance collapse over `walk_length+1` positions is a real numerical risk.

## Serialization under Masking Augmentation

Serialization interacts with the self-supervised augmentation in a subtle way. During pretraining, `subgraph_augmentation` perturbs both features and patterns: features are zeroed row- or column-wise via `mask_feature`, and pattern positions are perturbed via `mask_patterns` with `mask_node_ratio` probability, in one of two modes — `'mask'` writes `-1` into the node-ID tensor, while `'random'` substitutes node IDs drawn from the current batch. The `'random'` mode is a topology-disrupting augmentation: it injects spatially inconsistent token orders that the encoder must learn to be robust against.

The `-1` sentinel exploits Python negative indexing: `subgraph_augmentation` appends one dummy zero-feature row to `graph.x` before masking, so `feat[-1]` resolves to that all-zero row. Every masked pattern position therefore becomes a zero-vector token in the gathered sequence — masked positions carry no content but keep the sequence length fixed, preserving the `[h·n, k, d]` shape contract without an explicit mask embedding at the `rw_encoder` stage. (The learnable `mask_token` enters later, at the subgraph-decoder stage for masked *whole walks* — see [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective).)

| Augmentation knob | Applies to | Mechanism | Effect on serialized sequence |
|---|---|---|---|
| `mask_node_ratio`, mode `'mask'` | Pattern node IDs | `masked_fill(~mask, -1)` | Masked positions gather the dummy zero-feature row |
| `mask_node_ratio`, mode `'random'` | Pattern node IDs | Replace with random batch node IDs | Spatially inconsistent token order |
| `mask_feature_ratio`, mode `'col'` | Feature matrix | Zero whole gene dimensions | All tokens lose the same genes |
| `mask_feature_ratio`, mode `'row'` | Feature matrix | Zero whole spot rows | Individual walk steps become silent |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L108-L127), [training_func.py](spaGFM/stRoamer/utils/training_func.py#L45-L85)

## Configuration Parameters for Serialization

The serialization hyperparameters are exposed as required CLI flags with no defaults — they are core model identity, not tunables to change casually.

| Parameter | CLI flag | Hard-coded / required | Role in serialization |
|---|---|---|---|
| `n_total_rw` | `--n_total_rw` | required | Walk restarts per spot → pattern dim 0 |
| `n_visible_rw` | `--n_visible_rw` | required | Walks kept visible; the remainder are masked (MAE split) |
| `walk_length` | `--walk_length` | required | Steps per walk → sequence length `walk_length + 1` |
| `p`, `q` | — | hard-coded `1`, `1` | Unbiased walk (no node2vec DFS/BFS bias) |
| `mask_node_ratio` | `--mask_node_ratio` | default `0.2` | Per-position pattern perturbation probability |
| `mask_feature_ratio` | `--mask_feature_ratio` | default `0.2` | Feature masking on gathered token rows |

Sources: [get_args.py](spaGFM/stRoamer/utils/get_args.py#L57-L64), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L37-L39), [rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L4-L9)

## Design Trade-offs

| Strength | Cost |
|---|---|
| Topology-adaptive, multi-hop context without hand-tuned window sizes | Stochasticity demands multiple restarts per spot (`n_total_rw`) to stabilize representations |
| Unbiased `p=q=1` keeps the walk distribution a simple uniform mixture over neighbors | Loses node2vec's ability to bias toward homophily or structural equivalence explicitly |
| Fixed-length sequences (`walk_length + 1`) enable dense batching of `[h·n, k, d]` tensors | Walks can revisit nodes or stall in dense clusters, spending token budget on redundant spots |
| Deduplicated `Data(x, map_index)` storage avoids feature duplication across walks | Adds an index-remap indirection that consumers must honor when reading shards |

> [!TIP]
> Walk hyperparameters are baked into processed-cache keys (`RW_{walk_length}_{p}_{q}_{n_walks}_{save_batch_size}`, dataloader.py L146-151). Changing `walk_length`, `n_walks`, or the (currently hard-coded) `p`/`q` invalidates existing serialized shards — regenerate the processed directory rather than mixing caches from different serialization regimes.

## Where to Go Next

Serialization is the entry point of the core model design. Continue in reading order:

- [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction) — the graph substrate that walks traverse, including log-normal edge-length filtering that shapes the walk's reachable neighborhood.
- [Random Walk Pattern Sampling](13-random-walk-pattern-sampling) — the `RWDataset` infrastructure: shard splitting, `slice_balanced` vs `full_coverage` strategies, and on-the-fly regeneration.
- [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline) — how `rw_encoder` and `subgraph_encoder` divide the within-walk and cross-walk roles introduced here.
- [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective) — how visible/masked walk splits drive the reconstruction loss over serialized patterns.
- [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction) — the consumer-side view of `start_emb` and `subgraph_emb` produced from serialized neighborhoods.