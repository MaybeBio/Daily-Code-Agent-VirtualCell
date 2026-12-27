

This page explains how spaGFM converts a spatial transcriptomics graph into the fixed-size **pattern tensors** that feed its dual transformer pipeline. A "pattern" is a bundle of random-walk node-index sequences anchored at one spot (cell/spatial bin); sampling turns a static graph into a rich, reproducible supply of local topology views. We cover the minimal in-memory sampler (`get_patterns`), the production-scale `RWDataset` with its two seed-mixing strategies, the unique-node shard encoding, the `.pt`/HDF5 storage backends, deterministic on-the-fly regeneration, and the training-time reconstruction contract. Upstream graph construction is covered in [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction), and what happens to a pattern *after* sampling is the subject of [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization).

Sources: [rw_sampler.py](/spaGFM/stRoamer/utils/rw_sampler.py#L1-L36), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L33-L114)

## Pattern Anatomy: The Core Data Contract

Every sampler in the codebase converges on the same tensor shape: **`(n_walks, num_seeds, walk_length + 1)`** of node indices. The first position of each walk is always the seed node itself (`torch_cluster.random_walk` includes the start node), which is why the last dimension is `walk_length + 1`. The transition parameters are hard-coded to the neutral values `p=1, q=1`, making every walk an **unbiased random walk** (node2vec degenerates to DeepWalk behavior): no BFS/DFS bias is introduced, so patterns reflect pure spatial-adjacency diffusion. The count of walks per seed (`n_total_rw`) and the walk length (`walk_length`) are first-class CLI arguments, and the model splits the walk axis later into visible/masked portions (`n_visible_rw` vs. `n_total_rw`), which is why the sampler must emit *all* walks and leave the split to the model.

Sources: [rw_sampler.py](/spaGFM/stRoamer/utils/rw_sampler.py#L4-L10), [inference.py](/spaGFM/stRoamer/inference/inference.py#L37-L50), [get_args.py](/spaGFM/stRoamer/utils/get_args.py#L56-L59), [stRoamer.py](/spaGFM/stRoamer/models/stRoamer.py#L36-L41)

```mermaid
flowchart TB
    G["PyG graph<br/>(edge_index from Delaunay graph)"] --> S["Seed selection<br/>permutation, without replacement"]
    S --> R["Repeat seeds n_walks times<br/>seeds.repeat(n_walks)"]
    R --> W["torch_cluster.random_walk<br/>walk_length, p=1, q=1"]
    W --> V["Reshape view<br/>(n_walks, num_seeds, walk_length + 1)"]
    V --> U["Global-ID dedup<br/>torch.unique + inverse"]
    U --> D["Shard: Data(x=unique features,<br/>map_index=inverse)"]
    D --> T["Training loop:<br/>x_dev[map_dev] + view restores pattern"]
```

Sources: [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L994-L999), [train.py](/spaGFM/stRoamer/training/train.py#L58-L64)

## The Minimal Sampler: `get_patterns`

The reference implementation lives in `rw_sampler.py` and is deliberately simple — it is what inference and ad-hoc use call directly. It moves the graph to the target device, builds the seed set (all nodes via `torch.arange` unless an explicit `nodes` tensor is given), then processes seeds in **batches of 8192** to keep GPU kernel launches and memory bounded. Inside each batch, seeds are repeated `num_patterns` times with `repeat`, so one `random_walk` call produces every walk for every seed in that batch in a single vectorized invocation — the walks for seed *i* occupy a contiguous block in the flattened output, which is exactly what the subsequent `view(num_patterns, num_cur_nodes, pattern_size + 1)` exploits. Results are detached to CPU per batch and concatenated along the seed axis, yielding the canonical `(n_walks, num_nodes, walk_length+1)` tensor aligned one-to-one with graph nodes — the contract that `inference()` validates before slicing `pattern[:, cur_nodes, :]` per batch.

Sources: [rw_sampler.py](/spaGFM/stRoamer/utils/rw_sampler.py#L11-L36), [inference.py](/spaGFM/stRoamer/inference/inference.py#L60-L78)

## Production Sampling: `RWDataset` and Its Two Seed Mixers

Pretraining never calls `get_patterns` directly. Instead, `RWDataset` (a PyG `Dataset`) scans `root` for `*.pt` graph files and either materializes pattern shards into a `processed/` directory during `process()`, or regenerates them lazily (on-the-fly mode). Within each source graph, seed nodes are drawn **uniformly without replacement** using a per-graph permutation reservoir (`perms[gid]` with a cursor `pos[gid]`); when the permutation is exhausted it is reshuffled, so the same node can seed walks in multiple shards over a long run but never twice within one pass.

Two mutually exclusive **seed-mixing strategies** govern how a shard's seed budget is split across graphs:

| Aspect | `full_coverage` | `slice_balanced` (default) |
|---|---|---|
| Guarantee | Every node seeds walks **exactly once** across the entire dataset | Every graph stays in rotation **for the full run**; seeds drawn in repeated balanced slices |
| Termination | Loop ends when all graphs are exhausted (`active` empties) | Loop runs until `total_seed_budget` seeds are generated |
| Small-graph behavior | Graph retires once consumed; late shards come from remaining large graphs | Reshuffles on exhaustion so late shards do not drift toward only large graphs |
| Allocation within a shard | `take_base = m // ng` with random remainder distribution; clamped by remaining nodes | Same proportional split: `m // ng` per graph + remainder to the first graphs in shuffled order |
| Cache prefix | `RW_{len}_{p}_{q}_{walks}_{batch}` | `RW_slice_balanced_{len}_{p}_{q}_{walks}_{batch}` |
| Best for | One-pass training over a fixed corpus | Iterating many epochs without per-graph imbalance |

The `auto` strategy inspects `processed/` for an existing cache of either strategy and adopts it; otherwise it falls back to `slice_balanced`, and on-the-fly mode always resolves to `slice_balanced`. Notably, walks for *multiple source graphs* can share one shard: local node indices are lifted into a **global ID space** by adding each graph's cumulative offset (`cur_patterns + offsets_dev[gid_tensor]`), which is what makes cross-graph deduplication in the next step possible.

Sources: [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L163-L180), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L879-L900), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L963-L1068), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L146-L161)

## Shard Encoding: Unique-Node Deduplication and `map_index`

A raw pattern tensor for 8192 seeds × many walks × long walks would store the same node's feature row thousands of times. spaGFM instead stores each shard as a **remapped factorization**: all walk positions are flattened into global node IDs, `torch.unique(..., return_inverse=True)` produces (a) the deduplicated node list and (b) an `inverse` tensor the same length as the flattened walks, and the shard is saved as `Data(x=x_chunk, map_index=inverse)` where `x_chunk` holds features **only for the unique nodes**. The inverse tensor preserves the exact flattened layout order, so `inverse.view(n_walks, -1, walk_length+1)` would perfectly restore the original structure — this layout guarantee is what the training loop leans on.

> [!TIP]
> The `map_index` contract is load-bearing: `train.py` reconstructs pattern structure with `torch.arange(subgraph.map_index.numel()).view(total_rw_count, -1, walk_length + 1)` instead of storing indices, because `unique` with `return_inverse=True` guarantees row *i* of the remapped table corresponds to flattened position *i* of the walks. Any code that reorders, filters, or pads a shard without preserving this invariant will silently corrupt walk semantics.

Sources: [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L931-L959), [train.py](/spaGFM/stRoamer/training/train.py#L58-L64)

```mermaid
flowchart LR
    subgraph Raw["Raw patterns (n_walks × seeds × L+1)"]
        A["e.g. 4×2×4 = 32 node IDs<br/>with heavy repetition"]
    end
    subgraph Shard["Stored shard"]
        B["x: features for unique IDs<br/>(e.g. 9 rows)"]
        C["map_index: 32 remap indices<br/>layout-preserving"]
    end
    subgraph Train["Training step"]
        D["x_dev[map_dev]<br/>→ materialized 32×D features"]
        E["arange(32).view(4, 2, 4)<br/>→ pattern structure"]
    end
    A -- "unique(return_inverse=True)" --> B
    A -- "inverse" --> C
    B --> D
    C --> D
    D --> F["Data(x=..., nodes=...) → model"]
    E --> F
```

Sources: [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L934-L957)

## Storage Backends: `.pt` Shards vs. HDF5

Each materialized shard can be persisted either as one `Data` object per file (`{prefix}_data_{i}.pt`) or packed into a single HDF5 file with columnar datasets. The HDF5 layout splits the shard encoding further into offset-indexed arrays — `nodes`, `node_offsets`, `maps`, `map_offsets` — plus one global feature table `x_global` holding every node's features once for the whole corpus (written once in `process`, LZF-compressed for fast decompression, while index arrays use optional gzip+shuffle). At read time, `_h5_get_shard` gathers features for the shard's unique nodes from `x_global`, sorting indices and reading contiguous runs in ≤65,536-row blocks to exploit locality. A per-process persistent handle with a ~256 MB chunk cache avoids reopen overhead in DataLoader workers, and `__getstate__` drops the open handle so the dataset survives pickling to worker processes.

| Concern | `.pt` shards | HDF5 backend (`save_to_h5=True`) |
|---|---|---|
| Feature storage | Duplicated per shard (`x_chunk` in each file) | Single `x_global` table, deduplicated corpus-wide |
| Shard content | `Data(x, map_index)` per file | `nodes`/`node_offsets` + `maps`/`map_offsets` slices |
| Random-read strategy | Whole-file load per sample | Sort + contiguous-run block reads through chunk cache |
| Compression | None (torch serialization) | LZF for features, optional gzip for index arrays |
| Worker safety | Stateless per-file loads | Handle dropped on pickle, reopened lazily per process |
| Completion marker | `{prefix}_meta.pt` with `num_shards` | Same meta; `len()` falls back to `node_offsets` length |

Sources: [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L236-L299), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L301-L355), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L1094-L1119), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L116-L132)

## On-the-Fly Mode: Deterministic Regeneration Instead of Materialization

Setting `on_the_fly=True` skips shard materialization entirely: `process()` writes only a metadata marker, and `get(idx)` regenerates shard *idx* from the source graphs at request time. Determinism is achieved through derived seeds — the shard seed is `on_the_fly_seed + idx * 1000003 + salt`, wrapped in `torch.random.fork_rng` (forking CUDA RNG state too) so regeneration never perturbs the global training RNG. Shard *idx* selects a window of source graphs via a seeded `randperm` order (`on_the_fly_graph_order`) and splits the `save_batch_size` seed budget evenly across them. When more than one graph is selected, an optimization kicks in: source graphs' `edge_index` arrays are **offset-concatenated into a union graph**, seeds are likewise lifted into union ID space, and one `random_walk` call samples across all of them jointly — then per-position `(gid, node)` pairs are re-resolved into the same unique-feature + `map_index` shard encoding as offline mode. Two safety details matter operationally: if a DataLoader worker is active, CUDA-based sampling is downgraded to CPU (workers must not initialize CUDA contexts), and source graphs pass through a small LRU cache (`graph_cache_size`), which `run_train` can pre-warm via `warm_on_the_fly_graph_cache` before the DataLoader starts.

Sources: [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L654-L723), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L610-L633), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L539-L546), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L456-L537), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L99-L115)

## Edge Cases: Isolated Nodes and Degenerate Graphs

Spatial graphs from sparse tissues can contain isolated nodes. Both the offline and on-the-fly paths handle this identically: when a graph (or, in union mode, an individual source graph) has an empty `edge_index`, the "walk" degenerates to the seed repeated across all steps — `seeds.view(n_walks, -1, 1).repeat(1, 1, walk_length + 1)` — so the pattern tensor keeps its shape and downstream masking/encoding sees a constant-identity walk rather than crashing. In offline mode this fallback is per-graph (an empty `row_g`/`col_g`); in union mode a boolean `has_edge_mask` routes seeds with edges through real sampling while isolated sources get the repeated-seed pattern. This guarantee also holds for the minimal sampler's contract check in `inference()`, which requires the pattern tensor to be 3-D and node-aligned with the graph before any batch slicing occurs.

Sources: [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L674-L715), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L1000-L1001), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L1052-L1053), [inference.py](/spaGFM/stRoamer/inference/inference.py#L37-L50)

## Configuration Reference

| Parameter | Where | Meaning |
|---|---|---|
| `n_total_rw` | CLI / `params` | Walks sampled per seed node (`num_patterns`); the walk axis the model later splits |
| `n_visible_rw` | CLI / `params` | Subset of walks kept visible by the model (sampling emits all `n_total_rw`) |
| `walk_length` | CLI / `RWDataset` | Steps per walk; pattern width is `walk_length + 1` |
| `n_walks` | `RWDataset` | Walks per seed during materialization — must match `n_total_rw` |
| `p`, `q` | `RWDataset` | Node2vec transition params; fixed to 1 for unbiased walks |
| `batch_size` | `get_patterns` / `RWDataset` | Compute batch of seeds per `random_walk` call (default 8192) |
| `save_batch_size` | `RWDataset` | Seeds per stored shard; decoupled from compute batch |
| `sampling_strategy` | `RWDataset` | `auto`, `slice_balanced`, or `full_coverage` seed mixing |
| `on_the_fly_*` | `RWDataset` | Lazy regeneration: shard count, seed (2025), graphs-per-shard, device |
| `save_to_h5` | `RWDataset` | Switches persistence from `.pt` shards to the HDF5 columnar backend |

Sources: [get_args.py](/spaGFM/stRoamer/utils/get_args.py#L56-L59), [dataloader.py](/spaGFM/stRoamer/utils/dataloader.py#L33-L58), [rw_sampler.py](/spaGFM/stRoamer/utils/rw_sampler.py#L4-L9)

## Where Sampling Ends and Serialization Begins

The sampling subsystem's output boundary is precise: a reconstructed feature matrix plus the `(n_total_rw, num_seeds, walk_length + 1)` positional structure, delivered to `model(graph=..., nodes=...)`. Everything downstream — how each walk is embedded as a token sequence by the RW encoder, how the visible/masked walk split is applied, and how the subgraph encoder aggregates walk embeddings — belongs to [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization), [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline), and [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective). For the graphs that feed this sampler, start with [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion) and [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction); for how the DataLoader slots into multi-GPU training, see [Distributed Pretraining and Mixed Precision](15-distributed-pretraining-and-mixed-precision).

> [!TIP]
> When tuning pretraining throughput, remember that `batch_size` (compute batching of `random_walk` calls) and `save_batch_size` (shard granularity) are independent: keeping a large compute batch with a smaller `save_batch_size` yields more, smaller shards that parallelize better across DataLoader workers without changing GPU kernel efficiency.
