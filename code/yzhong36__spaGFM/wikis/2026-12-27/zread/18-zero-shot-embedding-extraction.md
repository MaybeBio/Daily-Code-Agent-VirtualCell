

Zero-shot embedding extraction is the process by which spaGFM converts a raw spatial transcriptomics dataset into reusable numerical representations — **without any task-specific fine-tuning**. Given an AnnData object (or a pre-built PyG graph) and a pretrained checkpoint, the inference subsystem produces two complementary embedding tensors per cell: a **node embedding** capturing cell-level identity and a **subgraph embedding** capturing the cell's spatial micro-neighborhood. This page explains the full machinery behind that transformation: the checkpoint contract, the graph input contract, random-walk pattern generation, the dual-encoder forward pass, output routing, runtime controls, and the command-line interface.

Sources: [inference.py](spaGFM/stRoamer/inference/inference.py#L20-L45), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L8-L18)

## End-to-End Pipeline at a Glance

Before diving into internals, orient yourself with the five stages every zero-shot run passes through. The reading prerequisite is minimal: spaGFM consumes a PyG `Data` graph (nodes = cells, node features = gene-expression embeddings) plus random-walk *patterns* sampled over that graph, and returns two tensors aligned one-to-one with the graph's nodes. The tutorial notebook executes this exact sequence on three CosMx human lung replicates (~98k–106k cells each), completing in roughly two minutes per sample on a single GPU.

```mermaid
flowchart TD
    A["AnnData (.h5ad)<br/>counts + spatial coordinates"] --> B["initial_pyG_graph<br/>Delaunay graph + scGPT-initialized<br/>node features → adata.uns['pyG_graph']"]
    B --> C["load_checkpoint<br/>{model_state, params}"]
    C --> D["get_patterns<br/>unbiased random walks<br/>[n_rw, n_nodes, walk_length+1]"]
    D --> E["inference()<br/>stRoamer mode='inference'<br/>batched forward · no_grad · AMP"]
    E --> F["adata.obsm['X_node_emb_wl_N']<br/>cell embeddings"]
    E --> G["adata.obsm['X_subgraph_emb_wl_N']<br/>neighborhood embeddings"]
    F --> H["AnnData ready for<br/>downstream tasks"]
    G --> H
```

Steps 1–3 of the tutorial map directly onto this diagram: downloading the checkpoint from Hugging Face, loading it, and initializing graphs per sample via `initial_pyG_graph` before invoking `run_inference`.

Sources: [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L73-L98), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L169-L182), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L247-L258), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L276-L280)

## The Checkpoint Contract

A spaGFM checkpoint is not a bare `state_dict` — it is a dictionary with two top-level keys that together define *both* the weights and the architecture. `load_checkpoint` restores it with `weights_only=True` by default (falling back gracefully on older PyTorch versions), and `resolve_model_paths` accepts either an exact file path or a glob pattern, expanding wildcards into a sorted checkpoint list so one CLI invocation can sweep multiple snapshots.

| Key | Type | Role during inference |
|---|---|---|
| `model_state` | `OrderedDict[str, Tensor]` | Loaded verbatim into a freshly constructed `stRoamer` via `load_state_dict` |
| `params` | `dict` | Full model configuration: `walk_length`, `n_total_rw`, `input_dim`, `hidden_dim`, encoder/decoder sub-configs, regularization flags |

The `params` dictionary is load-bearing in three distinct places during inference: `inference_helper` copies it and injects the runtime `device`/AMP settings; `get_patterns` reads `n_total_rw` and `walk_length` to shape the walk tensors; and `walk_length_from_model` reads `walk_length` solely to *name* the output AnnData keys. This means the embedding keys in your output file are a function of the checkpoint's recorded configuration — an important coupling to keep in mind when comparing runs.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L33-L48), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L22-L31), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L105-L110)

## Input Contract: Two Ways to Feed Data

`run_inference` is a polymorphic dispatcher that accepts four input shapes, and its return type mirrors the input type. For AnnData inputs — whether an `.h5ad` path loaded via scanpy or an in-memory object — the function requires a pre-computed graph stored in `adata.uns['pyG_graph']`, produced upstream by `initial_pyG_graph`. That dictionary must contain `edge_index` plus either an inline `x` matrix or an `x_key` pointing into `adata.obsm`; `data_from_adata_pyg_graph` then reconstructs a PyG `Data` object with float32 features and int64 edges. Alternatively, you can pass `.pt` files or PyG `Data` objects directly, bypassing AnnData entirely.

| Input type | Graph source | Return value | Where embeddings land |
|---|---|---|---|
| `.h5ad` path | Rebuilt from `adata.uns['pyG_graph']` | AnnData | `obsm['X_node_emb_wl_N']`, `obsm['X_subgraph_emb_wl_N']` |
| In-memory AnnData (`uns`/`obsm` attrs detected) | Same reconstruction path | AnnData (mutated) | Same `obsm` keys |
| `.pt` path (single or list/tuple) | Deserialized directly | `Data` or list of `Data` | `graph.node_emb`, `graph.subgraph_emb` |
| PyG `Data` object | Used as-is | `Data` (cloned) | `graph.node_emb`, `graph.subgraph_emb` |

The graph-reconstruction path is deliberately strict: a missing `pyG_graph` key raises `KeyError`, a non-dict raises `TypeError`, and a missing `edge_index` or unresolvable `x_key` raises `KeyError` with the offending path named in the message. This fails-fast design catches stale or hand-edited h5ad files before any GPU time is spent.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L159-L261), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L63-L95), [pyg_graph.py](spaGFM/stRoamer/utils/pyg_graph.py#L6-L37)

## Pattern Sampling: Deterministic Walk Generation

With the graph and model in hand, `inference_helper` seeds the RNG with the fixed value `12345` and calls `get_patterns` to generate the walk context for every node. Each node receives `n_total_rw` independent random walks of length `walk_length` (yielding `walk_length + 1` visited nodes per walk), sampled with bias parameters fixed at `p = 1, q = 1` — the fully unbiased, second-order-unbiased regime of node2vec. Sampling runs in node batches of 8192 on the target device via `torch_cluster.random_walk`, with results reshaped to the canonical `[n_walks, num_nodes, walk_length + 1]` tensor and kept on CPU until the forward pass.

The fixed seed is what makes a zero-shot run *reproducible*: identical graph, checkpoint, and walk length will regenerate identical patterns. The resulting tensor is then validated against the graph before any compute happens — `inference()` raises `ValueError` if the pattern's node dimension disagrees with `graph.x`'s node count, or if the pattern tensor is not 3D, catching any mismatch between the graph and its walks early.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L22-L31), [rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L5-L36), [inference.py](spaGFM/stRoamer/inference/inference.py#L32-L45)

## The Dual-Embedding Forward Pass

This is the heart of the page. In inference mode, `stRoamer.forward` routes to `stRoamer.inference`, which computes both embeddings from a *single* pass through the random-walk encoder — no masking, no augmentation, no teacher network, no decoder. For context, the figure below shows the full architecture; zero-shot extraction exercises only the two solid encoder paths.

![spaGFM model architecture](https://github.com/yzhong36/spaGFM/blob/main/fig/model.png?raw=true)

The computation proceeds as a two-stage data flow. First, `feature_gather` indexes `graph.x` at every position of every walk, producing one feature sequence per (walk, node) pair; the **random-walk encoder** processes these and emits two views of the same computation — `start_emb` (the start-token representation, shaped `[n_rw, n_nodes, d]`) and `rw_feat` (the full walk-sequence representation, same shape). Second, `rw_feat` is transposed so the **subgraph encoder** attends across walk positions for each node jointly, producing per-position embeddings. Two mean reductions then collapse the pattern dimension, both explicitly upcast to fp32 first for numerical stability under mixed precision:

- `start_emb.float().mean(dim=0)` → **node embedding** — consensus over all sampled walks of a cell's start-token identity.
- `subgraph_emb.float().mean(dim=1)` → **subgraph embedding** — consensus over all positions of a cell's neighborhood context.

```mermaid
flowchart LR
    X["graph.x<br/>[n_nodes, input_dim]"] -->|"feature_gather<br/>index at walk positions"| RWE["rw_encoder<br/>(Transformer)"]
    P["patterns<br/>[n_rw, n_nodes, wl+1]"] --> RWE
    RWE -->|"start_emb"| M1["mean over patterns (fp32)"]
    M1 --> NE["X_node_emb_wl_N<br/>cell embedding"]
    RWE -->|"rw_feat"| T["transpose →<br/>[n_nodes, n_rw, d]"]
    T --> SE["subgraph_encoder<br/>(Transformer)"]
    SE --> M2["mean over positions (fp32)"]
    M2 --> SGE["X_subgraph_emb_wl_N<br/>neighborhood embedding"]
```

Note what is *absent* relative to pretraining: the `pretrain` path's feature masking, pattern masking, mask tokens, EMA teacher encoders, and the reconstruction decoder are all bypassed. The `mode='inference'` flag set inside `inference()` is what selects this lean path, and `model.eval()` plus `torch.no_grad()` guarantee no state mutation.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L199-L229), [inference.py](spaGFM/stRoamer/inference/inference.py#L46-L51), [inference.py](spaGFM/stRoamer/inference/inference.py#L56-L80)

> [!TIP]
> The two embedding outputs answer different biological questions: `X_node_emb` is tuned for cell-type-level identity tasks (e.g., KNN label transfer), while `X_subgraph_emb` encodes local tissue context (e.g., niche assignment). The tutorial trains separate KNN classifiers on each — cell type from node embeddings, niche from subgraph embeddings.

## Batched Execution and Output Persistence

The orchestration layer in `inference()` batches the node dimension (default `batch_size=256`) and slices the pattern tensor as `pattern[:, cur_nodes, :]` so each batch forwards only the walks rooted at its nodes, under a tqdm progress bar labeled "Embedding cells via spaGFM". Results accumulate on CPU as detached tensors and are concatenated along the node axis at the end — so GPU memory scales with `batch_size × n_total_rw × (walk_length+1) × d`, never with dataset size.

For AnnData inputs, `attach_h5ad_embeddings` performs a shape guard — embedding row count must equal `adata.n_obs` for both tensors, or `ValueError` — before writing into `obsm` under walk-length-parameterized keys. For PyG inputs, `attach_graph_embeddings` clones the graph and attaches `node_emb`/`subgraph_emb` attributes instead. Persistence follows the same duality in `save_inference_result`: AnnData results are written with `write_h5ad`, graph results with `torch.save`, under names composed by `output_path_for_result` from the checkpoint basename, dataset name, and input stem.

Sources: [inference.py](spaGFM/stRoamer/inference/inference.py#L52-L80), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L113-L130), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L264-L294)

## Runtime Controls

Three parameters govern the inference computation itself, and one checkpoint field governs the output naming.

| Parameter | Default | Effect | Notes |
|---|---|---|---|
| `batch_size` | 256 | Nodes forwarded per model call | Tutorial uses 32; trade GPU memory against throughput |
| `use_amp` | `False` | Enable `torch.amp.autocast` around forward | Mixed precision speeds up large batches |
| `amp_dtype` | `"bfloat16"` | Selects `float16` or `bfloat16` | **CPU silently restricts AMP to bfloat16** — float16 requests are disabled on CPU devices |
| `walk_length` (in `params`) | Checkpoint value | Walk context length and `obsm` key suffix | Overridable via CLI `--walk-length`; tutorial sets it to 8 and suggests trying 32/64 |
| `n_total_rw` (in `params`) | Checkpoint value | Number of walks sampled per node | Overridable via CLI `--n-total-rw`; more walks = more stable mean reduction, linearly more compute |

The AMP gating condition deserves attention: `use_amp` is only honored when the device is CUDA, or when the device is CPU *and* the dtype is bfloat16 — a guard that prevents a hard crash from float16's unsupported CPU autocast. Both CLI overrides validate that the checkpoint actually contains a `params` dict before mutating it, raising `KeyError` otherwise.

Sources: [inference.py](spaGFM/stRoamer/inference/inference.py#L52-L61), [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L141-L158), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L247-L258)

## Troubleshooting Guide

The inference subsystem raises descriptive exceptions at four distinct checkpoints. Map symptoms to root causes here:

| Symptom | Root cause | Fix |
|---|---|---|
| `KeyError: ... missing adata.uns['pyG_graph']` | h5ad was never processed by `initial_pyG_graph` | Run graph initialization first (see [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion)) |
| `KeyError: adata.obsm is missing x_key=...` | Graph dict references an `obsm` slot that no longer exists | Rebuild the graph or restore the feature matrix |
| `ImportError: 'scanpy'` on `.h5ad` input | scanpy not installed | `pip install scanpy` |
| `ValueError: Node count mismatch` | Pattern tensor was sampled for a different graph | Re-run `get_patterns` on the same graph object |
| `ValueError: Pattern must be 3D tensor` | Pattern came from a non-standard sampler | Use the canonical `get_patterns` output shape |
| `KeyError: Checkpoint is missing params dict` (CLI) | `--walk-length`/`--n-total-rw` given a non-spaGFM checkpoint | Use a spaGFM checkpoint containing `params` |
| `KeyError: ... must contain walk_length` | Checkpoint lacks the naming field | Supply a complete spaGFM checkpoint |

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L63-L95), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L105-L130), [inference.py](spaGFM/stRoamer/inference/inference.py#L32-L45), [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L144-L158)

## Command-Line Execution

For batch workflows without a notebook, `CLI_inference.py` wraps the identical programmatic pipeline. The canonical invocation mirrors the module docstring:

```bash
python CLI_inference.py \
    --model-pattern "/path/to/run_dir/step_150000.pt" \
    --graph-paths /path/to/test1.pt /path/to/test2.pt \
    --save-path /path/to/output \
    --gpu-id 0 \
    --walk-length 8 \
    --batch-size 256
```

Execution order in `main` is: resolve the device (CUDA when available, else CPU), expand the model glob, load all graph inputs once, then loop **checkpoints × graphs** — each pair runs `run_inference` and saves to `save_path`. Because graph loading happens once outside the checkpoint loop, sweeping multiple checkpoints over the same datasets reuses the expensive I/O and pattern-free graph preparation; patterns themselves are re-sampled per checkpoint since `n_total_rw`/`walk_length` may differ.

| CLI flag | Default | Purpose |
|---|---|---|
| `--model-pattern` | required | Checkpoint path or glob (multiple checkpoints supported) |
| `--graph-paths` | required | One or more `.pt` graph files or `.h5ad` files |
| `--save-path` | required | Output directory (created if missing) |
| `--walk-length` / `--n-total-rw` | checkpoint values | Override recorded config |
| `--use-amp` / `--amp-dtype` | off / bfloat16 | Mixed-precision controls |
| `--no-weights-only` | weights-only on | Disable safe checkpoint loading for legacy files |

Sources: [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L1-L26), [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L141-L164), [CLI_inference.py](spaGFM/stRoamer/inference/CLI_inference.py#L27-L138)

> [!TIP]
> When sweeping checkpoints with the CLI, each output file is prefixed with the checkpoint's basename (`output_path_for_result`), so a glob like `step_*.pt` produces one comparably-named embedding file per snapshot — no manual bookkeeping needed for downstream checkpoint selection.

## What "Zero-Shot" Means Operationally

Three properties distinguish this path from fine-tuned inference, and each has a concrete code anchor. **No gradient updates**: the forward runs under `torch.no_grad()` and `model.eval()`; the checkpoint weights are used exactly as stored. **No task-specific heads**: `stRoamer_ft` heads and pooling strategies are never instantiated here — only the two pretrained encoders participate. **No label information required**: the entire pipeline reads only `adata.X`/`obsm` features, spatial coordinates, and the graph topology; annotations like `cell_type` or `niche` are touched exclusively *after* embeddings exist, when a downstream classifier consumes them.

Consequently, the embeddings are a pure function of (graph topology, node features, checkpoint, walk length, seed) — which makes them directly comparable across samples within an experiment and immediately usable for label transfer, clustering, and benchmarking without retraining.

Sources: [inference.py](spaGFM/stRoamer/inference/inference.py#L46-L80), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L223-L229), [01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L333-L352)

## Where to Go Next

The natural progression from here, following the catalog:

- For a guided, runnable version of everything on this page, work through [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial); the fine-tuned counterpart is covered in [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial).
- To understand where the input graph comes from, read [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion) and [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-conversion); for deeper pattern-sampling mechanics, see [Random Walk Pattern Sampling](13-random-walk-pattern-sampling).
- To understand the encoders producing the two embedding families, see [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline) and [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization).
- To evaluate the embeddings you just extracted, continue to [Downstream Task Benchmarking](19-downstream-task-benchmarking) and [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics); available checkpoints are listed under [Model Zoo and Pretrained Checkpoints](3-model-zoo-and-pretrained-checkpoints), and all CLI entry points are indexed in [Command-Line Tools Reference](21-command-line-tools-reference).
