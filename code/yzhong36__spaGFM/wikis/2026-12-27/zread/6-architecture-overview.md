
spaGFM (packaged as `spaGFM.stRoamer`) is a scalable graph foundation model for spatial transcriptomics. Its defining design choice is to **serialize cellular neighborhoods as random walks** so that standard transformer blocks can be applied directly to tissue graphs, without specialized spatial attention kernels. This page maps the entire system — data pipeline, model anatomy, pretraining objective, and operating modes — as the entry point for the Deep Dive section. Everything documented here is drawn from verified source code; deeper mechanics are deferred to the linked pages at the end.

![spaGFM model architecture](https://github.com/yzhong36/spaGFM/blob/main/fig/model.png?raw=true)

Sources: [README.md](README.md#L7-L10), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L9-L15)

## System-Level Architecture

The system decomposes into three cooperating subsystems. A **data pipeline** converts AnnData objects into a PyG graph plus a tensor of random-walk patterns; the **model** (`stRoamer`) learns by reconstructing masked neighborhoods against an EMA teacher; and **training infrastructure** wraps everything in distributed, mixed-precision execution. The diagram below shows the full pretraining data flow — the same model class serves inference and fine-tuning by dispatching on its `mode` parameter.

```mermaid
flowchart TB
    subgraph DATA["Data pipeline — spaGFM/stRoamer/utils/"]
        A["AnnData<br/>expression matrix + spatial coords"] --> B["data_build.py<br/>count-scale normalization"]
        B --> C["graph_build.py<br/>Delaunay triangulation + log-normal edge filter"]
        C --> D["pyg_graph.py<br/>PyG Data (x, edge_index)"]
        D --> E["rw_sampler.py<br/>random walks with p=1, q=1"]
        E --> F[("Pattern tensor<br/>n_walks x n_nodes x walk_len+1")]
    end

    subgraph TEACHER["EMA teacher — frozen, no_grad"]
        F --> G["online_rw_encoder"] --> H["online_subgraph_encoder"]
        H --> T[("online_target<br/>all patterns, unaugmented")]
    end

    subgraph STUDENT["Student — gradients flow"]
        F --> AUG["subgraph_augmentation<br/>mask features and pattern indices"]
        AUG --> FG["feature_gather<br/>visible walks only"]
        FG --> I["rw_encoder<br/>Transformer over walk steps"]
        I --> J["subgraph_encoder<br/>each node attends its own visible walks"]
        J --> K["append mask_token<br/>for masked walks"] --> L["subgraph_decoder"] --> M["linear_decoder → prediction"]
    end

    T --> N{"Loss"}
    M --> N
    N --> O["L2/L1 reconstruction on masked walks<br/>+ variance + covariance regularization"]
    O -.->|"ema_update"| TEACHER
```

The pattern tensor produced by the sampler has shape `[n_walks, n_nodes, walk_length + 1]` and is the single interface between the data subsystem and the model: `pretrain()`, `inference()`, and the fine-tuning `forward()` all consume exactly this `(graph, nodes)` pair.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L137-L137), [rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L4-L36), [graph_build.py](spaGFM/stRoamer/utils/graph_build.py#L9-L70), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L12-L20)

## Repository Layout and Module Boundaries

The top-level layout follows a deliberate separation: `scFM/` holds the external single-cell foundation models (scGPT, scConcept) checked out as git submodules — both are imported by the preprocessing module to normalize expression matrices — while `spaGFM/stRoamer/` contains the self-contained graph model package organized in a conventional `models/`, `utils/`, `training/`, `inference/`, `evaluation/` split. Each CLI entry point lives alongside the library function it wraps (`run_train.py` ↔ `CLI_run_train_ft.py`, `inference.py` ↔ `CLI_inference.py`), so programmatic and command-line users share identical code paths.

| Path | Responsibility | Key files |
|---|---|---|
| `spaGFM/stRoamer/models/` | Dual-encoder architecture, decoder, EMA teacher, fine-tuning heads | `stRoamer.py`, `encoder.py`, `stRoamer_ft.py` |
| `spaGFM/stRoamer/utils/` | Graph construction, RW sampling, dataset/sharding, masking ops, schedulers, metrics | `data_build.py`, `graph_build.py`, `rw_sampler.py`, `dataloader.py`, `training_func.py` |
| `spaGFM/stRoamer/training/` | DDP orchestration and pretrain/fine-tune loops | `run_train.py`, `train.py`, `train_ft.py` |
| `spaGFM/stRoamer/inference/` | Checkpoint loading and batched embedding extraction | `inference.py`, `run_inference.py`, `run_inference_ft.py` |
| `spaGFM/stRoamer/evaluation/` | Downstream benchmarking utilities | `CLI_evaluation.py` |
| `scFM/` | External submodules (scGPT, scConcept) used during preprocessing | `scGPT/`, `scConcept/` |
| `tutorials/` | Zero-shot and fine-tuning notebooks | `01_zeroshot_inference.ipynb`, `02_ft_inference.ipynb` |

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L8-L10), [stRoamer/__init__.py](spaGFM/stRoamer/__init__.py#L1-L15), [README.md](README.md#L15-L21)

## The Data Foundation: From AnnData to Random-Walk Patterns

Before the model ever runs, raw tissue data passes through a deterministic four-stage conversion. AnnData spatial coordinates are standardized into `obsm["spatial"]`, and the expression matrix is normalized to count scale through heuristic detection (the pipeline recognizes count-like, log1p-like, and scaled-log1p matrices, and can also reverse-engineer scale factors stored in `adata.var`). Spatial structure is captured by **Delaunay triangulation**: every tissue edge that survives a log-normal length filter (99th-percentile threshold by default) becomes an undirected graph edge. Finally, `torch_cluster.random_walk` with neutral parameters `p=1, q=1` launches one unbiased walk of length `walk_length + 1` per node per pattern index, batched at 8,192 nodes at a time and returned as a single `patterns` tensor.

The loading side mirrors this efficiency focus: `RWDataset` (a PyG `Dataset` over `*.pt` graph files) materializes random-walk shards to disk (optionally HDF5-compressed), supports `full_coverage` and `slice_balanced` sampling strategies, and offers an `on_the_fly` mode that skips pre-materialized shards entirely. Dataloader batches carry a `map_index` remap so the training loop reconstructs `[n_total_rw, -1, walk_length + 1]` index tensors against a deduplicated feature matrix.

Sources: [data_build.py](spaGFM/stRoamer/utils/data_build.py#L153-L189), [graph_build.py](spaGFM/stRoamer/utils/graph_build.py#L9-L56), [rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L7-L36), [dataloader.py](spaGFM/stRoamer/utils/dataloader.py#L33-L115), [train.py](spaGFM/stRoamer/training/train.py#L58-L64)

## Core Model: The stRoamer Component Inventory

`stRoamer` is assembled from five trainable parts plus two frozen teacher copies. A key configurability detail: every part is an instance of the same `Transformer_Encoder` class, differentiated only by flags set in `__init__`. The random-walk encoder enables `pre_projection` (a linear lift from gene-feature dimension to `hidden_dim`), `duo_embedding` (returns both the first-token embedding and a mean-pooled embedding), and `simple_transformer` (stock `nn.TransformerEncoder`); the subgraph encoder and decoder run with all flags off, using a custom per-layer scheme of pre-norm + residual connections. All three share one `hidden_dim`, and each internal FFN is sized at `4 × hidden_dim`.

| Component | Class / type | Configuration flags | Role |
|---|---|---|---|
| `rw_encoder` | `Transformer_Encoder` | `pre_projection=True`, `duo_embedding=True`, `simple_transformer=True` | Encodes each walk's step sequence |
| `subgraph_encoder` | `Transformer_Encoder` | all `False` (pre-norm + residual) | Aggregates a node's visible walk embeddings |
| `subgraph_decoder` | `Transformer_Encoder` | all `False` | Decodes the full (visible + mask-token) sequence |
| `linear_decoder` | `nn.Linear` | — | Projects reconstruction into target space |
| `mask_token` | learnable `nn.Parameter` | — | Placeholder embedding for masked walks |
| `online_rw_encoder`, `online_subgraph_encoder` | frozen `copy.deepcopy` | — | EMA teacher producing reconstruction targets |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L43-L88), [encoder.py](spaGFM/stRoamer/models/encoder.py#L6-L77)

## Hierarchical Encoding Semantics

The two encoders form a **two-level hierarchy over the same tensor**, and understanding the dimension bookkeeping is the key to reading this codebase. `feature_gather` first flattens the pattern tensor and indexes the expression matrix, producing a batch of `num_patterns × num_nodes` walks, each a sequence of `walk_length + 1` gene-expression vectors — so the first transformer attends *within* walks, over genomic steps. The output is reshaped to `[num_patterns, num_nodes, hidden_dim]` and then transposed, making `num_nodes` the batch and `num_patterns` the sequence dimension — so the second transformer attends *across* walks, and each cell's neighborhood representation is built only from that cell's own walks.

> [!TIP]
> The `torch.transpose(rw_feat, 0, 1)` pattern is the architectural pivot: it converts "sequence of genomic steps" into "sequence of neighborhood walks" without any data movement cost, which is what lets vanilla `nn.TransformerEncoderLayer` blocks model spatial neighborhoods at all.

At inference time this hierarchy yields two complementary embeddings: a **node embedding** (mean over all patterns of the walk encoder's start-token embedding) and a **subgraph embedding** (mean over walk steps of the subgraph encoder output), both upcast to fp32 before averaging for numerical stability. This two-output contract is what downstream tasks consume.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L129-L135), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L198-L221), [encoder.py](spaGFM/stRoamer/models/encoder.py#L49-L77)

## Pretraining Flow: Masking, Teacher Targets, and Reconstruction

The `pretrain()` method implements a masked-reconstruction objective with an asymmetric teacher-student split. Pattern indices are randomly permuted; the first `n_visible_rw` become the student's input and the remainder are masked. The **teacher path** runs the frozen EMA encoders under `torch.no_grad()` over *all* patterns with *no* augmentation, producing the `online_target`. The **student path** first augments its visible subset — zeroing features by column or row (`mask_feature`) and scrambling walk indices to `-1` or random nodes (`mask_patterns`) — then encodes only the visible walks. Learnable `mask_token`s are appended for the masked positions, the sequence is restored to its original order via the inverse permutation, and the decoder predicts embeddings for the masked walks.

> [!TIP]
> Reconstruction loss is computed **only at masked positions** against teacher targets, and the teacher is never augmented — the student must recover tissue context from a partially corrupted, partially withheld neighborhood. This is where the model's robustness to dropout-style data noise comes from.

Beyond reconstruction (selectable `l2`/`l1`), the objective adds two optional anti-collapse regularizers computed on the mean-pooled visible subgraph embeddings: a **variance loss** penalizing embedding dimensions whose standard deviation falls below `variance_target`, and a **covariance loss** penalizing off-diagonal covariance entries scaled by `covariance_weight` — a VICReg-style combination that keeps the representation space informative without negative pairs.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L148-L177), [training_func.py](spaGFM/stRoamer/utils/training_func.py#L5-L85), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L179-L196)

## Operating Modes and Entry Points

A single `forward()` dispatches on `params["mode"]`, giving the class three personalities. **Pretrain** and **adaptation** share the same objective (adaptation simply loads a checkpoint's `model_state` and merges its saved hyperparameters with CLI overrides first), while **inference** runs the unmasked two-embedding extraction described above. The fine-tuning variant `stRoamer_ft` subclasses `stRoamer`, overrides `forward()`, and adds task heads: optional CLS token, three pooling strategies (`cls`, `mean`, `attn` — attention pooling via a learnable score head), and a linear or two-layer MLP decoder, with backbone-freezing options for either or both encoders.

| Mode | Dispatch target | Entry script | Behavior |
|---|---|---|---|
| `pretrain` | `pretrain()` | `run_train.py` | Self-supervised masked reconstruction from scratch |
| `adaptation` | `pretrain()` | `run_train.py` + `--pretrained_model_path` | Continue pretraining with checkpoint params merged with overrides |
| `inference` | `inference()` | `inference.py`, `run_inference*.py` | Batched extraction of `(node_emb, subgraph_emb)` |
| fine-tune | `stRoamer_ft.forward()` | `train_ft.py`, `run_inference_ft.py` | Task head training on frozen or partially frozen backbone |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L223-L229), [run_train.py](spaGFM/stRoamer/training/run_train.py#L71-L87), [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L8-L98), [inference.py](spaGFM/stRoamer/inference/inference.py#L36-L80)

## Training Infrastructure at a Glance

The orchestration layer is built for scale: multi-GPU training uses `DistributedDataParallel` with NCCL and a `DistributedSampler`; optimization uses AdamW with a linear LR scaling rule (`lr × world_size × grad_accum_steps`); mixed precision supports both fp16 (with `GradScaler`) and bf16; and gradient accumulation, gradient clipping, step-wise checkpointing, and W&B logging (rank 0 only) are all governed by config. The EMA teacher is refreshed every `ema_update_every` optimizer steps in fp32 to avoid precision loss in the small `(1 − α)` update. An online evaluation hook can fire at configurable step intervals, and a distributed stop-flag terminates all ranks once `train_steps` is reached. The released model zoo reflects two scales of this architecture: 36M- and 317M-parameter checkpoints for human and mouse, hosted on HuggingFace.

Sources: [run_train.py](spaGFM/stRoamer/training/run_train.py#L142-L155), [train.py](spaGFM/stRoamer/training/train.py#L28-L31), [train.py](spaGFM/stRoamer/training/train.py#L92-L93), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L89-L106), [train.py](spaGFM/stRoamer/training/train.py#L136-L171), [README.md](README.md#L43-L47)

## Suggested Reading Path

This overview established the system skeleton; the Deep Dive pages verify each mechanism in isolation. A recommended progression for intermediate developers:

1. **Serialization first** — understand why walks-as-sequences works: [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization), then the model that consumes them: [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline)
2. **The learning signal** — how the loss is constructed: [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective), and how the teacher stays stable: [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization)
3. **Data pipeline cluster** — [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion), [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction), [Random Walk Pattern Sampling](13-random-walk-pattern-sampling), [Expression Matrix Scale Normalization](14-expression-matrix-scale-normalization)
4. **Training system cluster** — [Distributed Pretraining and Mixed Precision](15-distributed-pretraining-and-mixed-precision), [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies), [Data Splitting Strategies](17-data-splitting-strategies)
5. **Inference and evaluation cluster** — [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction), [Downstream Task Benchmarking](19-downstream-task-benchmarking), [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics)
6. **Practical reference** — [Command-Line Tools Reference](21-command-line-tools-reference)

If you arrived here from [Overview](1-overview) or [Quick Start](2-quick-start), path steps 1–2 are the natural continuation; hands-on users may prefer to jump directly to the tutorials-backed pages [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial) and [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial) first, then return for the internals.