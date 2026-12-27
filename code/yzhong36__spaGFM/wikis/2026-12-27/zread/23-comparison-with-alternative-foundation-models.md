

This page explains how spaGFM relates to the single-cell foundation models vendored in this repository — [scGPT](https://github.com/bowang-lab/scGPT) and [scConcept](https://github.com/theislab/scConcept). Rather than treating them as pure competitors, the codebase establishes a precise architectural relationship: the alternative models supply **gene-level cell representations without spatial context**, while spaGFM consumes those representations as node features on a cellular graph and adds **tissue-level neighborhood context** through random-walk serialization. This page covers the integration architecture, the embedding dispatch mechanism, the conceptual differences between the three models, and the shared benchmarking harness that makes head-to-head evaluation apples-to-apples.

Sources: [README.md](/README.md#L47-L51), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L8-L9)

## The Dual Role of Alternative Foundation Models

The foundational insight of this comparison is that scGPT and scConcept appear in spaGFM's pipeline **twice**: first as upstream feature extractors whose cell embeddings initialize graph node features, and second as standalone baselines whose embeddings sit alongside spaGFM's outputs in the same AnnData object, ready to be scored by identical downstream tasks. The README acknowledges both codebases as "adapted for our work", and the zero-shot tutorial's final AnnData state makes this concrete — a single `obsm` slot simultaneously holds `'X_scGPT'` (the input features) and `'X_node_emb_wl_8'`, `'X_subgraph_emb_wl_8'` (spaGFM's outputs).

The following concept diagram shows the data flow and how each model's embeddings coexist in one AnnData object:

```mermaid
flowchart TB
    subgraph input["AnnData Input (counts + spatial coords)"]
        AD["adata.X + adata.obsm['spatial']"]
    end

    subgraph fm["Alternative Foundation Models (scFM/ submodules)"]
        SG["scGPT<br/>scgpt.tasks.embed_data"]
        SC["scConcept<br/>concept.extract_embeddings"]
    end

    AD -->|"model_dir contains 'scGPT'"| SG
    AD -->|"model_dir contains 'scConcept'"| SC

    SG -->|adata.obsm['X_scGPT']| INIT
    SC -->|adata.obsm['X_scConcept']| INIT

    INIT["initial_pyG_graph<br/>Delaunay edge_index + x_key"]
    INIT --> G["PyG Cellular Graph"]

    subgraph spagfm["spaGFM (stRoamer)"]
        RW["Random Walk Serialization"]
        ENC["Dual Transformer Encoder"]
        RW --> ENC
    end

    G --> RW

    ENC --> OUT1["obsm['X_node_emb_wl_N']"]
    ENC --> OUT2["obsm['X_subgraph_emb_wl_N']"]

    subgraph bench["Shared Benchmarking Harness"]
        EVAL["CLI_evaluation.py<br/>--embedding-attr <obsm key>"]
    end

    OUT1 --> EVAL
    OUT2 --> EVAL
    SG -.->|"standalone baseline"| EVAL
    SC -.->|"standalone baseline"| EVAL
```

The dashed arrows mark the second role: `X_scGPT` and `X_scConcept` can be passed directly to the same evaluation entry point that scores spaGFM embeddings, so baseline and system performance are measured with identical heads and metrics.

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L276-L358), [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L284), [README.md](/README.md#L47-L51)

## Integration Architecture: Git Submodules Under scFM/

Both alternative models are vendored as **git submodules** under the top-level `scFM/` directory, not reimplemented. The README instructs cloning with `--recurse-submodules` so these external dependencies are checked out, and `environment.yaml` installs both as editable packages (`-e ./scFM/scGPT` and `-e ./scFM/scConcept`). The tutorial confirms the paths at runtime: the feature initializer is pointed at `model_path/scFM/scGPT_human`, and inference logs show spaGFM calling directly into `scFM/scGPT/scgpt/tasks/cell_emb.py`.

One dependency detail is diagnostic: `environment.yaml` pins a JAX/Flax/Optax/Chex stack (`jax>=0.4.3,<0.5`, `flax<0.9`, `optax<0.2.6`, `chex<0.1.90`, `orbax-checkpoint<0.6`) alongside the PyTorch 2.10 stack. The JAX lineage belongs to scConcept, meaning the repository carries **two deep-learning runtimes side by side** — spaGFM and scGPT on PyTorch, scConcept on JAX — unified only at the AnnData boundary.

| Component | Location | Runtime | Installation | Citation |
|---|---|---|---|---|
| scGPT | `scFM/scGPT` (submodule) | PyTorch 2.10 | `-e ./scFM/scGPT` | [environment.yaml](/environment.yaml#L52) |
| scConcept | `scFM/scConcept` (submodule) | JAX/Flax | `-e ./scFM/scConcept` | [environment.yaml](/environment.yaml#L53) |
| JAX stack for scConcept | — | JAX 0.4.x, Flax <0.9 | pip deps | [environment.yaml](/environment.yaml#L28-L34) |
| spaGFM itself | `spaGFM/stRoamer` | PyTorch 2.10 + PyG | `pip install -e .` | [README.md](/README.md#L25-L33) |

Sources: [README.md](/README.md#L13-L24), [environment.yaml](/environment.yaml#L48-L53), [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L176)

## Embedding Dispatch: The initial_pyG_graph Mechanism

The single integration point between spaGFM and the alternative models is `initial_pyG_graph` in `data_build.py`. It dispatches on a simple naming convention: if the `model_dir` string contains `'scGPT'`, the scGPT branch executes; if it contains `'scConcept'`, the scConcept branch executes; anything else raises a `ValueError`. Both branches end identically — a Delaunay `edge_index` is built from spatial coordinates and stored in `adata.uns["pyG_graph"]` alongside an `x_key` pointing at whichever obsm slot holds the chosen model's embeddings.

The two branches differ meaningfully in their interfaces:

| Aspect | scGPT branch | scConcept branch |
|---|---|---|
| Entry call | `scgpt_tasks.embed_data(...)` | `scConcept(cache_dir=...)` + `load_config_and_model` |
| Artifacts required | model directory (e.g. `scFM/scGPT_human`) | `config.yaml`, `model.ckpt`, `gene_mappings` |
| Gene identification | matched against vocabulary (60,697 genes; 958/960 matched in tutorial) | `map_gene_names_to_ids(species=..., gene_names=...)` → `adata.var['gene_id']` |
| Species handling | implicit in checkpoint | explicit `species` arg, defaults to `'hsapiens'` |
| Failure recovery | none needed | direct-path load falls back to `load_config_and_model(model_name=...)` |
| Determinism | `set_seed(12345)` before embedding | `set_seed(12345)` before extraction |
| Output obsm key | `X_scGPT` | `X_scConcept` (from `result['cls_cell_emb']`) |

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L305-L346), [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L348-L355)

> [!TIP]
> The scConcept branch's fallback logic (`_model_name_from_model_dir`, data_build.py#L269-L274) means you can pass either a fully populated checkpoint directory or just a model name encoded in the directory leaf — anything after the `scConcept_` prefix is extracted as the fallback `model_name`. This matters when pre-downloaded artifacts live in a HuggingFace snapshot whose layout differs from the direct-path convention.

## Conceptual Comparison: Single-Cell Models vs. the Graph Foundation Model

Beyond code mechanics, the three models occupy distinct positions on the modality axis. scGPT and scConcept operate on **expression profiles alone** — each cell is embedded independently of tissue geometry. spaGFM takes those per-cell representations as *node features* and layers spatial structure on top: a Delaunay graph over `obsm['spatial']` (threshold-filtered at 0.99), random-walk neighborhood serialization, and a dual transformer encoder that emits both cell-level and **neighborhood-level** embeddings. This is why the tutorial trains one KNN classifier for cell type on `X_node_emb_wl_8` and a *separate* one for niche labels on `X_subgraph_emb_wl_8` — niche prediction requires the spatial graph structure that the standalone single-cell models do not produce.

| Property | scGPT | scConcept | spaGFM (stRoamer) |
|---|---|---|---|
| Input modality | Expression only | Expression only | Expression embeddings + Delaunay spatial graph |
| Cell embedding | `X_scGPT` | `X_scConcept` (`cls_cell_emb`) | `X_node_emb_wl_N` |
| Neighborhood embedding | — | — | `X_subgraph_emb_wl_N` |
| Spatial awareness | None | None | Random-walk serialized cellular neighborhoods |
| Role in this repo | Feature initializer + baseline | Feature initializer + baseline | Foundation model consuming either initializer |
| Checkpoint scale | vocab 60,697 genes | species-mapped gene IDs | 36M / 317M, human & mouse |

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L253-L267), [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L333-L348), [README.md](/README.md#L35-L43)

## The Fair-Comparison Harness: Model-Agnostic Evaluation

The repository enforces apples-to-apples comparison structurally rather than by convention. `CLI_evaluation.py` accepts any embedding via `--embedding-attr` — a graph attribute or, when loading `.h5ad` directly, an `obsm` key — and runs one of three heads (`linear_probe_node`, `knn_node`, `kmeans_node`) over repeated data splits (`--split-repeat 10` by default). Because the identical CLI scores `X_scGPT`, `X_scConcept`, `X_node_emb_wl_8`, or `X_subgraph_emb_wl_8`, a benchmark reduces to re-pointing one flag.

The metric registry in `model_downstream.py` groups the supported scores by task family, and `metric_eval.py` implements each with sklearn/torchmetrics backends:

| Task family | Metrics | Backend |
|---|---|---|
| Classification | `acc`, `acc_macro`, `f1`, `f1_macro` (CLI default), `mcc` | torchmetrics Accuracy / F1Score / MulticlassMatthewsCorrCoef |
| Regression | `rmse`, `mae` (NaN-safe per-column averaging) | NumPy |
| Clustering | `ari`, `nmi`, `silhouette` (silhouette requires raw embeddings) | sklearn |

Sources: [CLI_evaluation.py](/spaGFM/stRoamer/evaluation/CLI_evaluation.py#L17-L111), [model_downstream.py](/spaGFM/stRoamer/utils/model_downstream.py#L15-L17), [metric_eval.py](/spaGFM/stRoamer/utils/metric_eval.py#L21-L52)

## Running Your Own Comparison

A minimal end-to-end comparison workflow, based on the verified tutorial path:

1. **Choose the initializer** by swapping `model_dir` between `scFM/scGPT_human` and a `scConcept_*` checkpoint directory — `initial_pyG_graph` handles the rest, writing `X_scGPT` or `X_scConcept` plus the shared `pyG_graph` (Delaunay edges + `x_key`).
2. **Run spaGFM inference** to add `X_node_emb_wl_N` and `X_subgraph_emb_wl_N` to the same AnnData object.
3. **Score every obsm key identically** — call `CLI_evaluation.py` once per key, changing only `--embedding-attr` and `--output-suffix`, keeping `--method`, `--split`, and `--metric` fixed.

For the manual KNN label-transfer route shown in the tutorial, the pattern is a direct swap: fit `KNeighborsClassifier` on `reference.obsm['X_scGPT']` instead of `reference.obsm[cell_emb_name]` and the comparison runs through the identical reference/query protocol.

Sources: [data_build.py](/spaGFM/stRoamer/utils/data_build.py#L276-L286), [CLI_evaluation.py](/spaGFM/stRoamer/evaluation/CLI_evaluation.py#L60-L67), [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L344-L348)

> [!TIP]
> The harness's default `--split` value `low` draws low-abundance-label cell splits; for spatially explicit comparisons use `--split fov_group`, which holds out entire fields of view and drops train/val cells within `--split-buffer-hops` (default 48) graph hops of test cells — the only split that prevents spatial leakage between reference and query, and therefore the one that most differentiates graph-aware spaGFM from expression-only baselines.

## Where to Go Next

- For the exact inference commands that produce `X_node_emb_wl_N` / `X_subgraph_emb_wl_N`, follow [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial).
- For the fine-tuned counterpart of the comparison workflow, see [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial).
- For how the dual transformer encoder turns initialized node features into spatially aware embeddings, read [Architecture Overview](6-architecture-overview) and [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization).
- For automated variants of the benchmarking loop, see [Downstream Task Benchmarking](19-downstream-task-benchmarking) and [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics).
- For checkpoint options used as initializers and spaGFM weights alike, consult [Model Zoo and Pretrained Checkpoints](3-model-zoo-and-pretrained-checkpoints).