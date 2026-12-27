

This tutorial walks you through the complete **fine-tuning inference workflow** in spaGFM: loading a pretrained backbone, attaching a task-specific prediction head, training it on spatial transcriptomics data, and running label inference on held-out tissue samples. Unlike the zero-shot workflow covered in [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial), this page focuses on supervised fine-tuning where ground-truth labels are available for at least one training sample. All steps are verified against the executable notebook `tutorials/02_ft_inference.ipynb` and the `stRoamer` implementation it calls.

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L8-L17)

## Tutorial Scope: Niche Prediction on CosMx Lung Data

The demonstration task is **node-level label prediction** — assigning each cell a spatial niche label — on single-cell resolution human NSCLC data from the Bruker CosMx platform. The dataset ships with the pretrained model download and contains three replicate lung tissue samples, organized as a classic cross-sample generalization setup: Rep1 for training, Rep2 for validation, and Rep3 for testing. Each graph carries **512-dimensional scGPT-initialized node features**, roughly 98,000–106,000 cells, and ~577,000–623,000 Delaunay edges, with cells belonging to one of **9 niche categories** (e.g., `tumor interior`, `tumor-stroma boundary`, `lymphoid structure`, `stroma`).

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L16-L17), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L183-L236)

| Split | Replicate | Cells (nodes) | Edges | Role |
|---|---|---|---|---|
| Train | Lung5_Rep1 | 98,002 | 577,056 | Optimize the classification head |
| Validation | Lung5_Rep2 | 105,800 | 623,500 | Select the best checkpoint (F1 Macro) |
| Test | Lung5_Rep3 | 97,809 | 576,278 | Report final generalization metrics |

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L183-L236), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L243-L247)

## End-to-End Pipeline at a Glance

The tutorial follows a six-step linear flow. Steps 1–3 are data engineering; step 4 trains the task head on top of the pretrained encoders; steps 5–6 run and evaluate inference. Note that the same random-walk sampling machinery (`get_patterns`) is reused in both training and inference, guaranteeing that the model sees structurally consistent inputs across both phases.

```mermaid
flowchart TD
    A["Step 1: snapshot_download<br/>tinywind123/spaGFM from Hugging Face"] --> B["Step 2: initial_pyG_graph<br/>Delaunay graph + scGPT 512-d node features"]
    B --> C["Step 3: graph_from_h5ad<br/>encode labels → graph.niche / graph.y"]
    C --> D["Step 4: run_ft<br/>stRoamer-36M backbone + attn-pooling head"]
    D --> E["Checkpointing<br/>best_model.pt by Val F1 Macro"]
    E --> F["Step 5: run_inference_ft<br/>→ attn_weights [N, 128, 1] + logits [N, 9]"]
    F --> G["Step 6: Evaluate<br/>per-niche precision/recall/F1 → adata.obs"]
```

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L74-L79), [rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L4-L36)

Inside the model, the fine-tuning forward pass composes the frozen random-walk encoder with a trainable subgraph encoder and task head:

```mermaid
flowchart LR
    G["PyG graph<br/>x [N, 512], edge_index"] --> P["get_patterns<br/>[n_walks, N, walk_length+1]"]
    P --> RW["rw_encoder<br/>frozen"]
    RW --> SUB["subgraph_encoder<br/>trainable"]
    SUB --> POOL["pool_attn<br/>softmax over walk tokens"]
    POOL --> DEC["mlp_decoder<br/>512 → 9 logits"]
    DEC --> OUT[("attn_weights + logits")]
```

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L66-L99), [rw_sampler.py](spaGFM/stRoamer/utils/rw_sampler.py#L4-L36)

## Step 1: Acquire the Pretrained Backbone

Fine-tuning starts from a pretrained checkpoint downloaded via `snapshot_download` from the `tinywind123/spaGFM` Hugging Face repository. The download bundle contains the model collection (multiple sizes), the `spaGFM/scFM/scGPT_human` gene-embedding directory, and the `demo_data/` folder holding the three CosMx `.h5ad` replicates. The tutorial uses **spaGFM-36M** (`spaGFM/human_36M.pt`) as the backbone; the notebook notes that **spaGFM-317M** can be swapped in to probe whether extra capacity improves performance.

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L74-L79), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L285-L286)

## Step 2: Build Cellular Graphs with scGPT-Initialized Features

Each AnnData object is converted into a cellular graph with `initial_pyG_graph`, which standardizes spatial coordinates, builds the Delaunay neighborhood graph, and initializes node features by running gene expression through scGPT (`X_scGPT`, 512-d). Coordinate handling is flexible: if `adata.obsm['spatial']` is already populated, the `coord_x`/`coord_y` columns are ignored; otherwise they are read from `adata.obs` and written into `obsm['spatial']` internally.

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L149-L163), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L12-L20)

| Argument | Tutorial value | Purpose |
|---|---|---|
| `adata` | AnnData object | Cell × gene expression matrix + coordinates |
| `model_dir` | `<model_path>/scFM/scGPT_human` | scGPT vocabulary/weights for feature embedding |
| `gene_col` | `'index'` | Column in `adata.var` holding gene names |
| `batch_size` | `256` | Batching for the scGPT embedding pass |
| `coord_x` / `coord_y` | `'raw_sdimx'` / `'raw_sdimy'` | Fallback spatial coordinate columns in `adata.obs` |

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L155-L162), [data_build.py](spaGFM/stRoamer/utils/data_build.py#L12-L20)

The result of this step is an AnnData whose `adata.uns['pyG_graph']` stores the serialized PyG graph — this is what makes the subsequent `graph_from_h5ad` reconstruction possible.

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L96-L163)

## Step 3: Assemble Train/Validation/Test Graphs

Graph construction and label injection are two distinct operations. `graph_from_h5ad` extracts the pre-built PyG `Data` object from `adata.uns['pyG_graph']` (raising a clear `KeyError`/`TypeError` if the dict or its `edge_index`/`x` contract is missing). Labels are handled separately in the notebook: string niche labels are sorted into a deterministic `label_to_code` mapping, encoded as `int64` tensors, and attached to each graph as `graph.niche`, `graph.y`, and a human-readable `graph.label_mapping` dict. This design keeps the graph payload reusable across tasks while making supervision explicit and auditable.

Sources: [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L64-L73), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L240-L277)

> [!TIP]
> The label mapping is built from the **union of unique labels across all splits** (`set().union(*...)`), so a niche present only in the test set still occupies a class slot rather than crashing mid-training. Any label outside the mapping triggers an explicit `ValueError` listing the missing categories.

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L253-L269)

## Step 4: Configure and Launch Fine-Tuning

Fine-tuning is driven entirely by the `ft_params` dictionary passed to `run_ft`, alongside three positional inputs: the pretrained `model_file`, the training graph, and the optional validation graph. The tutorial's configuration selects **attention pooling** (`subgraph_pooling='attn'`) — required for the inference API to return per-walk attention weights — with a linear decoder over 9 classes, an unfrozen subgraph encoder, and bf16 mixed precision.

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L314-L339), [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L36-L55)

### Fine-Tuning Parameter Reference

| Parameter | Tutorial value | Effect |
|---|---|---|
| `walk_length` | `8` | Random-walk neighborhood size per pattern |
| `mode` | `'train'` | Relaxes checkpoint loading (`strict=False`) to allow new head weights |
| `task_type` | `'classification'` | Selects cross-entropy loss + macro-F1 metric (vs. `'regression'` → MSE) |
| `save_path` | `'spaGFM_model_ft'` | Output directory for checkpoints |
| `subgraph_cls_token` | `False` | No learned CLS token prepended to walk tokens |
| `subgraph_pooling` | `'attn'` | Attention pooling over walk embeddings (only option supported at inference) |
| `output_dim` | `len(label_mapping)` = 9 | Decoder output classes |
| `linear_decoder` | `True` | Single `Linear(512, 9)` head instead of 2-layer MLP |
| `frozen_backbone` | `False` | Subgraph encoder trains; RW encoder stays frozen either way |
| `ft_batch_size` | `250` | Nodes per optimization step |
| `epochs` | `5` | Training epochs |
| `save_epoch_wise_size` | `5` | Persist `epoch_N.pt` every N epochs |
| `lr` | `0.001` | Adam learning rate |
| `use_amp` | `True` | bf16 autocast (GradScaler is engaged only for `float16`) |
| `model_file` | `spaGFM/human_36M.pt` | Pretrained backbone checkpoint |

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L315-L339), [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L37-L44), [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L60-L78)

### What `run_ft` Does Internally

`run_ft` fixes the seed (`2025`), instantiates `stRoamer_ft` from the pretrained checkpoint, then **materializes random-walk pattern tensors once** for the train and validation graphs via `get_patterns` (batch size 8,192) before entering the epoch loop. Loss and metric selection is driven by `task_type`: classification uses `F.cross_entropy` with `torchmetrics.F1Score(macro)`, regression uses MSE with `MeanSquaredError`. Both graphs are moved to the training device up front to avoid implicit CPU→GPU copies during indexing.

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L36-L111)

**Checkpointing policy** is two-tiered: `epoch_N.pt` snapshots are written every `save_epoch_wise_size` epochs, while `best_model.pt` is overwritten whenever the validation metric improves. Improvement direction is task-aware — higher is better for classification F1, lower is better for regression MSE. Each checkpoint is a dict containing `epoch`, `model_state`, `optimizer_state`, `params` (pretraining configuration), and `ft_params`, which is exactly the payload inference later consumes.

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L18-L33), [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L115-L127)

The observed training curve converged quickly: validation F1 Macro climbed from 0.508 (epoch 1) to 0.610 (epoch 3), after which later epochs were retained as periodic snapshots but not as best checkpoints.

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L298-L310)

### Backbone Freezing Semantics

The `stRoamer_ft` constructor enforces a two-level transfer-learning policy. With `frozen_backbone=True`, **both** encoders are frozen and set to eval mode. With `frozen_backbone=False` (the tutorial setting), the RW encoder is *always* frozen and only the subgraph encoder trains. The `mode='train'` flag additionally loads the pretrained state dict with `strict=False`, permitting the randomly initialized decoder and pooling layer to coexist with backbone weights; inference mode later reloads with `strict=True`, so the checkpoint you publish must contain every parameter.

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L46-L63)

> [!TIP]
> Because `run_inference_ft` reads `ft_params` from the saved checkpoint (not from your live script), the pooling strategy and output dimension used at inference are those recorded during training. Changing `subgraph_pooling` after training without re-fine-tuning will cause a `strict=True` load failure or a shape mismatch.

Sources: [run_inference_ft.py](spaGFM/stRoamer/inference/run_inference_ft.py#L6-L17), [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L63)

## Step 5: Run Fine-Tuned Inference on the Test Graph

Inference is a single call: `run_inference_ft(test_graph, 'spaGFM_model_ft/best_model.pt', device, use_amp=True)`. The wrapper loads the checkpoint with `weights_only=True`, restores the recorded `ft_params`, re-deterministically seeds sampling (`set_seed(2025)`), samples fresh random-walk patterns for the test graph, and hands everything to `inference_ft`.

Sources: [run_inference_ft.py](spaGFM/stRoamer/inference/run_inference_ft.py#L6-L17)

`inference_ft` enforces two input invariants before touching the model: the pattern tensor must have exactly as many node slots as the graph has nodes, and it must be 3-D with shape `[n_walks, num_nodes, walk_length+1]`. It then runs the model in eval mode with bf16/fp16 autocast (bf16 is also permitted on CPU) in batches of 256 nodes, concatenating per-batch outputs.

Sources: [inference_ft.py](spaGFM/stRoamer/inference/inference_ft.py#L19-L68)

The call returns two tensors:

| Output | Observed shape | Semantics |
|---|---|---|
| `test_attn_weights` | `[97,809, 128, 1]` | Softmax contribution score of each of the 128 random walks to that cell's prediction — an interpretable spatial-context attribution map |
| `test_logits` | `[97,809, 9]` | Raw class scores per cell; `argmax` yields the predicted niche |

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L344-L382), [inference_ft.py](spaGFM/stRoamer/inference/inference_ft.py#L51-L65)

The 128 walks per node is not a training-time setting — it is inherited from the pretrained checkpoint's `n_total_rw` parameter, which `run_ft` propagates into `ft_params` when the key is absent.

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L55-L56), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L369-L370)

## Step 6: Evaluate, Visualize, and Persist Predictions

Evaluation is performed in pure NumPy on CPU tensors: predictions come from `test_logits.argmax(dim=1)`, and per-niche support/predicted-count/true-positive counts are computed with `np.bincount`. From these, precision, recall, and F1 are derived per niche, then aggregated into macro F1, support-weighted F1, and overall accuracy. Predictions are written back into the test AnnData as `obs['pred_niche']` (a `pd.Categorical` with all niche categories) and `obs['correct_niche_pred']` (boolean correctness mask), enabling downstream spatial error analysis such as plotting misclassified cells back onto tissue coordinates.

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L571-L615)

**Reference results** on Lung5_Rep3 with the spaGFM-36M backbone (5 epochs, lr 0.001, bf16):

| Metric | Value |
|---|---|
| Overall accuracy | 0.7517 |
| Weighted F1 (by niche support) | 0.7608 |
| Macro F1 (mean of per-niche F1) | 0.5280 |

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L403-L407)

The macro/weighted F1 gap is instructive: abundant niches (`stroma`: 23,520 cells, F1 0.72; `lymphoid structure`: 22,147 cells, F1 0.85) dominate the weighted score, while rare niches collapse — `macrophages` has only 3 test cells (F1 0.00) and `immune` 323 cells (F1 0.09). This is a class-imbalance signature; the stratified table and twin bar plots in the notebook make it directly visible.

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L425-L554), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L617-L628)

## Troubleshooting Guide

| Symptom | Root cause | Fix |
|---|---|---|
| `ft_params must be provided` / `A training graph must be provided` | Calling `run_ft` without required arguments | Pass a populated `ft_params` dict and `train_graph` (or legacy `graph`) |
| `KeyError: ... is missing adata.uns['pyG_graph']` | AnnData was not processed by `initial_pyG_graph` first | Run Step 2 before `graph_from_h5ad` |
| `ValueError: Unknown task type` | `task_type` not in `{'classification', 'regression'}` | Use a supported value; it drives both loss and metric selection |
| `ValueError: Node count mismatch` at inference | Pattern tensor generated for a different graph | Always call `get_patterns` (via `run_inference_ft`) on the same graph you pass in |
| `ValueError: Currently only attention-based subgraph pooling is supported` | Trained with `subgraph_pooling='mean'` or `'cls'` | Set `subgraph_pooling='attn'` in `ft_params` before training |
| Checkpoint load failure at inference (`strict=True`) | Live `ft_params` diverge from those saved in the checkpoint | Keep `output_dim`, pooling, and decoder config consistent with training |
| Rare niches score F1 ≈ 0 | Extreme label imbalance (e.g., 3 `macrophages` cells) | Not a bug — interpret via the weighted F1 and stratified table |

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L36-L78), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L64-L73), [inference_ft.py](spaGFM/stRoamer/inference/inference_ft.py#L19-L68), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L425-L448)

## Where to Go Next

This tutorial is the supervised counterpart to the embedding-only workflow; the following pages deepen each stage you just executed:

- For the unsupervised path that skips Steps 3–4 entirely, continue with [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial), and review [Model Zoo and Pretrained Checkpoints](3-model-zoo-and-pretrained-checkpoints) when choosing between the 36M and 317M backbones.
- To understand why frozen RW features plus a trainable subgraph encoder works, read [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline) and [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies).
- For the mechanics behind `initial_pyG_graph` and `get_patterns`, see [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion), [Delaunay Spatial Graph Construction](12-delaunay-spatial-graph-construction), and [Random Walk Pattern Sampling](13-random-walk-pattern-sampling).
- For metric definitions and the per-niche evaluation table in depth, consult [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics); for headless CLI equivalents of Steps 4–5, see [Command-Line Tools Reference](21-command-line-tools-reference).
