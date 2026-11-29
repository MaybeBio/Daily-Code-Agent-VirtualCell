

DeepSpot2Cell's training is a thin orchestration layer over PyTorch Lightning: a single entry script translates a YAML configuration into datasets, dataloaders, a `LightningModule`, and a `Trainer`, while all optimization logic lives inside the model itself. This page explains exactly how `python scripts/train.py --config configs/training.example.yaml` becomes a supervised training run — the launch sequence, the component binding, the batch contract Lightning sees, the callback stack, the epoch lifecycle, and the artifacts a finished run produces. It covers the *workflow*; the mathematical loss formulations are detailed in [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency), and the model internals in [DeepSet Phi-Rho Ensemble Design](8-deepset-phi-rho-ensemble-design).

Sources: [train.py](scripts/train.py#L329-L388), [training.example.yaml](configs/training.example.yaml#L1-L4)

## End-to-End Launch Sequence

The `main()` function in `scripts/train.py` is a strictly ordered composition pipeline: config → seed → datasets → persisted statistics → dataloaders → model → trainer → `fit`. Each stage depends only on the outputs of its predecessors, which means a failure at any stage (e.g., malformed split IDs) halts execution before any GPU resources are allocated. Two details are worth noting in the ordering: normalization statistics are saved to disk *before* dataloaders are built, guaranteeing that inference-time statistics always exist even if training crashes mid-run; and model dimensions are never written in the config — they are inferred from a real data sample (covered in the next-but-one section).

```mermaid
flowchart TB
    A["python scripts/train.py --config training.yaml"] --> B["load_config<br/>YAML → dict"]
    B --> C["resolve output_dir<br/>runs/{experiment.name}"]
    C --> D["fix_seed<br/>global reproducibility"]
    D --> E["build_datasets<br/>DS2CDataset train + val"]
    E --> F["save_dataset_statistics<br/>dataset_stats.pt"]
    F --> G["build_dataloaders<br/>torch DataLoader × 2"]
    G --> H["build_model<br/>dims inferred from train_ds[0]"]
    H --> I["build_trainer<br/>callbacks + CSVLogger"]
    I --> J["trainer.fit"]
    J --> K["best-val.ckpt<br/>last.ckpt<br/>logs/ CSVs"]
```

Sources: [train.py](scripts/train.py#L329-L388), [train.py](scripts/train.py#L74-L99), [train.py](scripts/train.py#L209-L257)

## Configuration-to-Component Binding

Every top-level YAML section maps deterministically onto one constructor in `train.py`, so reading a config is reading the training run. The `experiment` section controls the output directory (`{output_dir}/{name}/`) and the global random seed; `data` and `normalization` are consumed together by `build_datasets` as keyword arguments to `DS2CDataset`; `dataloader` parameterizes plain `torch.utils.data.DataLoader` instances; `model` is forwarded almost verbatim as constructor kwargs to the `DeepSpot2Cell` LightningModule; and `trainer` feeds `build_trainer`. The full semantics of every key are documented in [Configuration Reference](20-configuration-reference) and introduced gently in [Configuration Files Primer](5-configuration-files-primer).

| YAML Section | Consumed By | Constructed Artifact |
|---|---|---|
| `experiment` | `main()` | Output directory, global seed |
| `data` (splits, variant, model_name) | `build_datasets()` | Train/val `DS2CDataset` |
| `normalization` | `build_datasets()` via `common_kwargs` | Scaler state inside each dataset |
| `dataloader` | `build_dataloaders()` | Two `torch.utils.data.DataLoader` |
| `model` | `build_model()` | `DeepSpot2Cell` (LightningModule) |
| `trainer` | `build_trainer()` | `L.Trainer` + callback stack |

The dataloader stage applies a few pragmatic defaults beyond the config: `pin_memory` is enabled automatically whenever CUDA is available, validation workers are capped at half the training workers, and only the train loader shuffles. The dataset itself (patch enumeration, neighbor context, balancing via `max_patches_per_sample`/`target_patches_per_sample`) is the subject of [Dataset Class and Neighbor Context](16-dataset-class-and-neighbor-context).

Sources: [train.py](scripts/train.py#L102-L174), [train.py](scripts/train.py#L177-L206), [train.py](scripts/train.py#L209-L257), [train.py](scripts/train.py#L260-L326), [training.example.yaml](configs/training.example.yaml#L6-L104)

## Dataset Wiring, Scaler Sharing, and the Batch Contract

`build_datasets` instantiates the training dataset with `shuffle=True` and the validation dataset with `shuffle=False`, both sharing the same normalization flags. Critically, it then copies the fitted scaler objects from train to validation: when `standard_scaling` and `normalize` are active, the validation dataset receives `train_ds.cell_scaler` and `train_ds.spot_scaler`; when `minmax` is active, all six min/max/range attributes are transferred attribute-by-attribute. Immediately afterward, `save_dataset_statistics` serializes this state to `dataset_stats.pt` — the contract that lets inference later reproduce the exact same transformation (see [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence)).

> [!TIP]
> Validation data must be transformed with statistics fitted *only on training data*. If `DS2CDataset` were allowed to fit its own scalers on the validation split, `val_loss` would be computed on a different scale than training, silently corrupting early stopping and model selection.

What Lightning actually receives at each step is a dictionary of tensors. The schema below is the interface between the data pipeline and the model — confirmed both by the batch unpacking in `training_step` and by the debug-mode sanity check that prints shapes before training starts:

| Batch Key | Shape | Role |
|---|---|---|
| `cell_embeddings` | `[B, Max_Cells, Dim]` | Morphology embeddings per cell (Dim = foundation model output) |
| `spot_expression` | `[B, G]` | Spot-level expression regression target |
| `cell_expressions` | `[B, C, G]`, only if `cell_gt_available` | Per-cell ground truth for diagnostic metrics |
| `cell_mask` | `[B, Max_Cells]` | 1 = real cell, 0 = padding |
| `neighb_embeddings` | `[B, 1+N, Dim]` | Own-spot + neighbor patch context |
| `neighb_masks` | `[B, 1+N]` | Validity mask over the context slots |
| `cell_centroids` | `[B, C, 2]` | Normalized (x, y) coordinates for positional encoding |
| `is_inside_spot` | `[B, Max_Cells]` | 1 = cell lies within the spot boundary |

Sources: [train.py](scripts/train.py#L102-L174), [train.py](scripts/train.py#L74-L99), [train.py](scripts/train.py#L363-L380), [model.py](deepspot2cell/model.py#L526-L535)

## Model Instantiation by Introspection

`build_model` never hard-codes network dimensions. It pulls `train_ds[0]`, reads `input_size` from the last axis of `cell_embeddings` and `output_size` from `spot_expression`, then constructs `DeepSpot2Cell` with those values plus the `model` config section forwarded as kwargs. This design means the same training script works unchanged across foundation-model embeddings (768-d phikonv2 vs. 1536-d hoptimus1) and across gene panels of any length.

Inside the `DeepSpot2Cell` constructor, `save_hyperparameters(ignore=["gene_embs"])` records every argument into the checkpoint, and the `loss_type` string is resolved once to a callable: `"mse"`, `"pearson_mse"`, `"huber"`, or `"pearson_huber"` (an unknown value raises immediately). The loss selection table below is the workflow-relevant summary; the mathematical behavior of each variant, including the auxiliary `spot_consistency_loss`, is analyzed in [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency).

| `loss_type` | Composition | Character |
|---|---|---|
| `"mse"` (default) | `F.mse_loss` alone | Pure magnitude fidelity |
| `"pearson_mse"` | MSE + `mean(1 − per-gene Pearson r)` | Adds correlation pressure on top of magnitude |
| `"huber"` | `F.huber_loss(delta=huber_delta)` | Outlier-robust magnitude |
| `"pearson_huber"` | Huber + correlation term | Robust magnitude + shape alignment |

> [!TIP]
> Because `save_hyperparameters` persists all constructor arguments, a saved checkpoint fully rehydrates the LightningModule — downstream scripts can call `DeepSpot2Cell.load_from_checkpoint(...)` without re-passing architecture or optimizer settings. Only `dataset_stats.pt` must be supplied separately to decode outputs back into expression space.

Sources: [train.py](scripts/train.py#L209-L257), [model.py](deepspot2cell/model.py#L182-L248), [loss.py](deepspot2cell/loss.py#L5-L30)

## Trainer Assembly and Callback Stack

`build_trainer` composes four callbacks and one logger. `EarlyStopping` and the first `ModelCheckpoint` deliberately share the same `monitor` string from `trainer.early_stopping` — by default `val_loss` with `mode: min` — so the best checkpoint and the stopping decision can never disagree about what "best" means. Switching the monitor to `val_spot_pearson` (with `mode: max`) re-pointing both mechanisms is a single config edit. A second, monitor-less `ModelCheckpoint` writes `last.ckpt` every epoch regardless of metric trajectory, providing a resume point after preemption on shared clusters.

| Trainer Option | Example Default | Behavior |
|---|---|---|
| `max_epochs` | `100` | Hard ceiling on training length |
| `accelerator` / `devices` | `auto` / `1` | Hardware selection |
| `precision` | `32` | `16` enables mixed precision |
| `accumulate_grad_batches` | `1` | Effective batch enlargement |
| `gradient_clip_val` | not set (off) | Forwarded directly to the Trainer |
| `log_every_n_steps` | `50` | CSV logging cadence |
| `early_stopping.monitor` | `val_loss` | Shared by EarlyStopping *and* best-checkpoint |
| `early_stopping.patience` | `10` | Epochs without improvement before halt |

The script also handles two operational environments transparently. For consumer GPUs, `torch.set_float32_matmul_precision("medium")` trades a little TF32 exactness for throughput. For HPC, `num_nodes` is read from the `SLURM_NNODES` environment variable, so multi-node jobs work without config changes.

A completed or halted run leaves four durable artifacts under `runs/{experiment.name}/`:

| Artifact | Produced By | Purpose |
|---|---|---|
| `checkpoints/best-val.ckpt` | `ModelCheckpoint` (monitored) | Model selection; input to evaluation scripts |
| `checkpoints/last.ckpt` | `ModelCheckpoint` (unmonitored) | Crash recovery / late-stage comparison |
| `logs/` CSV files | `CSVLogger` | Metric trajectories for run analysis |
| `dataset_stats.pt` | `save_dataset_statistics` | Normalization state for inference parity |

Sources: [train.py](scripts/train.py#L260-L326), [train.py](scripts/train.py#L339-L312), [training.example.yaml](configs/training.example.yaml#L184-L199), [train.py](scripts/train.py#L279-L302)

## Inside the Epoch: Step Hooks and Metric Aggregation

The LightningModule is where the training loop actually lives. In `training_step`, each batch is unpacked, outside-spot cells are zeroed via `is_inside_spot` (so they can neither contribute to nor pollute the prediction), the forward pass produces `spot_pred`, and the configured loss returns a scalar. When `aux_loss_weight > 0`, the forward pass additionally returns per-cell features, and the total objective becomes `main_loss + aux_loss_weight * spot_consistency_loss` — an auxiliary term enforcing that per-cell predictions sum to the spot target. If `cell_gt_available` is true (the Xenium diagnostic mode), per-cell predictions are also computed under `no_grad` and bucketed into inside-spot and outside-spot lists for epoch-end correlation metrics.

```mermaid
sequenceDiagram
    participant T as Trainer
    participant M as DeepSpot2Cell
    participant CB as Callbacks
    loop Each epoch
        loop Each train batch
            T->>M: training_step(batch)
            M->>M: mask outside-spot cells, forward, loss
            M->>T: log train_loss / train_aux_loss
            T->>T: backward + optimizer.step()
        end
        T->>M: on_train_epoch_end()
        M->>T: train_cell_*_pearson (if cell GT)
        loop Each val batch
            T->>M: validation_step(batch)
            M->>T: log val_loss / val_aux_loss
        end
        T->>M: on_validation_epoch_end()
        M->>T: val_spot_pearson, val_spot_spearman
        T->>CB: EarlyStopping / ModelCheckpoint evaluation
        T->>M: scheduler.step() (epoch interval)
    end
```

Metric computation is deferred to the epoch-end hooks: `validation_step` only appends detached predictions to in-memory buffers, then `on_validation_epoch_end` concatenates everything and logs spot-level Pearson (`safe_pearson`, mean over genes) and Spearman (via `torchmetrics`, NaN-sanitized), plus cell-level Pearson when ground truth exists. This accumulate-then-aggregate pattern keeps per-step overhead minimal while producing whole-epoch metrics — the same values the benchmark protocols consume later ([Benchmark Evaluation Protocols](19-benchmark-evaluation-protocols)).

| Logged Metric | Emitted From | Condition | Direction |
|---|---|---|---|
| `train_loss` / `val_loss` | step hooks, `on_epoch=True` | always | ↓ |
| `train_aux_loss` / `val_aux_loss` | step hooks | `aux_loss_weight > 0` | ↓ |
| `val_spot_pearson` | `on_validation_epoch_end` | always | ↑ |
| `val_spot_spearman` | `on_validation_epoch_end` | always | ↑ |
| `val_cell_inside_pearson`, `val_cell_outside_pearson` | `on_validation_epoch_end` | `cell_gt_available` | ↑ |
| `train_cell_inside_pearson`, `train_cell_outside_pearson` | `on_train_epoch_end` | `cell_gt_available` | ↑ |

Sources: [model.py](deepspot2cell/model.py#L526-L609), [model.py](deepspot2cell/model.py#L611-L694), [model.py](deepspot2cell/model.py#L696-L756), [loss.py](deepspot2cell/loss.py#L33-L55), [loss.py](deepspot2cell/loss.py#L79-L85)

## Optimization and Learning-Rate Scheduling

`configure_optimizers` returns AdamW with the configured `lr` and `weight_decay`, then applies one of three schedule regimes based on two config keys, `warmup_epochs` and `cosine_epochs`. With both at zero (the example config's default), training runs at constant LR — the dict returned contains only the optimizer. With a warmup only, a `LinearLR` ramps LR from 10% to 100% over `warmup_epochs`. With both set, a `SequentialLR` chains the warmup into a `CosineAnnealingLR` whose horizon is `cosine_epochs − warmup_epochs`, decaying toward `eta_min = lr × eta_min_factor`. In every scheduled case the returned dict pins `interval: "epoch"`, so the scheduler steps once per epoch — which is why the config advises setting `cosine_epochs` to your *expected early-stopping epoch* rather than `max_epochs`.

| Configuration | Schedule Installed |
|---|---|
| `warmup_epochs: 0`, `cosine_epochs: 0` | Constant LR (optimizer only) |
| `warmup_epochs: k > 0`, `cosine_epochs: 0` | `LinearLR`: 0.1·lr → lr over k epochs |
| `warmup_epochs: k ≥ 0`, `cosine_epochs: m > k` | `SequentialLR(LinearLR → CosineAnnealingLR)`, decay to `lr × eta_min_factor` |

Sources: [model.py](deepspot2cell/model.py#L758-L802), [training.example.yaml](configs/training.example.yaml#L176-L181)

## Produced Artifacts and Where to Go Next

A training run is complete when the callback stack halts it: `last.ckpt` and (if the monitored metric improved at least once) `best-val.ckpt` rest in `checkpoints/`, the metric history sits in `logs/`, and `dataset_stats.pt` guarantees that whatever checkpoint you select can be decoded into comparable expression space at inference time. From here, the natural reading path depends on your goal: to understand exactly what `val_loss` and the auxiliary consistency term optimize, read [Loss Functions and Spot Consistency](11-loss-functions-and-spot-consistency); to see how `dataset_stats.pt` is consumed to invert normalization, read [Normalization and Statistics Persistence](18-normalization-and-statistics-persistence); to learn how the saved checkpoint is scored on Xenium ground truth, continue to [Benchmark Evaluation Protocols](19-benchmark-evaluation-protocols); and for an exhaustive key-by-key description of the YAML file driving everything above, consult [Configuration Reference](20-configuration-reference).
