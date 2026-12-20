

The GET model's training infrastructure is built on **PyTorch Lightning**, wrapping the core model architecture in a `LitModel` module that orchestrates the full training-validation-prediction lifecycle. This page covers the three pillars of the execution layer: the `LitModel` LightningModule that defines every step of the training loop, the `GETDataModule` that manages dataset construction and dataloader provisioning, and the `run()` entry point that wires everything together through a configured `Trainer`. Understanding this layer is essential for anyone who needs to customize training behavior, add new prediction modes, or debug the fit-predict pipeline.

## Architectural Overview: From Config to Execution

The execution flow follows a clear hierarchy: Hydra composes a `DictConfig` from YAML files, the `run()` function instantiates a `LitModel` and `GETDataModule`, and `setup_trainer()` constructs a Lightning `Trainer` with all logging, checkpointing, and precision settings. The `run_shared()` function then dispatches to the appropriate Trainer method (`fit`, `validate`, or `predict`) based on `cfg.stage`.

```mermaid
flowchart TD
    A["Hydra Config<br/>(DictConfig)"] --> B["run(cfg)"]
    B --> C["LitModel(cfg)"]
    B --> D["GETDataModule(cfg)"]
    C --> E["get_model()<br/>Instantiate + checkpoint load<br/>+ LoRA + layer freezing"]
    D --> F["setup(stage)<br/>Build train/val/predict datasets"]
    C --> G["model.dm = dm"]
    G --> H["run_shared(cfg, model, dm)"]
    I{"cfg.stage?"}
    H --> I
    I -->|fit| J["trainer.fit(model, dm)"]
    I -->|validate| K["trainer.validate(model, dm)"]
    I -->|predict| L["trainer.predict(model, dm)"]
    J --> M["training_step → validation_step"]
    N{"cfg.task.test_mode?"}
    L --> N
    N -->|predict| O["_shared_step(predict)"]
    N -->|perturb| P["perturb_step"]
    N -->|interpret| Q["interpret_step<br/>(Jacobian analysis)"]
    N -->|perturb_interpret| R["perturb_interpret_step"]
```

The `run()` function sets `torch.set_float32_matmul_precision("medium")` for Tensor Core compatibility, then delegates to `run_shared()` which either accepts a pre-built trainer or constructs one via `setup_trainer(cfg)`.

Sources: [run.py](/get_model/run.py#L751-L757), [run.py](/get_model/run.py#L736-L748)

## LitModel: The LightningModule Core

### Initialization and Model Construction

The `LitModel` constructor receives the full `DictConfig` and delegates model creation to `get_model()`, which uses Hydra's `instantiate()` to construct the model from `cfg.model`. This is where the **checkpoint loading and LoRA orchestration** happens — a four-branch logic that handles every combination of checkpoint LoRA state and configuration intent:

| Checkpoint Contains LoRA? | `cfg.finetune.use_lora` | Behavior |
|---|---|---|
| Yes | Yes | Load checkpoint, then `add_lora_by_name()` on specified layers |
| Yes | No | Raise `ValueError` — refuses to silently discard LoRA parameters |
| No | Yes | Load checkpoint as base model, then inject fresh LoRA adapters |
| No | No | Standard `load_state_dict()` with strictness control |

After the main checkpoint, **additional checkpoints** can be loaded sequentially via `cfg.finetune.additional_checkpoints`, each with its own `model_key`, `rename_config`, and `strict` flag. Finally, `model.freeze_layers()` freezes parameters matching `cfg.finetune.patterns_to_freeze` (defaulting to `["motif_scanner"]`), ensuring that pretrained motif scanners remain static during fine-tuning.

> [!TIP]
> When `use_lora=True` but the checkpoint lacks LoRA keys, the system treats the checkpoint as a base model and injects fresh LoRA adapters on top. This is the standard path for starting a LoRA fine-tuning run from a pretrained checkpoint.

Sources: [run.py](/get_model/run.py#L103-L205)

### The Shared Step Pattern

All three training-loop stages (`training_step`, `validation_step`, `test_step`) converge on a single `_shared_step()` method that enforces a consistent forward-loss-metrics pipeline:

1. **`get_input(batch)`** — the model extracts and preprocesses input tensors from the raw batch dictionary
2. **`forward(input)`** — a full forward pass through the model
3. **`before_loss(output, batch)`** — the model transforms raw outputs into prediction/observation pairs (`pred`, `obs`) suitable for loss computation
4. **`self.loss(pred, obs)`** — computes the loss (may return a dict of named losses)
5. **`after_loss(loss)`** — post-processing hook on the loss value

When the loss is a dictionary (multi-task scenarios), `_shared_step` prefixes each key with the stage name (e.g., `train_exp_loss`, `val_exp_loss`) and logs all values via `self.log_dict()` with distributed synchronization when `num_devices > 1`.

Sources: [run.py](/get_model/run.py#L210-L224)

### Stage-Specific Step Methods

| Method | Stage | Key Behavior |
|---|---|---|
| `training_step` | `train` | Logs `train_loss`, returns loss for backprop |
| `validation_step` | `val` | Computes metrics via `self.metrics(pred, obs)`, logs `val_loss` + all metric values; optionally logs scatter plots to WandB on `batch_idx == 0` |
| `test_step` | `test` | Computes and logs test metrics, returns `(pred, obs)` |
| `predict_step` | `predict` | Dispatches to mode-specific method based on `cfg.task.test_mode` |

The `predict_step` is the most varied, routing to one of four sub-methods depending on `cfg.task.test_mode`:

- **`"predict"`** — standard inference through `_shared_step`
- **`"perturb"`** — runs both wild-type and mutated inputs through the model, returning `pred_wt`, `obs_wt`, `pred_mut`, `obs_mut`
- **`"interpret"`** — performs Jacobian analysis via `interpret_step()`, accumulating results for batch-saving to Zarr
- **`"perturb_interpret"`** — combines perturbation with interpretation, returning both predictions and Jacobians for WT and MUT

Sources: [run.py](/get_model/run.py#L226-L303)

### Interpretation Step: Jacobian Computation

The `interpret_step()` method implements gradient-based interpretation by computing **Jacobian matrices** of the model's output with respect to intermediate layer activations. It registers forward hooks on layers specified by `cfg.task.layer_names`, captures their output tensors with `retain_grad()`, then performs per-strand backward passes using a binary mask at the `focus` position:

```mermaid
flowchart LR
    A["Register hooks on<br/>cfg.task.layer_names"] --> B["Forward pass<br/>capture target_tensors"]
    B --> C["For each target × strand"]
    C --> D["Create binary mask<br/>at focus position"]
    D --> E["pred[target].backward(mask)"]
    E --> F["Store layer.grad<br/>as Jacobian slice"]
    F --> C
    C --> G["Remove hooks<br/>Return (pred, obs, jacobians, target_tensors)"]
```

The method handles the architectural nuance that the encoder adds a CLS token at position 0, so encoder-layer targets are indexed at `output[:, 1+focus, :]` while region-embedding targets use `output[:, focus, :]`. Results are accumulated in `self.accumulated_results` and flushed to Zarr every 100 batches via `on_predict_batch_end()`, with a final flush at `on_predict_epoch_end()`.

> [!TIP]
> The `focus` parameter defaults to `cfg.dataset.n_peaks_upper_bound // 2`, centering the interpretation on the TSS-proximal peak. When `focus` is an `np.ndarray` instead of an `int`, per-sample focus positions are supported for batch-level heterogeneity.

Sources: [run.py](/get_model/run.py#L351-L476)

## Optimizer and Learning Rate Scheduling

### Layer-Wise Learning Rate Decay

`configure_optimizers()` implements **layer-wise learning rate decay** inspired by BEiT and related Vision Transformer training recipes. A `LayerDecayValueAssigner` computes per-layer scale factors using the formula `0.75^(num_layers + 1 - layer_id)`, meaning earlier layers receive exponentially smaller learning rates while later layers (closer to the output head) learn faster:

| Layer Type | Layer ID | Scale Factor (12-layer encoder) |
|---|---|---|
| `cls_token`, `mask_token`, `pos_embed` | 0 | 0.75^13 ≈ 0.024 |
| `region_embed` | 0 | 0.75^13 ≈ 0.024 |
| `blocks.0` | 1 | 0.75^12 ≈ 0.032 |
| `blocks.5` | 6 | 0.75^7 ≈ 0.133 |
| `blocks.11` | 12 | 0.75^1 = 0.750 |
| `rel_pos_bias`, others | 13 | 0.75^0 = 1.000 |

The `get_parameter_groups()` function in `optim.py` further separates parameters into decay/no-decay groups (biases and 1D tensors skip weight decay), creating parameter groups of the form `layer_{id}_{decay|no_decay}` with their respective `lr_scale` and `weight_decay` values.

### Cosine Scheduler with Warmup

The learning rate follows a **cosine annealing schedule** with linear warmup, implemented in `cosine_scheduler()`. The schedule is pre-computed as a per-step array of length `epochs × steps_per_epoch`, then wrapped in a `LambdaLR` scheduler that indexes into this array on every training step:

```
warmup:  linear ramp from min_lr → lr over warmup_epochs × steps_per_epoch
decay:   lr + 0.5 × (lr - min_lr) × (1 + cos(π × i / total_decay_steps))
```

The scheduler is configured with `interval="step"` and `frequency=1`, ensuring it is stepped after every batch rather than every epoch. The `lr_lambda` function converts the absolute LR values in the schedule to the relative factors expected by `LambdaLR` by dividing by `cfg.optimizer.lr`.

Sources: [run.py](/get_model/run.py#L477-L537), [optim.py](/get_model/optim.py#L16-L144), [utils.py](/get_model/utils.py#L323-L354)

### Supported Optimizers

The `create_optimizer()` factory supports the following optimizer variants, selected via `cfg.optimizer.opt`:

| Config Value | Optimizer | Notes |
|---|---|---|
| `"adamw"` | `torch.optim.AdamW` | **Default**; decoupled weight decay |
| `"adam"` | `torch.optim.Adam` | — |
| `"sgd"` / `"nesterov"` | `torch.optim.SGD` | `nesterov=True` |
| `"momentum"` | `torch.optim.SGD` | `nesterov=False` |
| `"lookahead_adamw"` | `Lookahead(AdamW)` | Wraps with timm's Lookahead |
| `"lookahead_sgd"` | `Lookahead(SGD)` | Wraps with timm's Lookahead |

Sources: [optim.py](/get_model/optim.py#L88-L144)

## GETDataModule: Dataset Lifecycle Management

The `GETDataModule` extends `L.LightningDataModule` and manages dataset construction through a staged lifecycle. Its `setup()` method dispatches based on the Lightning `stage` parameter:

```mermaid
flowchart TD
    A["setup(stage)"] --> B{"stage?"}
    B -->|fit / None| C["build_training_dataset<br/>(train=True + train=False)"]
    B -->|validate| D["build_training_dataset<br/>(train=False)"]
    B -->|predict| E{"cfg.task.test_mode?"}
    E -->|predict| F["build_training_dataset<br/>(train=False)"]
    E -->|interpret / inference| G["build_inference_dataset<br/>(gene_list, mutations=None)"]
    E -->|perturb*| H["build_perturb_dataset<br/>(mutations from CSV)"]
    C --> I["dataset_train + dataset_val"]
    D --> I2["dataset_val"]
    F --> I3["dataset_predict"]
    G --> I3
    H --> I3
```

The shared `_shared_build_dataset()` method resolves all path variables — prepending `cfg.machine.data_path` to Zarr directories, constructing genome sequence and motif Zarr paths, and setting insulation score paths from the codebase's `data/` directory. It also swaps `dataset_size` for `eval_dataset_size` when `is_train=False`.

### Dataloader Configuration

All four dataloader methods (`train_dataloader`, `val_dataloader`, `test_dataloader`, `predict_dataloader`) share a common structure but differ in critical details:

| Dataloader | `drop_last` | `collate_fn` | Batch Size Source |
|---|---|---|---|
| `train_dataloader` | `True` | `get_rev_collate_fn` | `cfg.machine.batch_size` |
| `val_dataloader` | `True` | `get_rev_collate_fn` | `cfg.machine.batch_size` |
| `test_dataloader` | `True` | `get_rev_collate_fn` or `get_perturb_collate_fn` | `cfg.machine.batch_size` |
| `predict_dataloader` | `False` | `get_rev_collate_fn` or `get_perturb_collate_fn` | `cfg.machine.batch_size` |

The perturbation collate function is selected automatically when `"perturb"` appears in `cfg.task.test_mode`. The `drop_last=False` on the predict dataloader ensures no samples are silently dropped during inference.

Sources: [run.py](/get_model/run.py#L566-L733)

## Trainer Construction and Callbacks

The `setup_trainer()` function in `utils.py` is the single point where the Lightning `Trainer` is assembled. It resolves the **accelerator strategy** from configuration:

| Condition | Accelerator | Strategy | Devices |
|---|---|---|---|
| `num_devices > 1` | `gpu` (or `mps`/`cpu` fallback) | `ddp_find_unused_parameters_true` | `cfg.machine.num_devices` |
| `num_devices == 1` | `gpu` (or `mps`/`cpu` fallback) | `auto` | 1 |
| `num_devices == 0` | `cpu` | `auto` | `"auto"` |

### Logging

Two logger backends are configured: a **WandBLogger** (when `cfg.run.use_wandb=True`) that logs hyperparameters and metrics to Weights & Biases, and a **CSVLogger** that always runs as a local fallback. The WandB logger receives the full resolved config via `OmegaConf.to_container(cfg, resolve=True)`.

### Checkpointing

Checkpoint behavior adapts to the training configuration. When `cfg.training.save_every_n_epochs` is set, `save_top_k=-1` saves all epoch checkpoints with informative filenames containing the epoch, step, and monitored metric. Otherwise, only the best checkpoint (by `cfg.training.checkpoint_monitor`, defaulting to `val_exp_loss`) and the last checkpoint are saved.

The `FinetunedModelCheckpoint` callback in `custom_callbacks.py` provides a complementary mechanism: it extracts only the **fine-tuned weights** (filtering out frozen/original parameters) and saves them as separate `last-finetuned.ckpt` and `best-finetuned.ckpt` files at training end. This is particularly useful for LoRA workflows where only the adapter weights need to be persisted.

### Precision and Inference Mode

Mixed precision training is enabled via `MixedPrecision(precision="16-mixed", device="cuda")` when `cfg.training.use_fp16=True`. Critically, `inference_mode` is set to `False` when `"interpret"` is in `cfg.task.test_mode`, because the Jacobian computation requires gradient computation during the predict step — something that `torch.inference_mode` would prohibit.

Sources: [utils.py](/get_model/utils.py#L41-L131), [custom_callbacks.py](/get_model/custom_callbacks.py#L1-L29)

## Configuration Reference for the Training Loop

The following table summarizes the key configuration fields that directly control the training loop behavior, drawn from the dataclasses in `config.py`:

| Config Path | Type | Default | Description |
|---|---|---|---|
| `optimizer.lr` | `float` | `0.001` | Base learning rate |
| `optimizer.min_lr` | `float` | `0.0001` | Final LR for cosine decay |
| `optimizer.weight_decay` | `float` | `0.05` | Weight decay coefficient |
| `optimizer.opt` | `str` | `"adamw"` | Optimizer type |
| `optimizer.opt_betas` | `list` | `[0.9, 0.95]` | Adam beta parameters |
| `training.epochs` | `int` | `100` | Total training epochs |
| `training.warmup_epochs` | `int` | `5` | Linear warmup epochs |
| `training.accumulate_grad_batches` | `int` | `1` | Gradient accumulation steps |
| `training.clip_grad` | `float\|None` | `None` | Gradient norm clipping |
| `training.use_fp16` | `bool` | `True` | Enable mixed precision |
| `training.val_check_interval` | `float` | `0.5` | Validation frequency (epoch fraction) |
| `training.save_every_n_epochs` | `int\|None` | `None` | Epoch checkpoint frequency |
| `training.checkpoint_monitor` | `str` | `"val_exp_loss"` | Metric for best checkpoint |
| `finetune.checkpoint` | `str\|None` | `None` | Pretrained checkpoint path |
| `finetune.use_lora` | `bool` | `False` | Enable LoRA adapters |
| `finetune.layers_with_lora` | `list` | `["region_embed","encoder","head_exp"]` | Layers receiving LoRA |
| `finetune.patterns_to_freeze` | `list` | `["motif_scanner"]` | Frozen parameter patterns |
| `finetune.strict` | `bool` | `True` | Strict state dict loading |
| `stage` | `str` | `"fit"` | Execution stage: `fit`/`validate`/`predict` |
| `task.test_mode` | `str` | `"predict"` | Predict sub-mode: `predict`/`perturb`/`interpret`/`perturb_interpret` |

Sources: [config.py](/get_model/config/config.py#L194-L384)

## Putting It All Together: The Run Entry Points

The project provides three entry functions, each serving a distinct workflow:

**`run(cfg)`** — The primary entry point for standard training and inference. It sets matmul precision, constructs `LitModel` and `GETDataModule`, links them via `model.dm = dm`, and calls `run_shared()`. This is the function invoked by Hydra-decorated CLI scripts.

**`run_shared(cfg, model, dm, trainer=None)`** — The dispatch layer that constructs a trainer (if not provided) and routes to `trainer.fit()`, `trainer.validate()`, or `trainer.predict()` based on `cfg.stage`. It also calls `wandb.finish()` for clean shutdown.

**`run_downstream(cfg)`** — A specialized entry point for downstream evaluation tasks (e.g., the PPIF mutation perturbation evaluation in `run_ppif_task()`). It moves the model to CUDA immediately and constructs its own trainer outside the standard `run_shared` flow.

Sources: [run.py](/get_model/run.py#L736-L771)

## Next Steps

Now that you understand how the training loop executes, you can explore related topics in the documentation:

- For the Hydra configuration system that feeds into `run()`, see [Hydra Configuration System](13-hydra-configuration-system)
- For the model YAML schemas that define `cfg.model`, see [Model Config YAML Reference](14-model-config-yaml-reference)
- For the dataset classes that `GETDataModule` wraps, see [Zarr Dataset and Data Loading](11-zarr-dataset-and-data-loading)
- For the LoRA integration details referenced during checkpoint loading, see [LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow)
- For the Jacobian-based interpretation triggered by `interpret_step`, see [Interpretation via Jacobian Analysis](10-interpretation-via-jacobian-analysis)