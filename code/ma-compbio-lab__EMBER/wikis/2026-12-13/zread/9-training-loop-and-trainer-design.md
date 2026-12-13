

This page explains how EMBER's self-supervised pretraining actually runs: the `PretrainTrainer` class, the `pretrain.py` composition root that wires it together, and the deliberate design decisions behind gradient accumulation, per-step LR scheduling, CSV/W&B logging, checkpoint-restore semantics, and early stopping. It covers the *mechanics of the loop* — the model's loss composition and the data pipeline are treated only as interface contracts and detailed on other pages.

## Design Philosophy: A Thin Trainer on Accelerate

EMBER deliberately avoids heavyweight training frameworks (PyTorch Lightning, HF `Trainer`). Instead, `PretrainTrainer` is an explicit, readable loop built on HuggingFace **Accelerate**, which handles only what is genuinely awkward to hand-roll: device placement, distributed orchestration, and gradient-accumulation synchronization. Everything else — clipping, scheduling, logging, checkpointing, early stopping — is plain PyTorch code you can read top-to-bottom in one 332-line file. The module docstring states the scope precisely: *"gradient accumulation (via accelerate), LR scheduling, checkpointing with full RNG state, early stopping and CSV / W&B logging"*.

The system decomposes into five responsibilities, each with a single owner:

| Layer | Owner | Responsibility |
|---|---|---|
| Composition root | `pretrain.py` | Hydra config, data loading, split, vocab, optimizer/schedule construction, wiring |
| Loop mechanics | `PretrainTrainer` (`ember/trainer.py`) | Accumulation, clipping, per-step scheduling, logging, checkpointing, early stopping |
| Hardware abstraction | HuggingFace `Accelerator` | Device placement, distributed, accumulation sync signals |
| Model / loss contract | `EmberModel` (`ember/model.py`) | Forward returns a loss dict the trainer consumes |
| Inference loading | `ember/checkpoint.py` | Consumes the metadata the trainer embeds in checkpoints |

```mermaid
flowchart TB
    subgraph root["pretrain.py — composition root"]
        HYDRA["@hydra.main cfg"] --> SEED["set_seed(cfg.seed)"]
        SEED --> LOAD["read_h5ad + graph edges"]
        LOAD --> SPLIT["train/val cell split"]
        SPLIT --> LOADERS["create_dataloader ×2"]
        LOADERS --> MODEL["EmberModel(...)"]
        MODEL --> SCHED["AdamW + SequentialLR(LinearLR → CosineAnnealingLR)"]
    end
    subgraph trainer["PretrainTrainer — ember/trainer.py"]
        PREP["Accelerator.prepare(model, opt, loaders, sched)"]
        FIT["fit() → train_epoch / evaluate"]
        CKPT["save_checkpoint / _load_checkpoint"]
        LOGS["log_train.csv / log_val.csv / W&B"]
    end
    subgraph disk["results_dir artifacts"]
        MS["milestone.txt"]
        CKPTS["checkpoint_epoch_N.pt"]
        CFGF["config.yaml + gene_vocab.tsv"]
    end
    SCHED -->|"constructor injection"| PREP
    PREP --> FIT
    FIT --> LOGS
    FIT --> CKPT
    CKPT --> CKPTS
    CKPT --> MS
    CKPT --> CFGF
    CKPTS --> LOADCKPT["_load_checkpoint (resume)"]
    MS --> LOADCKPT
```

Sources: [trainer.py](/ember/trainer.py#L1-L21), [pretrain.py](/pretrain.py#L1-L23)

The trainer is decoupled from the model through two narrow interface contracts. It consumes **batch dicts** with keys `gene_ids`, `expression`, `mask_positions`, `edge_index` (produced by the data pipeline, see [Gene Tokenization and Context Construction](6-gene-tokenization-and-context-construction)), and consumes **output dicts** with `loss`, `reconstruction_loss`, and an optional `graph_loss` (composed by the objectives described in [Masked Expression Reconstruction Objective](7-masked-expression-reconstruction-objective) and [InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-ppi-graph)). The trainer never needs to know *why* those values exist — only how to log and minimize them.

Sources: [trainer.py](/ember/trainer.py#L196-L205), [trainer.py](/ember/trainer.py#L252-L263)

## Composition Root: How pretrain.py Wires the System

`pretrain.py` is the only place where the training stack is assembled. It is a single Hydra entry point — `python pretrain.py` uses `configs/pretrain/ember_base.yaml`, `--config-name overfit_smoke` selects the smoke recipe, and any key can be overridden on the CLI (`name=my-run data.batch_size=128`). The wiring sequence is strictly ordered: seed everything → load train (and optional val) AnnData → load the PPI edge list (hard-failing if `use_graph_loss=true` but the graph file is missing) → build the gene vocabulary with duplicate-name detection → split cells → create dataloaders → build the model → build optimizer and scheduler → inject everything into `PretrainTrainer` → call `fit()`.

Sources: [pretrain.py](/pretrain.py#L1-L6), [pretrain.py](/pretrain.py#L29-L58)

The validation strategy has three mutually exclusive modes, resolved before any dataloader exists:

| Mode | Trigger | Behavior |
|---|---|---|
| Overfit mode | `training.overfit: true` | All cells go to training; `val_loader=None`; trainer skips validation and early stopping entirely |
| External validation set | `paths.val_anndata_path` exists | Val cells come from a separate `.h5ad`; its gene list must match the training gene list *exactly in order* or startup fails |
| Random split | Neither of the above | `train_test_split` with `data.train_ratio` (default 0.99) and `cfg.seed` |

Sources: [pretrain.py](/pretrain.py#L79-L108)

Reproducibility starts at the composition root: `set_seed(cfg.seed)` seeds Python, NumPy, and torch (CPU + all CUDA devices) *before* data loading, so dataloader shuffling and model init share one deterministic base. The train dataloader receives `seed=cfg.seed` and the val dataloader `seed=cfg.seed + 1`, keeping their stochastic streams independent.

Sources: [pretrain.py](/pretrain.py#L37), [pretrain.py](/pretrain.py#L94-L108), [utils.py](/ember/utils.py#L9-L15)

## Optimizer and LR Schedule Construction

The optimizer class is resolved dynamically via `getattr(optim, cfg.optimizer.name)`, so any `torch.optim` optimizer is config-selectable without code changes; the default recipe uses **AdamW** with `lr=1e-3` and `weight_decay=0.01`. The LR schedule is built with exact total-step knowledge: `total_steps = len(train_loader) × cfg.training.epochs`, and a startup guard rejects configurations where `warmup_steps ≥ total_steps` — a misconfiguration that would silently break cosine decay.

Sources: [pretrain.py](/pretrain.py#L133-L146), [ember_base.yaml](/configs/pretrain/ember_base.yaml#L60-L67)

When `warmup_steps > 0`, three schedulers compose via `SequentialLR`: a `LinearLR` ramps from a start factor of `1e-8 / lr` (i.e., LR ≈ 1e-8) up to the base LR over `warmup_steps`, then `CosineAnnealingLR` decays to `eta_min` over the remaining steps. With `warmup_steps: 1500` in the base recipe, this means 1500 *optimizer steps*, not epochs — which is coherent with the trainer's per-step stepping semantics (next section).

| Scheduler parameter | Default | Semantics |
|---|---|---|
| `scheduler.warmup_steps` | 1500 | Linear LR ramp duration, counted in optimizer steps |
| `scheduler.eta_min` | 1e-6 | Cosine decay floor |
| `optimizer.name` | AdamW | Any attribute of `torch.optim` |
| `optimizer.learning_rate` | 1e-3 | Base LR reached at end of warmup |
| `optimizer.weight_decay` | 0.01 | AdamW decoupled weight decay |

Sources: [pretrain.py](/pretrain.py#L147-L162), [ember_base.yaml](/configs/pretrain/ember_base.yaml#L60-L67)

## PretrainTrainer Construction: Injection and Accelerator Setup

The constructor accepts everything via dependency injection — model, both loaders (val optional), optimizer, scheduler, output directory, and behavioral flags. Two flags control recovery and observability: `load_from_checkpoint` triggers resume from the run directory, and `gene_to_idx` passes the vocabulary so it can be embedded in every checkpoint. The full parameter surface:

| Parameter | Type | Default | Role |
|---|---|---|---|
| `model` | `EmberModel` | required | Wrapped and moved by Accelerator |
| `train_loader` / `val_loader` | DataLoader | required / `None` | Val may be absent (overfit mode) |
| `optimizer` | `torch.optim` | required | Constructed externally in `pretrain.py` |
| `lr_scheduler` | scheduler | `None` | Stepped per optimizer step, not per epoch |
| `results_dir` | str | `"checkpoints/run"` | Checkpoints, vocab, CSV logs, `milestone.txt` |
| `accumulate_grad_batches` | int | 1 | Forwarded to `Accelerator` |
| `grad_norm_clip` | float | `None` | Max grad norm; `None` disables clipping |
| `use_wandb` / `wandb_config` | bool / dict | `False` / `None` | Opt-in W&B, main process only |
| `config` | DictConfig | `None` | Saved as `config.yaml` next to checkpoints |
| `load_from_checkpoint` | bool | `False` | Resume from `milestone.txt` if present |
| `gene_to_idx` | dict | `None` | Vocabulary persisted into each checkpoint |

Sources: [trainer.py](/ember/trainer.py#L22-L59)

Construction follows a strict order that makes resume coherent: first `_load_checkpoint()` runs (restoring model, optimizer, `global_step`, scheduler state, and RNG states), *then* the `Accelerator` is created with `gradient_accumulation_steps` and prepares the model/optimizer/loaders (conditionally including the val loader), *then* the scheduler is prepared and its state re-loaded from the checkpoint. Because model/optimizer states are loaded **before** `accelerator.prepare`, the checkpoint's CPU tensors are restored into raw modules before device movement — the standard ordering for a clean distributed resume.

Sources: [trainer.py](/ember/trainer.py#L61-L82)

Finally, two CSV logs are always opened — `log_train.csv` and `log_val.csv` — while W&B remains opt-in and is initialized only on the main process, with the resolved Hydra config attached as `wandb_cfg["config"]` for run traceability.

Sources: [trainer.py](/ember/trainer.py#L84-L97)

## Anatomy of a Training Step

`train_epoch` is the hot path, and its structure reveals the accumulation design. The entire forward-backward block lives inside `with self.accelerator.accumulate(self.model):` — Accelerate's context manager that internally decides whether gradients should synchronize on this iteration. Gradients are *always* backwarded; the question is only whether they are *applied*:

```mermaid
sequenceDiagram
    participant T as train_epoch
    participant M as EmberModel
    participant A as Accelerator
    participant O as Optimizer
    participant S as LR Scheduler
    T->>M: forward(gene_ids, expression, mask_positions, edge_index)
    M-->>T: {loss, reconstruction_loss, graph_loss?, ...}
    T->>A: backward(loss)
    alt accelerator.sync_gradients == True (accumulation boundary)
        T->>T: clip_grad_norm_(params, grad_norm_clip)
        T->>O: optimizer.step()
        O-->>S: lr_scheduler.step()  (per optimizer step)
        T->>O: optimizer.zero_grad()
        T->>T: global_step += 1 → CSV row + W&B log
    end
    T->>T: accumulate running loss for epoch average
```

Sources: [trainer.py](/ember/trainer.py#L190-L243)

Three details in the synchronization branch matter for correctness. **Clipping is applied before stepping**, and `clip_grad_norm_` returns the pre-clip norm which is logged as `grad_norm` — but only when clipping is enabled; otherwise the CSV records `NaN` rather than paying the norm-computation cost. **The scheduler steps per optimizer step**, immediately after `optimizer.step()`, which is why `warmup_steps` is denominated in optimizer steps. **`global_step` increments only on synchronized iterations**, making it the canonical x-axis for all logging and the resume position marker.

Sources: [trainer.py](/ember/trainer.py#L208-L225)

Logging on synchronized steps is gated to `accelerator.is_main_process`, so in distributed runs exactly one process writes CSV rows and W&B points. The train CSV schema is one row per optimizer step: `step, epoch, loss, recon_loss, graph_loss, lr, grad_norm`. When the model runs without the graph head, `graph_loss` degrades to `NaN` rather than zero — preserving the distinction between "no graph objective" and "graph objective = 0".

Sources: [trainer.py](/ember/trainer.py#L218-L241)

## Validation, Early Stopping, and the fit() Lifecycle

`fit()` orchestrates the epoch loop and is the only public method `pretrain.py` calls. Its lifecycle: run an **initial baseline evaluation** before epoch 0 (so the untrained model's val loss is recorded), then loop `epoch = start_epoch … epochs`, training, validating every `val_epoch_freq` epochs, checking the early-stopping condition, and checkpointing every `save_epoch_freq` epochs. In overfit mode (`val_loader is None`), validation, early stopping, and best-model tracking are all skipped and the method returns `{"best_val_loss": None, "best_epoch": None}`.

```mermaid
flowchart TD
    START["fit(epochs, val_epoch_freq, save_epoch_freq, patience, tol)"] --> BASE{"start_epoch == 0 and val exists?"}
    BASE -- yes --> INIT["evaluate() → baseline val loss"]
    BASE -- no --> LOOP
    INIT --> LOOP["for epoch in range(start_epoch, epochs)"]
    LOOP --> TE["train_epoch(epoch)"]
    TE --> HASVAL{"val_loader?"}
    HASVAL -- "None (overfit)" --> PR["print train loss"] --> FREQ
    HASVAL -- yes --> VF{"epoch % val_epoch_freq == 0"}
    VF -- yes --> EV["evaluate(val_loader)"]
    VF -- no --> FREQ
    EV --> IMP{"val < best − tol?"}
    IMP -- yes --> NEW["best = val · patience = 0"]
    IMP -- no --> INC["patience += 1"]
    NEW --> ES
    INC --> ES{"patience ≥ 25?"}
    ES -- yes --> STOP["break: early stopping"]
    ES -- no --> FREQ{"epoch % save_epoch_freq == 0?"}
    FREQ -- yes --> CK["save_checkpoint(epoch) → milestone.txt"]
    FREQ -- no --> LOOP
    CK --> LOOP
    LOOP -- epochs exhausted --> RET
    STOP --> RET["return best_val_loss, best_epoch"]
```

Sources: [trainer.py](/ember/trainer.py#L276-L331)

The `evaluate()` helper is `@torch.no_grad()`, switches the model to `eval()`, and aggregates `val_loss`, `val_recon_loss`, and `val_graph_loss` as batch means. The graph loss average is computed only over batches that *produced* a graph loss (`num_graph_batches`), again emitting `NaN` instead of a misleading zero. Validation metrics mirror to the val CSV and to W&B under the `val/` prefix, aligned to the current `global_step`.

Sources: [trainer.py](/ember/trainer.py#L245-L274)

Early stopping uses a **tolerance-relative** improvement rule: a validation loss only resets the patience counter if it beats the previous best by more than `early_stopping_tol` (default `1e-4`). This prevents microscopic fluctuations from resetting the clock. The evaluation-frequency controls trade cost against responsiveness:

| `fit()` parameter | Config key | Default | Effect |
|---|---|---|---|
| `epochs` | `training.epochs` | 100 | Upper bound of the epoch loop |
| `val_epoch_freq` | `training.val_epoch_freq` | 1 | Validate every N epochs |
| `save_epoch_freq` | `training.save_epoch_freq` | 1 | Checkpoint every N epochs |
| `early_stopping_patience` | `training.early_stopping_patience` | 25 | Non-improving epochs tolerated before break |
| `early_stopping_tol` | `training.early_stopping_tol` | 1e-4 | Minimum improvement to reset patience |

Sources: [trainer.py](/ember/trainer.py#L276-L289), [ember_base.yaml](/configs/pretrain/ember_base.yaml#L49-L58)

> [!TIP]
> **The milestone checkpoint is *not* the best model.** `fit()` tracks `best_val_loss` for reporting, but `save_checkpoint` fires purely on `epoch % save_epoch_freq` — so `milestone.txt` always points at the *latest periodic* checkpoint, not the best epoch. With the default `save_epoch_freq: 1`, every epoch's file (`checkpoint_epoch_N.pt`) is retained on disk, so the standard workflow is: let training run, then select the best epoch by reading `log_val.csv` and load that specific file. If disk is scarce, raising `save_epoch_freq` trades resume granularity for space.

## Checkpoint Format and the Resume Hook

Resume is driven by a deliberately simple **pointer-file protocol**: `save_checkpoint` writes `checkpoint_epoch_{epoch}.pt` and then overwrites `milestone.txt` with that filename; `_load_checkpoint` reads the pointer and restores. Checkpoint saving additionally materializes two idempotent side artifacts the first time it runs — the resolved Hydra config as `config.yaml` and the vocabulary as `gene_vocab.tsv` — so a run directory is always self-describing. All writes are gated to `accelerator.is_main_process`.

Sources: [trainer.py](/ember/trainer.py#L121-L148), [trainer.py](/ember/trainer.py#L150-L186)

The checkpoint payload is intentionally a superset of what resume needs — it embeds the metadata that standalone inference loading (via `ember/checkpoint.py`) consumes:

| Field | Purpose |
|---|---|
| `epoch`, `global_step` | Resume position |
| `model_state_dict` | From `accelerator.unwrap_model(model)` — clean keys, no DDP wrapper prefixes |
| `optimizer_state_dict`, `lr_scheduler_state_dict` | Exact optimization-state resume |
| `python_rng_state`, `numpy_rng_state`, `torch_rng_state` | Full stochastic-stream capture |
| `gene_to_idx`, `num_genes`, `model_config` | Model reconstruction without the training config |
| `data_config` | Tokenization parameters (`context_length`, `mask_ratio`, `log1p`, …) needed to embed new cells identically |

Sources: [trainer.py](/ember/trainer.py#L165-L181)

On the inference side, `load_checkpoint` rebuilds an `EmberModel` from `model_config` via `model_kwargs_from_checkpoint` (with loud failures for legacy research-codebase checkpoints that use unsupported features), restores weights with `strict=True`, and recovers `data_cfg` either from the checkpoint payload or from the sibling `config.yaml`. This is the contract between pretraining and every downstream consumer; the full loading workflow is covered in [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow).

Sources: [checkpoint.py](/ember/checkpoint.py#L31-L69), [checkpoint.py](/ember/checkpoint.py#L72-L110)

> [!TIP]
> **Resume is stochastic-stream exact, not just weight-exact.** Because `python`, `numpy`, and `torch` RNG states are saved and restored (before `accelerator.prepare`), an interrupted run continued with `load_from_checkpoint: true` — the recipe default — resumes the same mask sampling and shuffling stream rather than replaying it from scratch. Note the log files cooperate with this: `_open_log` truncates when `start_epoch == 0` and *appends* on resume, so `log_train.csv` remains a single continuous history across interruptions.

Sources: [trainer.py](/ember/trainer.py#L139-L148), [trainer.py](/ember/trainer.py#L101-L110), [ember_base.yaml](/configs/pretrain/ember_base.yaml#L57)

## Verification and Next Steps

The smoke-test suite exercises the training stack's contracts on 10 bundled CPU-trainable cells: `test_model_train_step_and_checkpoint_roundtrip` performs a forward-backward through the real `EmberModel` with a real batch from `collate_fn`, then validates the checkpoint roundtrip — serialize `model_config` + `state_dict`, rebuild via `model_kwargs_from_checkpoint`, and assert **bit-exact** embedding equality between the original and reloaded models in eval mode. This pins the checkpoint metadata contract that both the trainer's `save_checkpoint` and the inference loader depend on.

Sources: [test_pretrain_smoke.py](/tests/test_pretrain_smoke.py#L1-L10), [test_pretrain_smoke.py](/tests/test_pretrain_smoke.py#L34-L55)

To continue through the pretraining system:

- Understand what `loss`, `reconstruction_loss`, and `graph_loss` actually compute — [Masked Expression Reconstruction Objective](7-masked-expression-reconstruction-objective) and [InfoNCE Link Prediction on PPI Graph](8-infonce-link-prediction-on-ppi-graph)
- Full reference for every config key used by `pretrain.py` — [Hydra Configuration Reference](10-hydra-configuration-reference)
- End-to-end save/restore workflows and standalone loading — [Checkpointing and Resume Workflow](11-checkpointing-and-resume-workflow)
- How the batch dicts (`gene_ids`, `mask_positions`, `edge_index`) are produced — [Gene Tokenization and Context Construction](6-gene-tokenization-and-context-construction)