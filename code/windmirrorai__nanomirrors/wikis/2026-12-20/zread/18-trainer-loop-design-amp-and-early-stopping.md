

This page dissects the training machinery shared by all perturbation-response-prediction (PRP) trainers in nanomirrors. Each model family (scGPT, Geneformer, State) ships its own trainer class and config dataclass, but all three implement the same contract: a **step-based training loop** with interleaved validation, **Automatic Mixed Precision (AMP)** with hardware-adaptive dtype selection, gradient clipping via a conditionally-enabled `GradScaler`, and **early stopping** driven by a task-level validation metric rather than validation loss. The trainers are the execution backbone used end-to-end by the PRP task runner, which constructs a trainer through the unified Auto facade, trains it, reloads the best checkpoint, and runs final testing.

Sources: [training_auto.py](/src/nanomirrors/auto/training_auto.py#L14-L50), [perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L148-L178)

## Architectural Context: One Contract, Three Implementations

Trainers are never instantiated directly by user-facing code. `AutoTrainerForPerturbationResponsePrediction.from_model` resolves the family-specific trainer config, model class, and trainer class from the registry (`_TASK_TRAINER_CONFIGS` and `_TASK_TRAINERS` maps), loads pretrained weights via `model.from_pretrained`, moves the model to the target device, and constructs the trainer with a shared `(model, config, device, logger, save_dir)` signature. This indirection means the training loop design is enforced by convention: any family added via the registry must expose the same method surface.

Sources: [training_auto.py](/src/nanomirrors/auto/training_auto.py#L28-L45), [registry.py](/src/nanomirrors/auto/registry.py#L56-L69)

```mermaid
classDiagram
    class AutoTrainerForPerturbationResponsePrediction {
        +from_model(model_name, n_genes) Trainer
    }
    class scGPTTrainerForPerturbationResponsePrediction {
        -GradScaler scaler
        -StepLR scheduler
        +train_step(batch) float
        +train(train_data, val_data) dict
    }
    class GeneformerTrainerForPerturbationResponsePrediction {
        -GradScaler scaler
        -StepLR scheduler
        +train(train_data, val_data) dict
    }
    class StateTrainerForPerturbationResponsePrediction {
        -GradScaler scaler
        +train(train_data, val_data) dict
    }
    class scGPTTrainerConfig {
        amp = True
        early_stopping_patience = 20
    }
    AutoTrainerForPerturbationResponsePrediction --> scGPTTrainerForPerturbationResponsePrediction : registry resolution
    AutoTrainerForPerturbationResponsePrediction --> GeneformerTrainerForPerturbationResponsePrediction : registry resolution
    AutoTrainerForPerturbationResponsePrediction --> StateTrainerForPerturbationResponsePrediction : registry resolution
    scGPTTrainerForPerturbationResponsePrediction *-- scGPTTrainerConfig
```

*Prerequisite: the diagram reads top-down — the Auto facade is the only entry point; each concrete trainer composes its family config dataclass and the model resolved in the same call.*

The shared method surface is identical across the three trainers, differing only in model-forward keyword arguments and the loss function:

| Method | Mode | Purpose |
|---|---|---|
| `train_step` | `model.train()` | Encoder → autocast forward → scaler-scaled backward → unscale → clip → scaler step |
| `val_step` | `@torch.no_grad` | Autocast forward + loss only |
| `test_step` | `@torch.inference_mode()` | Autocast forward; returns loss, outputs, targets |
| `train` | orchestrator | Datasets, encoders, LR scheduler, step loop, validation, early stopping |
| `evaluate` | aggregation | Full-metric pass over a loader (loss + `compute_perturbation_metrics`) |
| `save_checkpoint` / `load_checkpoint` | persistence | Model, optimizer, global step, both configs |

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L90-L197), [training_geneformer.py](/src/nanomirrors/models/geneformer/training_geneformer.py#L93-L194), [training_state.py](/src/nanomirrors/models/state/training_state.py#L110-L205)

## Training Loop Anatomy: Steps, Not Epochs

The loop is **global-step driven**, not epoch driven. `train()` validates that `covariates` exist in `adata.uns`, builds a `PairedPerturbationDataset`/`PairedSetPerturbationDataset` train loader (control–control pairs included for training, excluded for validation), and initializes the train/eval input encoders — for scGPT these differ in truncation policy, while Geneformer reuses a single encoder for both phases. A `StepLR` scheduler is created lazily inside `train()` (the optimizer-level `scheduler` attribute is `None` at construction) with `step_size = len(train_loader)`, so the learning rate decays by `scheduler_gamma` once per epoch and is advanced inside every `train_step`.

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L205-L237), [training_geneformer.py](/src/nanomirrors/models/geneformer/training_geneformer.py#L215-L223), [training_state.py](/src/nanomirrors/models/state/training_state.py#L219-L232)

The orchestration uses a `while not stop_training` outer loop over `for batch in train_loader`, with a `tqdm` progress bar initialized to `max_steps` and resumed from `global_step` (enabling checkpoint-continued runs). Three periodic triggers fire inside the step loop: logging every `log_every` steps, validation every `val_every` steps (plus always at step 1), and a terminal `max_steps` guard. Validation delegates to `evaluate()`, which runs `test_step` over every validation batch, aggregates predictions into NumPy arrays, and computes the full perturbation metric suite — meaning every validation event is a complete metric evaluation, not just a loss reduction.

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L243-L299), [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L309-L346), [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L303-L307)

```mermaid
flowchart TD
    A["while not stop_training"] --> B["for batch in train_loader"]
    B --> C["train_step: autocast forward, scaled backward, clip, optimizer step"]
    C --> D{"Validation due? step 1 or step mod val_every"}
    D -- "No" --> H{"global_step reached max_steps?"}
    D -- "Yes" --> E["evaluate val_loader: loss + perturbation metrics"]
    E --> F{"pearson_delta_all_genes improved?"}
    F -- "Yes" --> G["save_checkpoint, patience = 0"]
    F -- "No" --> I["patience += 1"]
    I --> J{"patience >= early_stopping_patience?"}
    J -- "Yes" --> K["stop_training = True"]
    J -- "No" --> H
    G --> H
    H -- "Yes" --> K
    H -- "No" --> B
    K --> L["Return train_losses, val_losses, metrics_history"]
```

*Prerequisite: read the diagram as the per-iteration control flow of `train()`; the inner `break` on early stopping exits the epoch iterator, and the outer `while` condition then terminates cleanly.*

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L255-L299)

## AMP Strategy: Adaptive dtype, Conditional Gradient Scaling

Precision policy is resolved once in `__init__` and reused for every forward pass. The AMP dtype is **hardware-adaptive**: `bfloat16` whenever the device is CPU or a CUDA device reporting bf16 support, otherwise `float16`. The `GradScaler` is constructed on `"cuda"` with an explicit enable predicate — `amp AND cuda AND dtype == float16` — because bf16 shares the fp32 exponent range and therefore needs no dynamic loss scaling. This is why an AMP-enabled bf16 run still executes `scaler.scale(...)`, `unscale_`, and `step(...)` as no-ops on a passthrough scaler, keeping a single code path.

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L55-L73), [training_geneformer.py](/src/nanomirrors/models/geneformer/training_geneformer.py#L58-L76), [training_state.py](/src/nanomirrors/models/state/training_state.py#L75-L93)

| Condition | AMP dtype | GradScaler active |
|---|---|---|
| `amp=True`, CPU | `bfloat16` | No (scaler gated to CUDA) |
| `amp=True`, CUDA with bf16 support | `bfloat16` | No (bf16 needs no scaling) |
| `amp=True`, CUDA without bf16 | `float16` | **Yes** (dynamic loss scaling) |
| `amp=False` | dtype ignored | No (autocast disabled everywhere) |

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L56-L73), [training_geneformer.py](/src/nanomirrors/models/geneformer/training_geneformer.py#L68-L72)

> [!TIP]
> The `error_if_nonfinite` flag passed to `clip_grad_norm_` is deliberately two-valued: `False` when the scaler is enabled (inf/NaN gradients are an expected, recoverable scaler event — the optimizer step is skipped and the scale halves on the next `update()`), but `True` in full-precision mode, where a non-finite gradient is a genuine bug and should raise immediately.

The backward pipeline in `train_step` follows the canonical AMP ordering: forward and loss inside `torch.amp.autocast(device_type, dtype, enabled)`; `scaler.scale(loss).backward()`; **explicit** `scaler.unscale_(optimizer)` before clipping (required — clipping unscaled gradients would corrupt fp16-scaled magnitudes); the gradient-norm clip with the finite-check behavior described above; then `scaler.step(optimizer)` and `scaler.update()`. Note that scGPT applies the loss only over unmasked positions (`outputs[valid], targets[valid]` via `~padding_mask`), Geneformer uses plain MSE over full targets, and State replaces MSE entirely with an energy-distance `SamplesLoss` averaged over the cell-set dimension — the AMP pipeline is agnostic to all three.

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L100-L132), [training_geneformer.py](/src/nanomirrors/models/geneformer/training_geneformer.py#L103-L132), [training_state.py](/src/nanomirrors/models/state/training_state.py#L120-L147)

Inference paths are also precision-consistent: `val_step` runs under `@torch.no_grad` and `test_step` under `@torch.inference_mode()`, but both still wrap their forward pass in the same `autocast` context — so validation loss and selection metrics are computed on bf16/fp16 outputs, matching the training-time numerics. Before metric aggregation, `evaluate()` explicitly casts outputs and targets back to float32 (`outputs.detach().float().cpu().numpy()`), isolating reduced-precision compute from NumPy-side analysis. AMP is on by default for scGPT and Geneformer but **off** for State, whose energy-distance objective presumably proved less stable under reduced precision.

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L143-L197), [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L320-L321), [training_state.py](/src/nanomirrors/models/state/training_state.py#L27)

## Early Stopping: Task-Metric Selection with Validation-Event Patience

Early stopping is anchored to a **maximized task metric**, not validation loss. Before the loop, the trainer initializes `best_val_metric = float("-inf")`, pins `metric_category = "expression"` and `metric_name = "pearson_delta_all_genes"`, and resets `patience = 0`. At each validation event, if `val_results[metric_category][metric_name]` exceeds the running best, the trainer saves a checkpoint and resets patience; otherwise patience increments and, upon reaching `early_stopping_patience`, sets `stop_training = True`. The val loss is recorded in history but plays no role in the stopping decision — the criterion is the Pearson correlation of predicted *delta* expression across all genes (metric internals covered in [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis)).

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L243-L246), [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L284-L294), [training_state.py](/src/nanomirrors/models/state/training_state.py#L278-L289)

> [!TIP]
> Patience counts **validation events**, not optimizer steps. The effective no-improvement budget in steps is `early_stopping_patience × val_every`: scGPT tolerates 20 × 50 = 1,000 stagnant steps before stopping, while Geneformer and State tolerate 40 × 100 = 4,000. When tuning, changing `val_every` silently rescales your early-stopping horizon.

Checkpointing and stopping are tightly coupled to resume semantics. `save_checkpoint` persists the model state, optimizer state, `global_step`, and both configs (`asdict` of model config and trainer config) in a single `.pt` file; `load_checkpoint` restores everything including `global_step`, emits a warning if the serialized model config differs from the live one, and the next `train()` call resumes the progress bar from the restored step. The task runner exploits this contract directly: after `trainer.train(...)` returns the history dict (`train_losses`, `val_losses`, `metrics_history` — serialized to `training_history.json`), it unconditionally calls `trainer.load_checkpoint(f"{save_dir}/best_model.pt")` before running `trainer.test()` on the held-out split, guaranteeing that final test numbers reflect the best-validation model rather than the last-trained one.

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L365-L386), [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L249-L254), [perturbation_response_prediction.py](/src/nanomirrors/tasks/perturbation_response_prediction.py#L162-L178)

## Configuration Surface Across Model Families

The three config dataclasses expose the same field names, making the loop behavior portable across families — only the defaults differ:

| Parameter | scGPT | Geneformer | State | Role in the loop |
|---|---|---|---|---|
| `lr` | 1e-4 | 1e-3 | 1e-3 | Adam optimizer init |
| `max_steps` | 10,000 | 20,000 | 20,000 | Hard step budget |
| `batch_size` | 64 | 32 | 32 | DataLoader batch size |
| `amp` | **True** | **True** | **False** | Master AMP switch |
| `scheduler_gamma` | 0.9 | 0.9 | — | Per-epoch StepLR decay |
| `gradient_clip_norm` | 1.0 | 10.0 | 10.0 | Clip bound after unscale |
| `early_stopping_patience` | 20 | 40 | 40 | Validation events before stop |
| `val_every` | 50 | 100 | 100 | Steps between validations |
| `log_every` | 20 | 20 | 20 | Steps between train-loss logs |

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L20-L32), [training_geneformer.py](/src/nanomirrors/models/geneformer/training_geneformer.py#L19-L31), [training_state.py](/src/nanomirrors/models/state/training_state.py#L22-L33)

## Design Trade-offs

The duplication-by-convention design has clear strengths: every trainer is self-contained, dependency-light (plain PyTorch + `tqdm`, no external trainer framework), and trivially hackable per family — State simply omits the scheduler, and the AMP pipeline absorbs differing losses without special cases. The costs are equally concrete: any fix to the loop (e.g., the explicit unscale-before-clip ordering or the two-valued `error_if_nonfinite` guard) must be replicated in three files, and validation cost scales with the metric suite, since every `val_every` interval triggers a full `compute_perturbation_metrics` pass over the validation loader rather than a cheap loss-only probe. A secondary subtlety: patience accumulates only when a validation event occurs, so a `val_every` interval that is large relative to dataset epoch length stretches the effective stopping horizon.

| Aspect | Strength | Weakness |
|---|---|---|
| Duplication strategy | Per-family autonomy; no framework lock-in | Three copies of identical loop logic to maintain |
| AMP handling | Single code path; bf16 vs fp16 handled by scaler gating | Autocast left on during evaluation couples selection metrics to training precision |
| Early stopping | Aligned with scientific objective (delta-expression Pearson), not surrogate loss | Full metric suite recomputed each validation; patience semantics tied to `val_every` |
| Resume support | Optimizer + step + both configs persisted | Only the best checkpoint is retained; no rolling restart history |

Sources: [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L274-L276), [training_scgpt.py](/src/nanomirrors/models/scgpt/training_scgpt.py#L337-L345), [training_state.py](/src/nanomirrors/models/state/training_state.py#L105-L108)

## Where to Go Next

To see this loop operating end-to-end with data splits and CLI flags, continue with [Perturbation Response Prediction Workflow](4-perturbation-response-prediction-workflow). For how the trainer/model/encoder classes are dynamically resolved, review [Auto Facades: Model, Encoder, Trainer](8-auto-facades-model-encoder-trainer) and [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution). The selection metric `pearson_delta_all_genes` is dissected in [Perturbation Metrics and DE Gene Analysis](19-perturbation-metrics-and-de-gene-analysis), and the methodology for verifying that re-implemented models reproduce reference numerics — relevant when trusting bf16-vs-fp32 comparisons — is covered in [Numerical Equivalence Verification Methodology](20-numerical-equivalence-verification-methodology). To add a fourth family to this loop pattern, follow [Extending with New Models](21-extending-with-new-models).
