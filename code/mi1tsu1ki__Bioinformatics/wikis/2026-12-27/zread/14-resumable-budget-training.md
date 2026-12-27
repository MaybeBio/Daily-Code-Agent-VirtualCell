

Training a multi-tier foundation model on consumer-grade hardware (a single RTX 4060 8GB, Apple Silicon, or even CPU) means long-running jobs that must survive interruption — whether from a Ctrl+C, a machine reboot, or a deliberate "train for 30 minutes and stop" policy. scBridge-FM solves this with **Resumable Budget Training**: a three-layer design that combines per-epoch atomic checkpoints, a wall-clock/epoch budget governor that exits cleanly with code 75, and stage-level resume in the experiment driver. This page explains how the three layers cooperate so that re-running `python scripts/run_experiments.py` continues exactly where training stopped, with zero lost progress.

Sources: [run_experiments.py](scripts/run_experiments.py#L1-L11), [train.py](src/scbridge_fm/train.py#L33-L47)

## The Problem: Long Jobs on Shared, Finite Hardware

The experiment suite pretrains five configurations — Pan-Organ Base, MGM-Only ablation, Single-Organ Base, Pan-Organ Light, and Pan-Organ Large (20.07M params) — then runs cross-platform fine-tuning benchmarks across three datasets. On the target hardware this spans hours. Two failure modes must be handled: *unplanned* interruption (power loss, OOM, manual kill), which must not corrupt or waste completed epochs, and *planned* interruption (a compute budget), which must stop cleanly at an epoch boundary so state remains consistent. Both modes are handled by the same checkpoint machinery, differing only in who triggers the stop.

Sources: [run_experiments.py](scripts/run_experiments.py#L1-L11), [configs.py](src/scbridge_fm/configs.py#L24-L64)

The driver's docstring states the contract explicitly: the suite is "Fully Epoch-Level & Stage-Level Resumable" and "Interrupt safely at any time (Ctrl+C); re-running `python scripts/run_experiments.py` automatically resumes from the last finished epoch / stage with zero lost progress." This is the design goal every mechanism below serves.

Sources: [run_experiments.py](scripts/run_experiments.py#L1-L11)

## Three-Layer Resumability Architecture

Resumability is layered by granularity, from finest to coarsest. Each layer independently tolerates interruption at its own level, and together they form a recovery chain: a fresh process first tries the fastest recovery (stage-level skip), then falls back to epoch-level restore, and only trains from scratch when no state exists.

```mermaid
graph TB
    subgraph L1["Layer 1 — Budget Governor (process level)"]
        ENV["SCBRIDGE_STOP_AFTER_EPOCHS<br/>SCBRIDGE_TIME_BUDGET_SEC"] --> GOV["_maybe_stop_for_budget()<br/>cleanup + SystemExit(75)"]
    end
    subgraph L2["Layer 2 — Epoch Checkpoints (epoch level)"]
        ATOMIC["_atomic_torch_save()<br/>.tmp → replace"] --> RESPT["&lt;checkpoint&gt;.resume.pt<br/>model + opt + sched + scaler<br/>+ history + counters"]
        RESPT --> RESTORE["Partial resume<br/>RESUME-EPOCH"]
    end
    subgraph L3["Layer 3 — Stage Resume (experiment level)"]
        FINAL["Final &lt;checkpoint&gt;.pt<br/>self-describing payload"] --> SKIP["Driver checkpoint-exists check<br/>RESUME-SKIP"]
        SUMMARY["experiment_summary.json<br/>atomic merge"] --> SKIP
    end
    GOV -- "stops between epochs,<br/>after save" --> RESPT
    FINAL -- "written on completion,<br/>.resume.pt deleted" --> SKIP
```

Sources: [train.py](src/scbridge_fm/train.py#L30-L47), [train.py](src/scbridge_fm/train.py#L113-L118), [train.py](src/scbridge_fm/train.py#L210-L228), [run_experiments.py](scripts/run_experiments.py#L176-L183)

| Layer | Granularity | Mechanism | Survives |
| --- | --- | --- | --- |
| Budget governor | Whole process | Env-var check → `SystemExit(75)` | Planned time/epoch budgets |
| Epoch checkpoint | Single epoch | Atomic `.resume.pt` with optimizer/scheduler state | Crashes, Ctrl+C, reboots |
| Stage resume | Whole experiment | Final-checkpoint existence check + summary JSON merge | Re-runs after any interruption |

Sources: [train.py](src/scbridge_fm/train.py#L33-L47), [train.py](src/scbridge_fm/train.py#L310-L328), [run_experiments.py](scripts/run_experiments.py#L178-L183)

## Layer 1: The Budget Governor and Exit Code 75

The governor is a single function, `_maybe_stop_for_budget`, consulted at every epoch boundary of both training engines. It reads two environment variables: `SCBRIDGE_STOP_AFTER_EPOCHS` caps the number of *epochs run in this process*, and `SCBRIDGE_TIME_BUDGET_SEC` caps *wall-clock time elapsed since process start* (measured against `_PROCESS_START_TIME`, captured at module import). When either budget is exhausted, it releases GPU/MPS memory via `cleanup_gpu_memory()` and raises `SystemExit(75)` — a clean, detectable exit rather than an exception traceback.

Sources: [train.py](src/scbridge_fm/train.py#L30-L47), [hardware.py](src/scbridge_fm/hardware.py#L157-L168)

| Environment variable | Units | Default | Trigger condition | Runtime behavior |
| --- | --- | --- | --- | --- |
| `SCBRIDGE_STOP_AFTER_EPOCHS` | Epochs this process | `0` (disabled) | `epochs_ran >= stop_ep` | Print `[CHECKPOINT-STOP]`, cleanup, exit 75 |
| `SCBRIDGE_TIME_BUDGET_SEC` | Seconds since process start | `0.0` (disabled) | `elapsed >= budget` | Print `[TIME-BUDGET-STOP]`, cleanup, exit 75 |

Sources: [train.py](src/scbridge_fm/train.py#L33-L47)

Critically, the governor is only consulted *after* the current epoch's checkpoint has been saved, and is skipped entirely on the final epoch (the calls are guarded by `if ep < epochs`). This guarantees that exit 75 never happens with unsaved progress — the stop always lands on a durable state boundary.

> [!TIP]
> Because `_PROCESS_START_TIME` is set at module import, the time budget is **per-process**, not global. An external wrapper can therefore loop: run training → observe exit code 75 → restart → the new process gets a fresh full time window while `.resume.pt` carries the epoch cursor forward. Exit code 75 is the contract between the trainer and any scheduler that slices a long run into budget-sized chunks.

Sources: [train.py](src/scbridge_fm/train.py#L30-L47), [train.py](src/scbridge_fm/train.py#L330-L335)

## Layer 2: Atomic Checkpoint Writes

Every checkpoint write — rolling and final — goes through `_atomic_torch_save`, which writes to a `path.tmp` sibling and then atomically `replace()`s the destination. If the process dies mid-write, the `.tmp` file is discarded and the previous checkpoint remains intact and loadable. The same tmp-then-replace pattern is used for the experiment summary JSON (`_save_summary` in the driver), so the metadata ledger is as crash-safe as the model weights.

Sources: [train.py](src/scbridge_fm/train.py#L113-L118), [run_experiments.py](scripts/run_experiments.py#L56-L60)

## Layer 2: Epoch-Level Resume State

Each training engine maintains a **rolling resume checkpoint** at `save_path.with_suffix(".resume.pt")` — i.e., `pretrain_panorgan_base.resume.pt` sitting next to the eventual final `pretrain_panorgan_base.pt`. It is rewritten after every non-final epoch and restored on the next launch. The restoration is total: model weights, optimizer state, cosine LR scheduler position, GradScaler state (FP16 GPUs only), full metrics history, and cumulative counters.

Sources: [train.py](src/scbridge_fm/train.py#L210-L228), [train.py](src/scbridge_fm/train.py#L310-L328)

| Saved field | Pretrain `.resume.pt` | Finetune `.resume.pt` | Purpose |
| --- | --- | --- | --- |
| `completed_epoch` | ✔ | ✔ | Resume cursor (`start_epoch = completed + 1`) |
| `state_dict` | ✔ (CPU tensors) | ✔ (CPU tensors) | Model weights |
| `opt_state_dict` | ✔ | ✔ | AdamW momentum/variance moments |
| `sched_state_dict` | ✔ | ✔ | Cosine LR schedule position |
| `scaler_state_dict` | ✔ (FP16 CUDA only) | ✔ (FP16 CUDA only) | AMP loss-scale state |
| `history` | ✔ | ✔ | Per-epoch metric log continuity |
| `elapsed_sec` | ✔ | ✔ | Cumulative train time across restarts |
| `total_cells_seen` | ✔ | — | Throughput accounting |
| `peak_vram_gb` | ✔ (running max) | ✔ (running max) | Hardware telemetry across restarts |
| `best_val_f1` / `best_state` | — | ✔ | Best-epoch snapshot for final restore |

Sources: [train.py](src/scbridge_fm/train.py#L315-L328), [train.py](src/scbridge_fm/train.py#L656-L670)

The counters matter for reporting integrity: `elapsed_sec` accumulates across restarts (`elapsed_prev + (time.time() - t0)`), and `peak_vram_gb` takes the running maximum (`max(peak_vram_prev, cur_vram)`), so the final summary reports true whole-run figures — total training seconds, aggregate throughput in cells/sec, and peak VRAM — even when the run was interrupted five times. The fine-tuning engine additionally carries `best_val_f1` and the best-epoch `best_state` tensors in its resume file, since its final model is the best-validation-F1 snapshot, not the last epoch.

Sources: [train.py](src/scbridge_fm/train.py#L337-L355), [train.py](src/scbridge_fm/train.py#L645-L647), [train.py](src/scbridge_fm/train.py#L663-L666)

## The Resume Decision Flow

Both engines implement an identical three-way decision at startup, producing three distinct log markers you will see in the console:

```mermaid
flowchart TD
    A["Training call with<br/>save_path + resume=True"] --> B{"Final checkpoint<br/>save_path exists?"}
    B -- "Yes" --> C["[RESUME-SKIP] load final weights<br/>return immediately"]
    B -- "No" --> D{".resume.pt exists?"}
    D -- "Yes" --> E["[RESUME-EPOCH] restore model + opt<br/>+ sched + scaler + counters<br/>start_epoch = completed + 1"]
    D -- "No" --> F["Fresh start, epoch 1"]
    E --> G["Train one epoch"]
    F --> G
    G --> H["Validate + append history"]
    H --> I{"ep < total epochs?"}
    I -- "Yes" --> J["Atomic save .resume.pt"]
    J --> K{"Budget reached?"}
    K -- "Yes" --> L["cleanup + SystemExit(75)"]
    K -- "No" --> G
    I -- "No" --> M["Atomic save final .pt<br/>delete .resume.pt"]
    M --> N{"Budget reached?"}
    N -- "Yes" --> L
    N -- "No" --> O["Return model + summary"]
```

Sources: [train.py](src/scbridge_fm/train.py#L145-L153), [train.py](src/scbridge_fm/train.py#L210-L228), [train.py](src/scbridge_fm/train.py#L310-L335)

The **fast path** (`[RESUME-SKIP]`) fires when the final checkpoint already exists — the most common case on re-runs. It loads `state_dict` with `strict=False` and returns immediately with the stored summary/metrics, costing seconds instead of hours. The **partial path** (`[RESUME-EPOCH]`) is the mid-run recovery: everything needed to continue the cosine schedule and optimizer moments exactly mid-stream is restored, and training resumes at `completed_epoch + 1`.

Sources: [train.py](src/scbridge_fm/train.py#L145-L153), [train.py](src/scbridge_fm/train.py#L211-L228)

The fine-tune fast path is metadata-aware: because the final checkpoint stores `finetune_mode`, `lora_rank`, and `use_prototypical`, loading reconstructs the exact architecture variant — re-applying LoRA adapters or the prototypical classifier head — before loading weights, so the resumed model is bit-identical in structure to the one that saved it.

> [!TIP]
> Checkpoints are **self-describing**: the final payload embeds the full `ScBridgeConfig` dict, `gene_vocab`, `coexpr_bias`, class/batch names, and stage metadata. This is why the same `.pt` file serves three roles — resume anchor, inference artifact (consumed by `pipeline.load_checkpoint`), and experiment ledger (`ckpt["summary"]` is merged into `experiment_summary.json` without re-training).

Sources: [train.py](src/scbridge_fm/train.py#L450-L461), [train.py](src/scbridge_fm/train.py#L361-L372), [pipeline.py](src/scbridge_fm/pipeline.py#L31-L46)

## Layer 3: Stage-Level Resume in the Experiment Driver

Above the epoch layer, `scripts/run_experiments.py` applies *existence checks* per experiment block. Before building a corpus or touching the GPU, each stage (e.g., Pan-Organ Base) tests whether its final checkpoint file already exists under `checkpoints/`; if so it prints `[RESUME-SKIP]` and pulls the training summary directly out of the checkpoint instead of recomputing. All five pretraining stages and every fine-tuning benchmark pass `resume=True`, delegating finer-grained recovery to Layer 2.

Sources: [run_experiments.py](scripts/run_experiments.py#L176-L213), [run_experiments.py](scripts/run_experiments.py#L239-L261), [run_experiments.py](scripts/run_experiments.py#L278-L293), [run_experiments.py](scripts/run_experiments.py#L310-L325)

The results ledger participates in resume too: `_load_or_init_summary` loads the existing `outputs/summary/experiment_summary.json` on startup and merges it over a freshly initialized schema (preserving all completed-stage sections, refreshing the hardware fingerprint). Combined with per-stage atomic `_save_summary` calls after each milestone, the JSON on disk always reflects the highest completed stage.

Sources: [run_experiments.py](scripts/run_experiments.py#L56-L84), [run_experiments.py](scripts/run_experiments.py#L211-L212)

| Checkpoint artifact | Location | Written when | Consumed by |
| --- | --- | --- | --- |
| Rolling resume state | `checkpoints/<name>.resume.pt` | Every non-final epoch | Next launch of the same engine (`[RESUME-EPOCH]`) |
| Final stage checkpoint | `checkpoints/<name>.pt` (e.g., `pretrain_panorgan_base.pt`) | Training completion | Driver `[RESUME-SKIP]`, Web Workbench / CLI inference |
| Experiment ledger | `outputs/summary/experiment_summary.json` | After each stage milestone | Driver startup merge, figure generation |

Sources: [paths.py](src/scbridge_fm/paths.py#L31-L43), [train.py](src/scbridge_fm/train.py#L361-L374), [run_experiments.py](scripts/run_experiments.py#L63-L84)

## Operating a Budgeted Run

A complete interruption/recovery cycle looks like this:

```mermaid
sequenceDiagram
    participant Op as Operator
    participant Dr as run_experiments.py
    participant Tr as train.py engine
    participant Dk as checkpoints/
    Op->>Dr: SCBRIDGE_TIME_BUDGET_SEC=1800 python scripts/run_experiments.py
    Dr->>Dk: stage check → pretrain_panorgan_base.pt missing
    Dr->>Tr: pretrain_foundation_model(resume=True)
    Tr->>Dk: .resume.pt exists → [RESUME-EPOCH] from epoch 3
    Tr->>Tr: epochs 3, 4 (atomic save each)
    Tr->>Op: [TIME-BUDGET-STOP] elapsed ≥ 1800s → exit 75
    Note over Tr: cleanup_gpu_memory() before exit
    Op->>Dr: re-run (same or new budget)
    Dr->>Tr: resume=True again
    Tr->>Dk: .resume.pt → [RESUME-EPOCH] from epoch 5
    Tr->>Dk: final epoch → atomic .pt, delete .resume.pt
    Dr->>Dk: next stage sees .pt → [RESUME-SKIP]
```

Sources: [run_experiments.py](scripts/run_experiments.py#L176-L212), [train.py](src/scbridge_fm/train.py#L210-L228), [train.py](src/scbridge_fm/train.py#L376-L381)

Note the CLI deliberately has **no training subcommand** — `scbridge` covers `info`, `annotate`, `attribute`, `perturb`, and `gptcelltype` only. Budget training is driven exclusively through `scripts/run_experiments.py` plus the two environment variables, keeping the operational surface minimal: one script, two knobs, one exit code.

Sources: [cli.py](src/scbridge_fm/cli.py#L20-L48)

## Design Properties and Trade-offs

The design optimizes for *crash-consistency over checkpoint frequency*: per-epoch (not per-step) granularity keeps write overhead negligible on a 4060-class disk while capping worst-case loss at one epoch of compute. Atomic replace makes every write crash-safe at file level, and saving rolling state as CPU tensors bounds host-RAM spikes. The cost is that the resume checkpoint is written in full every epoch — a deliberate trade favoring simplicity and robustness over incremental checkpointing, appropriate for runs of 4–8 epochs per stage.

Sources: [train.py](src/scbridge_fm/train.py#L113-L118), [train.py](src/scbridge_fm/train.py#L310-L328)

| Design decision | Benefit | Cost |
| --- | --- | --- |
| Per-epoch (not per-step) checkpoints | Negligible I/O overhead; simple invariant | Up to one epoch of work lost on crash |
| Exit 75 at epoch boundaries only | State always consistent at stop | Budget granularity = one epoch |
| Full-state `.resume.pt` rewrite each epoch | Any interruption resumable, exact optimizer/schedule continuity | Larger writes; no incremental delta |
| Self-describing final checkpoints | Stateless reconstruction by any consumer (driver, pipeline, workbench) | Larger artifact (embeds config + vocab + coexpr prior) |

Sources: [train.py](src/scbridge_fm/train.py#L330-L335), [train.py](src/scbridge_fm/train.py#L361-L372)

This mechanism is what makes the surrounding training strategy practical: the budget governor and epoch resume assume the two-stage curriculum described in [Two-Stage Pretraining Strategy](11-two-stage-pretraining-strategy) and the optimizer configuration from [Model Tier Configuration](10-model-tier-configuration); the stage-level ledger feeds directly into the reproduction workflow in [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline), and the resume-skip semantics underpin how benchmarks in [Baseline Benchmark Protocol](15-baseline-benchmark-protocol) can be re-run selectively without retraining everything.
