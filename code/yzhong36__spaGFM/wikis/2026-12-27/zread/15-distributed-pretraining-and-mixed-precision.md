

This page documents the execution machinery that makes spaGFM's pretraining run at scale: the NCCL-backed `DistributedDataParallel` process model in `run_train.py`, the per-rank data sharding contract, and the automatic mixed precision (AMP) pipeline with gradient accumulation in `train.py`. The design goal is a single code path where one process per GPU communicates only through collective operations, with **rank 0 as the sole writer** of logs and checkpoints. Fine-tuning deliberately stays single-device and is only touched here where it shares the AMP machinery; the fine-tuning architecture itself is covered in [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies).

Sources: [run_train.py](/spaGFM/stRoamer/training/run_train.py#L1-L257), [train.py](/spaGFM/stRoamer/training/train.py#L1-L188)

## Process Topology: One Rank Per GPU

Pretraining is orchestrated through a spawn-style entry point `run(rank, world_size, params, input_graph)` — the canonical signature for `torch.multiprocessing.spawn`, where an external launcher starts `world_size` worker processes (controlled by the `--n_gpu` flag, default 1). Each worker re-executes this function, so every rank performs its own initialization: a deterministic seed via `set_seed(2025)` (which pins `cudnn.deterministic=True` and disables benchmark autotuning for reproducibility), then the rendezvous. Notably, the code sets `MASTER_ADDR=localhost` and `MASTER_PORT` itself from `--master_port` (default `12345`) rather than relying on `torchrun`-injected environment variables — meaning the whole distributed job is self-contained inside Python and multiple local jobs can coexist by varying the port. The NCCL process group is initialized with an explicit 30-minute timeout and a bound `device_id`, which ties each communicator to `cuda:{rank}` for correct device-aware collectives.

Sources: [run_train.py](/spaGFM/stRoamer/training/run_train.py#L56-L69), [get_args.py](/spaGFM/stRoamer/utils/get_args.py#L33-L37), [helper.py](/spaGFM/stRoamer/utils/helper.py#L59-L80)

The telemetry layer mirrors this topology: rank 0 calls `wandb.init` with the real project/run configuration, while every other rank calls `wandb.init(mode="disabled")`. This is the first instance of a recurring pattern — **collective computation, rank-0 side effects** — that recurs for logging, evaluation, and checkpointing throughout the loop. Teardown is symmetric: `dist.destroy_process_group()` followed by `wandb.finish()` on every rank.

Sources: [run_train.py](/spaGFM/stRoamer/training/run_train.py#L88-L97), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L253-L255)

```mermaid
flowchart TB
    L["External launcher (mp.spawn pattern)<br/>world_size = --n_gpu"] --> P0 & P1
    subgraph P0["Worker process, rank = 0"]
        A0["set_seed(2025)<br/>cudnn deterministic"] --> B0["init_process_group(nccl)<br/>cuda:0, timeout 30 min"]
        B0 --> C0["DDP(stRoamer)"]
        C0 --> D0["wandb: online"]
    end
    subgraph P1["Worker process, rank = 1"]
        A1["set_seed(2025)<br/>cudnn deterministic"] --> B1["init_process_group(nccl)<br/>cuda:1, timeout 30 min"]
        B1 --> C1["DDP(stRoamer)"]
        C1 --> D1["wandb: disabled"]
    end
    B0 & B1 -. "rendezvous via<br/>MASTER_ADDR:MASTER_PORT" .-> NC["NCCL communicator"]
    C0 & C1 -. "gradient all-reduce" .-> NC
    P0 -.-> FS["step_*.pt / epoch_*.pt<br/>(rank 0 only)"]
```

## Data Sharding with DistributedSampler

Sharding happens strictly after the process group exists: `DistributedSampler(input_graph, num_replicas=world_size, rank=rank)` partitions the dataset so each rank sees a disjoint, equal-sized shard, and the PyG `DataLoader` is constructed with `shuffle=False` (shuffling delegated to the sampler), `pin_memory=True` for faster H2D copies, and `persistent_workers=True` whenever `n_cpu > 0` to avoid respawning worker processes each epoch. Each epoch calls `sampler.set_epoch(epoch)` — without this, every replica would consume the identical shuffle pattern every epoch, silently destroying IID-ness across epochs.

Sources: [run_train.py](/spaGFM/stRoamer/training/run_train.py#L117-L131), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L197-L200)

There is one important exception encoded in the loader: when the input graph is an **on-the-fly** construction (`input_graph.on_the_fly`), sampler shuffling is disabled entirely and each rank preloads its own shard (`shard_idx=rank`) into the on-the-fly cache before the DataLoader starts, optionally on a CUDA device for fast random-walk expansion. This trades shuffle randomness for deterministic per-rank shard assignment, which keeps memory bounded for large tissue graphs. The per-rank shard length also defines the epoch size: `params['steps_per_epoch'] = len(graph)` counts only this rank's steps.

Sources: [run_train.py](/spaGFM/stRoamer/training/run_train.py#L99-L115), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L117-L131)

## The Mixed Precision Pipeline

AMP is configured by exactly two flags — `--use_amp` (default `False`) and `--amp_dtype` (`float16` | `bfloat16`, default `bfloat16`) — and implemented with a three-part contract that the training loop enforces precisely:

1. **Provisioning**: the launcher creates `GradScaler(enabled=use_amp)` only when AMP is on, importing from the modern `torch.amp` namespace with a fallback to the deprecated `torch.cuda.amp` for older torch builds.
2. **Compute region**: in the inner loop, only the forward pass and the loss sit inside `autocast(device_type=device.type, dtype=amp_dtype, enabled=use_amp)` — the backward pass stays outside the context, as AMP requires.
3. **Scaling decision**: `use_scaler = use_amp and amp_dtype == torch.float16 and scaler is not None` — the scaler is engaged *only* for `float16`. `bfloat16` inherits the fp32 exponent width, so gradient underflow is not a risk and loss scaling is deliberately bypassed.

Sources: [get_args.py](/spaGFM/stRoamer/utils/get_args.py#L119-L122), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L6-L9), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L186-L191), [train.py](/spaGFM/stRoamer/training/train.py#L29-L31), [train.py](/spaGFM/stRoamer/training/train.py#L58-L68)

| Property | `float16` | `bfloat16` (default) |
|---|---|---|
| Dynamic range | Narrow mantissa-heavy format | Wide fp32-equivalent exponent |
| `GradScaler` | Required (`use_scaler=True`) | Bypassed entirely |
| Failure mode guarded against | Gradient underflow → skipped optimizer steps | None — no loss scaling needed |
| Typical hardware fit | Pre-Ampere GPUs | Ampere and newer |

> [!TIP]
> The scaling decision is re-derived inside `train()` from the dtype, not inherited from the `GradScaler(enabled=...)` flag at construction. This makes the two-layer guard (`use_amp` AND `amp_dtype == float16`) the single source of truth — a `GradScaler` instance passed with `bfloat16` training is silently inert rather than harmful.

The optimizer-side ordering is the classical AMP sequence, and the ordering matters: `scaler.unscale_(optimizer)` runs **before** `clip_grad_norm_`, because clipping unscaled gradients would clip the wrong magnitudes; only then do `scaler.step` + `scaler.update` fire, with `update` adjusting the scale factor based on whether inf/NaN gradients caused a step skip.

Sources: [train.py](/spaGFM/stRoamer/training/train.py#L72-L90)

```mermaid
flowchart TD
    A["Micro-batch from DistributedSampler shard"] --> B["pin_memory → to(device, non_blocking)"]
    B --> C{"use_amp?"}
    C -- "yes" --> D["autocast(dtype = fp16 / bf16)"]
    C -- "no" --> E["full fp32 forward"]
    D --> F["loss, emb = model(graph, nodes)"]
    E --> F
    F --> G["scaled_loss = loss / grad_accum_steps"]
    G --> H{"amp_dtype == float16?"}
    H -- "yes" --> I["scaler.scale(loss).backward()"]
    H -- "no (bf16)" --> J["loss.backward()"]
    I & J --> K{"(i + 1) mod grad_accum_steps == 0?"}
    K -- "no" --> L["EMA update check<br/>i mod ema_update_every"] --> A
    K -- "yes" --> M{"use_scaler?"}
    M -- "yes" --> N["scaler.unscale_() → clip_grad_norm_ →<br/>scaler.step() → scaler.update()"]
    M -- "no" --> O["clip_grad_norm_ → optimizer.step()"]
    N --> P["zero_grad() + scheduler.step()"]
    O --> P
```

## Gradient Accumulation and the Linear LR Scaling Rule

Effective batch size is a product of three orthogonal knobs, and the launcher keeps the optimizer mathematically consistent across all of them. Micro-batches are each divided by `grad_accum_steps` so the accumulated gradient equals the mean over the full logical batch, and the optimizer only steps every `grad_accum_steps` micro-batches. On top of this, the **linear scaling rule** is applied by default (`--scale_lr_by_world_size`, default `True`):

```
effective_lr = lr × world_size × grad_accum_steps
```

This one-liner is what makes `--n_gpu` a throughput knob rather than an implicit hyperparameter change — multiplying the learning rate by the gradient-reduction factor preserves the effective step size as hardware scales. If a checkpoint-accurate LR is required, setting `scale_lr_by_world_size=False` collapses the formula back to the raw `--lr`.

Sources: [train.py](/spaGFM/stRoamer/training/train.py#L68), [train.py](/spaGFM/stRoamer/training/train.py#L77-L90), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L152-L155), [get_args.py](/spaGFM/stRoamer/utils/get_args.py#L83-L84)

The optimizer itself is AdamW with configuration-driven β₁/β₂/ε, and its parameter groups are either (a) the selective decay scheme from `get_adamw_param_groups` — zero weight decay on biases, all norm layers, embeddings, scalar/vector tensors, and the `mask_token` — or (b) uniform decay when `--adamw_decay_all_params` is set. A subtle DDP detail here: parameter groups are built from `wrapped.parameters()` (the un-wrapped `model.module`), not the DDP wrapper, so group construction is identical on every rank and the optimizer state maps 1:1 onto each replica.

Sources: [run_train.py](/spaGFM/stRoamer/training/run_train.py#L152-L184), [helper.py](/spaGFM/stRoamer/utils/helper.py#L21-L56)

A completeness guarantee closes the loop: if the epoch ends on an incomplete accumulation window (e.g., shard length not divisible by `grad_accum_steps`), the tail gradient is flushed with an unconditional step after the loop — otherwise those accumulated gradients would silently leak into the next epoch. With the default `batch_size=1` and one subgraph per micro-batch, accumulation is also how multi-sample logical batches are assembled at all.

Sources: [train.py](/spaGFM/stRoamer/training/train.py#L173-L184), [get_args.py](/spaGFM/stRoamer/utils/get_args.py#L74), [get_args.py](/spaGFM/stRoamer/utils/get_args.py#L83)

## Global Step Accounting and Coordinated Termination

Because each rank iterates over its own shard, the loop maintains a **global step counter** rather than a per-rank one:

```
current_step = world_size × (i + 1) + (current_epoch − 1) × len(graph) × world_size
```

This global counter drives everything step-based: the LR scheduler's position, periodic checkpoint intervals (`--save_step_wise_size`, default 20 000), online evaluation cadence (`--eval_every_steps`), and the training budget `--train_steps` (default 100 000). Treating `train_steps` as a *global* budget means total work is invariant to GPU count — doubling the GPUs halves wall-clock time without doubling total steps.

Sources: [train.py](/spaGFM/stRoamer/training/train.py#L120-L135), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L130-L131), [get_args.py](/spaGFM/stRoamer/utils/get_args.py#L79-L81)

Termination is the one place where naive per-rank logic would deadlock or diverge, so stopping is a **collective vote**: each rank raises a local flag when its global step reaches `train_steps`, the flags are summed with `dist.all_reduce(SUM)`, and *all* ranks break together if any rank voted stop. The exit path then runs `dist.barrier()` to synchronize and explicitly shuts down the DataLoader's persistent worker iterator before returning. This matters because with shards of equal size the ranks would normally hit the limit simultaneously — but the all-reduce makes the invariant explicit rather than assumed.

Sources: [train.py](/spaGFM/stRoamer/training/train.py#L151-L171)

## Cross-Rank Metric Averaging and the Rank-0 Discipline

Two granularities of metric reduction coexist. **Per-step**, the raw loss and the embedding standard deviation (a representation-collapse detector tied to the variance regularizer) are averaged across ranks via `all_reduce(AVG)` before logging, so the wandb curve reflects the true global batch rather than one shard's sample. **Per-epoch**, the aggregate loss dict returned by `train()` goes through the same `all_reduce(AVG)` treatment in the launcher when `world_size > 1`, and only rank 0 writes the epoch summary to the logger and wandb. Every other writer-side action follows the same rule, as summarized below.

Sources: [train.py](/spaGFM/stRoamer/training/train.py#L95-L118), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L207-L230)

| Operation | rank 0 | rank > 0 | Reduction involved |
|---|---|---|---|
| `wandb.init` | online, with config | `mode="disabled"` | — |
| Step-wise loss / emb-std logging | writes to wandb | contributes values | `all_reduce(AVG)` |
| Epoch loss summary | logs + writes | contributes values | `all_reduce(AVG)` |
| Step / epoch checkpoints | `torch.save` to `save_path` | skipped | — |
| Stop decision | logs "Reached max steps" | votes via flag | `all_reduce(SUM)` + `barrier` |

Sources: [run_train.py](/spaGFM/stRoamer/training/run_train.py#L88-L97), [train.py](/spaGFM/stRoamer/training/train.py#L95-L118), [train.py](/spaGFM/stRoamer/training/train.py#L151-L171), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L219-L248)

One rank-asymmetric operation is worth flagging because it interacts with DDP: the **EMA teacher update** (`core_model.ema_update(alpha=ema_alpha)`) runs on the *un-wrapped* module (`model.module`) every `--ema_update_every` micro-steps (default 10). Since each rank updates its own local copy from identically-reduced gradients, the EMA teachers remain in lockstep without any explicit synchronization — a design that only holds because DDP guarantees gradient parity across replicas. The EMA mechanism itself is dissected in [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization).

Sources: [train.py](/spaGFM/stRoamer/training/train.py#L43), [train.py](/spaGFM/stRoamer/training/train.py#L92-L93)

## Checkpoint Portability: Stripping the DDP Wrapper

All checkpoints — both the step-wise (`step_{N}.pt`) and epoch-wise (`epoch_{N}.pt`) variants — persist `model.module.state_dict()`, i.e., the clean module without DDP's `module.` prefix, together with the optimizer state and the full `params` dict. The reverse direction is handled with equal care: adaptation-mode loading strips any residual prefix defensively via `key.removeprefix("module.")`, then merges the checkpoint's stored architecture `params` with the user's CLI overrides (non-empty values win). The net effect is that **checkpoints are DDP-transparent**: a model trained on 8 GPUs loads identically into a single-GPU adaptation or inference run.

Sources: [run_train.py](/spaGFM/stRoamer/training/run_train.py#L26-L49), [train.py](/spaGFM/stRoamer/training/train.py#L136-L149), [run_train.py](/spaGFM/stRoamer/training/run_train.py#L232-L248)

> [!TIP]
> When loading these checkpoints externally (e.g., for [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction)), no prefix surgery is needed — that's exactly why `model.module.state_dict()` is saved instead of the wrapper's dict. If you ever see `module.`-prefixed keys, the checkpoint did not come from this pipeline.

## Configuration Reference

The distributed and precision surface of pretraining is fully CLI-driven via `get_default_pretraining_args`. The table below consolidates every flag this page discusses:

| Flag | Default | Role |
|---|---|---|
| `--n_gpu` | `1` | `world_size` — one spawned process per GPU |
| `--master_port` | `"12345"` | NCCL rendezvous port; vary to run concurrent local jobs |
| `--use_amp` | `False` | Enables autocast + scaler provisioning |
| `--amp_dtype` | `bfloat16` | Compute dtype; `float16` additionally engages `GradScaler` |
| `--grad_accum_steps` | `1` | Micro-batches per optimizer step (loss pre-division) |
| `--scale_lr_by_world_size` | `True` | Linear rule: `lr × world_size × grad_accum_steps` |
| `--grad_clip` | `1.0` | Norm clip, applied after `unscale_` under AMP |
| `--train_steps` | `100000` | Global (all-rank) step budget |
| `--save_step_wise_size` | `20000` | Global-step checkpoint interval (rank 0 writes) |
| `--save_epoch_wise_size` | `10` | Epoch checkpoint interval (rank 0 writes) |
| `--ema_update_every` | `10` | Micro-steps between EMA teacher updates |
| `--n_cpu` | `10` | DataLoader workers per rank (`persistent_workers` when > 0) |
| `--warmup_in_global_steps` | `False` | Express scheduler warmup in global instead of local steps |

Sources: [get_args.py](/spaGFM/stRoamer/utils/get_args.py#L29-L123)

## Where Fine-Tuning Diverges

Fine-tuning (`run_ft` / `train_ft`) reuses the AMP vocabulary but not the distributed one: it runs on a single `device` with no process group and no `DistributedSampler`. Its AMP defaults are flipped toward `bfloat16` (`--use-amp` is opt-in via `store_true`, `--amp-dtype` defaults to `bfloat16`), and the same dtype-conditional scaler rule applies — `GradScaler` is constructed `enabled=use_amp and amp_dtype == "float16"`. Patterns are pre-materialized to the device in bulk (`get_patterns(..., batch_size=8192)` with `non_blocking` copies) instead of streamed through a distributed loader, which is coherent given that fine-tuning datasets are single-tissue graphs rather than corpus-scale shard sets.

Sources: [run_train_ft.py](/spaGFM/stRoamer/training/run_train_ft.py#L36-L64), [run_train_ft.py](/spaGFM/stRoamer/training/run_train_ft.py#L80-L96), [CLI_run_train_ft.py](/spaGFM/stRoamer/training/CLI_run_train_ft.py#L134-L140)

## Summary

The pretraining system is a compact DDP reference implementation: spawn-per-rank NCCL workers with self-managed rendezvous, sampler-driven sharding with per-epoch reshuffling, dtype-aware AMP where `bfloat16` runs unscaled and `float16` gets the full unscale-clip-step protocol, linear LR scaling that keeps `effective batch = world_size × grad_accum × batch_size` hyperparameter-neutral, and a strict rank-0 side-effect discipline. Global-step accounting and collective stop voting make the training budget and termination invariant to hardware scale, while prefix-stripped checkpoints keep the DDP machinery invisible to everything downstream.

Sources: [run_train.py](/spaGFM/stRoamer/training/run_train.py#L56-L257), [train.py](/spaGFM/stRoamer/training/train.py#L19-L188)

## Next Steps

- Understand what the gradients optimize: [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective) and the EMA teacher whose update cadence lives in this loop: [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization)
- Take a pretrained checkpoint forward: [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial), head/pooling choices in [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies), and shard construction for training in [Data Splitting Strategies](17-data-splitting-strategies)
- Inspect training-time quality signals: the `subgraph_emb_std` metric logged per step is interpreted in [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics), and the produced checkpoints are catalogued in [Model Zoo and Pretrained Checkpoints](3-model-zoo-and-pretrained-checkpoints)