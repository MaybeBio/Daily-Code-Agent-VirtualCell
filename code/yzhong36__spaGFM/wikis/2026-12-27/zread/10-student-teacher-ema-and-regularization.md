

This page explains how spaGFM stabilizes its masked-reconstruction pretraining objective through a **frozen exponential-moving-average (EMA) teacher** and a **three-layer regularization stack** operating on inputs, embedding space, and parameter space. The teacher provides detached reconstruction targets that shift slowly with the student, while variance/covariance terms and structured AdamW decay groups guard against representation collapse. All mechanics described here live in the pretraining/adaptation path of `stRoamer` and its training loop.

## The Dual-Network Topology: Student, Teacher, and Decoder

The `stRoamer` module instantiates two copies of the encoder stack. The **student** pathway — `rw_encoder`, `subgraph_encoder`, plus the `subgraph_decoder`, `linear_decoder`, and a learnable `mask_token` — is the only gradient-trained part of the model. Immediately after construction, the two encoders are deep-copied into `online_rw_encoder` and `online_subgraph_encoder`, and every parameter in these copies is set to `requires_grad = False`. The copies never receive gradients; they are updated exclusively by the EMA rule described in the next section. Note the naming convention: the modules prefixed `online_` are the **frozen teacher** networks, while the unprefixed encoders are the gradient-updated student — an inversion of BYOL terminology that matters when reading the code.

> [!TIP]
> The `online_*` modules are the frozen EMA **teacher/target** networks, not the learning network. When tracing checkpoints or optimizer groups, remember that `requires_grad=False` is what distinguishes them — the names do not.

| Component | Initialization | Gradients | Consumes | Role |
|---|---|---|---|---|
| `rw_encoder` / `subgraph_encoder` | `Transformer_Encoder(params)` | ✅ trainable | Augmented features, visible walks | Student representation path |
| `online_rw_encoder` / `online_subgraph_encoder` | `copy.deepcopy(...)` of student | ❌ frozen | Clean features, full walk set | Teacher target generation |
| `subgraph_decoder` + `linear_decoder` | `Transformer_Encoder` + `nn.Linear` | ✅ trainable | Encoded visible walks + `mask_token`s | Reconstructs teacher targets |
| `mask_token` | `nn.Parameter`, N(0, 0.02) | ✅ trainable | — | Placeholder at masked walk slots |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L58-L81), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L83-L87)

```mermaid
flowchart TB
    subgraph IN["Inputs"]
        G["graph.x — clean features"]
        N["nodes — full walk set (P patterns)"]
    end

    subgraph TEACHER["Teacher path — frozen, EMA-synced, no_grad"]
        TRW["online_rw_encoder"] --> TSE["online_subgraph_encoder"]
    end

    subgraph STUDENT["Student path — gradient-trained"]
        AUG["subgraph_augmentation<br/>feature masking + pattern masking"]
        SRW["rw_encoder<br/>(visible walks only)"] --> SSE["subgraph_encoder"]
        SSE --> DEC["subgraph_decoder + linear_decoder"]
    end

    G --> TRW
    N --> TRW
    G --> AUG
    N --> AUG
    AUG --> SRW

    TSE -- "detached targets at masked positions" --> L["MSE / L1 reconstruction loss<br/>+ variance & covariance terms"]
    DEC --> L
    SSE -- "per-node instance embeddings" --> REG["variance hinge + covariance penalty"]
    REG --> L

    OPT["AdamW step"] -. "backprop (student only)" .-> STUDENT
    OPT -. "ema_update(alpha), every N steps" .-> TEACHER
```

## The Exponential Moving Average Update

The EMA rule in `ema_update` is a parameter-space interpolation executed under `torch.no_grad()`: each teacher tensor is replaced by `α·θ_teacher + (1−α)·θ_student`. The implementation performs the multiply-accumulate in **fp32 regardless of the ambient training dtype**, then casts back to the online parameter's dtype — an explicit guard against precision loss, since with the default `α = 0.99` the increment `(1−α)·θ_student` is small enough to fall below bf16/fp16 resolution. The update walks both encoder pairs in lockstep, so the teacher's random-walk encoder and subgraph encoder always correspond to the same historical student snapshot.

The training loop invokes this method on a cadence, not every step: `if i % ema_update_every == 0: core_model.ema_update(alpha=ema_alpha)`. Two defaults from the argument parser define this rhythm — `ema_update_every = 10` and `ema_alpha = 0.99` — meaning the teacher chases the student with an effective time constant of roughly 100 update events. Because DDP wraps the model, the loop first unwraps it via `core_model = model.module if hasattr(model, "module") else model`, guaranteeing the in-place `.data.copy_` mutations land on the underlying module rather than a replica wrapper. The EMA check sits *outside* the gradient-accumulation branch, so with `grad_accum_steps > 1` an EMA event can read student weights that have not just stepped — the two cadences are independent by construction.

> [!TIP]
> The EMA arithmetic runs `mul_(alpha).add_(..., alpha=1-alpha)` in fp32 before casting back. If you port this loop to another dtype or lower `ema_alpha` toward 1.0, preserve that upcast — at α=0.99 in bf16 (8-bit mantissa), the 1% increment is routinely rounded away, silently freezing the teacher.

```mermaid
sequenceDiagram
    participant L as train() loop
    participant M as stRoamer (core_model)
    participant O as AdamW
    L->>M: forward(graph, nodes) under autocast → loss, subgraph_emb
    L->>M: scaled_loss.backward()
    L->>O: optimizer.step() — per grad_accum_steps
    alt batch index i % ema_update_every == 0
        L->>M: ema_update(alpha=ema_alpha)
        Note over M: θ_teacher ← 0.99·θ_teacher + 0.01·θ_student (fp32)
    end
```

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L89-L106), [train.py](spaGFM/stRoamer/training/train.py#L43-L93), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L97-L98)

## Asymmetric Views: Clean Targets from Augmented Inputs

The regularization begins before either encoder runs. Inside `pretrain`, the teacher encodes the **unmodified** graph: clean `graph.x` gathered along the complete walk set, producing a detached target tensor `online_target` of shape `[num_nodes, num_patterns, d]`. The student, in contrast, passes through `subgraph_augmentation`, which randomly selects a feature-masking mode (`'col'` or `'row'`) and a pattern-masking mode (`'mask'` or `'random'`), then applies `mask_feature` at `mask_feature_ratio` (default 0.2) and `mask_patterns` at `mask_node_ratio` (default 0.2). Feature masking zero-fills entire gene columns or entire spot rows; pattern masking either replaces node indices with −1 or substitutes random node indices drawn from the batch.

The student additionally sees only the *visible* subset of walks — the walk patterns are shuffled with a random permutation, the first `n_visible_rw` go to the encoder, and learnable `mask_token`s occupy the remaining slots before decoding, after which `unshuffle_idx` restores positional alignment with the teacher. The reconstruction loss is an MSE (or L1, via `loss_fn`) computed **only at masked walk positions**: `pred[:, mask, :]` against `online_target[:, mask, :]`. This three-way asymmetry — clean vs. augmented inputs, full vs. partial walk visibility, frozen vs. trained weights — is the structural anti-collapse anchor: the student cannot trivially copy the target, because it never observes the information it must reconstruct.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L108-L127), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L148-L177), [training_func.py](spaGFM/stRoamer/utils/training_func.py#L5-L42), [training_func.py](spaGFM/stRoamer/utils/training_func.py#L45-L85), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L63-L64)

## Embedding-Space Regularization: Variance and Covariance Terms

Beyond the reconstruction objective, spaGFM appends VicReg-style penalties computed on the **student's** per-node instance embeddings — `subgraph_emb.float().mean(dim=1)`, i.e., the hidden states averaged over visible-walk positions, upcast to fp32 first to keep the statistics numerically stable under AMP. The **variance term** computes the per-dimension standard deviation across the batch of node embeddings (with a `1e-4` epsilon floor) and applies a one-sided hinge `relu(variance_target − std)`, added to the loss with implicit weight 1. Any dimension whose spread drops below `variance_target` (default 1.0) incurs a penalty, directly opposing dimensional collapse. The **covariance term** is opt-in (`covariance_loss`, default `False`): it centers the embeddings, forms the covariance matrix `(X̄ᵀX̄)/(n−1)`, zeroes the diagonal, and adds the sum of squared off-diagonal entries divided by `d`, scaled by `covariance_weight`. Where the variance hinge fights per-dimension shrinkage, the covariance penalty decorrelates dimensions — but by default only the variance mechanism is active.

Both terms are diagnostics-friendly by design: the training loop detaches the student embeddings and logs their per-dimension standard deviation (`step-wise subgraph_emb_std`) to W&B after an `all_reduce(AVG)` across ranks, so a collapsing run shows up as a falling std trace long before the loss curve explains it.

| Regularization mechanism | Level | Default | Governing hyperparameters | Guard against |
|---|---|---|---|---|
| Clean teacher targets (detached) | Objective structure | Always on | — | Trivial target copying |
| Feature + pattern augmentation (student only) | Input space | Always on | `mask_feature_ratio=0.2`, `mask_node_ratio=0.2` | View-invariant overfitting |
| Variance hinge on instance embeddings | Embedding space | ✅ on | `variance_target=1.0` | Dimensional collapse |
| Off-diagonal covariance penalty | Embedding space | ❌ off | `covariance_weight` (0.0 when off) | Feature redundancy |
| AdamW selective weight decay | Parameter space | On | `weight_decay=0.05` | Weight norm blow-up |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L175-L194), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L65-L69), [train.py](spaGFM/stRoamer/training/train.py#L95-L118)

## Weight-Space Regularization: AdamW Decay Grouping

Parameter-space regularization comes from a structured AdamW setup. `get_adamw_param_groups` partitions all `requires_grad` parameters into two groups: decayed (default `weight_decay=0.05`) and exempt (`weight_decay=0.0`). Exemptions cover biases, every norm layer type present in the codebase (LayerNorm, the BatchNorm variants, GroupNorm, InstanceNorm1d/2d/3d), `nn.Embedding` weights, any parameter with `ndim ≤ 1`, and — notably — the `mask_token` itself, matched by name suffix. Because the exemption filter skips parameters with `requires_grad=False`, the frozen teacher modules are excluded from both the optimizer and decay automatically; setting `adamw_decay_all_params=True` overrides the split with a single decayed group over all trainable parameters. The optimizer additionally uses a tight second momentum (`opt_beta2=0.995` by default) and applies global-norm gradient clipping at `grad_clip=1.0` inside the accumulation branch — a standard stabilization trio for transformer pretraining.

Checkpoints persist the entire `model.module.state_dict()`, which includes both student and frozen teacher tensors; in `adaptation` mode a pretrained checkpoint is restored with `load_state_dict`, so the teacher's EMA history survives the pretraining → adaptation transition rather than being re-seeded from the freshly loaded student. At inference time the teacher is inert: the `inference` path invokes only `rw_encoder` and `subgraph_encoder`, meaning the deployed embeddings come exclusively from the student, and the teacher's sole function is target generation during pretraining/adaptation.

Sources: [helper.py](spaGFM/stRoamer/utils/helper.py#L21-L56), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L91-L98), [run_train.py](spaGFM/stRoamer/training/run_train.py#L156-L183), [run_train.py](spaGFM/stRoamer/training/run_train.py#L242-L247), [run_train.py](spaGFM/stRoamer/training/run_train.py#L133-L135), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L198-L221)

## Hyperparameter Reference

The following defaults, all defined in the pretraining argument parser, fully determine the behavior documented above. Together they configure the teacher's inertia, the collapse guardrails, and the weight-decay split.

| Parameter | Default | Effect |
|---|---|---|
| `ema_alpha` | `0.99` | Teacher retention per EMA event; higher = slower teacher |
| `ema_update_every` | `10` | EMA fires every 10th mini-batch (independent of grad-accum steps) |
| `variance_loss` | `True` | Enables the std hinge on instance embeddings |
| `variance_target` | `1.0` | Minimum per-dimension std before penalty activates |
| `covariance_loss` | `False` | Enables off-diagonal decorrelation penalty |
| `covariance_weight` | `0.0` | Scale of the covariance term when enabled |
| `loss_fn` | `"l2"` | Reconstruction metric: MSE (`l2`) or L1 (`l1`) |
| `mask_feature_ratio` | `0.2` | Fraction of features/columns zeroed in student view |
| `mask_node_ratio` | `0.2` | Fraction of walk positions masked/randomized in student view |
| `weight_decay` | `0.05` | AdamW decay on eligible (ndim ≥ 2, non-norm, non-token) params |
| `adamw_decay_all_params` | `False` | When `True`, decay every trainable parameter uniformly |
| `opt_beta2` | `0.995` | AdamW second moment — long-horizon gradient averaging |
| `grad_clip` | `1.0` | Global-norm clipping before each optimizer step |

Sources: [get_args.py](spaGFM/stRoamer/utils/get_args.py#L63-L98), [train.py](spaGFM/stRoamer/training/train.py#L24-L31), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L83-L87)

## Where This Fits and What to Read Next

The student-teacher construction and the regularization stack form the stabilizing half of spaGFM's pretraining objective; the generative half — how walks are serialized, masked, and decoded — is covered by [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization) and [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective), while the encoder internals referenced throughout this page are detailed in [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline). The fp32 upcasts in both `ema_update` and the variance statistics interact directly with mixed-precision training, whose full treatment — autocast, GradScaler, and DDP synchronization — belongs to [Distributed Pretraining and Mixed Precision](15-distributed-pretraining-and-mixed-precision). To move on from model design into how training inputs are produced, continue with the Data Pipeline section starting at [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion).
