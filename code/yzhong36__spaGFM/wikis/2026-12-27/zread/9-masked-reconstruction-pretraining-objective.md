

This page explains how spaGFM learns representations without labels: the `stRoamer` model hides a subset of random-walk neighborhood patterns, then trains a decoder to recover a teacher's latent encoding of what was hidden. The objective lives almost entirely in `stRoamer.pretrain()`, with supporting masking utilities in `training_func.py` and step-level orchestration in `train.py`. We cover the two-view (teacher/student) pipeline, the masking and augmentation mechanics, the exact loss composition, and the design trade-offs — deferring EMA dynamics and regularization theory to [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization) and encoder internals to [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline).

![spaGFM model architecture](https://github.com/yzhong36/spaGFM/blob/main/fig/model.png?raw=true)

The codebase describes itself plainly: a *masked autoencoder approach with momentum contrast* for self-supervised graph representation learning, which is exactly the contract of the `pretrain(graph, nodes)` entry point that both the `pretrain` and `adaptation` modes route through.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L9-L15), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L137-L147), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L223-L230)

## Objective at a Glance

Each training step receives one batch of serialized cellular neighborhoods — a tensor `nodes` of shape `[H, N, K]` holding `H` random walks sampled over `N` nodes with `K` steps each (produced by the sampler described in [Random Walk Pattern Sampling](13-random-walk-pattern-sampling); the training loop reshapes it explicitly as `view(total_rw_count, -1, walk_length + 1)`). The objective then decomposes into four verifiable stages: **permutation-based pattern masking**, a frozen **teacher** that encodes the full clean input, a **student** that encodes only augmented visible patterns and reconstructs the missing ones via a decoder, and a **masked-position loss** computed only where patterns were hidden. The figure below traces the exact data flow implemented in `pretrain()`:

```mermaid
flowchart TB
    NODES["nodes [H, N, K]<br/>random-walk patterns"] --> SHUF["Random permutation<br/>shuffle_idx / unshuffle_idx"]
    SHUF --> SPLIT["V visible patterns<br/>H−V masked patterns"]

    subgraph TEACHER["Teacher branch — no_grad, EMA weights"]
        T1["online_rw_encoder<br/>all H patterns, clean input"] --> T2["online_subgraph_encoder<br/>targets [N, H, D], detached"]
    end

    subgraph STUDENT["Student branch — gradients flow"]
        A1["subgraph_augmentation<br/>feature + walk-index masking"] --> A2["rw_encoder<br/>V visible patterns only"]
        A2 --> A3["subgraph_encoder<br/>[N, V, D]"]
        A3 --> A4["Concat learnable mask_token<br/>unshuffle to original order"]
        A4 --> A5["subgraph_decoder<br/>+ linear_decoder head → pred [N, H, D]"]
    end

    SPLIT --> TEACHER
    SPLIT --> STUDENT
    T2 --> L["L_rec = MSE or L1<br/>on masked positions only"]
    A5 --> L
    A3 --> R["Variance hinge loss<br/>+ optional covariance term"]
    L --> SUM["Total loss returned to training loop"]
    R --> SUM
```

The function returns `(loss, subgraph_instance_emb)` — the scalar that the training loop backpropagates, and the visible-only mean-pooled node embedding that is also reused at inference time, making the pretraining objective directly aligned with the embedding contract consumed downstream.

Sources: [train.py](spaGFM/stRoamer/training/train.py#L58-L67), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L137-L196), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L180-L196)

## Teacher-Student Two-View Pipeline

The objective is fundamentally a **two-view** construction. The teacher view encodes *everything*, *cleanly*, under `torch.no_grad()` with the EMA-shadowed `online_rw_encoder` and `online_subgraph_encoder`; its output is explicitly `.detach()`-ed so it serves as a fixed regression target within the step. The student view sees *less*, *noisier* data: only the first `V = n_visible_rw` patterns of a random permutation, after augmentation has corrupted both gene-expression features and walk indices. The mask itself is a boolean over pattern indices built from the inverse permutation — `mask[shuffle_idx[visible_rw_count:]] = True` — which guarantees the split is uniform-random each step rather than positional.

| Property | Teacher (target generation) | Student (reconstruction path) |
|---|---|---|
| Encoders used | `online_rw_encoder`, `online_subgraph_encoder` | `rw_encoder`, `subgraph_encoder` |
| Parameter status | Frozen copies, `requires_grad=False`, EMA-updated | Trained via AdamW |
| Input patterns | All `H` walks | Only `V` visible walks (`V = H − masked`) |
| Input corruption | None — clean features and walk indices | Random feature masking + walk-index corruption |
| Gradient flow | `no_grad` + `.detach()` | Flows back through decoder, subgraph encoder, rw encoder |
| Output role | Regression target `online_target [N, H, D]` | Predictions `pred [N, H, D]` after decoder |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L148-L165), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L76-L81)

Because the teacher's targets are regenerated every step from weights that lag the student (EMA, refreshed on a cadence controlled by the training loop), the target is a *slowly drifting* version of the student's own representation rather than a static label. This is what prevents the degenerate solution where student and teacher collapse into copying each other — the mechanics of that stabilization are covered in [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization).

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L157-L161), [train.py](spaGFM/stRoamer/training/train.py#L92-L93)

## Pattern-Level Masking: From H Walks to V+M Tokens

spaGFM masks at the granularity of **whole random-walk patterns**, not individual tokens. The student's rw encoder processes only the visible subset (`nodes_aug[shuffle_idx[:visible_rw_count]]`), and the hidden patterns are represented in the decoder input by a single learnable `mask_token` parameter — initialized with `normal_(std=0.02)` — repeated `masked_rw_count` times. The concatenated sequence `[subgraph_emb, mask_tokens]` of shape `[N, H, D]` still carries the visible encodings in *shuffled* order, so the code immediately applies `unshuffle_idx` to restore original pattern ordering before decoding.

> [!TIP]
> This is a **SimMIM-style asymmetric design**: mask tokens exist only at the decoder input, never inside the encoder. The rw and subgraph encoders therefore never spend attention compute on placeholders — for a typical `n_total_rw` of several hundred walks with a high visible fraction, this is where the objective's compute savings actually materialize.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L148-L156), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L164-L174), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L73-L74)

The decoder is itself a `Transformer_Encoder` (the non-simple, pre-norm residual variant per [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline)), followed by a linear reconstruction head (`linear_decoder`) projecting back to hidden dimension. This yields predictions of shape `[N, H, D]` — one latent vector per *node position × walk* pair — so the reconstruction granularity is dense: every node position in the subgraph must recover the teacher's latent for every hidden walk.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L62-L71), [encoder.py](spaGFM/stRoamer/models/encoder.py#L37-L47), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L167-L173)

## Input Augmentation Before the Visible Pass

Before the student encodes anything, `subgraph_augmentation` stochastically corrupts the visible view with two independent utilities, each choosing its mode randomly per batch: `mask_feature` with ratio `mask_feature_ratio` (default 0.2) in a randomly picked `'col'` (gene) or `'row'` (cell) mode, and `mask_patterns` with ratio `mask_node_ratio` (default 0.2) in a randomly picked `'mask'` or `'random'` mode. Importantly, augmentation is applied to the *full* pattern tensor first, and only afterwards are the visible patterns selected — so the student's corruption statistics are identical regardless of which walks survive the split.

| Utility | Mode | Effect on the tensor | Selection |
|---|---|---|---|
| `mask_feature` (ratio 0.2) | `'col'` | Zeroes randomly chosen gene columns | Random per batch |
| `mask_feature` (ratio 0.2) | `'row'` | Zeroes randomly chosen cell rows | Random per batch |
| `mask_patterns` (ratio 0.2) | `'mask'` | Fills walk positions with `-1` sentinel | Random per batch |
| `mask_patterns` (ratio 0.2) | `'random'` | Replaces walk positions with the step-0 index of a random walk (identity corruption) | Random per batch |

Both utilities are inert at evaluation time (`training=False` returns inputs unchanged with an all-true mask), and both validate the ratio range up front, raising `ValueError` outside `[0, 1]`.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L108-L127), [training_func.py](spaGFM/stRoamer/utils/training_func.py#L5-L42), [training_func.py](spaGFM/stRoamer/utils/training_func.py#L45-L85), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L63-L64)

> [!TIP]
> Two sentinel details make the `-1` masking safe and semantically meaningful: `subgraph_augmentation` appends one **dummy zero-feature row** to the feature matrix (`cat([graph.x, zeros(1, D)])`), and `feature_gather` indexes features with plain `feat[nodes_flat]` — so PyTorch's negative indexing silently maps every `-1` walk position to that blank dummy cell. A masked walk step is therefore encoded as an intentionally blank observation, with no out-of-bounds risk and no separate padding embedding to learn.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L122-L123), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L129-L135), [training_func.py](spaGFM/stRoamer/utils/training_func.py#L71-L73)

## The Reconstruction Loss and Regularizers

The core loss is deliberately minimal: an element-wise **MSE** (`loss_fn="l2"`, the default) or **L1** computed *only* at masked positions — `loss_fn(pred[:, mask, :], online_target[:, mask, :])`. Because both tensors are indexed in original pattern order (the student's decoder input was unshuffled, the teacher never shuffled), the boolean mask aligns exactly, and visible positions contribute nothing to the reconstruction gradient.

| Loss term | Verified computation | Default configuration | Role |
|---|---|---|---|
| Reconstruction `L_rec` | `MSE`/`L1` on `pred[:, mask, :]` vs `online_target[:, mask, :]` | `loss_fn="l2"` | Masked latent regression |
| Variance `L_var` | `mean(relu(variance_target − std_dim))` over visible-pool embeddings | `variance_loss=True`, `variance_target=1.0` | Anti-collapse floor on per-dimension spread |
| Covariance `L_cov` | Off-diagonal covariance energy divided by `d`, scaled by `covariance_weight` | `covariance_loss=False`, `covariance_weight=0.0` | Optional decorrelation (off by default) |

The regularizers act on `subgraph_instance_emb = subgraph_emb.float().mean(dim=1)` — the mean-pooled visible token embedding of shape `[N, D]` — with an explicit fp32 upcast before the variance/covariance math to avoid half-precision instability. The total is summed into a single scalar and returned alongside this same pooled embedding.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L175-L196), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L65-L69)

The training loop closes the loop observability gap by logging the pooled embedding's per-dimension standard deviation to Weights & Biases each step (`step-wise subgraph_emb_std`) alongside the loss — a direct collapse monitor for the variance regularizer's target regime.

Sources: [train.py](spaGFM/stRoamer/training/train.py#L66-L70), [train.py](spaGFM/stRoamer/utils/../training/train.py#L95-L118)

## Design Rationale and Trade-offs

The objective's most consequential choice is that reconstruction happens in **latent space** — the student predicts the teacher's hidden-dimension embedding, not raw gene expression. This distinguishes spaGFM from input-space MAEs (which would need an output head matching the gene vocabulary) and aligns it with latent-target self-distillation families; the table summarizes the verified trade-offs of each design decision in the implementation.

| Design choice | Benefit | Cost / trade-off |
|---|---|---|
| Latent reconstruction target (teacher embedding, `[N, H, D]`) | No gene-vocabulary output head; target co-evolves with representation quality | Target is bounded by teacher quality; trivial-copy risk is offset only by EMA lag + augmentation gap |
| Pattern-level masking (whole walks hidden) | Forces the subgraph encoder to aggregate *across* walks to fill gaps; encoder processes only `V` of `H` tokens | Each hidden walk yields predictions at all `N` node positions — dense but redundant supervision |
| Mask tokens only at decoder input | Encoder attention never touches placeholders; memory scales with visible count | Decoder always runs at full sequence length `H` |
| Dual stochastic augmentation (`col`/`row` × `mask`/`random`) | Student must be invariant to gene dropout, cell dropout, and neighbor corruption simultaneously | Two extra random draws per batch; loss attribution across corruption sources is harder |
| Variance hinge on pooled embeddings | Cheap, verifiable collapse guard with a hard floor (`variance_target=1.0`) | Active by default — affects total loss magnitude comparisons across runs |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L157-L177), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L108-L127), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L65-L66)

## Integration With the Training Loop

`train.py` treats the objective as a black box returning `(loss, embedding)` and adds the engineering scaffolding around it: losses are scaled by `grad_accum_steps` before backward, gradients are clipped at `grad_clip=1.0`, and the whole forward runs under `autocast` when AMP is enabled (bf16 default). One cadence detail belongs to the objective's *dynamics* rather than its definition: `core_model.ema_update(alpha=ema_alpha)` fires every `ema_update_every` steps (default 10, `alpha=0.99`), performed in fp32 to protect small `(1−alpha)` updates — the full EMA mechanism is dissected in [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization), and the distributed/AMP wrapping in [Distributed Pretraining and Mixed Precision](15-distributed-pretraining-and-mixed-precision).

Sources: [train.py](spaGFM/stRoamer/training/train.py#L19-L31), [train.py](spaGFM/stRoamer/training/train.py#L66-L93), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L89-L106), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L91-L98)

The same objective is reused verbatim for **adaptation** on new tissues: `stRoamer.forward` routes both `'pretrain'` and `'adaptation'` modes to `pretrain()`, and `train.py` validates exactly those two modes, with `run_train.py` loading a pretrained checkpoint's weights and architecture params before continuing the same masked reconstruction game on new data. Supervised fine-tuning with task heads abandons this objective entirely and is documented in [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies).

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L223-L230), [train.py](spaGFM/stRoamer/training/train.py#L20-L21), [run_train.py](spaGFM/stRoamer/training/run_train.py#L71-L86), [run_train.py](spaGFM/stRoamer/training/run_train.py#L133-L140)

## Where to Go Next

The natural reading order from here: [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization) for how the teacher stays a meaningful target and why the variance floor exists; [Random Walk Pattern Sampling](13-random-walk-pattern-sampling) for where the `[H, N, K]` pattern tensor originates; and [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial) to see how the pooled embedding returned by this objective becomes the downstream artifact.