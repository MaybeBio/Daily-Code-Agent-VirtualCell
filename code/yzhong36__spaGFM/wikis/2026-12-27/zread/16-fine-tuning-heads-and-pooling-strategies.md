

Fine-tuning in spaGFM converts a self-supervised dual-transformer backbone into a task-specific predictor by attaching a lightweight **pooling layer** and a **task head** on top of the pretrained subgraph encoder. This page explains how those components are built, how the three pooling strategies (`mean`, `attn`, `cls`) differ, how the backbone is selectively unfrozen, and how the training loop, losses, and checkpointing are orchestrated around them. It covers the fine-tuning model class, the head-specific training mechanics, and the attention-weight output path used at inference.

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L8-L16), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L281-L303)

## Where the Head Sits in the Architecture

The fine-tuning model `stRoamer_ft` subclasses the pretrained `stRoamer`, reusing its dual-encoder forward pass (see [Dual Transformer Encoder Pipeline](8-dual-transformer-encoder-pipeline)) while discarding the pretraining machinery (decoder, mask token, EMA teacher). Conceptually, each spatial node is represented by a *set* of random-walk pattern tokens; the fine-tuning additions — CLS token, pooling strategy, and decoder head — are the only new modules that turn this unordered token set into a single per-node prediction vector.

```mermaid
flowchart TB
    PX["graph.x<br/>(N × D features)"] --> FG["feature_gather"]
    PAT["patterns<br/>(M walks × N nodes × L)"] --> FG
    FG --> RWE["rw_encoder<br/>(always frozen)"]
    RWE --> RS["reshape + transpose<br/>N nodes × M pattern tokens × H"]
    RS --> CLS{"subgraph_cls_token?"}
    CLS -->|yes| CAT["prepend learnable CLS<br/>N × (M+1) × H"]
    CLS -->|no| SE
    CAT --> SE["subgraph_encoder<br/>(trainable or frozen)"]
    SE --> TOK["contextual pattern tokens"]
    TOK --> POOL{"subgraph_pooling"}
    POOL -->|cls| P0["take position 0"]
    POOL -->|mean| PM["uniform mean<br/>over pattern tokens"]
    POOL -->|attn| PA["Linear(H→1) → softmax<br/>→ weighted sum"]
    P0 --> HEAD["mlp_decoder"]
    PM --> HEAD
    PA --> HEAD
    HEAD --> OUT["per-node logits<br/>(N × output_dim)"]
    PA -. "attn_weights (N × M × 1)" .-> AUX["returned alongside logits"]
```

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L44-L71), [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L66-L98)

The class-level relationships mirror this data flow: everything fine-tuning-specific lives in `stRoamer_ft` and its tokenizer subclass, while training and inference entry points orchestrate instances of it.

```mermaid
classDiagram
    class stRoamer {
        +rw_encoder
        +subgraph_encoder
        +feature_gather()
    }
    class stRoamer_ft {
        +cls_token
        +pool_attn
        +mlp_decoder
        +subgraph_pooling
        +forward(graph, nodes)
    }
    class stRoamer_ft_tokenizer {
        +forward(graph, nodes) rw_feat
    }
    class run_ft {
        +loss_fn / eval_fn dispatch
        +best_model checkpointing
    }
    class train_ft {
        +class_weights()
        +_forward_logits()
    }
    class inference_ft {
        +returns attn_weights, logits
    }
    stRoamer <|-- stRoamer_ft
    stRoamer_ft <|-- stRoamer_ft_tokenizer
    run_ft --> stRoamer_ft : instantiates
    run_ft --> train_ft : per epoch
    train_ft --> stRoamer_ft : forward + loss
    inference_ft --> stRoamer_ft : eval mode
```

Sources: [stRoamer_ft_tokenizer.py](spaGFM/stRoamer/models/stRoamer_ft_tokenizer.py#L10-L18), [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L53-L59)

## Checkpoint Loading and Head Construction

`stRoamer_ft.__init__` loads a pretrained checkpoint with `torch.load(..., weights_only=True)`, splits it into `model_state` and `params`, then calls the `stRoamer` constructor with the **pretraining hyperparameters** so the backbone is rebuilt exactly as it was trained. The fine-tuning dictionary `ft_params` is kept separately on the instance, which allows the head configuration to evolve independently of the backbone architecture.

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L11-L18)

State-dict restoration uses asymmetric strictness: in `mode='train'` the call is `load_state_dict(model_params, strict=False)` because the newly created head modules (`cls_token`, `pool_attn`, `mlp_decoder`) have no counterparts in the pretrained checkpoint; at inference (`mode='inference'`) strictness is enforced so a mismatched checkpoint fails loudly rather than silently degrading predictions.

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L63-L64)

Two pretrained walk-geometry settings are inherited when not overridden — `n_total_rw` and `walk_length` fall back to `pretrain_params` values inside `run_ft`. This matters because the pattern tensor must match the walk count the checkpoint was trained with; explicit overrides in `ft_params` take precedence.

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L55-L56)

## Pooling Strategies: `mean`, `attn`, and `cls`

After the subgraph encoder contextualizes the per-node pattern tokens, exactly one vector per node must be distilled for the task head. spaGFM implements three pooling operators selected by `ft_params['subgraph_pooling']`, each trading simplicity against expressiveness and interpretability.

| Strategy | Mechanism | Extra parameters | Strengths | Weaknesses | Inference support |
|---|---|---|---|---|---|
| `mean` | Uniform average over pattern tokens | None | Simplest, permutation-invariant, robust default | Dilutes rare informative walks equally with noise | ❌ rejected by `inference_ft` |
| `attn` | `Linear(H → 1, bias=False)` scores → softmax over tokens → weighted sum | One projection matrix | Learnable, **returns per-walk contribution weights** for interpretability | Marginally more parameters; head attached to pretrained features | ✅ only supported path |
| `cls` | Learnable summary token; take its output position | One `[1, 1, H]` token | Standard transformer classification recipe; no averaging dilution | Requires trainable backbone *and* CLS token enabled | ❌ rejected by `inference_ft` |

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L85-L96), [inference_ft.py](spaGFM/stRoamer/inference/inference_ft.py#L51-L69)

When `subgraph_pooling` is absent from `ft_params`, a backward-compatible default applies: `'cls'` if the CLS token is enabled *and* the backbone is trainable, otherwise `'mean'`. This keeps older configuration files working while nudging frozen-backbone setups toward parameter-free pooling.

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L27-L32)

The attention pooling operator is compact by design — a single bias-free projection computes one logit per pattern token, softmax normalizes across the walk dimension (dim=1 of the `[N, M, 1]` tensor), and the weighted sum yields the node embedding. Crucially, the attention weights are returned *alongside* the logits from `forward`, making the model itself the source of downstream interpretability rather than a post-hoc explainer.

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L34-L35), [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L90-L94)

> [!TIP]
> Because `use_cls_token` additionally requires `not frozen_backbone`, configuring `subgraph_pooling='cls'` together with `--frozen-backbone` silently degrades to **mean pooling** over all tokens — the forward pass re-checks the CLS conditions at every call instead of trusting the config string.

## The Learnable CLS Token

When enabled, `cls_token` is a `nn.Parameter` of shape `[1, 1, hidden_dim]` initialized with `std=0.02` and prepended to each node's pattern-token sequence (`torch.cat` along dim=1) before the subgraph encoder runs. Its `requires_grad` is tied to `frozen_backbone`, so in a fully frozen configuration the token stays fixed. After encoding, the CLS position (index 0) *is* the pooled node representation, while all pooling modes that mix tokens (`mean`, `attn`) explicitly **exclude position 0** to avoid contaminating the average with the summary token.

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L20-L25), [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L74-L89)

## Decoder Head Design

The task head is controlled by the boolean `linear_decoder`. The default (`True`, or CLI `--nonlinear-decoder` *not* passed) maps pooled embeddings directly to the output dimension with a single `nn.Linear`. Setting `linear_decoder=False` inserts a hidden layer of the same width as the backbone with a ReLU in between, doubling head capacity at the cost of extra parameters to train.

| Head variant | Configuration | Architecture | Typical use |
|---|---|---|---|
| Linear | `linear_decoder=True` (default) | `Linear(H → output_dim)` | Small labeled sets; frozen backbone probing; the notebook default |
| Two-layer MLP | `linear_decoder=False` / `--nonlinear-decoder` | `Linear(H → H) → ReLU → Linear(H → output_dim)` | Larger labeled sets where non-linear decision boundaries help |

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L37-L44), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L123-L127)

The output dimension itself is configurable, but the CLI infers it automatically: for classification it counts unique non-negative integer labels in the graph attribute named by `--label-attr` (default `niche`); for regression it uses the last dimension of `y` (or 1 for scalar targets). Labels are cast to `long` for classification and `float` for regression before training begins.

Sources: [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L166-L183)

## Selective Backbone Training

Freezing is the most consequential fine-tuning decision, and spaGFM implements **two, not three, regimes**. In the default regime (`frozen_backbone=False`), the random-walk encoder is *always* frozen and kept in `eval()` mode; only the subgraph encoder plus the head receive gradients — a deliberate partial fine-tuning that preserves the low-level walk-token features learned during masked reconstruction (see [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective)). With `--frozen-backbone`, both encoders are frozen, reducing training to a head-only probe.

| Mode | CLI flag | `rw_encoder` | `subgraph_encoder` | CLS token | Optimizer sees |
|---|---|---|---|---|---|
| Partial fine-tune (default) | *(default)* | frozen + `eval()` | trainable + `train()` | trainable | subgraph encoder + head |
| Frozen backbone | `--frozen-backbone` | frozen + `eval()` | frozen + `eval()` | frozen | head only |

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L46-L61)

The optimizer reinforces this split: `run_ft` filters parameters with `[p for p in model.parameters() if p.requires_grad]` before constructing the Adam optimizer, so frozen modules contribute no states and consume no optimizer memory regardless of regime.

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L58-L59)

> [!TIP]
> The CLI encodes the backbone regime into the checkpoint output path (`<save_root>/frozen|unfrozen/<model_label>/walk_<L>/`), letting you sweep pretrained checkpoints × walk lengths × freezing regimes into a clean, self-describing directory tree for later benchmark comparison.

## Task Heads and Loss Configuration

`run_ft` dispatches loss and evaluation functions from `ft_params['task_type']`, and the chosen evaluator is stored back into `ft_params['task_eval_metric']` so the training loop and logging stay consistent. Classification uses cross-entropy with a macro-averaged multiclass F1; regression uses MSE with `MeanSquaredError`. The "best model" rule is direction-aware — higher F1 wins for classification, lower MSE wins for regression.

| `task_type` | Loss function | Eval metric (torchmetrics) | "Better" direction |
|---|---|---|---|
| `classification` | `F.cross_entropy` | `F1Score(multiclass, average='macro')` | higher is better |
| `regression` | `F.mse_loss` | `MeanSquaredError(num_outputs=output_dim)` | lower is better |

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L66-L78), [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L18-L23)

Metrics are epoch-aggregated: `eval_fn.reset()` runs before the epoch, `eval_fn.update(logits, labels)` accumulates per batch, and `compute().mean()` produces the epoch score. Batch indices for the forward pass come from the sampler/loader rather than a full-graph pass, so each node is scored independently using its own walk set.

Sources: [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L138-L186), [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L197-L222)

## Class-Balanced Node Sampling

When a validation graph is supplied, training switches to `WeightedRandomSampler`-driven loaders. `class_weights` computes **inverse-frequency** weights over nodes flagged by the graph's `is_assigned` attribute (defaulting to all nodes if absent) and assigns weight `0.0` to unassigned nodes — effectively excluding label-sparse regions from sampling. The sampler draws `num_samples = num_nodes` samples *with replacement* per epoch, so rare niches are seen proportionally more often despite imbalance.

Sources: [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L21-L43), [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L46-L59)

The same weighted loaders are used for validation, making the epoch metric reflect the reweighted distribution consistently on both splits. Without a validation graph (`--no-validation`), the loop falls back to a plain `torch.randperm` batching scheme over all nodes with no reweighting.

Sources: [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L169-L175), [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L172-L173)

One adapter detail keeps pooling transparent to the loss: `_forward_logits` unwraps the `(attn_weights, logits)` tuple when `subgraph_pooling == 'attn'`, and passes plain logits through otherwise — so the loss function never needs to know which pooling strategy is active.

Sources: [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L62-L67)

## Orchestration: From Patterns to `best_model.pt`

The full fine-tuning run precomputes random-walk patterns once per graph (`get_patterns(..., batch_size=8192)` — the sampling mechanics are covered in [Random Walk Pattern Sampling](13-random-walk-pattern-sampling)), moves them and the graphs to device, then enters the epoch loop. Mixed precision is optional (`use_amp` with `bfloat16` default; `float16` activates a `GradScaler` and requires CUDA).

```mermaid
flowchart LR
    A["train/val graphs"] --> B["get_patterns<br/>(walks, bs=8192)"]
    B --> C["run_ft"]
    K["pretrained ckpt"] --> D["stRoamer_ft<br/>head + freezing"]
    C --> D
    D --> E{"val graph?"}
    E -->|yes| F["weighted loaders<br/>train + val"]
    E -->|no| G["randperm batches"]
    F --> H["train_ft<br/>autocast + loss + step"]
    G --> H
    H --> I["epoch metric<br/>(F1 / MSE)"]
    I --> J{"improvement?"}
    J -->|yes| L["best_model.pt"]
    I --> M["periodic<br/>epoch_N.pt"]
```

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L80-L96), [train_ft.py](spaGFM/stRoamer/training/train_ft.py#L70-L75)

Checkpoints are self-describing bundles — `epoch`, `model_state`, `optimizer_state`, `params` (pretraining), and `ft_params` — written either every `save_epoch_wise_size` epochs or whenever the validation metric improves into `best_model.pt`. Because `ft_params` travels inside the checkpoint, inference can reconstruct the exact head configuration without external config files.

Sources: [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L26-L33), [run_train_ft.py](spaGFM/stRoamer/training/run_train_ft.py#L114-L125)

## A Worked Configuration

The fine-tuning tutorial instantiates the head explicitly, showing the canonical combination for spatial niche classification on CosMx lung data: attention pooling with a linear decoder on a partially trainable backbone, mixed precision enabled, and `output_dim` derived from the label mapping (9 niche classes).

| ft_params key | Tutorial value | Meaning |
|---|---|---|
| `subgraph_pooling` | `'attn'` | learned weighted pooling (inference-compatible) |
| `subgraph_cls_token` | `False` | no CLS token prepended |
| `linear_decoder` | `True` | single-Linear head |
| `frozen_backbone` | `False` | subgraph encoder trainable, rw encoder frozen |
| `task_type` | `'classification'` | CE loss + macro-F1 |
| `output_dim` | `len(label_mapping)` | 9 niche classes |
| `ft_batch_size` / `epochs` / `lr` | `250` / `5` / `0.001` | optimization budget |
| `use_amp` | `True` | bfloat16 autocast |

Sources: [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L316-L339)

The equivalent CLI invocation maps one-to-one onto these keys — `--subgraph-pooling attn` (the CLI default), `--nonlinear-decoder` *omitted* for the linear head, and `--frozen-backbone` *omitted* for partial fine-tuning.

Sources: [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L112-L127), [CLI_run_train_ft.py](spaGFM/stRoamer/training/CLI_run_train_ft.py#L242-L260)

## Attention Weights at Inference

For `attn` pooling, `inference_ft` returns both logits and the attention weights — the tutorial describes the latter as "the contribution score of each random walk to the node prediction," materialized as an `[num_nodes, num_walks, 1]` tensor. Any other pooling strategy raises a `ValueError` at inference time, so the attn path is the *only* inference-compatible head and doubles as spaGFM's built-in interpretability channel.

Sources: [inference_ft.py](spaGFM/stRoamer/inference/inference_ft.py#L50-L69), [02_ft_inference.ipynb](tutorials/02_ft_inference.ipynb#L344-L373)

A second, deeper interpretability route exists via `stRoamer_ft_tokenizer`, whose `forward` returns the raw pattern-token features *before* pooling; `inference_attention` then replays the subgraph encoder with native attention exposed to extract per-layer QK scores as an `[N, H, M]` array. This is useful when you need attention structure from the encoder itself rather than the pooling head's aggregation weights.

Sources: [stRoamer_ft_tokenizer.py](spaGFM/stRoamer/models/stRoamer_ft_tokenizer.py#L10-L18), [inference_ft_attention.py](spaGFM/stRoamer/inference/inference_ft_attention.py#L36-L43), [inference_ft_attention.py](spaGFM/stRoamer/inference/inference_ft_attention.py#L76-L115)

## Summary

The fine-tuning surface of spaGFM is deliberately narrow: one model class (`stRoamer_ft`), three pooling operators, two head shapes, and two freezing regimes compose into every supported configuration. The only parameter-bearing additions are the optional CLS token, the single attention projection, and the decoder — everything else is inherited frozen or selectively trainable state from the pretrained checkpoint. End-to-end usage, including how train/val/test graphs are prepared, is demonstrated in [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial); how those graphs are partitioned is detailed in [Data Splitting Strategies](17-data-splitting-strategies), and how fine-tuned heads compare against probing frozen embeddings appears in [Downstream Task Benchmarking](19-downstream-task-benchmarking).
