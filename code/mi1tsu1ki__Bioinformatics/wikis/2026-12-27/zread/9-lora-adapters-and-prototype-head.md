

This page documents the two mechanisms that convert the frozen scBridge-FM backbone into an adaptable, few-shot-friendly classifier: the `LoRALinear` adapter primitive and its injection topology (`apply_lora_to_backbone`), plus the `CosinePrototypicalHead` that replaces conventional softmax classification with learned class prototypes and a learnable cosine temperature. Both components live entirely in the model core and are re-parameterized at checkpoint load time, which makes them load-bearing for inference as well as training. We focus strictly on the adapter wrapping mechanics, injection targets, parameter freezing policy, head mathematics, and the downstream contracts (open-set novelty, checkpoint reconstruction) that other components consume. Attention internals, tokenization, tier sizing, and loss functions are covered by their dedicated pages.

Sources: [model.py](/src/scbridge_fm/model.py#L1-L66), [train.py](/src/scbridge_fm/train.py#L421-L441)

## Design Rationale: Parameter-Efficient Transfer

The Stage-2 fine-tuning engine, `finetune_cross_platform`, accepts three mutually exclusive strategies — `"full"`, `"lora"`, and `"linear"` — selected by the `finetune_mode` argument. The design goal is to transfer a self-supervised pretrained encoder onto cross-platform cell-type classification while (a) avoiding catastrophic forgetting of pretrained gene-program representations, (b) keeping optimizer state and VRAM small enough for consumer GPUs (the `large` tier targets an RTX 4060 8GB), and (c) preserving the exact pretrained function at adaptation step zero. LoRA achieves (a) and (c) structurally; the prototype head achieves (b) by making the classification surface a `(n_classes × d_model)` matrix instead of growing with hidden-layer width. The mode wiring in the trainer shows the deliberate coupling: adapter injection also re-enables gradients on the head, the domain discriminator, and the final RMSNorm, so "LoRA mode" is really "adapters + heads + final norm" as one trainable partition.

Sources: [train.py](/src/scbridge_fm/train.py#L426-L441), [train.py](/src/scbridge_fm/train.py#L480-L494), [configs.py](/src/scbridge_fm/configs.py#L51-L63)

## LoRALinear: The Adapter Primitive

`LoRALinear` wraps an existing `nn.Linear` in place rather than replacing its computation graph. On construction it freezes every base parameter (`requires_grad = False`), stores `scaling = alpha / max(rank, 1)`, and allocates two low-rank factors: `lora_a ∈ ℝ^{rank × in_features}` initialized with `kaiming_uniform_(a=√5)` (the same convention as `nn.Linear` default init), and `lora_b ∈ ℝ^{out_features × rank}` initialized to **zeros**. The forward pass computes `base(x) + (x @ Aᵀ @ Bᵀ) · scaling`, with a small `nn.Dropout(0.05)` applied only on the adapter branch input, and a `type_as(out)` cast so the additive delta follows mixed-precision autocast contexts. Zero-initialized `B` is the critical stability property: at injection time the adapter contributes exactly zero, so LoRA fine-tuning starts as a bit-exact continuation of the pretrained model rather than a perturbed one.

> [!TIP]
> The `alpha=2·rank` convention used by the trainer (see next section) makes `scaling = α/r` collapse to the constant `2.0`, so the effective adapter update magnitude is independent of rank — increasing `lora_rank` only increases adapter capacity, not the step size of the injected delta.

Sources: [model.py](/src/scbridge_fm/model.py#L46-L66)

## Injection Topology: Where Adapters Land

`apply_lora_to_backbone(model, rank=8, alpha=16.0)` implements a strict freeze-then-inject policy. It first sets `requires_grad = False` on **every** model parameter, then walks `model.blocks` and rebinds three attention projections per `TransformerBlock`: `q_gene`, `kv_gene`, and `proj` — all wrapped into fresh `LoRALinear` instances. Notably, the Stage-A program-side projections (`q_prog`, `kv_prog`) and the FFN (`SwiGLU`) are **not** wrapped. This asymmetry is architectural: Stage-B projections (`q_gene`, `kv_prog` inputs) process the full `(B, G+1, D)` gene-token stream, whereas program-side projections operate on only `M = 64` bottleneck tokens; adapting the gene-side path captures the highest-variance adaptation signal at half the adapter cost. After injection, the function selectively thaws the biological graph gate (`graph_gate`, one scalar per block), the classifier (prototype head), the domain discriminator, and `final_norm`, and returns the trainable parameter count for logging.

The following diagram shows the wrapping flow inside one block — prerequisite: recall from [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention) that each block contains a two-stage ISAB attention plus an FFN:

```mermaid
flowchart LR
    subgraph Block["TransformerBlock (× n_layers)"]
        A["q_prog (frozen)\lprogram-side, M=64 tokens"]:::frozen
        KV1["kv_gene → LoRALinear"]:::lora
        Q2["q_gene → LoRALinear"]:::lora
        KV2["kv_prog (frozen)\lprogram-side"]:::frozen
        P["proj → LoRALinear"]:::lora
        GG["graph_gate (thawed scalar)"]:::thawed
        FFN["SwiGLU (frozen)"]:::frozen
    end
    H["classifier (CosinePrototypicalHead)\l→ thawed"]:::thawed
    D["domain_disc → thawed"]:::thawed
    N["final_norm (RMSNorm) → thawed"]:::thawed
    F0["ALL other params frozen first"]:::frozen
    F0 --> Block
    Block --> H --> D --> N
    classDef frozen fill:#e8e8e8,stroke:#999
    classDef lora fill:#cce5ff,stroke:#36c
    classDef thawed fill:#d4edda,stroke:#2a7
```

Sources: [model.py](/src/scbridge_fm/model.py#L467-L488), [model.py](/src/scbridge_fm/model.py#L101-L121), [model.py](/src/scbridge_fm/model.py#L46-L66)

## Fine-Tuning Modes: Trainable Partition and Learning Rate Strategy

The trainer maps each `finetune_mode` to a different trainable partition *and* a different effective learning rate, compensating for the fact that adapters (with freshly-initialized `lora_a`) need to move faster than a fully-pretrained backbone would. The three modes and their exact wiring:

| Mode | Trainable components | LoRA hyperparameters | Effective LR | Intended use |
|---|---|---|---|---|
| `full` | Entire model | — | `lr` (default 4e-4) | Maximum-capacity transfer |
| `lora` | `q_gene`/`kv_gene`/`proj` adapters + `graph_gate` + classifier + `domain_disc` + `final_norm` | `rank=lora_rank`, `alpha=2·lora_rank` | `max(lr·2.5, 8e-4)` | Consumer-VRAM transfer |
| `linear` | Classifier + `domain_disc` only | — | `max(lr·4.0, 1.5e-3)` | Probe-only evaluation |

In every mode the optimizer is constructed over `[p for p in model.parameters() if p.requires_grad]` only, so frozen tensors never enter AdamW state, and gradient clipping (`clip_grad_norm_(trainable_params, 1.0)`) likewise sees only the trainable partition. Classification supervision is a class-balanced, label-smoothed (0.03) cross-entropy on the head's logits; the classification-loss and class-weighting details belong to [Rare Subtype Class Balancing](13-rare-subtype-class-balancing), and the alignment losses that share gradients through the same frozen-plus-adapter backbone are documented in [Domain Alignment Losses](12-domain-alignment-losses).

Sources: [train.py](/src/scbridge_fm/train.py#L480-L494), [train.py](/src/scbridge_fm/train.py#L533-L536), [train.py](/src/scbridge_fm/train.py#L588-L589), [train.py](/src/scbridge_fm/train.py#L626-L626)

## CosinePrototypicalHead: Mathematics

The head classifies by cosine similarity between the CLS cell embedding `z ∈ ℝ^D` and a learnable prototype matrix `P ∈ ℝ^{n_classes × D}` (Xavier-uniform initialized). Both `z` and each prototype row are L2-normalized, similarity is a single matmul `z_norm @ P_normᵀ`, and the resulting `cos_sim ∈ ℝ^{B × n_classes}` is scaled by a **learned** temperature: `s = exp(log_scale).clamp(min=2.0, max=64.0)`, where `log_scale` is initialized as `log(scale_init)` with `scale_init = 16.0` from `ScBridgeConfig`. The forward pass returns a tuple `(cos_sim · s, cos_sim)` — scaled logits for classification, and the raw cosine matrix as a first-class output. Clamping the temperature between 2 and 64 bounds the softmax sharpness: below 2 the distribution is too flat for confident few-shot decisions; above 64 it approaches hard argmax and destroys calibration of the confidence signal.

The interface symmetry with a plain linear head is deliberate. `set_classifier(n_classes, prototypical=True)` swaps between `CosinePrototypicalHead` and `nn.Linear(d_model, n_classes)`; `forward_classify` dispatches via `isinstance`, threading `cos_sim=None` through the linear branch so downstream consumers can uniformly handle both. Calling `forward_classify` on a model whose classifier was never initialized raises `RuntimeError` with an explicit instruction to call `set_classifier()` first.

```mermaid
flowchart TD
    Z["cell_emb z (B, D)\lfrom encode_tokens"] --> NZ["F.normalize(z, dim=-1)"]
    P["prototypes P (C, D)\lXavier-uniform, learnable"] --> NP["F.normalize(P, dim=-1)"]
    NZ --> M["cos_sim = z_norm @ P_normᵀ\l(B, C)"]
    NP --> M
    M --> S["logits = cos_sim · s\ls = exp(log_scale).clamp(2, 64)"]
    M --> R1["logits → CE loss / softmax probs"]
    M --> R2["cos_sim → open-set novelty\l1 − max_c cos_sim"]
    classDef head fill:#fff3cd,stroke:#a80
    class P,NP,M,S head
```

Sources: [model.py](/src/scbridge_fm/model.py#L296-L310), [model.py](/src/scbridge_fm/model.py#L15-L29), [model.py](/src/scbridge_fm/model.py#L370-L377), [model.py](/src/scbridge_fm/model.py#L435-L464)

## Prototype Head vs. Linear Head

| Property | `CosinePrototypicalHead` | `nn.Linear` fallback |
|---|---|---|
| Decision surface | Angle on the unit hypersphere | Affine hyperplane |
| Parameters | `C·D` prototypes + 1 scale | `C·D` weights + `C` biases |
| Temperature | Learned, clamped to [2, 64] | Implicit in weight magnitude |
| Open-set signal | Native (`cos_sim` returned) | None (pipeline falls back to `1 − max softmax`) |
| Scale invariance of norms | Classifier norm-normalized every forward | Weight growth can dominate embedding norm |

The few-shot relevance follows directly from the table: because prototypes are single vectors per class and the model body is frozen under LoRA/linear modes, adapting to a new class inventory touches only `C·D + 1` parameters, and the stratified label subsampling in the trainer (`_subsample_stratified`) can drive `label_fraction` arbitrarily low without destabilizing the backbone. The full few-shot benchmark protocol that measures this is covered in [Ablation and Scaling Studies](16-ablation-and-scaling-studies).

Sources: [model.py](/src/scbridge_fm/model.py#L296-L310), [train.py](/src/scbridge_fm/train.py#L408-L418), [train.py](/src/scbridge_fm/train.py#L498-L507)

## Downstream Contract 1: Open-Set Novelty

`ScBridgePipeline.annotate_h5ad` consumes the raw `cos_sim` matrix that `forward_classify` exposes: per cell, `novelty = 1.0 − max_c cos_sim`. This is the head's second output doing open-set work — a cell whose embedding is far from *every* prototype (in cosine terms) receives a high novelty score regardless of which class wins the argmax, whereas softmax confidence can remain misleadingly high for out-of-distribution cells on a linear head. The pipeline persists `scbridge_novelty` into the output `AnnData.obs` and returns mean novelty alongside mean confidence in its result payload; when the checkpoint was trained with a linear head (`cos_sim is None`), the code degrades gracefully to `novelty = 1.0 − max softmax probability`. The open-set discovery workflow built on top of this signal is documented in [Open-Set Cell Discovery](20-open-set-cell-discovery).

Sources: [pipeline.py](/src/scbridge_fm/pipeline.py#L127-L147), [pipeline.py](/src/scbridge_fm/pipeline.py#L163-L198)

## Downstream Contract 2: Checkpoint Reconstruction

LoRA re-parameterization changes parameter *names*, not just values: wrapping `blocks.0.attn.q_gene` renames its weight to `blocks.0.attn.q_gene.base.weight` and adds `lora_a`/`lora_b` siblings. Consequently, both checkpoint consumers must rebuild the LoRA structure **before** calling `load_state_dict(strict=False)`: the trainer's resume fast-path reads `ckpt["finetune_mode"]` and `ckpt["lora_rank"]` and re-invokes `apply_lora_to_backbone` accordingly, and the inference-side `load_checkpoint` does the same from the serialized metadata payload. Both also call `set_classifier` from persisted `use_prototypical` metadata before loading, ensuring the head's parameter shapes match the state dict.

> [!TIP]
> Skipping the pre-load `apply_lora_to_backbone` call fails **silently**: under `strict=False`, a LoRA checkpoint loaded into an unwrapped model drops every `*.lora_a`/`*.lora_b` key as "unexpected" and finds `*.base.weight` "missing" — the model runs, but with zero adapter deltas and degraded accuracy indistinguishable from a linear-probe model. Always reconstruct adapters from `finetune_mode`/`lora_rank` metadata before `load_state_dict`.

Sources: [train.py](/src/scbridge_fm/train.py#L450-L461), [pipeline.py](/src/scbridge_fm/pipeline.py#L31-L46), [train.py](/src/scbridge_fm/train.py#L470-L478)

## Component Interaction Summary

The full parameter lifecycle across the two training stages and inference:

| Stage | Component state | Mechanism |
|---|---|---|
| Stage-1 pretraining | Full model trainable, no head | `pretrain_foundation_model` optimizes all parameters |
| Stage-2 setup | Head created for split's class count | `set_classifier(len(class_names), prototypical=use_prototypical)` |
| Stage-2 LoRA | Backbone frozen, adapters + head trainable | `apply_lora_to_backbone` → `count_parameters` audit |
| Stage-2 linear | Only head + discriminator trainable | Manual per-module `requires_grad` toggles |
| Inference | Adapters rebuilt from metadata, then weights loaded | `load_checkpoint` ordering contract |

`count_parameters` provides the total/trainable audit pair returned alongside training metrics, making the trainable partition an inspectable, logged quantity rather than an implicit assumption.

Sources: [train.py](/src/scbridge_fm/train.py#L121-L141), [train.py](/src/scbridge_fm/train.py#L445-L478), [model.py](/src/scbridge_fm/model.py#L491-L495)

## Where to Go Next

The components documented here sit between the backbone and the training policy: upstream, see how the attention projections being wrapped actually work in [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention), and how tier selection changes every dimension these adapters inherit in [Model Tier Configuration](10-model-tier-configuration). Downstream, the LoRA/full/linear mode choices feed directly into the two-stage strategy of [Two-Stage Pretraining Strategy](11-two-stage-pretraining-strategy), the novel-cell signal flows into [Open-Set Cell Discovery](20-open-set-cell-discovery), and the benchmark evidence comparing these modes empirically is presented in [Ablation and Scaling Studies](16-ablation-and-scaling-studies).