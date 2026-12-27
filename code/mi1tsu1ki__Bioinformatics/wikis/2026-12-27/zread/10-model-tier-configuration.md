

scBridge-FM ships one architecture — the BioGraph-ISAB gene-token transformer — in three pre-packaged capacity profiles called **model tiers**: `light`, `base`, and `large`. Each tier bundles everything a developer needs to run the same science on very different hardware: gene vocabulary width, transformer depth/width, memory-saving switches, and training batch geometry. This page explains how tiers are declared, how they bridge into the runtime model config, how hardware detection picks a default, and how the checkpoint naming scheme ties it all together from training to the web workbench.

Sources: [configs.py](src/scbridge_fm/configs.py#L1-L21), [run_experiments.py](scripts/run_experiments.py#L1-L11)

## The Tier Registry: `ModelTierConfig`

The single source of truth is the frozen dataclass `ModelTierConfig` and the module-level registry `MODEL_TIERS` in `configs.py`. Freezing the dataclass guarantees that a tier's dimensions cannot drift mid-run, and the registry maps three string keys to fully-specified profiles:

| Field | `light` | `base` | `large` | Meaning |
|---|---|---|---|---|
| `n_genes` | 512 | 1024 | 2048 | High-variance gene vocabulary size (input token count) |
| `d_model` | 128 | 256 | 384 | Embedding width per gene token |
| `n_layers` | 4 | 6 | 8 | BioGraph-ISAB transformer blocks |
| `n_heads` | 4 | 8 | 8 | Attention heads (`d_model % n_heads == 0`) |
| `ffn_mult` | 2.5 | 2.5 | 2.5 | SwiGLU hidden-size multiplier |
| `dropout` | 0.1 | 0.1 | 0.1 | Attention/FFN dropout |
| `use_grad_checkpoint` | `False` | `True` | `True` | Activation checkpointing during training |
| `batch_size` | 64 | 64 | 32 | Base micro-batch |
| `grad_accum` | 1 | 1 | 2 | Gradient accumulation steps (effective batch 64) |
| Params (trained) | ~1.22M | ~6.83M | ~20.07M | From the release weight manifest |

The inline descriptions encode the intended deployment target: `light` for "macOS 8GB / Intel / pure-CPU second-level inference", `base` for "Apple Silicon 16GB+ MPS and mainstream GPUs", and `large` as the flagship stress profile for "RTX 4060 8GB BF16 + 32GB RAM". Note that all three tiers keep the identical FFN multiplier (2.5, rounded up to the next multiple of 64 in the block constructor) and dropout — capacity scaling happens only through `n_genes`, `d_model`, `n_layers`, and batch geometry.

Sources: [configs.py](src/scbridge_fm/configs.py#L9-L64), [model.py](src/scbridge_fm/model.py#L186-L188), [download_weights.py](scripts/download_weights.py#L21-L42)

## Two-Layer Design: Tier Config vs. Runtime Config

A key architectural decision is the separation between the **tier layer** (what you ship) and the **runtime layer** (what the `nn.Module` consumes). `ScBridgeConfig` in `model.py` is the actual constructor argument for `ScBridgeFM`, and it carries fields a tier deliberately does *not* pin down:

```mermaid
flowchart LR
    subgraph TierLayer["Tier Layer — configs.py"]
        MT["MODEL_TIERS<br/>light / base / large<br/>ModelTierConfig (frozen)"]
    end
    subgraph Bridge["Bridge — run_experiments.py"]
        MK["_make_cfg(tier_name,<br/>use_rank, use_graph)"]
    end
    subgraph Runtime["Runtime Layer — model.py"]
        SC["ScBridgeConfig<br/>+ n_programs=64<br/>+ use_rank_encoding<br/>+ use_graph_bias<br/>+ n_classes / n_batches<br/>+ cosine_scale_init"]
    end
    MODEL["ScBridgeFM(nn.Module)"]
    MT -->|"n_genes, d_model,<br/>n_layers, n_heads, ffn_mult,<br/>dropout, use_grad_checkpoint"| MK
    MK -->|"copies 7 fields,<br/>injects ablation flags"| SC
    SC --> MODEL
```

The bridge function `_make_cfg` copies the seven dimensional/regularization fields from a tier and injects the ablation flags `use_rank_encoding` and `use_graph_bias`. This is what makes the ablation study possible without touching tier definitions: the same `base` tier can be instantiated with rank encoding or graph bias toggled off, keeping dimensional capacity constant while isolating a single architectural component's contribution. The read-side is also self-describing: `ScBridgeFM` stores `self.cfg`, and checkpoints serialize `cfg.to_dict()`, so any loaded model knows its own tier dimensions.

Sources: [model.py](src/scbridge_fm/model.py#L15-L32), [run_experiments.py](scripts/run_experiments.py#L104-L116), [model.py](src/scbridge_fm/model.py#L313-L322)

> [!TIP]
> `_make_cfg` defaults both `use_rank` and `use_graph` to `True`, meaning every stock tier config is the *full* architecture. If you are reproducing ablation rows, do not modify `MODEL_TIERS` — pass flags through `_make_cfg` instead, so tier identity and checkpoint naming remain stable.

## Hardware-Aware Tier Recommendation

The tier system is adaptive rather than prescriptive. `detect_hardware()` probes OS, architecture, system RAM, CUDA/MPS availability, and VRAM, then returns a `HardwareProfile` carrying `recommended_tier` and `recommended_batch_size`. The decision ladder is:

| Detected Device | Condition | Recommended Tier | Batch Size | BF16 AMP |
|---|---|---|---|---|
| CUDA | VRAM ≥ 7.5 GB | `base` | 48 | Yes |
| CUDA | VRAM ≥ 5.5 GB | `base` | 32 | Yes |
| CUDA | VRAM < 5.5 GB | `light` | 24 | Yes |
| Apple MPS | Unified RAM ≥ 16 GB | `base` | 32 | No (autocast disabled) |
| Apple MPS | Unified RAM < 16 GB | `light` | 16 | No |
| CPU | always | `light` | 16 | No |

Two details matter for correctness. First, `large` is never auto-recommended — CUDA environments default to `base` ("Pareto-optimal") with `large` available via manual override. Second, the profile also recommends an Ollama model by system RAM (`qwen2.5:32b` ≥ 28 GB, `14b` ≥ 15 GB, `7b` otherwise, `None` on constrained machines), coupling model-tier selection with the LLM-synergy stack. The `amp_context` helper enforces that autocast is never invoked on MPS/CPU, which is why the recommendation table gates BF16 strictly on CUDA.

```mermaid
flowchart TD
    START["detect_hardware()"] --> DEV{"Device?"}
    DEV -->|"CUDA"| VRAM{"VRAM"}
    VRAM -->|"≥ 7.5 GB"| B48["tier=base, bs=48"]
    VRAM -->|"≥ 5.5 GB"| B32["tier=base, bs=32"]
    VRAM -->|"< 5.5 GB"| L24["tier=light, bs=24"]
    DEV -->|"MPS"| RAM_M{"Unified RAM"}
    RAM_M -->|"≥ 16 GB"| B32M["tier=base, bs=32"]
    RAM_M -->|"< 16 GB"| L16M["tier=light, bs=16"]
    DEV -->|"CPU"| L16C["tier=light, bs=16"]
    B48 & B32 & L24 & B32M & L16M & L16C --> HP["HardwareProfile<br/>recommended_tier +<br/>recommended_batch_size"]
```

Sources: [hardware.py](src/scbridge_fm/hardware.py#L16-L31), [hardware.py](src/scbridge_fm/hardware.py#L70-L145), [hardware.py](src/scbridge_fm/hardware.py#L148-L154)

## Tier Resolution at Inference Time

`ScBridgePipeline` turns a tier name into a loaded model through a small, deterministic resolution protocol built on a **checkpoint naming convention**: `scbridge_{dataset}_{tier}.pt`. The flow:

1. `get_model(dataset, tier)` — if `tier` is given, it first tries the exact file `scbridge_{dataset}_{tier}.pt`; if that file is missing, it silently falls back to the automatic selection below. Model instances are cached in `self._models` under the composite key `"{dataset}:{tier or 'auto'}"`, so alternating tiers in one session (e.g., the workbench UI) never reloads weights.
2. `select_default_checkpoint(dataset)` — when no explicit tier is supplied, it walks a priority ladder derived from `hw.recommended_tier`: machines recommending `large` try `[base, large, light]`; `base` machines try `[base, light]`; everything else tries `[light, base]`. This means a base-capable machine picks the highest-quality checkpoint it can actually run, while an 8GB Mac never attempts a 20M-parameter artifact.
3. Pretrain checkpoints (`pretrain_panorgan_*.pt`) are excluded from candidate discovery by name filtering, so the pipeline only ever serves fine-tuned, classifier-equipped weights.

Because `load_checkpoint` reconstructs `ScBridgeConfig(**payload["cfg"])` from the serialized dictionary rather than from any global default, the vocabulary width and depth always match the weights being loaded — a `large` checkpoint can never be force-fed into a `light`-shaped module. LoRA fine-tunes are handled here too, via `apply_lora_to_backbone` re-injection based on the checkpoint's `finetune_mode` and `lora_rank` metadata.

```mermaid
sequenceDiagram
    participant C as CLI / API caller
    participant P as ScBridgePipeline
    participant FS as checkpoints dir
    C->>P: get_model(dataset="hpancreas", tier="large")
    P->>FS: scbridge_hpancreas_large.pt exists?
    alt exact tier file found
        FS-->>P: yes → load, rebuild ScBridgeConfig from payload["cfg"]
    else missing
        P->>P: select_default_checkpoint() ladder<br/>[base, large, light] / [base, light] / [light, base]
        P->>FS: first match wins
    end
    P->>P: cache under "hpancreas:large"
    P-->>C: (ScBridgeFM, metadata)
```

Sources: [pipeline.py](src/scbridge_fm/pipeline.py#L31-L46), [pipeline.py](src/scbridge_fm/pipeline.py#L58-L101), [cli.py](src/scbridge_fm/cli.py#L28-L34)

> [!TIP]
> The inference micro-batch is taken from `hw.recommended_batch_size`, *not* from the tier's training `batch_size` field. So even if you load the `large` checkpoint on a small GPU, annotation loops stay within the device-proven batch size — tier config governs training memory, hardware profile governs inference memory.

## Tier-Specific Training Behavior

Tiers control more than shapes — `run_experiments.py` reads `batch_size` and `grad_accum` directly from `MODEL_TIERS` at each pretraining call site, and pairs each tier with its own epoch budget, learning rate, and corpus subsampling:

| Aspect | `light` | `base` | `large` |
|---|---|---|---|
| Pretrain checkpoint | `pretrain_panorgan_light.pt` | `pretrain_panorgan_base.pt` | `pretrain_panorgan_large.pt` |
| Vocabulary source | `select_hvg_vocab(..., n_genes=512)` | `..., n_genes=1024` | `..., n_genes=2048` |
| Pretrain epochs / LR | 8 / 1.2e-3 | 6 / 1e-3 | 4 / 8e-4 |
| Corpus cells per file | default cap | 6000 | 1400 (memory guard) |
| Co-expression prior | top-k 24 | top-k 32 | top-k 32, max 7000 cells |
| Grad checkpointing | off | on | on |
| Effective batch | 64×1 | 64×1 | 32×2 = 64 |

The pattern is consistent: smaller tiers train longer with a higher learning rate on more cells per file; the flagship tier trades epochs for width and uses gradient accumulation to preserve the effective batch of 64 while halving activation memory. Gradient checkpointing itself is honored inside `encode_tokens` — each `TransformerBlock` is wrapped in `torch.utils.checkpoint` with `use_reentrant=False` only when `cfg.use_grad_checkpoint` is set, the model is training, and the layer is not the one producing CLS attention for attribution. Fine-tuned artifacts then land as `scbridge_hpancreas_base.pt` (and analogues), which is precisely the filename pattern the inference-side resolver expects.

Sources: [run_experiments.py](scripts/run_experiments.py#L156-L168), [run_experiments.py](scripts/run_experiments.py#L267-L329), [run_experiments.py](scripts/run_experiments.py#L202-L203), [model.py](src/scbridge_fm/model.py#L400-L415), [run_experiments.py](scripts/run_experiments.py#L390-L392)

## Shipped Checkpoints and How to Obtain Them

The release manifest in `download_weights.py` confirms the tier system end-to-end with SHA256-verified artifacts from GitHub Release `v0.1.0`:

| Checkpoint | Tier | Dataset | Size class | Intended host |
|---|---|---|---|---|
| `scbridge_hpancreas_light.pt` | light | hPancreas | 1.22M | Mac 8GB / CPU |
| `scbridge_hpancreas_base.pt` | base | hPancreas | 6.83M | MPS 16GB+ / GPU |
| `scbridge_hpancreas_large.pt` | large | hPancreas | 20.07M | GPU |
| `scbridge_myeloid_base.pt` | base | Myeloid | 6.83M | MPS 16GB+ / GPU |
| `scbridge_ms_base.pt` | base | MS CNS | 6.83M | MPS 16GB+ / GPU |

Only `hpancreas` is published in all three tiers; the cross-cohort benchmarks ship in `base` only, reflecting the hardware-profile default. Downloads land in the checkpoints directory where both `get_model` and `select_default_checkpoint` discover them, so after running the script the tier ladder works with zero configuration.

Sources: [download_weights.py](scripts/download_weights.py#L21-L42), [download_weights.py](scripts/download_weights.py#L56-L87)

## Overriding Tiers in Practice

For intermediate users, there are exactly three sanctioned entry points. Via CLI, the `annotate` and `attribute` subcommands accept `--tier {light, base, large}`; the `info`/`status` command prints the full hardware profile — including `recommended_tier` — alongside available checkpoints, which is the fastest way to sanity-check the auto-selection on a new machine. Programmatically, `ScBridgePipeline.get_model(dataset=..., tier=...)` gives the same override with instance caching, and `ScBridgePipeline.system_status()` exposes `hardware.to_dict()` for building custom UIs. If a requested tier's file is absent, the fallback ladder applies rather than raising — but if *no* fine-tuned checkpoint exists at all, the resolver raises with instructions to run `download_weights.py` or `run_experiments.py` first, so silent wrong-tier behavior is impossible.

Sources: [cli.py](src/scbridge_fm/cli.py#L22-L34), [pipeline.py](src/scbridge_fm/pipeline.py#L87-L101), [pipeline.py](src/scbridge_fm/pipeline.py#L82-L85), [pipeline.py](src/scbridge_fm/pipeline.py#L338-L348)

## Where to Go Next

- For the attention math that all three tiers share regardless of width, see [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention) — the O(G·M) program-bottleneck design is why `large` stays trainable on an 8GB card.
- For how the rank-encoding and graph-bias flags injected by `_make_cfg` are ablated, see [Ablation and Scaling Studies](16-ablation-and-scaling-studies).
- For the training loop mechanics that consume `batch_size`/`grad_accum`, see [Two-Stage Pretraining Strategy](11-two-stage-pretraining-strategy) and [Resumable Budget Training](14-resumable-budget-training).
- To regenerate all tier checkpoints from scratch, follow [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline); to fetch them instead, see [Dataset and Weight Acquisition](27-dataset-and-weight-acquisition).
- For how tiers surface in HTTP requests and the workbench UI, see [FastAPI Workbench Server](24-fastapi-workbench-server) and [REST API Contract](26-rest-api-contract).