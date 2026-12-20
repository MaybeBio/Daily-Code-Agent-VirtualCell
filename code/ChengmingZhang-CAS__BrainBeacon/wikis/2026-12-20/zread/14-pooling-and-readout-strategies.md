

BrainBeacon's transformer produces **token-level** hidden states — one vector per gene (plus a handful of auxiliary tokens) — but every downstream consumer needs **set-level** representations: one vector per cell, per patient, or per gene. This page documents the three distinct readout layers that perform this reduction: (1) encoder-layer selection via `emb_layer`/`output_layer`, (2) masked pooling of token states into cell embeddings in the `CellEmbeddingPipeline`, and (3) hook-based gene-level readout from attention maps. It also covers the task heads in `bbcellformer/head/` that consume the pooled representation, and the readout-time embedding-table transforms (homology-mean override, component centering) applied immediately after checkpoint load.

The whole pipeline is deliberately inference-only: pooling happens under `torch.no_grad()` after a frozen encoder forward pass, so the strategies below are pure post-hoc aggregation functions with no learned parameters (with the exception of the MLP heads).

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L657-L693), [brain_beacon.py](brainbeacon/brain_beacon.py#L489-L518)

## Readout Architecture Overview

The readout stack sits between the OmicsFormer encoder and downstream analysis. Layer selection happens **inside** the model (`_encode_layers` truncates the encoder pass at the requested depth), while pooling happens **outside** it, in the inference loop. The two mechanisms are orthogonal: you can read the *input embeddings* (layer 0), an intermediate layer, or the final normalized output, and independently choose the aggregation mode over tokens.

```mermaid
flowchart TB
    subgraph MODEL["BrainBeacon.encode()"]
        E["Token embeddings<br/>(gene_id + homo + rna_type<br/>+ ESM + neighbor_dev + pos)"] --> SEL{"_encode_layers()<br/>output_layer selector"}
        SEL -->|"input"| L0["Raw embeddings (B, L, D)"]
        SEL -->|"int k"| LK["Layer-k hidden states"]
        SEL -->|"last"| LL["Final states + encoder.norm"]
    end
    LL --> POOL
    L0 --> POOL
    LK --> POOL
    subgraph POOL["CellEmbeddingPipeline.infer()"]
        SKIP["Slice off aux tokens<br/>pool_skip_tokens=2"] --> MW["masked_weighted_pooling()"]
        MW --> CELL["Cell embedding (B, D)"]
    end
    CELL --> HEADS["Task heads<br/>(EmbedderHead = identity)"]
    LL -.->|"forward hooks"| ATTN["Attention maps<br/>(B, H, L, L)"]
    ATTN --> GENE["Gene-level readout<br/>(gene_embedding.py)"]
```

Sources: [brain_beacon.py](brainbeacon/brain_beacon.py#L464-L518), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L232-L251), [gene_embedding.py](brainbeacon/pipeline/gene_embedding.py#L1-L52)

## Encoder-Layer Selection (`emb_layer` / `output_layer`)

The first readout decision is *which depth* to extract. `BrainBeacon._normalize_output_layer` accepts three forms — the strings `"last"` and `"input"`, or an integer layer index (negative indexing supported). The pipeline normalizes the legacy config key `emb_layer` through `normalize_brainbeacon_model_config`, coercing it to lowercase and rejecting anything outside `{"last", "input", int}`.

The subtle part is in `_encode_layers`: for an integer index `k`, the encoder runs layers `0..k` and returns immediately, so intermediate-layer extraction genuinely saves compute for later layers. The final `encoder.norm` is applied **only when `k` is the last layer** — intermediate and `"input"` readouts bypass the final LayerNorm entirely, which matters when mixing embedding scales across layers.

| `output_layer` value | Returned tensor | Final `encoder.norm` applied? |
|---|---|---|
| `"input"` | Sum of token embeddings (pre-encoder), (B, L, D) | No |
| integer `k` (e.g. `-2`) | Hidden states after layer `k` | Only if `k == nlayers - 1` |
| `"last"` (default) | Full encoder output | Yes |

`BrainBeaconCellCluster.forward` wires this through, passing `self.model_config.get("emb_layer", "last")` into `encode()` on every inference batch.

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L25-L93), [brain_beacon.py](brainbeacon/brain_beacon.py#L446-L486), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L232-L251)

## The Masked Pooling Family

Three pooling functions live at the top of `cell_embedding.py`, forming an evolution from simple to general. All three take a `(B, L, D)` transformer output and a `(B, L)` validity mask and return `(B, D)`.

**`masked_mean_pooling`** is the baseline: multiply tokens by the mask, divide by the clamped valid-token count. It is kept for reference but the production path no longer calls it (the call site is commented out at line 733).

**`masked_weighted_pooling_fixL`** adds *rank-based* weighting under a fixed-length assumption: weights are computed over the full padded length `L` (`weight_decay ** i`, linear decay, or scaled softmax over negated ranks), so padded positions receive near-zero weight rather than being strictly excluded. Rank weights quantify the intuition that high-expression genes, which the tokenizer sorts first in the sequence, carry more signal.

**`masked_weighted_pooling`** is the generalized production function. Its `weight_mode` parameter selects among five strategies, and unlike `fixL`, rank modes compute weights per-sample over the *actual* valid length `l_i` (a per-sample Python loop, then re-padded to `L`):

| `weight_mode` | Token weight | Notes |
|---|---|---|
| `"none"` | Uniform 1 | Equivalent to `masked_mean_pooling` |
| `"linear"` | `1 - r/l_i` over rank `r` | Linear decay with rank |
| `"expdecay"` | `weight_decay ** r` (default 0.998) | Exponential decay with rank |
| `"softmax"` | `softmax(-r / temperature) · l_i` | Temperature-controlled sharpness (default `temperature=300`) |
| `"expression"` | Normalized expression value | Requires `expr_weights`; data-driven, not rank-based |

All modes divide by the clamped weight sum (`min=1e-6`), guaranteeing well-defined output even for cells with extremely few valid tokens.

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L96-L139), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L141-L200)

## Expression-Weighted Pooling in Practice

The default production configuration uses `weight_mode="expression"`, which requires reconstructing per-token weights from the raw expression matrix at pooling time. The code in `infer()` reveals the token layout contract:

- `sequence_mask` marks real (non-padding, token-id ≠ 1) positions.
- Positions `0` and `1` are auxiliary species/platform tokens; position `density_token_idx` (default `2`) holds cell density. The exp matrix mirrors this: columns `0–2` are aux + density, columns `3:` are genes.
- `pool_skip_tokens` (default 2) slices off only the species/platform tokens — the **density token participates in pooling**, gated by a fixed `cd_weight` (default `0.02`).

The weighting scheme for expression mode is therefore: each gene token receives weight = its expression share (optionally `log1p`-transformed and log₂-normalized via `expr_mode="log1pnorm"`, then row-normalized to sum 1), and the density token receives the small constant 0.02. With typical expression distributions this concentrates the cell embedding on the highest-expressed genes while keeping a weak, constant anchor on the spatial density signal.

> [!TIP]
> The gene-token weights are **probabilities** (row-sum = 1), not raw counts — pooling is a convex combination of token states. This bounds the embedding norm and makes cells of vastly different library sizes comparable, but it also means a cell expressing one gene overwhelmingly collapses toward that single token's state. If you see degenerate embeddings on low-complexity cells, inspect `gene_expr.sum(dim=1).clamp(min=1e-6)` behavior rather than the encoder.

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L714-L758), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L59)

## Gene-Level Readout via Attention Hooks

While cells are pooled from hidden states, genes are read out from **attention maps**. The gene embedding pipeline registers forward hooks on `self_attn` modules and harvests per-head attention weights of shape `(B, nheads, seq, seq)`. The relevant knobs:

- **Layer selection** — `resolve_attention_layers` mirrors the cell-side API: `"last"` (only layer `nlayers-1`), `"all"`, or a comma-separated list with negative indexing (e.g. `"0,-1"`); duplicates resolve to an error, and multi-layer requests aggregate by **mean** across layers.
- **Head reduction** — downstream of capture, attention is reduced over heads via `mean_head` (default) or `max_head`, or kept at full resolution (`"none"`).
- **Memory controls** — `attention_dtype="float16"` halves storage; the docstring quantifies the budget at ~2 MB per sample per layer for a 1000-token sequence.

The gene-axis semantics differ structurally from cell pooling: `VALID_ATTENTION_AVERAGES = {"population", "coobserved", "both"}` indicates a gene's readout is derived from how tokens attend *to* it across cells (population-level statistics) versus within co-observed cells, and `VALID_OUTPUT_AXES = {"compact", "full"}` selects between condensed and full gene×cell output matrices. `AUX_TOKEN_OFFSET = 20` (paired with `n_aux`) is used to map gene-token IDs back to gene identities when indexing the attention rows/columns.

| Readout axis | Signal source | Reduction chain |
|---|---|---|
| Cell | Hidden states from `encode()` | aux-token slice → mask × expression weights → weighted mean |
| Gene | Attention maps via hooks | layer mean → head mean/max → population/coobserved average |

> [!TIP]
> Hook registration is *targeted*: `enable_attention_hooks(target_layers=...)` only attaches hooks to the requested layers, and hooks are stripped via `disable_attention_hooks()` after each run — always wrap attention extraction in the `return_attention` branch so hooks never linger during plain embedding inference.

Sources: [gene_embedding.py](brainbeacon/pipeline/gene_embedding.py#L38-L52), [gene_embedding.py](brainbeacon/pipeline/gene_embedding.py#L88-L151), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L703-L713), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L764-L787)

## Task Heads as Readouts

The `head/downstream.py` module formalizes the contract between pooled representations and task outputs: every head receives an `x_dict` whose `'h'` entry is the token-level or cell-level representation and returns `(output_dict, loss)`. `EmbedderHead` is the null readout — it forwards `h` untouched — and is the head implied by the zero-shot clustering path (`BrainBeaconCellCluster` + pooling, no trained head).

The heads split into two pooling regimes. Cell-level heads (`AnnotationHead`, `DenoisingHead`, `ImputationHead`, `PerturbationPredictionHead`) treat `h` as `(B, D)` post-pooling and apply task MLPs, with masking semantics (`loss_mask` for annotation, `gene_mask`/`input_mask` for imputation/perturbation). `PatientClassificationHead` is the outlier: it performs its **own pooling inside the head**, taking a mean over the cell axis (`torch.mean(h, 0, keepdim=True)`) of a whole patient's cell set before a linear classifier — a set-level readout stacked on top of cell-level embeddings.

| Head | Input shape assumption | Internal pooling | Output |
|---|---|---|---|
| `EmbedderHead` | (B, D) | None (identity) | `h` as-is (zero-shot embedding) |
| `AnnotationHead` | (B, D) | None | Class logits over `loss_mask` |
| `PatientClassificationHead` | (N_cells, D) | **Mean over cell axis** | Patient class logits |
| `DenoisingHead` | (B, D) | None | Reconstructed expression (lib-size normalized, log-norm) |
| `ImputationHead` | (B, D) | None | Expression at `gene_mask` positions |
| `PerturbationPredictionHead` | (B, D) | None | Perturbed expression × `input_mask` |

Sources: [downstream.py](brainbeacon/bbcellformer/head/downstream.py#L94-L102), [downstream.py](brainbeacon/bbcellformer/head/downstream.py#L23-L48), [downstream.py](brainbeacon/bbcellformer/head/downstream.py#L50-L67), [downstream.py](brainbeacon/bbcellformer/head/downstream.py#L69-L138)

## Readout-Time Embedding-Table Transforms

Immediately after checkpoint load — and before any pooling occurs — `CellEmbeddingPipeline` applies optional transforms to the *input-side* embedding tables, which shape what the encoder and thus every downstream readout sees. These are configured via `homo_mean_targets` and `comp_center` in the model config:

- **Homology-mean override** (`homo_mean_targets: ["gene_id", "esm"]`): gene tokens belonging to the same homology group (`homo_connect_id`) have their rows replaced by the group **mean vector**, computed with `index_add_` accumulation over token→group assignments. This is applied to the gene-ID embedding table and optionally to the fixed ESM2 map.
- **Component centering** (`comp_center: ["gid", "homo", "rna", "pos", "dev", "esm"]`): subtracts the global mean row from the selected embedding table (`gid` shifts the gene-ID block starting at `n_aux`, `pos` centers positional embeddings, etc.), removing each component's common-mode offset from token representations.

Both transforms run under `@torch.no_grad()` and are cache-guarded (gene-token/homology ID pairs are computed once). The `normalize_brainbeacon_model_config` function additionally maps legacy key aliases (`gene_id`→`gid`, `use_density_emb`↔`use_cell_density`) so old checkpoints configure these transforms consistently.

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L414-L512), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L531-L592), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L34-L58)

## Configuration Summary

All pooling/readout behavior is controlled through `config_train` (runtime) and `model_config` (loaded-model). The effective defaults after normalization:

| Parameter | Location | Default | Effect |
|---|---|---|---|
| `emb_layer` | model_config | `"last"` | Encoder depth for hidden-state readout |
| `pool_skip_tokens` | config_train | `2` | Aux tokens (species/platform) excluded from pooling |
| `weight_mode` | config_train | `"expression"` | Token aggregation strategy |
| `cd_weight` | config_train | `0.02` | Fixed weight of the density token |
| `expr_mode` | config_train | `None` (`"log1pnorm"` optional) | Expression transform before weighting |
| `weight_decay` | config_train | `0.998` | Expdecay rate (rank modes) |
| `temperature` | config_train | `300` | Softmax sharpness (rank modes) |
| `homo_mean_targets` / `comp_center` | model_config | `[]` | Post-load embedding-table transforms |
| `attention_layers` / `attention_reduce` / `attention_dtype` | `run()` args | `"last"` / `"mean_head"` / `"float16"` | Gene-side attention readout controls |

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L49-L92), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L734-L758), [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L792-L864)

## Interaction Summary

The full readout path as a module interaction sequence:

```mermaid
sequenceDiagram
    participant U as Caller
    participant P as CellEmbeddingPipeline
    participant B as BrainBeacon
    participant H as Attention Hooks
    U->>P: run(data_paths, config_train)
    P->>P: load ckpt → homo-mean override, comp_center
    loop per batch
        P->>B: encode(..., output_layer=emb_layer)
        B->>U: token states (B, L, D)
        P->>P: slice aux tokens, build expr weights
        P->>P: masked_weighted_pooling → (B, D)
        opt return_attention
            H-->>P: (layer_idx, attn) per target layer
            P->>P: head-reduce, cast float16, collect
        end
    end
    P->>U: [(cell_idx, embedding), ...] (+ attention list)
```

Sources: [cell_embedding.py](brainbeacon/pipeline/cell_embedding.py#L657-L790), [brain_beacon.py](brainbeacon/brain_beacon.py#L419-L441)

## Where to Go Next

To understand what the pooled vector *represents* before aggregation, see [Cell and Gene Embedding Pipelines](13-cell-and-gene-embedding-pipelines) for the end-to-end extraction workflows, and [OmicsFormer Encoder and Flowformer Layers](10-omicsformer-encoder-and-flowformer-layers) for the encoder whose hidden states are being pooled. For how attention-map-derived gene readouts feed perturbation analysis, continue to [Virtual Gene Perturbation: KO and OE](17-virtual-gene-perturbation-ko-and-oe) and [Interpretability Analysis](22-interpretability-analysis); for downstream consumption of the cell embeddings produced here, see [Cell Label Transfer Methods](15-cell-label-transfer-methods).