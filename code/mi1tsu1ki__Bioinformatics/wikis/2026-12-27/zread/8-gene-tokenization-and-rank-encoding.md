

This page explains how scBridge-FM converts a raw single-cell expression vector into the token sequence consumed by its transformer backbone. Unlike classic BERT-style foundation models that map gene symbols through a discrete vocabulary lookup, scBridge-FM treats each gene in a fixed vocabulary as a positional token and encodes it through a **dual-channel scheme**: a sinusoidal continuous expression channel fused with an on-GPU computed **per-cell rank channel**. The entire tokenization path spans three modules — `data.py` (vocabulary construction and alignment), `model.py` (the `DualChannelGeneEncoder`), and `train.py`/`losses.py` (masked-token objectives).

Sources: [model.py](/src/scbridge_fm/model.py#L202-L278), [data.py](/src/scbridge_fm/data.py#L1-L14)

## Tokenization Philosophy: Genes as Positions, Not Lookup IDs

The central design decision is visible in the model config: `ScBridgeConfig` carries `n_genes` (default 1024) and `use_rank_encoding: bool = True` as first-class flags. There is no `nn.Embedding(vocab_size, d)` token-ID table and no tokenizer that converts gene symbols into discrete indices at runtime. Instead, the vocabulary *is* the panel: token position `i` always corresponds to vocabulary gene `i`, and gene identity is injected through `gene_id_emb`, a learnable parameter of shape `(1, n_genes, d_model)` initialized at `randn * 0.02`. Gene "tokenization" is therefore a two-step process performed entirely upstream: (1) fix a gene panel per model tier, and (2) project every cell's sparse expression matrix onto that panel as a dense float32 vector of shape `(N, G)`.

This has three architectural consequences. First, token sequence length is static (exactly `G`), which makes the ISAB-style attention and co-expression graph bias shape-stable across batches. Second, there is no out-of-vocabulary mechanism — unseen genes are silently zero-filled during alignment, and their "unmeasured" status is tracked separately by a boolean mask rather than a special token. Third, expression magnitude is preserved as a continuous signal instead of being binned or discretized, so the pretraining objective is a regression (reconstruct log1p values) rather than a categorical prediction.

The trade-off against the two canonical strategies is summarized below; a full benchmark-level comparison is covered in [Comparison with scGPT and Geneformer](6-comparison-with-scgpt-and-geneformer).

| Strategy | Value handling | Gene identity source | Consequence in this codebase |
|---|---|---|---|
| Discrete gene-ID vocab + binned values (scGPT-style) | Expression binned into categories | Token-ID lookup table | Rejected: binning loses magnitude; needs continuous-depth vocabulary |
| Rank-token encoding (Geneformer-style) | Genes ordered by rank, rank IS the token | Rank position embedding | Partially adopted: rank is a *feature channel*, not the token itself |
| **Dual-channel continuous (scBridge-FM)** | Log1p value via sinusoidal MLP **+** normalized rank via MLP, sigmoid-gated fusion | Positional `gene_id_emb` over fixed panel | Static `(B, G, D)` token grid; regression MLM; scale-invariant rank channel |

Sources: [model.py](/src/scbridge_fm/model.py#L15-L29), [model.py](/src/scbridge_fm/model.py#L202-L212)

## Vocabulary Construction: From Raw h5ad to a Fixed Gene Panel

The vocabulary is built deterministically by `select_hvg_vocab` in `data.py`, which operates on RAM-resident sparse matrices loaded through `load_normalized_h5ad`. The upstream normalization stage (`_to_log1p_normalized`) is critical for the encoder's assumptions: raw counts (detected by `max_val > 30.0`) are scaled to 10,000 counts per cell then `log1p`-transformed, while matrices already z-scored (negative minimum) are clipped at zero. The encoder's sinusoidal basis and rank computation both assume non-negative log1p-scale inputs, so this guard prevents double normalization and negative-value artifacts.

Panel selection then proceeds in two tiers. Genes are scored by mean-normalized dispersion (`disp = var / (mean + 0.05)`) accumulated across all input datasets, and **canonical marker genes are reserved first**, capped at `n_genes // 5` slots and ranked by cross-dataset frequency and dispersion. This reservation is what later makes marker attribution and in-silico knockout interpretable — housekeeping-dispersion selection alone would evict exactly the biologically decisive genes. Remaining slots are filled by dispersion, preferring genes present in at least two datasets. Finally, gene symbols are normalized to uppercase (`_ensure_gene_symbols` handles Ensembl-ID inputs by falling back to `gene_name`-style var columns), and duplicate columns are collapsed (`_deduplicate_gene_columns`).

| Step | Function | Input → Output | Purpose |
|---|---|---|---|
| Normalize | `_to_log1p_normalized` | sparse X → CSR float32 log1p | Canonical value scale for both channels |
| Symbol hygiene | `_ensure_gene_symbols` | var_names → uppercase symbols | Cross-dataset string matching |
| Deduplicate | `_deduplicate_gene_columns` | (mat, genes) → unique columns | Prevent double-counted tokens |
| Panel selection | `select_hvg_vocab` | matrices + n_genes → vocab list | Dispersion top-N with marker reservation |
| Alignment | `align_matrix_to_vocab` | sparse + src genes → dense `(N, G)` | Zero-fill missing genes onto fixed panel |
| Measurement tracking | `align_matrix_to_vocab_with_mask` | → dense + bool `(G,)` | Distinguish "zero expression" from "not assayed" |

The measured-gene mask returned by `align_matrix_to_vocab_with_mask` is not cosmetic: `build_pan_organ_pretrain_corpus` stacks it into `organ_valid_masks` (one row per atlas), filters atlases overlapping the vocabulary by less than 20%, and threads it into training so masking is restricted to genes the platform actually assayed.

Sources: [data.py](/src/scbridge_fm/data.py#L67-L93), [data.py](/src/scbridge_fm/data.py#L188-L234), [data.py](/src/scbridge_fm/data.py#L359-L405)

## The DualChannelGeneEncoder Architecture

`DualChannelGeneEncoder` is the single point where expression values become tokens. Its `forward(expr, mask)` receives `(B, G)` float32 log1p vectors and emits `(B, G, D)` tokens through four interacting components, shown below.

```mermaid
flowchart TB
    subgraph ENC["DualChannelGeneEncoder.forward — expr (B, G)"]
        X["x_in = expr (masked_fill 0 under mask)"] --> V["Value channel:<br/>[x, sin(f·x), cos(f·x)] with f ∈ linspace(0.5, 8.0, 8)<br/>→ 17 features → cont_mlp (17→D→D) → val_emb"]
        X --> R["Rank channel:<br/>compute_rank_features → (B, G, 2) = [rank, nonzero]<br/>→ rank_mlp (2→D/2→D) → rank_emb"]
        V --> GATE["channel_gate = σ(Linear[val_emb ‖ rank_emb] → D)"]
        R --> GATE
        GATE --> FUSE["val_emb ← val_emb + gate ⊙ rank_emb"]
        M["bool mask (B, G)"] -.->|"full replacement"| MSUB["val_emb ← mask_val_emb"]
        FUSE --> SUM["+ gene_id_emb (1, G, D)"]
        MSUB --> SUM
        SUM --> NORM["RMSNorm → Dropout"]
        NORM --> OUT["tokens (B, G, D)"]
    end
```

The **value channel** is deterministic frequency coding: the scalar log1p value is expanded with 8 sinusoidal frequencies (a persistent, non-learnable buffer `linspace(0.5, 8.0, 8)`) into a 17-dimensional feature `[x, sin(f₁x)…sin(f₈x), cos(f₁x)…cos(f₈x)]`, then projected by a two-layer GELU MLP to `d_model`. The **rank channel** (detailed next) maps a 2-dimensional feature pair through its own MLP. Fusion is *gated residual* — a sigmoid gate conditioned on the concatenation of both embeddings scales the rank embedding before additive merge (`val_emb = val_emb + gate * rank_emb`) — so the network learns per-token, per-dimension how much rank information to trust, and can fully suppress the channel where absolute magnitude matters more. The token is finalized as `RMSNorm(val_emb + gene_id_emb)`: identity and content are summed *after* gating, meaning gene identity survives even when both expression channels carry near-zero signal.

| Component | Shape | Trainable? | Role |
|---|---|---|---|
| `gene_id_emb` | `(1, n_genes, d_model)` | Yes | Positional gene identity (token = vocabulary slot) |
| `freqs` buffer | `(8,)` | No (persistent buffer) | Sinusoidal basis for continuous values |
| `cont_mlp` | `17 → d_model → d_model` | Yes | Value embedding |
| `rank_mlp` | `2 → d_model/2 → d_model` | Yes (only if `use_rank_encoding`) | Rank embedding |
| `channel_gate` | `2·d_model → d_model` + σ | Yes (only if `use_rank_encoding`) | Per-token fusion weight |
| `mask_val_emb` | `(1, 1, d_model)` | Yes | Learned replacement token for masked genes |

Sources: [model.py](/src/scbridge_fm/model.py#L205-L238), [model.py](/src/scbridge_fm/model.py#L252-L278)

## Rank Feature Computation: Smooth Per-Cell Ranks on GPU

`compute_rank_features` is a static method producing the `(B, G, 2)` rank tensor. For each cell independently, it computes two features: a **normalized expression rank** and a **nonzero indicator**. The rank is obtained without any Python loop — `torch.argsort` sorts the cell's gene values, and a `linspace(0, 1, G)` grid is scattered back into unsorted positions, yielding each gene's ascending rank rescaled to `[0, 1]`. The result is multiplied by the nonzero indicator (`expr > 1e-6`), so silent genes carry rank 0 with `nonzero = 0`, while expressed genes carry both their relative position and `nonzero = 1`. The two features are stacked and fed to `rank_mlp`.

This construction has properties worth noting. It is **scale-invariant per cell**: because ranks are normalized to `[0, 1]` within each cell, the feature is immune to library-size and depth differences — precisely the batch-effect axis that log1p values alone cannot fully neutralize, which is why the two channels are complementary. It is **computed on-GPU at every forward pass** at `O(G log G)` per cell rather than precomputed and cached, so ranks always reflect the *current* expression vector.

> [!TIP]
> The per-forward recomputation of ranks is what keeps in-silico knockout sound: when the interpretability engine zeroes or perturbs a gene's expression and re-runs the encoder, the rank channel instantly re-ranks the remaining genes, and the gated fusion decides how much the shifted ordering influences the new token. A cached rank table would silently feed stale orderings after perturbation.

Sources: [model.py](/src/scbridge_fm/model.py#L240-L250), [interpret.py](/src/scbridge_fm/interpret.py#L1-L20)

## Token Sequence Assembly and the Self-Supervised Objective

`ScBridgeFM.encode_tokens` prepends a learnable `[CELL]` CLS token (`randn * 0.02`) to the `(B, G, D)` gene-token grid, producing the `(B, G+1, D)` sequence fed to the transformer blocks; the co-expression bias buffer is padded with a zero row/column so the CLS token participates in attention without graph edges (graph mechanics belong to [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention)). During Stage-1 pretraining, `forward_pretrain` applies the encoder under a sampled mask and regresses masked expression through `mlm_head` (a `d_model → d_model/2 → 1` MLP with `softplus` output), so the tokenization must carry enough magnitude information for value reconstruction — one reason the continuous channel is not optional.

Masking itself is biased rather than uniform: `_sample_gene_mask` masks expressed genes at `min(mask_ratio * 1.4, 0.45)` probability and silent genes at `max(mask_ratio * 0.6, 0.08)`, and intersects with the per-organ measured mask. Crucially, a masked position is not replaced by an arbitrary pad: in the encoder's forward, masking first zeroes `x_in` (so value and rank channels see zero), then the fused embedding is wholesale replaced by `mask_val_emb`, and finally `gene_id_emb` is *still added* before RMSNorm. A masked token therefore reads as "gene *g* with unknown expression" — the identity question is answered, the value question is not.

```mermaid
sequenceDiagram
    participant T as train.py (pretrain loop)
    participant M as ScBridgeFM
    participant E as DualChannelGeneEncoder
    participant L as losses.py
    T->>T: _sample_gene_mask(xb, mask_ratio, organ_valid_mask)
    T->>M: forward_pretrain(xb, mask)
    M->>E: encoder(expr, mask)
    E-->>M: gene_tokens (B, G, D)
    M->>M: prepend cls_token → (B, G+1, D) → transformer blocks
    M-->>T: pred_expr (softplus), contrastive proj
    T->>L: masked_gene_reconstruction_loss(pred_expr, xb, mask)
    L-->>T: weighted MSE (2× on expressed) + 0.15·(1−Pearson)
```

The loss closes the loop symmetrically to tokenization: `masked_gene_reconstruction_loss` weights reconstruction errors on expressed genes 2× higher than silent ones (mirroring the mask bias) and adds a per-batch correlation term. At inference time (`forward_classify` in `pipeline.py`), `encode_tokens` is called with `mask=None`, so every token is fully value-coded from the aligned expression matrix.

> [!TIP]
> Because masked tokens retain `gene_id_emb`, the MLM head must infer *which gene's* magnitude is missing from neighborhood context — graph message passing plus program tokens — rather than memorizing a global expression prior. This identity-preserving masking is what allows the same encoder to serve imputation-style heads (`mlm_head` output is reused as `recon_expr` during fine-tuning) without architecture changes.

Sources: [model.py](/src/scbridge_fm/model.py#L329-L338), [model.py](/src/scbridge_fm/model.py#L388-L433), [train.py](/src/scbridge_fm/train.py#L50-L71), [train.py](/src/scbridge_fm/train.py#L241-L264), [losses.py](/src/scbridge_fm/losses.py#L10-L32), [pipeline.py](/src/scbridge_fm/pipeline.py#L114-L132)

## Vocabulary Scale Across Model Tiers

The panel size `n_genes` is tier-dependent and directly sizes the positional identity table (`n_genes × d_model` parameters) plus the token sequence length that drives attention cost. All tiers share the same dual-channel encoder; only dimensions change.

| Tier | `n_genes` | `d_model` | `gene_id_emb` params | Marker reservation cap (`n_genes // 5`) |
|---|---|---|---|---|
| light | 512 | 128 | 65,536 | 102 |
| base | 1024 | 256 | 262,144 | 204 |
| large | 2048 | 384 | 786,432 | 409 |

Rank-channel behavior is identical across tiers — the `[0, 1]` normalized rank does not depend on panel size, only the grid resolution of `linspace(0, 1, G)` does. Full tier budgeting and hardware routing are covered in [Model Tier Configuration](10-model-tier-configuration).

Sources: [configs.py](/src/scbridge_fm/configs.py#L24-L64), [model.py](/src/scbridge_fm/model.py#L240-L250)

## Where to Go Next

The token grid produced here is the input contract for everything downstream. Continue with [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention) to see how `(B, G+1, D)` tokens are processed through the program-bottleneck attention and co-expression graph bias, or with [LoRA Adapters and Prototype Head](9-lora-adapters-and-prototype-head) for the heads that consume the CLS embedding. For how the masking objective fits the broader training schedule, see [Two-Stage Pretraining Strategy](11-two-stage-pretraining-strategy); for how the sinusoidal/rank design compares against established foundation models at benchmark level, see [Comparison with scGPT and Geneformer](6-comparison-with-scgpt-and-geneformer).