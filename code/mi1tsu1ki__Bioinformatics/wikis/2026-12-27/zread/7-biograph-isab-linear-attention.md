

This page dissects the computational core of scBridge-FM: the `GraphBiasedSelfAttention` module, a **two-stage Induced Set Attention Block (ISAB)** that reduces per-cell attention from quadratic O(G²) to linear O(G·M) in the number of genes G, fused with a **biological co-expression graph message-passing branch**. We cover the bottleneck mechanics, the data-side graph construction, gated fusion, the free CLS attention rollout, and every configuration and fine-tuning touchpoint. All line references point to the actual implementation.

## Why a Bottleneck: The Quadratic Barrier in Gene Sequences

A cell is encoded as a set of G gene tokens (plus one `[CLS]` cell token). Full self-attention over this sequence costs O((G+1)²·d) attention pairs per head per layer — at the `large` tier (G=2048) that is ~4.2M pairs per head, per layer, per cell, which is prohibitive on consumer GPUs and Apple Silicon. The design choice here is the **Induced Set Attention Block** pattern from Set Transformer: a small set of M ≪ G learnable *inducing points* — here called **biological regulatory program tokens** — mediate all gene-to-gene interactions through a factorized two-hop path. The config declares this explicitly: `n_programs: int = 64  # Learnable biological gene-program bottleneck tokens for O(G*M) ISAB attention` (model.py#L21-L22), and the module docstring names the mechanism "Gene-Program Bottleneck Attention (O(G*M) ISAB via SDPA) + Biological Co-Expression Graph Message Passing" (model.py#L81-L82).

Two properties make ISAB a natural fit for single-cell data. First, the gene set is **unordered** — there is no positional structure to exploit, so the Set Transformer assumption of permutation-invariant set encoding holds exactly. Second, the programs act as a learnable compression of biological *regulatory programs* (co-expression modules, pathway activations), giving the bottleneck a semantic role rather than being a pure efficiency trick.
Sources: [model.py](src/scbridge_fm/model.py#L15-L32), [model.py](src/scbridge_fm/model.py#L81-L99)

## The Two-Stage Gene-Program Bottleneck

The block executes two cross-attention stages back-to-back, both via the fused `F.scaled_dot_product_attention` kernel (so the attention matrices are never materialized in HBM):

- **Stage A (encode)**: M program tokens (expanded to batch, cast to input dtype) query all L = G+1 tokens. A single fused projection `kv_gene` produces K and V for the gene sequence in one matmul; programs attend, producing context of shape (B, M, D), added residually to the program tokens (`prog = prog + prog_ctx`). Cost: O(M·L).
- **Stage B (decode)**: all L tokens query the *updated* programs. A symmetric fused `kv_prog` projection yields program K/V; gene queries attend back, and the result passes through a linear output projection with dropout. Cost: O(L·M).

Total interaction cost is O(G·M) — two thin O(G·M) passes instead of one thick O(G²) pass. Each stage uses **separate** projection weights (`q_prog`/`kv_gene` vs `q_gene`/`kv_prog`), so the encode and decode directions learn distinct mappings. Note the subtle sequencing: Stage B consumes the *residually updated* programs, so information that flowed into programs during Stage A is immediately available to every gene token.
Sources: [model.py](src/scbridge_fm/model.py#L100-L153)

```mermaid
flowchart TB
    subgraph IN["Input x: (B, L=G+1, D)"]
        CLS["[CLS] token"]
        GENES["G gene tokens"]
    end
    subgraph SA["Stage A — Encode · O(M·L)"]
        PT["program_tokens (1, M=64, D)<br/>×0.02 init"]
        KV1["kv_gene: fused K,V projection"]
        A1["SDPA(Q=programs, K,V=genes)"]
        R1["residual: prog += ctx"]
    end
    subgraph SB["Stage B — Decode · O(L·M)"]
        KV2["kv_prog: fused K,V projection"]
        A2["SDPA(Q=genes, K,V=programs)"]
        P1["proj + dropout"]
    end
    subgraph GB["BioGraph branch — gated message passing"]
        ADJ["coexpr adjacency (G, G)"]
        MP["adj @ gene_x"]
        GG["graph_proj · graph_gate(≈0.2)"]
    end
    CLS --> A1
    GENES --> KV1 --> A1
    PT --> A1 --> R1 --> KV2 --> A2
    GENES --> A2 --> P1
    GENES --> MP
    ADJ --> MP --> GG --> P1
    P1 --> OUT["output (B, L, D)"]
    A1 -.->|exact rollout| ROLLOUT["cls_attn (B, G)"]
```

## BioGraph: Co-Expression Prior Construction

The "graph bias" is a static, precomputed (G, G) adjacency built once per dataset by `compute_coexpression_prior` in the data layer. The pipeline is deliberately simple and RAM-friendly:

1. **Sample** up to 25,000 cells (seeded RNG) from the training expression matrix for deterministic estimation.
2. **Correlate**: z-score each gene across cells, then compute the Pearson correlation matrix `corr = (zᵀz)/N` — pure BLAS, no per-pair loops. Diagonal zeroed, NaN/Inf sanitized.
3. **Sparsify**: keep only the top-K (default **32**) strongest partners per gene by absolute correlation, zeroing the rest — a K-nearest-neighbor graph that suppresses noise edges.
4. **Normalize**: symmetrize `sym = 0.5·(S + Sᵀ)`, row-normalize by the sum of absolute weights (making each gene's outgoing message mass sum to ~1, stabilizing message passing), and clip to [-1, 1] to bound negative co-expression contributions.
Sources: [data.py](src/scbridge_fm/data.py#L237-L269)

The graph source depends on context: benchmark splits compute it from the **training cells only** after the stratified train/val split (no test leakage), with an optional `extra_coexpr_matrix` override for pan-organ pretraining (data.py#L338-L339). The result rides along in `BenchmarkSplit.coexpr_bias` (data.py#L272-L288). The matrix is symmetric by construction, negative edges are legal (anti-correlated genes pass inhibiting messages), and sparsity K=32 means each gene aggregates exactly 32 weighted neighbors per layer.
Sources: [data.py](src/scbridge_fm/data.py#L338-L356)

## Gated Graph Message Passing

Injection happens at the *output* of the ISAB block, as a parallel residual branch over gene positions only. The adjacency buffer is registered at model construction as `coexpr_bias_padded` of shape (G+1, G+1) — the extra row/column of zeros reserves index 0 for the `[CLS]` token, which the graph branch never touches (model.py#L354-L368). At forward time, the code slices off the CLS position, performs **dense message passing as a single matmul** — `g_msg = adj @ gene_x` computes, for every gene, the attention-free weighted sum of its top-K co-expressed neighbors' current embeddings — projects it through `graph_proj`, and scales it by a **learnable scalar gate `graph_gate` initialized at 0.2** before adding to the gene positions of the ISAB output (model.py#L163-L169).

The gate initialization is a deliberate training dynamic: the block starts as a pure ISAB (graph contribution is a mild 0.2-scaled perturbation) and learns how much biological prior to trust per layer, per model. If `use_graph_bias=False`, the branch is entirely absent — projections are set to `None` and the gate parameter unregistered, not merely skipped (model.py#L115-L121). The prior is **persisted in checkpoints** (`payload["coexpr_bias"]`) and rehydrated on load, so inference never recomputes correlations (pipeline.py#L31-L46).

> [!TIP]
> The checkpoint stores the raw (G, G) co-expression matrix, not the padded buffer — `load_checkpoint` rebuilds the (G+1, G+1) padded tensor only when `cfg.use_graph_bias` is true. If you port checkpoints across vocabularies, the adjacency must be regenerated against the new gene vocabulary; the buffer is vocab-ordered, not gene-name-keyed.

Sources: [model.py](src/scbridge_fm/model.py#L115-L121), [model.py](src/scbridge_fm/model.py#L163-L171), [pipeline.py](src/scbridge_fm/pipeline.py#L31-L46)

## Exact CLS Attention Rollout via the Bottleneck

Full-attention transformers can only *approximate* CLS→gene attention (attention rollout requires multiplying per-head (G+1)×(G+1) maps across layers). The ISAB factorization makes it **exact and cheap**: the model reconstructs the two-hop path CLS→program→gene as `softmax(Q_cls·K_progᵀ) @ softmax(Q_prog·K_geneᵀ)`, a (B, 1, M) @ (B, M, G) product, averaged over heads to yield a per-cell (B, G) attribution vector (model.py#L155-L161). The intermediate softmaxes are computed in float32 for numerical stability regardless of AMP context.

This rollout is requested only on the **final layer** during forward — the block loop sets `want_attn = return_cls_attn and (idx == n_layers - 1)` (model.py#L403-L414) — and surfaces in `forward_classify` output as `cls_attn`. Downstream, it powers marker attribution; the mechanism itself (factorized weight products) is an intrinsic property of the bottleneck design: Stage A's program→gene weights are recomputed exactly as they were used in the attention pass, so the rollout is the true two-hop attention mass, not an approximation.
Sources: [model.py](src/scbridge_fm/model.py#L155-L161), [model.py](src/scbridge_fm/model.py#L403-L419), [test_core.py](tests/test_core.py#L63-L68)

> [!TIP]
> The rollout uses the same `qg`/`qp`/`kg` head-split tensors already computed for Stages A/B — zero extra projection cost. The only added compute is two small matmuls and two softmaxes, which is why attribution can run at inference batch sizes without a separate interpretability pass.

## Block Anatomy and Configuration Surface

Each `TransformerBlock` wraps the attention in a pre-norm residual sandwich: `RMSNorm → GraphBiasedSelfAttention → +residual`, then `RMSNorm → SwiGLU → +residual` (model.py#L174-L199). The FFN uses `ffn_mult=2.5` with hidden width rounded up to a multiple of 64 — a GPU-friendliness detail. RMSNorm computes in float32 and casts back to input dtype, consistent with the AMP-safe rollout.
Sources: [model.py](src/scbridge_fm/model.py#L174-L199)

The attention-relevant configuration fields (model.py#L15-L32):

| Parameter | Default | Role |
|---|---|---|
| `n_programs` | 64 | Bottleneck width M; program tokens are `randn × 0.02` |
| `use_graph_bias` | `True` | Enables the co-expression message-passing branch |
| `graph_gate` init | 0.2 | Learnable scalar on graph branch output |
| `n_heads` | 8 | Head count; `d_model` must divide evenly (asserted) |
| `use_grad_checkpoint` | `False` | Per-block activation checkpointing during training |

The graph-construction counterpart parameters live in `compute_coexpression_prior`: `top_k_neighbors=32`, `max_cells=25000`, `seed=42` (data.py#L237-L242).

Notably, `n_programs` is **not** part of `ModelTierConfig` — the three hardware tiers scale genes, depth, and width while the bottleneck stays fixed at M=64 (configs.py#L24-L64). Tests exercise a custom M=8, confirming the block is width-agnostic (test_core.py#L124).

Tier scaling and attention-pair counts per head per layer (L = G+1, M = 64):

| Tier | Genes G | Layers | d_model | Full attention pairs L² | ISAB pairs 2·L·M | Reduction |
|---|---|---|---|---|---|---|
| light | 512 | 4 | 128 | ~263K | ~65K | ~4× |
| base | 1024 | 6 | 256 | ~1.05M | ~131K | ~8× |
| large | 2048 | 8 | 384 | ~4.2M | ~262K | ~16× |

The base tier's own description names the mechanism — "6-layer BioGraph-ISAB" (configs.py#L49).
Sources: [model.py](src/scbridge_fm/model.py#L15-L32), [configs.py](src/scbridge_fm/configs.py#L24-L64), [test_core.py](tests/test_core.py#L124)

## Training and Fine-Tuning Touchpoints

Three integration points connect the block to the training machinery. **LoRA fine-tuning** freezes the entire backbone and injects adapters into exactly three projections per block: `q_gene`, `kv_gene`, and `proj` — the Stage-B decode path and output — while `q_prog`/`kv_gene`'s Stage-A sibling `kv_prog` remain frozen base weights. Crucially, `graph_gate` is explicitly re-enabled for training (`graph_gate.requires_grad = True`), so fine-tuning recalibrates the biological prior strength even as the graph projection itself stays frozen (model.py#L467-L488).

**Gradient checkpointing** wraps each block call with `use_reentrant=False` during training — but is bypassed for the final layer when a rollout is requested, since the checkpoint function discards the attention output (`_blk_fn` returns only `out`) (model.py#L405-L412). **Test coverage** validates the full contract end-to-end: co-expression shape (G, G) from raw expression, pretrain and classify forwards with graph bias on, `cls_attn` shape (B, G), and finite losses across the alignment heads (test_core.py#L32-L72).

The concept dependencies in one view:

```mermaid
flowchart LR
    A["log1p expression<br/>(train split / atlas)"] --> B["compute_coexpression_prior<br/>Pearson → top-32 → sym+rownorm"]
    B --> C["coexpr_bias_padded buffer<br/>(G+1)×(G+1), CLS-padded"]
    D["DualChannelGeneEncoder<br/>rank + value channels"] --> E["CLS + G gene tokens"]
    C --> F["GraphBiasedSelfAttention<br/>× n_layers"]
    E --> F
    F --> G["cell_emb (B, D)"]
    F --> H["gene_out (B, G, D)"]
    F -.->|last layer only| I["cls_attn (B, G)<br/>exact two-hop rollout"]
```

Sources: [model.py](src/scbridge_fm/model.py#L467-L488), [model.py](src/scbridge_fm/model.py#L403-L412), [test_core.py](tests/test_core.py#L32-L72)

## Where to Go Next

The attention block sits between tokenization and the task heads. For how gene tokens are *formed* before entering Stage A, see [Gene Tokenization and Rank Encoding](8-gene-tokenization-and-rank-encoding); for how these projections are adapted during fine-tuning, see [LoRA Adapters and Prototype Head](9-lora-adapters-and-prototype-head); for how genes/layers/width scale across hardware tiers (the M=64 bottleneck is fixed), see [Model Tier Configuration](10-model-tier-configuration). To see the CLS rollout consumed downstream, continue to [Integrated Gradients Attribution](18-integrated-gradients-attribution).