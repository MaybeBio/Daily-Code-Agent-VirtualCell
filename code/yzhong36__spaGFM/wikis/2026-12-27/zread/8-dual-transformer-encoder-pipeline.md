

This page documents the two-stage transformer cascade at the computational core of spaGFM's `stRoamer` model: a **random-walk (pattern) encoder** that embeds each serialized neighborhood walk as token sequences, and a **subgraph (neighborhood) encoder** that attends across the resulting pattern tokens to produce node- and neighborhood-level representations. Both stages are instances of a single reusable `Transformer_Encoder` class whose behavior is steered by three configuration flags (`pre_projection`, `duo_embedding`, `simple_transformer`). We dissect the shared building block, the tensor mechanics of the cascade (including a non-obvious batch/sequence transposition), the three execution modes that drive it, and how the pretrained pair is frozen and reused during fine-tuning. Serialization of walks and the pretraining loss are out of scope here — see [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization) and [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective).

Sources: [encoder.py](spaGFM/stRoamer/models/encoder.py#L1-L78), [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L8-L97)

## Architectural Overview

The pipeline is a strict two-stage cascade: Stage 1 compresses each random walk (a sequence of `walk_length + 1` cell feature vectors) into a single token; Stage 2 treats the set of walk tokens belonging to a cell slot as a sequence and encodes the neighborhood jointly. A third `Transformer_Encoder` instance, the subgraph decoder, exists only during pretraining to reconstruct masked pattern positions, and two frozen EMA copies of the encoders form the teacher branch. This gives five `Transformer_Encoder` instantiations in the pretraining model, but only the two student encoders participate in inference.

```mermaid
flowchart TB
    X["graph.x [N, d_in]"] --> FG["feature_gather<br/>[P·N, K, d_in]"]
    NODES["patterns [P, N, K]"] --> FG
    FG --> RW["Stage 1 — rw_encoder<br/>pre_projection → simple post-LN stack<br/>duo_embedding = True"]
    RW -->|"start_emb [P·N, H]"| V1["view [P, N, H]<br/>fp32 mean over P"]
    V1 --> NODE["Node embeddings [N, H]"]
    RW -->|"agg_emb [P·N, H]"| V2["view [P, N, H] → transpose<br/>[N, P, H]"]
    V2 --> SUB["Stage 2 — subgraph_encoder<br/>pre-norm + outer residual stack<br/>sequence = P pattern tokens"]
    SUB --> POOL["fp32 mean over P"] --> SUBEMB["Subgraph embeddings [N, H]"]
    SUB -.->|"pretraining only"| DEC["subgraph_decoder<br/>+ linear_decoder (masked positions)"]
```

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L8-L97), [encoder.py](spaGFM/stRoamer/models/encoder.py#L6-L42)

## One Building Block, Five Instances

`Transformer_Encoder` ([encoder.py](spaGFM/stRoamer/models/encoder.py#L1-L78)) is deliberately minimal: a stack of `nn.TransformerEncoderLayer` blocks with `d_model = hidden_dim`, `dim_feedforward = 4 × hidden_dim`, `batch_first=True`, and `norm_first=False`, parameterized by `n_heads`, `n_layers`, and `dropout` supplied through JSON dicts on the CLI (`--rw_encoder`, `--subgraph_encoder`, `--subgraph_decoder`). Three boolean flags specialize each instance at construction time in `stRoamer.__init__`, so the class serves as encoder, aggregator, *and* decoder. The `stRoamer` constructor hard-wires these flags rather than trusting user input — e.g., `rw_encoder_params["pre_projection"] = True` and `subgraph_encoder_params["pre_projection"] = False` — making the architecture self-consistent regardless of what the JSON dicts contain.

| Instance | Role | `input_dim` | `pre_projection` | `duo_embedding` | `simple_transformer` | Gradients |
|---|---|---|---|---|---|---|
| `rw_encoder` | Walk-level tokenization | graph feature dim (`d_in`) | ✅ Linear `d_in → H` | ✅ `(start_emb, agg_emb)` | ✅ post-LN stack | ✅ trainable |
| `subgraph_encoder` | Neighborhood-level encoding | `H` (rw hidden dim) | ❌ | ❌ | ❌ pre-norm + outer residual | ✅ trainable |
| `subgraph_decoder` | Masked-position reconstruction | `H` | ❌ | ❌ | ❌ | ✅ trainable |
| `online_rw_encoder` | Teacher stage 1 | `d_in` | ✅ | ✅ | ✅ | ❌ EMA-updated |
| `online_subgraph_encoder` | Teacher stage 2 | `H` | ❌ | ❌ | ❌ | ❌ EMA-updated |

The online teacher instances are `copy.deepcopy` of the student encoders with `requires_grad=False` and are refreshed by `ema_update`; their update schedule is covered in [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization). The per-component parameter counts are logged at training startup (`RW_Encoder`, `Subgraph_Encoder`, decoder), which is how the 36M and 317M model zoo variants differ in practice.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L38-L97), [encoder.py](spaGFM/stRoamer/models/encoder.py#L7-L42), [get_args.py](spaGFM/stRoamer/utils/get_args.py#L29-L38), [run_train.py](spaGFM/stRoamer/training/run_train.py#L153-L158), [README.md](README.md#L29-L36)

## Stage 1: The Random-Walk (Pattern) Encoder

Stage 1 consumes one transformer sequence **per random walk**. The `feature_gather` helper flattens the pattern tensor `[P, N, K]` (`P` walks, `N` node slots, `K = walk_length + 1` steps) into a flat index vector, gathers the corresponding rows of `graph.x`, and reshapes to `[P·N, K, d_in]` — so the encoder's batch axis is the cross-product of walks and node slots, and its sequence axis is the walk itself. The `pre_projection` linear layer lifts raw cell features into the shared hidden space `H` before the first attention block. During training, `K` is fixed by the data pipeline as `walk_length + 1` (the walk includes its starting cell), assembled in the training loop via `torch.arange(...).view(total_rw_count, -1, walk_length + 1)`.

```mermaid
flowchart LR
    A["[P, N, K] node ids"] -->|"view(-1)"| B["[P·N·K] flat indices"]
    B --> C["gather graph.x rows"]
    C --> D["[P·N, K, d_in] walk sequences"]
    D --> E["pre_projection: d_in → H"]
    E --> F["n_layers × TransformerEncoderLayer<br/>(post-LN, FFN = 4H)"]
    F --> G["start_emb = x[:, 0, :]"]
    F --> H["agg_emb = x.float().mean(dim=1)"]
```

The `duo_embedding=True` flag is what makes Stage 1 *dual-output*: it returns both the first-token embedding (`start_emb`, the attention readout anchored on the walk's starting cell) and the fp32 mean over walk tokens (`agg_emb`). These two outputs feed different consumers: `start_emb` is mean-pooled across the `P` walks per cell to produce **cell-level (node) embeddings**, while `agg_emb` becomes the input token stream for Stage 2. Note the deliberate `.float()` upcast before averaging — this protects the mean from bf16/fp16 precision loss under AMP.

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L118-L146), [encoder.py](spaGFM/stRoamer/models/encoder.py#L44-L78), [train.py](spaGFM/stRoamer/training/train.py#L55-L64)

## Stage 2: The Subgraph (Neighborhood) Encoder

Stage 2's input is the *transposed* view of Stage 1's pooled output: `agg_emb` is reshaped to `[P, N, H]` and then `torch.transpose(0, 1)` yields `[N, P, H]`. This is the pivotal design decision of the pipeline — **the sequence axis is now the set of random walks (pattern tokens), and the batch axis is the walk-position slot**. A single forward pass therefore encodes, in parallel, one neighborhood representation for every node slot, with self-attention mixing information *across* the `P` walks sampled around each cell. Because the encoder is shared across all `N` batch entries, this transposition buys full-graph neighborhood encoding at the cost of one sequence of length `P` per slot, rather than `N` independent sequences of length `P`.

> [!TIP]
> Reading the transpose backwards is the most common misinterpretation of this codebase: in `subgraph_encoder(rw_feat.transpose(0, 1))`, `P` (walks) is the *sequence* dimension and `N` (cells) is the *batch* dimension. This is also why masking semantics in `pretrain()` index the pattern axis on dim 1 (`pred[:, mask, :]`) — the mask selects walks, not cells.

Stage 2 uses the `simple_transformer=False` code path: instead of `nn.TransformerEncoder`, it builds `nn.ModuleList`s of layers and LayerNorms and runs an explicit loop — `x = layer(norm(x))` followed by `x = x + last_x`. Each block therefore applies pre-norm before the layer and then adds an **outer residual** spanning the entire block on top of the layer's own internal post-LN residual. This doubled-skip composition is the variant chosen for the deeper Stage 2 and decoder stacks, while the shallower Stage 1 uses the plain post-LN `nn.TransformerEncoder` container. `duo_embedding=False` means Stage 2 returns the full token sequence `[N, P, H]`, and downstream consumers reduce it: `subgraph_emb.float().mean(dim=1)` collapses the pattern axis into the **neighborhood (subgraph) embedding** of shape `[N, H]`.

| Property | Stage 1 (`rw_encoder`) | Stage 2 (`subgraph_encoder`) |
|---|---|---|
| Sequence axis | `K` walk steps | `P` pattern tokens |
| Batch axis | `P·N` walk instances | `N` node slots |
| Input projection | Linear `d_in → H` | none (tokens already in `H`) |
| Layer style | post-LN via `nn.TransformerEncoder` | pre-norm + explicit outer residual |
| Output | tuple `(start_emb, agg_emb)` | sequence `[N, P, H]` |
| Consumed as | node emb (mean over `P`) / stage-2 input | subgraph emb (mean over `P`) |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L141-L221), [encoder.py](spaGFM/stRoamer/models/encoder.py#L34-L78)

## Pretraining Flow Through the Cascade

In `pretrain()`, the cascade runs twice — once through the frozen EMA teacher and once through the augmented student. The teacher path runs the full two stages on clean data (`online_rw_encoder → feature_gather → online_subgraph_encoder`) under `torch.no_grad()` and detaches the result as the reconstruction target. The student path applies augmentation (`mask_feature` zeroing rows/columns of `graph.x`, `mask_patterns` corrupting walk indices with `-1` or random cells), encodes only the `n_visible_rw` visible walks through both stages, then appends `masked_rw_count` copies of a learned `mask_token` along the pattern axis, restores the original walk ordering via the precomputed `unshuffle_idx`, and passes the completed sequence through `subgraph_decoder` and a linear head. The L1/L2 loss is computed **only at masked pattern positions** against the teacher target, with optional variance/covariance regularization on the mean-pooled instance embedding to prevent representation collapse.

```mermaid
flowchart LR
    A["forward(graph, nodes)"] --> B{"self.mode"}
    B -->|"pretrain / adaptation"| C["pretrain()"]
    C --> T["Teacher: online_rw_encoder → online_subgraph_encoder (no_grad, EMA weights)"]
    C --> S["Student: augment → rw_encoder(visible) → subgraph_encoder → +mask tokens → decoder"]
    T --> L["L1/L2 on masked pattern positions<br/>+ variance/covariance regularizers"]
    S --> L
    B -->|"inference"| D["inference(): node_emb + subgraph_emb"]
```

The full loss formulation, mask ratios, and shuffle/unshuffle mechanics are documented in [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective); the EMA teacher update cadence (`ema_update_every`, `ema_alpha`) belongs to [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization).

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L118-L197), [training_func.py](spaGFM/stRoamer/utils/training_func.py#L4-L85), [train.py](spaGFM/stRoamer/training/train.py#L22-L39)

## Inference Flow: Two Embeddings Per Cell

At inference the decoder, mask tokens, and teacher branch are bypassed entirely; `mode='inference'` routes `forward()` to `inference()`, which runs only the two student encoders and returns both embedding families. The `inference.py` driver reconstructs the model from the checkpoint's stored `params`, validates that the pattern tensor is 3-D and node-count-matched, then iterates over node slots in batches — slicing `pattern[:, cur_nodes, :]` so each batch is a `[P, batch, K]` sub-block. Outputs are attached to AnnData as `adata.obsm['X_node_emb_wl_{L}']` and `adata.obsm['X_subgraph_emb_wl_{L}']`, keyed by walk length, and consumed downstream (e.g., KNN label transfer in the zero-shot tutorial).

| Aspect | Pretraining | Inference |
|---|---|---|
| Encoders executed | student + EMA teacher pair + decoder | `rw_encoder` + `subgraph_encoder` only |
| Walks encoded | `n_visible_rw` visible (student) / all `P` (teacher) | all `P` walks |
| Augmentation | feature + pattern masking | none |
| Outputs | loss + `subgraph_instance_emb` | `(node_emb [N, H], subgraph_emb [N, H])` |
| Precision context | AMP autocast per `params['use_amp']` | AMP optional; fp32 mean-pooling upcasts retained |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L199-L229), [inference.py](spaGFM/stRoamer/inference/inference.py#L46-L76), [run_inference.py](spaGFM/stRoamer/inference/run_inference.py#L118-L149), [tutorials/01_zeroshot_inference.ipynb](tutorials/01_zeroshot_inference.ipynb#L200-L437)

## Reuse in Fine-Tuning: Frozen Stage 1, Configurable Stage 2

`stRoamer_ft` subclasses `stRoamer` and reloads the pretrained weights by replaying the checkpoint's original `params` through `super().__init__()`, guaranteeing architectural identity with the pretraining configuration. The fine-tuning policy is asymmetric by design: **the `rw_encoder` is always frozen and forced to `eval()`**, while the `subgraph_encoder` is trainable or frozen according to `ft_params['frozen_backbone']` (also switched to `eval()` when frozen). Because Stage 1 is frozen, its `duo_embedding` outputs are computed once per forward; Stage 2 then optionally prepends a learned CLS token to the `[N, P, H]` token sequence before encoding. Pooling over the (unordered) pattern-token set is selected via `subgraph_pooling` — `cls` (CLS token when backbone is trainable), `mean`, or `attn` (a learned `Linear(H, 1)` softmax-weighted sum) — followed by an MLP head mapping `H → output_dim`. The pooling-strategy trade-offs and head configurations are detailed in [Fine-Tuning Heads and Pooling Strategies](16-fine-tuning-heads-and-pooling-strategies).

> [!TIP]
> The frozen-backbone contract matters beyond gradient flow: `stRoamer_ft` puts a frozen `subgraph_encoder` in `eval()` mode, disabling its per-layer dropout — without this, a "frozen" backbone would still inject stochastic noise into downstream embeddings. The pre-norm + outer-residual layer variant means `requires_grad=False` alone would not have been sufficient for determinism.

Sources: [stRoamer_ft.py](spaGFM/stRoamer/models/stRoamer_ft.py#L10-L99)

## Shape and Complexity Reference

For advanced users planning memory budgets, the cascade's cost decomposes cleanly. Stage 1 attention is quadratic in walk length `K` across `P·N` sequences; Stage 2 attention is quadratic in `P` across `N` sequences; both are linear in `H` per token through the FFN (`4H`). Increasing `walk_length` therefore scales only Stage 1 (quadratically in `K`, linearly in the token count fed to Stage 1), while increasing `n_total_rw` scales both stages' token volume and Stage 2's sequence length quadratically. All reductions (Stage 1 `agg_emb` mean, node/subgraph instance means, EMA updates) are explicitly upcast to fp32 to remain stable under `--amp_dtype bfloat16`, the setting exercised in the distributed pretraining pipeline described in [Distributed Pretraining and Mixed Precision](15-distributed-pretraining-and-mixed-precision).

| Tensor | Shape | Produced by |
|---|---|---|
| Pattern indices | `[P, N, K]`, `K = walk_length + 1` | sampler / train loop |
| Gathered walk features | `[P·N, K, d_in]` | `feature_gather` |
| Stage 1 outputs | `start_emb [P·N, H]`, `agg_emb [P·N, H]` | `rw_encoder` (duo) |
| Stage 2 input | `[N, P, H]` | view + `transpose(0,1)` |
| Stage 2 output | `[N, P, H]` | `subgraph_encoder` |
| Node / subgraph embeddings | `[N, H]` / `[N, H]` | fp32 means over `P` |

Sources: [stRoamer.py](spaGFM/stRoamer/models/stRoamer.py#L118-L221), [encoder.py](spaGFM/stRoamer/models/encoder.py#L60-L78), [train.py](spaGFM/stRoamer/training/train.py#L55-L64)

## Where to Go Next

The dual-encoder cascade documented here sits between two data-side and two objective-side pages: upstream, [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization), [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion), and [Random Walk Pattern Sampling](13-random-walk-pattern-sampling) explain how the `[P, N, K]` pattern tensor is produced; downstream, [Masked Reconstruction Pretraining Objective](9-masked-reconstruction-pretraining-objective) and [Student-Teacher EMA and Regularization](10-student-teacher-ema-and-regularization) formalize how the cascade is trained, while [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction) covers the inference path in operational depth. For hands-on usage of the resulting embeddings, continue with the [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial) or [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial).
