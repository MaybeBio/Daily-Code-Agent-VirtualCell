

This page dissects the **Stage 2 inter-cell modeling engine** of BrainBeacon: the `OmicsFormer` model's encoder stack and its attention backends. The encoder's job is to transform a set of per-cell token embeddings into context-aware cell representations through self-attention across cells. BrainBeacon ships four interchangeable attention kernels — with **Flowformer** as the production default — selected through a single `enc_mod` switch. You will learn the dispatch architecture, the mathematical machinery of flow-based linear attention, how the encoder integrates with prior-knowledge embeddings and positional encodings, and the exact Stage 2 configuration that wires it all together.

## Architectural Role: Where the Encoder Sits in Stage 2

`OmicsFormer` (defined in `brainbeacon/bbcellformer/model/cellformer.py`, explicitly noted as *modified from CellPLM*) is the Stage 2 model class. Its `__init__` wires the encoder via a single factory call: `self.encoder = setup_encoder(enc_mod, enc_hid, enc_layers, model_dropout, activation, norm, enc_head)`. Everything downstream — the latent VAE, decoder, and objectives — operates on the encoder's output hidden state `x_dict['h']`. This makes the encoder the *pivotal transformation* between cell tokenization and latent-space abstraction.

The critical semantic detail is what the encoder's sequence dimension represents. In the production configuration (`mask_type: 'hidden'`), each cell is a token: the model projects the Stage 1 **BrainBeacon prior embedding** (`bb_emb`, shape `[B, enc_hid]`) into the encoder width, treats the `B` cells of a spatial patch as a token sequence, and lets the encoder attend *across cells*. This is precisely what distinguishes Stage 2 (inter-cell) from Stage 1 (intra-cell, gene-token modeling).

```mermaid
flowchart TD
    A["bb_emb<br/>(Stage 1 prior embedding, [B, D_bb])"] --> B["linear_bb projection<br/>→ [B, enc_hid]"]
    B --> C{"use_hidden_pe?"}
    C -- "yes" --> D["h ← bb_emb + pe_weight · PE"]
    C -- "no" --> D
    D --> E["bb_norm (LayerNorm)"]
    E --> F["HiddenMaskBuilder.apply_mask<br/>(node/feature masking)"]
    F --> G["TransformerEncoder<br/>enc_layers × FlowformerLayer"]
    G --> H["base0 / base1 anchors<br/>(detached, layer 1)"]
    G --> I["pre_latent_norm"]
    I --> J["Latent VAE → decoder / objectives"]

    style G fill:#e8f0fe,stroke:#1a73e8,stroke-width:2px
```

The diagram's prerequisite: a *token* here means one cell's embedding vector, not a gene. The masking step and the VAE/decoder tail are owned by other pages — see [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling) and [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives) respectively.

Sources: [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L13-L51), [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L113-L148), [stage2_config.py](/brainbeacon/configs/stage2_config.py#L1-L22)

## TransformerEncoder: A Dispatching Backbone

The encoder module (`brainbeacon/bbcellformer/encoder/transformer.py`) is deliberately thin — a **dispatcher plus a stack**, not a bespoke architecture. Its `__init__` maps the `model_type` string to a concrete layer class: `'cosformer'` → `CosformerLayer`, `'performer'` → `PerformerLayer`, `'transformer'` → `VanillaTransformerLayer`, `'flowformer'` → `FlowformerLayer`, raising `NotImplementedError` otherwise. It then instantiates `num_layers` identical copies of the selected layer, all sharing the same `embed_dim=num_hidden` and `num_heads=nhead`. There is no per-layer width scaling, no cross-attention, no encoder-decoder structure — just homogeneous self-attention blocks.

Two design decisions in the `forward` pass deserve attention. First, on the **first layer only**, the encoder captures two detached snapshots into `x_dict`: `base0` (the token states entering the encoder) and `base1` (the states after layer 1). Because they are `.detach()`ed, they act as gradient-free reference anchors that downstream training machinery can consume — a pattern inherited from the CellPLM lineage for auxiliary objectives. Second, the forward pass plumbs an `output_attentions` flag through every layer, collecting per-layer attention matrices into `att_list` and returning `{'hidden': h, 'attn': att_list}` when requested — though, as shown below, only one backend actually honors it.

| Component | Behavior |
|---|---|
| Layer selection | String switch on `model_type`; no registry, explicit `elif` chain |
| Stack shape | `num_layers` × identical layer, fixed `embed_dim` and heads |
| `base0` / `base1` | Detached input and post-layer-1 snapshots stored in `x_dict` on the first pass |
| Attention output | Optional per-layer attention list via `output_attentions=True` |
| Return contract | Always a dict with `'hidden'` key; `'attn'` added only when requested |

> [!TIP]
> The `TransformerEncoder.__init__` accepts a `norm` parameter but never uses it — and `setup_encoder` passes the config's `norm` with the argument line commented out (`# norm = norm`). This means the Stage 2 config's `"norm": "groupnorm"` does **not** reach the encoder layers; each attention layer silently falls back to its own constructor default (see the comparison table below). Expect LayerNorm inside the encoder even when the global config says groupnorm.

Sources: [transformer.py](/brainbeacon/bbcellformer/encoder/transformer.py#L7-L39), [transformer.py](/brainbeacon/bbcellformer/encoder/transformer.py#L40-L58), [__init__.py](/brainbeacon/bbcellformer/encoder/__init__.py#L5-L37)

Beyond the transformer path, `setup_encoder` also routes `'mlp'` → `MLPEncoder`, `'resmlp'` → `ResMLPEncoder`, and `'none'` → `NullEncoder` (a pure identity over `x_dict['h']`). The MLP variants are residual networks — `MLPEncoder` adds each block's output back to the running state, while `ResMLPEncoder` requires ≥2 layers and concatenates all intermediate states before a final projection. They exist as ablation baselines: they strip away attention entirely, letting you measure what inter-cell attention actually contributes.

Sources: [__init__.py](/brainbeacon/bbcellformer/encoder/__init__.py#L17-L45), [mlp.py](/brainbeacon/bbcellformer/encoder/mlp.py#L5-L30), [mlp.py](/brainbeacon/bbcellformer/encoder/mlp.py#L32-L50)

## Flowformer Layers: Conservation-Flow Linear Attention

The production backend is `FlowformerLayer` in `brainbeacon/bbcellformer/layer/flowformer.py` — a pre-norm transformer block whose self-attention is replaced by **Flow-Attention**, an attention formulation that treats attention as a *flow conservation problem* (source/sink dynamics) rather than a softmax normalization problem. The block follows the modern pre-norm recipe: `x = x + SA(Norm1(x))` then `x = x + FFN(Norm2(x))`, with the feed-forward network expanding to `embed_dim × 2` through GELU.

The Flow-Attention pipeline has five stages, and its defining property is that **no `[L, S]` attention matrix is ever materialized** — every step contracts over the head dimension `d`, giving linear complexity in sequence length:

```mermaid
flowchart LR
    X["x [B, L, D]"] --> P["1. Q/K/V projections<br/>+ multi-head split"]
    P --> K["2. Sigmoid kernel<br/>(non-negative projection)"]
    K --> F1["3a. Incoming flow<br/>1 / (q · Σk)"]
    K --> F2["3b. Outgoing flow<br/>1 / (k · Σq)"]
    F1 --> F3["3c. Conservation refine<br/>clamp to [-1, 1]"]
    F2 --> F3
    F3 --> F4["4a. Allocation<br/>σ(conserved_sink · L/S)"]
    F3 --> F5["4b. Competition<br/>softmax(conserved_source) · S"]
    F4 --> F6["5. O(L·D) dot product<br/>kv first, then q·kv"]
    F5 --> F6
    F6 --> O["Out projection + dropout"]
```

Reading the implementation against this diagram: the sigmoid kernel (`torch.sigmoid`) guarantees non-negative queries and keys, which is what gives the flow quantities physical meaning. *Incoming flow* (`sink_incoming = 1/(q·Σk)`) measures how much information a query position attracts from the whole sequence; *outgoing flow* (`source_outgoing = 1/(k·Σq)`) measures how much a key position emits. The conservation-refinement step then computes `conserved_sink` and `conserved_source` — per-position scalars refined against the flow-weighted aggregates — with an explicit `clamp(-1, 1)` for numerical stability. Finally, the two conservation signals play complementary roles: **allocation** (`sink_allocation`, a sigmoid) scales how much each query position *accepts* from the flow, while **competition** (`source_competition`, a softmax over positions scaled by sequence length `S`) determines how much each value *wins* the right to contribute. The output is the standard einsum product `q·(kᵀv)` — first `kv = einsum("nhld,nhlm->nhdm")`, then `qkv = einsum("nhld,nhdm->nhlm")` — which is **O(L·d·m) instead of O(L·S·d)**: with `max_batch_size` at 2000 cells per patch, avoiding a 2000×2000 matrix per head is the difference between scaling with patch size and quadratically exploding.

The module also ships a causal twin, `Flow_Attention_Causal`, which replaces the global sums with cumulative sums (`cumsum` over the sequence axis) and normalizes by position index, enabling autoregressive-style masking with the same linear-cost machinery. `FlowformerLayer` selects between them via its `causal` constructor flag (default `False`).

Sources: [flowformer.py](/brainbeacon/bbcellformer/layer/flowformer.py#L9-L71), [flowformer.py](/brainbeacon/bbcellformer/layer/flowformer.py#L74-L141), [flowformer.py](/brainbeacon/bbcellformer/layer/flowformer.py#L144-L184)

A subtle implementation detail: `FlowformerLayer._sa_block` calls `x.unsqueeze(0)` before attention, because the encoder passes token tensors of shape `[L, D]` and Flow-Attention expects an explicit batch axis `[B, L, D]` — with `B=1` here. The same trick appears in every backend, each matching its own tensor convention. Also note the constructor defaults: `norm='layernorm'`, `norm_first=True`, `dropout=0.0` — these are what actually govern the production encoder, per the normalization caveat above.

Sources: [flowformer.py](/brainbeacon/bbcellformer/layer/flowformer.py#L171-L184)

## The Attention Kernel Family: Four Interchangeable Backends

Because `TransformerEncoder` treats attention backends as drop-in replacements, understanding the family is key to configuring and ablating the model. All four implement the same abstract contract (`AbstractTrasnformerLayer`: `forward(x, attn_mask, output_attentions)`) and share the pre-norm residual skeleton, differing only in the kernel and in whether they can expose attention maps.

| `model_type` | Layer class | Attention kernel | Matrix materialized | `output_attentions` | Internal norm default |
|---|---|---|---|---|---|
| `flowformer` | `FlowformerLayer` | Sigmoid kernel + flow conservation (allocation/competition) | No — O(L·D) | ✗ (assert fails) | `layernorm` |
| `performer` | `PerformerLayer` | FAVOR+ softmax kernel via orthogonal random features | No — linear attention | ✓ (identity-value trick) | `rmsnorm` |
| `cosformer` | `CosformerLayer` | `act(q)·act(k)` + sin/cos index re-weighting | Yes — explicit `bmm(q_, k_.T)` then row-normalized | ✗ (assert fails) | `layernorm` |
| `transformer` | `VanillaTransformerLayer` | Full softmax `MultiheadAttention` (torch), spectral-norm FFN linear | Yes — quadratic | ✗ (assert fails) | `layernorm` (asserted) |
| `mlp` / `resmlp` | `MLPEncoder` / `ResMLPEncoder` | None (residual MLP baseline) | — | — | config-passed |
| `none` | `NullEncoder` | None (identity passthrough) | — | — | — |

```mermaid
classDiagram
    class OmicsFormer {
        +encoder: setup_encoder(enc_mod, ...)
    }
    class TransformerEncoder {
        +layers: ModuleList
        +forward(x_dict, output_attentions)
    }
    class AbstractTrasnformerLayer {
        <<abstract>>
        +forward(x, attn_mask, output_attentions)
    }
    class FlowformerLayer
    class PerformerLayer
    class CosformerLayer
    class VanillaTransformerLayer
    OmicsFormer ..> TransformerEncoder : enc_mod dispatch
    TransformerEncoder o-- FlowformerLayer : "flowformer (production)"
    TransformerEncoder o-- PerformerLayer : performer
    TransformerEncoder o-- CosformerLayer : cosformer
    TransformerEncoder o-- VanillaTransformerLayer : transformer
    FlowformerLayer ..|> AbstractTrasnformerLayer
    PerformerLayer ..|> AbstractTrasnformerLayer
    CosformerLayer ..|> AbstractTrasnformerLayer
    VanillaTransformerLayer ..|> AbstractTrasnformerLayer
```

The Performer backend is the only one that supports attention extraction: `PerformerLayer` sets `support_output_attentions = True`, and its `FastAttention.forward` reconstructs an approximate attention matrix by feeding an identity matrix as values through the linear-attention kernel and averaging the absolute result across heads — an approximation, but sufficient for interpretability. The Vanilla variant is the most exotic in its details: its FFN uses a custom `Linear` layer with **spectral normalization** (power-iteration sigma tracking) and `RMSNorm` instead of LayerNorm, and it delegates to PyTorch's fused `TransformerEncoderLayer` fast path when conditions allow.

> [!TIP]
> Attention-map extraction through `OmicsFormer.forward(..., output_attentions=True)` **only works with `enc_mod: 'performer'`**. With the production `flowformer` setting, `FlowformerLayer.forward` raises an `AssertionError` on the first layer (the error message misleadingly says "Cosformer" — a copy-paste artifact). Any interpretability workflow must either switch the encoder to performer or harvest attention through a different route.

Sources: [performer.py](/brainbeacon/bbcellformer/layer/performer.py#L330-L503), [cosformer.py](/brainbeacon/bbcellformer/layer/cosformer.py#L180-L276), [transformer.py](/brainbeacon/bbcellformer/layer/transformer.py#L50-L62), [transformer.py](/brainbeacon/bbcellformer/layer/transformer.py#L198-L219), [__init__.py](/brainbeacon/bbcellformer/layer/__init__.py#L1-L4)

## Integration Points: Prior Embedding, PE, and Masking

`OmicsFormer.forward` has two encoder-feeding strategies, selected by `mask_type`, and they differ in *where* the prior embedding enters the pipeline. In the **hidden path** (production), the flow is: project `bb_emb` through `linear_bb` (a `nn.Linear` when `bb_emb_dim ≠ enc_hid`, else `Identity`), then — if `use_hidden_pe` — add `pe_weight × PE` computed by the embedder's PE encoder from the spatial/positional key in `x_dict` (with `cat_pe=True` explicitly rejected in this branch via `ValueError`). The projected-and-PE-enriched embedding is normalized by `bb_norm` (a plain `LayerNorm` in both `dsbn` branches), assigned as the initial `x_dict['h']`, and only then does `mask_model.apply_mask` perturb the token set before the encoder runs. The prior knowledge thus *initializes* the tokens; masking then forces the encoder to reconstruct masked cells from their unmasked neighbors.

In the **input path** (ablation), the order inverts: the embedder builds `h` from masked inputs, the encoder runs, and only afterward is the prior blended in: `x_dict['h'] = (1 - bb_weight) * x_dict['h'] + bb_weight * bb_emb` with a hardcoded `bb_weight = 0.5`. This is a late-fusion residual — the transformer's view and the prior's view get equal weight after encoding rather than the prior seeding the representation.

After either path, the encoder output passes through `pre_latent_norm` (a `PreLatentNorm('ln', enc_hid)` since `dsbn=False` in Stage 2) and into the latent VAE — the hand-off point documented in [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives). The `output_attentions` flag is honored end-to-end in the hidden path only: `encoder_attention` is captured from the encoder and attached to the returned dict as `out_dict['attention']`.

Sources: [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L103-L111), [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L113-L145), [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L147-L168)

## Production Configuration (Stage 2)

The Stage 2 config (`brainbeacon/configs/stage2_config.py`) fixes the encoder contract used by the released `bb_flowformer` model. The table below maps each encoder-relevant key to its effect:

| Config key | Value | Effect on the encoder |
|---|---|---|
| `enc_mod` | `"flowformer"` | Selects `FlowformerLayer` for all encoder layers |
| `enc_hid` | `1024` | Token width and `embed_dim` of every layer |
| `enc_layers` | `4` | Four stacked pre-norm Flowformer blocks |
| `enc_head` | *(unset → default)* | Falls back to `OmicsFormer.__init__` default `enc_head=8` → `head_dim=128` |
| `model_dropout` | `0.2` | Passed to each layer's attention dropout and FFN |
| `use_hidden_pe` / `pe_type` / `pe_weight` | `True` / `'sin'` / `1.0` | Adds sinusoidal PE to `bb_emb` tokens before encoding |
| `cat_pe` | `False` | Required — concatenation PE is rejected in the hidden branch |
| `mask_type` | `'hidden'` | Encoder consumes prior-embedding tokens; masking precedes encoding |
| `bb_weight` *(hardcoded)* | `0.5` | Only active in the input path's post-encoder blend |

Sources: [stage2_config.py](/brainbeacon/configs/stage2_config.py#L1-L22), [cellformer.py](/brainbeacon/bbcellformer/model/cellformer.py#L14-L22)

## Practical Notes and Pitfalls

Three verifiable behaviors most often surprise developers working on this subsystem. **Normalization bypass**: the config's `"norm": "groupnorm"` never reaches encoder layers (the argument is commented out in `setup_encoder`), so Flowformer blocks always run LayerNorm regardless of the global setting. **Attention extraction**: as covered above, only the performer backend can return attention maps; the other three assert-fail by design. **Anchors are not gradients**: `base0`/`base1` are detached snapshots — useful as fixed references for auxiliary losses or analysis, but they carry no gradient path back through the encoder.

When ablating the encoder itself, remember the MLP and null variants live in the same factory: setting `enc_mod: 'none'` skips attention entirely while preserving the prior-embedding token pipeline, which isolates the value of inter-cell attention from the value of the Stage 1 prior.

Sources: [__init__.py](/brainbeacon/bbcellformer/encoder/__init__.py#L5-L37), [transformer.py](/brainbeacon/bbcellformer/encoder/transformer.py#L45-L53), [flowformer.py](/brainbeacon/bbcellformer/layer/flowformer.py#L176-L184)

## Where to Go Next

The encoder is one stage of a longer pipeline. To understand what happens to its output, continue with [Latent VAE and Reconstruction Objectives](11-latent-vae-and-reconstruction-objectives); to see how the tokens fed to the encoder are masked and sampled from spatial neighborhoods, read [Spatial Masking and Patch Sampling](12-spatial-masking-and-patch-sampling). For how these attention maps are actually consumed in analysis, see [Interpretability Analysis](22-interpretability-analysis), and for the full parameter surface including `enc_mod`, consult [Configuration System Reference](19-configuration-system-reference).