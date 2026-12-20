

The transformer encoder is the computational backbone of GET, transforming region-level embeddings into context-aware representations through stacked self-attention blocks. It implements a pre-norm Vision Transformer (ViT) architecture with two critical enhancements for genomics: **Flash Attention** for memory-efficient long-range attention, and **stochastic depth with LayerScale** for stable deep training. The encoder operates on sequences of genomic region embeddings—each representing a regulatory element—enabling cross-region information flow that captures chromatin domain structure and long-range regulatory interactions.

## Architectural Overview

The encoder follows a layered composition pattern: `GETTransformer` orchestrates a stack of `Block` modules, each containing a multi-head self-attention sub-layer (`Attention` or `Attention_Flash`) and a feed-forward MLP sub-layer, wrapped in pre-norm residual connections with optional LayerScale and stochastic depth. This design is rooted in the ViT architecture adapted for genomic sequences rather than image patches.

```mermaid
graph TD
    subgraph GETTransformer
        direction TB
        X_IN["Input: (B, N, C)"] --> Block_0
        Block_0 --> Block_1
        Block_1 --> Block_Dots["..."]
        Block_Dots --> Block_N["Block L-1"]
        Block_N --> FinalNorm["Final LayerNorm"]
        FinalNorm --> X_OUT["Output: (B, N, C)"]
    end

    subgraph Block
        direction TB
        BX["x"] --> LN1["LayerNorm"]
        LN1 --> ATTN["Multi-Head Attention"]
        ATTN --> DPS1["DropPath"]
        DPS1 --> RES1["Residual Add"]
        RES1 --> LN2["LayerNorm"]
        LN2 --> MLP["MLP (expand → GELU → project)"]
        MLP --> DPS2["DropPath"]
        DPS2 --> RES2["Residual Add"]
        RES2 --> BOUT["x out"]
    end

    subgraph Attention_Path["Standard Attention Path"]
        direction LR
        QKV["QKV Linear"] --> RESHAPE["Reshape (B,N,3,H,D)"]
        RESHAPE --> SPLIT["Split Q, K, V"]
        SPLIT --> SCALE["Scale Q"]
        SCALE --> MATMUL["Q @ Kᵀ"]
        MATMUL --> MASK["Mask + Bias"]
        MASK --> SOFTMAX["Softmax"]
        SOFTMAX --> DROPOUT["Attention Dropout"]
        DROPOUT --> OUTPROJ["@ V → Project"]
    end

    subgraph Flash_Path["Flash Attention Path"]
        direction LR
        QKV_F["QKV Linear"] --> RESHAPE_F["Reshape (B,N,3,H,D)"]
        RESHAPE_F --> FLASH["flash_attn_qkvpacked_func"]
        FLASH --> PROJ_F["Output Projection"]
    end

    Block_0 -.->|"flash_attn=False"| Attention_Path
    Block_0 -.->|"flash_attn=True"| Flash_Path
```

Sources: [transformer.py](get_model/model/transformer.py#L1-L258), [model.py](get_model/model/model.py#L114-L123)

## Multi-Head Self-Attention: Standard and Flash Variants

The attention mechanism is implemented in two parallel classes that share an identical constructor interface but differ in their forward computation path. The `flash_attn` boolean flag in each `Block` determines which variant is instantiated—a design choice that allows zero-code-change switching between standard and Flash Attention at configuration time.

### QKV Projection and Bias Design

Both variants project the input into a fused QKV tensor via a single `nn.Linear(dim, all_head_dim * 3, bias=False)` layer. When `qkv_bias=True`, learnable biases are applied asymmetrically: `q_bias` and `v_bias` are added to the query and value projections respectively, while the key projection receives a **zero bias**. This pattern—omitting key bias while retaining query and value biases—follows empirical observations from ViT-like architectures that key bias contributes negligibly to model quality while adding parameter overhead.

The fused bias vector is constructed by concatenating `[q_bias, zeros_like(v_bias), v_bias]` and applied via `F.linear(input=x, weight=self.qkv.weight, bias=qkv_bias)`, ensuring a single matmul rather than three separate projections. The QKV tensor is then reshaped to `(B, N, 3, num_heads, head_dim)` and permuted or consumed depending on the attention path.

| Parameter | Standard `Attention` | Flash `Attention_Flash` |
|---|---|---|
| QKV projection | Fused linear + manual bias | Fused linear + manual bias |
| QKV reshape | `(B,N,3,H,D)` → permute to `(3,B,H,N,D)` | `(B,N,3,H,D)` — no permute |
| Scale application | Manual: `q * scale` then `Q @ Kᵀ` | Passed as `softmax_scale` to flash func |
| Attention mask | ✅ Supported (1D/2D, auto-broadcast) | ❌ Not yet implemented (TODO) |
| Attention bias | ✅ Supported (1D/2D/3D, auto-broadcast) | ❌ Not supported |
| Attention weights returned | ✅ Full attention map | `None` (not materialized) |
| Memory complexity | O(N²) | O(N) (tiling-based) |
| Dtype handling | Manual mask value selection per dtype | Handled internally by flash_attn |

> [!TIP]
> When `flash_attn=True`, the `forward` method returns `None` for the attention weights. This means attention visualization and interpretation workflows (e.g., [Interpretation via Jacobian Analysis](10-interpretation-via-jacobian-analysis)) must use the standard attention path. Always set `flash_attn: false` in your config when attention maps are needed.

Sources: [transformer.py](get_model/model/transformer.py#L15-L151)

### Standard Attention: Mask and Bias Mechanics

The standard `Attention` class supports two distinct modifiers to the attention score matrix: **attention masks** and **attention biases**. These serve fundamentally different purposes in the GET architecture.

**Attention masks** are boolean tensors applied via `masked_fill` with a large negative value (`-65504` across float16, float32, and bfloat16). They hard-zero positions in the softmax, typically used for `padding_mask` to prevent attending to padded regions in variable-length genomic sequences. The mask is auto-broadcast: a 1D mask of shape `(N,)` is expanded to `(1,1,1,N)`, and a 2D mask of shape `(B,N)` becomes `(B,1,1,N)`, where the last dimension must match the sequence length.

**Attention biases** are additive float tensors applied before softmax via `attn = attn + attention_bias`. They provide soft, differentiable influence over attention patterns—used for incorporating positional priors or distance-based contact signals. The bias auto-broadcasts across dimensions: 1D → `(1,1,1,N)`, 2D → `(B,1,1,N)`, 3D → `(B,1,N,N)`, 4D → `(B,H,N,N)`.

The scale factor defaults to `head_dim ** -0.5` (the standard scaled dot-product attention scaling) but can be overridden via `qk_scale` for experimental configurations.

Sources: [transformer.py](get_model/model/transformer.py#L46-L99)

### Flash Attention: IO-Aware Tiling

The `Attention_Flash` class delegates all attention computation to `flash_attn_qkvpacked_func` from the [flash-attn](https://github.com/Dao-AILab/flash-attention) library. The QKV tensor is kept in its native `(B, N, 3, num_heads, head_dim)` layout—**no permutation is needed**—because the flash-attn kernel expects packed QKV in this exact format. The `softmax_scale` parameter is passed directly, and the kernel handles all internal tiling, recomputation, and memory management.

The critical trade-off is that Flash Attention does not materialize the N×N attention matrix, which eliminates the O(N²) memory bottleneck but makes attention masking impossible in the current implementation (noted as a TODO in the source). For GET's pretraining and fine-tuning workflows where `padding_mask` is used, this means the standard attention path may be required unless padding is handled at the data level.

```python
# The graceful degradation pattern for Flash Attention availability
try:
    from flash_attn import flash_attn_qkvpacked_func
except ImportError:
    flash_attn_qkvpacked_func = None
```

When `flash_attn_qkvpacked_func` is `None` and `flash_attn=True` is configured, a runtime `TypeError` will occur at forward time. The system does not auto-fallback—this is an explicit design choice ensuring the user is aware of the attention mode being used.

Sources: [transformer.py](get_model/model/transformer.py#L9-L12), [transformer.py](get_model/model/transformer.py#L133-L150)

## Transformer Block: Pre-Norm Residuals with LayerScale

The `Block` module implements a pre-norm transformer block with two enhancements beyond the standard architecture: **LayerScale** for training stability at depth, and **stochastic depth** (DropPath) for regularization.

### Pre-Norm Residual Structure

Both the attention and MLP sub-layers follow the pattern: `x = x + sublayer(norm(x))`. LayerNorm is applied **before** each sub-layer (pre-norm), which is critical for training stability in deep transformer encoders. GET's default configuration uses 12 layers with `embed_dim=768`, matching the depth-to-width ratio proven effective in ViT-Base architectures.

### LayerScale

When `init_values > 0` (the default in `GETTransformer` can be set via `init_values` parameter), two learnable per-dimension scaling vectors `gamma_1` and `gamma_2` are initialized to `init_values * ones(dim)`. The residual connections become:

```
x = x + drop_path(gamma_1 * attn(norm1(x)))
x = x + drop_path(gamma_2 * mlp(norm2(x)))
```

This technique—originating from *Going deeper with Image Transformers* (Touvron et al., 2021)—prevents early training dynamics from being dominated by the residual path by starting with near-zero contributions from each sub-layer. The small initial values (`0.001` is typical) allow the network to gradually learn to leverage attention and MLP features, which is especially important when stacking 12+ layers. When `init_values=0`, LayerScale is disabled and the block falls back to standard residual connections.

### Stochastic Depth (DropPath)

Each block applies `DropPath` to both sub-layer outputs with a per-block drop probability that linearly increases from 0 to `drop_path_rate` across layers. The linear schedule is computed as `torch.linspace(0, drop_path_rate, num_layers)`, meaning earlier blocks are rarely dropped while later blocks experience higher drop rates. This creates an implicit ensemble effect during training and acts as a strong regularizer. At inference, DropPath is disabled automatically.

### MLP Sub-Layer

The feed-forward network expands the hidden dimension by `mlp_ratio` (default 4.0, yielding `768 → 3072 → 768`), applies GELU activation, and uses a single dropout on the output. Notably, the intermediate dropout (`drop1`) is **commented out** in the implementation, leaving only the post-projection dropout active—a common pattern in modern transformer implementations.

Sources: [transformer.py](get_model/model/transformer.py#L153-L258)

## GETTransformer Encoder Stack

The `GETTransformer` class assembles `num_layers` `Block` instances into a sequential encoder with shared initialization and optional mean pooling.

### Stochastic Depth Schedule

The drop path rate for each layer follows a linear decay schedule:

```python
dpr = [x.item() for x in torch.linspace(0, drop_path_rate, num_layers)]
# For 12 layers with drop_path_rate=0.1:
# [0.0, 0.009, 0.018, ..., 0.091, 0.1]
```

This ensures that early layers—which extract foundational motif patterns—are preserved, while later layers—which refine contextual representations—bear the regularization burden.

### Weight Initialization

The `_init_weights` method applies truncated normal initialization (`std=0.02`) to all `nn.Linear` weights and zero-initializes biases. LayerNorm weights are set to 1.0 and biases to 0.0. This initialization scheme is consistent with the original ViT and BERT training recipes, and is applied recursively via `self.apply(self._init_weights)`.

### Output Normalization: Dual Mode

The encoder supports two output normalization strategies controlled by `use_mean_pooling`:

| Mode | Final Norm | `fc_norm` | Output Shape |
|---|---|---|---|
| `use_mean_pooling=False` (default) | `LayerNorm(embed_dim)` | `None` | `(B, N, C)` — per-region embeddings |
| `use_mean_pooling=True` | `Identity()` | `LayerNorm(embed_dim)` | `(B, C)` — single sequence embedding |

When `use_mean_pooling=False`, the final `LayerNorm` is applied to the full sequence, preserving per-region representations needed for downstream prediction heads. When `use_mean_pooling=True`, a mean over the sequence dimension is computed followed by a separate `fc_norm`, producing a single vector per sequence—useful for sequence-level classification tasks.

### Forward Pass and Attention Collection

The forward method iterates through all blocks, optionally collecting attention maps from each layer when `return_attns=True`. This is the mechanism that enables attention visualization and interpretation workflows:

```python
def forward(self, x, mask=None, return_attns=False, bias=None):
    attn_output = [] if return_attns else None
    for blk in self.blocks:
        x, attn = blk(x, mask, bias)
        if return_attns:
            attn_output.append(attn)
    x = self.norm(x)
    if self.fc_norm is not None:
        x = self.fc_norm(x.mean(1))
    return x, attn_output
```

> [!TIP]
> The `mask` parameter in `GETTransformer.forward` is passed as `attention_mask` to each `Block`, which in turn passes it to the `Attention` module. This is distinct from the `loss_mask` used during pretraining (which controls which regions are masked for prediction). The `mask` here controls which positions are visible to attention—typically derived from `padding_mask` in the batch data.

Sources: [transformer.py](get_model/model/transformer.py#L301-L367)

## Encoder Configuration Reference

The `EncoderConfig` dataclass defines all tunable parameters for the transformer encoder, instantiated by Hydra from YAML configuration files.

| Parameter | Type | Default (YAML) | Description |
|---|---|---|---|
| `embed_dim` | int | 768 | Dimension of region embeddings and attention |
| `num_heads` | int | 12 | Number of attention heads (head_dim = 768/12 = 64) |
| `num_layers` | int | 12 | Number of transformer blocks |
| `drop_path_rate` | float | 0.1 | Max stochastic depth rate (linear schedule) |
| `drop_rate` | float | 0 | MLP dropout rate |
| `attn_drop_rate` | float | 0 | Attention dropout rate |
| `use_mean_pooling` | bool | false | Whether to mean-pool output to single vector |
| `flash_attn` | bool | false | Whether to use Flash Attention (requires flash-attn) |

### Default Architecture: 768-12-12

The default configuration mirrors ViT-Base: 768-dimensional embeddings, 12 heads (64 per head), and 12 layers. This yields approximately 86M parameters in the encoder alone. The head dimension of 64 is a well-established sweet spot for attention quality—large enough for expressive key-query matching, small enough to avoid per-head overfitting.

### Flash Attention Activation

To enable Flash Attention, set `flash_attn: true` in the model YAML under `encoder`:

```yaml
encoder:
  num_heads: 12
  embed_dim: 768
  num_layers: 12
  drop_path_rate: 0.1
  drop_rate: 0
  attn_drop_rate: 0
  use_mean_pooling: false
  flash_attn: true  # Enable Flash Attention
```

The `flash_attn` flag propagates from the model-level config through `EncoderConfig` to each `Block` constructor, which conditionally instantiates `Attention_Flash` instead of `Attention`.

Sources: [model.py](get_model/model/model.py#L114-L123), [GETRegionFinetune.yaml](get_model/config/model/GETRegionFinetune.yaml#L17-L25), [GETRegionPretrain.yaml](get_model/config/model/GETRegionPretrain.yaml#L16-L24)

## Contact Map Variants: Distance Map Fusion

The `GETTransformer` base class has three specialized subclasses that integrate genomic distance information into the transformer's representations. These variants are used for Hi-C and contact map prediction tasks documented in [Hi-C and Contact Map Prediction](18-hi-c-and-contact-map-prediction).

### GETTransformerWithContactMap (Layerwise Fusion)

This variant fuses pairwise region embeddings with a distance map at **every transformer layer**. After each block's forward pass, an outer sum `x[:, 1:].unsqueeze(2) + x[:, :-1].unsqueeze(1)` computes a pairwise representation that is added to the distance map. The `.detach()` call on the outer sum prevents backpropagation from the distance map pathway into the primary embeddings—gradient flow through the distance map is intentionally one-directional. The distance map is incrementally refined across layers via `distance_map = distance_map + outer_sum / len(self.blocks)`, where the division by layer count normalizes contributions.

### GETTransformerWithContactMapOE (Output-Only Fusion)

This variant defers all pairwise computation to **after** the final layer, computing the outer sum once on the final normalized output. It additionally concatenates the raw distance map as an extra feature channel to the pairwise representation via `torch.cat([distance_map.unsqueeze(3), outer_sum], dim=3)`, creating a richer input for downstream contact map prediction heads.

### GETTransformerWithContactMapAxial (Axial Attention Fusion)

This most sophisticated variant interleaves standard transformer blocks with `PairedBlock` modules that apply **axial attention** on the 2D distance/contact map representation. Every second transformer block (at even indices) triggers a pairwise outer sum update and an axial attention step, creating a co-evolution between the 1D sequence representation and the 2D contact map. The number of `PairedBlock` instances is `num_layers // 3`.

| Variant | Fusion Frequency | Gradient Stop | Extra Modules | Use Case |
|---|---|---|---|---|
| `GETTransformerWithContactMap` | Every layer | ✅ `.detach()` | None | Joint exp+Hi-C training |
| `GETTransformerWithContactMapOE` | After final layer only | ❌ | None | Hi-C only prediction |
| `GETTransformerWithContactMapAxial` | Every 2nd layer | ✅ `.detach()` | `PairedBlock` (axial attn) | High-resolution contact maps |

Sources: [transformer.py](get_model/model/transformer.py#L370-L568)

## Integration with the Full GET Pipeline

The transformer encoder sits between the region embedding layer and the task-specific prediction heads in the GET architecture. Its role is to contextualize per-region embeddings with cross-regional information. The data flow is:

1. **Input**: Region embeddings from [Region Embedding and ATAC Attention](5-region-embedding-and-atac-attention), shape `(B, N, embed_dim)`
2. **Optional masking**: Mask tokens replace selected region embeddings during [Pretraining with Masked Prediction](8-pretraining-with-masked-prediction)
3. **Encoding**: `GETTransformer` processes the sequence, with `padding_mask` controlling attention visibility
4. **Output**: Contextualized region representations, shape `(B, N, embed_dim)`, passed to [Task-Specific Prediction Heads](7-task-specific-prediction-heads)

The encoder is instantiated in every GET model variant via `self.encoder = GETTransformer(**cfg.encoder)`, making it the single shared computational core across pretraining, fine-tuning, and specialized prediction tasks. The `GETTransformerWithContactMap` variants are used exclusively in models that predict Hi-C contact maps, such as `GETRegionFinetuneExpHiCABC` and `GETRegionFinetuneHiCOE`.

Sources: [model.py](get_model/model/model.py#L316-L352), [model.py](get_model/model/model.py#L400-L430), [model.py](get_model/model/model.py#L822-L872)

## Performance and Memory Considerations

Flash Attention provides the most significant benefits when sequence length `N` is large. In GET's region-level architecture, `N` typically ranges from 200–900 regions per sample, yielding attention matrices of 40K–810K elements per head. While not as extreme as token-level language model scales, this is sufficient for Flash Attention to deliver meaningful memory savings—especially during pretraining where batch sizes are constrained by GPU memory.

The standard attention path should be preferred when: (1) attention visualization is required, (2) custom attention masks or biases are needed, or (3) the `flash-attn` package is not available. The Flash Attention path should be preferred when: (1) training large models with long sequences, (2) memory is the primary bottleneck, or (3) no attention interpretation is needed.

For further exploration of how the encoder's outputs feed into specific tasks, see [Task-Specific Prediction Heads](7-task-specific-prediction-heads). For configuration details, consult [Model Config YAML Reference](14-model-config-yaml-reference).