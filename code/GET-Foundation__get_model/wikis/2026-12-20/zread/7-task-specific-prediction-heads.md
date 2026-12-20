

The GET model's prediction heads are modular output layers that transform shared encoder representations into task-specific predictions — from per-region gene expression to genome-wide chromatin contact maps. Each head is designed around the geometric structure of its target: scalar regression heads use compact linear or shallow MLP projections, while pairwise contact heads exploit outer-product operations that naturally produce N×N matrices from N-length sequence embeddings. This architectural symmetry between head design and output geometry is the central organizing principle of the GET prediction framework.

## Head Architecture Overview

The prediction heads form a layered taxonomy, ranging from simple linear projections for scalar targets to multi-stage Conv2D ResNets for structured matrix outputs. The diagram below captures how each head transforms the encoder's output into its target domain.

```mermaid
graph TD
    subgraph "Encoder Output"
        E["Region Embeddings<br/>(B, N, D)"]
    end

    subgraph "Scalar Heads"
        E --> EXP["ExpressionHead<br/>Linear(D→out_dim)"]
        E --> ATAC["ATACHead<br/>Linear→GELU→Drop→Linear→Drop"]
    end

    subgraph "Pairwise Heads"
        E --> OPM["OuterProductMean<br/>(B,N,D)→(B,N,N,C_z)"]
        OPM --> HIC["HiCHead<br/>Wraps OuterProductMean"]
    end

    subgraph "Contact Map Heads"
        DM["Fused Distance Map<br/>(B,C,N,N)"] --> CMH["ContactMapHead<br/>4-layer Conv2D ResNet"]
        DM --> DCH["DistanceContactHead<br/>3-layer Conv2D"]
    end

    subgraph "ChromBPNet Heads"
        MS["Motif Scanner Output"] --> CP["ConvPool<br/>DilatedConv Tower + Profile/Attpm Heads"]
    end

    EXP -->|"Softplus"| EXP_OUT["Expression<br/>(B, N, out_dim)"]
    ATAC -->|"Softplus"| ATAC_OUT["ATAC Signal<br/>(B, N, 1)"]
    HIC --> HIC_OUT["Contact Map<br/>(B, N, N, 1)"]
    CMH -->|"Softplus"| CMH_OUT["Refined Contact<br/>(B, N, N)"]
    DCH -->|"Softplus"| DCH_OUT["Baseline Contact<br/>(B, N, N)"]
    CP --> CP_OUT["aTPM + aProfile<br/>(B, R, 1) & (B, R, L)"]
```

Sources: [modules.py](get_model/model/modules.py#L211-L332), [model.py](get_model/model/model.py#L1-L50)

## ExpressionHead: Gene Expression Prediction

**ExpressionHead** is the simplest and most widely-used head in the GET framework. It projects each region's embedding directly to a scalar or low-dimensional expression output via a single linear transformation. The weight initialization follows a truncated normal distribution (std=0.02) with an additional multiplicative scaling of 0.001 on both weight and bias — a deliberate choice that starts the head near zero output, ensuring the pre-trained encoder representations dominate early training and preventing the randomly-initialized head from generating large destabilizing gradients.

An optional `use_atac` flag extends the input dimension by concatenating a per-region ATAC signal value, enabling the model to condition expression predictions on observed chromatin accessibility. When enabled, the linear layer accepts `embed_dim + 1` input features instead of `embed_dim`.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `embed_dim` | 768 | Input embedding dimension from the encoder |
| `output_dim` | 2 | Number of expression output values per region |
| `use_atac` | False | Whether to concatenate ATAC signal to input |

The forward path is: `x → Linear(embed_dim, output_dim)`. In model-level composition, the raw output is always passed through `nn.Softplus()` to enforce non-negativity — a critical constraint since expression values are inherently non-negative quantities.

```python
# ExpressionHead core (simplified)
class ExpressionHead(BaseModule):
    def __init__(self, cfg):
        if cfg.use_atac:
            self.head = nn.Linear(cfg.embed_dim + 1, cfg.output_dim)
        else:
            self.head = nn.Linear(cfg.embed_dim, cfg.output_dim)
        trunc_normal_(self.head.weight, std=.02)
        self.head.weight.data.mul_(0.001)  # near-zero init
        self.head.bias.data.mul_(0.001)

    def forward(self, x, atac=None):
        if self.use_atac:
            x = torch.cat([x, atac], dim=-1)
        return self.head(x)
```

Sources: [modules.py](get_model/model/modules.py#L211-L237), [model.py](get_model/model/model.py#L399-L448)

## ATACHead: Chromatin Accessibility Prediction

**ATACHead** adds depth over ExpressionHead with a two-layer MLP architecture featuring GELU activation and dropout regularization. This additional capacity is necessary because ATAC signal prediction — unlike expression — requires modeling per-position binary accessibility patterns that are noisier and more spatially variable. The hidden dimension defaults to 256 (roughly one-third of the 768-dim input), creating an information bottleneck that forces the head to learn compressed accessibility features.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `embed_dim` | 768 | Input embedding dimension |
| `hidden_dim` | 256 | Hidden layer dimension (bottleneck) |
| `output_dim` | 1 | Output dimension (scalar ATAC value) |
| `drop` | 0.1 | Dropout probability after each linear layer |

The forward path is: `x → Linear(768,256) → GELU → Dropout → Linear(256,1) → Dropout`. Note that the model applies `F.softplus()` externally to enforce non-negative outputs when ATACHead is used in composite models like `GETFinetuneGBM`.

> [!TIP]
> ATACHead is notably applied to the **pre-encoder** region embedding (`x_original`) in `GETFinetuneGBM`, not the post-transformer representation. This design choice means the ATAC prediction bypasses the transformer entirely, treating ATAC as a local signal that depends on motif composition rather than long-range regulatory interactions — a biologically motivated architectural decision.

Sources: [modules.py](get_model/model/modules.py#L240-L270), [model.py](get_model/model/model.py#L450-L474)

## HiCHead and OuterProductMean: Chromatin Contact Prediction

**HiCHead** is architecturally distinct from the scalar heads because its target — a chromatin contact map — is a pairwise N×N matrix rather than a per-region vector. Rather than naively flattening and regressing, HiCHead leverages the **OuterProductMean** module, inspired by AlphaFold's pair representation update mechanism, to naturally produce pairwise features from per-region embeddings.

**OuterProductMean** computes the outer product of two linear projections of the input, producing a pairwise representation:

1. **LayerNorm** the input `m` of shape `(B, N, C_m)`
2. **Project** through two independent linear layers: `a = Linear_1(LN(m))` and `b = Linear_2(LN(m))`, each of shape `(B, N, c_hidden)`
3. **Outer product**: `outer = einsum("...bc,...de→...bdce", a, b)` → reshape to `(B, N, N, c_hidden²)`
4. **Linear output**: `Linear_out(outer)` → `(B, N, N, C_z)`
5. **Normalize** by `norm = einsum("...b,...d→...bd", mask, mask) + eps`

The normalization by the outer product of masks ensures that missing/padded regions don't distort the pairwise representation. This formulation is mathematically elegant: it computes the covariance-like interaction between all pairs of regions in a single vectorized operation.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `embed_dim` | 768 | Input region embedding dimension (`c_m`) |
| `hidden_dim` | 16 | Hidden dimension for outer product (`c_hidden`) |
| `output_dim` | 1 | Output pairwise channel dimension (`c_z`) |

> [!TIP]
> The `hidden_dim=16` default means the outer product produces a `16²=256`-dimensional intermediate representation before the final linear projection. This is extremely compact for an N×N pairwise task — the bottleneck forces the head to learn only the most essential pairwise interaction patterns, acting as implicit regularization against overfitting on sparse contact maps.

Sources: [modules.py](get_model/model/modules.py#L273-L332)

## ContactMapHead and DistanceContactHead: Refined Contact Prediction

Both **ContactMapHead** and **DistanceContactHead** operate on 2D distance/contact map representations rather than region embeddings directly. They serve as refinement heads that transform a distance-based or encoder-fused distance map into a final contact probability map using Conv2D operations — essentially learning a nonlinear mapping from genomic distance to contact frequency.

### ContactMapHead: ResNet-style Refinement

ContactMapHead implements a compact 4-layer ResNet with residual connections every two layers. It takes a multi-channel fused distance map (from the transformer encoder's contact-augmented variants) and refines it into a single-channel contact map.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `input_dim` | 128 | Number of input channels (fused distance map depth) |
| `hidden_dim` | 64 | Hidden convolutional channels |
| `output_dim` | 1 | Output channels (single contact map) |

The forward path applies: `Conv2D(128,64) → GELU + residual → Conv2D(64,64) → GELU + residual → Conv2D(64,64) → GELU → Conv2D(64,1) → Softplus`. The residual connections preserve the input distance signal while allowing the network to learn additive corrections.

### DistanceContactHead: Lightweight Baseline

DistanceContactHead is a simpler 3-layer Conv2D without residual connections, designed as a **frozen baseline model** that converts raw log-distance maps into initial contact predictions. In composite models, it's always set to `.eval()` mode with no gradient computation, serving as a fixed prior that the learned ContactMapHead can refine.

| Parameter | Default | Description |
|-----------|---------|-------------|
| *(none)* | — | Uses hardcoded channel sizes: 1→32→64→1 |

Sources: [modules.py](get_model/model/modules.py#L335-L424)

## ConvPool: ChromBPNet-style Profile Prediction

**ConvPool** represents a fundamentally different head architecture designed for base-resolution ATAC profile prediction, inspired by the ChromBPNet paradigm. Unlike the compact heads above, ConvPool operates on **un-pooled motif scanner output** at the nucleotide level, producing both a scalar accessibility measure (aTPM) and a full accessibility profile (aprofile).

The architecture chains three sub-modules: (1) a linear projection from motif dimension to hidden dimension, (2) a **DilatedConv1dBlock** tower with exponentially expanding dilation (2, 4, 8, 16, 32, 64, 128), and (3) two parallel output heads — a Conv1D profile head with kernel size 75 and a linear aTPM head that aggregates across positions.

| Parameter | Default | Description |
|-----------|---------|-------------|
| `motif_dim` | 639 | Input motif feature dimension |
| `hidden_dim` | 256 | Hidden dimension for dilated convolutions |
| `n_dil_layers` | 7 | Number of dilated convolution layers |
| `profile_kernel_size` | 75 | Kernel size for the profile output head |
| `pool_method` | 'mean' | Pooling method for peak aggregation |

The exponentially expanding dilations give the ConvPool an effective receptive field of `2^(7+1) - 1 = 511` positions, enabling it to capture long-range dependencies within each peak without parameter-heavy attention mechanisms.

Sources: [modules.py](get_model/model/modules.py#L598-L700)

## Head Composition in Model Variants

The GET framework composes these heads into task-specific model variants through configuration-driven assembly. The table below maps each model variant to its head composition and output structure.

| Model Variant | Heads | Output Keys | Loss Components |
|--------------|-------|-------------|-----------------|
| `GETPretrain` | `head_mask` (Linear) | `masked` | MSE on masked region embeddings |
| `GETFinetune` | ExpressionHead | `exp` | Expression loss |
| `GETFinetuneGBM` | ExpressionHead + ATACHead | `exp`, `atac` | Expression + ATAC loss |
| `GETRegionFinetune` | ExpressionHead | `exp` | Expression loss |
| `GETRegionFinetuneATAC` | ExpressionHead (on all-1 ATAC input) | `atpm` | ATAC accessibility loss |
| `GETRegionFinetuneHiC` | HiCHead | `hic` | HiC contact loss |
| `GETRegionFinetuneExpHiCABC` | ExpressionHead + ContactMapHead×2 + DistanceContactHead | `exp`, `hic` | Expression + HiC loss |
| `GETRegionFinetuneHiCOE` | ContactMapHead + DistanceContactHead | `hic` | HiC loss only |
| `GETRegionFinetuneExpHiCAxial` | ExpressionHead + Linear projection | `exp`, `hic` | Expression + HiC loss |
| `MLPRegionFinetune` | 3-layer MLP (baseline) | `exp` | Expression loss |
| `GETChrombpNetBias` | ConvPool (aTPM + aProfile) | `atpm`, `aprofile` | aTPM + aProfile loss |
| `GETChrombpNet` | ConvPool + Bias ConvPool | `atpm`, `aprofile` | aTPM + aProfile loss |

A critical pattern in the multi-head models (`GETRegionFinetuneExpHiCABC`, `GETRegionFinetuneHiCOE`) is the use of **DistanceContactHead as a frozen prior**: it's set to `.eval()` and its predictions are used as surrogate targets when real Hi-C data is unavailable. The `before_loss` method detects whether `hic_matrix` contains actual observations or placeholders, and substitutes the distance-based prediction for missing data — a pragmatic design that enables training on partially-observed contact maps.

Sources: [model.py](get_model/model/model.py#L450-L598), [model.py](get_model/model/model.py#L797-L1000), [model.py](get_model/model/model.py#L1195-L1394)

## Loss Functions for Prediction Heads

Each prediction head pairs with a task-appropriate loss function through the `GETLoss` composable loss framework. The framework supports weighted multi-component losses, enabling simultaneous optimization of expression and contact map objectives.

**MNLLLoss** (Multinomial Negative Log-Likelihood) computes the probability of observing true read counts given predicted log-probabilities under a multinomial distribution — the standard loss for count-based genomic signals like ATAC-seq profiles. **log1pMSELoss** applies MSE in log(x+1) space, which compresses the dynamic range of count data while maintaining differentiability at zero.

The `GETLoss` class orchestrates these as a weighted dictionary: `{component_name: (loss_fn, weight)}`, where each named loss is computed independently on its corresponding prediction/observation pair and scaled by its weight. The `freeze_component` method allows dynamic suppression of loss terms during training by setting weights to zero — useful for curriculum strategies that progressively activate loss components.

Sources: [model.py](get_model/model/model.py#L32-L107)

## Metrics and Evaluation

The `RegressionMetrics` module provides per-target evaluation metrics computed independently for each prediction head. Supported metrics include Pearson correlation, Spearman correlation, MSE, and R² score, all implemented via `torchmetrics` for GPU-efficient batch-wise computation. The metrics are configured as a nested dictionary: `{target_name: [metric_names]}`, producing flattened output keys like `exp_pearson` and `hic_spearman`.

Sources: [model.py](get_model/model/model.py#L130-L170)

## Next Steps

The prediction heads connect the encoder's learned representations to biologically meaningful outputs. To understand how these heads are trained end-to-end, explore [Pretraining with Masked Prediction](8-pretraining-with-masked-prediction) for the self-supervised objective, or [LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow) for parameter-efficient adaptation. For the encoder representations that feed these heads, see [Transformer Encoder with Flash Attention](6-transformer-encoder-with-flash-attention). The full YAML configuration for each head is documented in [Model Config YAML Reference](14-model-config-yaml-reference).