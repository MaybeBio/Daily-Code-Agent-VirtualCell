

The GET framework provides a family of specialized model architectures for predicting chromatin contact maps from region-level motif features. These models leverage the pretrained region encoder and transformer backbone, augmented with **distance-aware attention mechanisms** and **convolutional contact map heads** to produce genome-wide Hi-C contact frequency predictions. The design spans a progression from a pure distance baseline, through a standalone region-based Hi-C model, to multi-task architectures that jointly predict expression, contact maps, and ABC activity scores—all unified by the principle that genomic distance and regulatory feature information must be fused to capture the physics of chromatin folding.

Sources: [model.py](get_model/model/model.py#L701-L1121), [modules.py](get_model/model/modules.py#L1-L200)

## Architectural Overview

The Hi-C prediction system comprises four distinct model variants, each designed for a different level of integration between genomic distance, motif features, and auxiliary tasks. The following diagram illustrates the architectural relationships and data flow:

```mermaid
graph TD
    subgraph Input Layer
        RM[region_motif<br/>B × R × M]
        PC[peak_coord<br/>B × R × 2]
    end

    subgraph Distance Processing
        PC --> DM["Log₁₀ Distance Map<br/>B × 1 × R × R"]
        DM --> DCM[DistanceContactMap<br/>Frozen Conv2d Baseline]
        DM --> DCH[DistanceContactHead<br/>Pretrained Distance Prior]
    end

    subgraph Region Encoding
        RM --> RE[RegionEmbed<br/>Linear: M → 768]
        RE --> CLS["+ cls_token<br/>B × R+1 × 768"]
    end

    subgraph Transformer Variants
        CLS --> T1[GETTransformer<br/>Standard Encoder]
        CLS --> T2[GETTransformerWithContactMap<br/>Distance-Fused Encoder]
        CLS --> T3[GETTransformerWithContactMapOE<br/>OE Variant + Peak Length]
        CLS --> T4[GETTransformerWithContactMapAxial<br/>Axial Attention Variant]
    end

    subgraph Prediction Heads
        T1 --> HH[HiCHead<br/>Pairwise Outer Product]
        T2 --> CMH1[ContactMapHead<br/>Conv2d on Fused Map]
        T3 --> CMH2["ContactMapHead<br/>no activation ()"]
        T4 --> PROJ["Linear Projection<br/>768 → 1"]
    end

    subgraph Multi-Task Outputs
        T2 --> EH1[ExpressionHead]
        CMH1 --> HIC_OUT["Hi-C Contact Map"]
        EH1 --> EXP_OUT[Gene Expression]
    end

    %% 将跨子图的连线移到外部，并修正节点名称
    DM --> T2
    DM --> T3
    DM --> T4
    DCH -.->|"Fallback when<br/>no Hi-C label"| HIC_OUT
```

The critical design insight is that **genomic distance provides a strong prior** for contact frequency (proximal loci contact more often), but regulatory features encoded in the motif representation capture the deviations from this baseline driven by CTCF-mediated loops, enhancer-promoter interactions, and compartment effects. The transformer variants that incorporate distance maps directly into the attention computation allow the model to learn these deviations systematically.

Sources: [model.py](get_model/model/model.py#L709-L1005), [transformer.py](get_model/model/transformer.py#L1-L30)

## Model Variant Comparison

| Model | Config YAML | Transformer | Input Features | Heads | Loss (Hi-C) | Key Use Case |
|---|---|---|---|---|---|---|
| **GETRegionFinetuneHiC** | `GETRegionFinetuneHiC.yaml` | `GETTransformer` | `region_motif` only | `HiCHead` | `MSELoss` | Standalone Hi-C from motif features |
| **GETRegionFinetuneHiCOE** | `GETRegionFinetuneHiCOE.yaml` | `GETTransformerWithContactMapOE` | `region_motif` + `distance_map` + `peak_length` | `ContactMapHead` (no activation) | `MSELoss` | Distance-aware Hi-C with peak size |
| **GETRegionFinetuneExpHiCABC** | `GETRegionFinetuneExpHiCABC.yaml` | `GETTransformerWithContactMap` | `region_motif` + `distance_map` | `ExpressionHead` + `ContactMapHead` × 2 | `PoissonNLLLoss` | Joint expression + Hi-C + ABC |
| **GETRegionFinetuneExpHiCAxial** | *(no YAML)* | `GETTransformerWithContactMapAxial` | `region_motif` + `distance_map` | `ExpressionHead` + `Linear` proj | `PoissonNLLLoss` | Axial attention Hi-C (scalable) |
| **DistanceContactMap** | `DistanceContactMap.yaml` | None (Conv2d only) | `distance_map` only | None (direct output) | `PoissonNLLLoss` | Distance-only baseline |

> [!TIP]
> The `DistanceContactMap` baseline is not just a toy model—it is pretrained and then **frozen** inside the multi-task models as `distance_contact_map` with `freezed: true`. It serves as a distance prior that the contact map heads refine, not replace.

Sources: [GETRegionFinetuneHiC.yaml](get_model/config/model/GETRegionFinetuneHiC.yaml#L1-L44), [GETRegionFinetuneHiCOE.yaml](get_model/config/model/GETRegionFinetuneHiCOE.yaml#L1-L45), [GETRegionFinetuneExpHiCABC.yaml](get_model/config/model/GETRegionFinetuneExpHiCABC.yaml#L1-L66), [DistanceContactMap.yaml](get_model/config/model/DistanceContactMap.yaml#L1-L17)

## Distance Map Computation

Every Hi-C model variant (except the basic `GETRegionFinetuneHiC`) computes a **log-scaled pairwise genomic distance map** from peak coordinates. This computation follows an identical pattern across models: given `peak_coord` of shape `(B, R, 2)` where dimension 2 contains `[start, end]`, the code extracts the start coordinate and computes pairwise absolute differences, then applies a log₁₀ transform:

```python
peak_coord_mean = peak_coord[:, :, 0]                         # B × R
peak_coord_mean_col = peak_coord_mean.unsqueeze(2)             # B × R × 1
peak_coord_mean_row = peak_coord_mean.unsqueeze(1)             # B × 1 × R
distance = torch.log10(
    (peak_coord_mean_col - peak_coord_mean_row).abs() + 1
).unsqueeze(1)                                                 # B × 1 × R × R
```

The `+1` offset prevents `log10(0)` for self-contacts, and the log transform compresses the wide dynamic range of genomic distances (1 bp to >100 Mbp) into a more learnable scale. The result is a single-channel 2D map of shape `(B, 1, R, R)` that feeds into both the distance baseline model and the transformer's contact-map fusion path.

Sources: [model.py](get_model/model/model.py#L774-L789), [model.py](get_model/model/model.py#L839-L858)

## DistanceContactMap Baseline

The `DistanceContactMap` model is a lightweight 3-layer Conv2d network that predicts contact frequency from log-distance maps alone. It establishes the **null hypothesis** for contact prediction: what can be explained purely by genomic proximity?

```mermaid
flowchart LR
    DM[Log Distance Map<br/>B × 1 × R × R] --> C1[Conv2d 1→32<br/>3×3 + GELU]
    C1 --> C2[Conv2d 32→64<br/>3×3 + GELU]
    C2 --> C3[Conv2d 64→1<br/>3×3]
    C3 --> SP[Softplus]
    SP --> OUT[Predicted Contact Map<br/>B × R × R]
```

The model uses `PoissonNLLLoss` with `log_input=False`, reflecting the count-based nature of Hi-C data where contact frequencies follow approximately Poisson distributions. The `Softplus` activation ensures non-negative outputs. A critical detail in `before_loss`: when a batch contains Hi-C matrices that are entirely zero (no observed contacts), the loss for those samples is neutralized by replacing the target with the detached prediction—effectively making the loss zero for that sample without breaking gradient flow for others.

Sources: [model.py](get_model/model/model.py#L749-L805)

## GETRegionFinetuneHiC — Standalone Region-Based Prediction

The simplest Hi-C prediction model operates on region motif features alone, without any explicit distance information. The architecture consists of the standard `RegionEmbed → GETTransformer → HiCHead` pipeline:

```python
# Forward pass (simplified)
x = self.region_embed(region_motif)        # B × R × 768
x, _ = self.encoder(x)                      # B × R × 768
hic = self.head_hic(x)                      # B × R × R × 1
```

The `HiCHead` computes a full pairwise contact map from the transformer's region embeddings via an **outer-product decomposition**: it projects each region embedding into a low-dimensional space (`hidden_dim=8`), then computes the outer product across all region pairs to produce a symmetric contact matrix. This design enforces a rank-constrained structure on the predicted contact map, which acts as an implicit regularizer. The model uses `MSELoss` for training, treating contact prediction as a regression problem in the original (non-log) space.

The default configuration specifies `num_regions: 900` and `num_motif: 283`, reflecting the typical setup where a 2 Mb genomic window is partitioned into ~900 bins with 283 motif features per bin. Note that this model does **not** prepend a `cls_token`, unlike the expression fine-tuning variants—every region embedding participates directly in the contact computation.

Sources: [model.py](get_model/model/model.py#L701-L741), [GETRegionFinetuneHiC.yaml](get_model/config/model/GETRegionFinetuneHiC.yaml#L26-L29)

## GETRegionFinetuneHiCOE — Distance-Fused Hi-C with Peak Length

The `HiCOE` variant introduces two critical enhancements over the basic model: **distance-aware transformer attention** via `GETTransformerWithContactMapOE`, and **peak length conditioning** as an additional input feature. The model concatenates normalized peak length (`peak_length / 1000`) to the region motif vector before embedding, effectively informing the encoder about the physical span of each regulatory element:

```python
# Forward pass (simplified)
region_motif = torch.cat([region_motif, peak_length.unsqueeze(-1)], dim=-1)  # +1 feature
x = self.region_embed(region_motif)          # B × R × 768
cls_tokens = self.cls_token.expand(B, -1, -1)
x = torch.cat((cls_tokens, x), dim=1)       # B × R+1 × 768
x, fused_distance_map, _ = self.encoder(x, distance_map)
fused_distance_map = self.proj_distance(
    fused_distance_map).transpose(1, 3).transpose(2, 3)  # B × 128 × R × R
hic = self.hic_header(fused_distance_map).squeeze(1)      # B × R × R
```

> [!TIP]
> The `proj_distance` layer maps the fused distance map from `embed_dim+1` channels down to 128 channels, serving as a dimensionality bottleneck that forces the model to distill the most informative features before the final contact map head. The `+1` in `embed_dim+1` accounts for the distance channel already present in the fused representation from the OE transformer variant.

The `ContactMapHead` with `activation='none'` (specified explicitly for the HiCOE variant) produces raw logits without a final non-linearity, unlike the Softplus used in the distance baseline. This design choice reflects the fact that the fused distance map already encodes the distance prior, so the head only needs to predict the residual deviation. The configuration uses `num_regions: 200` and `num_motif: 284` (283 motifs + 1 peak length feature), and the distance contact map component is set to `freezed: true`.

Sources: [model.py](get_model/model/model.py#L914-L1004), [GETRegionFinetuneHiCOE.yaml](get_model/config/model/GETRegionFinetuneHiCOE.yaml#L1-L45)

## GETRegionFinetuneExpHiCABC — Multi-Task Expression, Hi-C, and ABC

The most complex model variant jointly predicts gene expression, Hi-C contact maps, and ABC (Activity-By-Contact) scores. This multi-task design is motivated by the biological coupling between chromatin accessibility, 3D contacts, and gene regulation—the same regulatory features that drive expression also shape contact frequency.

The `GETTransformerWithContactMap` encoder produces both region-level embeddings and a **fused distance map** that combines the genomic distance prior with transformer-learned pairwise attention patterns. The fused map is projected to 128 channels and then processed by two independent `ContactMapHead` modules for Hi-C and ABC predictions:

```python
# Forward pass (simplified)
x = self.region_embed(region_motif)
cls_tokens = self.cls_token.expand(B, -1, -1)
x = torch.cat((cls_tokens, x), dim=1)
x, fused_distance_map, _ = self.encoder(x, distance_map)
x = x[:, 1:]                                              # Remove cls_token
exp = nn.Softplus()(self.head_exp(x))                      # Expression
fused_distance_map = self.proj_distance(fused_distance_map)
    .transpose(1, 3).transpose(2, 3)                       # B × 128 × R × R
hic = self.hic_header(fused_distance_map).squeeze(1)       # B × R × R
abc = self.abc_header(fused_distance_map).squeeze(1)       # B × R × R
```

### Loss Function Design

The multi-task loss uses `PoissonNLLLoss` for both expression and Hi-C, with configurable weights (`exp: 0.1`, `hic: 1.0`). The ABC loss is currently **commented out** in the YAML configuration, indicating an active development choice to focus training signal on the Hi-C task while retaining the ABC head architecture for inference:

```yaml
loss:
  components:
    exp:
      _target_: torch.nn.PoissonNLLLoss
      reduction: "mean"
      log_input: False
    hic:
      _target_: torch.nn.PoissonNLLLoss
      reduction: "mean"
      log_input: False
    # abc:
    #   _target_: torch.nn.PoissonNLLLoss
    #   reduction: "mean"
    #   log_input: False
  weights:
    exp: 0.1
    hic: 1.0
```

### Hi-C Label Fallback Mechanism

A distinctive feature of the `before_loss` method in both the ExpHiCABC and HiCOE models is the **distance-based fallback**: when `batch['hic_matrix']` is not a proper matrix (e.g., a scalar placeholder), the model substitutes the frozen `DistanceContactMap` prediction as a pseudo-label. This allows training on datasets that lack Hi-C measurements for some samples, using the distance prior as a self-supervised signal. When real Hi-C data is available, samples with all-zero contact matrices are masked out by replacing their targets with detached predictions, ensuring zero loss contribution without gradient disruption.

Sources: [model.py](get_model/model/model.py#L808-L911), [GETRegionFinetuneExpHiCABC.yaml](get_model/config/model/GETRegionFinetuneExpHiCABC.yaml#L43-L65)

## GETRegionFinetuneExpHiCAxial — Scalable Axial Attention

The axial attention variant replaces the dense contact map fusion with a **factorized attention** scheme via `GETTransformerWithContactMapAxial`. Instead of computing a full R × R attention map, axial attention decomposes the 2D contact map into separate row and column attention passes, reducing the attention complexity from O(R²) to O(R). This makes the model tractable for larger genomic windows where R approaches or exceeds 1000.

The output contact map is produced by a simple linear projection (`embed_dim → 1`) rather than the `ContactMapHead` convolution, directly reducing the fused distance map to a single-channel prediction. The model architecture mirrors the ExpHiCABC variant in its multi-task structure (expression + Hi-C) but with the axial transformer substitution.

Sources: [model.py](get_model/model/model.py#L1009-L1121)

## Prediction Head Internals

### HiCHead

The `HiCHead` used in the standalone `GETRegionFinetuneHiC` model computes pairwise contacts via an **outer-product factorization**. Given transformer outputs of shape `(B, R, embed_dim)`, it projects each region embedding to a `hidden_dim`-dimensional vector, then computes the outer product to produce a full R × R contact map:

| Parameter | Default | Description |
|---|---|---|
| `embed_dim` | 768 | Input embedding dimension from transformer |
| `hidden_dim` | 8 | Bottleneck dimension for outer-product decomposition |
| `output_dim` | 1 | Number of output channels per region pair |

The rank-8 bottleneck is deliberate: it constrains the contact map to lie in a low-rank subspace, which both regularizes the prediction and reflects the biological reality that a few principal components explain most Hi-C variance.

### ContactMapHead

The `ContactMapHead` used in distance-fused models operates on the 2D fused distance map with a small Conv2d stack. It takes the 128-channel fused representation and produces a single-channel contact prediction. When `activation='none'`, it outputs raw values; otherwise it applies a final non-linearity.

### DistanceContactHead

The `DistanceContactHead` wraps the `DistanceContactMap` architecture for use as a **frozen submodule** within multi-task models. Its `freezed: true` configuration ensures the pretrained distance baseline parameters are never updated during Hi-C fine-tuning.

Sources: [model.py](get_model/model/model.py#L702-L741), [modules.py](get_model/model/modules.py#L13-L20)

## Loss Functions and Training Considerations

The choice of loss function varies across model variants and reflects the statistical nature of the prediction target:

| Model Variant | Hi-C Loss | Rationale |
|---|---|---|
| `GETRegionFinetuneHiC` | `MSELoss` | Regression on continuous contact values |
| `GETRegionFinetuneHiCOE` | `MSELoss` | Regression with distance prior |
| `GETRegionFinetuneExpHiCABC` | `PoissonNLLLoss(log_input=False)` | Count-based Hi-C data |
| `DistanceContactMap` | `PoissonNLLLoss(log_input=False)` | Distance baseline for counts |

The `PoissonNLLLoss` with `log_input=False` is the appropriate choice for Hi-C count data—the model predicts raw expected counts, and the loss computes the negative log-likelihood under a Poisson distribution. When using `MSELoss`, the model treats contact values as continuous regression targets, which may be preferable when working with normalized/expected contact frequencies rather than raw counts.

All models track **Pearson correlation**, **Spearman correlation**, and **R² score** as evaluation metrics for the Hi-C output, providing a comprehensive view of both linear and rank-order prediction quality.

Sources: [GETRegionFinetuneHiC.yaml](get_model/config/model/GETRegionFinetuneHiC.yaml#L34-L44), [GETRegionFinetuneExpHiCABC.yaml](get_model/config/model/GETRegionFinetuneExpHiCABC.yaml#L43-L65), [DistanceContactMap.yaml](get_model/config/model/DistanceContactMap.yaml#L6-L17)

## Configuration Reference

The following table summarizes the key configuration parameters across all Hi-C model YAMLs:

| Parameter | HiC | HiCOE | ExpHiCABC | DistanceContactMap |
|---|---|---|---|---|
| `num_regions` | 900 | 200 | 200 | — |
| `num_motif` | 283 | 284 | 283 | — |
| `embed_dim` | 768 | 768 | 768 | — |
| `num_layers` | 12 | 12 | 12 | 12 |
| `num_heads` | 12 | 12 | 12 | — |
| `output_dim` | 1 | 2 | 2 | — |
| `flash_attn` | false | false | false | — |
| `distance_contact_map.freezed` | — | true | true | — |
| `head_hic.hidden_dim` | 8 | — | — | — |
| `header_hic.input_dim` | — | 128 | 128 | — |
| `header_hic.hidden_dim` | — | 64 | 64 | — |
| `header_abc.input_dim` | — | — | 128 | — |
| `head_exp.use_atac` | — | — | false | — |

Note that `num_motif: 284` in the HiCOE config accounts for the additional peak length feature concatenated to the motif vector, while `output_dim: 2` in ExpHiCABC reflects the dual expression output dimension.

Sources: [GETRegionFinetuneHiC.yaml](get_model/config/model/GETRegionFinetuneHiC.yaml#L1-L44), [GETRegionFinetuneHiCOE.yaml](get_model/config/model/GETRegionFinetuneHiCOE.yaml#L1-L45), [GETRegionFinetuneExpHiCABC.yaml](get_model/config/model/GETRegionFinetuneExpHiCABC.yaml#L1-L66), [DistanceContactMap.yaml](get_model/config/model/DistanceContactMap.yaml#L1-L17)

## Related Pages

- [Transformer Encoder with Flash Attention](6-transformer-encoder-with-flash-attention) — Details on the base `GETTransformer` and its contact-map-aware variants (`GETTransformerWithContactMap`, `GETTransformerWithContactMapOE`, `GETTransformerWithContactMapAxial`)
- [Task-Specific Prediction Heads](7-task-specific-prediction-heads) — Internal architecture of `HiCHead`, `ContactMapHead`, `DistanceContactHead`, and `ExpressionHead`
- [LoRA Fine-Tuning Workflow](9-lora-fine-tuning-workflow) — How to apply parameter-efficient fine-tuning to these Hi-C models
- [Hydra Configuration System](13-hydra-configuration-system) — Composing these YAML configs with experiment overrides
- [Model Config YAML Reference](14-model-config-yaml-reference) — Complete parameter documentation for all model configuration files