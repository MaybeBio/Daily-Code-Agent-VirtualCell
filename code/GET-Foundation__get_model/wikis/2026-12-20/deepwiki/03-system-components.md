# System Components

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/model/model.py](get_model/model/model.py)
- [get_model/model/modules.py](get_model/model/modules.py)
- [get_model/model/pooling.py](get_model/model/pooling.py)
- [get_model/model/transformer.py](get_model/model/transformer.py)

</details>



This document provides a comprehensive overview of the major system components that comprise the GET (General Expression Transformer) foundation model architecture. It focuses on the core neural network modules, model frameworks, and supporting components that enable multi-modal genomic prediction tasks.

For information about data loading and preprocessing components, see [Dataset System](#3). For training and inference workflows, see [Training and Inference](#5). For configuration management details, see [Configuration System](#6).

## Core Model Framework

The GET system is built around a hierarchical model framework centered on the `BaseGETModel` abstract class, which provides common functionality for all GET model variants.

### BaseGETModel Hierarchy

```mermaid
classDiagram
    class BaseGETModel {
        +cfg: BaseGETModelConfig
        +loss: GETLoss
        +metrics: RegressionMetrics
        +get_input(batch)* 
        +forward(batch)*
        +before_loss(output, batch)*
        +after_loss(loss)
        +freeze_layers(patterns, invert_match)
        +generate_dummy_data()*
    }
    
    class GETPretrain {
        +motif_scanner: MotifScanner
        +atac_attention: ATACSplitPool
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_mask: Linear
        +mask_token: Parameter
    }
    
    class GETFinetune {
        +motif_scanner: MotifScanner
        +atac_attention: ATACSplitPool
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_exp: ExpressionHead
    }
    
    class GETRegionPretrain {
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_mask: Linear
        +mask_token: Parameter
        +cls_token: Parameter
    }
    
    class GETRegionFinetune {
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_exp: ExpressionHead
        +cls_token: Parameter
    }
    
    class GETChrombpNet {
        +motif_scanner: MotifScanner
        +atac_attention: ConvPool
        +bias_model: GETChrombpNetBias
    }
    
    BaseGETModel <|-- GETPretrain
    BaseGETModel <|-- GETFinetune
    BaseGETModel <|-- GETRegionPretrain
    BaseGETModel <|-- GETRegionFinetune
    BaseGETModel <|-- GETChrombpNet
    
    GETPretrain <|-- GETPretrainMaxNorm
    GETFinetune <|-- GETFinetuneMaxNorm
    GETFinetune <|-- GETFinetuneGBM
```

The `BaseGETModel` serves as the foundation for all GET model implementations, providing:

- **Loss Management**: Integration with `GETLoss` for multi-component loss computation
- **Metrics Tracking**: Built-in `RegressionMetrics` for evaluation
- **Parameter Freezing**: Flexible layer freezing based on name patterns
- **Standardized Interface**: Abstract methods for input preparation, forward pass, and loss computation

**Sources:** [get_model/model/model.py:207-291]()

### Model Variants

| Model Class | Purpose | Key Components |
|------------|---------|----------------|
| `GETPretrain` | Self-supervised pretraining | Motif scanner, ATAC attention, mask prediction head |
| `GETFinetune` | Expression prediction finetuning | Expression head, optional ATAC head |
| `GETRegionPretrain` | Region-level pretraining | Region embedding, no motif scanning |
| `GETRegionFinetune` | Region-level expression prediction | Simplified architecture for region data |
| `GETChrombpNet` | ATAC-seq profile prediction | Dilated convolution tower, bias correction |

**Sources:** [get_model/model/model.py:316-372](), [get_model/model/model.py:400-448](), [get_model/model/model.py:499-543](), [get_model/model/model.py:554-590](), [get_model/model/model.py:1207-1300]()

## Neural Network Modules

The GET architecture employs specialized neural network modules designed for genomic sequence processing and multi-modal data integration.

### Core Processing Pipeline

```mermaid
flowchart TD
    A["MotifScanner"] --> B["ATACSplitPool / ConvPool"]
    B --> C["RegionEmbed"]
    C --> D["GETTransformer"]
    D --> E["Task Heads"]
    
    subgraph "Input Processing"
        A1["sequence: (B, L, 4)"]
        A2["atac: (B, L, 1)"]
    end
    
    subgraph "Intermediate Representations"
        B1["motif_scores: (B, L, 639)"]
        B2["region_features: (B, R, D)"]
        C1["embeddings: (B, R, 768)"]
    end
    
    subgraph "Output Generation"
        E1["ExpressionHead"]
        E2["ATACHead"]
        E3["HiCHead"]
        E4["MaskHead"]
    end
    
    A1 --> A
    A2 --> B
    A --> B1
    B --> B2
    C --> C1
    E --> E1
    E --> E2
    E --> E3
    E --> E4
```

**Sources:** [get_model/model/model.py:422-430](), [get_model/model/modules.py:129-225](), [get_model/model/modules.py:839-964]()

### Motif Scanner

The `MotifScanner` performs convolutional scanning of DNA sequences using position weight matrices (PWMs):

```mermaid
classDiagram
    class MotifScanner {
        +num_kernel: int
        +include_reverse_complement: bool
        +motif_prior: bool
        +learnable: bool
        +motif: Sequential
        +motif_names: List[str]
        +load_pwm_as_kernel()
        +normalize_motif(x, motif_mean_std)
        +forward(x, motif_mean_std)
    }
    
    class MotifScannerConfig {
        +num_motif: int = 637
        +include_reverse_complement: bool = True
        +bidirectional_except_ctcf: bool = False
        +motif_prior: bool = True
        +learnable: bool = False
        +has_bias: bool = True
    }
    
    MotifScanner --> MotifScannerConfig
```

Key features:
- **PWM Integration**: Loads 637 consensus PWMs from MEME format
- **Reverse Complement**: Optionally scans both strands
- **Normalization**: Applies motif-specific mean/std normalization
- **Learnable Weights**: Can fine-tune or freeze PWM parameters

**Sources:** [get_model/model/modules.py:129-225]()

### Pooling Mechanisms

The system provides several pooling strategies to aggregate sequence-level motif scores into region-level representations:

```mermaid
classDiagram
    class ATACSplitPool {
        +pool_method: str
        +atac_conv: Conv1d
        +joint_conv: Conv1d
        +patch_pool: MaxPool1d
        +forward_x(x, peak_split, n_peaks, max_n_peaks)
        +forward_joint(x, atac, peak_split, n_peaks, max_n_peaks)
    }
    
    class ConvPool {
        +motif_proj: Linear
        +dila_conv_tower: DilatedConv1dBlock
        +aprofile_header: Conv1d
        +atpm_header: Linear
        +forward(x, peak_split, n_peaks, max_n_peaks)
    }
    
    class SplitPool {
        +pool_method: str
        +forward(x, chunk_size, n_peaks, max_n_peaks)
    }
    
    class ATACSplitPoolMaxNorm {
        +running_max: Buffer
        +running_max_joint: Buffer
        +forward(x, atac, peak_split, n_peaks, max_n_peaks)
    }
    
    ATACSplitPool <|-- ATACSplitPoolMaxNorm
```

**ATACSplitPool** integrates ATAC-seq signal with motif scores through:
- Convolutional processing of ATAC signal at 25bp resolution
- Joint convolution of motif and ATAC features
- Region-level pooling with padding management

**ConvPool** uses dilated convolutions for profile prediction:
- Dilated convolution tower with exponentially increasing dilation
- Separate heads for ATAC profile and total accessibility

**Sources:** [get_model/model/modules.py:839-964](), [get_model/model/modules.py:722-812](), [get_model/model/modules.py:494-572](), [get_model/model/modules.py:983-1027]()

### Transformer Architecture

The `GETTransformer` and its variants handle attention-based sequence modeling:

```mermaid
classDiagram
    class GETTransformer {
        +blocks: ModuleList[Block]
        +norm: LayerNorm
        +fc_norm: LayerNorm
        +forward(x, mask, return_attns, bias)
    }
    
    class Block {
        +norm1: LayerNorm
        +attn: Attention
        +norm2: LayerNorm
        +mlp: Mlp
        +drop_path: DropPath
        +gamma_1: Parameter
        +gamma_2: Parameter
    }
    
    class Attention {
        +num_heads: int
        +qkv: Linear
        +proj: Linear
        +forward(x, attention_mask, attention_bias)
    }
    
    class GETTransformerWithContactMap {
        +forward(x, distance_map, mask)
    }
    
    class GETTransformerWithContactMapAxial {
        +paired_blocks: ModuleList[PairedBlock]
        +forward(x, distance_map, mask)
    }
    
    GETTransformer <|-- GETTransformerWithContactMap
    GETTransformer <|-- GETTransformerWithContactMapAxial
    GETTransformer --> Block
    Block --> Attention
    Block --> Mlp
```

**Transformer Variants:**
- **Standard**: Basic multi-head attention with layer normalization
- **With Contact Map**: Integrates distance maps for Hi-C prediction
- **With Axial Attention**: Uses axial attention for 2D contact map processing

**Sources:** [get_model/model/transformer.py:301-368](), [get_model/model/transformer.py:180-257](), [get_model/model/transformer.py:15-100]()

## Task-Specific Components

The GET system supports multiple genomic prediction tasks through specialized output heads and loss functions.

### Output Heads

```mermaid
classDiagram
    class ExpressionHead {
        +use_atac: bool
        +head: Linear
        +forward(x, atac)
    }
    
    class ATACHead {
        +fc1: Linear
        +fc2: Linear
        +act: GELU
        +drop1: Dropout
        +drop2: Dropout
    }
    
    class HiCHead {
        +outer_product: OuterProductMean
        +forward(x, mask)
    }
    
    class ContactMapHead {
        +conv1: Conv2d
        +conv2: Conv2d
        +conv3: Conv2d
        +conv4: Conv2d
        +activation: Softplus
    }
    
    class OuterProductMean {
        +layer_norm: LayerNorm
        +linear_1: Linear
        +linear_2: Linear
        +linear_out: Linear
        +forward(m, mask)
    }
    
    HiCHead --> OuterProductMean
```

**Task-Specific Capabilities:**
- **Expression Prediction**: Linear head with optional ATAC integration
- **ATAC Accessibility**: Multi-layer perceptron with dropout regularization  
- **Hi-C Contact Maps**: Outer product attention mechanism for pairwise interactions
- **Distance Contact Maps**: Convolutional networks for spatial relationship modeling

**Sources:** [get_model/model/modules.py:239-259](), [get_model/model/modules.py:277-295](), [get_model/model/modules.py:364-374](), [get_model/model/modules.py:390-431](), [get_model/model/modules.py:297-341]()

### Loss and Metrics System

```mermaid
classDiagram
    class GETLoss {
        +cfg: LossConfig
        +losses: Dict[str, Tuple[Module, float]]
        +forward(pred, obs)
        +freeze_component(component_name)
    }
    
    class RegressionMetrics {
        +cfg: MetricsConfig
        +metrics: ModuleDict
        +_get_metric(metric_name)
        +forward(pred, obs)
    }
    
    class MNLLLoss {
        +forward(logps, true_counts)
    }
    
    class log1pMSELoss {
        +forward(log_predicted_counts, true_counts)
    }
    
    GETLoss --> MNLLLoss
    GETLoss --> log1pMSELoss
    RegressionMetrics --> "PearsonCorrCoef"
    RegressionMetrics --> "SpearmanCorrCoef"
    RegressionMetrics --> "MeanSquaredError"
    RegressionMetrics --> "R2Score"
```

**Loss Functions:**
- **Multi-component**: Weighted combination of task-specific losses
- **MNLL Loss**: Multinomial negative log-likelihood for count data
- **log1pMSE**: Mean squared error on log-transformed predictions

**Metrics:**
- **Correlation**: Pearson and Spearman correlation coefficients
- **Regression**: MSE and R² score for continuous predictions

**Sources:** [get_model/model/model.py:125-158](), [get_model/model/model.py:160-198](), [get_model/model/model.py:25-63](), [get_model/model/model.py:65-100]()

## Component Integration Patterns

### Model Composition

The GET models follow a consistent composition pattern:

1. **Input Processing**: `MotifScanner` converts sequences to motif scores
2. **Multi-modal Integration**: Pooling modules combine motif scores with ATAC-seq data
3. **Region Embedding**: `RegionEmbed` projects features to transformer dimensions
4. **Sequence Modeling**: `GETTransformer` applies attention mechanisms
5. **Task Prediction**: Specialized heads generate task-specific outputs

### Configuration-Driven Assembly

Each component uses dataclass configurations for flexible parameterization:

```mermaid
classDiagram
    class BaseGETModelConfig {
        +freezed: bool | str
        +loss: LossConfig
        +metrics: MetricsConfig
    }
    
    class GETFinetuneModelConfig {
        +motif_scanner: MotifScannerConfig
        +atac_attention: ATACSplitPoolConfig
        +region_embed: RegionEmbedConfig
        +encoder: EncoderConfig
        +head_exp: ExpressionHeadConfig
    }
    
    class MotifScannerConfig {
        +num_motif: int
        +include_reverse_complement: bool
        +motif_prior: bool
        +learnable: bool
    }
    
    BaseGETModelConfig <|-- GETFinetuneModelConfig
    GETFinetuneModelConfig --> MotifScannerConfig
```

This modular design enables:
- **Flexible Architecture**: Easy composition of different component combinations
- **Experiment Configuration**: Hydra-based parameter management
- **Model Variants**: Systematic exploration of architectural choices

**Sources:** [get_model/model/model.py:200-205](), [get_model/model/model.py:387-398](), [get_model/model/modules.py:110-127]()

---