# Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/model/model.py](get_model/model/model.py)
- [get_model/model/modules.py](get_model/model/modules.py)
- [get_model/model/pooling.py](get_model/model/pooling.py)
- [get_model/model/transformer.py](get_model/model/transformer.py)

</details>



This document describes the high-level architecture of the GET (General Expression Transformer) foundation model system. It covers the core neural network components, data processing pipeline, and modular design patterns that enable multi-modal genomic modeling across different tasks like gene expression prediction, chromatin accessibility modeling, and 3D contact map prediction.

For information about specific dataset loading and preprocessing, see [Dataset System](#3). For training and inference workflows, see [Training and Inference](#5). For configuration management details, see [Configuration System](#6).

## Core Architecture Overview

The GET model architecture follows a modular transformer-based design that processes multi-modal genomic data through several key stages: motif scanning, region-level pooling, transformer encoding, and task-specific prediction heads.

```mermaid
graph TB
    subgraph "Input Processing"
        MS["MotifScanner"] --> MSOut["Motif Features (B, L, 639)"]
        SP["ATACSplitPool"] --> SPOut["Region Features (B, R, 800)"]
    end
    
    subgraph "Core Encoder"
        RE["RegionEmbed"] --> REOut["Embedded Features (B, R, 768)"]
        TR["GETTransformer"] --> TROut["Contextual Features (B, R, 768)"]
    end
    
    subgraph "Task Heads"
        EH["ExpressionHead"] --> EHOut["Expression Predictions"]
        AH["ATACHead"] --> AHOut["ATAC Predictions"] 
        HH["HiCHead"] --> HHOut["Contact Map Predictions"]
        MH["MaskHead"] --> MHOut["Masked Predictions"]
    end
    
    MSOut --> SP
    SPOut --> RE
    REOut --> TR
    TROut --> EH
    TROut --> AH
    TROut --> HH
    TROut --> MH
```

**Sources:** [get_model/model/model.py:316-430](), [get_model/model/modules.py:129-217](), [get_model/model/transformer.py:301-367]()

## BaseGETModel Framework

The `BaseGETModel` class provides the foundational architecture pattern that all GET model variants inherit from. This abstract base class defines the core interfaces for model initialization, data processing, loss computation, and parameter management.

```mermaid
classDiagram
    class BaseGETModel {
        +cfg: BaseConfig
        +loss: GETLoss
        +metrics: RegressionMetrics
        +get_input(batch) dict
        +forward(batch) Tensor
        +before_loss(output, batch) tuple
        +after_loss(loss) Tensor
        +freeze_layers(patterns, invert) void
    }
    
    class GETPretrain {
        +motif_scanner: MotifScanner
        +atac_attention: ATACSplitPool
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_mask: nn.Linear
        +mask_token: nn.Parameter
    }
    
    class GETFinetune {
        +motif_scanner: MotifScanner
        +atac_attention: ATACSplitPool
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_exp: ExpressionHead
    }
    
    class GETRegionFinetune {
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_exp: ExpressionHead
        +cls_token: nn.Parameter
    }
    
    BaseGETModel <|-- GETPretrain
    BaseGETModel <|-- GETFinetune
    BaseGETModel <|-- GETRegionFinetune
```

**Sources:** [get_model/model/model.py:207-291](), [get_model/model/model.py:316-372](), [get_model/model/model.py:400-448](), [get_model/model/model.py:554-589]()

## Data Processing Pipeline

The GET architecture processes genomic sequences through a multi-stage pipeline that combines sequence-level motif scanning with region-level aggregation and contextual encoding.

### Motif Scanning Stage

The `MotifScanner` module performs convolution-based transcription factor binding site detection using pre-trained position weight matrices (PWMs).

```mermaid
flowchart TD
    Input["One-hot Sequence (B, L, 4)"] --> Conv["Conv1d(4, 1274, 29)"]
    Conv --> PWM["PWM Initialization (637 motifs × 2)"]
    PWM --> RC["Reverse Complement Aggregation"]
    RC --> Norm["Motif Normalization"]
    Norm --> Output["Motif Scores (B, L, 639)"]
    
    subgraph "Configuration"
        Config["MotifScannerConfig"] --> Include["include_reverse_complement: bool"]
        Config --> Prior["motif_prior: bool"]  
        Config --> Learn["learnable: bool"]
    end
```

**Sources:** [get_model/model/modules.py:129-225](), [get_model/model/modules.py:177-217]()

### Region-Level Pooling

The `ATACSplitPool` module integrates motif features with ATAC-seq accessibility data at the genomic region level, combining convolution and pooling operations.

```mermaid
graph LR
    subgraph "Motif Path"
        M1["Motif Features (B, L, 639)"] --> MP["Mean Pool by Region"]
        MP --> MR["Region Motifs (B, R, 639)"]
    end
    
    subgraph "Joint Path"
        M2["Motif Features (B, L, 639)"] --> PP1["Patch Pool (25bp bins)"]
        A["ATAC Signal (B, L, 1)"] --> PP2["Patch Pool (25bp bins)"]
        PP1 --> AC["ATAC Conv1d(1, 16, 3)"]
        PP2 --> AC
        AC --> JC["Joint Conv1d(655, 16, 3)"]
        JC --> JR["Joint Regions (B, R, 16)"]
    end
    
    MR --> Concat["Concatenate"]
    JR --> Concat
    Concat --> Final["Final Features (B, R, 655)"]
```

**Sources:** [get_model/model/modules.py:839-975](), [get_model/model/modules.py:894-937]()

## Transformer Architecture

The `GETTransformer` provides the core contextual encoding layer, implementing a standard Vision Transformer architecture adapted for genomic regions.

### Core Transformer Components

```mermaid
graph TB
    subgraph "Block Structure"
        Input["Input (B, R, 768)"] --> LN1["LayerNorm"]
        LN1 --> Attn["Multi-Head Attention"]
        Attn --> DP1["DropPath"]
        DP1 --> Add1["Residual Add"]
        Input --> Add1
        
        Add1 --> LN2["LayerNorm"]
        LN2 --> MLP["MLP (768 → 3072 → 768)"]
        MLP --> DP2["DropPath"]  
        DP2 --> Add2["Residual Add"]
        Add1 --> Add2
    end
    
    subgraph "Attention Variants"
        StdAttn["Attention"] --> Flash["flash_attn support"]
        StdAttn --> Mask["attention_mask support"]
        StdAttn --> Bias["attention_bias support"]
    end
```

**Sources:** [get_model/model/transformer.py:301-367](), [get_model/model/transformer.py:15-99](), [get_model/model/transformer.py:180-257]()

### Contact Map Integration

For Hi-C contact prediction, specialized transformer variants integrate pairwise distance information through outer product operations.

```mermaid
sequenceDiagram
    participant Input as "Region Embeddings"
    participant Transformer as "GETTransformerWithContactMap" 
    participant Distance as "Distance Map"
    participant Output as "Fused Contact Map"
    
    Input->>Transformer: Forward pass through blocks
    loop Each Layer
        Transformer->>Transformer: Self-attention + MLP
        Transformer->>Distance: Outer sum of embeddings
        Distance->>Distance: Accumulate features
    end
    Transformer->>Output: Final embeddings + distance map
```

**Sources:** [get_model/model/transformer.py:370-426](), [get_model/model/transformer.py:417-420]()

## Task-Specific Heads

The GET architecture supports multiple prediction tasks through specialized output heads that operate on the contextual embeddings from the transformer encoder.

### Expression Prediction

The `ExpressionHead` performs gene expression level prediction using a simple linear transformation with optional ATAC signal integration.

| Component | Input Dim | Output Dim | Activation |
|-----------|-----------|------------|------------|
| `ExpressionHead` | 768 | 2 | Softplus |
| `ATACHead` | 768 | 1 | Softplus |

**Sources:** [get_model/model/modules.py:239-258](), [get_model/model/modules.py:277-294]()

### Contact Map Prediction  

The `HiCHead` uses an outer product mechanism to predict pairwise region interactions for 3D genome organization modeling.

```mermaid
graph LR
    Embed["Region Embeddings (B, R, 768)"] --> LN["LayerNorm"]
    LN --> Split["Split to Q, K"]
    Split --> OuterProd["OuterProductMean"]
    OuterProd --> ContactMap["Contact Map (B, R, R, 1)"]
    
    subgraph "OuterProductMean"
        Linear1["Linear(768, 16)"] --> Outer["Outer Product"]
        Linear2["Linear(768, 16)"] --> Outer
        Outer --> LinearOut["Linear(256, 1)"]
    end
```

**Sources:** [get_model/model/modules.py:364-373](), [get_model/model/modules.py:297-340]()

## Loss and Metrics System

The `GETLoss` framework provides flexible multi-task loss computation with configurable loss components and weights.

```mermaid
graph TD
    Config["LossConfig"] --> Components["loss.components"]
    Config --> Weights["loss.weights"]
    
    Components --> MSE["MSELoss"]
    Components --> MNLL["MNLLLoss"]
    Components --> L1MSE["log1pMSELoss"]
    
    Weights --> MSEWeight["exp: 1.0"]
    Weights --> ATACWeight["atac: 0.5"]
    Weights --> HiCWeight["hic: 0.1"]
    
    MSE --> GETLoss["GETLoss.forward()"]
    MNLL --> GETLoss
    L1MSE --> GETLoss
    MSEWeight --> GETLoss
    ATACWeight --> GETLoss
    HiCWeight --> GETLoss
```

**Sources:** [get_model/model/model.py:125-158](), [get_model/model/model.py:25-62](), [get_model/model/model.py:65-99]()

## Model Variants and Specializations

The GET architecture supports multiple specialized model variants for different genomic modeling tasks:

| Model Class | Primary Use Case | Key Components |
|-------------|------------------|----------------|
| `GETPretrain` | Self-supervised pre-training | `mask_token`, `head_mask` |
| `GETFinetune` | Gene expression prediction | `head_exp` |
| `GETRegionFinetune` | Region-based modeling | `cls_token` | 
| `GETChrombpNet` | ATAC-seq profile prediction | `ConvPool`, profile heads |
| `DistanceContactMap` | Distance-based contact prediction | Conv2D layers |

**Sources:** [get_model/model/model.py:316-371](), [get_model/model/model.py:400-447](), [get_model/model/model.py:554-588](), [get_model/model/model.py:1129-1194](), [get_model/model/model.py:749-805]()

## Configuration and Extensibility

The architecture leverages dataclass-based configuration objects that define model parameters and enable easy experimentation with different architectural choices.

```mermaid
classDiagram
    class BaseConfig {
        +freezed: bool|str
    }
    
    class GETFinetuneModelConfig {
        +motif_scanner: MotifScannerConfig
        +atac_attention: ATACSplitPoolConfig  
        +region_embed: RegionEmbedConfig
        +encoder: EncoderConfig
        +head_exp: ExpressionHeadConfig
    }
    
    class EncoderConfig {
        +num_heads: int
        +embed_dim: int
        +num_layers: int
        +flash_attn: bool
    }
    
    BaseConfig <|-- GETFinetuneModelConfig
    GETFinetuneModelConfig --> EncoderConfig
```

**Sources:** [get_model/model/modules.py:30-38](), [get_model/model/model.py:387-398](), [get_model/model/model.py:114-123]()

---