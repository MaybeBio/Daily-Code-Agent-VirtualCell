# Core Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [__pycache__/attention.cpython-39.pyc](__pycache__/attention.cpython-39.pyc)
- [__pycache__/model.cpython-39.pyc](__pycache__/model.cpython-39.pyc)
- [__pycache__/retention.cpython-39.pyc](__pycache__/retention.cpython-39.pyc)

</details>



This document describes the technical architecture of CellFM, including its neural network components, encoder-decoder structure, and the retention mechanisms that form the foundation of the model. It covers the core classes, data flow, and architectural design principles that enable CellFM to process single-cell RNA sequencing data effectively.

For information about model training and optimization, see [Training CellFM](#4). For details about data preprocessing pipelines, see [Data Processing](#3). For configuration management, see [Configuration System](#2.2).

## Architecture Overview

CellFM implements a transformer-based foundation model with several key architectural innovations specifically designed for single-cell genomics data. The model follows an encoder-decoder architecture with retention mechanisms replacing traditional attention layers for improved efficiency and biological interpretability.

```mermaid
graph TB
    subgraph "Input Processing"
        A[raw_nzdata] --> B["ValueEncoder"]
        C[gene_indices] --> D["Gene Embeddings"]
        E[zero_indices] --> F["Zero Embeddings"]
    end
    
    subgraph "CellFM Core"
        G["CellFM"] --> H["Encoder Stack"]
        H --> I["RetentionLayer[]"]
        I --> J["CrossRetentionLayer[]"]
        J --> K["Value Processing"]
    end
    
    subgraph "Decoder Components"
        L["ValueDecoder"] --> M["Expression Reconstruction"]
        N["CellwiseDecoder"] --> O["Cell Classification"]
        P["classifier"] --> Q["Label Prediction"]
    end
    
    B --> G
    D --> G
    F --> G
    
    K --> L
    K --> N
    K --> P
    
    classDef core fill:#f9f9f9
    classDef input fill:#e8f4f8
    classDef decoder fill:#f0f8e8
    
    class G,H,I,J,K core
    class A,B,C,D,E,F input
    class L,M,N,O,P,Q decoder
```

**Sources:** [model.py](), [retention.py](), [attention.py]()

## Core Model Components

The `CellFM` class serves as the main model container, orchestrating the interaction between encoders, retention layers, and decoders. The architecture is built around several key components that work together to process single-cell expression data.

```mermaid
graph LR
    subgraph "CellFM Class Structure"
        A["CellFM.__init__"] --> B["gene_emb: Parameter"]
        A --> C["cls_token: Parameter"]
        A --> D["zero_emb: Parameter"]
        A --> E["value_enc: ValueEncoder"]
        A --> F["encoder: CellList[RetentionLayer]"]
        A --> G["value_dec: ValueDecoder"]
        A --> H["cellwise_dec: CellwiseDecoder"]
        A --> I["classifier: Dense"]
    end
    
    subgraph "Forward Pass Methods"
        J["encode()"] --> K["Expression + Gene Embeddings"]
        L["forward()"] --> M["Encoded Representations"]
        N["construct()"] --> O["Loss Computation"]
    end
    
    B --> J
    C --> J
    D --> J
    E --> J
    F --> J
    
    K --> L
    L --> N
    G --> N
    H --> N
    I --> N
```

**Sources:** [model.py:1-100]()

### Gene and Value Encoding

The model processes gene expression data through specialized encoding mechanisms:

| Component | Class | Purpose |
|-----------|-------|---------|
| Gene Embeddings | `Parameter` | Learnable representations for each gene |
| Value Encoder | `ValueEncoder` | Encodes expression values with masking support |
| Zero Embeddings | `Parameter` | Special embeddings for unexpressed genes |
| CLS Token | `Parameter` | Classification token for cell-level tasks |

The `ValueEncoder` implements a sophisticated encoding scheme that handles both masked and unmasked expression values:

```mermaid
graph TB
    subgraph "ValueEncoder Architecture"
        A[expression_values] --> B["dense1: Dense"]
        B --> C["act: LeakyReLU"] 
        C --> D["split: Split"]
        D --> E["unmasked_values"]
        D --> F["masked_values"]
        E --> G["mul1: Mul"]
        F --> H["mul2: Mul"]
        I["mask_emb: Parameter"] --> G
        I --> H
    end
```

**Sources:** [model.py:180-220]()

## Retention Mechanisms

CellFM's core innovation lies in its retention mechanisms, which replace traditional attention layers. The retention architecture provides better handling of long sequences and biological interpretability.

### Multi-Head Retention (MHRetention)

The `MHRetention` class implements the core retention mechanism with support for LoRA fine-tuning:

```mermaid
graph TB
    subgraph "MHRetention Components"
        A["q_proj: Dense"] --> B["Query Projection"]
        C["k_proj: Dense"] --> D["Key Projection"] 
        E["v_proj: Dense"] --> F["Value Projection"]
        G["u_proj: Dense"] --> H["Update Projection"]
        I["o_proj: Dense"] --> J["Output Projection"]
    end
    
    subgraph "Kernel Functions"
        K["kernelQ: Kernel"] --> L["Query Kernel"]
        M["kernelK: Kernel"] --> N["Key Kernel"]
        O["kernelU: Kernel"] --> P["Update Kernel"]
    end
    
    subgraph "LoRA Support"
        Q["lora_q: lora_block"] --> A
        R["lora_k: lora_block"] --> C
        S["lora_v: lora_block"] --> E
        T["lora_u: lora_block"] --> G
        U["lora_o: lora_block"] --> I
    end
    
    B --> V["Retention Computation"]
    D --> V
    F --> V
    H --> V
    L --> V
    N --> V
    P --> V
    V --> J
```

**Sources:** [retention.py:70-150]()

### Retention Layer Composition

The model uses two types of retention layers:

| Layer Type | Class | Function |
|------------|-------|----------|
| Self-Retention | `RetentionLayer` | Processes within-sequence dependencies |
| Cross-Retention | `CrossRetentionLayer` | Handles inter-sequence interactions |

```mermaid
graph LR
    subgraph "RetentionLayer Structure"
        A["attn: MHRetention"] --> B["Self-Attention"]
        C["ffn: GatedLinearUnit"] --> D["Feed-Forward"]
        E["post_norm1: LayerNorm"] --> F["Normalization"]
        G["post_norm2: LayerNorm"] --> H["Output Norm"]
        
        B --> E
        D --> G
        F --> I["Residual Connection"]
        H --> I
    end
```

**Sources:** [retention.py:280-320]()

## Decoder Architecture

CellFM employs multiple specialized decoders for different downstream tasks:

### Value Decoder

The `ValueDecoder` reconstructs gene expression values and optionally predicts zero-expression probabilities:

```mermaid
graph TB
    subgraph "ValueDecoder Components"
        A["w1: Dense"] --> B["Hidden Layer"]
        B --> C["act: Sigmoid"]
        C --> D["w2: Dense"] 
        D --> E["Expression Output"]
        
        F["zero_logit: Sequential"] --> G["Zero Probability"]
        G --> H["Binary Classification"]
    end
    
    I["cell_embeddings"] --> A
    I --> F
    
    classDef optional fill:#f0f0f0,stroke-dasharray: 5 5
    class F,G,H optional
```

**Sources:** [model.py:240-280]()

### Cellwise Decoder

The `CellwiseDecoder` performs cell-level classification tasks:

```mermaid
graph LR
    A["cell_emb"] --> B["map: Dense"]
    B --> C["bmm: BatchMatMul"]
    D["key_matrix"] --> C
    C --> E["cell_predictions"]
    
    F["zero_query"] --> G["zero_prob_head"]
    G --> H["zero_probabilities"]
```

**Sources:** [model.py:290-330]()

## Normalization and Regularization

CellFM implements several specialized normalization and regularization techniques:

| Component | Class | Purpose |
|-----------|-------|---------|
| SRMSNorm | `SRMSNorm` | Scaled RMS normalization for stable training |
| DropPath | `DropPath` | Stochastic depth for regularization |
| SiLU | `SiLU` | Swish activation function |

```mermaid
graph TB
    subgraph "SRMSNorm Implementation"
        A[input_tensor] --> B["norm: LpNorm"]
        B --> C["add: Add"]
        C --> D["div: Div"]
        E["scale: Parameter"] --> D
        F["eps: Tensor"] --> C
        D --> G[normalized_output]
    end
```

**Sources:** [retention.py:15-35]()

## Loss Functions and Training Objectives

The model supports multiple training objectives through specialized loss functions:

```mermaid
graph TB
    subgraph "Training Objectives"
        A["Expression Reconstruction"] --> B["MaskedMSE"]
        C["Cell Classification"] --> D["CrossEntropy"] 
        E["Zero Expression"] --> F["BCE"]
        G["Gene Function"] --> H["NLLLoss"]
    end
    
    subgraph "Loss Computation Flow"
        I["construct()"] --> J["Forward Pass"]
        J --> K["Loss Aggregation"]
        K --> L["Backward Pass"]
    end
    
    B --> K
    D --> K
    F --> K
    H --> K
```

**Sources:** [model.py:150-200]()

## Model Variants and Configuration

CellFM supports different model sizes and configurations through the configuration system:

| Parameter | Small Model | Large Model |
|-----------|-------------|-------------|
| `enc_dims` | 512 | 1024 |
| `enc_nlayers` | 12 | 24 |
| `enc_num_heads` | 8 | 16 |
| `dropout` | 0.1 | 0.1 |

The architecture is designed to be modular and configurable, allowing for easy scaling and adaptation to different computational resources and task requirements.

**Sources:** [model.py:1-50](), [retention.py](), [attention.py]()

---