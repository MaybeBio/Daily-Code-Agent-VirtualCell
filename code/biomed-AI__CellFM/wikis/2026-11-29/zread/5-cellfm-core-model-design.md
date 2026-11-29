

The CellFM model represents a sophisticated foundation model architecture specifically designed for single-cell transcriptomics analysis. This documentation explores the core architectural components, design principles, and implementation details that enable CellFM to handle the unique challenges of single-cell data including sparsity, high dimensionality, and batch effects.

## Architecture Overview

CellFM implements a transformer-based architecture with specialized encoders and decoders tailored for gene expression data. The model consists of four primary components working in concert: a main CellFM class, ValueEncoder for expression encoding, and two complementary decoders for reconstruction tasks.

```mermaid
graph TB
    A[Input Data] --> B[CellFM Model]
    B --> C[ValueEncoder]
    B --> D[Retention Layers]
    B --> E[ValueDecoder]
    B --> F[CellwiseDecoder]
    
    C --> G[Expression Embeddings]
    D --> H[Contextual Features]
    E --> I[Gene-wise Predictions]
    F --> J[Cell-wise Predictions]
    
    subgraph "Core Components"
        B
        C
        D
        E
        F
    end
    
    subgraph "Outputs"
        I
        J
        K[Classification Head]
    end
```

## Core Model Components

### CellFM Main Class

The `CellFM` class serves as the central orchestrator of the entire architecture [model.py#L14-L170]. It manages the embedding layers, attention mechanisms, and coordinates between encoding and decoding operations.

**Key Architecture Elements:**

- **Gene Embeddings**: Learnable embeddings for each gene with dimension `cfg.enc_dims` [model.py#L24-L26]
- **CLS Token**: Special classification token for global cell representation [model.py#L27]
- **Zero Embedding**: Dedicated embedding for handling zero values in sparse data [model.py#L28]
- **Retention Layers**: Multi-layer attention mechanism for contextual understanding [model.py#L32-L38]

> [!TIP]
> The model uses a dual-phase encoding strategy where the first half of retention layers handles masked attention while the second half processes unmasked sequences, enabling robust handling of sparse single-cell data.

### ValueEncoder Architecture

The `ValueEncoder` transforms raw gene expression values into meaningful embeddings [model.py#L171-L194]. This component is critical for handling the unique characteristics of single-cell data:

- **Expression Processing**: Uses a feed-forward network to encode expression values [model.py#L174]
- **Mask Handling**: Separates processing of masked vs. unmasked expression values [model.py#L185-L188]
- **Flexible Input**: Supports both 2D and 3D input tensors for different use cases

### Dual Decoder System

CellFM employs two complementary decoder architectures for different reconstruction perspectives:

#### ValueDecoder
Focuses on gene-wise expression reconstruction [model.py#L217-L243]:
- **Architecture**: Two-layer feed-forward network with LeakyReLU activation [model.py#L222-L224]
- **Zero Prediction**: Optional zero-inflated prediction head for handling dropout events [model.py#L227-L234]

#### CellwiseDecoder
Implements cell-wise reconstruction through attention mechanisms [model.py#L244-L270]:
- **Attention Mechanism**: Uses batch matrix multiplication for cell-gene interactions [model.py#L264]
- **Zero Detection**: Separate zero prediction branch for dropout modeling [model.py#L258-L259]

## Data Flow and Processing Pipeline

The model processes input data through a sophisticated pipeline that handles the unique challenges of single-cell transcriptomics:

```mermaid
flowchart LR
    A[Raw Expression] --> B[ValueEncoder]
    C[Gene Indices] --> D[Gene Embeddings]
    B --> E[Expression Embeddings]
    D --> E
    E --> F[CLS Token Addition]
    F --> G[Retention Layers]
    G --> H[Split Embeddings]
    H --> I[ValueDecoder]
    H --> J[CellwiseDecoder]
    I --> K[Gene Predictions]
    J --> L[Cell Predictions]
```

**Encoding Process** [model.py#L87-L118]:
1. **Gene Embedding Lookup**: Retrieves gene-specific embeddings [model.py#L89]
2. **Expression Encoding**: Processes expression values through ValueEncoder [model.py#L90]
3. **Length Scaling**: Applies sequence length normalization [model.py#L91]
4. **Token Composition**: Combines gene and expression embeddings with CLS token [model.py#L96-L98]
5. **Retention Processing**: Applies multi-layer attention with masking [model.py#L102-L117]

**Decoding and Loss Computation** [model.py#L125-L169]:
The model supports multiple loss functions depending on configuration:
- **Reconstruction Loss**: MSE loss for both gene-wise and cell-wise predictions [model.py#L150-L152]
- **Zero-Inflated Loss**: Binary cross-entropy for dropout modeling [model.py#L154-L157]
- **Classification Loss**: Cross-entropy for cell type classification [model.py#L158-L166]

## Configuration and Scalability

CellFM supports flexible configuration through the `Config` class [config.py#L1-L26]:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `enc_dims` | 1536 | Embedding dimension for encoder layers |
| `enc_nlayers` | 40 | Number of retention layers |
| `enc_num_heads` | 48 | Number of attention heads |
| `nonz_len` | 2048 | Maximum non-zero genes per cell |
| `add_zero` | False | Enable zero-inflated modeling |
| `pad_zero` | True | Zero padding strategy |

> [!TIP]
> The model architecture is designed to scale from 80M parameter configurations for rapid prototyping to full-scale models for production use, with the `Config_80M` class providing a lightweight alternative [config.py#L27-L57].

## Advanced Features

### Classification Head

When enabled, CellFM includes a sophisticated classification mechanism [model.py#L41-L58]:
- **Cluster Embeddings**: Learnable representations for each cell type [model.py#L44-L46]
- **Dual Classification**: Both attention-based and projection-based classifiers [model.py#L136-L140]
- **Class Weighting**: Supports imbalanced datasets through configurable weights [model.py#L42-L43]

### LoRA Integration

The model supports Low-Rank Adaptation for parameter-efficient fine-tuning [model.py#L35], enabling rapid adaptation to new tasks or domains while maintaining the foundation model's capabilities.

## Implementation Considerations

The CellFM architecture demonstrates several key design principles for single-cell foundation models:

1. **Sparsity Handling**: Specialized mechanisms for zero-inflated data and variable gene detection
2. **Scalability**: Modular design supporting different model sizes and computational budgets
3. **Flexibility**: Multi-task learning capabilities for reconstruction, classification, and zero-shot inference
4. **Efficiency**: Optimized attention patterns and memory management for large-scale single-cell datasets

This architectural design enables CellFM to serve as a versatile foundation model for various single-cell analysis tasks while maintaining high performance and computational efficiency.

## Next Steps

For deeper understanding of the attention mechanisms, explore [ERetNet Framework Implementation](6-eretnet-framework-implementation). To understand parameter-efficient adaptation strategies, see [LoRA Parameter Efficiency](7-lora-parameter-efficiency). For practical training guidance, refer to [Training Configuration and Hyperparameters](8-training-configuration-and-hyperparameters).