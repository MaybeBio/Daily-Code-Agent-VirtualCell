# Model Architectures

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [mhatten_lora.py](mhatten_lora.py)
- [model.py](model.py)

</details>



This document provides detailed technical documentation of the model architectures implemented in the UniCure system. It covers the core transformer-based foundation models, the multimodal UniCure architecture, LoRA adaptation mechanisms, and various fine-tuned model variants. For information about the training infrastructure and workflows, see [Training Infrastructure](#4.3). For data processing components that feed these models, see [Data Processing Pipeline](#4.2).

## Core Architecture Overview

The UniCure system implements a hierarchical model architecture built on transformer foundations with parameter-efficient fine-tuning capabilities. The system consists of several key architectural components working together to process multimodal biological and chemical data.

```mermaid
graph TB
    subgraph "Foundation Layer"
        A[TransformerModel]
        A_details["33 layers, d_model=1280, nhead=20"]
    end
    
    subgraph "Adaptation Layer"
        B[UCE_MHAttenLoRA]
        B_details["LoRA on layers 23-33, MultiheadAttention targets"]
    end
    
    subgraph "Core Models"
        C[UniCure]
        C_details["Sliding window cross-attention, FlexPert mechanism"]
        D[baselineModel]
        D_details["Simple feedforward, input_size=1792"]
        E[TranSiGen]
        E_details["VAE for perturbation modeling"]
    end
    
    subgraph "Fine-tuned Variants"
        F[UniCureFTsc]
        F_details["978→1923 genes, single-cell adaptation"]
        G[UniCureFTtahoe] 
        G_details["1923→2990 genes, Tahoe dataset"]
        H[UniCureFT]
        H_details["Residual adaptation with alpha coefficient"]
        I[UniCureFT2]
        I_details["Alternative fine-tuning approach"]
    end
    
    A --> B
    B --> C
    C --> F
    F --> G
    C --> H
    C --> I
    
    A -.-> D
    A -.-> E
```

**Sources:** [model.py:71-530](), [mhatten_lora.py:1-60]()

## TransformerModel Architecture

The `TransformerModel` class serves as the foundational architecture for the UCE (Universal Cell Embedding) component. It implements a 33-layer transformer encoder with specialized components for biological sequence processing.

### Architecture Components

| Component | Configuration | Purpose |
|-----------|--------------|---------|
| Model Dimension | `d_model=1280` | Hidden state dimensionality |
| Attention Heads | `nhead=20` | Multi-head attention configuration |
| Layers | `nlayers=33` | Transformer encoder depth |
| Hidden Dimension | `d_hid=3200` | Feedforward network size |
| Max Sequence Length | `max_len=1536` | Positional encoding limit |

The model processes biological sequences through several key stages:

1. **Input Encoding**: Linear projection from `token_dim` to `d_model` with GELU activation and LayerNorm
2. **Positional Encoding**: Sinusoidal positional embeddings for sequence position awareness
3. **Transformer Encoding**: 33-layer transformer encoder with attention masking
4. **Decoding**: Multi-stage decoder producing gene embeddings and cell representations

```mermaid
flowchart LR
    A["Input Tokens"] --> B["encoder: Linear+GELU+LayerNorm"]
    B --> C["pos_encoder: PositionalEncoding"]
    C --> D["transformer_encoder: 33 TransformerEncoderLayers"]
    D --> E["decoder: 4-layer MLP"]
    D --> F["binary_decoder: 4-layer classifier"]
    E --> G["Gene Output"]
    E --> H["Cell Embedding (CLS token)"]
    F --> I["Binary Predictions"]
```

**Sources:** [model.py:71-131]()

## UCE_MHAttenLoRA Implementation

The `UCE_MHAttenLoRA` class provides parameter-efficient fine-tuning through Low-Rank Adaptation specifically targeting MultiheadAttention modules in the transformer layers.

### LoRA Configuration

The implementation applies LoRA selectively to transformer layers 23-33 by default, focusing adaptation on the higher-level attention mechanisms:

```mermaid
graph TD
    A["TransformerModel (33 layers)"] --> B["Layer Selection Logic"]
    B --> C["Layers 0-22: Frozen"]
    B --> D["Layers 23-33: LoRA Applied"]
    D --> E["MultiheadAttention Modules"]
    E --> F["Low-rank decomposition: A·B matrices"]
    F --> G["Rank parameter configurable"]
```

Key features:
- **Selective Layer Targeting**: Only applies LoRA to specified transformer layers via `target_layer_indices`
- **Path-based Module Detection**: Uses string path parsing to identify MultiheadAttention modules
- **Configurable Rank**: Supports variable rank parameters for different adaptation strengths

**Sources:** [mhatten_lora.py:4-60]()

## UniCure Multimodal Architecture

The `UniCure` class implements the core multimodal architecture that integrates cell and drug representations through a sliding window cross-attention mechanism (FlexPert).

### Sliding Window Cross-Attention

The UniCure model processes high-dimensional embeddings through configurable sliding windows:

| Parameter | Default Value | Purpose |
|-----------|---------------|---------|
| `drug_window_size` | 32 | Drug embedding window size |
| `drug_slide_step` | 16 | Drug window sliding step |
| `cell_window_size` | 32 | Cell embedding window size |
| `cell_slide_step` | 16 | Cell window sliding step |
| `hidden_dim` | 64 | Attention hidden dimension |

### Forward Pass Modes

The UniCure model supports multiple forward pass modes for different training and inference scenarios:

```mermaid
graph LR
    A["UniCure.forward()"] --> B{"mode parameter"}
    B -->|"baseline"| C["baseline_forward()"]
    B -->|"generate_emb"| D["generate_uce_lora_emb()"]
    B -->|"baseline_without_uce"| E["baseline_without_uce_forward()"]
    B -->|"pertrub_forward"| F["pertrub_forward()"]
    
    C --> G["Cell-only processing via UCE-LoRA"]
    D --> H["Generate cell embeddings"]
    E --> I["Process without UCE backbone"]
    F --> J["Cell-drug cross-attention"]
```

### Cross-Attention Mechanism

The perturbation forward pass implements cross-attention between cell and drug representations:

1. **Window Generation**: Both cell and drug embeddings are processed through sliding windows using `torch.nn.functional.unfold`
2. **Projection Mapping**: 
   - Query (Q): `cell_window_size → hidden_dim`
   - Key (K): `drug_window_size → hidden_dim` 
   - Value (V): `drug_window_size → hidden_dim`
3. **Attention Computation**: Scaled dot-product attention with softmax normalization
4. **Fusion Decoding**: Multi-layer decoder processes fused representations

**Sources:** [model.py:133-255]()

## Fine-Tuned Model Variants

The system includes several specialized fine-tuned variants designed for different experimental scenarios and gene expression scales.

### UniCureFTsc (Single-Cell Adaptation)

Adapts the base UniCure model from 978 to 1923 genes for single-cell applications:

```mermaid
graph LR
    A["Pretrained UniCure (978 genes)"] --> B["Linear: 978→2048"]
    B --> C["ReLU + Dropout(0.2)"]
    C --> D["Linear: 2048→1923"]
    D --> E["Single-cell Output"]
```

### UniCureFTtahoe (Tahoe Dataset)

Extends single-cell models to 2990 genes for the Tahoe dataset:

```mermaid
graph LR
    A["UniCureFTsc (1923 genes)"] --> B["Linear: 1923→4096"]
    B --> C["ReLU + Dropout(0.2)"]
    C --> D["Linear: 4096→2990"]
    D --> E["Tahoe Output"]
```

### UniCureFT (Residual Adaptation)

Implements residual connections with configurable adaptation strength:

```python
# Forward pass with alpha coefficient
out = pretrained_model("pertrub_forward", cell, drug)
adapt = adaptor(out)  
out = out + (alpha * adapt)  # Residual connection
```

The `alpha` parameter controls adaptation strength, where 0 preserves the pretrained model and 1 applies full adaptation.

**Sources:** [model.py:257-331]()

## Baseline and Comparison Models

### baselineModel

A simple feedforward architecture for comparison studies:

- **Input**: 1792-dimensional concatenated features
- **Architecture**: Single hidden layer (2048 units) with ReLU activation
- **Output**: Configurable dimension (default 1000)

### TranSiGen VAE

A Variational Autoencoder implementation for perturbation modeling with dual encoders and decoders for handling paired/unpaired data scenarios. Features configurable encoder/decoder depths and latent dimensionality.

**Sources:** [model.py:341-528]()

## Model Configuration Parameters

### Standard Configurations

| Model | Input Dim | Hidden Dim | Output Dim | Layers | Special Features |
|-------|-----------|------------|------------|---------|------------------|
| TransformerModel | token_dim | 1280 | configurable | 33 | Positional encoding, CLS token |
| UniCure | 1280 (cell) + 512 (drug) | 64 | 978 | N/A | Sliding windows, cross-attention |
| UCE_MHAttenLoRA | N/A | N/A | N/A | 23-33 | LoRA rank configurable |
| UniCureFTsc | 978 | 2048 | 1923 | 2 | Single-cell adaptation |
| UniCureFTtahoe | 1923 | 4096 | 2990 | 2 | Tahoe dataset support |

### Memory and Computational Requirements

The model architectures are designed for multi-GPU training environments:
- **TransformerModel**: ~500M parameters (33 layers × 1280 dim)
- **UniCure**: Additional ~50M parameters for cross-attention components
- **LoRA Adaptation**: Minimal parameter overhead (~1-5% of base model)

**Sources:** [model.py:71-530](), [mhatten_lora.py:1-60]()

---