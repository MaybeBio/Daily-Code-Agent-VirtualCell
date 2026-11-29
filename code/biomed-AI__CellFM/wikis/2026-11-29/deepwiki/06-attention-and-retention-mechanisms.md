# Attention and Retention Mechanisms

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [__pycache__/attention.cpython-39.pyc](__pycache__/attention.cpython-39.pyc)
- [__pycache__/retention.cpython-39.pyc](__pycache__/retention.cpython-39.pyc)

</details>



This document covers the attention and retention mechanisms that form the core computational components of CellFM's transformer-based architecture. These mechanisms handle sequence modeling and feature interaction for single-cell gene expression data.

For information about the overall model architecture, see [Core Architecture](#2). For details about LoRA fine-tuning that modifies these mechanisms, see [LoRA Fine-tuning](#2.4).

## Overview

CellFM implements both traditional attention mechanisms and newer retention mechanisms as alternatives for sequence modeling. The retention mechanisms offer computational advantages while maintaining modeling capacity for single-cell data processing.

```mermaid
graph TB
    subgraph "Attention Mechanisms"
        FA["FullAttention"]
        AL["AttentionLayer"] 
        FFN["ffn"]
    end
    
    subgraph "Retention Mechanisms"
        MHR["MHRetention"]
        RL["RetentionLayer"]
        CRL["CrossRetentionLayer"]
        GLU["GatedLinearUnit"]
    end
    
    subgraph "Supporting Components"
        SILU["SiLU"]
        NORM["SRMSNorm"]
        DP["DropPath"]
        K["Kernel"]
    end
    
    FA --> AL
    FFN --> AL
    
    MHR --> RL
    MHR --> CRL
    GLU --> RL
    GLU --> CRL
    
    SILU --> GLU
    NORM --> RL
    NORM --> CRL
    DP --> RL
    K --> MHR
```

**Sources:** [attention.py](), [retention.py]()

## Full Attention Implementation

The `FullAttention` class provides standard multi-head attention with query, key, and value projections. It supports position encoding and attention masking for single-cell data sequences.

### FullAttention Architecture

```mermaid
graph LR
    Input["x"] --> QProj["q_proj"]
    Input --> KProj["k_proj"] 
    Input --> VProj["v_proj"]
    
    QProj --> Q["Q"]
    KProj --> K["K"]
    VProj --> V["V"]
    
    Q --> QKMul["QK_matmul"]
    K --> QKMul
    QKMul --> Scale["scale"]
    Scale --> Mask["MaskedFill"]
    Mask --> Softmax["softmax"]
    Softmax --> QKVMul["QKV_matmul"]
    V --> QKVMul
    QKVMul --> ToOut["to_out"]
    ToOut --> Output["output"]
```

Key components of `FullAttention`:

| Component | Purpose |
|-----------|---------|
| `q_proj`, `k_proj`, `v_proj` | Linear projections for Q, K, V |
| `QK_matmul` | Compute attention scores |
| `scale` | Scale factor (1/√d_k) |
| `softmax` | Attention weight normalization |
| `MaskedFill` | Apply attention masks |
| `to_out` | Output projection |

**Sources:** [attention.py:1-50]()

### AttentionLayer Integration

The `AttentionLayer` combines `FullAttention` with feed-forward processing and residual connections:

```mermaid
graph TD
    Input["x"] --> Norm1["norm1"]
    Norm1 --> Attention["FullAttention"]
    Attention --> Add1["add (residual)"]
    Input --> Add1
    Add1 --> Norm2["norm2"] 
    Norm2 --> FFN["ffn"]
    FFN --> Add2["add (residual)"]
    Add1 --> Add2
    Add2 --> Output["output"]
```

**Sources:** [attention.py:51-100]()

## Multi-Head Retention Mechanism

The `MHRetention` class implements the retention mechanism as an alternative to attention. It uses retention weights instead of attention weights for improved computational efficiency.

### MHRetention Components

```mermaid
graph TB
    subgraph "Input Processing"
        Input["x, y"] --> QProj["q_proj"]
        Input --> KProj["k_proj"]
        Input --> VProj["v_proj"] 
        Input --> UProj["u_proj"]
    end
    
    subgraph "Kernel Functions"
        KQ["kernelQ"] --> QProj
        KK["kernelK"] --> KProj
        KU["kernelU"] --> UProj
    end
    
    subgraph "Retention Computation"
        QProj --> QKMul["qkmul"]
        KProj --> QKMul
        QKMul --> KVMul["kvmul"]
        VProj --> KVMul
        KVMul --> QKVMul["qkvmul"]
        UProj --> OUMul["oumul"]
        QKVMul --> OUMul
    end
    
    subgraph "Output"
        OUMul --> OProj["o_proj"]
        OProj --> Output["output"]
    end
```

Key features of `MHRetention`:

| Feature | Implementation |
|---------|----------------|
| Kernel functions | `kernelQ`, `kernelK`, `kernelU` apply ReLU activation |
| Multi-head processing | Reshape inputs to `[b, l, num_heads, head_dims]` |
| LoRA support | Optional low-rank adaptation via `use_lora()` |
| Position encoding | Support for `v_pos` positional information |
| Masking | `attn_mask` and `seq_mask` support |

**Sources:** [retention.py:100-200]()

### LoRA Integration

Both attention and retention mechanisms support LoRA fine-tuning through dedicated methods:

```mermaid
graph LR
    Original["Original Weights"] --> LoRA["LoRA Adaptation"]
    LoRA --> Combined["combine_weight()"]
    Combined --> Updated["Updated Weights"]
    
    subgraph "LoRA Components"
        LQ["lora_q"]
        LK["lora_k"] 
        LV["lora_v"]
        LU["lora_u"]
        LO["lora_o"]
    end
```

**Sources:** [retention.py:130-150]()

## Retention Layer Architecture

The `RetentionLayer` and `CrossRetentionLayer` classes integrate retention mechanisms with normalization and feed-forward processing.

### RetentionLayer Structure

```mermaid
graph TD
    Input["x"] --> PostNorm1["post_norm1"]
    PostNorm1 --> Retention["MHRetention"]
    Retention --> Add1["add (α * residual)"]
    Input --> Add1
    Add1 --> PostNorm2["post_norm2"]
    PostNorm2 --> FFN["GatedLinearUnit"]
    FFN --> DropPath["DropPath"]
    DropPath --> Add2["add (α * residual)"]
    Add1 --> Add2
    Add2 --> Output["output"]
```

Key differences from attention layers:
- Post-normalization instead of pre-normalization
- `GatedLinearUnit` instead of simple FFN
- Configurable residual scaling factor `α`
- Optional `DropPath` regularization

**Sources:** [retention.py:300-350]()

### CrossRetentionLayer

The `CrossRetentionLayer` enables cross-attention between different sequences:

```mermaid
graph TD
    Input["x, y"] --> PostNorm1["post_norm1(x)"]
    PostNorm1 --> Attention1["attn1(x, x)"]
    Attention1 --> Add1["add"]
    Input --> Add1
    
    Add1 --> PostNorm2["post_norm2"]
    Input --> PostNorm2
    PostNorm2 --> Attention2["attn2(x, y)"]
    Attention2 --> Add2["add"]
    Add1 --> Add2
    
    Add2 --> PostNorm3["post_norm3"]
    PostNorm3 --> FFN["GatedLinearUnit"]
    FFN --> Add3["add"]
    Add2 --> Add3
    Add3 --> Output["output"]
```

**Sources:** [retention.py:250-300]()

## Supporting Components

### Gated Linear Unit

The `GatedLinearUnit` provides gated feed-forward processing:

```mermaid
graph LR
    Input["x"] --> UProj["u_proj"] 
    Input --> VProj["v_proj"]
    UProj --> SiLU["SiLU"]
    VProj --> Mul["uvmul"]
    SiLU --> Mul
    Mul --> OProj["o_proj"]
    OProj --> Output["output"]
```

### Normalization and Regularization

| Component | Purpose | Implementation |
|-----------|---------|----------------|
| `SRMSNorm` | RMS normalization | Scale invariant normalization |
| `DropPath` | Stochastic depth | Random path dropping during training |
| `SiLU` | Activation function | Sigmoid Linear Unit (Swish) |

**Sources:** [retention.py:1-100]()

## Integration with CellFM Architecture

These attention and retention mechanisms integrate into CellFM's encoder-decoder architecture:

```mermaid
graph TB
    subgraph "CellFM Model Integration"
        GeneEmb["Gene Embeddings"] --> RetLayers["Retention Layers"]
        ValueEnc["Value Encoder"] --> RetLayers
        
        RetLayers --> CrossRet["Cross-Retention Layers"]
        CrossRet --> TaskHeads["Task-Specific Heads"]
        
        subgraph "Retention Stack"
            RL1["RetentionLayer 1"]
            RL2["RetentionLayer 2"]
            RLN["RetentionLayer N"]
            RL1 --> RL2
            RL2 --> RLN
        end
        
        RetLayers --> RL1
        RLN --> CrossRet
    end
```

The retention mechanisms handle:
- Gene-gene interactions through self-retention
- Cross-modal attention between gene expression and perturbation data
- Hierarchical feature learning across multiple layers
- Efficient sequence modeling for large-scale single-cell data

**Sources:** [retention.py](), [attention.py]()

---