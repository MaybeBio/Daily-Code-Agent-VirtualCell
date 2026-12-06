# Core Components

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [model.py](model.py)
- [train.py](train.py)

</details>



This document provides a comprehensive overview of the main system components in the UniCure multimodal foundation model and their implementations. It covers the core model architectures, their relationships, and the primary training infrastructure that enables the system's functionality.

For detailed information about specific model architectures and their parameters, see [Model Architectures](#4.1). For data processing workflows, see [Data Processing Pipeline](#4.2). For training implementation details, see [Training Infrastructure](#4.3).

## System Component Architecture

The UniCure system is built around several key components that work together to enable multimodal drug response prediction. The core architecture consists of foundation model adapters, cross-attention mechanisms, and specialized training pipelines.

### Core Model Hierarchy

```mermaid
graph TD
    subgraph "Foundation Layer"
        TransformerModel["TransformerModel<br/>33-layer transformer<br/>d_model: 1280, nhead: 20"]
    end
    
    subgraph "Adaptation Layer"
        UCE_LoRA["UCE_MHAttenLoRA<br/>LoRA adaptation layers 23-33"]
        PositionalEncoding["PositionalEncoding<br/>max_len: 1536"]
    end
    
    subgraph "Core Models"
        UniCure["UniCure<br/>Sliding-window cross-attention<br/>FlexPert implementation"]
        baselineModel["baselineModel<br/>Simple feedforward baseline"]
        TranSiGen["TranSiGen<br/>VAE for perturbation modeling"]
    end
    
    subgraph "Fine-tuned Variants"
        UniCureFTsc["UniCureFTsc<br/>978 → 1923 genes"]
        UniCureFTtahoe["UniCureFTtahoe<br/>1923 → 2990 genes"]
        UniCureFT["UniCureFT<br/>Residual adaptation"]
        UniCureFT2["UniCureFT2<br/>Direct adaptation"]
    end
    
    TransformerModel --> UCE_LoRA
    PositionalEncoding --> TransformerModel
    UCE_LoRA --> UniCure
    UniCure --> UniCureFTsc
    UniCureFTsc --> UniCureFTtahoe
    UniCure --> UniCureFT
    UniCure --> UniCureFT2
```

**Sources:** [model.py:71-131](), [model.py:133-255](), [model.py:257-331]()

### Component Integration Flow

```mermaid
flowchart LR
    subgraph "Input Processing"
        cell_src["cell_src<br/>ESM2 embeddings"]
        drug_emb["drug_emb<br/>Uni-mol embeddings"]
        mask["mask<br/>Gene presence mask"]
    end
    
    subgraph "UniCure Core"
        encoder["encoder<br/>Linear + GELU + LayerNorm"]
        pos_encoder["pos_encoder<br/>PositionalEncoding"]
        transformer_encoder["transformer_encoder<br/>TransformerEncoder"]
        decoder["decoder<br/>4-layer MLP decoder"]
    end
    
    subgraph "Cross-Attention"
        query_map["query_map<br/>cell_window_size → hidden_dim"]
        key_map["key_map<br/>drug_window_size → hidden_dim"]
        value_map["value_map<br/>drug_window_size → hidden_dim"]
        fusion_decoder["fusion_decoder<br/>2-layer MLP"]
    end
    
    cell_src --> encoder
    encoder --> pos_encoder
    pos_encoder --> transformer_encoder
    transformer_encoder --> decoder
    
    cell_src --> query_map
    drug_emb --> key_map
    drug_emb --> value_map
    query_map --> fusion_decoder
    key_map --> fusion_decoder
    value_map --> fusion_decoder
```

**Sources:** [model.py:109-124](), [model.py:149-172](), [model.py:219-244]()

## Primary Model Components

### TransformerModel Class

The `TransformerModel` serves as the foundation transformer architecture with the following key components:

| Component | Configuration | Purpose |
|-----------|---------------|---------|
| `encoder` | `Linear(token_dim, d_model) + GELU + LayerNorm` | Input embedding |
| `pos_encoder` | `PositionalEncoding(d_model, dropout)` | Position encoding |
| `transformer_encoder` | `TransformerEncoder(nlayers=33)` | Core transformer |
| `decoder` | 4-layer MLP with `full_block` | Gene expression output |
| `binary_decoder` | 4-layer MLP for binary prediction | Cell type classification |

The model processes input through a forward pass that applies positional encoding and returns both gene output and normalized cell embeddings at the CLS token position.

**Sources:** [model.py:71-131]()

### UniCure Class

The `UniCure` class implements the core multimodal model with sliding-window cross-attention (FlexPert):

```mermaid
graph TD
    subgraph "Sliding Window Processing"
        cell_unfold["torch.nn.functional.unfold<br/>cell_window_size=32, cell_slide_step=16"]
        drug_unfold["torch.nn.functional.unfold<br/>drug_window_size=32, drug_slide_step=16"]
    end
    
    subgraph "Cross-Attention Maps"
        Q["query_map(cell_windows)<br/>Linear(32, 64)"]
        K["key_map(drug_windows)<br/>Linear(32, 64)"]
        V["value_map(drug_windows)<br/>Linear(32, 64)"]
    end
    
    subgraph "Attention Mechanism"
        attn_weights["torch.softmax(Q @ K.T / sqrt(d_k))"]
        fusion_output["torch.bmm(attn_weights, V)"]
    end
    
    cell_unfold --> Q
    drug_unfold --> K
    drug_unfold --> V
    Q --> attn_weights
    K --> attn_weights
    attn_weights --> fusion_output
    V --> fusion_output
```

The model supports multiple forward modes:
- `"baseline"`: Cell-only prediction using UCE embeddings
- `"generate_emb"`: Generate cell embeddings via UCE-LoRA
- `"baseline_without_uce"`: Direct cell embedding input
- `"pertrub_forward"`: Full perturbation prediction with cross-attention

**Sources:** [model.py:133-255]()

### Fine-tuning Architectures

The system includes specialized fine-tuning models for different gene expression dimensions:

| Model | Input Dim | Output Dim | Hidden Dim | Purpose |
|-------|-----------|------------|------------|---------|
| `UniCureFTsc` | 978 | 1923 | 2048 | Single-cell adaptation |
| `UniCureFTtahoe` | 1923 | 2990 | 4096 | Tahoe dataset adaptation |
| `UniCureFT` | 978 | 978 | 1000 | Residual fine-tuning |
| `UniCureFT2` | 978 | 978 | 1000 | Direct fine-tuning |

These models wrap pretrained `UniCure` instances with adaptation layers for domain-specific applications.

**Sources:** [model.py:257-331]()

## Training Infrastructure Components

### Training Function Hierarchy

```mermaid
graph TD
    subgraph "Stage 1: Original State"
        train_original_state_model["train_original_state_model<br/>ESM2 → gene expression"]
        train_stage1["train_stage1<br/>UCE embeddings → control"]
    end
    
    subgraph "Stage 2: Perturbation"
        train_geo_stage2["train_geo_stage2<br/>UCE + Uni-mol → perturbed"]
        train_perturbation_model["train_perturbation_model<br/>MMD loss + Euclidean constraint"]
        train_perturbation_model_acc["train_perturbation_model_acc<br/>Distributed training version"]
    end
    
    subgraph "Testing & Fine-tuning"
        test_perturbation_model["test_perturbation_model<br/>Single drug evaluation"]
        test_Multiperturbation_model["test_Multiperturbation_model<br/>Multi-drug evaluation"]
        finetune["finetune<br/>Domain adaptation"]
    end
    
    train_original_state_model --> train_perturbation_model
    train_stage1 --> train_geo_stage2
    train_geo_stage2 --> test_perturbation_model
    train_perturbation_model --> test_perturbation_model
    train_perturbation_model_acc --> test_Multiperturbation_model
```

**Sources:** [train.py:348-530](), [train.py:532-707](), [train.py:889-987]()

### Key Training Features

The training infrastructure provides several critical capabilities:

1. **Two-Stage Training**: Original state modeling followed by perturbation prediction
2. **Distributed Training**: Support for multi-GPU training via Accelerate
3. **Early Stopping**: Patience-based training termination with best model checkpointing
4. **Multiple Loss Functions**: MSE loss for regression, MMD loss for distribution matching
5. **Evaluation Metrics**: R² scores and Pearson correlation for validation

### Training Data Flow

```mermaid
flowchart LR
    subgraph "Data Preparation"
        esm2_emb["esm2_emb<br/>ESM2 embeddings"]
        uce_emb["uce_emb<br/>UCE embeddings"]
        unimol_emb["unimol_emb<br/>Uni-mol embeddings"]
        original_exp["original_exp<br/>Control gene expression"]
        perturb_df["perturb_df<br/>Perturbed gene expression"]
    end
    
    subgraph "Training Functions"
        train_original["train_original_state_model"]
        train_perturb["train_perturbation_model"]
    end
    
    subgraph "Model Checkpoints"
        best_original["best_original_state_model.pth"]
        best_model["best_model.pth"]
    end
    
    esm2_emb --> train_original
    original_exp --> train_original
    train_original --> best_original
    
    uce_emb --> train_perturb
    unimol_emb --> train_perturb
    perturb_df --> train_perturb
    train_perturb --> best_model
```

**Sources:** [train.py:20-169](), [train.py:532-707]()

## Component Interaction Patterns

The UniCure system follows a layered architecture where components interact through well-defined interfaces:

1. **Foundation Models**: `TransformerModel` provides the base transformer capability
2. **Adaptation Layer**: LoRA modules enable parameter-efficient fine-tuning
3. **Cross-Attention**: `UniCure` implements FlexPert sliding-window attention
4. **Specialization**: Fine-tuning models adapt to specific gene expression dimensions
5. **Training Pipeline**: Staged training with distributed computing support

This modular design enables flexible deployment across different biological datasets while maintaining computational efficiency through parameter-efficient adaptation techniques.

**Sources:** [model.py:1-530](), [train.py:1-1145]()

---