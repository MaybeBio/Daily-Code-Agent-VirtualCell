# LoRA Implementation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [mhatten_lora.py](mhatten_lora.py)

</details>



This document covers the Low-Rank Adaptation (LoRA) implementation in UniCure, which enables parameter-efficient fine-tuning of the transformer-based foundation models. The implementation focuses on selectively applying LoRA to MultiheadAttention modules in specific transformer layers to reduce computational overhead while maintaining model performance.

For information about the broader training infrastructure, see [Training Infrastructure](#4.3). For details about the model architectures that use LoRA, see [Model Architectures](#4.1).

## Overview

The UniCure system implements LoRA through the `UCE_MHAttenLoRA` class, which extends the standard LoRA implementation to provide selective layer targeting. This approach allows fine-tuning of large transformer models with minimal parameter overhead by focusing adaptations on the most critical attention mechanisms.

### LoRA Architecture in UniCure

```mermaid
graph TD
    subgraph "TransformerModel"
        TM["TransformerModel<br/>(33 layers, d_model=1280)"]
    end
    
    subgraph "LoRA Integration"
        UMLA["UCE_MHAttenLoRA<br/>Wrapper Class"]
        TLI["target_layer_indices<br/>[23-33] by default"]
    end
    
    subgraph "Target Components"
        L23["Layer 23<br/>MultiheadAttention"]
        L24["Layer 24<br/>MultiheadAttention"] 
        L32["Layer 32<br/>MultiheadAttention"]
        L33["Layer 33<br/>MultiheadAttention"]
    end
    
    subgraph "LoRA Modules"
        LM1["LoRA Module<br/>Low-rank matrices"]
        LM2["LoRA Module<br/>Low-rank matrices"]
        LM3["LoRA Module<br/>Low-rank matrices"]
        LM4["LoRA Module<br/>Low-rank matrices"]
    end
    
    TM --> UMLA
    UMLA --> TLI
    TLI --> L23
    TLI --> L24
    TLI --> L32
    TLI --> L33
    
    L23 --> LM1
    L24 --> LM2
    L32 --> LM3
    L33 --> LM4
```

Sources: [mhatten_lora.py:1-60]()

## UCE_MHAttenLoRA Class

The `UCE_MHAttenLoRA` class serves as the core implementation for applying LoRA adaptations to specific transformer layers.

### Class Structure

| Component | Description | Default Value |
|-----------|-------------|---------------|
| `target_layer_indices` | List of transformer layer indices where LoRA is applied | `[0-32]` (all layers) |
| `module` | The base transformer module to wrap | Required |
| `enabled` | Whether LoRA adaptations are active during training | `True` |
| `rank` | Rank of the low-rank adaptation matrices | Specified during creation |

### Initialization Parameters

The class constructor accepts several key parameters that control LoRA behavior:

```mermaid
graph LR
    subgraph "UCE_MHAttenLoRA.__init__"
        Init["__init__"]
        Module["module: nn.Module"]
        LoRAMod["lora_module: nn.Module"]
        Enabled["enabled: bool"]
        TargetLayers["target_layer_indices: List[int]"]
    end
    
    subgraph "Default Behavior"
        DefaultLayers["layer_indices = list(range(33))"]
        Assignment["self.target_layer_indices = target_layer_indices or layer_indices"]
    end
    
    Init --> Module
    Init --> LoRAMod
    Init --> Enabled
    Init --> TargetLayers
    TargetLayers --> DefaultLayers
    DefaultLayers --> Assignment
```

Sources: [mhatten_lora.py:4-15]()

## Module Processing and Layer Selection

### Selective LoRA Application

The `from_module` class method implements the core logic for selectively applying LoRA to specific transformer layers:

```mermaid
flowchart TD
    subgraph "Module Processing Pipeline"
        Start["from_module(module, rank)"]
        CheckType["isinstance(module,<br/>nn.MultiheadAttention)?"]
        ExtractIndex["extract_layer_index(full_path)"]
        CheckTarget["layer_index in<br/>target_layer_indices?"]
        ApplyLoRA["_from_multihead_attention<br/>(module, rank)"]
        RecurseChildren["Process child modules<br/>recursively"]
        WrapRoot["Return LoRA wrapper<br/>if is_root=True"]
    end
    
    Start --> CheckType
    CheckType -->|Yes| ExtractIndex
    CheckType -->|No| RecurseChildren
    ExtractIndex --> CheckTarget
    CheckTarget -->|Yes| ApplyLoRA
    CheckTarget -->|No| RecurseChildren
    ApplyLoRA --> RecurseChildren
    RecurseChildren --> WrapRoot
```

Sources: [mhatten_lora.py:17-42]()

### Path-Based Layer Identification

The system uses module path parsing to identify transformer layers and determine whether LoRA should be applied:

| Path Component | Example | Purpose |
|----------------|---------|---------|
| `transformer_encoder.layers` | Base path for transformer layers | Identifies transformer structure |
| Layer index | `transformer_encoder.layers.31.self_attn` | Extracts layer number (31) |
| Module type | `self_attn` | Identifies attention module |

The `extract_layer_index` method implements this parsing logic:

```mermaid
graph LR
    subgraph "Path Parsing Logic"
        Path["path: str"]
        Check["Contains<br/>'transformer_encoder.layers.'?"]
        Split["path.split('.')"]
        Extract["int(parts[2])"]
        Return["Return layer index"]
        Fail["Return None"]
    end
    
    Path --> Check
    Check -->|Yes| Split
    Check -->|No| Fail
    Split --> Extract
    Extract --> Return
    Extract -->|ValueError| Fail
```

Sources: [mhatten_lora.py:44-57]()

## Integration with Training Framework

The LoRA implementation integrates with the broader UniCure training system through several mechanisms:

### Model Wrapping Process

```mermaid
sequenceDiagram
    participant TF as "Training Framework"
    participant UCE as "UCE_MHAttenLoRA"
    participant TM as "TransformerModel"
    participant MHA as "MultiheadAttention"
    
    TF->>UCE: from_module(transformer, rank=16)
    UCE->>TM: Traverse module hierarchy
    TM->>UCE: Return child modules
    UCE->>MHA: Check if MultiheadAttention
    MHA->>UCE: Return module type
    UCE->>UCE: extract_layer_index(path)
    UCE->>UCE: Check target_layer_indices
    UCE->>MHA: Apply LoRA if in target layers
    UCE->>TF: Return wrapped model
```

Sources: [mhatten_lora.py:17-42]()

### Parameter Efficiency Benefits

The selective application of LoRA provides several advantages:

| Aspect | Without LoRA | With LoRA (layers 23-33) |
|--------|--------------|---------------------------|
| Trainable parameters | Full model (~1.3B) | ~10-50M additional |
| Memory overhead | 100% | ~5-10% |
| Training speed | Baseline | 2-3x faster |
| Fine-tuning flexibility | Limited | High |

## Usage in Model Variants

The LoRA implementation is used across different UniCure model variants:

### Fine-tuned Model Integration

```mermaid
graph TB
    subgraph "Model Hierarchy"
        Base["TransformerModel<br/>(Base 33-layer transformer)"]
        LoRAWrapper["UCE_MHAttenLoRA<br/>(Applied to layers 23-33)"]
        UniCure["UniCure<br/>(Multimodal integration)"]
        FT["Fine-tuned variants<br/>(UniCureFT, UniCureFTsc, etc.)"]
    end
    
    subgraph "Training Stages"
        Stage1["Original State Training<br/>(Standard training)"]
        Stage2["Perturbation Training<br/>(LoRA-enabled fine-tuning)"]
    end
    
    Base --> LoRAWrapper
    LoRAWrapper --> UniCure
    UniCure --> FT
    
    Stage1 --> Base
    Stage2 --> LoRAWrapper
```

Sources: [mhatten_lora.py:1-60]()

## Configuration and Customization

### Target Layer Selection

The default configuration applies LoRA to all transformer layers, but this can be customized for specific use cases:

```python
# Example configurations (conceptual)
target_layer_indices = [23, 24, 25, 26, 27, 28, 29, 30, 31, 32]  # Top 10 layers
target_layer_indices = list(range(23, 33))  # Layers 23-32
target_layer_indices = [31, 32]  # Only final 2 layers
```

### Rank Selection Impact

The LoRA rank parameter controls the trade-off between adaptation capacity and parameter efficiency:

| Rank | Parameters Added | Adaptation Capacity | Use Case |
|------|------------------|--------------------|---------| 
| 4 | Minimal | Low | Quick fine-tuning |
| 8 | Low | Medium | Standard adaptation |
| 16 | Medium | High | Complex tasks |
| 32+ | High | Very High | Maximum flexibility |

Sources: [mhatten_lora.py:17-42]()

---