# GET Transformer Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/model/modules.py](get_model/model/modules.py)
- [get_model/model/transformer.py](get_model/model/transformer.py)

</details>



The GET Transformer is the core attention-based component in the GET (General Expression Transformer) foundation model. It processes embedded genomic regions through multi-head self-attention mechanisms to produce contextualized representations for downstream prediction tasks.

For information about motif scanning and region embedding, see [4.2]. For task-specific output heads, see [4.3].

## Core Transformer Components

The GET Transformer architecture centers around the `GETTransformer` class, which implements a modified vision transformer specialized for genomic sequence processing. The transformer operates on embedded region representations and outputs contextualized embeddings.

```mermaid
flowchart TD
    subgraph "Input Pipeline"
        MS[MotifScanner] --> ASP[ATACSplitPool]
        ASP --> RE[RegionEmbed] 
        CP[ConvPool] --> RE
    end

    subgraph "GETTransformer Core"
        direction TB
        B1[Block] --> B2[Block] 
        B2 --> BN[Block]
        subgraph "Block Components"
            direction LR
            A[Attention] 
            AF[Attention_Flash]
            M[Mlp]
        end
    end

    subgraph "Output Heads"
        EH[ExpressionHead]
        AH[ATACHead] 
        HH[HiCHead]
    end

    RE --> B1
    BN --> EH
    BN --> AH
    BN --> HH
```

Sources: [get_model/model/transformer.py:301-367](), [get_model/model/modules.py:129-225](), [get_model/model/modules.py:839-975](), [get_model/model/modules.py:722-812](), [get_model/model/modules.py:93-106](), [get_model/model/modules.py:239-294](), [get_model/model/modules.py:364-373]()

The architecture processes genomic data through: (1) motif scanning and pooling modules that extract region-level features, (2) region embedding that projects features to transformer dimension, (3) transformer blocks that apply self-attention, and (4) task-specific heads for final predictions.

## Block Architecture

The `Block` class implements the core transformer block using pre-normalization architecture with optional layer scaling and stochastic depth.

**Block Forward Pass Structure**
```mermaid
flowchart TD
    x[x] --> norm1[norm1]
    norm1 --> attn[attn]
    attn --> dp1[drop_path]
    attn --> gamma1[gamma_1*]
    x --> add1["+"]
    dp1 --> add1
    gamma1 --> add1
    add1 --> norm2[norm2] 
    norm2 --> mlp[mlp]
    mlp --> dp2[drop_path]
    mlp --> gamma2[gamma_2*]
    add1 --> add2["+"]
    dp2 --> add2
    gamma2 --> add2
    add2 --> output[output]
```

**Block Class Structure**
```mermaid
classDiagram
    class Block {
        +norm1: LayerNorm
        +attn: Attention|Attention_Flash  
        +drop_path: DropPath
        +norm2: LayerNorm
        +mlp: Mlp
        +gamma_1: Parameter
        +gamma_2: Parameter
        +forward(x, attention_mask, attention_bias) Tuple[Tensor, Tensor]
    }
    
    class Attention {
        +num_heads: int
        +scale: float
        +qkv: Linear
        +q_bias: Parameter
        +v_bias: Parameter
        +attn_drop: Dropout
        +proj: Linear
        +proj_drop: Dropout
        +forward(x, attention_mask, attention_bias) Tuple[Tensor, Tensor]
    }
    
    class Mlp {
        +fc1: Linear
        +act: GELU
        +fc2: Linear
        +drop1: Dropout
        +drop2: Dropout
        +forward(x) Tensor
    }
    
    Block --> Attention
    Block --> Mlp
```

Sources: [get_model/model/transformer.py:180-257](), [get_model/model/transformer.py:15-99](), [get_model/model/transformer.py:153-177]()

Key features:
- **Pre-normalization**: `LayerNorm` applied before attention and MLP 
- **Layer scaling**: Optional `gamma_1` and `gamma_2` parameters for output scaling
- **Stochastic depth**: `DropPath` for regularization with linearly increasing rates
- **Residual connections**: Around both attention and MLP components
- **Attention variants**: Standard `Attention` or optimized `Attention_Flash`

## Attention Mechanisms

The transformer implements two attention variants: standard scaled dot-product attention and Flash Attention for memory efficiency.

**Attention Processing Flow**
```mermaid
flowchart TD
    x[x] --> qkv[qkv]
    qkv --> reshape[reshape]
    reshape --> q[q]
    reshape --> k[k] 
    reshape --> v[v]
    q --> scale[scale]
    scale --> matmul1["q @ k.T"]
    matmul1 --> mask[mask]
    mask --> bias[bias]
    bias --> softmax[softmax]
    softmax --> attn_drop[attn_drop]
    attn_drop --> matmul2["attn @ v"]
    matmul2 --> proj[proj]
    proj --> proj_drop[proj_drop]
    proj_drop --> output[output]
```

**Attention Implementation Classes**
```mermaid
classDiagram
    class Attention {
        +num_heads: int
        +scale: float  
        +qkv: Linear
        +q_bias: Parameter
        +v_bias: Parameter
        +attn_drop: Dropout
        +proj: Linear
        +proj_drop: Dropout
        +forward(x, attention_mask, attention_bias) Tuple[Tensor, Tensor]
    }
    
    class Attention_Flash {
        +num_heads: int
        +scale: float
        +qkv: Linear
        +q_bias: Parameter
        +v_bias: Parameter
        +attn_drop: Dropout
        +proj: Linear
        +proj_drop: Dropout
        +forward(x, attention_mask) Tuple[Tensor, Tensor]
    }
```

Sources: [get_model/model/transformer.py:15-99](), [get_model/model/transformer.py:102-150]()

**Attention Features:**
- **QKV projection**: Single linear layer splits into query, key, value
- **Bias handling**: Optional separate biases for queries and values (no key bias)
- **Mask support**: Attention masks prevent attending to invalid positions
- **Bias support**: Additional attention biases for position encoding or task-specific modifications
- **Flash Attention**: Memory-efficient implementation using `flash_attn_qkvpacked_func`
- **Multi-head**: Parallel attention heads with configurable head dimensions

## GETTransformer Implementation

The `GETTransformer` class is the main transformer implementation that stacks multiple `Block` components and handles sequence processing.

**GETTransformer Class Structure**
```mermaid
classDiagram
    class GETTransformer {
        +blocks: ModuleList[Block]
        +norm: LayerNorm|Identity
        +fc_norm: LayerNorm|None
        +__init__(embed_dim, num_heads, num_layers, ...)
        +forward(x, mask, return_attns, bias) Tuple[Tensor, List[Tensor]]
        +_init_weights(m) void
    }
    
    class Block {
        +norm1: LayerNorm
        +attn: Attention|Attention_Flash
        +drop_path: DropPath
        +norm2: LayerNorm  
        +mlp: Mlp
        +gamma_1: Parameter
        +gamma_2: Parameter
        +forward(x, attention_mask, attention_bias) Tuple[Tensor, Tensor]
    }
    
    GETTransformer --> Block : "num_layers"
```

**GETTransformer Configuration Parameters**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `embed_dim` | int | - | Embedding dimension |
| `num_heads` | int | 8 | Number of attention heads |
| `num_layers` | int | 8 | Number of transformer blocks |
| `mlp_ratio` | float | 4.0 | MLP hidden dim / embed_dim ratio |
| `qkv_bias` | bool | True | Use bias in QKV projections |
| `qk_scale` | float | None | Override attention scale |
| `drop_rate` | float | 0.0 | Dropout rate |
| `attn_drop_rate` | float | 0.0 | Attention dropout rate |
| `drop_path_rate` | float | 0.1 | Stochastic depth rate |
| `init_values` | float | 0.0 | Layer scale initialization |
| `use_mean_pooling` | bool | False | Use mean pooling for sequence |
| `flash_attn` | bool | False | Enable Flash Attention |

Sources: [get_model/model/transformer.py:301-367]()

The `forward` method processes sequences through all transformer blocks and returns final embeddings plus optional attention weights for interpretability.

## Specialized Transformer Variants

The GET implementation includes three specialized transformer variants designed for Hi-C contact map prediction tasks.

### GETTransformerWithContactMap

Integrates distance maps by updating them with outer products of embeddings at each transformer layer.

```mermaid
flowchart TD
    subgraph "GETTransformerWithContactMap"
        x[x] --> B1[Block_1]
        dm[distance_map] --> OS1[outer_sum_1]
        B1 --> B2[Block_2] 
        B1 --> OS1
        OS1 --> dm1[distance_map_1]
        
        B2 --> B3[Block_N]
        B2 --> OS2[outer_sum_2]
        OS2 --> dm2[distance_map_2]
        
        B3 --> out_x[output_x]
        B3 --> OSN[outer_sum_N]
        OSN --> dm_final[distance_map_final]
    end
```

Sources: [get_model/model/transformer.py:370-426]()

**Key implementation details:**
- Updates distance map incrementally: `distance_map = distance_map + outer_sum / len(self.blocks)`
- Outer sum computed as: `x[:, 1:].unsqueeze(2).detach() + x[:, :-1].unsqueeze(1).detach()`
- Uses `detach()` to prevent backpropagation from distance map to embeddings

### GETTransformerWithContactMapOE

Processes the full transformer stack then computes a single outer sum with the final embeddings.

```mermaid
flowchart TD
    x[x] --> GT[GETTransformer_blocks]
    dm[distance_map] --> concat[concat]
    GT --> os[outer_sum]
    os --> concat
    concat --> output[output]
```

Sources: [get_model/model/transformer.py:429-489]()

**Implementation:**
- Final outer sum: `x[:, 1:].unsqueeze(2) + x[:, :-1].unsqueeze(1)`
- Concatenation: `torch.cat([distance_map.unsqueeze(3), outer_sum], dim=3)`

### GETTransformerWithContactMapAxial

Combines distance map updates with axial attention processing for efficient 2D attention.

```mermaid
flowchart TD
    subgraph "GETTransformerWithContactMapAxial"
        x[x] --> B1[Block_1]
        dm[distance_map] --> OS1[outer_sum_1]
        B1 --> B2[Block_2]
        B1 --> OS1
        OS1 --> AA1[PairedBlock_1] 
        AA1 --> dm1[distance_map_1]
        
        B2 --> B3[Block_3]
        B2 --> OS2[outer_sum_2]
        OS2 --> AA2[PairedBlock_2]
        AA2 --> dm2[distance_map_2]
    end
```

Sources: [get_model/model/transformer.py:492-567](), [get_model/model/transformer.py:263-295]()

**Axial attention features:**
- Uses `PairedBlock` with `AxialAttention` for efficient 2D processing
- Applied every 2 transformer blocks: `if i % 2 == 0 and i < len(self.paired_blocks)`
- Final activation: `distance_map = F.gelu(distance_map)`

## Integration with BaseGETModel Framework

The `GETTransformer` integrates within the broader BaseGETModel framework as the core encoder component. Different model variants use different combinations of preprocessing modules and output heads.

**GET Model Architecture Integration**
```mermaid
classDiagram
    class BaseGETModel {
        <<abstract>>
        +forward()
        +training_step()
        +validation_step()
    }
    
    class GETFinetune {
        +motif_scanner: MotifScanner
        +split_pool: ATACSplitPool
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_exp: ExpressionHead
        +forward(x, atac, peak_split, n_peaks, max_n_peaks)
    }
    
    class GETRegionFinetune {
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_exp: ExpressionHead
        +forward(x)
    }
    
    class GETRegionFinetuneHiC {
        +encoder: GETTransformerWithContactMap
        +head_hic: HiCHead
        +head_contact: ContactMapHead
        +forward(x, distance_map)
    }
    
    BaseGETModel <|-- GETFinetune
    BaseGETModel <|-- GETRegionFinetune
    BaseGETModel <|-- GETRegionFinetuneHiC
```

**Component Data Flow**
```mermaid
flowchart LR
    subgraph "Preprocessing"
        MS[MotifScanner] --> ASP[ATACSplitPool]
        MS --> CP[ConvPool] 
        ASP --> RE[RegionEmbed]
        CP --> RE
    end
    
    subgraph "Core Processing"
        RE --> GT[GETTransformer]
        GT --> CTX[contextualized_embeddings]
    end
    
    subgraph "Task Heads"
        CTX --> EH[ExpressionHead]
        CTX --> AH[ATACHead]
        CTX --> HH[HiCHead]
    end
```

Sources: [get_model/model/modules.py:129-225](), [get_model/model/modules.py:839-975](), [get_model/model/modules.py:722-812](), [get_model/model/modules.py:93-106](), [get_model/model/modules.py:239-294](), [get_model/model/modules.py:364-373]()

**Transformer Role:**
- **Input**: Region-level embeddings from `RegionEmbed` (shape: `[batch, n_regions, embed_dim]`)
- **Processing**: Multi-head self-attention across genomic regions
- **Output**: Contextualized region embeddings for task-specific prediction heads
- **Variants**: Standard `GETTransformer` for expression/ATAC tasks, contact map variants for Hi-C tasks

## 7. Implementation Details

### 7.1 Key Features

- **Initialization Strategy**: The transformer uses truncated normal initialization for linear layers and constant initialization for layer normalization parameters.
- **Layer Scale**: Optional gamma parameters for scaling layer outputs, similar to the approach in CaiT (see `init_values` parameter).
- **DropPath (Stochastic Depth)**: Linearly increasing dropout rates across layers to improve regularization.
- **Attention Masks and Biases**: Support for masking and biasing attention for specialized tasks.
- **Optimized Attention**: Optional Flash Attention implementation for improved computational efficiency.

### 7.2 Forward Pass

The transformer's forward pass involves:

1. Passing the input through each transformer block sequentially
2. Optionally collecting attention outputs for interpretation
3. Applying final normalization
4. Optionally applying mean pooling over the sequence dimension

Sources: [get_model/model/transformer.py:358-367]()

### 7.3 Block Forward Pass

Each transformer block's forward pass follows the standard pre-norm transformer architecture:

1. Layer normalization of input
2. Self-attention with optional masking and biasing
3. Residual connection with optional scaling and DropPath
4. Layer normalization of the intermediate representation
5. MLP processing
6. Residual connection with optional scaling and DropPath

Sources: [get_model/model/transformer.py:240-257]()

## 8. Summary

The GET Transformer Architecture provides a flexible and powerful foundation for processing genomic data through self-attention mechanisms. With its specialized variants and integration with other model components, it can effectively handle various genomic prediction tasks, including gene expression, chromatin accessibility, and 3D genome structure prediction.

The architecture balances computational efficiency with modeling capacity, and includes numerous modern improvements to the transformer architecture, such as layer scaling, stochastic depth, and Flash Attention.

Sources: [get_model/model/transformer.py:301-367](), [get_model/model/transformer.py:370-567]()

---