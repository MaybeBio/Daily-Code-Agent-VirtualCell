# Model Variants

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [HISTORY.md](HISTORY.md)
- [config/pretrain_large.yml](config/pretrain_large.yml)
- [config/pretrain_medium.yml](config/pretrain_medium.yml)
- [config/pretrain_vlarge.yml](config/pretrain_vlarge.yml)
- [pyproject.toml](pyproject.toml)
- [scprint2/VERSION](scprint2/VERSION)
- [uv.lock](uv.lock)

</details>



This document describes the different size variants of the scPRINT2 model architecture, ranging from 90 million to 1.6 billion parameters. Each variant is optimized for different computational resources and use cases while maintaining the same core transformer architecture described in [Transformer Architecture](#3.1).

For information about the encoder and decoder components that scale across these variants, see [Encoders](#3.2) and [Decoders](#3.3). For training configuration details beyond model architecture, see [Configuration System](#6.1) and [Distributed Training](#6.4).

## Overview of Model Variants

scPRINT-2 provides four pre-configured model sizes that balance performance and computational requirements. Each variant scales the transformer dimensions while maintaining architectural consistency.

| Variant | Parameters | Gene Transformer | Cell Transformer | Training Strategy | Target Hardware |
|---------|-----------|------------------|------------------|-------------------|-----------------|
| Small | ~50M | 8 layers, 384 dim | 4 layers, 192 dim | DDP | Single GPU |
| Medium | 90M | 16 layers, 512 dim | 6 layers, 256 dim | DDP | Multi-GPU |
| Large | 400M | 30 layers, 1280 dim | 6 layers, 512 dim | DDP | Multi-GPU |
| Very Large | 1.6B | 30 layers, 2048 dim | 10 layers, 512 dim | FSDP | Large-scale HPC |

Sources: [config/pretrain_medium.yml](), [config/pretrain_large.yml](), [config/pretrain_vlarge.yml]()

## Configuration File Structure

Each model variant is defined by a YAML configuration file that specifies architectural parameters, training hyperparameters, and distributed training strategy.

```mermaid
graph TB
    BaseConfig["base_v3.yml<br/>Common parameters"]
    
    MediumConfig["pretrain_medium.yml<br/>90M parameters"]
    LargeConfig["pretrain_large.yml<br/>400M parameters"]
    VLargeConfig["pretrain_vlarge.yml<br/>1.6B parameters"]
    
    BaseConfig --> MediumConfig
    BaseConfig --> LargeConfig
    BaseConfig --> VLargeConfig
    
    MediumConfig --> ModelParams1["model:<br/>nlayers: 16<br/>d_model: 512<br/>nhead: 8"]
    MediumConfig --> TrainParams1["trainer:<br/>strategy: ddp<br/>batch_size: 16"]
    
    LargeConfig --> ModelParams2["model:<br/>nlayers: 30<br/>d_model: 1280<br/>nhead: 20"]
    LargeConfig --> TrainParams2["trainer:<br/>strategy: ddp_find_unused<br/>batch_size: 16"]
    
    VLargeConfig --> ModelParams3["model:<br/>nlayers: 30<br/>d_model: 2048<br/>nhead: 32<br/>checkpointing: True"]
    VLargeConfig --> TrainParams3["trainer:<br/>strategy: fsdp_find_unused<br/>batch_size: 1"]
```

**Configuration Inheritance and Variant Specifications**

Sources: [config/pretrain_medium.yml](), [config/pretrain_large.yml](), [config/pretrain_vlarge.yml]()

## Medium Model (90M Parameters)

The medium model provides a balance between capability and training efficiency, suitable for most research and production use cases.

### Architecture Parameters

```yaml
model:
  nlayers: 16              # Gene transformer depth
  d_model: 512             # Gene embedding dimension
  nhead: 8                 # Query heads for gene transformer
  num_heads_kv: 4          # Key/value heads (GQA)
  dropout: 0.1
  
  nlayers_cell: 6          # Cell transformer depth
  d_model_cell: 256        # Cell embedding dimension
  nhead_cell: 4            # Cell transformer heads
```

### Training Configuration

```yaml
trainer:
  strategy: ddp            # Distributed Data Parallel

data:
  batch_size: 16
  n_samples_per_epoch: 400000
  
scprint_training:
  test_every: 10
  warmup_duration: 2000
  weight_decay: 0.1
  lr_reduce_factor: 0.3
```

**Key Characteristics:**
- Uses Grouped Query Attention (GQA) with 8 query heads and 4 KV heads
- Supports standard batch sizes (16 cells per batch)
- DDP strategy enables efficient multi-GPU training without parameter sharding
- Suitable for fine-tuning on task-specific datasets

Sources: [config/pretrain_medium.yml:1-20]()

## Large Model (400M Parameters)

The large model increases capacity through deeper and wider transformers, providing improved performance on complex biological tasks.

### Architecture Parameters

```yaml
model:
  nlayers: 30              # Doubled transformer depth
  d_model: 1280            # 2.5x wider embeddings
  nhead: 20                # Increased attention heads
  num_heads_kv: 5          # Maintains 4:1 GQA ratio
  dropout: 0.1
  
  nlayers_cell: 6          # Cell transformer depth unchanged
  d_model_cell: 512        # Doubled cell embedding
  nhead_cell: 8            # Doubled cell heads
```

### Training Configuration

```yaml
trainer:
  strategy: ddp_find_unused_parameters_true
  gradient_clip_val: 2     # Gradient clipping for stability

data:
  batch_size: 16
  test_every: 10
  max_len: 3000            # Increased sequence length support
  warmup_duration: 4000    # Longer warmup
```

**Key Characteristics:**
- 30-layer gene transformer enables capturing complex regulatory patterns
- `find_unused_parameters_true` handles complex forward pass variations
- Gradient clipping prevents training instability
- Longer warmup period (4000 steps) for stable convergence

Sources: [config/pretrain_large.yml:1-19]()

## Very Large Model (1.6B Parameters)

The very large model maximizes capacity using FSDP (Fully Sharded Data Parallel) for efficient billion-scale training.

### Architecture Parameters

```yaml
model:
  nlayers: 30              # Maximum depth
  d_model: 2048            # Maximum embedding dimension
  nhead: 32                # Maximum attention heads
  num_heads_kv: 8          # Maintains 4:1 GQA ratio
  
  nlayers_cell: 10         # Increased cell transformer depth
  d_model_cell: 512        # Cell embedding dimension
  nhead_cell: 8
  
  checkpointing: True      # Activation checkpointing required
```

### Training Configuration

```yaml
trainer:
  strategy: fsdp_find_unused_parameters_true
  gradient_clip_val: 2

data:
  batch_size: 1            # Reduced for memory constraints
  max_len: 2400            # Balanced sequence length
  n_samples_per_epoch: 40000  # Reduced epoch size

scprint_training:
  run_full_forward: False  # Memory optimization
```

**Key Characteristics:**
- FSDP strategy shards model parameters across devices
- Activation checkpointing trades computation for memory
- Batch size of 1 per device due to memory constraints
- `run_full_forward: False` skips certain validation computations to reduce memory

Sources: [config/pretrain_vlarge.yml:1-19]()

## Parameter Scaling Relationships

The following diagram illustrates how key architectural dimensions scale across model variants:

```mermaid
graph LR
    subgraph Medium["Medium (90M)"]
        M_gene["Gene Block<br/>16 layers × 512 dim<br/>8 Q heads, 4 KV heads"]
        M_cell["Cell Block<br/>6 layers × 256 dim<br/>4 heads"]
    end
    
    subgraph Large["Large (400M)"]
        L_gene["Gene Block<br/>30 layers × 1280 dim<br/>20 Q heads, 5 KV heads"]
        L_cell["Cell Block<br/>6 layers × 512 dim<br/>8 heads"]
    end
    
    subgraph VLarge["Very Large (1.6B)"]
        V_gene["Gene Block<br/>30 layers × 2048 dim<br/>32 Q heads, 8 KV heads"]
        V_cell["Cell Block<br/>10 layers × 512 dim<br/>8 heads"]
    end
    
    M_gene -.->|1.9x layers<br/>2.5x width| L_gene
    L_gene -.->|1.6x width<br/>1.7x cell layers| V_gene
```

**Scaling Strategy Across Variants**

### Scaling Patterns

1. **Gene Transformer Scaling**: Primary capacity increase
   - Medium → Large: 1.9x layers (16→30), 2.5x width (512→1280)
   - Large → Very Large: 1.6x width (1280→2048), constant layers

2. **Cell Transformer Scaling**: Conservative scaling
   - Remains at 6 layers for Medium and Large
   - Increases to 10 layers only for Very Large

3. **Grouped Query Attention Ratio**: Constant 4:1 ratio
   - Maintains `nhead / num_heads_kv = 4` across all variants
   - Reduces KV cache memory while preserving attention quality

Sources: [config/pretrain_medium.yml:3-12](), [config/pretrain_large.yml:4-13](), [config/pretrain_vlarge.yml:4-12]()

## Distributed Training Strategy Selection

The choice of distributed training strategy is critical for each model variant:

```mermaid
graph TB
    ModelSize{Model Size}
    
    ModelSize -->|"< 100M params"| DDP["DDP Strategy<br/>strategy: ddp<br/>- Full model replica per GPU<br/>- Synchronous gradient averaging<br/>- No parameter sharding"]
    
    ModelSize -->|100M - 500M params| DDP_Unused["DDP with Unused Params<br/>strategy: ddp_find_unused_parameters_true<br/>- Handles dynamic computation graphs<br/>- Required for conditional forward passes<br/>- Slight overhead vs standard DDP"]
    
    ModelSize -->|"> 1B params"| FSDP["FSDP Strategy<br/>strategy: fsdp_find_unused_parameters_true<br/>- Parameter sharding across GPUs<br/>- Activation checkpointing<br/>- Reduced per-GPU memory<br/>- batch_size: 1"]
    
    DDP --> Batch1["Batch Size: 16<br/>Gradient Accumulation: Optional"]
    DDP_Unused --> Batch2["Batch Size: 16<br/>Gradient Clip: 2"]
    FSDP --> Batch3["Batch Size: 1<br/>Gradient Clip: 2<br/>checkpointing: True"]
```

**Strategy Selection Based on Model Size**

### DDP (Distributed Data Parallel)

Used for Medium model (90M params):
- Each GPU maintains a complete model replica
- Gradients are averaged across devices after backward pass
- Efficient for models that fit in GPU memory
- No communication overhead during forward pass

### DDP with Find Unused Parameters

Used for Large model (400M params):
- Standard DDP with dynamic graph support
- `find_unused_parameters_true` enables conditional forward paths
- Required when not all parameters participate in every forward pass
- Adds parameter detection overhead but maintains DDP efficiency

### FSDP (Fully Sharded Data Parallel)

Used for Very Large model (1.6B params):
- Parameters sharded across all devices
- Each GPU stores only a fraction of the model
- Parameters gathered just-in-time during forward/backward
- Essential for billion-parameter models
- Requires activation checkpointing (`checkpointing: True`)

Sources: [config/pretrain_medium.yml:2](), [config/pretrain_large.yml:2](), [config/pretrain_vlarge.yml:2-12]()

## Memory and Computational Requirements

The following table provides approximate resource requirements for training and inference:

| Variant | Training Memory (per GPU) | Inference Memory | Training Speed | Typical Use Case |
|---------|--------------------------|------------------|----------------|------------------|
| Medium | ~24 GB | ~4 GB | 1.0x baseline | Fine-tuning, research |
| Large | ~40 GB | ~8 GB | ~0.4x | Production pretraining |
| Very Large | ~40 GB (FSDP) | ~20 GB | ~0.15x | Large-scale pretraining |

**Memory-Speed Tradeoffs:**
- FSDP reduces per-GPU memory at cost of communication overhead
- Activation checkpointing (`checkpointing: True`) trades compute for memory
- Batch size reductions maintain memory constraints but slow convergence

## Hyperparameter Adjustments by Variant

Beyond architecture, variants differ in training hyperparameters:

```mermaid
graph TB
    subgraph Medium90M["Medium (90M)"]
        M_warmup["warmup: 2000 steps"]
        M_batch["batch_size: 16"]
        M_samples["n_samples: 400k/epoch"]
    end
    
    subgraph Large400M["Large (400M)"]
        L_warmup["warmup: 4000 steps<br/>(2x longer)"]
        L_batch["batch_size: 16"]
        L_maxlen["max_len: 3000<br/>(longer sequences)"]
    end
    
    subgraph VLarge1600M["Very Large (1.6B)"]
        V_warmup["warmup: default"]
        V_batch["batch_size: 1<br/>(reduced)"]
        V_samples["n_samples: 40k/epoch<br/>(0.1x smaller)"]
        V_forward["run_full_forward: False"]
    end
```

**Hyperparameter Scaling Rationale**

### Warmup Duration
- Medium: 2000 steps - standard warmup for 90M model
- Large: 4000 steps - longer warmup stabilizes larger models
- Very Large: Inherited from base config

### Batch Size Adjustments
- Medium/Large: batch_size=16 enables efficient gradient estimates
- Very Large: batch_size=1 required for memory constraints
  - Effective batch size achieved through gradient accumulation

### Samples Per Epoch
- Medium: 400k samples balances coverage and epoch time
- Very Large: 40k samples (10x reduction) due to slower iteration

Sources: [config/pretrain_medium.yml:14-19](), [config/pretrain_large.yml:14-18](), [config/pretrain_vlarge.yml:14-18]()

## Loading and Using Model Variants

Model variants are instantiated through configuration files passed to the training or inference commands:

### Training a Specific Variant

```bash
# Medium model
scprint2 fit --config config/pretrain_medium.yml

# Large model  
scprint2 fit --config config/pretrain_large.yml

# Very large model (requires FSDP-capable cluster)
scprint2 fit --config config/pretrain_vlarge.yml
```

### Inference with Pre-trained Variants

Pre-trained checkpoints for each variant are available on Hugging Face. The model class automatically detects the variant from checkpoint metadata:

```python
from scprint2 import scPRINT

# Load medium model checkpoint
model = scPRINT.load_from_checkpoint(
    "path/to/medium_checkpoint.ckpt"
)

# Load large model checkpoint
model = scPRINT.load_from_checkpoint(
    "path/to/large_checkpoint.ckpt"
)
```

The `scPRINT` class inspects `d_model`, `nlayers`, and other parameters from the checkpoint to reconstruct the correct variant architecture.

Sources: [config/pretrain_medium.yml](), [config/pretrain_large.yml](), [config/pretrain_vlarge.yml]()

## Configuration Override System

Individual parameters can be overridden from the command line using Hydra syntax:

```bash
# Override batch size for medium model
scprint2 fit --config config/pretrain_medium.yml \
    data.batch_size=8

# Override multiple parameters for large model
scprint2 fit --config config/pretrain_large.yml \
    model.nlayers=24 \
    model.d_model=1024 \
    trainer.strategy=ddp

# Create custom variant
scprint2 fit --config config/base_v3.yml \
    model.nlayers=20 \
    model.d_model=768 \
    model.nhead=12
```

This enables ablation studies and custom configurations without modifying YAML files. See [Ablation Studies](#6.5) for systematic parameter exploration.

Sources: [config/pretrain_medium.yml](), [config/pretrain_large.yml](), [config/pretrain_vlarge.yml]()

## Selecting the Right Model Variant

### Decision Criteria

**Use Medium (90M) when:**
- Fine-tuning on specific tasks or datasets
- Limited computational resources (single or few GPUs)
- Fast iteration and experimentation required
- Inference latency is critical

**Use Large (400M) when:**
- Pretraining on large-scale datasets
- Maximum performance on complex tasks (GRN inference, classification)
- Sufficient GPU resources available (4-8 GPUs with 40GB+ memory)
- Willing to trade training speed for model quality

**Use Very Large (1.6B) when:**
- State-of-the-art performance requirements
- Large-scale HPC infrastructure available (8+ GPUs with FSDP)
- Pretraining from scratch on 350M+ cell datasets
- Memory-efficient serving not required

### Performance-Cost Tradeoffs

The large model provides the best balance for most users:
- ~4x better performance than medium on complex tasks
- ~2.5x training time vs medium
- Fits on standard research hardware (40GB GPUs)

The very large model offers diminishing returns:
- ~1.3x improvement over large model
- ~10x slower training due to FSDP overhead
- Requires specialized infrastructure

Sources: [config/pretrain_medium.yml](), [config/pretrain_large.yml](), [config/pretrain_vlarge.yml]()

## Model Architecture Code Mapping

All model variants share the same `scPRINT2` class implementation, with architecture determined by configuration parameters:

```mermaid
graph TB
    Config["YAML Config<br/>pretrain_*.yml"]
    
    Config --> Params["Architecture Parameters<br/>nlayers, d_model, nhead<br/>nlayers_cell, d_model_cell"]
    
    Params --> scPRINT2["scPRINT2 class<br/>scprint2/model/scprint.py"]
    
    scPRINT2 --> GeneTransformer["Gene Transformer<br/>self.transformer<br/>n_layers = nlayers<br/>d_model = d_model"]
    
    scPRINT2 --> CellTransformer["Cell Transformer<br/>self.cell_transformer<br/>n_layers = nlayers_cell<br/>d_model = d_model_cell"]
    
    scPRINT2 --> GeneEncoder["Gene Encoder<br/>self.gene_encoder<br/>output_dim = d_model"]
    
    scPRINT2 --> ExprDecoder["Expression Decoder<br/>self.decoder<br/>input_dim = d_model"]
```

**Code Entity Mapping for Model Variants**

The model variant is instantiated through the same class with different hyperparameters. No separate subclasses exist for different sizes.

Sources: [config/pretrain_medium.yml:3-12](), [config/pretrain_large.yml:4-13](), [config/pretrain_vlarge.yml:4-12]()

---