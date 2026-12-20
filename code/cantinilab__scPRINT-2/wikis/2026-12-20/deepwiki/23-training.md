# Training

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/ablation_study.yml](config/ablation_study.yml)
- [config/base_v2.yml](config/base_v2.yml)
- [scprint2/model/encoders.py](scprint2/model/encoders.py)
- [scprint2/model/loss.py](scprint2/model/loss.py)
- [scprint2/model/model.py](scprint2/model/model.py)
- [scprint2/model/utils.py](scprint2/model/utils.py)
- [scprint2/tasks/cell_emb.py](scprint2/tasks/cell_emb.py)
- [scprint2/tasks/denoise.py](scprint2/tasks/denoise.py)
- [scprint2/tasks/finetune.py](scprint2/tasks/finetune.py)
- [scprint2/tasks/generate.py](scprint2/tasks/generate.py)
- [scprint2/tasks/grn.py](scprint2/tasks/grn.py)
- [scprint2/tasks/impute.py](scprint2/tasks/impute.py)
- [scprint2/tokenizers/protein_embedder.py](scprint2/tokenizers/protein_embedder.py)
- [scprint2/utils/utils.py](scprint2/utils/utils.py)
- [slurm/submit.sh](slurm/submit.sh)

</details>



This page describes how to train scPRINT-2 models from scratch or fine-tune existing checkpoints. Training includes pretraining on multi-species single-cell data, task-specific fine-tuning, and systematic ablation studies. For information about the configuration system specifically, see [Configuration System](#6.1). For pretraining workflows, see [Pretraining](#6.2). For fine-tuning strategies, see [Fine-tuning Strategies](#6.3).

## Training Architecture Overview

The scPRINT-2 training system is built on PyTorch Lightning and uses a hierarchical YAML configuration system powered by Hydra. Training supports multiple model sizes (90M to 1.6B parameters), distributed strategies (DDP/FSDP), and diverse loss functions for self-supervised and supervised learning.

### Training Pipeline Flow

```mermaid
graph TB
    Config["YAML Configuration<br/>base_v2.yml / ablation_study.yml"]
    Hydra["Hydra Config System<br/>Parameter overrides"]
    
    subgraph "Data Pipeline"
        LaminDB["lamindb<br/>Data artifacts"]
        Collection["scPRINT-V2 collection<br/>350M+ cells"]
        Preprocessor["Preprocessor<br/>Normalization, filtering"]
        Collator["Collator<br/>Batching, encoding"]
    end
    
    subgraph "Model Components"
        scPRINT2["scPRINT2 LightningModule<br/>model.py:35-1344"]
        GeneEnc["GeneEncoder<br/>Pretrained embeddings"]
        ExprEnc["Expression Encoder<br/>continuous/binned/metacell"]
        Transformer["FlashTransformer<br/>8-32 layers"]
        Decoders["Decoders<br/>Expression, Classification, MVC"]
    end
    
    subgraph "Training Infrastructure"
        Trainer["PyTorch Lightning Trainer<br/>precision: 16-mixed<br/>gradient_clip_val: 40"]
        Strategy["Distributed Strategy<br/>DDP / FSDP"]
        Callbacks["Callbacks<br/>ModelCheckpoint<br/>EarlyStopping"]
        WandB["WandB Logger<br/>Experiment tracking"]
    end
    
    subgraph "Loss Functions"
        ExprLoss["Expression Loss<br/>ZINB / NB / MSE"]
        ClsLoss["Classification Loss<br/>Hierarchical BCE"]
        ContrastLoss["Contrastive Loss<br/>NT-Xent, ECS"]
        RegLoss["Regularization<br/>VAE KL, MMD"]
    end
    
    subgraph "Optimization"
        Optimizer["AdamW Optimizer<br/>lr: 0.0001<br/>weight_decay: 0.01"]
        Scheduler["ReduceLROnPlateau<br/>patience: 2<br/>factor: 0.6"]
        GradClip["Gradient Clipping<br/>norm: 40"]
    end
    
    Config --> Hydra
    Hydra --> Trainer
    
    LaminDB --> Collection
    Collection --> Preprocessor
    Preprocessor --> Collator
    Collator --> scPRINT2
    
    scPRINT2 --> GeneEnc
    scPRINT2 --> ExprEnc
    scPRINT2 --> Transformer
    scPRINT2 --> Decoders
    
    Trainer --> Strategy
    Trainer --> Callbacks
    Trainer --> WandB
    
    scPRINT2 --> ExprLoss
    scPRINT2 --> ClsLoss
    scPRINT2 --> ContrastLoss
    scPRINT2 --> RegLoss
    
    ExprLoss --> Optimizer
    ClsLoss --> Optimizer
    ContrastLoss --> Optimizer
    RegLoss --> Optimizer
    
    Optimizer --> Scheduler
    Optimizer --> GradClip
    
    Strategy --> scPRINT2
    GradClip --> scPRINT2
```

**Sources:** [config/base_v2.yml:1-129](), [config/ablation_study.yml:1-112](), [scprint2/model/model.py:35-263]()

### Model Training Modes

```mermaid
graph LR
    subgraph "Pretraining"
        PreData["Multi-species Data<br/>Human, Mouse, etc."]
        PreTask["Self-supervised Tasks<br/>Masked prediction<br/>Denoising<br/>Classification"]
        PreModel["Pretrained Model<br/>90M-1.6B params"]
    end
    
    subgraph "Fine-tuning"
        FTData["Task-specific Data<br/>Batch correction<br/>Cell annotation"]
        FTMode["Fine-tuning Mode<br/>xpressor: freeze most<br/>full: train all"]
        FTModel["Fine-tuned Model<br/>Specialized"]
    end
    
    subgraph "Ablation"
        AblConfig["280+ Configurations<br/>Architecture variants<br/>Loss combinations"]
        AblRun["Systematic Testing<br/>Component isolation"]
        AblMetrics["Benchmark Metrics<br/>Validation scores"]
    end
    
    PreData --> PreTask
    PreTask --> PreModel
    PreModel --> FTData
    FTData --> FTMode
    FTMode --> FTModel
    
    PreModel --> AblConfig
    AblConfig --> AblRun
    AblRun --> AblMetrics
```

**Sources:** [config/base_v2.yml:1-129](), [scprint2/tasks/finetune.py:28-450](), [config/ablation_study.yml:1-112]()

## Training Configuration

Training configuration is managed through YAML files with Hydra for parameter composition and overriding. The base configuration defines defaults that can be specialized for different training scenarios.

### Base Configuration Structure

The base configuration in `config/base_v2.yml` defines the training pipeline:

| Configuration Section | Purpose | Key Parameters |
|----------------------|---------|----------------|
| `project` | WandB project name | Project identifier for experiment tracking |
| `seed_everything` | Random seed | `42` for reproducibility |
| `trainer` | PyTorch Lightning Trainer settings | `precision`, `gradient_clip_val`, `max_epochs`, `callbacks` |
| `scprint_training` | Training-specific parameters | `noise`, `mask_ratio`, `test_every`, loss scales |
| `model` | Model architecture | `d_model`, `nlayers`, `nhead`, encoder/decoder settings |
| `data` | Data pipeline settings | `collection_name`, `batch_size`, `num_workers`, class definitions |

**Sources:** [config/base_v2.yml:1-129]()

### Training Parameters

Key training parameters from `scprint_training` section:

```yaml
scprint_training:
  run_full_forward: True           # Execute complete forward pass
  noise: [0.8, 1.0]                # Dropout rates for denoising
  mask_ratio: []                   # Gene masking ratios (empty = no masking)
  do_generate: True                # Enable expression generation
  test_every: 10                   # Validation frequency (epochs)
  zinb_and_mse: True              # Use both ZINB and MSE losses
  var_context_length: True         # Variable sequence lengths
  cce_scale: 0.2                   # Contrastive cell embedding loss weight
  class_embd_diss_scale: 0.3      # Class embedding dissimilarity weight
  class_scale: 6                   # Classification loss weight
  ecs_scale: 0.2                   # Elastic cell similarity loss weight
  vae_kl_scale: 0.0002            # VAE KL divergence weight
```

**Sources:** [config/base_v2.yml:31-43]()

### Model Configuration

Model architecture parameters control the transformer design:

| Parameter | Description | Values |
|-----------|-------------|--------|
| `d_model` | Hidden dimension | 256, 512, 1024, 2048 |
| `nhead` | Attention heads | 4, 8, 16, 32 |
| `nlayers` | Transformer layers | 8, 16, 24, 32 |
| `dropout` | Dropout rate | 0.02, 0.1 |
| `attention` | Attention mechanism | `normal`, `flash`, `hyper` |
| `expr_emb_style` | Expression embedding | `continuous`, `binned`, `metacell` |
| `checkpointing` | Gradient checkpointing | `True` for large models |
| `cell_specific_blocks` | Separate cell transformer | `True` for dual architecture |

**Sources:** [config/base_v2.yml:46-84](), [scprint2/model/model.py:37-98]()

### Data Configuration

Data pipeline settings control batch construction and sampling:

```yaml
data:
  collection_name: scPRINT-V2 (all+tahoe+scbase) filtered
  how: random expr                  # Gene selection method
  max_len: 3200                     # Maximum genes per batch
  batch_size: 30                    # Batch size
  num_workers: 16                   # Data loading workers
  n_samples_per_epoch: 1300000     # Samples per epoch
  validation_split: 0.05            # 5% for validation
  test_split: 0.02                  # 2% for testing
  get_knn_cells: True              # Use KNN for metacell mode
  weight_scaler: 500               # Sample weight scaling
  curiculum: 15                    # Curriculum learning epochs
```

**Sources:** [config/base_v2.yml:85-129]()

## Loss Functions

scPRINT-2 training combines multiple loss functions with configurable weights. The total loss is a weighted sum of expression reconstruction, classification, contrastive, and regularization losses.

### Loss Function Architecture

```mermaid
graph TB
    subgraph "Expression Losses"
        ZINB["ZINB Loss<br/>loss.py:109-158<br/>Zero-inflated NB"]
        NB["NB Loss<br/>loss.py:62-90<br/>Negative Binomial"]
        MSE["MSE Loss<br/>loss.py:28-38<br/>Mean Squared Error"]
    end
    
    subgraph "Classification Losses"
        HierCls["Hierarchical Classification<br/>loss.py:244-324<br/>Ontology-aware BCE"]
        AdvCls["Adversarial Classification<br/>loss.py:334-371<br/>Batch effect removal"]
    end
    
    subgraph "Contrastive Losses"
        NTXent["NT-Xent<br/>loss.py:181-216<br/>InfoNCE contrastive"]
        ECS["Elastic Cell Similarity<br/>loss.py:219-241<br/>Threshold-based"]
        CCE["Contrastive Cell Embedding<br/>Cosine similarity"]
    end
    
    subgraph "Regularization"
        VAEKL["VAE KL Divergence<br/>loss.py:471-489<br/>Latent space reg"]
        MMD["Maximum Mean Discrepancy<br/>loss.py:378-433<br/>Batch correction"]
        AdvBatch["Adversarial Batch<br/>Gradient reversal"]
    end
    
    TotalLoss["Total Weighted Loss<br/>model.py:1134-1249"]
    
    ZINB --> TotalLoss
    NB --> TotalLoss
    MSE --> TotalLoss
    HierCls --> TotalLoss
    AdvCls --> TotalLoss
    NTXent --> TotalLoss
    ECS --> TotalLoss
    CCE --> TotalLoss
    VAEKL --> TotalLoss
    MMD --> TotalLoss
    AdvBatch --> TotalLoss
```

**Sources:** [scprint2/model/loss.py:1-651](), [scprint2/model/model.py:1134-1249]()

### Expression Loss: ZINB

The primary expression loss is Zero-Inflated Negative Binomial (ZINB), which models both the negative binomial count distribution and dropout zeros:

```python
def zinb(target, mu, theta, pi, eps=1e-4, mask=False) -> Tensor:
    """
    Computes zero-inflated negative binomial (ZINB) loss.
    
    Args:
        target: Ground truth counts [batch, genes]
        mu: Mean of negative binomial [batch, genes]  
        theta: Inverse dispersion [batch, genes]
        pi: Logits of dropout probability [batch, genes]
    """
```

The ZINB loss combines:
- **Zero inflation**: Models technical dropout via `pi` parameter
- **Count distribution**: Models biological variation via negative binomial with `mu` and `theta`
- **Log-likelihood**: Maximizes probability of observed counts

**Sources:** [scprint2/model/loss.py:109-158]()

### Classification Loss: Hierarchical BCE

Classification uses hierarchical binary cross-entropy that respects ontology structure:

```python
def hierarchical_classification(
    pred: Tensor,        # [batch, n_labels] logits
    cl: Tensor,          # [batch] ground truth indices
    labels_hierarchy: Tensor = None  # [n_parents, n_labels] parent-child matrix
) -> Tensor:
```

Key features:
- **Leaf labels**: Standard BCE for known fine-grained labels
- **Parent labels**: When only coarse label known, only penalize incorrect children
- **Unknown labels**: Weight = 0, no gradient
- **Hierarchical weighting**: Parent loss weighted by `1/sqrt(n_children)`

**Sources:** [scprint2/model/loss.py:244-324]()

### Contrastive Loss: NT-Xent

NT-Xent (Normalized Temperature-scaled Cross Entropy) pulls positive pairs together:

```python
def contrastive_loss(x: Tensor, y: Tensor, temperature: float = 0.1) -> Tensor:
    """
    Computes NT-Xent loss between two sets of vectors.
    
    Args:
        x: [batch_size, feature_dim] - cell embeddings
        y: [batch_size, feature_dim] - augmented embeddings
        temperature: Scaling factor (0.1-0.5)
    """
```

- Assumes `x[i]` and `y[i]` are positive pairs (same cell, different views)
- All other combinations are negative pairs
- Uses cosine similarity scaled by temperature

**Sources:** [scprint2/model/loss.py:181-216]()

### Regularization: VAE KL Divergence

VAE compression of class embeddings uses KL divergence regularization:

```python
def kl_div(mu: Tensor, var: Tensor) -> Tensor:
    """
    KL divergence from N(mu, var) to N(0, 1).
    
    Returns: 0.5 * sum(1 + log(var) - mu^2 - var)
    """
```

Applied with warmup schedule:
- Initial scale: 0
- Final scale: `vae_kl_scale` (typically 0.0002)
- Warmup steps: `vae_kl_warmup_steps` (typically 40,000)

**Sources:** [scprint2/model/loss.py:471-489](), [scprint2/model/model.py:303-304]()

### Loss Combination

Total loss in `training_step`:

| Loss Component | Scale Parameter | Typical Value | Purpose |
|----------------|-----------------|---------------|---------|
| ZINB/MSE | `1.0` (implicit) | 1.0 | Expression reconstruction |
| Classification | `class_scale` | 6.0 | Cell type prediction |
| CCE (Contrastive) | `cce_scale` | 0.2 | Cell embedding alignment |
| ECS (Elastic) | `ecs_scale` | 0.2 | Cell similarity structure |
| Class dissimilarity | `class_embd_diss_scale` | 0.3 | Class separation |
| VAE KL | `vae_kl_scale` | 0.0002 | Latent space regularization |
| Adversarial | `adv_class_scale` | 1.0 | Batch effect removal |

**Sources:** [scprint2/model/model.py:1134-1249](), [config/base_v2.yml:31-43]()

## Training Loop

The training loop is implemented in the `scPRINT2` Lightning module's `training_step`, `validation_step`, and supporting methods.

### Forward Pass and Loss Computation

```mermaid
graph TB
    subgraph "Input Processing"
        Batch["Batch from DataLoader<br/>genes, expression, depth, metadata"]
        Encode["_encode()<br/>model.py:874-949<br/>Gene + Expression embedding"]
    end
    
    subgraph "Forward Pass"
        Transformer["Transformer Forward<br/>model.py:950-1028<br/>Attention layers"]
        CellTransformer["Cell Transformer<br/>Cross-attention to genes"]
        Compress["Compress Embeddings<br/>VAE or FSQ"]
    end
    
    subgraph "Prediction Heads"
        ExprDecoder["Expression Decoder<br/>mu, theta, pi"]
        ClsDecoders["Classification Decoders<br/>9 ontology classes"]
        MVCDecoder["MVC Decoder<br/>Batch embedding"]
    end
    
    subgraph "Loss Computation"
        ExprLoss["Expression Loss<br/>ZINB or MSE"]
        ClsLoss["Classification Loss<br/>Hierarchical BCE"]
        ContrastLoss["Contrastive Loss<br/>NT-Xent + ECS"]
        RegLoss["Regularization<br/>KL + MMD"]
        TotalLoss["Weighted Sum<br/>training_step():1134-1249"]
    end
    
    subgraph "Backward Pass"
        Backward["loss.backward()"]
        GradClip["Gradient Clipping<br/>norm=40"]
        OptimizerStep["optimizer.step()"]
    end
    
    Batch --> Encode
    Encode --> Transformer
    Transformer --> CellTransformer
    CellTransformer --> Compress
    
    Compress --> ExprDecoder
    Compress --> ClsDecoders
    Compress --> MVCDecoder
    
    ExprDecoder --> ExprLoss
    ClsDecoders --> ClsLoss
    Compress --> ContrastLoss
    Compress --> RegLoss
    
    ExprLoss --> TotalLoss
    ClsLoss --> TotalLoss
    ContrastLoss --> TotalLoss
    RegLoss --> TotalLoss
    
    TotalLoss --> Backward
    Backward --> GradClip
    GradClip --> OptimizerStep
```

**Sources:** [scprint2/model/model.py:874-1249]()

### Training Step Implementation

The `training_step` method orchestrates the forward and backward passes:

1. **Masking and Noise**: Apply gene masking and/or expression dropout
2. **Encoding**: Embed genes and expression values
3. **Forward Pass**: Pass through transformer(s) to get hidden states
4. **Decoding**: Predict expression, classes, and embeddings
5. **Loss Computation**: Calculate weighted sum of all losses
6. **Logging**: Log metrics to WandB

Key training flags (set as attributes on the model):

| Flag | Type | Purpose |
|------|------|---------|
| `noise` | `List[float]` | Dropout rates for denoising, e.g., `[0.6, 0.8]` |
| `mask_ratio` | `List[float]` | Gene masking ratios, e.g., `[0.15, 0.3]` |
| `run_full_forward` | `bool` | Execute all decoders even if not needed |
| `do_generate` | `bool` | Generate expression from embeddings |
| `zinb_and_mse` | `bool` | Use both ZINB and MSE losses |
| `var_context_length` | `bool` | Allow variable sequence lengths |

**Sources:** [scprint2/model/model.py:1134-1249](), [scprint2/model/model.py:265-306]()

### Validation Loop

The `validation_step` runs similar computations without masking/noise:

- No gradient computation (`torch.no_grad()`)
- No dropout/masking on expression
- Full evaluation on validation split
- Metrics logged with `val_` prefix

Additionally, every `test_every` epochs, the model runs full benchmarks:
- Denoising benchmark (if `test_every > 0`)
- GRN inference benchmark
- Embedding quality metrics

**Sources:** [scprint2/model/model.py:1250-1344]()

## Distributed Training

scPRINT-2 supports distributed training across multiple GPUs using PyTorch Lightning's strategy system. Strategy selection depends on model size.

### Strategy Selection

```mermaid
graph TB
    ModelSize{"Model Size"}
    
    DDP["DDP Strategy<br/>ddp_find_unused_parameters_true<br/>Small/Medium models<br/>90M-350M params"]
    
    FSDP["FSDP Strategy<br/>Fully Sharded Data Parallel<br/>Large models<br/>650M-1.6B params"]
    
    SingleGPU["Single GPU<br/>auto strategy<br/>Development"]
    
    ModelSize -->|"< 500M params"| DDP
    ModelSize -->|"> 500M params"| FSDP
    ModelSize -->|"Development"| SingleGPU
    
    subgraph "DDP Features"
        DDPSync["Gradient Synchronization<br/>After backward pass"]
        DDPReplica["Full Model Replica<br/>On each GPU"]
        DDPUnused["Find Unused Parameters<br/>For partial forward passes"]
    end
    
    subgraph "FSDP Features"
        FSDPShard["Parameter Sharding<br/>Across GPUs"]
        FSDPAllGather["All-Gather<br/>During forward/backward"]
        FSDPMem["Memory Efficiency<br/>4x-8x larger models"]
    end
    
    DDP --> DDPSync
    DDP --> DDPReplica
    DDP --> DDPUnused
    
    FSDP --> FSDPShard
    FSDP --> FSDPAllGather
    FSDP --> FSDPMem
```

**Sources:** [config/base_v2.yml:5-8]()

### DDP Configuration

Distributed Data Parallel (DDP) for models up to ~500M parameters:

```yaml
trainer:
  strategy: ddp_find_unused_parameters_true
  use_distributed_sampler: False      # Custom sampling in data loader
  precision: 16-mixed                 # Mixed precision training
  gradient_clip_val: 40               # Gradient clipping threshold
  accumulate_grad_batches: 1         # Gradient accumulation steps
```

Key features:
- **Full model replica**: Each GPU maintains complete model copy
- **Gradient synchronization**: AllReduce after backward pass
- **Unused parameters**: Handles partial forward passes gracefully
- **Custom sampling**: Data loader manages distributed sampling

**Sources:** [config/base_v2.yml:5-15]()

### FSDP Configuration

Fully Sharded Data Parallel (FSDP) for models above 500M parameters:

Strategy automatically selected when using model configs with `vlarge` or `large` sizes. FSDP:
- Shards model parameters across GPUs
- All-gathers weights during forward/backward
- Reduces memory footprint by ~8x
- Enables training 1.6B parameter models on 8x40GB GPUs

**Sources:** Based on model size, automatically configured by Lightning

### Multi-GPU Training Setup

To train across multiple GPUs:

```bash
# Single node, multiple GPUs (DDP)
scprint2 fit --config config/base_v2.yml \
  --trainer.devices=4 \
  --trainer.accelerator=gpu

# Multi-node SLURM (via submit.sh)
sbatch slurm/submit.sh fit --config config/pretrain_large.yml
```

The SLURM submission script handles distributed setup:

```bash
#!/bin/bash
#SBATCH --signal=SIGUSR1@180        # Signal 180s before timeout
#SBATCH --requeue                    # Requeue on preemption

module load cuda/12.2
export TRITON_CACHE_DIR=$TMPDIR/triton_cache

srun scprint2 $1 --trainer.default_root_dir ./$SLURM_JOB_ID
```

**Sources:** [slurm/submit.sh:1-33]()

### Gradient Accumulation

For effective batch sizes larger than GPU memory allows:

| Parameter | Purpose | Example |
|-----------|---------|---------|
| `batch_size` | Physical batch size per GPU | 30 |
| `accumulate_grad_batches` | Accumulation steps | 4 |
| Effective batch size | `batch_size * accumulate_grad_batches * num_gpus` | 30 * 4 * 8 = 960 |

Gradient accumulation allows training with larger effective batch sizes without OOM errors. Gradients are accumulated over multiple forward/backward passes before optimizer step.

**Sources:** [config/base_v2.yml:15]()

## Optimization

The optimization process includes learning rate scheduling, gradient clipping, and weight decay.

### Optimizer Configuration

```mermaid
graph LR
    subgraph "Optimizer"
        AdamW["AdamW<br/>configure_optimizers()<br/>model.py:1379-1415"]
        Params["Trainable Parameters<br/>lr: 0.0001<br/>weight_decay: 0.01<br/>betas: 0.9, 0.999"]
    end
    
    subgraph "Learning Rate Schedule"
        Warmup["Linear Warmup<br/>warmup_duration: 500 steps<br/>0 → base_lr"]
        Plateau["ReduceLROnPlateau<br/>patience: 2 epochs<br/>factor: 0.6"]
    end
    
    subgraph "Gradient Control"
        Clip["Gradient Clipping<br/>max_norm: 40<br/>Algorithm: norm"]
        Accumulate["Gradient Accumulation<br/>accumulate_grad_batches"]
    end
    
    AdamW --> Params
    Params --> Warmup
    Warmup --> Plateau
    Clip --> AdamW
    Accumulate --> AdamW
```

**Sources:** [scprint2/model/model.py:1379-1415](), [config/base_v2.yml:9]()

### AdamW Optimizer

The `configure_optimizers` method sets up AdamW:

```python
def configure_optimizers(self):
    optimizer = optim.AdamW(
        self.parameters(),
        lr=self.lr,              # Base learning rate (0.0001)
        weight_decay=0.01,       # L2 regularization
        betas=(0.9, 0.999),      # Momentum parameters
        eps=1e-8,                # Numerical stability
    )
```

Key parameters:
- **Learning rate** (`lr`): 0.0001 (typical), can be tuned
- **Weight decay**: 0.01 for L2 regularization
- **Betas**: (0.9, 0.999) standard Adam momentum
- **Epsilon**: 1e-8 for numerical stability

**Sources:** [scprint2/model/model.py:1379-1415]()

### Learning Rate Schedule

Two-stage schedule:

1. **Warmup** (first 500 steps):
   - Linear increase from 0 to `base_lr`
   - Prevents unstable gradients early in training
   - Implemented in `optimizer_step` override

2. **ReduceLROnPlateau** (after warmup):
   - Monitors `val_loss` by default (configurable via `lr_reduce_monitor`)
   - Reduces LR by factor 0.6 if no improvement for 2 epochs
   - Continues until minimum LR reached

```python
scheduler = optim.lr_scheduler.ReduceLROnPlateau(
    optimizer,
    mode='min',
    factor=self.lr_reduce_factor,    # 0.6
    patience=self.lr_reduce_patience, # 2 epochs
)
```

**Sources:** [scprint2/model/model.py:1379-1415](), [scprint2/model/model.py:288-292]()

### Gradient Clipping

Gradient clipping prevents exploding gradients:

```yaml
trainer:
  gradient_clip_val: 40
  gradient_clip_algorithm: norm
```

- **Method**: Clip by global norm
- **Threshold**: 40 (total gradient norm)
- **Algorithm**: `norm` (scales all gradients proportionally)

This is especially important for large models and long sequences where gradient magnitudes can become very large.

**Sources:** [config/base_v2.yml:9](), [config/ablation_study.yml:8]()

### Mixed Precision Training

16-bit mixed precision training for efficiency:

```yaml
trainer:
  precision: 16-mixed
```

- Uses FP16 for forward/backward passes
- Maintains FP32 master copy of weights
- Loss scaling to prevent underflow
- 2x faster training, 50% memory reduction

**Sources:** [config/base_v2.yml:6]()

### Training Hyperparameters Summary

| Hyperparameter | Small (90M) | Medium (350M) | Large (650M) | VLarge (1.6B) |
|----------------|-------------|---------------|--------------|---------------|
| Learning rate | 0.0001 | 0.0001 | 0.00005 | 0.00003 |
| Batch size | 64 | 30 | 20 | 16 |
| Gradient clip | 40 | 40 | 40 | 40 |
| Weight decay | 0.01 | 0.01 | 0.01 | 0.01 |
| Warmup steps | 500 | 500 | 1000 | 1500 |
| Max epochs | 100 | 100 | 100 | 100 |

**Sources:** [config/base_v2.yml:1-129]()

## Checkpointing and Monitoring

Training progress is tracked through WandB logging and model checkpointing for resumption and evaluation.

### Checkpoint Management

```mermaid
graph TB
    subgraph "Checkpoint Strategy"
        Monitor["Monitor Metric<br/>val_loss"]
        SaveTop["Save Top K<br/>save_top_k: 5<br/>Best models only"]
        SaveLast["Save Last<br/>save_last: True<br/>For resumption"]
    end
    
    subgraph "Checkpoint Contents"
        State["Model State Dict<br/>All parameters"]
        Optim["Optimizer State<br/>AdamW state"]
        Scheduler["Scheduler State<br/>LR schedule"]
        Hparams["Hyperparameters<br/>Config snapshot"]
        Metadata["Training Metadata<br/>Epoch, global_step"]
    end
    
    subgraph "Loading"
        FromCheckpoint["Load from Checkpoint<br/>model.load_from_checkpoint()"]
        Strict["Strict Loading<br/>All keys must match"]
        Compatibility["Backward Compatibility<br/>on_load_checkpoint()<br/>model.py:727-846"]
    end
    
    Monitor --> SaveTop
    Monitor --> SaveLast
    
    SaveTop --> State
    SaveTop --> Optim
    SaveTop --> Scheduler
    SaveTop --> Hparams
    SaveTop --> Metadata
    
    State --> FromCheckpoint
    Optim --> FromCheckpoint
    Scheduler --> FromCheckpoint
    Hparams --> FromCheckpoint
    Metadata --> FromCheckpoint
    
    FromCheckpoint --> Strict
    Strict --> Compatibility
```

**Sources:** [config/base_v2.yml:23-30](), [scprint2/model/model.py:727-846]()

### Checkpoint Callback Configuration

```yaml
callbacks:
  - class_path: lightning.pytorch.callbacks.ModelCheckpoint
    init_args:
      monitor: val_loss              # Metric to monitor
      save_top_k: 5                  # Keep 5 best checkpoints
      save_last: True                # Always save latest
      mode: min                      # Minimize val_loss
      filename: '{epoch}-{val_loss:.2f}'  # Filename pattern
```

Checkpoints are saved to:
- `{default_root_dir}/{project}/checkpoints/`
- Organized by WandB run ID
- Include optimizer and scheduler state for exact resumption

**Sources:** [config/base_v2.yml:23-30]()

### WandB Logging

Weights & Biases tracks all metrics:

```yaml
logger:
  - class_path: lightning.pytorch.loggers.WandbLogger
    init_args:
      project: scprint_v2            # Project name
      save_dir: /path/to/logs/       # Local log directory
      offline: False                 # Online sync
      log_model: True               # Log model checkpoints
```

Logged metrics include:
- **Training**: `train_loss`, component losses (ZINB, classification, contrastive)
- **Validation**: `val_loss`, benchmark scores
- **Learning rate**: Current LR after each step
- **Gradients**: Gradient norms (when enabled)
- **Embeddings**: UMAP plots every validation epoch
- **Predictions**: Confusion matrices for classification

**Sources:** [config/base_v2.yml:16-21]()

### Resuming Training

To resume from a checkpoint:

```bash
# Resume from last checkpoint
scprint2 fit --config config/base_v2.yml \
  --ckpt_path path/to/checkpoint.ckpt

# Resume from specific checkpoint
scprint2 fit --config config/base_v2.yml \
  --trainer.resume_from_checkpoint path/to/checkpoint.ckpt
```

The `on_load_checkpoint` method handles backward compatibility:
- Renames legacy parameter names
- Adjusts for different class counts
- Handles architecture changes between versions

**Sources:** [scprint2/model/model.py:727-846]()

### Early Stopping

Optional early stopping callback (not in base config, but available):

```yaml
scprint_early_stopping:
  patience: 6      # Wait 6 epochs without improvement
  monitor: val_loss
  mode: min
  verbose: True
```

Stops training when monitored metric stops improving, preventing overfitting.

**Sources:** [config/base_v2.yml:44-45]()

### Training Monitoring Checklist

| Metric | Frequency | Purpose | Typical Range |
|--------|-----------|---------|---------------|
| `train_loss` | Every batch | Overall training progress | Decreasing, ~10-50 |
| `val_loss` | Every epoch | Validation performance | Lower than train (generalization) |
| `expr_loss` | Every epoch | Expression reconstruction | ~5-20 (ZINB) |
| `class_loss` | Every epoch | Classification accuracy | ~0.5-2.0 (BCE) |
| `learning_rate` | Every step | LR schedule tracking | 1e-5 to 1e-4 |
| `grad_norm` | Every step | Gradient magnitude | < 40 (clipped) |
| Benchmark scores | Every `test_every` | External validation | Task-dependent |

**Sources:** [scprint2/model/model.py:1134-1344]()

---