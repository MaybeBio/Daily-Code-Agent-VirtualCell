# Pretraining

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/ablation_study.yml](config/ablation_study.yml)
- [config/base_v2.yml](config/base_v2.yml)
- [config/pretrain_large.yml](config/pretrain_large.yml)
- [config/pretrain_medium.yml](config/pretrain_medium.yml)
- [config/pretrain_vlarge.yml](config/pretrain_vlarge.yml)
- [slurm/submit.sh](slurm/submit.sh)

</details>



## Purpose and Scope

This document describes the pretraining process for scPRINT-2 foundation models, covering data collection strategies, self-supervised training objectives, model size variants, and distributed training configurations. Pretraining involves training the core transformer model on large-scale multi-species single-cell RNA-seq data using self-supervised learning objectives.

For information about task-specific fine-tuning after pretraining, see [Fine-tuning Strategies](#6.3). For details on the configuration system and parameter overrides, see [Configuration System](#6.1). For ablation experiments that test specific pretraining components, see [Ablation Studies](#6.5).

---

## Pretraining Overview

Pretraining in scPRINT-2 is a self-supervised learning process that trains transformer models on hundreds of millions of cells from diverse species, tissues, and experimental conditions. The goal is to learn universal representations of gene expression patterns that can later be specialized for downstream tasks.

### Pretraining Pipeline

```mermaid
graph TB
    subgraph "Data Collection"
        Census["CellXGene Census<br/>350M+ cells<br/>22k+ datasets<br/>16 species"]
        Collections["lamindb Collections<br/>scPRINT-V2 filtered"]
        Census --> Collections
    end
    
    subgraph "Data Processing"
        Collections --> Sampler["SimpleAnnDataset<br/>random expr sampling<br/>max_len: 2200-3200"]
        Sampler --> Collator["Collator<br/>Batch, pad, encode<br/>KNN neighbors"]
        Collator --> Batches["Batched Data<br/>gene_pos, expression<br/>depth, metadata"]
    end
    
    subgraph "Self-Supervised Training"
        Batches --> Augmentation["Data Augmentation<br/>noise: [0.8, 1.0]<br/>mask_ratio: [0.3]<br/>dropout variants"]
        Augmentation --> Forward["scPRINT2 Forward<br/>Encoders + Decoders"]
        Forward --> Losses["Loss Computation<br/>ZINB + MSE<br/>Classification<br/>Contrastive<br/>VAE KL"]
    end
    
    subgraph "Optimization"
        Losses --> Backward["Backward Pass<br/>gradient_clip_val: 2-40<br/>accumulate_grad_batches"]
        Backward --> Optimizer["AdamW Optimizer<br/>weight_decay: 0.1<br/>warmup + cosine schedule"]
        Optimizer --> Update["Parameter Update<br/>DDP or FSDP strategy"]
    end
    
    subgraph "Monitoring"
        Update --> Logger["WandB Logger<br/>Metrics tracking<br/>Gradient monitoring"]
        Logger --> Checkpoint["ModelCheckpoint<br/>save_top_k: 5-15<br/>monitor: val_loss"]
        Checkpoint --> EarlyStopping["Early Stopping<br/>patience: 6<br/>validation-based"]
    end
    
    Update --> Batches
    
    style Forward fill:#ff6b6b
    style Losses fill:#ffe66d
    style Checkpoint fill:#a8dadc
```

**Sources:** [config/base_v2.yml:1-129](), [config/ablation_study.yml:1-112]()

---

## Data Collection and Preparation

### Data Sources

Pretraining uses the `scPRINT-V2` collection stored in lamindb, which aggregates data from the CellXGene Census and additional high-quality datasets. The collection is organized into filtered subsets based on quality metrics.

| Collection Variant | Description | Usage |
|-------------------|-------------|-------|
| `scPRINT-V2 (all+tahoe+scbase) filtered` | Comprehensive dataset with Tahoe and scBase additions | Primary pretraining [config/base_v2.yml:86]() |
| `scPRINT-V2 (good quality) filtered` | Quality-filtered subset | Ablation studies [config/ablation_study.yml:74]() |
| `scPRINT-V2 (full)` | Unfiltered complete dataset | Full-scale experiments |

### Sampling Strategy

The data loader implements several key strategies:

- **Random Expression Sampling** (`how: random expr`): Randomly samples genes from each cell to create variable-length inputs [config/base_v2.yml:87]()
- **Maximum Length**: Limits input sequences to 2200-3200 genes depending on model size [config/base_v2.yml:88]()
- **Samples per Epoch**: Typically 400,000 to 1,300,000 samples per epoch [config/pretrain_medium.yml:13](), [config/base_v2.yml:95]()
- **Validation/Test Split**: 5% validation, 2% test [config/base_v2.yml:96-97]()

### Weighting and Balancing

To prevent bias toward common cell types and experimental conditions, the data loader applies importance weighting:

```yaml
clss_to_weight:
  - clust_cell_type          # Clustered cell type groups
  - tissue_ontology_term_id  # Tissue of origin
  - disease_ontology_term_id # Disease state
  - assay_ontology_term_id   # Experimental assay
  - sex_ontology_term_id     # Biological sex
  - organism_ontology_term_id # Species
  - cell_culture             # In vitro vs in vivo
  - nnz                      # Number of detected genes
```

The `weight_scaler` parameter (200-500) controls the strength of rebalancing [config/base_v2.yml:94](), [config/ablation_study.yml:80]().

### Curriculum Learning

The `curiculum` parameter enables progressive difficulty increase during training. Starting at 15 epochs, the system gradually introduces more complex examples [config/base_v2.yml:99]().

**Sources:** [config/base_v2.yml:85-118](), [config/ablation_study.yml:73-101]()

---

## Self-Supervised Training Objectives

Pretraining combines multiple self-supervised objectives that enable the model to learn from unlabeled data.

### Loss Components Architecture

```mermaid
graph TB
    subgraph "Expression Reconstruction"
        ZINB["ZINB Loss<br/>μ, θ, π parameters<br/>Negative binomial"]
        MSE["MSE Loss<br/>Continuous prediction<br/>zinb_and_mse: True"]
        ZINB --> ExprLoss["Expression Loss<br/>Primary objective"]
        MSE --> ExprLoss
    end
    
    subgraph "Classification"
        HierarchicalClass["Hierarchical Classification<br/>cell_type, tissue, disease<br/>age_group, assay, ethnicity<br/>sex, organism, cell_culture"]
        HierarchicalClass --> ClassLoss["Classification Loss<br/>class_scale: 6<br/>Weighted BCE"]
    end
    
    subgraph "Contrastive Learning"
        ECS["ECS Loss<br/>Embedding-Cell Similarity<br/>ecs_scale: 0.2"]
        CCE["CCE Loss<br/>Class Contrastive Embedding<br/>cce_scale: 0.2"]
        ClassDiss["Class Embedding Dissimilarity<br/>class_embd_diss_scale: 0.3"]
        ECS --> ContrastLoss["Contrastive Loss<br/>NT-Xent family"]
        CCE --> ContrastLoss
        ClassDiss --> ContrastLoss
    end
    
    subgraph "Regularization"
        VAEKL["VAE KL Divergence<br/>vae_kl_scale: 0.0002<br/>Latent regularization"]
        VAEKL --> RegLoss["Regularization Loss<br/>Constrain latent space"]
    end
    
    ExprLoss --> TotalLoss["Weighted Total Loss<br/>Backpropagation"]
    ClassLoss --> TotalLoss
    ContrastLoss --> TotalLoss
    RegLoss --> TotalLoss
    
    style ExprLoss fill:#ff6b6b
    style TotalLoss fill:#ffe66d
```

### Data Augmentation Strategies

Pretraining applies multiple augmentation techniques during training:

1. **Dropout Noise** (`noise: [0.8, 1.0]`): Randomly drops gene expression values with specified probabilities to simulate technical dropout [config/base_v2.yml:33]()

2. **Masking** (`mask_ratio: [0.3]`): Masks a fraction of input genes, forcing the model to predict based on context [config/ablation_study.yml:41]()

3. **TF-specific Masking** (`mask_ratio: ["TF"]`): Optionally masks only transcription factors for specialized training

4. **Variable Context Length** (`var_context_length: True`): Varies the number of genes per cell during training [config/base_v2.yml:38]()

### Loss Scaling Parameters

The relative importance of each loss component is controlled by scaling factors:

| Parameter | Default Value | Purpose |
|-----------|---------------|---------|
| `zinb_and_mse` | True | Enable both ZINB and MSE losses [config/base_v2.yml:37]() |
| `class_scale` | 6.0 | Classification loss weight [config/base_v2.yml:41]() |
| `ecs_scale` | 0.2 | Embedding-cell similarity weight [config/base_v2.yml:42]() |
| `cce_scale` | 0.2 | Class contrastive embedding weight [config/base_v2.yml:39]() |
| `class_embd_diss_scale` | 0.3 | Class dissimilarity weight [config/base_v2.yml:40]() |
| `vae_kl_scale` | 0.0002 | VAE KL divergence weight [config/base_v2.yml:43]() |

**Sources:** [config/base_v2.yml:31-43](), [config/ablation_study.yml:32-41]()

---

## Model Size Variants

scPRINT-2 provides four pretrained model sizes, each with different architectural configurations optimized for specific computational resources and use cases.

### Model Configurations

```mermaid
graph LR
    subgraph "Model Hierarchy"
        Small["pretrain_small<br/>~30M parameters<br/>Not explicitly defined<br/>Inherited from base"]
        Medium["pretrain_medium<br/>90M parameters<br/>16 layers<br/>512 d_model"]
        Large["pretrain_large<br/>400M parameters<br/>30 layers<br/>1280 d_model"]
        VLarge["pretrain_vlarge<br/>1.6B parameters<br/>30 layers<br/>2048 d_model"]
    end
    
    Base["base_v2.yml<br/>8 layers<br/>256 d_model<br/>Foundation config"] --> Small
    Base --> Medium
    Base --> Large
    Base --> VLarge
    
    Medium --> DDP["DDP Strategy<br/>Multi-GPU parallel<br/>batch_size: 16"]
    Large --> DDP2["DDP Strategy<br/>Multi-GPU parallel<br/>batch_size: 16"]
    VLarge --> FSDP["FSDP Strategy<br/>Parameter sharding<br/>batch_size: 1"]
```

### Detailed Specifications

#### Medium Model (90M Parameters)
- **Gene Transformer**: 16 layers, 512 d_model, 8 heads, 4 KV heads
- **Cell Transformer**: 6 layers, 256 d_model, 4 heads
- **Batch Size**: 16 cells per batch
- **Max Length**: 3200 genes (inherited from base)
- **Strategy**: DDP (Data Distributed Parallel)
- **Training**: 400,000 samples per epoch, test every 10 epochs
- **Regularization**: weight_decay=0.1, dropout=0.1
- **Learning Rate**: warmup for 2000 steps, reduce factor 0.3

**Sources:** [config/pretrain_medium.yml:1-20]()

#### Large Model (400M Parameters)
- **Gene Transformer**: 30 layers, 1280 d_model, 20 heads, 5 KV heads
- **Cell Transformer**: 6 layers, 512 d_model, 8 heads
- **Batch Size**: 16 cells per batch
- **Max Length**: 3000 genes
- **Strategy**: DDP with unused parameter handling
- **Gradient Clipping**: Reduced to 2.0 (from 40.0 in base)
- **Learning Rate**: 5e-5 (0.00005)
- **Regularization**: dropout=0.1
- **Warmup**: 4000 steps

**Sources:** [config/pretrain_large.yml:1-19]()

#### Very Large Model (1.6B Parameters)
- **Gene Transformer**: 30 layers, 2048 d_model, 32 heads, 8 KV heads
- **Cell Transformer**: 10 layers, 512 d_model, 8 heads
- **Batch Size**: 1 cell per batch (due to memory constraints)
- **Max Length**: 2400 genes
- **Strategy**: FSDP (Fully Sharded Data Parallel)
- **Gradient Clipping**: 2.0
- **Checkpointing**: Enabled to save memory
- **Samples**: 40,000 per epoch
- **Full Forward**: Disabled (`run_full_forward: False`) to reduce memory usage

**Sources:** [config/pretrain_vlarge.yml:1-19]()

### Configuration Inheritance

```mermaid
graph TB
    Base["base_v2.yml<br/>Common parameters<br/>Data, training, callbacks"] --> Medium["pretrain_medium.yml<br/>Override: architecture<br/>batch_size, strategy"]
    Base --> Large["pretrain_large.yml<br/>Override: architecture<br/>lr, gradient_clip_val"]
    Base --> VLarge["pretrain_vlarge.yml<br/>Override: architecture<br/>FSDP, checkpointing<br/>batch_size: 1"]
    
    Base2["Base Config Includes"] --> DataConfig["Data Config<br/>collection_name<br/>max_len, num_workers<br/>hierarchical_clss"]
    Base2 --> ModelConfig["Model Config<br/>attention, normalization<br/>freeze_embeddings<br/>pred_embedding"]
    Base2 --> TrainerConfig["Trainer Config<br/>precision: 16-mixed<br/>callbacks, logger<br/>gradient_clip_algorithm"]
```

**Sources:** [config/base_v2.yml:1-129](), [config/pretrain_medium.yml:1-20](), [config/pretrain_large.yml:1-19](), [config/pretrain_vlarge.yml:1-19]()

---

## Training Configuration Details

### Core Hyperparameters

The base configuration defines key training parameters that are inherited by all model variants:

| Parameter | Value | Purpose |
|-----------|-------|---------|
| `seed_everything` | 42 | Reproducibility [config/base_v2.yml:2]() |
| `precision` | 16-mixed | Mixed precision training for efficiency [config/base_v2.yml:6]() |
| `gradient_clip_val` | 40 (base), 2 (large/vlarge) | Gradient norm clipping [config/base_v2.yml:9]() |
| `gradient_clip_algorithm` | norm | L2 norm clipping [config/base_v2.yml:13]() |
| `accumulate_grad_batches` | 1 | Gradient accumulation steps [config/base_v2.yml:15]() |
| `log_every_n_steps` | 100 | Logging frequency [config/base_v2.yml:10]() |
| `reload_dataloaders_every_n_epochs` | 20 | Dataloader refresh for ablation [config/ablation_study.yml:14]() |

### Training Limits and Validation

```yaml
limit_train_batches: 20000   # Maximum training batches per epoch
limit_val_batches: 20000     # Maximum validation batches
limit_test_batches: 1        # Tests not performed during training
```

These limits ensure consistent epoch lengths across different dataset sizes [config/base_v2.yml:11-14]().

### Ontology-Based Classification

The model is trained to predict multiple hierarchical classifications simultaneously:

```yaml
hierarchical_clss:
  - cell_type_ontology_term_id           # Hierarchical cell type
  - tissue_ontology_term_id              # Tissue origin
  - disease_ontology_term_id             # Disease state
  - age_group                            # Age category
  - assay_ontology_term_id               # Experimental method
  - self_reported_ethnicity_ontology_term_id  # Ethnicity
```

Classification dimensions are compressed to efficient sizes:

```yaml
compress_class_dim:
  cell_type_ontology_term_id: 64
  tissue_ontology_term_id: 32
  disease_ontology_term_id: 32
  age_group: 8
  assay_ontology_term_id: 12
  self_reported_ethnicity_ontology_term_id: 8
  sex_ontology_term_id: 2
  organism_ontology_term_id: 8
  cell_culture: 2
  # Total: 168 dimensions
```

This compression reduces computational overhead while maintaining classification performance [config/base_v2.yml:74-84]().

### Model-Specific Settings

**Embedding Configuration:**
- `freeze_embeddings: True`: Gene embeddings are frozen during pretraining [config/base_v2.yml:69]()
- `finetune_gene_emb: True`: Gene embeddings can be fine-tuned in later phases [config/base_v2.yml:70]()
- `normalization: log`: Expression values are log-normalized [config/base_v2.yml:71]()

**Attention Mechanisms:**
- `attention: normal`: Standard multi-head attention (alternatives include flash, memory-efficient)
- `num_heads_kv`: Separate key-value heads for efficient computation
- `residual_in_fp32: True`: Residual connections computed in FP32 for stability [config/base_v2.yml:57]()

**Advanced Features:**
- `cell_specific_blocks: True`: Dedicated cell-level transformer blocks [config/base_v2.yml:60]()
- `checkpointing: True`: Gradient checkpointing for large models [config/base_v2.yml:58]()
- `fused_mlp: False`: Fused MLP operations (disabled by default) [config/base_v2.yml:66]()

**Sources:** [config/base_v2.yml:46-84](), [config/ablation_study.yml:42-71]()

---

## Distributed Training Strategies

### Strategy Selection

```mermaid
graph TB
    ModelSize{"Model Size"}
    
    ModelSize -->|"< 100M params"| DDPBase["DDP Strategy<br/>ddp_find_unused_parameters_true<br/>Full model replication"]
    ModelSize -->|"100-500M params"| DDPLarge["DDP Strategy<br/>ddp_find_unused_parameters_true<br/>Gradient clip: 2"]
    ModelSize -->|"> 1B params"| FSDP["FSDP Strategy<br/>fsdp_find_unused_parameters_true<br/>Parameter sharding"]
    
    DDPBase --> GPUBase["Multi-GPU Execution<br/>Each GPU: full model copy<br/>Gradient synchronization"]
    DDPLarge --> GPULarge["Multi-GPU Execution<br/>Each GPU: full model copy<br/>Larger batch size possible"]
    FSDP --> GPUSharded["Multi-GPU Execution<br/>Each GPU: model shard<br/>Communication overhead"]
    
    GPUBase --> Benefits1["Benefits:<br/>- Fast training<br/>- No communication<br/>- batch_size: 16-64"]
    GPULarge --> Benefits2["Benefits:<br/>- Balanced performance<br/>- Moderate memory<br/>- batch_size: 16"]
    GPUSharded --> Benefits3["Benefits:<br/>- Trains 1.6B model<br/>- Memory efficient<br/>- batch_size: 1"]
```

### DDP Configuration

Used for models up to 400M parameters:

```yaml
trainer:
  strategy: ddp_find_unused_parameters_true
  use_distributed_sampler: False  # Custom sampling logic
```

Key characteristics:
- Each GPU maintains a complete copy of the model
- Gradients are synchronized across GPUs after each backward pass
- Batch size of 16-30 per GPU is typical
- `find_unused_parameters_true` prevents errors when some parameters don't receive gradients

**Sources:** [config/base_v2.yml:7-8](), [config/pretrain_medium.yml:2](), [config/pretrain_large.yml:2]()

### FSDP Configuration

Used for the 1.6B parameter model:

```yaml
trainer:
  strategy: fsdp_find_unused_parameters_true
  gradient_clip_val: 2
```

Key characteristics:
- Model parameters are sharded across GPUs
- Each GPU stores only a portion of the model
- Higher communication overhead during forward/backward passes
- Enables training of models that don't fit in single GPU memory
- Batch size reduced to 1 per GPU
- Checkpointing enabled to further reduce memory

**Sources:** [config/pretrain_vlarge.yml:2-3](), [config/pretrain_vlarge.yml:12]()

### Gradient Management

Different strategies use different gradient clipping values:

| Model Size | Strategy | gradient_clip_val | Reason |
|-----------|----------|-------------------|--------|
| Base/Medium | DDP | 40 | More aggressive clipping for stability [config/base_v2.yml:9]() |
| Large | DDP | 2 | Tighter control for larger model [config/pretrain_large.yml:3]() |
| Very Large | FSDP | 2 | Essential for sharded training [config/pretrain_vlarge.yml:3]() |

**Sources:** [config/base_v2.yml:7-9](), [config/pretrain_large.yml:2-3](), [config/pretrain_vlarge.yml:2-3]()

---

## Monitoring and Checkpointing

### Weights & Biases Integration

All pretraining runs are logged to Weights & Biases for experiment tracking:

```yaml
logger:
  - class_path: lightning.pytorch.loggers.WandbLogger
    init_args:
      project: scprint_v2  # or scprint_ablation
      save_dir: /pasteur/zeus/projets/p02/ml4ig_hot/Users/jkalfon/
      offline: False
```

The `wandblog` parameter controls logging verbosity:
- `parameters`: Log only hyperparameters [config/base_v2.yml:4]()
- `all`: Log gradients, weights, and activations [config/ablation_study.yml:4]()

### Checkpoint Strategy

```yaml
callbacks:
  - class_path: lightning.pytorch.callbacks.ModelCheckpoint
    init_args:
      monitor: val_loss
      save_top_k: 5    # Keep 5 best checkpoints (base)
                       # or 15 for ablation studies
      save_last: True  # Always save most recent checkpoint
```

Checkpoints are saved based on validation loss, ensuring the best-performing models are retained [config/base_v2.yml:26-30](), [config/ablation_study.yml:27-31]().

### Early Stopping

Early stopping is configured to prevent overfitting:

```yaml
scprint_early_stopping:
  patience: 6  # Stop if no improvement for 6 validation checks
```

This is combined with periodic validation every 5-10 epochs [config/base_v2.yml:44-45](), [config/pretrain_medium.yml:17]().

### Validation Frequency

The `test_every` parameter controls how often full validation is performed:

```yaml
scprint_training:
  test_every: 10  # Run validation every 10 epochs
```

This balances training speed with monitoring overhead [config/base_v2.yml:36](), [config/pretrain_medium.yml:17]().

**Sources:** [config/base_v2.yml:16-45](), [config/ablation_study.yml:17-31]()

---

## SLURM Execution

### Job Submission Script

The SLURM submission script provides fault tolerance and automatic job management:

```mermaid
graph TB
    Submit["sbatch submit.sh config.yml"]
    
    Submit --> Setup["Job Setup<br/>ulimit -c 0<br/>module load cuda/12.2<br/>TRITON_CACHE_DIR setup"]
    
    Setup --> GitCheckout{"Optional:<br/>Git commit provided?"}
    GitCheckout -->|Yes| Checkout["git checkout COMMIT<br/>Version control"]
    GitCheckout -->|No| SkipCheckout["Use current code"]
    Checkout --> Execute
    SkipCheckout --> Execute
    
    Execute["srun scprint2 --config file<br/>--trainer.default_root_dir ./$SLURM_JOB_ID"]
    
    Execute --> ExitCheck{"Exit Code?"}
    
    ExitCheck -->|0| Success["Success<br/>exit 0"]
    ExitCheck -->|99| Requeue["Requeue Job<br/>SIGUSR1 triggered<br/>180s before timeout<br/>exit 99"]
    ExitCheck -->|Other| Failure["Failure<br/>exit with code"]
    
    Requeue --> Submit
```

### Key Features

**Signal Handling:**
```bash
#SBATCH --signal=SIGUSR1@180
#SBATCH --requeue
```
- SIGUSR1 is sent 180 seconds before job timeout
- Model catches signal and saves checkpoint
- Job automatically requeues with exit code 99
- Training resumes from last checkpoint

**Version Control:**
```bash
if [ -n "$2" ]; then
    git checkout "$2"
fi
```
- Optional second parameter specifies git commit hash
- Ensures reproducibility across job requeues
- Useful for long-running experiments

**Environment Setup:**
```bash
module load cuda/12.2
export TRITON_CACHE_DIR=$TMPDIR/triton_cache
mkdir -p $TRITON_CACHE_DIR
```
- Loads CUDA 12.2 module
- Sets up Triton compiler cache in temporary directory
- Prevents disk space issues from compilation artifacts

**Job Output Organization:**
```bash
--trainer.default_root_dir ./$SLURM_JOB_ID
```
- Each job creates a directory named after its SLURM job ID
- Prevents conflicts between concurrent jobs
- Simplifies tracking and debugging

**Sources:** [slurm/submit.sh:1-33]()

---

## Complete Pretraining Example

### Local Execution

```bash
# Pretrain medium model (90M parameters)
scprint2 fit --config config/base_v2.yml \
              --config config/pretrain_medium.yml \
              --trainer.devices 4

# Pretrain large model (400M parameters)
scprint2 fit --config config/base_v2.yml \
              --config config/pretrain_large.yml \
              --trainer.devices 8

# Pretrain very large model (1.6B parameters)
scprint2 fit --config config/base_v2.yml \
              --config config/pretrain_vlarge.yml \
              --trainer.devices 8
```

### SLURM Execution

```bash
# Submit medium model training
sbatch slurm/submit.sh "fit --config config/base_v2.yml --config config/pretrain_medium.yml"

# Submit with specific git commit
sbatch slurm/submit.sh "fit --config config/base_v2.yml --config config/pretrain_large.yml" abc1234def

# Submit with timeout handling (9-hour jobs)
sbatch --time=09:00:00 slurm/submit.sh "fit --config config/base_v2.yml --config config/pretrain_vlarge.yml"
```

### Configuration Override Examples

```bash
# Override batch size
scprint2 fit --config config/base_v2.yml \
              --config config/pretrain_medium.yml \
              --data.batch_size 32

# Change learning rate and warmup
scprint2 fit --config config/base_v2.yml \
              --config config/pretrain_large.yml \
              --model.lr 0.0001 \
              --scprint_training.warmup_duration 5000

# Use different data collection
scprint2 fit --config config/base_v2.yml \
              --config config/pretrain_medium.yml \
              --data.collection_name "scPRINT-V2 (full)"

# Disable certain loss components
scprint2 fit --config config/base_v2.yml \
              --config config/pretrain_medium.yml \
              --scprint_training.ecs_scale 0 \
              --scprint_training.cce_scale 0
```

**Sources:** [config/base_v2.yml:1-129](), [config/pretrain_medium.yml:1-20](), [config/pretrain_large.yml:1-19](), [config/pretrain_vlarge.yml:1-19](), [slurm/submit.sh:1-33]()

---

## Pretraining Data Flow

### End-to-End Pipeline

```mermaid
graph TB
    subgraph "Initialization"
        Config["Load YAML configs<br/>base_v2.yml + pretrain_*.yml"]
        LaminDB["Connect to lamindb<br/>Load collection metadata"]
        GeneEmbs["Load gene embeddings<br/>ESM2/ESM3 proteins"]
        GeneLocs["Load gene locations<br/>Positional encodings"]
    end
    
    subgraph "Data Loading Loop"
        Sample["Sample cells from collection<br/>SimpleAnnDataset.__getitem__<br/>Random expression sampling"]
        Preprocess["Preprocessor<br/>Normalize, filter<br/>Align to gene vocabulary"]
        KNN["Compute KNN neighbors<br/>get_knn_cells: True"]
        
        Sample --> Preprocess
        Preprocess --> KNN
    end
    
    subgraph "Batch Formation"
        Collate["Collator<br/>Stack cells into batch<br/>Pad to max_len"]
        Encode["Encode gene IDs<br/>Encode metadata classes"]
        AugmentBatch["Apply augmentation<br/>noise, masking, dropout"]
        
        KNN --> Collate
        Collate --> Encode
        Encode --> AugmentBatch
    end
    
    subgraph "Model Forward"
        GeneEnc["Gene Encoder<br/>Embed genes + positions<br/>+ expression"]
        Transformer["Transformer Layers<br/>Self-attention<br/>Feed-forward"]
        CellEnc["Cell Encoder<br/>Cell-specific blocks<br/>Aggregate gene info"]
        Decoders["Decoders<br/>Expression (ZINB)<br/>Classification heads"]
        
        AugmentBatch --> GeneEnc
        GeneEnc --> Transformer
        Transformer --> CellEnc
        CellEnc --> Decoders
    end
    
    subgraph "Loss and Optimization"
        ComputeLoss["Compute losses<br/>ZINB + MSE + Classification<br/>+ Contrastive + VAE KL"]
        Backward["Backward pass<br/>Gradient clipping"]
        UpdateParams["Optimizer step<br/>AdamW with warmup"]
        
        Decoders --> ComputeLoss
        ComputeLoss --> Backward
        Backward --> UpdateParams
    end
    
    Config --> LaminDB
    LaminDB --> Sample
    GeneEmbs --> GeneEnc
    GeneLocs --> GeneEnc
    
    UpdateParams -.next batch.-> Sample
    
    UpdateParams --> CheckVal{"Validation<br/>epoch?"}
    CheckVal -->|Yes| Validate["Run validation loop<br/>Compute val_loss<br/>Save checkpoint if best"]
    CheckVal -->|No| ContinueTrain["Continue training"]
    
    Validate --> CheckEarly{"Early stopping<br/>triggered?"}
    CheckEarly -->|Yes| StopTrain["Stop training<br/>Load best checkpoint"]
    CheckEarly -->|No| ContinueTrain
    
    ContinueTrain -.next epoch.-> Sample
```

**Sources:** [config/base_v2.yml:1-129](), [config/pretrain_medium.yml:1-20](), [config/pretrain_large.yml:1-19](), [config/pretrain_vlarge.yml:1-19]()

---