# Fine-tuning Strategies

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/ablation_study.yml](config/ablation_study.yml)
- [config/base_v2.yml](config/base_v2.yml)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)
- [slurm/submit.sh](slurm/submit.sh)

</details>



## Purpose and Scope

This document describes the various strategies for fine-tuning pretrained scPRINT-2 models for downstream tasks. Fine-tuning adapts a pretrained foundation model to specific biological applications or datasets by selectively updating model parameters with task-specific objectives. For general pretraining procedures, see [Pretraining](#6.2). For task-specific implementations that use these fine-tuning strategies, see [Task System](#5).

---

## Fine-tuning Approaches Overview

scPRINT-2 supports multiple fine-tuning strategies depending on the target task and available computational resources. The core approaches are:

**Full Fine-tuning**: All model parameters are updated during training. Used when sufficient data and compute are available.

**Parameter Freezing**: Selective layers are frozen while others are trained. Used to preserve learned representations while adapting specific components.

**Gene Embedding Fine-tuning**: Only gene embeddings are updated while the transformer backbone remains frozen. Useful for species adaptation or domain-specific vocabularies.

**xpressor Mode**: A lightweight fine-tuning mode that updates only the expression decoder and classification heads, keeping all encoders frozen.

```mermaid
graph TB
    subgraph "Pretrained Model"
        GeneEnc["Gene Encoder<br/>precpt_gene_emb"]
        ExprEnc["Expression Encoder<br/>expr_encoder_layers"]
        Transformer["Transformer Backbone<br/>nlayers, d_model"]
        CellBlocks["Cell-Specific Blocks<br/>cell_specific_blocks"]
        ExprDec["Expression Decoder<br/>ZINB parameters"]
        ClassHeads["Classification Heads<br/>layers_cls"]
    end
    
    subgraph "Fine-tuning Strategies"
        FullFT["Full Fine-tuning<br/>All parameters trainable"]
        FrozenEmb["Frozen Embeddings<br/>freeze_embeddings: True"]
        FTGeneEmb["Fine-tune Gene Embeddings<br/>finetune_gene_emb: True"]
        XpressorMode["xpressor Mode<br/>Freeze encoders + transformer"]
    end
    
    GeneEnc -.freeze/unfreeze.-> FrozenEmb
    GeneEnc -.fine-tune.-> FTGeneEmb
    Transformer -.all trainable.-> FullFT
    Transformer -.frozen.-> XpressorMode
    ExprDec -.trainable.-> XpressorMode
    ClassHeads -.trainable.-> XpressorMode
    
    style FullFT fill:#f9f9f9
    style XpressorMode fill:#f9f9f9
```

**Diagram: Fine-tuning Strategy Options**

Sources: [config/base_v2.yml:46-71](), [config/ablation_study.yml:42-58]()

---

## Parameter Freezing Patterns

### Embedding Layer Control

The model provides explicit control over gene and cell embedding freezing through configuration parameters:

| Parameter | Type | Effect | Use Case |
|-----------|------|--------|----------|
| `freeze_embeddings` | bool | Freezes gene position and expression embeddings | Preserve pretrained feature extraction |
| `finetune_gene_emb` | bool | Allows updating gene embeddings while keeping others frozen | Species adaptation, vocabulary extension |

**Configuration Example:**
```yaml
model:
  freeze_embeddings: True    # Freeze all embeddings
  finetune_gene_emb: True    # Except gene embeddings
  precpt_gene_emb: ./data/main/gene_embs/
```

### Layer-wise Freezing

The transformer architecture supports selective layer freezing. Common patterns include:

**Bottom-layer Freezing**: Freeze early transformer layers (feature extractors) while fine-tuning later layers (task-specific representations).

**Top-layer Fine-tuning**: Update only classification heads and decoder layers, useful for label projection tasks.

**Progressive Unfreezing**: Gradually unfreeze layers from top to bottom during training (requires custom implementation).

Sources: [config/base_v2.yml:46-71](), [config/ablation_study.yml:42-58]()

---

## Learning Rate and Optimization Strategies

### Learning Rate Schedules

Fine-tuning typically uses lower learning rates than pretraining to avoid catastrophic forgetting. The configuration system supports various scheduling strategies:

```mermaid
graph LR
    subgraph "Optimizer Configuration"
        BaseParams["Base Parameters<br/>lr, weight_decay"]
        GradClip["Gradient Clipping<br/>gradient_clip_val: 2-40"]
        Accumulation["Gradient Accumulation<br/>accumulate_grad_batches"]
    end
    
    subgraph "Fine-tuning Adjustments"
        LowerLR["Lower Learning Rate<br/>~10x reduction from pretrain"]
        WarmupSteps["Shorter Warmup<br/>Fewer steps needed"]
        EarlyStopping["Early Stopping<br/>patience: 6"]
    end
    
    BaseParams --> LowerLR
    BaseParams --> WarmupSteps
    GradClip --> EarlyStopping
    
    style LowerLR fill:#f9f9f9
    style EarlyStopping fill:#f9f9f9
```

**Diagram: Fine-tuning Optimization Configuration**

**Gradient Clipping**: The `gradient_clip_val` parameter prevents exploding gradients during fine-tuning. Values range from 2 (strict clipping) to 40 (loose clipping) depending on model size and data characteristics.

```yaml
trainer:
  gradient_clip_val: 40          # Looser for base_v2
  gradient_clip_algorithm: norm
  accumulate_grad_batches: 1     # Increase for memory constraints
```

**Early Stopping**: Fine-tuning uses early stopping to prevent overfitting on smaller task-specific datasets:

```yaml
scprint_early_stopping:
  patience: 6  # Stop if validation loss doesn't improve for 6 epochs
```

Sources: [config/base_v2.yml:1-45](), [config/ablation_study.yml:1-41](), [slurm/submit.sh:1-33]()

---

## Task-Specific Fine-tuning Configurations

### Batch Correction Fine-tuning

The `FinetuneBatchClass` task provides specialized fine-tuning for batch effect removal and label projection. It supports two modes:

**xpressor Mode**: Only updates expression decoder and classification heads, freezing all encoders and the transformer backbone.

**Full Mode**: Updates entire model architecture with MMD loss for batch alignment.

```mermaid
graph TB
    subgraph "FinetuneBatchClass Implementation"
        LoadModel["Load Pretrained Model<br/>scPRINT2.load_from_checkpoint"]
        SetMode["Configure Mode<br/>mode: 'xpressor' | 'full'"]
        PrepareData["Prepare Data<br/>Preprocessor + collation"]
        
        subgraph "xpressor Mode"
            FreezeEnc["Freeze Encoders<br/>Gene + Expression"]
            FreezeTrans["Freeze Transformer<br/>All layers frozen"]
            TrainDec["Train Decoder<br/>Expression + Classification"]
        end
        
        subgraph "full Mode"
            TrainAll["Train All Layers<br/>With MMD loss"]
            MMDLoss["MMD Loss on Embeddings<br/>Batch effect removal"]
        end
        
        SetupTrainer["PyTorch Lightning Trainer<br/>DDP strategy"]
        FitModel["model.fit()<br/>Task-specific training"]
    end
    
    LoadModel --> SetMode
    SetMode --> PrepareData
    PrepareData --> SetupTrainer
    
    SetMode -.xpressor.-> FreezeEnc
    FreezeEnc --> FreezeTrans
    FreezeTrans --> TrainDec
    TrainDec --> SetupTrainer
    
    SetMode -.full.-> TrainAll
    TrainAll --> MMDLoss
    MMDLoss --> SetupTrainer
    
    SetupTrainer --> FitModel
```

**Diagram: FinetuneBatchClass Fine-tuning Workflow**

**Loss Configuration for Batch Correction:**

Fine-tuning for batch correction requires careful weighting of multiple loss components:

| Loss Component | Scale Parameter | Purpose |
|----------------|-----------------|---------|
| Expression (ZINB) | `zinb_and_mse: True` | Preserve expression patterns |
| Classification | `class_scale: 6` | Cell type prediction |
| Contrastive | `ecs_scale: 0.2` | Embedding similarity |
| Class Dissimilarity | `class_embd_diss_scale: 0.3` | Ontology-aware embedding |
| VAE KL | `vae_kl_scale: 0.0002` | Latent space regularization |

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:59-75](), [config/base_v2.yml:31-43]()

### Gene Network Inference Fine-tuning

The `GNInfer` task uses a frozen pretrained model but can optionally fine-tune attention mechanisms for specific regulatory networks:

```yaml
# GNInfer does not require fine-tuning in most cases
# Attention extraction uses pretrained weights
gninfer:
  layer: [0, 1]              # Which transformer layers to extract from
  preprocess: softmax        # Attention preprocessing method
  head_agg: mean_full        # Attention head aggregation
```

The attention patterns from specific layers can be fine-tuned if regulatory networks in the target domain differ significantly from pretraining data.

Sources: [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1-100]()

### Cell Embedding and Classification Fine-tuning

The `Embedder` task supports fine-tuning for improved classification on specific cell types or tissues:

**Classification Head Fine-tuning**: Update only the classification layers (`layers_cls`) while freezing the embedding generation components.

**Compressed Dimensions**: The model uses compressed classification dimensions for efficiency. Fine-tuning can adjust these dimensions:

```yaml
model:
  layers_cls: [256]  # Classification MLP dimensions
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
```

**Hierarchical Classification Loss**: Fine-tuning preserves hierarchical relationships in cell type ontologies:

```yaml
data:
  hierarchical_clss:
    - cell_type_ontology_term_id
    - tissue_ontology_term_id
    - disease_ontology_term_id
    - age_group
    - assay_ontology_term_id
    - self_reported_ethnicity_ontology_term_id
```

Sources: [config/base_v2.yml:72-84](), [config/base_v2.yml:101-107](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:67-69]()

---

## Fine-tuning Workflows

### Standard Fine-tuning Workflow

The typical fine-tuning workflow involves:

1. **Load Pretrained Checkpoint**: Use `scPRINT2.load_from_checkpoint()` with a pretrained model file
2. **Configure Task**: Set task-specific parameters (embedder, denoiser, etc.)
3. **Prepare Data**: Use `Preprocessor` to prepare task-specific data with appropriate filtering
4. **Set Freezing Pattern**: Configure `freeze_embeddings` and `finetune_gene_emb` based on strategy
5. **Adjust Hyperparameters**: Lower learning rate, set early stopping patience
6. **Train with Monitoring**: Use WandB logging and checkpointing callbacks
7. **Evaluate**: Compute task-specific metrics (scib_metrics for batch correction, BenGRN for networks)

```mermaid
graph TB
    Start["Start Fine-tuning"] --> LoadCkpt["Load Checkpoint<br/>scPRINT2.load_from_checkpoint"]
    LoadCkpt --> ConfigTask["Configure Task<br/>Embedder | FinetuneBatchClass | etc."]
    ConfigTask --> PrepData["Prepare Data<br/>Preprocessor with task filters"]
    PrepData --> SetFreeze["Set Freezing Pattern<br/>freeze_embeddings, finetune_gene_emb"]
    SetFreeze --> AdjustHP["Adjust Hyperparameters<br/>Lower LR, early stopping"]
    AdjustHP --> TrainModel["Train Model<br/>PyTorch Lightning Trainer"]
    TrainModel --> Eval["Evaluate<br/>Task-specific metrics"]
    Eval --> Done["Fine-tuning Complete"]
    
    TrainModel -.checkpoint.-> BestModel["Save Best Model<br/>ModelCheckpoint callback"]
    TrainModel -.monitor.-> WandB["Log to WandB<br/>Loss curves, metrics"]
```

**Diagram: Standard Fine-tuning Workflow Steps**

Sources: [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:1-200](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:454-482]()

### SLURM-based Fine-tuning Execution

For large-scale fine-tuning on HPC clusters, the SLURM script supports job requeuing and fault tolerance:

```bash
#!/bin/bash
#SBATCH --signal=SIGUSR1@180  # Signal 180s before timeout
#SBATCH --requeue              # Allow job requeuing

# Checkout specific version if needed
if [ -n "$2" ]; then
    git checkout "$2"
fi

# Run fine-tuning
srun scprint2 fit --config path/to/finetune_config.yml \
                  --ckpt_path path/to/pretrained.ckpt \
                  --trainer.default_root_dir ./$SLURM_JOB_ID

# Handle exit codes
if [ $? -eq 99 ]; then
    exit 99  # Requeue signal
fi
```

The fine-tuning job can automatically resume from the last checkpoint if interrupted, enabling long fine-tuning runs within HPC time limits.

Sources: [slurm/submit.sh:1-33]()

---

## Configuration Parameter Reference

### Key Fine-tuning Parameters

The following table summarizes critical configuration parameters for fine-tuning:

| Category | Parameter | Type | Default | Fine-tuning Usage |
|----------|-----------|------|---------|-------------------|
| **Freezing** | `freeze_embeddings` | bool | True | Keep True for most fine-tuning |
| | `finetune_gene_emb` | bool | False | Set True for species adaptation |
| **Architecture** | `checkpointing` | bool | True | Enable for memory efficiency |
| | `layers_cls` | list[int] | [256] | Adjust for classification tasks |
| **Training** | `gradient_clip_val` | float | 2-40 | Lower for small datasets |
| | `accumulate_grad_batches` | int | 1 | Increase for larger effective batch |
| | `precision` | str | "16-mixed" | Use mixed precision for speed |
| **Loss Scales** | `class_scale` | float | 6 | Weight for classification loss |
| | `ecs_scale` | float | 0.2 | Weight for contrastive loss |
| | `vae_kl_scale` | float | 0.0002 | Weight for VAE regularization |
| **Data** | `max_len` | int | 2200-3200 | Context length for fine-tuning |
| | `batch_size` | int | 30-64 | Adjust based on GPU memory |
| | `validation_split` | float | 0.05 | Hold-out for early stopping |

### Fine-tuning vs Pretraining Differences

Key configuration differences between pretraining and fine-tuning:

**Pretraining (base_v2.yml)**:
- `limit_train_batches: 20000` - Full epoch training
- `reload_dataloaders_every_n_epochs: 20` - Regular data refresh
- `n_samples_per_epoch: 1300000` - Large dataset
- `test_every: 10` - Infrequent testing

**Fine-tuning (typical)**:
- `limit_train_batches: 5000` - Fewer steps per epoch
- `reload_dataloaders_every_n_epochs: 1` - More frequent reloading
- `n_samples_per_epoch: 100000` - Smaller task-specific dataset
- `test_every: 1` - Frequent validation for early stopping

Sources: [config/base_v2.yml:1-129](), [config/ablation_study.yml:1-112]()

---

## Best Practices

### When to Use Each Strategy

| Strategy | Use Case | Advantages | Disadvantages |
|----------|----------|------------|---------------|
| **Full Fine-tuning** | Large task dataset (>100k cells), distinct from pretraining | Maximum adaptation | Risk of overfitting, high compute |
| **Frozen Embeddings** | Limited data, similar domain | Fast training, low overfitting | Limited adaptation capacity |
| **Gene Embedding FT** | New species, custom gene sets | Preserves transformer knowledge | Requires species-specific embeddings |
| **xpressor Mode** | Label projection, batch correction | Very fast, low memory | Cannot adapt representations |

### Monitoring Fine-tuning Progress

Use WandB logging to monitor key metrics:

- **Training Loss**: Should decrease steadily without sudden spikes
- **Validation Loss**: Watch for divergence from training loss (overfitting indicator)
- **Task Metrics**: Classification accuracy, batch correction scores, correlation metrics
- **Learning Rate**: Ensure schedule is appropriate for fine-tuning phase

Early stopping with patience of 6 epochs is recommended to prevent overfitting on smaller fine-tuning datasets.

Sources: [config/base_v2.yml:44-45](), [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb:1-300]()

---

## Related Pages

- [Configuration System](#6.1): Details on YAML configuration and Hydra overrides
- [Pretraining](#6.2): Initial model training procedures
- [Distributed Training](#6.4): Multi-GPU and FSDP strategies for large-scale fine-tuning
- [Task System](#5): Specific task implementations using fine-tuning
- [Fine-tuning and Batch Correction](#5.5): FinetuneBatchClass implementation details

---