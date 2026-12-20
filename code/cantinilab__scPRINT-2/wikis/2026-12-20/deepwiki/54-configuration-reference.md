# Configuration Reference

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/ablation_study.yml](config/ablation_study.yml)
- [config/all_possible_ablations.yaml](config/all_possible_ablations.yaml)
- [config/base_v2.yml](config/base_v2.yml)
- [config/compress_class_medium.yaml](config/compress_class_medium.yaml)
- [slurm/submit.sh](slurm/submit.sh)

</details>



This document provides a complete reference for all configuration parameters used in scPRINT-2. Configuration files are YAML-based and managed through the Hydra framework, allowing hierarchical composition and command-line overrides. For information on how to use these configurations during training, see [Training](#6). For deployment-specific configuration such as SLURM parameters, see [SLURM Integration](#7.2).

## Configuration System Overview

scPRINT-2 uses a hierarchical YAML configuration system with Hydra for parameter management. The system supports:

- **Base configurations**: Foundation configs like `base_v2.yml` that define default parameters
- **Model variants**: Specialized configs for different model sizes (small/medium/large/vlarge)
- **Ablation studies**: 280+ experiment configurations for systematic component testing
- **Command-line overrides**: Dynamic parameter modification via `--param.subparam value` syntax

```mermaid
graph TB
    BaseConfig["base_v2.yml<br/>Base Configuration"]
    AblationConfig["ablation_study.yml<br/>Ablation Base"]
    ModelVariants["Model Size Configs<br/>compress_class_*.yaml"]
    
    CLI["CLI Override<br/>--model.nlayers 12"]
    HydraEngine["Hydra Framework<br/>OmegaConf Resolver"]
    
    BaseConfig --> HydraEngine
    AblationConfig --> HydraEngine
    ModelVariants --> HydraEngine
    CLI --> HydraEngine
    
    HydraEngine --> TrainerConfig["trainer.*<br/>PyTorch Lightning"]
    HydraEngine --> TrainingConfig["scprint_training.*<br/>Loss scales, noise"]
    HydraEngine --> ModelConfig["model.*<br/>Architecture params"]
    HydraEngine --> DataConfig["data.*<br/>Loading & preprocessing"]
    
    TrainerConfig --> LightningTrainer["lightning.Trainer"]
    TrainingConfig --> scPRINT2Model["scPRINT2 forward/loss"]
    ModelConfig --> scPRINT2Model
    DataConfig --> ScDataLoader["scDataLoader"]
```

**Sources:** [config/base_v2.yml:1-129](), [config/ablation_study.yml:1-112](), [slurm/submit.sh:19]()

## Top-Level Parameters

These parameters control global settings that apply across the entire training pipeline.

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `project` | str | `scprint_v2` | Weights & Biases project name for experiment tracking |
| `seed_everything` | int | `42` | Global random seed for reproducibility (can be `50`, `52` for ablations) |
| `set_float32_matmul_precision` | bool | `True` | Use TensorFloat-32 precision for matrix multiplication (faster on A100/H100) |
| `wandblog` | str | `parameters` | W&B logging level: `all`, `parameters`, or `gradients` |
| `ckpt_path` | str/null | `null` | Path to checkpoint for resuming training or fine-tuning |

**Example Configuration:**

```yaml
project: scprint_ablation
seed_everything: 50
set_float32_matmul_precision: True
wandblog: all
ckpt_path: null
```

**Sources:** [config/base_v2.yml:1-4](), [config/ablation_study.yml:1-5]()

## Trainer Configuration

The `trainer` section configures PyTorch Lightning's `Trainer` class for distributed training, logging, and checkpointing.

### Core Trainer Parameters

| Parameter | Type | Default (base_v2) | Default (ablation) | Description |
|-----------|------|-------------------|-------------------|-------------|
| `precision` | str | `16-mixed` | `16-mixed` | Mixed precision training mode (16-bit/32-bit) |
| `strategy` | str | `ddp_find_unused_parameters_true` | N/A | Distributed strategy: `ddp`, `fsdp`, or `ddp_find_unused_parameters_true` |
| `use_distributed_sampler` | bool | `False` | N/A | Whether to use PyTorch's distributed sampler (custom sampling used instead) |
| `gradient_clip_val` | float | `40` | `40` | Maximum gradient norm for clipping (prevents exploding gradients) |
| `gradient_clip_algorithm` | str | `norm` | `norm` | Clipping algorithm: `norm` or `value` |
| `log_every_n_steps` | int | `100` | `100` | Steps between logging metrics to W&B |
| `limit_train_batches` | int | `20000` | `20000` | Max batches per training epoch (can be reduced for faster ablations) |
| `limit_val_batches` | int | `20000` | `10000` | Max batches per validation epoch |
| `limit_test_batches` | int | `1` | `1` | Test batches (testing done separately via tasks) |
| `accumulate_grad_batches` | int | `1` | `1` | Gradient accumulation steps (effective batch size multiplier) |
| `reload_dataloaders_every_n_epochs` | int | N/A | `20` | Epochs between resampling data groups (curriculum learning) |
| `max_epochs` | int | N/A | `21` | Maximum training epochs |

### Logger Configuration

The logger is configured as a list under `trainer.logger`:

```yaml
logger:
  - class_path: lightning.pytorch.loggers.WandbLogger
    init_args:
      project: ${project}  # References top-level project parameter
      save_dir: /pasteur/zeus/projets/p02/ml4ig_hot/Users/jkalfon/
      offline: False
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `class_path` | str | Full class path to logger (e.g., `lightning.pytorch.loggers.WandbLogger`) |
| `init_args.project` | str | W&B project name (uses `${project}` variable substitution) |
| `init_args.save_dir` | str | Local directory for logs and checkpoints |
| `init_args.offline` | bool | Run W&B in offline mode (logs saved locally) |

### Callbacks Configuration

Callbacks are configured as a list under `trainer.callbacks`:

```yaml
callbacks:
  - class_path: lightning.pytorch.callbacks.ModelCheckpoint
    init_args:
      monitor: val_loss
      save_top_k: 5
      save_last: True
```

| Callback | Parameter | Type | Default | Description |
|----------|-----------|------|---------|-------------|
| ModelCheckpoint | `monitor` | str | `val_loss` | Metric to monitor for best model selection |
| ModelCheckpoint | `save_top_k` | int | `5` (base_v2) / `15` (ablation) | Number of best checkpoints to keep |
| ModelCheckpoint | `save_last` | bool | `True` | Always save the last checkpoint |

**Diagram: Trainer Configuration Flow**

```mermaid
graph LR
    YAMLConfig["YAML Config<br/>trainer section"]
    
    YAMLConfig --> Precision["precision: 16-mixed<br/>FP16 + FP32"]
    YAMLConfig --> Strategy["strategy: ddp_find_unused_parameters_true<br/>Multi-GPU"]
    YAMLConfig --> GradClip["gradient_clip_val: 40<br/>gradient_clip_algorithm: norm"]
    YAMLConfig --> Limits["limit_train_batches: 20000<br/>limit_val_batches: 20000"]
    
    YAMLConfig --> LoggerSection["logger:<br/>- class_path"]
    YAMLConfig --> CallbacksSection["callbacks:<br/>- class_path"]
    
    LoggerSection --> WandBLogger["WandbLogger<br/>project, save_dir, offline"]
    CallbacksSection --> ModelCheckpoint["ModelCheckpoint<br/>monitor, save_top_k"]
    CallbacksSection --> EarlyStopping["EarlyStopping<br/>(via scprint_early_stopping)"]
    
    Precision --> LightningTrainer["lightning.Trainer<br/>Instantiation"]
    Strategy --> LightningTrainer
    GradClip --> LightningTrainer
    Limits --> LightningTrainer
    WandBLogger --> LightningTrainer
    ModelCheckpoint --> LightningTrainer
```

**Sources:** [config/base_v2.yml:5-30](), [config/ablation_study.yml:6-31]()

## Training Parameters (scprint_training)

The `scprint_training` section controls training-specific behavior including loss functions, data augmentation, and task-specific features.

### Core Training Parameters

| Parameter | Type | Default (base_v2) | Default (ablation) | Description |
|-----------|------|-------------------|-------------------|-------------|
| `run_full_forward` | bool | `True` | `False` | Run full forward pass through all model components vs selective |
| `test_every` | int | `10` | `5` | Epochs between running test evaluations |
| `do_generate` | bool | `True` | `True` | Enable generative decoder (expression synthesis) |
| `zinb_and_mse` | bool | `True` | N/A | Use both ZINB and MSE losses for expression reconstruction |
| `var_context_length` | bool | `True` | N/A | Enable variable context length (vs fixed `max_len`) |

### Loss Function Scales

These parameters control the weighting of different loss components in the total loss:

| Parameter | Type | Default (base_v2) | Default (ablation) | Description |
|-----------|------|-------------------|-------------------|-------------|
| `class_scale` | float | `6` | N/A | Scale for classification loss (hierarchical ontology prediction) |
| `cce_scale` | float | `0.2` | `0` | Scale for contrastive cell embedding loss (NT-Xent) |
| `ecs_scale` | float | `0.2` | `0` | Scale for ECS (Elastic Cell Similarity) contrastive loss |
| `class_embd_diss_scale` | float | `0.3` | `0.1` | Scale for class embedding dissimilarity regularization |
| `vae_kl_scale` | float | `0.0002` | N/A | Scale for VAE KL divergence regularization |

### Data Augmentation Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `noise` | list[float] | `[0.8, 1.0]` (base_v2) / `[]` (ablation) | Downsampling noise levels for denoising task (e.g., 0.6 = 60% of reads) |
| `mask_ratio` | list[float/str] | `[]` (base_v2) / `[0.3]` (ablation) | Masking ratios for masked prediction; `["TF"]` for TF-specific masking |

### Task Flags

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `do_denoise` | bool | Derived from `noise` | Enable denoising task (automatically true if `noise` is non-empty) |
| `do_cce` | bool | Derived from `cce_scale` | Enable contrastive cell embedding |
| `do_ecs` | bool | Derived from `ecs_scale` | Enable ECS contrastive loss |
| `do_mvc` | bool | `False` | Enable Masked Value Completion (MVC) decoder |

**Diagram: Loss Weighting System**

```mermaid
graph TB
    TrainingParams["scprint_training config"]
    
    TrainingParams --> ExpressionLoss["Expression Reconstruction<br/>zinb_and_mse: True"]
    TrainingParams --> ClassLoss["Classification<br/>class_scale: 6"]
    TrainingParams --> ContrastiveLosses["Contrastive Losses"]
    TrainingParams --> Regularization["Regularization"]
    
    ExpressionLoss --> ZINBLoss["ZINB Loss<br/>μ, θ, π params"]
    ExpressionLoss --> MSELoss["MSE Loss<br/>Backup objective"]
    
    ClassLoss --> HierarchicalLoss["Hierarchical BCE<br/>9 ontology classes"]
    
    ContrastiveLosses --> CCE["CCE (NT-Xent)<br/>cce_scale: 0.2"]
    ContrastiveLosses --> ECS["ECS Loss<br/>ecs_scale: 0.2"]
    
    Regularization --> ClassEmbd["Class Embd Diss<br/>class_embd_diss_scale: 0.3"]
    Regularization --> VAEKL["VAE KL<br/>vae_kl_scale: 0.0002"]
    
    ZINBLoss --> TotalLoss["Weighted Total Loss"]
    MSELoss --> TotalLoss
    HierarchicalLoss --> TotalLoss
    CCE --> TotalLoss
    ECS --> TotalLoss
    ClassEmbd --> TotalLoss
    VAEKL --> TotalLoss
```

**Sources:** [config/base_v2.yml:31-43](), [config/ablation_study.yml:32-41](), [config/all_possible_ablations.yaml:151-209]()

## Early Stopping Configuration (scprint_early_stopping)

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `patience` | int | `6` | Number of epochs with no validation loss improvement before stopping |

This section is typically used in conjunction with PyTorch Lightning's `EarlyStopping` callback.

**Sources:** [config/base_v2.yml:44-45]()

## Model Architecture Parameters

The `model` section defines the transformer architecture, embedding strategies, and decoder configurations.

### Core Architecture Parameters

| Parameter | Type | Default (base_v2) | Default (ablation) | Description |
|-----------|------|-------------------|-------------------|-------------|
| `d_model` | int | `256` | `256` | Dimension of model embeddings (gene-level blocks) |
| `nlayers` | int | `8` | N/A | Number of transformer layers (gene-level) |
| `nhead` | int | `4` | N/A | Number of attention heads (gene-level) |
| `num_heads_kv` | int | `4` | `4` | Number of key-value heads (grouped query attention) |
| `dropout` | float | `0.02` | `0.1` | Dropout probability for regularization |
| `attention` | str | `normal` | `normal` | Attention mechanism: `normal`, `flash`, or custom |

### Cell-Specific Blocks

When `cell_specific_blocks: True`, additional cell-level transformer blocks are added:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `cell_specific_blocks` | bool | `True` (base_v2) / `False` (ablation) | Enable cell-level transformer blocks |
| `d_model_cell` | int | `256` | Dimension for cell-level embeddings |
| `nlayers_cell` | int | `6` | Number of cell-level transformer layers |
| `nhead_cell` | int | `4` | Number of cell-level attention heads |
| `num_heads_kv_cell` | int | `4` | Number of cell-level key-value heads |

### Expression Encoder Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `expr_encoder_layers` | int | `1` | Number of expression encoder layers |
| `expr_emb_style` | str | `metacell` | Expression encoding style: `continuous`, `binned`, or `metacell` |
| `normalization` | str | `log` | Input normalization: `log`, `sum`, or other |
| `depth_atinput` | bool | `False` | Include sequencing depth as input feature |

### Gene Embedding Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `precpt_gene_emb` | str | `./data/main/gene_embs/` | Path to pre-computed gene embeddings (ESM2/ESM3) |
| `gene_pos_file` | str | `./data/main/gene_locs/all_locs.parquet` | Path to gene position file |
| `freeze_embeddings` | bool | `True` | Freeze gene embeddings during training |
| `finetune_gene_emb` | bool | `True` (base_v2) / `False` (ablation) | Fine-tune gene embeddings with small learning rate |

### Decoder Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `layers_cls` | list[int] | `[256]` | Hidden layer dimensions for classification decoder |
| `zinb` | bool | `True` | Use ZINB decoder for expression (vs plain decoder) |
| `pred_embedding` | list[str] | `["cell_type_ontology_term_id"]` | Which embeddings to predict (for contrastive learning) |

### Class Compression Dimensions

The `compress_class_dim` parameter specifies bottleneck dimensions for each ontology class, enabling efficient multi-label prediction:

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
```

| Class | Default Dim | Description |
|-------|-------------|-------------|
| `cell_type_ontology_term_id` | 64 | Cell type ontology bottleneck |
| `tissue_ontology_term_id` | 32 | Tissue ontology bottleneck |
| `disease_ontology_term_id` | 32 | Disease ontology bottleneck |
| `age_group` | 8 | Age group bottleneck |
| `assay_ontology_term_id` | 12 | Assay type bottleneck |
| `self_reported_ethnicity_ontology_term_id` | 8 | Ethnicity bottleneck |
| `sex_ontology_term_id` | 2 | Sex bottleneck |
| `organism_ontology_term_id` | 8 | Organism bottleneck |
| `cell_culture` | 2 | Cell culture status bottleneck |

**Total compressed dimension:** 168

### Performance Optimization Flags

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `residual_in_fp32` | bool | `True` | Compute residual connections in FP32 for numerical stability |
| `checkpointing` | bool | `True` (base_v2) / `False` (ablation) | Enable gradient checkpointing (trades compute for memory) |
| `fused_dropout_add_ln` | bool | `False` | Use fused dropout+add+layernorm kernel |
| `fused_mlp` | bool | `False` | Use fused MLP kernel |
| `fused_bias_fc` | bool | `False` | Use fused bias+fully connected kernel |
| `drop_path_rate` | float | `0` | Stochastic depth dropout rate (0 = disabled) |
| `attn_bias` | str | N/A | Attention bias mode: `full`, `faded`, or none |

**Diagram: Model Architecture Configuration**

```mermaid
graph TB
    ModelConfig["model config"]
    
    ModelConfig --> GeneLevelArch["Gene-Level Architecture"]
    ModelConfig --> CellLevelArch["Cell-Level Architecture<br/>(if cell_specific_blocks)"]
    ModelConfig --> Embeddings["Embedding Configuration"]
    ModelConfig --> Decoders["Decoder Configuration"]
    
    GeneLevelArch --> GeneParams["d_model: 256<br/>nlayers: 8<br/>nhead: 4<br/>num_heads_kv: 4"]
    
    CellLevelArch --> CellParams["d_model_cell: 256<br/>nlayers_cell: 6<br/>nhead_cell: 4<br/>num_heads_kv_cell: 4"]
    
    Embeddings --> GeneEmb["precpt_gene_emb:<br/>./data/main/gene_embs/"]
    Embeddings --> GeneLoc["gene_pos_file:<br/>all_locs.parquet"]
    Embeddings --> ExprEnc["expr_emb_style: metacell<br/>expr_encoder_layers: 1"]
    
    Decoders --> ExprDecoder["Expression Decoder<br/>zinb: True<br/>(μ, θ, π)"]
    Decoders --> ClassDecoder["Classification Decoder<br/>layers_cls: [256]<br/>compress_class_dim"]
    Decoders --> GenerativeDecoder["Generative Decoder<br/>(if do_generate)"]
    
    GeneParams --> TransformerBlock["scPRINT2Model<br/>transformer blocks"]
    CellParams --> TransformerBlock
    GeneEmb --> TransformerBlock
    GeneLoc --> TransformerBlock
    ExprEnc --> TransformerBlock
```

**Sources:** [config/base_v2.yml:46-84](), [config/ablation_study.yml:42-72](), [config/compress_class_medium.yaml:1-17]()

## Data Pipeline Parameters

The `data` section configures data loading, preprocessing, sampling strategies, and augmentation.

### Data Source Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `collection_name` | str | `scPRINT-V2 (all+tahoe+scbase) filtered` | lamindb collection name for training data |
| `organisms` | list[str] | N/A | Filter by organism IDs (e.g., `["NCBITaxon:9606"]` for human only) |

**Available collections (examples from ablations):**
- `scPRINT-V2 (all+tahoe+scbase) filtered` - Full multi-species dataset
- `scPRINT-V2 (good quality) filtered` - High-quality subset
- `scPRINT-V2 (100 random humans)` - 100 human datasets for quick experiments

### Data Loading Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `batch_size` | int | `30` (base_v2) / `64` (ablation) | Training batch size |
| `num_workers` | int | `16` (base_v2) / `10` (ablation) | Number of data loading workers |
| `pin_memory` | bool | `True` | Pin memory for faster GPU transfer |
| `prefetch_factor` | int | `3` | Number of batches to prefetch per worker |
| `persistent_workers` | bool | Commented out | Keep workers alive between epochs |

### Sampling and Splitting

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `n_samples_per_epoch` | int | `1300000` (base_v2) / `1400000` (ablation) | Total samples per epoch across all GPUs |
| `validation_split` | float | `0.05` | Fraction of data for validation |
| `test_split` | float | `0.02` | Fraction of data for testing |
| `replacement` | bool | `True` (default) / `False` (ablation) | Sample with or without replacement |

### Context Length and Gene Selection

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `max_len` | int | `3200` (base_v2) / `2200` (ablation) | Maximum number of genes per cell (context length) |
| `how` | str | `random expr` | Gene selection strategy: `random expr`, `most expr`, etc. |

### Preprocessing Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `metacell_mode` | float | `0` (base_v2) / `0.2` (ablation) | Metacell aggregation probability (0 = disabled, 0.2 = 20% of samples) |
| `get_knn_cells` | bool | `True` | Compute k-nearest neighbors for contrastive learning |
| `do_gene_pos` | bool | `True` (default) / `False` (ablation) | Use gene positional encodings |
| `gene_position_tolerance` | int | `100` (default) / `1000` (ablation) | Tolerance for gene position clustering (bp) |

### Class Weight Configuration

These parameters control the weighting scheme for balanced sampling across cell types, tissues, and other metadata:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `weight_scaler` | int | `500` (base_v2) / `200` (ablation) | Overall scale factor for sample weights |
| `clss_to_weight` | list[str] | See below | Classes to use for computing sample weights |

**Default classes for weighting (base_v2):**
```yaml
clss_to_weight:
  - clust_cell_type        # Clustered cell type (balanced)
  - tissue_ontology_term_id
  - disease_ontology_term_id
  - assay_ontology_term_id
  - self_reported_ethnicity_ontology_term_id
  - sex_ontology_term_id
  - organism_ontology_term_id
  - cell_culture
  - nnz                     # Number of non-zero genes
```

### Classification Configuration

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `clss_to_predict` | list[str] | 9 ontology classes | Which metadata fields to predict during training |
| `hierarchical_clss` | list[str] | Subset of `clss_to_predict` | Which classes use hierarchical loss (ontology tree structure) |

**Default classification targets:**
```yaml
clss_to_predict:
  - cell_type_ontology_term_id
  - tissue_ontology_term_id
  - disease_ontology_term_id
  - age_group
  - assay_ontology_term_id
  - self_reported_ethnicity_ontology_term_id
  - sex_ontology_term_id
  - organism_ontology_term_id
  - cell_culture
```

**Default hierarchical classes (use ontology tree for loss):**
```yaml
hierarchical_clss:
  - cell_type_ontology_term_id
  - tissue_ontology_term_id
  - disease_ontology_term_id
  - age_group
  - assay_ontology_term_id
  - self_reported_ethnicity_ontology_term_id
```

### Curriculum Learning

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `curiculum` | int | `15` | Number of epochs to gradually increase context length |

**Diagram: Data Pipeline Configuration Flow**

```mermaid
graph TB
    DataConfig["data config"]
    
    DataConfig --> Source["collection_name:<br/>scPRINT-V2 filtered"]
    DataConfig --> Sampling["Sampling Strategy"]
    DataConfig --> Preprocessing["Preprocessing"]
    DataConfig --> ClassConfig["Classification Config"]
    
    Source --> LaminDB["lamindb<br/>Query artifacts"]
    
    Sampling --> BatchSize["batch_size: 30<br/>num_workers: 16"]
    Sampling --> Splits["validation_split: 0.05<br/>test_split: 0.02"]
    Sampling --> NSamples["n_samples_per_epoch:<br/>1,300,000"]
    Sampling --> Replacement["replacement: True<br/>(with replacement)"]
    
    Preprocessing --> MaxLen["max_len: 3200<br/>how: random expr"]
    Preprocessing --> Metacell["metacell_mode: 0<br/>(disabled)"]
    Preprocessing --> GenePos["do_gene_pos: True<br/>gene_position_tolerance: 100"]
    Preprocessing --> KNN["get_knn_cells: True<br/>(for contrastive)"]
    
    ClassConfig --> ToPredict["clss_to_predict:<br/>9 ontology classes"]
    ClassConfig --> Hierarchical["hierarchical_clss:<br/>6 classes with tree"]
    ClassConfig --> Weighting["clss_to_weight:<br/>9 classes + nnz"]
    ClassConfig --> WeightScale["weight_scaler: 500"]
    
    LaminDB --> ScDataLoader["scDataLoader"]
    BatchSize --> ScDataLoader
    Splits --> ScDataLoader
    NSamples --> ScDataLoader
    MaxLen --> ScDataLoader
    Metacell --> ScDataLoader
    GenePos --> ScDataLoader
    KNN --> ScDataLoader
    ToPredict --> ScDataLoader
    Weighting --> ScDataLoader
```

**Sources:** [config/base_v2.yml:85-129](), [config/ablation_study.yml:73-111](), [config/all_possible_ablations.yaml:11-133]()

## Configuration Overrides via CLI

All configuration parameters can be overridden from the command line using Hydra's dot notation syntax. This is extensively used in SLURM job submission and ablation studies.

### Override Syntax

```bash
scprint2 fit --config config/base_v2.yml \
  --model.nlayers 12 \
  --data.batch_size 64 \
  --trainer.max_epochs 100
```

### Complex Overrides

**Lists:**
```bash
--scprint_training.noise [0.6,0.8]
--data.clss_to_weight '["clust_cell_type","nnz"]'
```

**Nested dictionaries:**
```bash
--model.compress_class_dim.cell_type_ontology_term_id 128
```

**Boolean flags:**
```bash
--model.cell_specific_blocks True
--data.replacement False
```

### Ablation Study Examples

The ablation configuration file demonstrates various override patterns:

**Weight scaling experiment:**
```bash
--data.weight_scaler 3000
```

**Faster iterations (fewer batches per epoch):**
```bash
--trainer.limit_train_batches 10000 \
--trainer.reload_dataloaders_every_n_epochs 5 \
--trainer.max_epochs 40
```

**Human-only dataset:**
```bash
--data.collection_name "scPRINT-V2 (100 random humans)" \
--data.organisms '["NCBITaxon:9606"]'
```

**Disable gene positional encoding:**
```bash
--data.do_gene_pos False
```

**Enable metacell aggregation:**
```bash
--data.metacell_mode 0.2
```

**Test cell-specific blocks:**
```bash
--model.cell_specific_blocks True
```

**Disable dropout:**
```bash
--model.dropout 0
```

**Diagram: CLI Override System**

```mermaid
graph LR
    SlurmScript["slurm/submit.sh"]
    
    SlurmScript --> BaseConfig["--config<br/>config/base_v2.yml"]
    SlurmScript --> Overrides["CLI Overrides<br/>--param.subparam value"]
    
    BaseConfig --> HydraResolver["Hydra<br/>OmegaConf Resolver"]
    Overrides --> HydraResolver
    
    HydraResolver --> FinalConfig["Final Merged<br/>Configuration"]
    
    FinalConfig --> Lightning["lightning.Trainer"]
    FinalConfig --> scPRINT2["scPRINT2 Model"]
    FinalConfig --> ScDataLoader["scDataLoader"]
    
    Overrides --> Example1["--model.nlayers 12"]
    Overrides --> Example2["--data.batch_size 64"]
    Overrides --> Example3["--scprint_training.noise [0.6]"]
```

**Sources:** [slurm/submit.sh:19](), [config/all_possible_ablations.yaml:15-283]()

## Model Size Variants

scPRINT-2 provides several pre-configured model size variants optimized for different compute budgets:

| Variant | Parameters | d_model | nlayers | nhead | Use Case |
|---------|-----------|---------|---------|-------|----------|
| Small | ~90M | 128 | 6 | 4 | Quick experiments, limited GPU memory |
| Medium | ~200M | 256 | 8 | 4 | Balanced performance/efficiency |
| Large | ~600M | 512 | 12 | 8 | High accuracy, moderate compute |
| VLarge | ~1.6B | 1024 | 24 | 16 | Maximum performance, requires FSDP |

**Medium variant configuration example:**
```yaml
model:
  nhead: 4
  nlayers: 8
  layers_cls: [256]
  d_model: 256
  compress_class_dim:
    cell_type_ontology_term_id: 18
    tissue_ontology_term_id: 8
    disease_ontology_term_id: 14
    age_group: 8
    assay_ontology_term_id: 5
    self_reported_ethnicity_ontology_term_id: 10
    sex_ontology_term_id: 2
    organism_ontology_term_id: 8
```

**Sources:** [config/compress_class_medium.yaml:1-17]()

## Complete Configuration Template

Here is a minimal working configuration template showing all major sections:

```yaml
# Top-level settings
project: my_scprint_experiment
seed_everything: 42
set_float32_matmul_precision: True
wandblog: parameters
ckpt_path: null

# PyTorch Lightning trainer
trainer:
  precision: 16-mixed
  strategy: ddp_find_unused_parameters_true
  gradient_clip_val: 40
  log_every_n_steps: 100
  limit_train_batches: 20000
  limit_val_batches: 20000
  max_epochs: 100
  logger:
    - class_path: lightning.pytorch.loggers.WandbLogger
      init_args:
        project: ${project}
        save_dir: ./logs/
        offline: False
  callbacks:
    - class_path: lightning.pytorch.callbacks.ModelCheckpoint
      init_args:
        monitor: val_loss
        save_top_k: 5
        save_last: True

# Training configuration
scprint_training:
  run_full_forward: True
  test_every: 10
  do_generate: True
  zinb_and_mse: True
  var_context_length: True
  class_scale: 6
  cce_scale: 0.2
  ecs_scale: 0.2
  class_embd_diss_scale: 0.3
  vae_kl_scale: 0.0002
  noise: [0.8, 1.0]
  mask_ratio: []

# Early stopping
scprint_early_stopping:
  patience: 6

# Model architecture
model:
  d_model: 256
  nlayers: 8
  nhead: 4
  num_heads_kv: 4
  dropout: 0.02
  attention: normal
  residual_in_fp32: True
  checkpointing: True
  cell_specific_blocks: True
  d_model_cell: 256
  nlayers_cell: 6
  nhead_cell: 4
  expr_encoder_layers: 1
  expr_emb_style: metacell
  normalization: log
  precpt_gene_emb: ./data/main/gene_embs/
  gene_pos_file: ./data/main/gene_locs/all_locs.parquet
  freeze_embeddings: True
  finetune_gene_emb: True
  zinb: True
  layers_cls: [256]
  pred_embedding:
    - cell_type_ontology_term_id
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

# Data pipeline
data:
  collection_name: scPRINT-V2 (all+tahoe+scbase) filtered
  how: random expr
  max_len: 3200
  batch_size: 30
  num_workers: 16
  pin_memory: True
  prefetch_factor: 3
  metacell_mode: 0
  get_knn_cells: True
  do_gene_pos: True
  gene_position_tolerance: 100
  weight_scaler: 500
  n_samples_per_epoch: 1300000
  validation_split: 0.05
  test_split: 0.02
  curiculum: 15
  replacement: True
  hierarchical_clss:
    - cell_type_ontology_term_id
    - tissue_ontology_term_id
    - disease_ontology_term_id
    - age_group
    - assay_ontology_term_id
    - self_reported_ethnicity_ontology_term_id
  clss_to_weight:
    - clust_cell_type
    - tissue_ontology_term_id
    - disease_ontology_term_id
    - assay_ontology_term_id
    - self_reported_ethnicity_ontology_term_id
    - sex_ontology_term_id
    - organism_ontology_term_id
    - cell_culture
    - nnz
  clss_to_predict:
    - cell_type_ontology_term_id
    - tissue_ontology_term_id
    - disease_ontology_term_id
    - age_group
    - assay_ontology_term_id
    - self_reported_ethnicity_ontology_term_id
    - sex_ontology_term_id
    - organism_ontology_term_id
    - cell_culture
```

**Sources:** [config/base_v2.yml:1-129]()

## Summary of Key Configuration Patterns

### For Pretraining

```yaml
scprint_training:
  run_full_forward: True
  zinb_and_mse: True
  var_context_length: True
  noise: [0.8, 1.0]  # Multi-noise denoising
  do_generate: True   # Enable generative decoder
data:
  collection_name: scPRINT-V2 (all+tahoe+scbase) filtered
  max_len: 3200       # Full context
  get_knn_cells: True # For contrastive learning
  weight_scaler: 500  # Balanced sampling
```

### For Ablation Studies

```yaml
trainer:
  limit_train_batches: 20000  # Faster iterations
  max_epochs: 21
scprint_training:
  test_every: 5       # Frequent evaluation
  noise: []           # Vary per experiment
  mask_ratio: [0.3]   # Masked prediction
data:
  weight_scaler: 200  # Less aggressive balancing
  batch_size: 64      # Larger batches if memory allows
```

### For Fine-tuning

```yaml
ckpt_path: /path/to/pretrained_checkpoint.ckpt
scprint_training:
  run_full_forward: False  # Task-specific forward
  test_every: 1            # Validate often
model:
  freeze_embeddings: True  # Keep gene embeddings frozen
  checkpointing: False     # No need to save memory
trainer:
  gradient_clip_val: 2     # Lower for fine-tuning stability
  max_epochs: 50           # Fewer epochs needed
```

**Sources:** [config/base_v2.yml:1-129](), [config/ablation_study.yml:1-112](), [config/all_possible_ablations.yaml:1-283]()

---