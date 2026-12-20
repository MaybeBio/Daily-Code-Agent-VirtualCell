# Configuration System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/ablation_study.yml](config/ablation_study.yml)
- [config/all_possible_ablations.yaml](config/all_possible_ablations.yaml)
- [config/base_v2.yml](config/base_v2.yml)
- [config/compress_class_medium.yaml](config/compress_class_medium.yaml)
- [slurm/submit.sh](slurm/submit.sh)

</details>



The Configuration System provides a hierarchical, YAML-based approach to managing all parameters for training, fine-tuning, and inference in scPRINT-2. It uses a composable structure that supports model variants (90M to 1.6B parameters), systematic ablation studies (280+ experiments), and flexible parameter overrides through command-line arguments or configuration file composition.

For information about using configurations during training, see [Training](#6). For deployment-specific configurations, see [SLURM Integration](#7.2) and [Command-Line Interface](#7.1).

## Configuration File Structure

scPRINT-2 configurations are organized as hierarchical YAML files with five primary top-level sections:

```
project                    # Project name and global settings
trainer                    # PyTorch Lightning Trainer parameters
scprint_training          # scPRINT-specific training options
model                     # Model architecture parameters
data                      # Data loading and preprocessing
```

**Top-Level Configuration Sections**

```mermaid
graph TB
    ConfigFile["Configuration File<br/>(base_v2.yml, ablation_study.yml)"]
    
    ConfigFile --> Project["project<br/>seed_everything<br/>wandblog"]
    ConfigFile --> Trainer["trainer<br/>precision, strategy<br/>callbacks, logger"]
    ConfigFile --> ScprintTraining["scprint_training<br/>loss scales, noise<br/>mask_ratio, test_every"]
    ConfigFile --> Model["model<br/>architecture params<br/>embeddings, attention"]
    ConfigFile --> Data["data<br/>collection_name<br/>batch_size, workers"]
    
    Trainer --> TrainerCallbacks["callbacks<br/>ModelCheckpoint<br/>EarlyStopping"]
    Trainer --> TrainerLogger["logger<br/>WandbLogger"]
    
    Model --> ModelArch["Architecture<br/>nlayers, d_model<br/>nhead, dropout"]
    Model --> ModelEmb["Embeddings<br/>precpt_gene_emb<br/>gene_pos_file"]
    
    Data --> DataSampling["Sampling<br/>weight_scaler<br/>replacement"]
    Data --> DataClasses["Classification<br/>clss_to_predict<br/>hierarchical_clss"]
```

Sources: [config/ablation_study.yml:1-112](), [config/base_v2.yml:1-129]()

## Project and Global Settings

The project section defines experiment-wide settings that affect reproducibility and logging:

| Parameter | Type | Purpose | Example |
|-----------|------|---------|---------|
| `project` | str | WandB project name | `scprint_v2`, `scprint_ablation` |
| `seed_everything` | int | Global random seed | `42`, `50` |
| `set_float32_matmul_precision` | bool | Enable TF32 for A100/H100 | `True` |
| `wandblog` | str | WandB logging mode | `parameters`, `all` |
| `ckpt_path` | str/null | Resume from checkpoint | `null` or path |

**Configuration Example:**

[config/base_v2.yml:1-4]() defines base project settings:
```yaml
project: scprint_v2
seed_everything: 42
set_float32_matmul_precision: True
wandblog: parameters
```

[config/ablation_study.yml:1-5]() uses different settings for ablation studies:
```yaml
project: scprint_ablation
seed_everything: 50
set_float32_matmul_precision: True
wandblog: all
ckpt_path: null
```

Sources: [config/base_v2.yml:1-4](), [config/ablation_study.yml:1-5]()

## Trainer Configuration

The `trainer` section maps directly to PyTorch Lightning's `Trainer` class and controls distributed training, precision, callbacks, and logging.

### Core Trainer Parameters

| Parameter | Purpose | Ablation Study | Base V2 |
|-----------|---------|----------------|---------|
| `precision` | Mixed precision training | `16-mixed` | `16-mixed` |
| `strategy` | Distributed strategy | `ddp_find_unused_parameters_true` | `ddp_find_unused_parameters_true` |
| `gradient_clip_val` | Gradient clipping threshold | `40` | `40` |
| `gradient_clip_algorithm` | Clipping method | `norm` | `norm` |
| `accumulate_grad_batches` | Gradient accumulation steps | `1` | `1` |
| `log_every_n_steps` | Logging frequency | `100` | `100` |

### Training Limits

[config/ablation_study.yml:10-16]() specifies training batch limits and epochs:
```yaml
limit_train_batches: 20000
limit_val_batches: 10000
limit_test_batches: 1
reload_dataloaders_every_n_epochs: 20
max_epochs: 21
```

These parameters control data sampling strategy where the dataloader is reloaded every 20 epochs to sample different cell groups, with 20,000 training batches per epoch.

### Callbacks Configuration

Callbacks are specified using PyTorch Lightning's `class_path` and `init_args` structure:

```yaml
callbacks:
  - class_path: lightning.pytorch.callbacks.ModelCheckpoint
    init_args:
      monitor: val_loss
      save_top_k: 15
      save_last: True
```

[config/base_v2.yml:23-30]() configures checkpointing with top-5 models saved.

### Logger Configuration

[config/ablation_study.yml:17-22]() configures Weights & Biases logger:
```yaml
logger:
  - class_path: lightning.pytorch.loggers.WandbLogger
    init_args:
      project: ${project}
      offline: False
      save_dir: /pasteur/zeus/projets/p02/ml4ig_hot/Users/jkalfon/
```

The `${project}` syntax references the top-level `project` parameter.

Sources: [config/ablation_study.yml:6-31](), [config/base_v2.yml:5-30]()

## scPRINT Training Configuration

The `scprint_training` section contains scPRINT-specific training options that control loss functions, augmentation strategies, and evaluation frequency.

**scPRINT Training Parameters**

```mermaid
graph TB
    ScprintTraining["scprint_training"]
    
    ScprintTraining --> LossScales["Loss Scales"]
    ScprintTraining --> Augmentation["Augmentation"]
    ScprintTraining --> Objectives["Training Objectives"]
    ScprintTraining --> Evaluation["Evaluation"]
    
    LossScales --> ClassScale["class_scale: 6"]
    LossScales --> CceScale["cce_scale: 0.2"]
    LossScales --> EcsScale["ecs_scale: 0.2"]
    LossScales --> ClassEmbdDiss["class_embd_diss_scale: 0.3"]
    LossScales --> VaeKl["vae_kl_scale: 0.0002"]
    
    Augmentation --> Noise["noise: [0.8, 1.0]"]
    Augmentation --> MaskRatio["mask_ratio: []"]
    
    Objectives --> RunFullForward["run_full_forward: True"]
    Objectives --> DoGenerate["do_generate: True"]
    Objectives --> ZinbAndMse["zinb_and_mse: True"]
    
    Evaluation --> TestEvery["test_every: 10"]
    Evaluation --> VarContextLength["var_context_length: True"]
```

### Loss Weight Configuration

[config/base_v2.yml:31-43]() defines loss scaling parameters:

```yaml
scprint_training:
  run_full_forward: True
  noise: [0.8, 1.0]
  mask_ratio: []
  do_generate: True
  test_every: 10
  zinb_and_mse: True
  var_context_length: True
  cce_scale: 0.2
  class_embd_diss_scale: 0.3
  class_scale: 6
  ecs_scale: 0.2
  vae_kl_scale: 0.0002
```

| Parameter | Purpose | Default |
|-----------|---------|---------|
| `class_scale` | Classification loss weight | `6` |
| `cce_scale` | Contrastive cell embedding loss | `0.2` |
| `ecs_scale` | ECS contrastive loss | `0.2` |
| `class_embd_diss_scale` | Class embedding dissimilarity | `0.3` |
| `vae_kl_scale` | VAE KL divergence weight | `0.0002` |

### Augmentation Parameters

- `noise`: List of noise levels for expression dropout (e.g., `[0.8, 1.0]` means 80-100% of values retained)
- `mask_ratio`: Masking strategy for generation tasks (e.g., `["TF"]` masks transcription factors)

### Training Objectives

- `run_full_forward`: Whether to run full forward pass with all losses
- `do_generate`: Enable generative modeling objective
- `zinb_and_mse`: Use both ZINB and MSE losses for expression prediction
- `var_context_length`: Variable context length during training

Sources: [config/base_v2.yml:31-43](), [config/ablation_study.yml:32-41]()

## Model Configuration

The `model` section defines the transformer architecture, embedding configuration, and model-specific parameters.

### Architecture Parameters

[config/base_v2.yml:46-71]() specifies the medium model architecture:

```yaml
model:
  dropout: 0.02
  nhead: 4
  nlayers: 8
  d_model: 256
  num_heads_kv: 4
  attention: normal
  residual_in_fp32: True
  checkpointing: True
```

| Parameter | Purpose | Small | Medium | Large |
|-----------|---------|-------|--------|-------|
| `nlayers` | Transformer layers | 4 | 8 | 16 |
| `d_model` | Model dimension | 128 | 256 | 512 |
| `nhead` | Attention heads | 4 | 4 | 8 |
| `dropout` | Dropout rate | 0.1 | 0.02 | 0.02 |
| `num_heads_kv` | Key-value heads (GQA) | 2 | 4 | 8 |

### Expression Encoder Configuration

```yaml
expr_encoder_layers: 1
expr_emb_style: metacell
```

- `expr_encoder_layers`: Number of encoder layers for expression values
- `expr_emb_style`: Expression encoding style (`continuous`, `binned`, `metacell`)

### Gene Embedding Configuration

[config/ablation_study.yml:57-58]() specifies gene embedding sources:

```yaml
precpt_gene_emb: ./data/main/gene_embs/
gene_pos_file: ./data/main/biomart_pos.parquet
```

These point to ESM2/ESM3 protein embeddings and gene location files respectively.

### Cell-Specific Architecture

[config/base_v2.yml:59-64]() enables cell-specific transformer blocks:

```yaml
cell_specific_blocks: True
d_model_cell: 256
nhead_cell: 4
nlayers_cell: 6
num_heads_kv_cell: 4
```

When `cell_specific_blocks: True`, the model includes dedicated layers for cell-level representations with their own architecture parameters.

### Classification Configuration

[config/base_v2.yml:72-84]() defines classification head configuration:

```yaml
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
```

- `pred_embedding`: List of ontology terms to generate embeddings for
- `compress_class_dim`: Dimensionality of each classification head's compressed representation
- `layers_cls`: MLP layers for classification heads (e.g., `[256]`)

### Model Optimization Settings

```yaml
freeze_embeddings: True
finetune_gene_emb: True
normalization: log
checkpointing: True
residual_in_fp32: True
fused_dropout_add_ln: False
fused_mlp: False
```

Sources: [config/base_v2.yml:46-84](), [config/ablation_study.yml:42-72](), [config/compress_class_medium.yaml:3-16]()

## Data Configuration

The `data` section controls data loading, preprocessing, sampling, and ontology-based classification.

**Data Pipeline Configuration**

```mermaid
graph LR
    DataConfig["data section"]
    
    DataConfig --> Collection["collection_name<br/>scPRINT-V2 variants"]
    DataConfig --> Sampling["Sampling Strategy<br/>weight_scaler<br/>replacement"]
    DataConfig --> Batching["Batching<br/>batch_size<br/>num_workers<br/>max_len"]
    DataConfig --> Classes["Classification<br/>clss_to_predict<br/>clss_to_weight<br/>hierarchical_clss"]
    DataConfig --> Neighbors["KNN & Metacells<br/>get_knn_cells<br/>metacell_mode"]
    
    Collection --> CollectionNames["'scPRINT-V2 (good quality) filtered'<br/>'scPRINT-V2 (all+tahoe+scbase) filtered'<br/>'scPRINT-V2 (100 random humans)'"]
    
    Sampling --> WeightScaler["weight_scaler: 200-3000"]
    Sampling --> Replacement["replacement: True/False"]
    
    Batching --> BatchSize["batch_size: 30-64"]
    Batching --> Workers["num_workers: 10-16"]
    Batching --> MaxLen["max_len: 2200-3200"]
    
    Classes --> Predict["9 ontology classes"]
    Classes --> Weight["Weight by cell groups"]
    Classes --> Hierarchical["Hierarchical loss"]
```

### Data Collection and Loading

[config/base_v2.yml:85-100]() specifies data collection and batching:

```yaml
data:
  collection_name: scPRINT-V2 (all+tahoe+scbase) filtered
  how: random expr
  max_len: 3200
  pin_memory: True
  prefetch_factor: 3
  metacell_mode: 0
  get_knn_cells: True
  weight_scaler: 500
  n_samples_per_epoch: 1300000
  validation_split: 0.05
  test_split: 0.02
  batch_size: 30
  curiculum: 15
  num_workers: 16
```

| Parameter | Purpose | Values |
|-----------|---------|--------|
| `collection_name` | lamindb collection to load | See collection variants below |
| `how` | Gene selection strategy | `random expr`, `most expr` |
| `max_len` | Maximum genes per cell | `2200`, `3200` |
| `batch_size` | Batch size per GPU | `30`, `64` |
| `num_workers` | DataLoader workers | `10`, `16` |
| `n_samples_per_epoch` | Cells per epoch | `1,300,000`, `1,400,000` |

### Collection Variants

Different data collections are used for different training modes:

- `scPRINT-V2 (good quality) filtered`: High-quality cells only
- `scPRINT-V2 (all+tahoe+scbase) filtered`: Full dataset with additional sources
- `scPRINT-V2 (100 random humans)`: Human-only subset for testing

[config/all_possible_ablations.yaml:91-102]() shows collection override example.

### Sampling and Weighting

[config/base_v2.yml:94]() configures weighted sampling:

```yaml
weight_scaler: 500
```

The `weight_scaler` parameter controls how strongly to weight underrepresented cell groups (range: 20-3000 in ablations).

[config/base_v2.yml:108-118]() defines which classes to use for weighting:

```yaml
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
```

This ensures balanced sampling across cell types, tissues, diseases, etc.

### Classification Targets

[config/base_v2.yml:101-107]() defines hierarchical classification:

```yaml
hierarchical_clss:
  - cell_type_ontology_term_id
  - tissue_ontology_term_id
  - disease_ontology_term_id
  - age_group
  - assay_ontology_term_id
  - self_reported_ethnicity_ontology_term_id
```

[config/base_v2.yml:119-128]() specifies all 9 prediction targets:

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

### Metacell and KNN Configuration

```yaml
metacell_mode: 0.2
get_knn_cells: True
```

- `metacell_mode`: Probability of creating metacells (0 = disabled, 0.2 = 20% chance)
- `get_knn_cells`: Whether to compute K-nearest neighbors for contrastive learning

Sources: [config/base_v2.yml:85-129](), [config/ablation_study.yml:73-112]()

## Configuration Hierarchy and Composition

scPRINT-2 uses a hierarchical configuration system where base configurations are extended by model-specific and task-specific overrides.

**Configuration Inheritance Structure**

```mermaid
graph TB
    BaseConfig["Base Configuration<br/>base_v2.yml"]
    
    BaseConfig --> ModelVariants["Model Variants"]
    BaseConfig --> TaskConfigs["Task Configurations"]
    
    ModelVariants --> Small["pretrain_small.yml<br/>90M parameters"]
    ModelVariants --> Medium["pretrain_medium.yml<br/>300M parameters"]
    ModelVariants --> Large["pretrain_large.yml<br/>1B parameters"]
    ModelVariants --> VLarge["pretrain_vlarge.yml<br/>1.6B parameters"]
    
    TaskConfigs --> AblationStudy["ablation_study.yml<br/>280+ experiments"]
    TaskConfigs --> CompressClass["compress_class_medium.yaml<br/>Classification tuning"]
    
    AblationStudy --> Ablation1["Ablation 1: weight_scaler=3000"]
    AblationStudy --> Ablation2["Ablation 2: limit_train_batches=10000"]
    AblationStudy --> AblationN["Ablation N: cell_specific_blocks=True"]
    
    CompressClass --> MediumModel["Applied to medium model"]
```

### Base Configuration

[config/base_v2.yml:1-129]() provides the foundation configuration with:
- Standard training setup (DDP strategy, 16-mixed precision)
- Medium model architecture (8 layers, 256 dim)
- Full data collection with balanced sampling
- All 9 classification tasks enabled
- Multiple loss functions active

### Model Variant Overrides

Model variants override architecture parameters while inheriting other settings:

```yaml
# pretrain_small.yml (conceptual)
model:
  nlayers: 4
  d_model: 128
  nhead: 4
  nlayers_cell: 4
```

```yaml
# pretrain_vlarge.yml (conceptual)
model:
  nlayers: 24
  d_model: 1024
  nhead: 16
  nlayers_cell: 12
trainer:
  strategy: fsdp  # FSDP for large models
```

### Task-Specific Overrides

[config/compress_class_medium.yaml:1-16]() shows a classification-focused override:

```yaml
scprint_training:
  var_context_length: False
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

This reduces the classification embedding dimensions compared to base_v2.yml.

Sources: [config/base_v2.yml:1-129](), [config/compress_class_medium.yaml:1-16]()

## Parameter Override System

Parameters can be overridden via command-line using dot notation to access nested configuration values.

**Parameter Override Flow**

```mermaid
graph LR
    BaseConfig["Base Config File<br/>base_v2.yml"]
    
    BaseConfig --> CLI["Command Line<br/>scprint2 --config base_v2.yml"]
    
    CLI --> Override1["--model.dropout 0.1"]
    CLI --> Override2["--data.batch_size 64"]
    CLI --> Override3["--trainer.max_epochs 50"]
    
    Override1 --> Merge["Configuration Merge"]
    Override2 --> Merge
    Override3 --> Merge
    BaseConfig --> Merge
    
    Merge --> FinalConfig["Final Configuration"]
    FinalConfig --> Training["Training Execution"]
```

### Command-Line Override Syntax

[slurm/submit.sh:19]() shows how parameters are passed:

```bash
eval "srun scprint2 $1" --trainer.default_root_dir ./$SLURM_JOB_ID
```

The `$1` variable contains the configuration path and overrides.

### Ablation Study Examples

[config/all_possible_ablations.yaml:12-21]() demonstrates weight scaler override:

```
--data.weight_scaler 3000
```

[config/all_possible_ablations.yaml:24-38]() shows multiple parameter override:

```
--trainer.limit_train_batches 10000 
--trainer.reload_dataloaders_every_n_epochs 5 
--trainer.max_epochs 40
```

[config/all_possible_ablations.yaml:55-63]() overrides list parameters:

```
--data.clss_to_weight '["clust_cell_type"]'
```

### Complex Override Examples

[config/all_possible_ablations.yaml:151-173]() shows training objective overrides:

```
--scprint_training.noise [0.6] 
--scprint_training.do_denoise True 
--scprint_training.mask_ratio []
```

[config/all_possible_ablations.yaml:237-246]() demonstrates model architecture override:

```
--model.attn_bias full
--model.dropout 0
--model.cell_specific_blocks True
```

Sources: [config/all_possible_ablations.yaml:1-283](), [slurm/submit.sh:19]()

## Ablation Study System

The ablation study framework enables systematic testing of 280+ parameter configurations to understand component contributions.

**Ablation Study Categories**

```mermaid
graph TB
    AblationStudy["Ablation Study System<br/>280+ experiments"]
    
    AblationStudy --> DataAblations["Data Ablations"]
    AblationStudy --> TrainingAblations["Training Ablations"]
    AblationStudy --> ModelAblations["Model Ablations"]
    AblationStudy --> LossAblations["Loss Ablations"]
    
    DataAblations --> DA1["Weight scaler: 20-3000"]
    DataAblations --> DA2["Collection: good/all/humans"]
    DataAblations --> DA3["Replacement sampling"]
    DataAblations --> DA4["Context length: 2200-3200"]
    DataAblations --> DA5["Metacell mode: 0-0.2"]
    DataAblations --> DA6["Gene positions: on/off"]
    
    TrainingAblations --> TA1["Batch limits: 5k-20k"]
    TrainingAblations --> TA2["Reload frequency: 3-20 epochs"]
    TrainingAblations --> TA3["Variable context length"]
    TrainingAblations --> TA4["Noise levels: 0.6-1.0"]
    TrainingAblations --> TA5["Mask ratios: TF/none"]
    
    ModelAblations --> MA1["Dropout: 0-0.1"]
    ModelAblations --> MA2["Cell-specific blocks"]
    ModelAblations --> MA3["Freeze embeddings"]
    ModelAblations --> MA4["Normalization: log/sum"]
    ModelAblations --> MA5["Attention bias: full/none"]
    
    LossAblations --> LA1["ZINB vs MSE vs both"]
    LossAblations --> LA2["Class embedding dissimilarity"]
    LossAblations --> LA3["ECS scale"]
    LossAblations --> LA4["Generate vs MVC"]
    LossAblations --> LA5["CCE scale"]
```

### Ablation Categories

#### Data Ablations (8-12)

[config/all_possible_ablations.yaml:11-114]() defines data-related ablations:

1. **Weight Scaler**: Testing 20, 200, 500, 3000
2. **Sampling Strategy**: With/without replacement
3. **Cell Group Weighting**: Different combinations of ontology classes
4. **Data Collections**: good quality, full, humans-only
5. **Batch Limits**: 5k, 10k, 20k batches per reload

#### Training Ablations (13-26)

[config/all_possible_ablations.yaml:138-235]() covers training strategies:

1. **Untrained Model**: Baseline performance without training
2. **Noise Levels**: [0.6] for denoising
3. **Masking**: Mask TF genes for generation
4. **Full Forward**: Enable all losses simultaneously
5. **Context Length**: Fixed vs variable (2200-3200)
6. **Gene Position Tolerance**: 1000bp windows
7. **Disable Gene Positions**: Test without positional info
8. **Metacells**: 0.2 probability of metacell aggregation

#### Model Ablations (27-33)

[config/all_possible_ablations.yaml:237-280]() tests architecture variations:

1. **Attention Bias**: Full vs faded vs none
2. **Dropout**: 0 vs 0.02 vs 0.1
3. **Cell-Specific Blocks**: Dedicated cell layers
4. **Freeze Embeddings**: Fixed vs trainable gene embeddings
5. **Normalization**: Log vs sum normalization
6. **Depth at Input**: Include library size as input feature

#### Loss Ablations (14-25)

[config/all_possible_ablations.yaml:151-209]() examines loss functions:

1. **Denoising**: With noise [0.6], do_denoise=True
2. **Generation**: Mask ratio ['TF']
3. **Class Embedding Dissimilarity**: Scale 0 vs 0.1 vs 0.3
4. **Generate Toggle**: do_generate True/False
5. **ECS Contrastive**: do_ecs True
6. **ZINB vs MSE**: zinb_and_mse True, model.zinb False
7. **MVC**: do_mvc True as alternative to generate

### Ablation Execution Pattern

[config/all_possible_ablations.yaml:3-9]() shows the base configuration for all ablations:

```
--config config/ablation_study.yml
```

Each ablation then adds specific overrides. For example:

[config/all_possible_ablations.yaml:157-164]() shows a complete ablation command:

```bash
sbatch --ntasks-per-node=1 --gres=gpu:1 --time=100:00:00 \
  --account=xeg@h100 --nodes=1 --constraint=h100 \
  --hint=nomultithread --signal=SIGUSR1@180 -q qos_gpu_h100-t4 \
  --cpus-per-task=24 slurm/submit.sh \
  "--config config/ablation_study.yml --scprint_training.noise [0.6] \
   --scprint_training.do_denoise True --scprint_training.mask_ratio []"
```

### Ablation Tracking

[config/all_possible_ablations.yaml:4-10]() includes SLURM job IDs and WandB run IDs:

```
1892372      # SLURM job ID
kxtm7jtn     # WandB run ID
9zdkhlej     # Another run
4ezrufy9     # Another run
2005482      # Another job
lgd8fxlr     # Run ID
```

This enables tracking and comparison of all 280+ ablation experiments.

Sources: [config/all_possible_ablations.yaml:1-283](), [config/ablation_study.yml:1-112]()

## Integration with Training Infrastructure

The configuration system integrates with PyTorch Lightning and SLURM for distributed training.

**Configuration to Execution Flow**

```mermaid
graph TB
    ConfigFiles["Config Files<br/>base_v2.yml<br/>ablation_study.yml"]
    
    ConfigFiles --> CLI["scprint2 CLI<br/>fit/predict/denoise"]
    
    CLI --> Hydra["Hydra Composition<br/>Merge configs + overrides"]
    
    Hydra --> Components["Configuration Components"]
    
    Components --> TrainerCfg["trainer section<br/>→ pl.Trainer"]
    Components --> ModelCfg["model section<br/>→ scPRINT2 model"]
    Components --> DataCfg["data section<br/>→ scDataLoader"]
    Components --> ScprintCfg["scprint_training<br/>→ Loss weights"]
    
    TrainerCfg --> PLTrainer["PyTorch Lightning Trainer"]
    ModelCfg --> PLTrainer
    DataCfg --> PLTrainer
    ScprintCfg --> PLTrainer
    
    PLTrainer --> Execution["Training Execution"]
    
    Execution --> WandB["WandB Logger<br/>Track metrics"]
    Execution --> Checkpoint["ModelCheckpoint<br/>Save best models"]
    Execution --> EarlyStopping["EarlyStopping<br/>patience: 6"]
```

### SLURM Integration

[slurm/submit.sh:1-33]() shows how configurations are passed through SLURM:

```bash
#!/bin/bash
#SBATCH --hint=nomultithread
#SBATCH --signal=SIGUSR1@180
#SBATCH --requeue

module load cuda/12.2
export TRITON_CACHE_DIR=$TMPDIR/triton_cache
mkdir -p $TRITON_CACHE_DIR
eval "srun scprint2 $1" --trainer.default_root_dir ./$SLURM_JOB_ID
```

The script:
1. Loads CUDA module
2. Sets up Triton cache directory
3. Executes `scprint2` with config path and overrides from `$1`
4. Adds trainer root directory based on SLURM job ID

### PyTorch Lightning Trainer Mapping

[config/base_v2.yml:5-30]() configuration maps to `pytorch_lightning.Trainer` initialization:

```yaml
trainer:
  precision: 16-mixed               # Trainer(precision="16-mixed")
  strategy: ddp_find_unused_parameters_true  # Trainer(strategy="ddp_find_unused_parameters_true")
  gradient_clip_val: 40             # Trainer(gradient_clip_val=40)
  logger:
    - class_path: lightning.pytorch.loggers.WandbLogger
      init_args:
        project: ${project}
```

The `class_path` format allows direct instantiation of PyTorch Lightning components.

### Checkpoint and Callback Configuration

[config/ablation_study.yml:23-31]() defines checkpoint strategy:

```yaml
callbacks:
  - class_path: lightning.pytorch.callbacks.ModelCheckpoint
    init_args:
      monitor: val_loss
      save_top_k: 15
      save_last: True
```

This creates a `ModelCheckpoint` callback that saves the top 15 models by validation loss plus the last checkpoint.

### Distributed Strategy Selection

Small/medium models use DDP:
```yaml
trainer:
  strategy: ddp_find_unused_parameters_true
```

Large models (1B+ parameters) would override with FSDP:
```yaml
trainer:
  strategy: fsdp
```

Sources: [slurm/submit.sh:1-33](), [config/base_v2.yml:5-30](), [config/ablation_study.yml:6-31]()

## Configuration Reference Tables

### Complete Parameter Reference

| Section | Parameter | Type | Purpose | Default |
|---------|-----------|------|---------|---------|
| **project** | `project` | str | WandB project name | `scprint_v2` |
| | `seed_everything` | int | Random seed | `42` |
| | `wandblog` | str | Logging mode | `parameters` |
| **trainer** | `precision` | str | Training precision | `16-mixed` |
| | `strategy` | str | Distributed strategy | `ddp_find_unused_parameters_true` |
| | `gradient_clip_val` | float | Gradient clipping | `40` |
| | `max_epochs` | int | Training epochs | `21` |
| | `accumulate_grad_batches` | int | Gradient accumulation | `1` |
| **scprint_training** | `class_scale` | float | Classification loss weight | `6` |
| | `cce_scale` | float | Contrastive loss weight | `0.2` |
| | `ecs_scale` | float | ECS loss weight | `0.2` |
| | `noise` | list | Noise augmentation levels | `[0.8, 1.0]` |
| | `test_every` | int | Test frequency (epochs) | `10` |
| **model** | `nlayers` | int | Transformer layers | `8` |
| | `d_model` | int | Model dimension | `256` |
| | `nhead` | int | Attention heads | `4` |
| | `dropout` | float | Dropout rate | `0.02` |
| | `expr_emb_style` | str | Expression encoding | `metacell` |
| **data** | `collection_name` | str | Data collection | `scPRINT-V2 (all+tahoe+scbase) filtered` |
| | `batch_size` | int | Batch size | `30` |
| | `max_len` | int | Max genes per cell | `3200` |
| | `num_workers` | int | DataLoader workers | `16` |
| | `weight_scaler` | int | Sampling weight scale | `500` |

Sources: [config/base_v2.yml:1-129](), [config/ablation_study.yml:1-112]()

---