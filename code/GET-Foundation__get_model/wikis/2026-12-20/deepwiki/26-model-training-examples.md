# Model Training Examples

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [get_model/config/finetune_tutorial.yaml](get_model/config/finetune_tutorial.yaml)
- [get_model/dataset/utils.py](get_model/dataset/utils.py)
- [tutorials/finetune_pbmc.ipynb](tutorials/finetune_pbmc.ipynb)
- [tutorials/finetune_pbmc_batac_eval.ipynb](tutorials/finetune_pbmc_batac_eval.ipynb)
- [tutorials/finetune_pbmc_lo.ipynb](tutorials/finetune_pbmc_lo.ipynb)
- [tutorials/infer_astrocyte.ipynb](tutorials/infer_astrocyte.ipynb)
- [tutorials/predict_atac.ipynb](tutorials/predict_atac.ipynb)
- [tutorials/prepare_pbmc.ipynb](tutorials/prepare_pbmc.ipynb)
- [tutorials/pretrain_pbmc.ipynb](tutorials/pretrain_pbmc.ipynb)

</details>



This page provides comprehensive examples of training GET (General Expression Transformer) models for various genomic tasks. It covers the complete training pipeline from data preparation through model evaluation, demonstrating practical usage of the GET framework with real datasets.

For information about model architecture details, see [Model System](#4). For configuration management fundamentals, see [Configuration System](#6). For basic usage and setup, see [Getting Started](#7.1).

## Training Configuration Overview

The GET framework uses Hydra-based configuration management to orchestrate training workflows. All training examples build upon base configuration templates that can be customized for specific tasks.

### Core Training Configuration Structure

```mermaid
flowchart TD
    baseconfig["base_region_zarr_config"] --> model["model/GETRegionFinetune"]
    baseconfig --> finetune["finetune/v1_finetune"]
    baseconfig --> machine["machine/pc"]
    
    model --> dataset["Dataset Config"]
    finetune --> training["Training Config"]
    machine --> optimizer["Optimizer Config"]
    
    dataset --> zarr_path["zarr_path"]
    dataset --> celltypes["celltypes"]
    dataset --> leave_out["leave_out_celltypes"]
    
    training --> epochs["epochs"]
    training --> warmup["warmup_epochs"]
    training --> lr["learning_rate"]
    
    optimizer --> adamw["AdamW"]
    optimizer --> weight_decay["weight_decay"]
```

**Training Configuration Components**
- `load_config()` - Loads base configuration templates
- `export_config()` - Exports configurations to YAML files  
- `load_config_from_yaml()` - Loads configurations from YAML files
- `run_zarr()` - Main training execution function

Sources: [get_model/config/finetune_tutorial.yaml:1-62](), [tutorials/finetune_pbmc.ipynb:117-131]()

## Finetuning Workflows

Finetuning adapts pretrained GET models to specific cell types and tasks. The framework supports multiple finetuning strategies including standard finetuning and LoRA (Low-Rank Adaptation).

### PBMC Multiome Finetuning Example

The primary finetuning example uses PBMC 10k multiome data to predict gene expression from chromatin accessibility and motif information.

```mermaid
flowchart LR
    config["load_config('finetune_tutorial_pbmc')"] --> setup["Configuration Setup"]
    setup --> data["Dataset Configuration"]
    setup --> model["Model Configuration"]
    setup --> train["Training Configuration"]
    
    data --> zarr["pbmc10k_multiome.zarr"]
    data --> celltypes["16 Cell Types"]
    data --> leaveout["leave_out_celltypes"]
    
    model --> checkpoint["checkpoint-best.pth"]
    model --> lora["LoRA Adaptation"]
    model --> binary_atac["quantitative_atac: false"]
    
    train --> run_zarr["run_zarr(cfg)"]
    run_zarr --> trainer["PyTorch Lightning Trainer"]
    trainer --> best_model["best_model_path"]
```

**Key Configuration Parameters:**
- `cfg.dataset.zarr_path` - Path to preprocessed zarr dataset
- `cfg.dataset.celltypes` - Comma-separated list of cell types for training
- `cfg.dataset.leave_out_celltypes` - Cell types held out for evaluation
- `cfg.finetune.checkpoint` - Path to pretrained checkpoint
- `cfg.dataset.quantitative_atac` - Use binary vs quantitative ATAC signal

**Cell Types Used in PBMC Example:**
```python
celltype_for_modeling = [
    'memory_b', 'cd14_mono', 'gdt', 'cd8_tem_1', 'naive_b', 'mait',
    'intermediate_b', 'cd4_naive', 'cd8_tem_2', 'cd8_naive', 
    'cd4_tem', 'cd4_tcm', 'cd16_mono', 'nk', 'cdc', 'treg'
]
```

Sources: [tutorials/finetune_pbmc.ipynb:100-131](), [tutorials/finetune_pbmc_batac_eval.ipynb:100-129]()

### Astrocyte Finetuning Example

The astrocyte example demonstrates finetuning on a single cell type with chromosome-based data splitting.

**Configuration Differences:**
- Single cell type: `'astrocyte'`
- Chromosome holdout: `leave_out_chromosomes: 'chr11'`
- Quantitative ATAC: `quantitative_atac: true`

Sources: [tutorials/infer_astrocyte.ipynb:119-135]()

## Pretraining Workflows

Pretraining uses masked language modeling on genomic sequences to learn general representations before task-specific finetuning.

### Masked Motif Pretraining

```mermaid
flowchart TD
    pretrain_model["GETRegionPretrain"] --> mask_config["mask_ratio: 0.5"]
    pretrain_model --> target["Masked Motif Prediction"]
    
    mask_config --> dataloader["Pretrain DataLoader"]
    dataloader --> masked_motifs["50% Motifs Masked"]
    dataloader --> context_motifs["50% Context Motifs"]
    
    context_motifs --> transformer["GET Transformer"]
    transformer --> prediction_head["Mask Prediction Head"]
    prediction_head --> loss["Reconstruction Loss"]
    
    loss --> optimizer["AdamW Optimizer"]
    optimizer --> warmup["Warmup Schedule"]
    warmup --> training_loop["Training Loop"]
```

**Pretraining Configuration:**
- Model: `GETRegionPretrain` instead of `GETRegionFinetune`
- Masking: `mask_ratio: 0.5` masks 50% of motif features
- Objective: Reconstruct masked motifs from context
- Checkpoint: Can initialize from existing pretrained models

**PBMC Pretraining Setup:**
```python
cfg.model = load_config('model/GETRegionPretrain').model.model
cfg.dataset.mask_ratio = 0.5
cfg.finetune.checkpoint = "./checkpoint-799.pth"
cfg.dataset.leave_out_chromosomes = None  # Use all chromosomes
```

Sources: [tutorials/pretrain_pbmc.ipynb:113-121]()

## ATAC Prediction Training

ATAC prediction training focuses specifically on predicting chromatin accessibility from motif information, useful for understanding TF-accessibility relationships.

### Motif-to-ATAC Prediction Pipeline

```mermaid
flowchart LR
    motif_scanner["MotifScanner"] --> region_embed["RegionEmbed"]
    region_embed --> transformer["GETTransformer"]
    transformer --> atac_head["ATACHead"]
    
    atac_head --> predictions["ATAC Predictions"]
    predictions --> metrics["Pearson/Spearman/R²"]
    
    subgraph "Training Comparison"
        scratch["From Scratch"] --> performance1["~0.71 Pearson"]
        pretrained["With Pretrain"] --> performance2["~0.72 Pearson"]
    end
```

**Model Configuration:**
- Model: `GETRegionFinetuneATAC` 
- Target: ATAC accessibility values
- Input: Motif information only (no expression data)
- Validation: Chromosome-based splits (`chr10,chr11`)

**Training Comparison Results:**
- Without pretraining: `atpm_pearson: 0.71309`
- With pretraining: `atpm_pearson: 0.72016`

Sources: [tutorials/predict_atac.ipynb:128-131](), [tutorials/predict_atac.ipynb:152-159]()

## Data Preparation Pipeline

Data preparation converts raw genomic data into the zarr format required for GET training.

### PBMC Data Processing Workflow

```mermaid
flowchart TD
    raw_data["Raw 10x Data"] --> cellranger["Cell Ranger ARC"]
    cellranger --> h5_file["filtered_feature_bc_matrix.h5"]
    cellranger --> fragments["atac_fragments.tsv.gz"]
    cellranger --> peaks_bed["atac_peaks.bed"]
    
    h5_file --> scanpy["scanpy.read_10x_h5()"]
    scanpy --> rna_processing["RNA Processing"]
    scanpy --> atac_processing["ATAC Processing"]
    
    rna_processing --> hvg["Highly Variable Genes"]
    atac_processing --> peak_counts["Peak Count Matrix"]
    
    hvg --> celltype_annotation["Cell Type Annotation"]
    peak_counts --> celltype_annotation
    celltype_annotation --> zarr_output["pbmc10k_multiome.zarr"]
    
    cre_peaks["cCRE_hg38.tsv.gz"] --> peak_union["Union Peak Set"]
    peaks_bed --> peak_union
    peak_union --> zarr_output
```

**Key Processing Steps:**
1. **RNA Processing**: Normalization, HVG selection, cell type clustering
2. **ATAC Processing**: Peak calling, count matrix generation, quality filtering
3. **Cell Type Annotation**: Clustering and manual annotation of cell types
4. **Peak Set Generation**: Union of cellranger peaks with cCRE annotations
5. **Zarr Conversion**: Final format for GET training

**Cell Type Distribution:**
16 major PBMC cell types identified and used for modeling, with balanced representation across cell types for robust training.

Sources: [tutorials/prepare_pbmc.ipynb:32-143](), [tutorials/prepare_pbmc.ipynb:175-185]()

## Training Evaluation and Interpretation

GET training includes comprehensive evaluation metrics and interpretation capabilities for understanding model performance and biological insights.

### Performance Metrics

```mermaid
flowchart LR
    predictions["Model Predictions"] --> pearson["Pearson Correlation"]
    predictions --> spearman["Spearman Correlation"]
    predictions --> r2["R² Score"]
    
    pearson --> performance_eval["Performance Evaluation"]
    spearman --> performance_eval
    r2 --> performance_eval
    
    performance_eval --> wandb["Weights & Biases Logging"]
    performance_eval --> checkpoints["Model Checkpoints"]
    
    checkpoints --> best_model["best.ckpt"]
    best_model --> interpretation["Model Interpretation"]
```

**Evaluation Metrics:**
- **Pearson Correlation**: Linear relationship between predicted and observed values
- **Spearman Correlation**: Rank-order correlation for non-linear relationships  
- **R² Score**: Proportion of variance explained by the model

**Typical Performance Ranges:**
- Expression Prediction: 0.90-0.95 Pearson correlation
- ATAC Prediction: 0.70-0.75 Pearson correlation
- Cross-cell-type Generalization: Variable depending on cell type similarity

### Interpretation Pipeline

```mermaid
flowchart TD
    trained_model["Trained Model"] --> predict_stage["cfg.stage = 'predict'"]
    predict_stage --> jacobian["Jacobian Matrix Computation"]
    
    jacobian --> gene_motif["Gene x Motif Interactions"]
    jacobian --> peak_motif["Peak x Motif Interactions"] 
    
    gene_motif --> gcell["GETHydraCellType"]
    peak_motif --> gcell
    
    gcell --> causal_analysis["Causal Discovery"]
    gcell --> motif_networks["Motif Interaction Networks"]
    gcell --> gene_regulation["Gene Regulation Analysis"]
    
    causal_analysis --> pcalg["R pcalg Package"]
    motif_networks --> visualization["Network Visualization"]
```

**Interpretation Components:**
- `GETHydraCellType.from_config()` - Loads interpretation results
- `get_subnet()` - Extracts motif subnetworks
- `plot_comm()` - Visualizes motif communities
- `preprocess_net()` - Prepares networks for analysis

**Output Analysis:**
- Jacobian matrices showing TF-gene relationships
- Motif interaction networks revealing regulatory logic
- Cell-type-specific regulatory differences
- Gene expression prediction explanations

Sources: [tutorials/finetune_pbmc.ipynb:279-289](), [tutorials/finetune_pbmc_batac_eval.ipynb:198-203](), [tutorials/predict_atac.ipynb:279-289]()

---