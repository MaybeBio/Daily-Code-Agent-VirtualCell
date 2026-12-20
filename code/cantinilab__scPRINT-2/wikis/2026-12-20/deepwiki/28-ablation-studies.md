# Ablation Studies

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config/ablation_study.yml](config/ablation_study.yml)
- [config/all_possible_ablations.yaml](config/all_possible_ablations.yaml)
- [config/base_v2.yml](config/base_v2.yml)
- [config/compress_class_medium.yaml](config/compress_class_medium.yaml)
- [slurm/submit.sh](slurm/submit.sh)

</details>



## Purpose and Scope

This document describes the systematic ablation study framework used to evaluate the impact of individual components, architectural choices, and training configurations on scPRINT-2 performance. The ablation studies comprise 280+ experiments that isolate and test specific design decisions including data sampling strategies, loss function components, architectural variations, and preprocessing methods. 

For information about the overall training system, see [Training](#6). For specific training strategies like pretraining and fine-tuning, see [Pretraining](#6.2) and [Fine-tuning Strategies](#6.3).

---

## Overview

The ablation study framework provides a systematic approach to understanding which components of scPRINT-2 contribute most to its performance. Each experiment starts from a shared base configuration [`config/ablation_study.yml`](config/ablation_study.yml:1-112)() and modifies specific parameters to isolate the effect of individual design choices. All experiments are tracked in [`config/all_possible_ablations.yaml`](config/all_possible_ablations.yaml:1-283)(), which documents 34 distinct ablation categories with multiple runs per category.

The ablation framework uses reduced computational requirements compared to full pretraining:
- **Training batches**: 20,000 per epoch (vs. full pretraining's longer runs)
- **Validation batches**: 10,000 per epoch
- **Total epochs**: 21 (with testing every 5 epochs)
- **Batch size**: 64 (configurable based on experiment)
- **Sample size**: 1.4M cells per epoch

Sources: [`config/ablation_study.yml:10-15`](config/ablation_study.yml:10-15)(), [`config/ablation_study.yml:82`](config/ablation_study.yml:82)()

---

## Ablation Study Architecture

```mermaid
graph TB
    BaseConfig["config/ablation_study.yml<br/>Base Configuration<br/>20k train batches<br/>10k val batches<br/>21 epochs"]
    
    AblationSpec["config/all_possible_ablations.yaml<br/>34 Ablation Categories<br/>280+ Total Experiments<br/>SLURM Job IDs<br/>WandB Run IDs"]
    
    subgraph "Experiment Categories"
        DataAbl["Data Ablations<br/>weight_scaler<br/>replacement<br/>collection_name<br/>clss_to_weight"]
        
        LossAbl["Loss Ablations<br/>class_embd_diss_scale<br/>ecs_scale<br/>cce_scale<br/>zinb_and_mse<br/>do_denoise/mvc/ecs"]
        
        ArchAbl["Architecture Ablations<br/>cell_specific_blocks<br/>freeze_embeddings<br/>dropout<br/>attn_bias<br/>depth_atinput"]
        
        PreprocessAbl["Preprocessing Ablations<br/>metacell_mode<br/>gene_position_tolerance<br/>do_gene_pos<br/>var_context_length<br/>normalization"]
        
        TrainAbl["Training Ablations<br/>noise<br/>mask_ratio<br/>do_generate<br/>run_full_forward<br/>limit_train_batches"]
    end
    
    subgraph "Execution System"
        SubmitScript["slurm/submit.sh<br/>SLURM Submission<br/>GPU Allocation<br/>Signal Handling"]
        
        Hydra["Hydra CLI<br/>Parameter Override<br/>--config + flags<br/>YAML Merging"]
        
        WandB["Weights & Biases<br/>scprint_ablation project<br/>Metric Tracking<br/>Run Comparison"]
    end
    
    subgraph "Tracking System"
        JobIDs["SLURM Job IDs<br/>1892372, 1899680<br/>1926500, etc."]
        
        RunIDs["WandB Run IDs<br/>kxtm7jtn, f2jxue8p<br/>36za6yxt, etc."]
        
        Results["Validation Metrics<br/>val_loss<br/>Denoising Spearman<br/>Classification Accuracy"]
    end
    
    BaseConfig --> AblationSpec
    AblationSpec --> DataAbl
    AblationSpec --> LossAbl
    AblationSpec --> ArchAbl
    AblationSpec --> PreprocessAbl
    AblationSpec --> TrainAbl
    
    DataAbl --> Hydra
    LossAbl --> Hydra
    ArchAbl --> Hydra
    PreprocessAbl --> Hydra
    TrainAbl --> Hydra
    
    Hydra --> SubmitScript
    SubmitScript --> WandB
    WandB --> JobIDs
    WandB --> RunIDs
    WandB --> Results
    
    style BaseConfig fill:#f9f9f9
    style AblationSpec fill:#f9f9f9
```

**Diagram: Ablation Study System Architecture** - This diagram illustrates how the base configuration is systematically varied across five major categories, executed via SLURM, and tracked using Weights & Biases with unique job and run identifiers.

Sources: [`config/ablation_study.yml`](config/ablation_study.yml:1-112)(), [`config/all_possible_ablations.yaml`](config/all_possible_ablations.yaml:1-283)(), [`slurm/submit.sh`](slurm/submit.sh:1-33)()

---

## Base Configuration

The base ablation configuration [`config/ablation_study.yml`](config/ablation_study.yml:1-112)() establishes common settings for all experiments:

### Project and Logging
- **Project name**: `scprint_ablation` ([`config/ablation_study.yml:1`](config/ablation_study.yml:1)())
- **Seed**: 50 (for reproducibility) ([`config/ablation_study.yml:2`](config/ablation_study.yml:2)())
- **Logger**: WandbLogger with `wandblog: all` ([`config/ablation_study.yml:4`](config/ablation_study.yml:4)())
- **Save directory**: `/pasteur/zeus/projets/p02/ml4ig_hot/Users/jkalfon/` ([`config/ablation_study.yml:22`](config/ablation_study.yml:22)())

### Training Configuration
- **Precision**: 16-bit mixed precision ([`config/ablation_study.yml:7`](config/ablation_study.yml:7)())
- **Gradient clipping**: 40 (norm-based) ([`config/ablation_study.yml:8,12`](config/ablation_study.yml:8-12)())
- **Checkpointing**: Save top 15 by `val_loss` + last ([`config/ablation_study.yml:29-31`](config/ablation_study.yml:29-31)())
- **Data reload frequency**: Every 20 epochs ([`config/ablation_study.yml:14`](config/ablation_study.yml:14)())

### Model Configuration
Key model settings in the base config:
- **Dropout**: 0.1 ([`config/ablation_study.yml:43`](config/ablation_study.yml:43)())
- **Attention heads (KV)**: 4 ([`config/ablation_study.yml:44`](config/ablation_study.yml:44)())
- **Attention type**: `normal` ([`config/ablation_study.yml:45`](config/ablation_study.yml:45)())
- **Freeze embeddings**: True ([`config/ablation_study.yml:54`](config/ablation_study.yml:54)())
- **Normalization**: `log` ([`config/ablation_study.yml:56`](config/ablation_study.yml:56)())
- **Gene embeddings path**: `./data/main/gene_embs/` ([`config/ablation_study.yml:58`](config/ablation_study.yml:58)())
- **Gene positions**: `./data/main/biomart_pos.parquet` ([`config/ablation_study.yml:57`](config/ablation_study.yml:57)())

### Data Configuration
- **Collection**: `scPRINT-V2 (good quality) filtered` ([`config/ablation_study.yml:74`](config/ablation_study.yml:74)())
- **Max sequence length**: 2200 genes ([`config/ablation_study.yml:76`](config/ablation_study.yml:76)())
- **Batch size**: 64 ([`config/ablation_study.yml:84`](config/ablation_study.yml:84)())
- **Workers**: 10 ([`config/ablation_study.yml:85`](config/ablation_study.yml:85)())
- **Weight scaler**: 200 ([`config/ablation_study.yml:80`](config/ablation_study.yml:80)())

### Loss Configuration
- **Class embedding dissimilarity scale**: 0.1 ([`config/ablation_study.yml:37`](config/ablation_study.yml:37)())
- **ECS scale**: 0 (disabled by default) ([`config/ablation_study.yml:35`](config/ablation_study.yml:35)())
- **CCE scale**: 0 (disabled by default) ([`config/ablation_study.yml:40`](config/ablation_study.yml:40)())
- **Mask ratio**: [0.3] ([`config/ablation_study.yml:41`](config/ablation_study.yml:41)())
- **Noise**: [] (empty, no denoising by default) ([`config/ablation_study.yml:36`](config/ablation_study.yml:36)())

Sources: [`config/ablation_study.yml:1-112`](config/ablation_study.yml:1-112)()

---

## Experiment Categories

The 34 ablation experiments documented in [`config/all_possible_ablations.yaml`](config/all_possible_ablations.yaml:1-283)() are organized into the following categories:

### Data Sampling Experiments

| Exp # | Description | Parameter Changes | Job ID | WandB Run |
|-------|-------------|-------------------|---------|-----------|
| 1 | **Baseline** (initial configuration) | None | 1892372 | kxtm7jtn |
| 2 | Increased weight scaling | `data.weight_scaler: 3000` | 1892510 | hzjj21j9 |
| 3 | More frequent data reloading | `limit_train_batches: 10000`<br/>`reload_dataloaders_every_n_epochs: 5`<br/>`max_epochs: 40` | 1899680 | f2jxue8p |
| 4 | Sampling without replacement | `data.replacement: False` | 1899260 | oj8i38ur |
| 5 | Weight only on cell type clusters | `clss_to_weight: ["clust_cell_type"]` | 1890999 | h9mvhutk |
| 6 | Weight on NNZ + cell type | `clss_to_weight: ["nnz", "clust_cell_type"]`<br/>`weight_scaler: 500` | 1899455 | jmhazi02 |
| 7 | Different random seed | `seed_everything: 52` | 1892748 | vl9a2ts7 |
| 8 | Human-only dataset | `collection_name: "scPRINT-V2 (100 random humans)"`<br/>`organisms: ["NCBITaxon:9606"]` | 1900679 | jqzb61j3 |
| 9 | Good quality only | `collection_name: "scPRINT-V2 (good quality)"` | 1899738 | rrv1nn8j |
| 10 | Very frequent reloading | `limit_train_batches: 5000`<br/>`reload_dataloaders_every_n_epochs: 3`<br/>`max_epochs: 80`<br/>`weight_scaler: 20`<br/>`replacement: False` | 1926500 | 36za6yxt |

Sources: [`config/all_possible_ablations.yaml:1-133`](config/all_possible_ablations.yaml:1-133)()

### Loss Function Experiments

| Exp # | Description | Parameter Changes | Job ID | WandB Run |
|-------|-------------|-------------------|---------|-----------|
| 14 | Add denoising loss | `noise: [0.6]`<br/>`do_denoise: True`<br/>`mask_ratio: []` | N/A | N/A |
| 15 | Masking with generation | `mask_ratio: ["TF"]` | N/A | N/A |
| 16 | Combined objectives | `run_full_forward: True`<br/>`noise: [0.6]`<br/>`do_denoise: True`<br/>`do_cce: True`<br/>`mask_ratio: ["TF"]` | N/A | N/A |
| 17 | Disable class dissimilarity | `class_embd_diss_scale: 0` | N/A | N/A |
| 18 | Disable generation | `do_generate: False` | N/A | N/A |
| 19 | Enable ECS loss | `do_ecs: True` | N/A | N/A |
| 20 | ZINB and MSE combined | `zinb_and_mse: True`<br/>`do_denoise: True`<br/>`noise: [0.6]` | N/A | N/A |
| 21 | MVC instead of generate | `do_mvc: True` | N/A | N/A |

Sources: [`config/all_possible_ablations.yaml:151-209`](config/all_possible_ablations.yaml:151-209)()

### Architecture Experiments

| Exp # | Description | Parameter Changes | Job ID | WandB Run |
|-------|-------------|-------------------|---------|-----------|
| 27 | Full attention bias | `model.attn_bias: full` | N/A | N/A |
| 28 | No dropout | `model.dropout: 0` | N/A | N/A |
| 29 | Cell-specific blocks | `model.cell_specific_blocks: True` | 2030916 | fed4mlos |
| 30 | Learnable gene embeddings | `model.freeze_embeddings: False` | N/A | N/A |
| 32 | Disable ZINB distribution | `model.zinb: False` | N/A | N/A |
| 33 | Depth at input layer | `model.depth_atinput: True` | N/A | N/A |

Sources: [`config/all_possible_ablations.yaml:237-281`](config/all_possible_ablations.yaml:237-281)()

### Preprocessing Experiments

| Exp # | Description | Parameter Changes | Job ID | WandB Run |
|-------|-------------|-------------------|---------|-----------|
| 22 | Variable context length | `var_context_length: True`<br/>`data.max_len: 3200` | N/A | N/A |
| 23 | Increase position tolerance | `data.gene_position_tolerance: 1000` | N/A | N/A |
| 24 | Disable gene positions | `data.do_gene_pos: False` | N/A | N/A |
| 26 | Use metacells | `data.metacell_mode: 0.2` | N/A | N/A |
| 31 | Sum normalization | `model.normalization: sum` | N/A | N/A |

Sources: [`config/all_possible_ablations.yaml:210-268`](config/all_possible_ablations.yaml:210-268)()

### Control Experiments

| Exp # | Description | Parameter Changes | Job ID | WandB Run |
|-------|-------------|-------------------|---------|-----------|
| 13 | Untrained model baseline | `limit_train_batches: 1`<br/>`limit_val_batches: 2`<br/>`max_epochs: 2`<br/>`test_every: 1` | 1927023 | udjxr8q1 |

Sources: [`config/all_possible_ablations.yaml:138-150`](config/all_possible_ablations.yaml:138-150)()

---

## Configuration Override System

```mermaid
graph LR
    BaseYAML["config/ablation_study.yml<br/>Full Base Configuration"]
    
    CLIOverrides["CLI Overrides<br/>--data.weight_scaler 3000<br/>--model.dropout 0<br/>--scprint_training.noise [0.6]"]
    
    HydraCompose["Hydra Config Composition<br/>Parameter Merging<br/>Type Validation<br/>Nested Updates"]
    
    subgraph "Configuration Sections"
        Trainer["trainer:<br/>precision: 16-mixed<br/>gradient_clip_val: 40<br/>limit_train_batches: 20000"]
        
        Model["model:<br/>dropout: 0.1<br/>freeze_embeddings: True<br/>normalization: log"]
        
        Data["data:<br/>batch_size: 64<br/>weight_scaler: 200<br/>collection_name: ..."]
        
        Training["scprint_training:<br/>class_embd_diss_scale: 0.1<br/>ecs_scale: 0<br/>mask_ratio: [0.3]"]
    end
    
    FinalConfig["Final Merged Config<br/>Applied to Model<br/>Applied to DataModule<br/>Applied to Trainer"]
    
    BaseYAML --> Trainer
    BaseYAML --> Model
    BaseYAML --> Data
    BaseYAML --> Training
    
    CLIOverrides --> HydraCompose
    Trainer --> HydraCompose
    Model --> HydraCompose
    Data --> HydraCompose
    Training --> HydraCompose
    
    HydraCompose --> FinalConfig
```

**Diagram: Hydra Configuration Composition for Ablations** - Shows how the base YAML configuration is merged with command-line overrides to produce the final experiment configuration.

The ablation system uses Hydra's configuration composition to apply targeted overrides:

### Basic Override Syntax
Each ablation in [`config/all_possible_ablations.yaml`](config/all_possible_ablations.yaml:1-283)() specifies both YAML format and CLI format overrides:

**YAML Format:**
```yaml
data:
  weight_scaler: 3000
```

**CLI Format:**
```bash
--data.weight_scaler 3000
```

### Complex Override Examples

**List Parameters:**
```bash
--scprint_training.noise [0.6]
--scprint_training.mask_ratio ['TF']
--data.organisms '["NCBITaxon:9606"]'
```

**String Parameters with Spaces:**
```bash
--data.collection_name "scPRINT-V2 (good quality)"
```

**Nested Dictionary Updates:**
```bash
--model.compress_class_dim.cell_type_ontology_term_id 18
--model.compress_class_dim.tissue_ontology_term_id 8
```

**Multiple Simultaneous Overrides:**
```bash
--trainer.limit_train_batches 10000 \
--trainer.reload_dataloaders_every_n_epochs 5 \
--trainer.max_epochs 40 \
--scprint_training.test_every 5
```

Sources: [`config/all_possible_ablations.yaml:15-22`](config/all_possible_ablations.yaml:15-22)(), [`config/all_possible_ablations.yaml:31-38`](config/all_possible_ablations.yaml:31-38)()

---

## Running Ablation Experiments

### SLURM Execution

Each ablation experiment is executed via the SLURM submission script [`slurm/submit.sh`](slurm/submit.sh:1-33)(). The typical command structure is:

```bash
sbatch \
  --ntasks-per-node=1 \
  --gres=gpu:1 \
  --time=100:00:00 \
  --account=xeg@h100 \
  --nodes=1 \
  --constraint=h100 \
  --hint=nomultithread \
  --signal=SIGUSR1@180 \
  -q qos_gpu_h100-t4 \
  --cpus-per-task=24 \
  slurm/submit.sh \
  "--config config/ablation_study.yml [OVERRIDES]"
```

### Job Script Behavior

The [`slurm/submit.sh`](slurm/submit.sh:1-33)() script provides:

1. **Signal handling**: `SIGUSR1@180` allows graceful shutdown 180 seconds before timeout ([`slurm/submit.sh:3`](slurm/submit.sh:3)())
2. **Job requeuing**: Automatic requeue on exit code 99 ([`slurm/submit.sh:4,24-27`](slurm/submit.sh:4-27)())
3. **Optional git checkout**: Second parameter allows running from specific commit ([`slurm/submit.sh:10-14`](slurm/submit.sh:10-14)())
4. **CUDA environment**: Loads CUDA 12.2 module ([`slurm/submit.sh:16`](slurm/submit.sh:16)())
5. **Triton cache**: Sets temporary cache directory ([`slurm/submit.sh:17-18`](slurm/submit.sh:17-18)())

### Example Ablation Commands

**Experiment 2: Increased Weight Scaling**
```bash
sbatch [SLURM_ARGS] slurm/submit.sh \
  "--config config/ablation_study.yml --data.weight_scaler 3000"
```

**Experiment 14: Denoising Loss**
```bash
sbatch [SLURM_ARGS] slurm/submit.sh \
  "--config config/ablation_study.yml \
   --scprint_training.noise [0.6] \
   --scprint_training.do_denoise True \
   --scprint_training.mask_ratio []"
```

**Experiment 29: Cell-Specific Blocks**
```bash
sbatch [SLURM_ARGS] slurm/submit.sh \
  "--config config/ablation_study.yml \
   --model.cell_specific_blocks True"
```

Sources: [`config/all_possible_ablations.yaml:157-163`](config/all_possible_ablations.yaml:157-163)(), [`config/all_possible_ablations.yaml:252`](config/all_possible_ablations.yaml:252)(), [`slurm/submit.sh:1-33`](slurm/submit.sh:1-33)()

---

## Tracking and Reproducibility

### Experiment Tracking

Each ablation experiment is tracked with multiple identifiers in [`config/all_possible_ablations.yaml`](config/all_possible_ablations.yaml:1-283)():

```mermaid
graph TB
    Experiment["Ablation Experiment<br/>e.g., Exp #2: weight_scaler=3000"]
    
    SLURMJob["SLURM Job ID<br/>1892510"]
    
    WandBRuns["WandB Run IDs<br/>Multiple Runs per Experiment"]
    
    Run1["Run 1: hzjj21j9"]
    Run2["Run 2: fopg9qt2"]
    Run3["Run 3: ym72b3do"]
    Run4["Run 4: (Failed/Requeued)"]
    Run5["Run 5: 2lcxnvw0"]
    
    WandBProject["WandB Project<br/>scprint_ablation"]
    
    Metrics["Tracked Metrics<br/>val_loss<br/>Denoising Performance<br/>Classification Accuracy"]
    
    Checkpoints["Model Checkpoints<br/>Top 15 by val_loss<br/>Last checkpoint<br/>monitor: val_loss"]
    
    Experiment --> SLURMJob
    Experiment --> WandBRuns
    
    WandBRuns --> Run1
    WandBRuns --> Run2
    WandBRuns --> Run3
    WandBRuns --> Run4
    WandBRuns --> Run5
    
    Run5 --> WandBProject
    WandBProject --> Metrics
    SLURMJob --> Checkpoints
```

**Diagram: Experiment Tracking and Run History** - Each experiment may have multiple runs due to failures, requeues, or iterative refinement. The latest successful run ID is recorded in the ablation config.

### Run Identifiers

For each experiment, the configuration documents:
- **SLURM Job ID**: System-level job identifier (e.g., `1892510`)
- **WandB Run IDs**: One or more run identifiers, with most recent at bottom
- **Comment indicators**: `#` prefix for old/failed runs (e.g., `#4ihs8zbj`)

Example from Experiment 2:
```yaml
#### 2 change the weight scaling
data:
  weight_scaler: 3000

--data.weight_scaler 3000
1892510           # SLURM Job ID
hzjj21j9          # First run
fopg9qt2          # Second run
ym72b3do          # Third run
2005485           # New SLURM Job ID
2lcxnvw0          # Latest successful run
#joyets6s         # Failed/old run (commented)
```

Sources: [`config/all_possible_ablations.yaml:11-22`](config/all_possible_ablations.yaml:11-22)()

### Reproducibility Features

1. **Fixed random seed**: Base config uses `seed_everything: 50` ([`config/ablation_study.yml:2`](config/ablation_study.yml:2)())
2. **Git commit tracking**: Optional second parameter to `submit.sh` allows checkout of specific commits ([`slurm/submit.sh:10-14`](slurm/submit.sh:10-14)())
3. **Checkpoint saving**: Top 15 checkpoints by validation loss preserved ([`config/ablation_study.yml:29-31`](config/ablation_study.yml:29-31)())
4. **Complete parameter logging**: `wandblog: all` logs every configuration parameter ([`config/ablation_study.yml:4`](config/ablation_study.yml:4)())

### WandB Project Structure

All ablation runs are logged to the `scprint_ablation` project ([`config/ablation_study.yml:1,20`](config/ablation_study.yml:1-20)()), separate from main pretraining runs. This enables:
- Side-by-side comparison of ablation experiments
- Filtering by configuration parameters
- Parallel coordinate plots for hyperparameter analysis
- Metric correlation analysis

Sources: [`config/ablation_study.yml:1-22`](config/ablation_study.yml:1-22)(), [`slurm/submit.sh:10-14`](slurm/submit.sh:10-14)()

---

## Key Findings and Insights

Based on the documented experiments in [`config/all_possible_ablations.yaml`](config/all_possible_ablations.yaml:1-283)(), the ablation studies systematically test:

### Data Sampling Strategies (Experiments 1-10)
- **Weight scaling** impact on class balance: 200 vs 500 vs 3000 ([`config/all_possible_ablations.yaml:11-22,65-79`](config/all_possible_ablations.yaml:11-79)())
- **Replacement vs without replacement** sampling ([`config/all_possible_ablations.yaml:40-52`](config/all_possible_ablations.yaml:40-52)())
- **Class weighting** strategies: cell type only vs cell type + NNZ ([`config/all_possible_ablations.yaml:53-79`](config/all_possible_ablations.yaml:53-79)())
- **Dataset quality** filtering: full vs good quality vs human-only ([`config/all_possible_ablations.yaml:90-115`](config/all_possible_ablations.yaml:90-115)())
- **Data reload frequency**: every 3, 5, or 20 epochs ([`config/all_possible_ablations.yaml:23-39,116-133`](config/all_possible_ablations.yaml:23-133)())

### Loss Function Components (Experiments 14-21)
Tests various self-supervised objectives:
- **Denoising**: Adding noise to expression values and predicting originals ([`config/all_possible_ablations.yaml:151-156`](config/all_possible_ablations.yaml:151-156)())
- **Masking**: Masking transcription factors and generating values ([`config/all_possible_ablations.yaml:159-163`](config/all_possible_ablations.yaml:159-163)())
- **ECS** (Embedding Contrastive Similarity): Cell-cell contrastive loss ([`config/all_possible_ablations.yaml:187-192`](config/all_possible_ablations.yaml:187-192)())
- **CCE** (Cross-Cell Expression): Expression correlation loss ([`config/all_possible_ablations.yaml:165-174`](config/all_possible_ablations.yaml:165-174)())
- **MVC**: Masked value completion alternative to generation ([`config/all_possible_ablations.yaml:204-209`](config/all_possible_ablations.yaml:204-209)())
- **Class dissimilarity**: Contrastive loss on class embeddings ([`config/all_possible_ablations.yaml:175-179`](config/all_possible_ablations.yaml:175-179)())
- **ZINB vs MSE**: Distribution choice for expression modeling ([`config/all_possible_ablations.yaml:195-203`](config/all_possible_ablations.yaml:195-203)())

### Architecture Components (Experiments 27-33)
- **Attention bias**: Full bias vs faded vs none ([`config/all_possible_ablations.yaml:236-241`](config/all_possible_ablations.yaml:236-241)())
- **Dropout**: Effect of 0 vs 0.1 dropout rate ([`config/all_possible_ablations.yaml:242-247`](config/all_possible_ablations.yaml:242-247)())
- **Cell-specific blocks**: Dedicated cell-level transformer layers ([`config/all_possible_ablations.yaml:248-255`](config/all_possible_ablations.yaml:248-255)())
- **Gene embedding learning**: Frozen vs fine-tuned protein embeddings ([`config/all_possible_ablations.yaml:256-261`](config/all_possible_ablations.yaml:256-261)())
- **Expression decoder**: ZINB distribution vs standard output ([`config/all_possible_ablations.yaml:270-275`](config/all_possible_ablations.yaml:270-275)())
- **Depth encoding**: Input-level vs latent-level depth information ([`config/all_possible_ablations.yaml:276-281`](config/all_possible_ablations.yaml:276-281)())

### Preprocessing Methods (Experiments 22-26, 31)
- **Context length**: Fixed 2200 vs variable up to 3200 genes ([`config/all_possible_ablations.yaml:210-217`](config/all_possible_ablations.yaml:210-217)())
- **Gene positions**: Positional encoding with various tolerances or disabled ([`config/all_possible_ablations.yaml:218-229`](config/all_possible_ablations.yaml:218-229)())
- **Metacells**: Aggregated pseudo-cells vs single cells ([`config/all_possible_ablations.yaml:230-235`](config/all_possible_ablations.yaml:230-235)())
- **Normalization**: Log vs sum normalization ([`config/all_possible_ablations.yaml:262-268`](config/all_possible_ablations.yaml:262-268)())

### Control Experiment (Experiment 13)
- **Untrained baseline**: Measures random initialization performance for comparison ([`config/all_possible_ablations.yaml:138-150`](config/all_possible_ablations.yaml:138-150)())

Sources: [`config/all_possible_ablations.yaml:1-283`](config/all_possible_ablations.yaml:1-283)()

---

## Computational Requirements

### Resource Estimation

From the comment at the end of [`config/all_possible_ablations.yaml:282`](config/all_possible_ablations.yaml:282)():
```
34*100 = 3400 H100 GPU hours
```

This estimates approximately 100 GPU hours per ablation category on H100 hardware, totaling 3,400 GPU hours for the complete ablation study.

### Per-Experiment Configuration

Each ablation runs with:
- **Single GPU**: `--gres=gpu:1` (H100 constraint)
- **24 CPU cores**: `--cpus-per-task=24`
- **100 hour time limit**: `--time=100:00:00`
- **Queue**: `qos_gpu_h100-t4`

### Checkpoint Storage

With 15 checkpoints saved per experiment ([`config/ablation_study.yml:30`](config/ablation_study.yml:30)()), storage requirements are:
- **Model size**: Varies by architecture (90M-1.6B parameters)
- **Optimizer state**: ~2x model size for Adam
- **Per experiment**: ~15 checkpoint files
- **Total**: 34 experiments × 15 checkpoints = 510+ checkpoint files

Sources: [`config/all_possible_ablations.yaml:282-283`](config/all_possible_ablations.yaml:282-283)(), [`config/ablation_study.yml:27-31`](config/ablation_study.yml:27-31)()

---

## Comparison with Full Training

The ablation configuration differs from full pretraining ([`config/base_v2.yml`](config/base_v2.yml:1-129)()) in several key ways:

| Aspect | Ablation Study | Full Pretraining |
|--------|---------------|------------------|
| **Project** | `scprint_ablation` | `scprint_v2` |
| **Random Seed** | 50 | 42 |
| **Train Batches/Epoch** | 20,000 | 20,000 |
| **Val Batches/Epoch** | 10,000 | 20,000 |
| **Total Epochs** | 21 | Unlimited (early stopping) |
| **Batch Size** | 64 | 30 |
| **Gradient Clipping** | 40 | 40 |
| **Data Reload** | Every 20 epochs | Not specified |
| **Checkpoint Strategy** | Top 15 by val_loss | Top 5 by val_loss |
| **Collection** | Good quality filtered | All + tahoe + scbase filtered |
| **Max Length** | 2200 | 3200 |
| **Cell-Specific Blocks** | False (default) | True |
| **Checkpointing** | False | True |
| **Dropout** | 0.1 | 0.02 |
| **Early Stopping** | No | Patience 6 |

The ablation configuration prioritizes:
1. **Faster iteration**: Smaller batch size (64 vs 30) allows more experiments
2. **Controlled comparison**: Fixed 21 epochs for all experiments
3. **Checkpoint diversity**: More checkpoints (15 vs 5) for analysis
4. **Simpler architecture**: Fewer components enabled by default

Sources: [`config/ablation_study.yml:1-112`](config/ablation_study.yml:1-112)(), [`config/base_v2.yml:1-129`](config/base_v2.yml:1-129)()

---

## Adding New Ablation Experiments

To add a new ablation experiment:

### 1. Define the Experiment

Add entry to [`config/all_possible_ablations.yaml`](config/all_possible_ablations.yaml:1-283)():

```yaml
#### 35 Test new architecture component
model:
  my_new_parameter: True

sbatch [SLURM_ARGS] slurm/submit.sh \
  "--config config/ablation_study.yml \
   --model.my_new_parameter True"
```

### 2. Submit SLURM Job

Execute the command and record the job ID:

```bash
sbatch \
  --ntasks-per-node=1 \
  --gres=gpu:1 \
  --time=100:00:00 \
  --account=xeg@h100 \
  --nodes=1 \
  --constraint=h100 \
  --hint=nomultithread \
  --signal=SIGUSR1@180 \
  -q qos_gpu_h100-t4 \
  --cpus-per-task=24 \
  slurm/submit.sh \
  "--config config/ablation_study.yml --model.my_new_parameter True"
```

### 3. Track Run IDs

After job starts, add the SLURM job ID and WandB run IDs to the config file:

```yaml
#### 35 Test new architecture component
model:
  my_new_parameter: True

--model.my_new_parameter True
2031000           # SLURM Job ID
abc123xyz         # WandB Run ID
```

### 4. Monitor and Iterate

- Check progress in WandB project `scprint_ablation`
- If job fails, note the run ID with `#` prefix and resubmit
- Add new run IDs as they complete

Sources: [`config/all_possible_ablations.yaml:1-283`](config/all_possible_ablations.yaml:1-283)(), [`slurm/submit.sh:1-33`](slurm/submit.sh:1-33)()

---