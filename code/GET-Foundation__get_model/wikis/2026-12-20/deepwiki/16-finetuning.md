# Finetuning

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/config.py](get_model/config/config.py)
- [get_model/custom_callbacks.py](get_model/custom_callbacks.py)
- [get_model/lora.py](get_model/lora.py)
- [get_model/run.py](get_model/run.py)
- [get_model/run_mpra.py](get_model/run_mpra.py)
- [get_model/run_region.py](get_model/run_region.py)
- [get_model/utils.py](get_model/utils.py)
- [hatch.toml](hatch.toml)

</details>



This page documents the finetuning system in the GET Model framework, which allows adapting pretrained genomic models to specific tasks or datasets. For information about initial pretraining, see [Training Pipeline](#5.1).

## 1. Overview of Finetuning

Finetuning in the GET Model enables the adaptation of pretrained genomic transformer models for specialized prediction tasks including gene expression, ATAC-seq accessibility, and Hi-C interaction prediction. The framework supports both full finetuning and parameter-efficient approaches like Low-Rank Adaptation (LoRA).

The key components of the finetuning system include:

- Configuration-driven approach to control all aspects of the finetuning process
- Support for loading and adapting pretrained checkpoints
- Selective parameter freezing to preserve learned features
- Parameter-efficient finetuning via LoRA
- Task-specific model heads for different prediction objectives

```mermaid
flowchart TB
    subgraph "Finetuning Process"
        Config["FinetuneConfig"] --> ModelLoading["Load Pretrained Model"]
        ModelLoading --> SelectiveFreeze["Freeze Selected Layers"]
        SelectiveFreeze --> AddLoRA["Apply LoRA (optional)"]
        AddLoRA --> Train["Finetune on Target Task"]
        Train --> SaveModel["Save Specialized Model"]
    end
```

Sources: [get_model/config/config.py:276-308](), [get_model/run.py:115-204]()

## 2. Finetuning Configuration

Finetuning is controlled through the `FinetuneConfig` class, which is part of the hierarchical configuration system built on Hydra. This configuration class allows fine-grained control over the finetuning process.

### 2.1. Core Configuration Options

| Parameter | Description | Default |
|-----------|-------------|---------|
| `checkpoint` | Path to pretrained checkpoint | `None` |
| `strict` | Whether to use strict loading for state dict | `True` |
| `model_key` | Key to access model state in checkpoint | `"state_dict"` |
| `use_lora` | Whether to use LoRA for parameter-efficient finetuning | `False` |
| `lora_checkpoint` | Path to LoRA weights if continuing finetuning | `None` |
| `layers_with_lora` | List of layer names to apply LoRA | `["region_embed", "encoder", "head_exp"]` |
| `patterns_to_freeze` | Patterns to match layer names for freezing | `["motif_scanner"]` |
| `resume_ckpt` | Checkpoint to resume from (for interrupted training) | `None` |
| `additional_checkpoints` | List of additional checkpoints to load | `[]` |

Sources: [get_model/config/config.py:276-308]()

### 2.2. Configuration Example

Here's a simplified example of a finetuning configuration:

```yaml
finetune:
  checkpoint: "/path/to/pretrained_checkpoint.ckpt"
  model_key: "state_dict"
  use_lora: true
  layers_with_lora: ["region_embed", "encoder", "head_exp"]
  patterns_to_freeze: ["motif_scanner", "encoder.blocks.0", "encoder.blocks.1"]
  strict: true
```

## 3. Finetuning Implementation

The core implementation of the finetuning process is in the `get_model` method of the `LitModel` class. This method handles loading the pretrained model, applying parameter freezing, and setting up LoRA if enabled.

### 3.1. Model Loading Process

```mermaid
sequenceDiagram
    participant Config as "FinetuneConfig"
    participant LitModel as "LitModel.get_model()"
    participant Checkpoint as "Checkpoint Loader"
    participant Model as "GET Model"
    participant LoRA as "LoRA Manager"
    
    LitModel->>Model: instantiate(cfg.model)
    LitModel->>Config: Check finetune.checkpoint
    alt Checkpoint specified
        LitModel->>Checkpoint: load_checkpoint(cfg.finetune.checkpoint)
        Checkpoint-->>LitModel: checkpoint_model
        LitModel->>LitModel: extract_state_dict(checkpoint_model)
        LitModel->>LitModel: rename_state_dict(checkpoint_model, cfg.finetune.rename_config)
        
        alt use_lora enabled and checkpoint has LoRA
            LitModel->>LoRA: add_lora_by_name(model, cfg.finetune.layers_with_lora)
            LitModel->>Model: load_state_dict(model, checkpoint_model)
        else use_lora enabled but checkpoint has no LoRA
            LitModel->>Model: load_state_dict(model, checkpoint_model)
            LitModel->>LoRA: add_lora_by_name(model, cfg.finetune.layers_with_lora)
        else use_lora disabled
            LitModel->>Model: load_state_dict(model, checkpoint_model)
        end
    end
    
    LitModel->>Model: freeze_layers(patterns_to_freeze)
    LitModel-->>Config: Return configured model
```

Sources: [get_model/run.py:114-204](), [get_model/run_region.py:307-396]()

### 3.2. Parameter Freezing

The GET Model framework allows selectively freezing parts of the model during finetuning to preserve learned features. This is controlled by the `patterns_to_freeze` configuration, which specifies patterns to match layer names for freezing.

The actual freezing is implemented in the `freeze_layers` method of model classes:

```python
model.freeze_layers(
    patterns_to_freeze=self.cfg.finetune.patterns_to_freeze, 
    invert_match=False
)
```

This method iterates through model parameters and sets `requires_grad=False` for parameters whose names match the specified patterns.

Sources: [get_model/run.py:201-203](), [get_model/run_region.py:393-395]()

## 4. Low-Rank Adaptation (LoRA)

LoRA is a parameter-efficient finetuning technique that adds small, trainable rank decomposition matrices to existing model weights. This dramatically reduces the number of trainable parameters while maintaining performance.

### 4.1. LoRA Implementation

The GET Model uses the `minlora` library to implement LoRA. The key components are:

1. **Adding LoRA to layers**: The `add_lora_by_name` function adds LoRA parametrization to specified layers
2. **LoRA configuration**: Controls rank, which layers get LoRA, and other parameters
3. **LoRA weights management**: Separate handling of base model weights and LoRA weights

```mermaid
classDiagram
    class BaseModule {
        +forward()
        +freeze_parameters()
    }
    
    class LoRAParametrization {
        +from_linear(weight, rank)
        +from_conv2d(weight, rank)
    }
    
    class GET_LitModel {
        -model
        +get_model()
        -setup_lora(model, config)
    }
    
    GET_LitModel *-- BaseModule : contains
    GET_LitModel --> LoRAParametrization : uses
    
    note for LoRAParametrization "Default rank=8 for linear layers\nDefault rank=4 for conv2d layers"
```

Sources: [get_model/run.py:127-134](), [get_model/run_region.py:319-326](), [get_model/lora.py:1-140]()

### 4.2. LoRA Configuration and Weights Management

The GET Model provides utilities for managing LoRA weights separately from base model weights, including:

- Extracting LoRA weights: `extract_lora_weights` function
- Loading LoRA weights: `load_lora_weights` function
- Merging LoRA weights: `merge_lora` function

This separation allows for more flexible model management, such as switching between different finetuned versions while keeping the base model the same.

Sources: [get_model/lora.py:8-37](), [get_model/custom_callbacks.py:1-29]()

## 5. Task-Specific Finetuning Models

The GET Model framework includes specialized model architectures for finetuning on different tasks. These models extend the base architecture with task-specific prediction heads.

### 5.1. Model Architecture Hierarchy

```mermaid
classDiagram
    BaseGETModel <|-- GETPretrain
    BaseGETModel <|-- GETFinetune
    BaseGETModel <|-- GETRegionPretrain
    BaseGETModel <|-- GETRegionFinetune
    
    GETRegionFinetune <|-- GETRegionFinetuneHiC
    GETRegionFinetune <|-- GETRegionFinetuneATAC
    
    class BaseGETModel {
        +loss: GETLoss
        +metrics: RegressionMetrics
        +forward()
    }
    
    class GETRegionFinetune {
        +region_embed: RegionEmbed
        +encoder: GETTransformer
        +head_exp: ExpressionHead
        +forward()
    }
    
    class GETRegionFinetuneHiC {
        +head_hic: HiCHead
        +forward()
    }
    
    class GETRegionFinetuneATAC {
        +head_atac: ATACHead
        +forward()
    }
```

Sources: [get_model/config/model/GETRegionFinetune.yaml:1-44](), [get_model/config/model/GETRegionFinetuneHiC.yaml:1-44](), [get_model/config/model/GETRegionPretrain.yaml:1-41]()

### 5.2. Expression Prediction Finetuning

The `GETRegionFinetune` model is specialized for gene expression prediction. Its configuration includes:

- Region embedding module for processing genomic regions
- Transformer encoder for capturing interactions between regions
- Expression prediction head for final output
- Poisson NLL loss function for expression prediction

Example configuration:

```yaml
model:
  _target_: get_model.model.model.GETRegionFinetune
  cfg:
    num_regions: 900
    num_motif: 283
    embed_dim: 768
    num_layers: 12
    head_exp:
      embed_dim: 768
      output_dim: 2
    loss:
      components:
        exp:
          _target_: torch.nn.PoissonNLLLoss
          reduction: "mean"
          log_input: False
```

Sources: [get_model/config/model/GETRegionFinetune.yaml:1-44]()

### 5.3. Hi-C Interaction Prediction Finetuning

The `GETRegionFinetuneHiC` model extends the base finetuning model with a specialized head for Hi-C interaction prediction:

- Adds a dedicated `head_hic` module
- Uses MSE loss for Hi-C prediction
- Evaluates with correlation metrics (Pearson, Spearman, R²)

Sources: [get_model/config/model/GETRegionFinetuneHiC.yaml:1-44]()

## 6. Finetuning Execution Process

The finetuning process is executed through the main run functions in the codebase.

### 6.1. Execution Flow

```mermaid
flowchart TD
    RunFunction["run() or run_zarr()"] --> InitModel["Initialize LitModel"]
    InitModel --> InitDM["Initialize DataModule"]
    InitDM --> SetupTrainer["Setup Trainer"]
    SetupTrainer --> TrainingExecution["Execute Finetuning (trainer.fit)"]
    TrainingExecution --> SaveCheckpoint["Save Checkpoint"]
    
    subgraph "Data Preparation"
        Zarr[("Zarr Data\nStorage")] --> DataModule["DataModule"]
        DataModule --> DataLoader["DataLoader"]
    end
    
    subgraph "Model Setup"
        Checkpoint[("Pretrained\nCheckpoint")] --> ModelLoad["Load Model"]
        ModelLoad --> FreezeParams["Freeze Parameters"]
        FreezeParams --> ApplyLoRA["Apply LoRA (if enabled)"]
    end
    
    ModelSetup["Model Setup"] --> TrainingExecution
    DataPreparation["Data Preparation"] --> TrainingExecution
```

Sources: [get_model/run.py:736-748](), [get_model/run.py:751-757](), [get_model/run_region.py:423-438]()

### 6.2. Configuration and Execution Example

To execute finetuning, you typically:

1. Create a configuration file or modify an existing one
2. Execute the appropriate run function
3. Monitor training progress
4. Evaluate the finetuned model

Example execution:

```python
# Load configuration
cfg = load_config("finetune_config")

# Update configuration if needed
cfg.finetune.checkpoint = "/path/to/pretrained_model.ckpt"
cfg.finetune.use_lora = True
cfg.finetune.patterns_to_freeze = ["motif_scanner"]

# Run finetuning
trainer = run(cfg)
```

## 7. Practical Considerations

### 7.1. Checkpoint Management

The GET Model framework supports several checkpoint-related features:

- Resuming training from an interrupted finetuning run
- Loading multiple checkpoints (base model + task-specific components)
- Saving both complete model checkpoints and LoRA-only weights
- Checkpoint renaming for compatibility between different model versions

Sources: [get_model/utils.py:147-201](), [get_model/custom_callbacks.py:5-25]()

### 7.2. Performance Optimization

Several techniques can improve finetuning performance:

- Selective freezing of layers to reduce the number of trainable parameters
- Using LoRA for parameter-efficient finetuning
- Learning rate scheduling with warmup and decay
- Mixed precision training (FP16) for faster computation

Sources: [get_model/run.py:477-537](), [get_model/utils.py:312-343]()

## Summary

The GET Model finetuning system provides a flexible framework for adapting pretrained genomic models to specific prediction tasks. The configuration-driven approach, support for parameter-efficient techniques like LoRA, and specialized model architectures allow for efficient adaptation to different genomic prediction problems.

The combination of pretrained foundation models with task-specific finetuning enables improved performance on specialized tasks while leveraging the general knowledge captured during pretraining on large genomic datasets.

---