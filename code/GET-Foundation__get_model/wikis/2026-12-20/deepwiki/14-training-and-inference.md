# Training and Inference

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/config.py](get_model/config/config.py)
- [get_model/run.py](get_model/run.py)
- [get_model/run_mpra.py](get_model/run_mpra.py)
- [get_model/run_region.py](get_model/run_region.py)
- [get_model/utils.py](get_model/utils.py)

</details>



This document covers the training pipeline, inference system, and model execution workflows for the GET foundation model. It describes the PyTorch Lightning-based training infrastructure, various inference modes for prediction and interpretation, checkpoint management including LoRA finetuning, and specialized execution modes for different genomic analysis tasks.

For model architecture details, see [Model System](#4). For dataset configuration and loading, see [Dataset System](#3). For configuration management, see [Configuration System](#6).

## Training Pipeline

The GET model uses PyTorch Lightning for training orchestration through the `LitModel` class and `GETDataModule` for data management. The training pipeline supports distributed training, mixed precision, and various optimization strategies.

### Core Training Components

The training system is built around several key classes:

- **`LitModel`**: Main PyTorch Lightning module that orchestrates training, validation, and testing
- **`GETDataModule`**: Lightning data module that manages dataset loading and preparation  
- **`RegionLitModel`**: Specialized version for region-based models
- **Trainer Setup**: Configured through `setup_trainer()` function with distributed training support

```mermaid
graph TB
    subgraph "Training Pipeline"
        Config["`DictConfig`"] --> LitModel["`LitModel`"]
        Config --> DataModule["`GETDataModule`"] 
        LitModel --> Model["`BaseGETModel`"]
        DataModule --> TrainDataset["`PretrainDataset`"]
        DataModule --> ValDataset["`PretrainDataset (eval)`"]
    end
    
    subgraph "Lightning Framework"
        Trainer["`L.Trainer`"] --> FitStage["`trainer.fit()`"]
        Trainer --> ValidateStage["`trainer.validate()`"]  
        Trainer --> PredictStage["`trainer.predict()`"]
    end
    
    subgraph "Training Loop"
        FitStage --> TrainingStep["`training_step()`"]
        FitStage --> ValidationStep["`validation_step()`"]
        TrainingStep --> Forward["`forward()`"]
        TrainingStep --> Loss["`loss()`"]
        ValidationStep --> Metrics["`metrics()`"]
    end
    
    LitModel --> Trainer
    DataModule --> Trainer
    Forward --> Model
```

**Training Flow Diagram**  
Sources: [get_model/run.py:103-537](), [get_model/utils.py:41-122]()

### Training Step Implementation

The `LitModel._shared_step()` method implements the core training logic used across training, validation, and testing phases:

| Phase | Method | Key Operations |
|-------|--------|----------------|
| Training | `training_step()` | Forward pass, loss computation, logging |
| Validation | `validation_step()` | Forward pass, metrics computation, optional visualization |
| Testing | `test_step()` | Forward pass, metrics computation, return predictions |
| Prediction | `predict_step()` | Multiple modes: predict, interpret, perturb |

The training step performs the following operations:
1. **Input Preparation**: `self.model.get_input(batch)` extracts model inputs from batch
2. **Forward Pass**: `self(input)` runs the model forward pass  
3. **Loss Preparation**: `self.model.before_loss(output, batch)` prepares predictions and observations
4. **Loss Computation**: `self.loss(pred, obs)` computes the loss
5. **Logging**: Loss and metrics are logged with distributed training support

Sources: [get_model/run.py:210-234](), [get_model/run.py:236-266]()

### Data Module Architecture

The `GETDataModule` manages dataset creation and data loading with support for different execution stages:

```mermaid
graph LR
    subgraph "Dataset Creation"
        GETDataModule["`GETDataModule`"] --> BuildTrain["`build_training_dataset()`"]
        GETDataModule --> BuildInference["`build_inference_dataset()`"] 
        GETDataModule --> BuildPerturb["`build_perturb_dataset()`"]
    end
    
    subgraph "Dataset Types"
        BuildTrain --> PretrainDataset["`PretrainDataset`"]
        BuildInference --> InferenceDataset["`InferenceDataset`"]
        BuildPerturb --> PerturbationInferenceDataset["`PerturbationInferenceDataset`"]
    end
    
    subgraph "Data Loaders"
        PretrainDataset --> TrainLoader["`train_dataloader()`"]
        PretrainDataset --> ValLoader["`val_dataloader()`"] 
        InferenceDataset --> PredictLoader["`predict_dataloader()`"]
        PerturbationInferenceDataset --> PredictLoader
    end
    
    subgraph "Collation"
        TrainLoader --> RevCollate["`get_rev_collate_fn`"]
        ValLoader --> RevCollate
        PredictLoader --> PerturbCollate["`get_perturb_collate_fn`"]
    end
```

**Data Module Flow Diagram**  
Sources: [get_model/run.py:566-733]()

## Inference System

The GET model supports multiple inference modes for different analysis tasks, including standard prediction, model interpretation, and perturbation analysis.

### Inference Modes

The `predict_step()` method supports different test modes controlled by `cfg.task.test_mode`:

| Mode | Purpose | Output |
|------|---------|--------|
| `"predict"` | Standard model prediction | Predictions and observations |
| `"interpret"` | Model interpretation with gradients | Jacobians and embeddings |
| `"perturb"` | Perturbation analysis | Wild-type vs mutant predictions |
| `"perturb_interpret"` | Combined perturbation + interpretation | Full analysis with gradients |

### Standard Prediction Workflow

For standard prediction (`test_mode="predict"`), the system performs forward passes and returns model predictions:

```mermaid
flowchart TD
    Input["`Batch Input`"] --> GetInput["`model.get_input(batch)`"]
    GetInput --> Forward["`self(input)`"]
    Forward --> BeforeLoss["`model.before_loss(output, batch)`"]
    BeforeLoss --> Pred["`pred`"]
    BeforeLoss --> Obs["`obs`"] 
    Pred --> Return["`return pred, obs`"]
    Obs --> Return
```

**Standard Prediction Flow**  
Sources: [get_model/run.py:287-289]()

### Model Interpretation

The interpretation mode (`test_mode="interpret"`) computes gradients to understand model behavior:

```mermaid
flowchart TD
    subgraph "Setup Phase"
        Input["`batch`"] --> RegisterHooks["`register_forward_hook()`"]
        LayerNames["`cfg.task.layer_names`"] --> RegisterHooks
        Focus["`focus position`"] --> RegisterHooks
    end
    
    subgraph "Forward Pass"
        RegisterHooks --> Forward["`self(input)`"]  
        Forward --> CaptureTargets["`target_tensors`"]
        Forward --> InitialPred["`pred_original, obs_original`"]
    end
    
    subgraph "Gradient Computation"
        InitialPred --> LoopStrands["`for strand in range(2)`"]
        LoopStrands --> CreateMask["`mask[:, focus, strand] = 1`"]
        CreateMask --> Backward["`pred.backward(mask)`"]
        Backward --> StoreGrad["`jacobians[target][strand][layer]`"]
    end
    
    subgraph "Output"
        StoreGrad --> CleanupHooks["`hook.remove()`"]
        CleanupHooks --> Return["`pred, obs, jacobians, embeddings`"]
    end
```

**Model Interpretation Flow**  
Sources: [get_model/run.py:351-434]()

### Perturbation Analysis

Perturbation analysis compares predictions between wild-type and mutant sequences:

```mermaid
graph LR
    subgraph "Input Processing"
        Batch["`batch`"] --> BatchWT["`batch['WT']`"]
        Batch --> BatchMUT["`batch['MUT']`"]
    end
    
    subgraph "Wild-Type Processing"
        BatchWT --> InputWT["`model.get_input(batch_wt)`"]
        InputWT --> ForwardWT["`self(input_wt)`"]
        ForwardWT --> PredWT["`pred_wt, obs_wt`"]
    end
    
    subgraph "Mutant Processing" 
        BatchMUT --> InputMUT["`model.get_input(batch_mut)`"]
        InputMUT --> ForwardMUT["`self(input_mut)`"]
        ForwardMUT --> PredMUT["`pred_mut, obs_mut`"]
    end
    
    subgraph "Output"
        PredWT --> Results["`{'pred_wt': pred_wt, 'pred_mut': pred_mut, ...}`"]
        PredMUT --> Results
    end
```

**Perturbation Analysis Flow**  
Sources: [get_model/run.py:305-321]()

## Checkpoint and Model Loading

The GET model supports sophisticated checkpoint loading with LoRA (Low-Rank Adaptation) finetuning capabilities.

### Model Loading Pipeline

The `get_model()` method handles checkpoint loading with support for:
- **Main checkpoint loading**: Primary pretrained model weights
- **LoRA parameter loading**: Efficient adaptation parameters
- **Additional checkpoints**: Multiple checkpoint sources
- **Layer freezing**: Selective parameter updates

```mermaid
flowchart TD
    subgraph "Model Instantiation"
        Config["`cfg.model`"] --> Instantiate["`instantiate(cfg.model)`"]
        Instantiate --> BaseModel["`BaseGETModel`"]
    end
    
    subgraph "Main Checkpoint Loading"
        CheckpointPath["`cfg.finetune.checkpoint`"] --> LoadCheckpoint["`load_checkpoint()`"]
        LoadCheckpoint --> ExtractState["`extract_state_dict()`"]
        ExtractState --> RenameState["`rename_state_dict()`"]
    end
    
    subgraph "LoRA Configuration"
        RenameState --> CheckLoRA{"`'lora' in checkpoint keys?`"}
        CheckLoRA -->|Yes| AddLoRA["`add_lora_by_name()`"]
        CheckLoRA -->|No| DirectLoad["`load_state_dict()`"]
        AddLoRA --> LoadLoRAState["`load_state_dict()`"]
    end
    
    subgraph "Additional Processing"
        LoadLoRAState --> AdditionalCheckpoints["`additional_checkpoints`"]
        DirectLoad --> AdditionalCheckpoints
        AdditionalCheckpoints --> FreezeLayers["`freeze_layers()`"]
        FreezeLayers --> FinalModel["`model`"]
    end
```

**Checkpoint Loading Flow**  
Sources: [get_model/run.py:115-205]()

### LoRA Configuration

LoRA (Low-Rank Adaptation) enables efficient finetuning by adding low-rank matrices to existing layers:

| Layer Type | LoRA Configuration | Rank |
|------------|-------------------|------|
| `nn.Linear` | `LoRAParametrization.from_linear` | 8 |
| `nn.Conv2d` | `LoRAParametrization.from_conv2d` | 4 |

The LoRA configuration is applied to layers specified in `cfg.finetune.layers_with_lora` (default: `["region_embed", "encoder", "head_exp"]`).

Sources: [get_model/run.py:127-164]()

### State Dictionary Management

The system provides utilities for state dictionary operations:

- **`extract_state_dict()`**: Extracts model weights from checkpoint files
- **`rename_state_dict()`**: Applies key transformations for compatibility  
- **`load_state_dict()`**: Loads weights with optional strict checking
- **`freeze_layers()`**: Freezes layers matching specified patterns

Sources: [get_model/utils.py:182-228]()

## Optimization and Scheduling

The training system implements sophisticated optimization with layer-wise learning rate decay and cosine scheduling.

### Optimizer Configuration

The `configure_optimizers()` method sets up optimization with the following components:

```mermaid
graph TB
    subgraph "Layer Decay Setup"
        NumLayers["`num_layers`"] --> LayerDecay["`LayerDecayValueAssigner`"]
        LayerDecay --> DecayValues["`0.75^(num_layers+1-i)`"]
    end
    
    subgraph "Optimizer Creation"
        Model["`self.model`"] --> SkipList["`no_weight_decay()`"]
        SkipList --> CreateOpt["`create_optimizer()`"]
        DecayValues --> CreateOpt
        CreateOpt --> Optimizer["`optimizer`"]
    end
    
    subgraph "Scheduler Setup"
        DataSize["`len(dataset_train)`"] --> StepsPerEpoch["`num_training_steps_per_epoch`"]
        StepsPerEpoch --> CosineSchedule["`cosine_scheduler()`"]
        CosineSchedule --> LRSchedule["`self.schedule`"]
        LRSchedule --> LambdaLR["`LambdaLR`"]
    end
    
    subgraph "Output"
        Optimizer --> Return["`[optimizer], [scheduler_config]`"]
        LambdaLR --> Return
    end
```

**Optimization Setup Flow**  
Sources: [get_model/run.py:477-537]()

### Learning Rate Scheduling

The system uses cosine annealing with warmup implemented in `cosine_scheduler()`:

| Parameter | Description | Default |
|-----------|-------------|---------|
| `base_value` | Peak learning rate | `cfg.optimizer.lr` |
| `final_value` | Minimum learning rate | `cfg.optimizer.min_lr` |  
| `warmup_epochs` | Warmup duration | `cfg.training.warmup_epochs` |
| `epochs` | Total training epochs | `cfg.training.epochs` |

The scheduler creates a per-step learning rate array that combines linear warmup with cosine decay.

Sources: [get_model/utils.py:314-345]()

## Specialized Training Modes

The system supports specialized training modes for different genomic analysis tasks.

### Region-Based Training

The `RegionLitModel` provides specialized functionality for region-based genomic analysis:

- **TSS Evaluation**: Optional filtering to transcription start sites via `cfg.eval_tss`
- **HiC Data Handling**: Subsampling of Hi-C contact maps for computational efficiency
- **Gene-Centric Inference**: Structured output for gene expression prediction

```mermaid
graph LR
    subgraph "Region Training"
        RegionLitModel["`RegionLitModel`"] --> ValidationStep["`validation_step()`"]
        ValidationStep --> TSSFilter{"`cfg.eval_tss?`"}
        TSSFilter -->|Yes| FilterTSS["`pred[key][tss_idx > 0]`"]
        TSSFilter -->|No| DirectMetrics["`metrics(pred, obs)`"]
        FilterTSS --> DirectMetrics
    end
    
    subgraph "Region Data"
        RegionDataModule["`RegionDataModule`"] --> RegionDataset["`RegionDataset`"]
        RegionZarrDataModule["`RegionZarrDataModule`"] --> RegionMotifDataset["`RegionMotifDataset`"]
    end
    
    subgraph "Inference Modes"
        PredictStep["`predict_step()`"] --> InferenceMode{"`test_mode`"}
        InferenceMode -->|inference| SaveCSV["`result_df.to_csv()`"]
        InferenceMode -->|perturb| PerturbAnalysis["`perturb_step()`"]
        InferenceMode -->|interpret| InterpretAnalysis["`interpret_step()`"]
    end
```

**Region Training Architecture**  
Sources: [get_model/run_region.py:117-438]()

### MPRA Analysis

The `run_mpra.py` module provides specialized support for Massively Parallel Reporter Assay analysis:

- **`MPRADataset`**: Specialized dataset for MPRA sequences
- **`MPRALitModel`**: Simplified model wrapper for prediction-only workflows
- **Chunk-based Processing**: Efficient processing of large MPRA libraries
- **Zarr Output Format**: Structured storage for predictions and metadata

Sources: [get_model/run_mpra.py:1-150]()

### Execution Orchestration

The training and inference execution is orchestrated through the `run_shared()` function:

```mermaid
flowchart TD
    Config["`cfg`"] --> SetupTrainer["`setup_trainer(cfg)`"]
    Model["`model`"] --> SetupTrainer
    DataModule["`dm`"] --> SetupTrainer
    SetupTrainer --> Trainer["`trainer`"]
    
    Trainer --> Stage{"`cfg.stage`"}
    Stage -->|fit| Fit["`trainer.fit(model, dm)`"]
    Stage -->|validate| Validate["`trainer.validate(model, dm)`"] 
    Stage -->|predict| Predict["`trainer.predict(model, dm)`"]
    
    Fit --> WandbFinish["`wandb.finish()`"]
    Validate --> WandbFinish
    Predict --> WandbFinish
    
    WandbFinish --> ReturnTrainer["`return trainer`"]
```

**Execution Orchestration Flow**  
Sources: [get_model/run.py:736-758]()

This comprehensive training and inference system provides the foundation for training GET models, performing various types of genomic analysis, and conducting model interpretation studies with support for distributed training, efficient finetuning, and specialized analysis modes.

---