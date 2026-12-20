# Model Interpretation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/task.py](get_model/task.py)

</details>



This document covers the model interpretation system in the GET foundation model, which provides tools for understanding model behavior through perturbation analysis, mutation effect prediction, and regulatory element importance scoring. The interpretation system enables researchers to analyze how genetic variants and regulatory elements affect gene expression predictions.

For information about model inference and prediction workflows, see [Inference and Prediction](#5.3). For training and evaluation metrics, see [Training Pipeline](#5.1).

## Overview

The GET model interpretation system is built around a task-based framework that enables systematic analysis of model predictions under different perturbation conditions. The system primarily focuses on two types of interpretation analyses:

- **Mutation Effect Analysis**: Comparing wild-type versus mutant gene expression predictions to understand variant impact
- **Peak Inactivation Analysis**: Analyzing the importance of regulatory peaks and chromatin accessibility regions

## Interpretation Task Framework

The interpretation system uses a hierarchical task configuration system that extends the base model configuration framework.

### Task Architecture

```mermaid
graph TB
    BaseTaskConfig["BaseTaskConfig<br/>Base configuration class"]
    MutationTaskConfig["MutationTaskConfig<br/>Mutation-specific config"]
    PeakInactivationTaskConfig["PeakInactivationTaskConfig<br/>Peak analysis config"]
    
    BaseTask["BaseTask<br/>Abstract task implementation"]
    MutationTask["MutationTask<br/>Mutation analysis implementation"]
    
    BaseTaskConfig --> MutationTaskConfig
    BaseTaskConfig --> PeakInactivationTaskConfig
    
    BaseTask --> MutationTask
    
    BaseTaskConfig --> BaseTask
    MutationTaskConfig --> MutationTask
    
    subgraph "Core Components"
        Gencode["Gencode<br/>Gene annotation system"]
        InferenceDataset["InferenceDataset<br/>Prediction data loading"]
        Metadata["Metadata<br/>CSV-based metadata"]
    end
    
    BaseTask --> Gencode
    MutationTask --> InferenceDataset
    BaseTask --> Metadata
```

**Sources:** [get_model/task.py:13-28]()

### Configuration Structure

The task system uses dataclass-based configuration that integrates with the broader Hydra configuration system:

| Configuration Class | Purpose | Required Fields |
|---------------------|---------|----------------|
| `BaseTaskConfig` | Base task configuration | `model`, `metadata` |
| `MutationTaskConfig` | Mutation analysis setup | Inherits base + `mutation_file` |
| `PeakInactivationTaskConfig` | Peak analysis setup | Inherits base + `peak_file` |

**Sources:** [get_model/task.py:13-27]()

## Mutation Effect Analysis

The `MutationTask` class provides the core functionality for analyzing how genetic mutations affect gene expression predictions.

### Mutation Analysis Workflow

```mermaid
flowchart TD
    MutationFile["mutation_file<br/>CSV with variant definitions"]
    Metadata["metadata<br/>Gene/region annotations"]
    
    MutationTask["MutationTask<br/>Primary analysis class"]
    
    WTDataloader["wt_dataloader()<br/>Wild-type data loading"]
    MutDataloader["mut_dataloader()<br/>Mutant data loading"]
    
    InferenceDataset1["InferenceDataset<br/>Standard genomic regions"]
    InferenceDataset2["InferenceDataset<br/>Mutated genomic regions"]
    
    PredictMethod["predict()<br/>Batch prediction execution"]
    
    WTPredictions["wt_predictions<br/>Baseline expression levels"]
    MutPredictions["mut_predictions<br/>Variant effect predictions"]
    
    MutationFile --> MutationTask
    Metadata --> MutationTask
    
    MutationTask --> WTDataloader
    MutationTask --> MutDataloader
    
    WTDataloader --> InferenceDataset1
    MutDataloader --> InferenceDataset2
    
    InferenceDataset1 --> PredictMethod
    InferenceDataset2 --> PredictMethod
    
    PredictMethod --> WTPredictions
    PredictMethod --> MutPredictions
```

**Sources:** [get_model/task.py:46-88]()

### Implementation Details

The mutation analysis system creates paired dataloaders for comparing wild-type and mutant predictions:

#### Wild-Type Dataloader
The wild-type dataloader loads standard genomic regions without mutations:
- Uses the base `InferenceDataset` configuration from the lightning module
- Applies reverse complement collation for data augmentation
- Processes single-region batches for precise comparison

**Sources:** [get_model/task.py:55-60]()

#### Mutant Dataloader  
The mutant dataloader incorporates genetic variants into the analysis:
- Extends `InferenceDataset` with mutation information and gencode annotations
- Passes the mutation dataframe to enable variant-aware sequence generation
- Maintains identical batch processing for fair comparison

**Sources:** [get_model/task.py:62-69]()

#### Prediction Execution
The prediction method executes inference on both wild-type and mutant datasets:
- Sets the model to evaluation mode to disable dropout and batch normalization updates
- Uses gradient-free inference with `torch.no_grad()` for computational efficiency  
- Stores paired predictions for downstream comparative analysis

**Sources:** [get_model/task.py:71-85]()

## Integration with Model System

The interpretation system integrates with the broader GET model architecture through several key interfaces:

### Lightning Module Integration

```mermaid
graph LR
    subgraph "Lightning Framework"
        LitModel["LitModel<br/>Training/inference wrapper"]
        DatasetConfig["dataset_config<br/>Data loading parameters"]
        ModelInstance["model<br/>GET transformer instance"]
    end
    
    subgraph "Interpretation System"
        MutationTask1["MutationTask<br/>Analysis coordinator"]
        WTDataloader1["wt_dataloader()<br/>Baseline data"]
        MutDataloader1["mut_dataloader()<br/>Variant data"]
    end
    
    LitModel --> DatasetConfig
    LitModel --> ModelInstance
    
    DatasetConfig --> WTDataloader1
    DatasetConfig --> MutDataloader1
    ModelInstance --> MutationTask1
    
    MutationTask1 --> WTDataloader1
    MutationTask1 --> MutDataloader1
```

The interpretation system leverages the lightning module's configuration and model instance:
- Extracts dataset configuration parameters for consistent data loading
- Uses the trained model instance for prediction without modification
- Maintains compatibility with different model architectures and checkpoints

**Sources:** [get_model/task.py:55-82]()

### Dataset System Integration

The interpretation framework builds on the existing dataset infrastructure:
- Extends `InferenceDataset` for mutation-aware sequence generation
- Uses the established collation functions for batch processing
- Leverages Gencode integration for gene annotation and coordinate mapping

**Sources:** [get_model/task.py:10, 56, 64]()

## Peak Inactivation Analysis

The system includes configuration support for peak inactivation studies, though the implementation details are not fully exposed in the provided files. This analysis type focuses on understanding the contribution of specific regulatory peaks to gene expression predictions by systematically removing or masking peak regions.

**Sources:** [get_model/task.py:24-26]()

## Extension Points

The task framework provides a foundation for implementing additional interpretation methods:

### Abstract Methods
The `BaseTask` class defines abstract methods that can be extended:
- `predict()`: Core prediction logic for the specific analysis type
- `plot()`: Visualization and results presentation

### Configuration Extension
New interpretation tasks can extend the configuration hierarchy:
- Inherit from `BaseTaskConfig` for basic functionality
- Add task-specific parameters as dataclass fields
- Integrate with the Hydra configuration system

**Sources:** [get_model/task.py:29-44]()

---