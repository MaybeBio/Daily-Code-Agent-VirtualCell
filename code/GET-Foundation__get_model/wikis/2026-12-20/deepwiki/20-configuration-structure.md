# Configuration Structure

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/machine/pc.yaml](get_model/config/machine/pc.yaml)

</details>



This document describes the hierarchical configuration system used throughout the GET model codebase, built on the Hydra framework. The configuration structure provides a flexible, composable system for managing model parameters, training settings, dataset configurations, and machine-specific settings.

For specific model configuration options, see [Model Configuration](#6.2). For training-specific parameters and optimization settings, see [Training Configuration](#6.3).

## Purpose and Scope

The GET model uses Hydra for configuration management, enabling:
- Hierarchical composition of configuration files
- Runtime parameter overrides via command line
- Environment-specific configuration management
- Reproducible experiment configuration
- Type validation and structured configuration objects

## Configuration Hierarchy

The configuration system follows a hierarchical structure where base configurations can be composed and overridden by more specific configurations. This allows for flexible experimentation while maintaining consistent defaults.

### Configuration File Organization

```mermaid
graph TD
    ConfigRoot["get_model/config/"]
    
    ConfigRoot --> ModelConfigs["model/"]
    ConfigRoot --> DatasetConfigs["dataset/"] 
    ConfigRoot --> TrainingConfigs["training/"]
    ConfigRoot --> MachineConfigs["machine/"]
    ConfigRoot --> BaseConfig["config.yaml"]
    
    ModelConfigs --> BaseModel["base_get_model.yaml"]
    ModelConfigs --> FineTuneModel["get_finetune.yaml"]
    ModelConfigs --> RegionModel["get_region.yaml"]
    ModelConfigs --> PretrainModel["get_pretrain.yaml"]
    
    DatasetConfigs --> RegionDataset["region_dataset.yaml"]
    DatasetConfigs --> MotifDataset["region_motif_dataset.yaml"]
    DatasetConfigs --> InferenceDataset["inference_dataset.yaml"]
    
    TrainingConfigs --> BaseTraining["base_training.yaml"]
    TrainingConfigs --> FineTuneTraining["finetune_training.yaml"]
    TrainingConfigs --> PretrainTraining["pretrain_training.yaml"]
    
    MachineConfigs --> PCConfig["pc.yaml"]
    MachineConfigs --> ClusterConfig["cluster.yaml"]
    MachineConfigs --> GPUConfig["gpu.yaml"]
```

Sources: [get_model/config/machine/pc.yaml:1-6]()

## Hydra Integration Architecture

The configuration system integrates with Hydra to provide structured configuration management throughout the codebase.

### Configuration Composition Flow

```mermaid
flowchart TD
    HydraCore["@hydra.main()"]
    BaseConfig["config.yaml"]
    
    HydraCore --> ConfigGroups["Hydra Config Groups"]
    
    ConfigGroups --> ModelGroup["model: base_get_model"]
    ConfigGroups --> DatasetGroup["dataset: region_motif_dataset"] 
    ConfigGroups --> TrainingGroup["training: base_training"]
    ConfigGroups --> MachineGroup["machine: pc"]
    
    ModelGroup --> ModelParams["Model Parameters"]
    DatasetGroup --> DatasetParams["Dataset Parameters"]
    TrainingGroup --> TrainingParams["Training Parameters"] 
    MachineGroup --> MachineParams["Machine Parameters"]
    
    ModelParams --> ComposedConfig["DictConfig Object"]
    DatasetParams --> ComposedConfig
    TrainingParams --> ComposedConfig
    MachineParams --> ComposedConfig
    
    ComposedConfig --> RunScripts["run_*.py Scripts"]
    ComposedConfig --> LitModel["LitModel Classes"]
    ComposedConfig --> DataModule["DataModule Classes"]
```

Sources: [get_model/config/machine/pc.yaml:1-6]()

## Configuration Categories

The configuration system is organized into four main categories, each handling different aspects of the system:

| Category | Purpose | Example Files | Key Parameters |
|----------|---------|---------------|----------------|
| **Model** | Architecture and model-specific settings | `base_get_model.yaml`, `get_finetune.yaml` | Layer dimensions, attention heads, pooling config |
| **Dataset** | Data loading and preprocessing | `region_motif_dataset.yaml`, `inference_dataset.yaml` | Batch size, augmentation, file paths |
| **Training** | Optimization and training parameters | `base_training.yaml`, `finetune_training.yaml` | Learning rate, epochs, loss functions |
| **Machine** | Environment and hardware settings | `pc.yaml`, `cluster.yaml` | Device count, workers, storage paths |

### Machine Configuration Structure

The machine configuration defines environment-specific parameters that vary across different deployment contexts:

```mermaid
graph LR
    MachineConfig["Machine Config"]
    
    MachineConfig --> DataPath["data_path"]
    MachineConfig --> CodebasePath["codebase"] 
    MachineConfig --> OutputDir["output_dir"]
    MachineConfig --> HardwareConfig["Hardware Config"]
    
    HardwareConfig --> NumDevices["num_devices"]
    HardwareConfig --> NumWorkers["num_workers"]
    HardwareConfig --> BatchSize["batch_size"]
    
    DataPath --> DataStorage["/path/to/genomic/data"]
    CodebasePath --> CodeStorage["/path/to/get_model/"]
    OutputDir --> ResultStorage["/path/to/results"]
```

Sources: [get_model/config/machine/pc.yaml:1-6]()

## Configuration Defaults and Overrides

### Default Configuration Parameters

The machine configuration provides essential path and hardware settings:

- **`data_path`**: Root directory for genomic datasets and preprocessed data
- **`codebase`**: Path to the GET model source code directory  
- **`output_dir`**: Directory for storing training outputs, checkpoints, and results
- **`num_devices`**: Number of GPU/TPU devices to use for training
- **`num_workers`**: Number of worker processes for data loading
- **`batch_size`**: Default batch size for training and inference

### Runtime Override Mechanisms

Hydra enables runtime configuration overrides through multiple mechanisms:

1. **Command Line Overrides**: Direct parameter modification at runtime
2. **Config Group Selection**: Switching between predefined configuration sets
3. **Multirun Support**: Running experiments with parameter sweeps
4. **Environment Variables**: Integration with system environment settings

Sources: [get_model/config/machine/pc.yaml:1-6]()

## Configuration Validation and Type Safety

The configuration system implements structured configuration objects that provide:

- **Type Validation**: Automatic validation of parameter types and ranges
- **Default Value Management**: Consistent default values across configuration files  
- **Documentation Integration**: Self-documenting configuration schemas
- **IDE Support**: Autocompletion and type checking during development

This structured approach ensures configuration consistency across different experimental setups and deployment environments while maintaining flexibility for research experimentation.

Sources: [get_model/config/machine/pc.yaml:1-6]()

---