# Dataset Configuration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/fetal_region.yaml](get_model/config/fetal_region.yaml)
- [get_model/config/machine/pc.yaml](get_model/config/machine/pc.yaml)

</details>



## Purpose and Scope

This document explains how to configure datasets in the GET Model framework. The dataset configuration controls how genomic data is loaded, processed, and sampled for model training and inference. This includes specifying data sources, filtering criteria, and preprocessing parameters.

For information about the dataset implementation details, see [RegionMotifDataset](#3.1) and [Data Collation and Processing](#3.2).

## Configuration System Overview

Dataset configurations in GET Model are defined using YAML files within the hierarchical Hydra configuration system. These configuration files specify all parameters needed for dataset creation and processing.

```mermaid
graph TD
    subgraph "Configuration Hierarchy"
        BaseConfig[["base_region_config.yaml"]] --> SpecificConfig[["fetal_region.yaml"]]
        MachineConfig[["machine/pc_region_v1.yaml"]] --> SpecificConfig
        ModelConfig[["model/GETRegionFinetune.yaml"]] --> SpecificConfig
        FinetuneConfig[["finetune/v1_finetune.yaml"]] --> SpecificConfig
    end
    
    subgraph "Dataset System"
        DSConfig["dataset: configuration"] --> DatasetClass["RegionMotifDataset"]
        DatasetClass --> DataLoader["PyTorch DataLoader"]
    end
    
    SpecificConfig --> DSConfig
```

Sources: [get_model/config/fetal_region.yaml:1-6]()

## Key Dataset Configuration Parameters

Dataset configuration parameters control data sources, filtering criteria, and processing options. Below are the core parameters used to configure datasets:

| Parameter | Description | Example Value |
|-----------|-------------|---------------|
| `root` | Base directory for dataset files | `${machine.data_path}` |
| `metadata_path` | Path to metadata file defining cell types | `'cell_type_align.txt'` |
| `assembly` | Genome assembly version | `"hg19"` |
| `data_type` | Type of dataset | `'fetal'` |
| `num_region_per_sample` | Number of regions per sample | `200` |
| `sampling_step` | Step size for sampling | `100` |
| `leave_out_celltypes` | Cell types to exclude | `'Astrocytes'` |
| `leave_out_chromosomes` | Chromosomes to exclude | `null` |
| `quantitative_atac` | Whether to use quantitative ATAC-seq data | `true` |
| `transform` | Transformations to apply to data | `null` |

Sources: [get_model/config/fetal_region.yaml:8-19]()

## Configuration File Structure

The dataset configuration is part of a larger configuration file that defines the entire experiment. The following diagram shows how dataset configuration relates to other configuration sections:

```mermaid
classDiagram
    class ConfigFile {
        defaults: list
        assembly: string
        dataset: DatasetConfig
        training: TrainingConfig
        optimizer: OptimizerConfig
        run: RunConfig
        task: TaskConfig
        machine: MachineConfig
        finetune: FinetuneConfig
    }
    
    class DatasetConfig {
        root: string
        metadata_path: string
        num_region_per_sample: int
        transform: any
        data_type: string
        leave_out_celltypes: string
        leave_out_chromosomes: any
        quantitative_atac: bool
        sampling_step: int
    }
    
    class MachineConfig {
        data_path: string
        codebase: string
        output_dir: string
        num_devices: int
        num_workers: int
        batch_size: int
    }
    
    ConfigFile -- DatasetConfig: contains
    ConfigFile -- MachineConfig: contains
```

Sources: [get_model/config/fetal_region.yaml:1-57](), [get_model/config/machine/pc.yaml:1-6]()

## Configuration Inheritance

GET Model uses a hierarchical configuration system based on Hydra, which allows inheritance and overriding of configuration parameters. The `defaults` section in a configuration file defines the base configurations that are imported.

```mermaid
flowchart TD
    subgraph "Configuration Inheritance"
        base["base_region_config.yaml"] -->|inherited by| specific["fetal_region.yaml"]
        specific -->|overrides| base
    end
    
    subgraph "Machine-specific Config"
        machine["machine/pc_region_v1.yaml"] -->|imported by| specific
    end
    
    subgraph "Model-specific Config"
        model["model/GETRegionFinetune.yaml"] -->|imported by| specific
    end
    
    subgraph "Runtime System"
        specific -->|used by| runtime["GET Model Runtime"]
    end
```

Sources: [get_model/config/fetal_region.yaml:1-6]()

## Machine Configuration

Machine-specific configuration parameters are defined in separate files and referenced in the dataset configuration. These parameters include:

1. `data_path`: Base directory for data
2. `num_workers`: Number of data loading worker processes
3. `batch_size`: Batch size for data loading

```yaml
# Example machine configuration
data_path: "/home/xf2217/Projects/get_data/"
codebase: "/home/xf2217/Projects/get_model/"
output_dir: "/home/xf2217/output"
num_devices: 1
num_workers: 2
batch_size: 8
```

The machine configuration is typically referenced in the dataset configuration using variable interpolation:

```yaml
dataset:
    root: ${machine.data_path}
    # other parameters...
```

Sources: [get_model/config/machine/pc.yaml:1-6](), [get_model/config/fetal_region.yaml:10-11]()

## Data Filtering Options

GET Model provides several options for filtering data during dataset configuration:

### Cell Type Filtering

You can exclude specific cell types from the dataset:

```yaml
dataset:
    leave_out_celltypes: 'Astrocytes'
```

This will exclude all samples with the specified cell type from the dataset.

### Chromosome Filtering

You can exclude specific chromosomes from the dataset:

```yaml
dataset:
    leave_out_chromosomes: null  # No chromosomes excluded
    # Alternative: leave_out_chromosomes: ['chr1', 'chr2']
```

Sources: [get_model/config/fetal_region.yaml:16-17]()

## Data Sampling Parameters

The dataset configuration includes parameters that control how genomic regions are sampled:

```mermaid
graph LR
    subgraph "Sampling Configuration"
        nrps["num_region_per_sample: 200"] -->|determines| RegionsPerSample["Regions per sample"]
        ss["sampling_step: 100"] -->|determines| StepSize["Sampling step size"]
    end
    
    subgraph "RegionMotifDataset"
        RegionsPerSample -->|controls| Sampling["Region sampling logic"]
        StepSize -->|controls| Sampling
        Sampling -->|outputs| Batch["Batch of genomic regions"]
    end
```

- `num_region_per_sample`: Controls how many genomic regions are sampled per data sample
- `sampling_step`: Controls the step size for sampling regions

Sources: [get_model/config/fetal_region.yaml:13-19]()

## Complete Example Configuration

Below is a complete example of a dataset configuration for fetal brain cell type data:

```yaml
# Main configuration file
assembly: "hg19"  # Genome assembly version

dataset:
    root: ${machine.data_path}  # Root data directory (referenced from machine config)
    metadata_path: 'cell_type_align.txt'  # Cell type metadata file
    num_region_per_sample: 200  # Number of regions per sample
    transform: null  # No data transformations
    data_type: 'fetal'  # Dataset type
    leave_out_celltypes: 'Astrocytes'  # Exclude Astrocyte cell type
    leave_out_chromosomes: null  # Include all chromosomes
    quantitative_atac: true  # Use quantitative ATAC-seq data
    sampling_step: 100  # Step size for sampling
```

Sources: [get_model/config/fetal_region.yaml:8-19]()

## Configuration Flow in GET Model

The following diagram illustrates how dataset configuration flows through the GET Model system:

```mermaid
flowchart LR
    subgraph "Configuration"
        YC["YAML Configs:\n- fetal_region.yaml\n- base_region_config.yaml\n- machine configs"]
        HC["Hydra Config System"]
    end
    
    subgraph "Dataset System"
        DM["DataModule"]
        RMD["RegionMotifDataset"]
        CL["Collate Function"]
    end
    
    subgraph "Training System"
        TR["Lightning Trainer"]
    end
    
    YC -->|loaded by| HC
    HC -->|configures| DM
    DM -->|creates| RMD
    RMD -->|uses| CL
    DM -->|provides data to| TR
```

Sources: [get_model/config/fetal_region.yaml:1-57]()

## Integration with Training Configuration

Dataset configuration parameters interact with training configuration parameters to determine how data is processed during training:

| Dataset Parameter | Related Training Parameter | Effect |
|-------------------|---------------------------|--------|
| `num_region_per_sample` | `batch_size` | Determines memory usage |
| `transform` | `use_fp16` | Affects data precision |
| `sampling_step` | `accumulate_grad_batches` | Affects training dynamics |

Sources: [get_model/config/fetal_region.yaml:10-33]()

## Best Practices for Dataset Configuration

1. **Use machine-specific configurations**: Separate machine-specific parameters (paths, device counts) from dataset parameters.
   
2. **Leverage configuration inheritance**: Use the `defaults` section to inherit from base configurations.
   
3. **Use environment variables**: When appropriate, use environment variables for paths that might change between environments.
   
4. **Document dataset parameters**: Comment your configuration files to explain the purpose of unusual parameters.

5. **Start with existing templates**: Modify existing configuration files rather than creating them from scratch.

6. **Test configurations**: Verify that your configuration works with a small subset of data before running full experiments.

## Related Configuration Files

For more complex configurations, you may need to reference or modify several related configuration files:

1. Base region configuration (`base_region_config.yaml`)
2. Machine-specific configuration (`machine/pc_region_v1.yaml`)
3. Model-specific configuration (`model/GETRegionFinetune.yaml`)
4. Finetune-specific configuration (`finetune/v1_finetune.yaml`)

Sources: [get_model/config/fetal_region.yaml:1-6]()

## Summary

Dataset configuration in GET Model controls all aspects of how genomic data is loaded, filtered, and processed for model training and inference. The hierarchical configuration system based on Hydra allows for flexible and modular configuration management, with inheritance and overriding capabilities. Key dataset parameters include data sources, sampling parameters, and filtering options.

---