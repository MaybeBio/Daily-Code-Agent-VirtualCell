# Model Configuration

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [get_model/config/fetal_region.yaml](get_model/config/fetal_region.yaml)
- [get_model/config/model/GETRegionFinetune.yaml](get_model/config/model/GETRegionFinetune.yaml)
- [get_model/config/model/GETRegionFinetuneHiC.yaml](get_model/config/model/GETRegionFinetuneHiC.yaml)
- [get_model/config/model/GETRegionPretrain.yaml](get_model/config/model/GETRegionPretrain.yaml)
- [get_model/model/motif.py](get_model/model/motif.py)

</details>



## Purpose and Scope

This document details the model configuration system for the GET (Genomic Expression Transformer) Model. Model configuration defines the architecture, parameters, and behavior of the neural network models used in the system. For information about the overall configuration structure, see [Configuration Structure](#6.1). For training-specific configurations, see [Training Configuration](#6.3).

## Model Configuration Overview

Model configuration in the GET Model system is managed through YAML files that define model architectures, parameters, components, loss functions, and metrics. These configurations are organized hierarchically and processed using Hydra.

```mermaid
graph TD
    subgraph "Model Configuration Structure"
        BaseConfig["Base Configuration"] --> ModelTarget["Model Target Class"]
        BaseConfig --> ModelParams["Model Parameters"]
        ModelParams --> CommonParams["Common Parameters"]
        ModelParams --> ArchParams["Architecture Parameters"]
        BaseConfig --> Components["Component Configurations"]
        Components --> RegionEmbed["RegionEmbed Configuration"]
        Components --> Encoder["Encoder Configuration"]
        Components --> Heads["Task-Specific Heads"]
        BaseConfig --> Loss["Loss Configuration"]
        BaseConfig --> Metrics["Metrics Configuration"]
    end
```

Sources: [get_model/config/model/GETRegionFinetune.yaml](), [get_model/config/model/GETRegionPretrain.yaml](), [get_model/config/model/GETRegionFinetuneHiC.yaml]()

## Configuration Structure

### Basic Structure

All model configurations follow a standard structure:

```yaml
model:
  _target_: get_model.model.model.ModelClassName
  cfg:
    # Common model parameters
    num_regions: 900
    num_motif: 283
    embed_dim: 768
    # ...
    
    # Component configurations
    region_embed:
      # RegionEmbed parameters
    encoder:
      # Encoder parameters
    head_*:
      # Task-specific head parameters
    
    # Loss and metrics
    loss:
      # Loss configuration
    metrics:
      # Metrics configuration
```

Sources: [get_model/config/model/GETRegionFinetune.yaml:1-44]()

### Model Target

The `_target_` field specifies the fully qualified class name of the model implementation. The system instantiates this class and passes the configuration parameters to it.

```mermaid
classDiagram
    class BaseGETModel
    BaseGETModel <|-- GETRegionPretrain
    BaseGETModel <|-- GETRegionFinetune
    GETRegionFinetune <|-- GETRegionFinetuneHiC
    GETRegionFinetune <|-- GETRegionFinetuneATAC

    class ConfigurationSystem {
      +loads_yaml_config()
      +instantiates_model()
    }
    
    ConfigurationSystem --> GETRegionPretrain: Creates
    ConfigurationSystem --> GETRegionFinetune: Creates
    ConfigurationSystem --> GETRegionFinetuneHiC: Creates
```

Sources: [get_model/config/model/GETRegionFinetune.yaml:2](), [get_model/config/model/GETRegionPretrain.yaml:2](), [get_model/config/model/GETRegionFinetuneHiC.yaml:2]()

## Common Model Parameters

All model configurations share several common parameters:

| Parameter | Description | Typical Values | Notes |
|-----------|-------------|----------------|-------|
| `num_regions` | Number of genomic regions | 900 | Defines sequence length for region-based models |
| `num_motif` | Number of motif features | 283 | Corresponds to transcription factor binding motifs |
| `embed_dim` | Embedding dimension | 768 | Hidden size for transformer layers |
| `num_layers` | Number of transformer layers | 12 | Depth of the transformer encoder |
| `num_heads` | Number of attention heads | 12 | Multi-head attention configuration |
| `dropout` | Dropout rate | 0.1 | Applied as drop_path_rate in encoder |
| `output_dim` | Output dimension | Varies | Task-specific: 2 (expression), 1 (Hi-C), 283 (pretrain) |
| `flash_attn` | Whether to use Flash Attention | `false` | Memory-efficient attention implementation |
| `pool_method` | Pooling method | `"mean"` | Region-level pooling strategy |

Sources: [get_model/config/model/GETRegionFinetune.yaml:4-13](), [get_model/config/model/GETRegionPretrain.yaml:4-13](), [get_model/config/model/GETRegionFinetuneHiC.yaml:4-13](), [get_model/model/motif.py:39-42]()

## Component Configurations

Each model is composed of several components, each with its own configuration section.

### RegionEmbed Configuration

The RegionEmbed component embeds genomic regions into continuous vector representations:

```yaml
region_embed:
  num_regions: ${model.cfg.num_regions}
  num_features: ${model.cfg.num_motif} 
  embed_dim: ${model.cfg.embed_dim}
```

Note the use of variable references (`${...}`) to maintain consistency across the configuration.

Sources: [get_model/config/model/GETRegionFinetune.yaml:13-16](), [get_model/config/model/GETRegionFinetuneHiC.yaml:13-16](), [get_model/config/model/GETRegionPretrain.yaml:13-15]()

### Encoder Configuration

The Encoder component is based on the Transformer architecture:

```yaml
encoder:
  num_heads: ${model.cfg.num_heads}
  embed_dim: ${model.cfg.embed_dim}
  num_layers: ${model.cfg.num_layers}
  drop_path_rate: ${model.cfg.dropout}
  drop_rate: 0
  attn_drop_rate: 0
  use_mean_pooling: false
  flash_attn: ${model.cfg.flash_attn}
```

Sources: [get_model/config/model/GETRegionFinetune.yaml:17-25](), [get_model/config/model/GETRegionFinetuneHiC.yaml:17-25](), [get_model/config/model/GETRegionPretrain.yaml:16-24]()

### Task-specific Heads

Different models have different task-specific heads:

#### Expression Head (GETRegionFinetune)

```yaml
head_exp:
  embed_dim: ${model.cfg.embed_dim}
  output_dim: ${model.cfg.output_dim}
  use_atac: false
```

Sources: [get_model/config/model/GETRegionFinetune.yaml:26-29]()

#### Hi-C Head (GETRegionFinetuneHiC)

```yaml
head_hic:
  embed_dim: ${model.cfg.embed_dim}
  hidden_dim: 8
  output_dim: ${model.cfg.output_dim}
```

Sources: [get_model/config/model/GETRegionFinetuneHiC.yaml:26-29]()

#### Mask Head (GETRegionPretrain)

```yaml
head_mask:
  in_features: ${model.cfg.embed_dim}
  out_features: ${model.cfg.output_dim}
```

Sources: [get_model/config/model/GETRegionPretrain.yaml:25-27]()

### Mask Token Configuration

All models include a mask token configuration for masked modeling:

```yaml
mask_token:
  embed_dim: ${model.cfg.embed_dim}
  std: 0.02
```

Sources: [get_model/config/model/GETRegionFinetune.yaml:31-33](), [get_model/config/model/GETRegionFinetuneHiC.yaml:31-33](), [get_model/config/model/GETRegionPretrain.yaml:28-30]()

## Loss and Metrics Configuration

### Loss Configuration

The loss configuration defines the loss functions used for training:

```yaml
loss:
  components:
    exp:  # or other task name
      _target_: torch.nn.PoissonNLLLoss  # or other loss function
      reduction: "mean"
      log_input: False
  weights:
    exp: 1.0  # weight for this loss component
```

Each model type uses different loss functions appropriate for its task:
- GETRegionFinetune: PoissonNLLLoss for expression prediction
- GETRegionFinetuneHiC: MSELoss for Hi-C prediction
- GETRegionPretrain: MSELoss for masked modeling

Sources: [get_model/config/model/GETRegionFinetune.yaml:34-41](), [get_model/config/model/GETRegionFinetuneHiC.yaml:34-40](), [get_model/config/model/GETRegionPretrain.yaml:31-37]()

### Metrics Configuration

The metrics configuration defines the evaluation metrics:

```yaml
metrics:
  components:
    exp:  # or other task name
      - "pearson"
      - "spearman"
      - "r2"
```

Each model type uses appropriate metrics for its task:
- GETRegionFinetune: pearson, spearman, r2 for expression prediction
- GETRegionFinetuneHiC: pearson, spearman, r2 for Hi-C prediction
- GETRegionPretrain: pearson, mse, r2 for masked modeling

Sources: [get_model/config/model/GETRegionFinetune.yaml:42-44](), [get_model/config/model/GETRegionFinetuneHiC.yaml:41-43](), [get_model/config/model/GETRegionPretrain.yaml:38-40]()

## Model Configuration Inheritance

Configurations can inherit from base configurations and override specific parameters. This hierarchy is managed through Hydra's defaults list:

```mermaid
flowchart TD
    subgraph "Configuration Inheritance"
        Base["Base Configuration"]
        Region["Base Region Configuration"]
        Pretrain["GETRegionPretrain"]
        Finetune["GETRegionFinetune"]
        FinetuneHiC["GETRegionFinetuneHiC"]
        FinetuneATAC["GETRegionFinetuneATAC"]
        
        Base --> Region
        Region --> Pretrain
        Region --> Finetune
        Finetune --> FinetuneHiC
        Finetune --> FinetuneATAC
    end
```

For example, the `fetal_region.yaml` configuration inherits from several base configurations:

```yaml
defaults:
  - base_region_config
  - model/GETRegionFinetune@_here_
  - finetune/v1_finetune@finetune
  - machine/pc_region_v1
  - _self_
```

Sources: [get_model/config/fetal_region.yaml:1-6]()

## Integration with Experimental Configuration

Model configurations are combined with dataset, training, and machine configurations to form complete experimental configurations:

```mermaid
flowchart LR
    subgraph "Complete Configuration"
        MC["Model Configuration"]
        DC["Dataset Configuration"]
        TC["Training Configuration"]
        OC["Optimizer Configuration"]
        FC["Finetune Configuration"]
        MAC["Machine Configuration"]
        
        MC --> EC["Experimental Configuration"]
        DC --> EC
        TC --> EC
        OC --> EC
        FC --> EC
        MAC --> EC
    end
```

For example, the `fetal_region.yaml` configuration includes:
- Model configuration
- Dataset configuration
- Training configuration
- Optimizer configuration
- Fine-tuning configuration
- Machine-specific configuration

Sources: [get_model/config/fetal_region.yaml]()

## Model Configuration Components Relationship

```mermaid
classDiagram
    class ModelConfiguration {
        +_target_
        +cfg
    }
    
    class ConfigParameters {
        +num_regions
        +num_motif
        +embed_dim
        +num_layers
        +num_heads
        +dropout
        +output_dim
        +flash_attn
        +pool_method
    }
    
    class RegionEmbedConfig {
        +num_regions
        +num_features
        +embed_dim
    }
    
    class EncoderConfig {
        +num_heads
        +embed_dim
        +num_layers
        +drop_path_rate
        +drop_rate
        +attn_drop_rate
        +use_mean_pooling
        +flash_attn
    }
    
    class HeadConfig {
        +embed_dim
        +output_dim
    }
    
    class LossConfig {
        +components
        +weights
    }
    
    class MetricsConfig {
        +components
    }
    
    ModelConfiguration o-- ConfigParameters
    ConfigParameters o-- RegionEmbedConfig
    ConfigParameters o-- EncoderConfig
    ConfigParameters o-- HeadConfig
    ConfigParameters o-- LossConfig
    ConfigParameters o-- MetricsConfig
```

Sources: [get_model/config/model/GETRegionFinetune.yaml](), [get_model/config/model/GETRegionPretrain.yaml](), [get_model/config/model/GETRegionFinetuneHiC.yaml]()

## Conclusion

The model configuration system in the GET Model provides a flexible, hierarchical approach to defining model architectures, parameters, and behaviors. By using YAML files and Hydra's configuration system, different model variants can be easily created and modified while maintaining consistency across related parameters.

---