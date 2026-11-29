# Configuration System

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [__pycache__/config.cpython-39.pyc](__pycache__/config.cpython-39.pyc)
- [config.py](config.py)
- [metrics.py](metrics.py)
- [tutorials/Perturbation/GenePerturbation.ipynb](tutorials/Perturbation/GenePerturbation.ipynb)

</details>



The CellFM Configuration System provides a flexible framework for customizing model parameters, training settings, and data processing options. This page explains the configuration parameters available in CellFM and how to use them to adapt the model for different tasks.

For information about the model architecture these configurations control, see [Model Components](#2.1). For details about training with these configurations, see [Training CellFM](#4).

## Configuration Classes

CellFM utilizes two main configuration classes defined in `config.py` to store model parameters and training settings:

```mermaid
classDiagram
    class "Config" {
        +float start_lr
        +float max_lr
        +float min_lr
        +int lora
        +float alpha
        +int nonz_len
        +int mask_len
        +int filt_len
        +float dropout
        +int enc_dims
        +int enc_nlayers
        +int enc_num_heads
        +float enc_dropout
        +float temp
        +float eps
        +bool recompute
        +float sim
        +bool add_zero
        +bool pad_zero
        +int label
        +int ttl_step
        +float ecs_threshold
        +bool ecs
    }
    
    class "Config_80M" {
        +float start_lr
        +float max_lr
        +float min_lr
        +int lora
        +float alpha
        +float factor
        +int nonz_len
        +int mask_len
        +float lamb
        +int nb_features
        +float dropout
        +int enc_dims
        +int enc_nlayers
        +int enc_num_heads
        +float enc_dropout
        +int dec_dims
        +int dec_nlayers
        +int dec_num_heads
        +float dec_dropout
        +float temp
        +float eps
        +bool recompute
        +float sim
        +bool add_zero
        +bool pad_zero
        +int label
        +int num_cls
        +int platforms
        +bool ecs
    }
```

Sources: [__pycache__/config.cpython-39.pyc:2-21]()

- **Config**: The standard configuration class used for most CellFM applications
- **Config_80M**: A specialized configuration for an 80M parameter version of the model with additional parameters for decoder architecture and platform-specific settings

## Configuration Parameters

The configuration parameters can be grouped into several categories:

### Learning Rate Parameters

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| `start_lr` | Initial learning rate | 1e-7 |
| `max_lr` | Maximum learning rate | 1e-6 |
| `min_lr` | Minimum learning rate | 1e-6 |

Sources: [__pycache__/config.cpython-39.pyc:3-5]()

### Model Architecture Parameters

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| `enc_dims` | Dimensionality of encoder | 512 |
| `enc_nlayers` | Number of encoder layers | 8 |
| `enc_num_heads` | Number of attention heads in encoder | 8 |
| `enc_dropout` | Dropout rate in encoder | 0.1 |
| `dec_dims` | Dimensionality of decoder (Config_80M only) | 512 |
| `dec_nlayers` | Number of decoder layers (Config_80M only) | 4 |
| `dec_num_heads` | Number of attention heads in decoder (Config_80M only) | 8 |
| `dec_dropout` | Dropout rate in decoder (Config_80M only) | 0.1 |

Sources: [__pycache__/config.cpython-39.pyc:11-14](), [__pycache__/config.cpython-39.pyc:16-19]()

### Data Processing Parameters

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| `nonz_len` | Length of non-zero elements | 1000 |
| `mask_len` | Length of mask | 0.2 |
| `filt_len` | Length of filter | 500 |
| `add_zero` | Whether to add zero elements | False |
| `pad_zero` | Whether to pad with zeros | True |

Sources: [__pycache__/config.cpython-39.pyc:7-9](), [__pycache__/config.cpython-39.pyc:20-21]()

### LoRA Parameters

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| `lora` | LoRA rank (0 means not using LoRA) | 0 |
| `alpha` | LoRA scaling factor | 16 |

Sources: [__pycache__/config.cpython-39.pyc:6]()

### Other Parameters

| Parameter | Description | Default Value |
|-----------|-------------|---------------|
| `dropout` | General dropout rate | 0.1 |
| `temp` | Temperature parameter | 0.01 |
| `eps` | Epsilon for numerical stability | 1e-2 |
| `recompute` | Whether to use gradient checkpointing | True |
| `sim` | Similarity threshold | 0.8 |
| `label` | Label processing parameter | 1000 |
| `ttl_step` | Total training steps | 10000 |
| `ecs` | Whether to use early cell stopping | False |
| `ecs_threshold` | Threshold for early cell stopping | 0.2 |

Sources: [__pycache__/config.cpython-39.pyc:10](), [__pycache__/config.cpython-39.pyc:15-24]()

## Configuration Flow in CellFM

The following diagram illustrates how configuration parameters flow through the CellFM system:

```mermaid
flowchart TD
    subgraph "Configuration Sources"
        Config["Config Class<br>(config.py)"]
        CLI["Command Line<br>Arguments"]
    end
    
    subgraph "Configuration Flow"
        Config --> |"Default values"| ModelConfig["Model Configuration"]
        CLI --> |"Override defaults"| ModelConfig
        ModelConfig --> DataProc["Data Processing"]
        ModelConfig --> ModelArch["Model Architecture"]
        ModelConfig --> TrainParams["Training Parameters"]
    end
    
    subgraph "Components Using Configuration"
        DataProc --> |"Controls preprocessing"| SCrna["SCrna Dataset Class"]
        ModelArch --> |"Defines model structure"| CellFM["CellFM Model"]
        TrainParams --> |"Controls training process"| Train["train.py"]
    end
```

Sources: [readme.md:49-63](), [__pycache__/config.cpython-39.pyc:2-24]()

## Command-Line Configuration

When training CellFM, several command-line arguments can be used to customize the configuration:

```mermaid
graph TD
    subgraph "Command Line Arguments"
        data["--data: Dataset name"]
        batch["--batch: Batch size"]
        epoch["--epoch: Number of epochs"]
        loadPretrain["--load_pretrain: Load pretrained weights"]
        fp16["--fp16: Use half-precision"]
        lora["--lora: LoRA rank for fine-tuning"]
        workpath["--workpath: Working directory path"]
    end
    
    subgraph "Example Command"
        cmd["python train.py --data HumanPBMC --batch 4 --epoch 5 --load_pretrain --lora 16"]
    end
    
    data & batch & epoch & loadPretrain & fp16 & lora & workpath --> cmd
```

Sources: [readme.md:49-63]()

### Command-Line Arguments

| Argument | Description | Default |
|----------|-------------|---------|
| `--data` | Dataset name. The dataset should be located in `/DIR/TO/WORKSPACE/datasets` | Required |
| `--batch` | Batch size for training | Required |
| `--epoch` | Number of training epochs | Required |
| `--load_pretrain` | Flag to load pretrained CellFM weights | Optional |
| `--fp16` | Use half-precision (16-bit floating point) training | False |
| `--lora` | Use LoRA fine-tuning with specified rank (0 = no LoRA) | 0 |
| `--workpath` | Absolute directory path for workspace | Current directory |

Sources: [readme.md:56-63]()

## Configuration for Different Tasks

CellFM can be configured for various tasks through specific parameter settings:

### Single-Device Training

```shell
python train.py --data HumanPBMC --batch 4 --epoch 5 --load_pretrain
```

Sources: [readme.md:53]()

### Distributed Training

```shell
bash 1node_train.sh train 4 5 HumanPBMC
```

Sources: [readme.md:68]()

### Fine-Tuning with LoRA

```shell
python train.py --data HumanPBMC --batch 4 --epoch 5 --load_pretrain --lora 16
```

Sources: [readme.md:53](), [readme.md:61]()

## Task-Specific Configuration Patterns

Different CellFM applications require specific configuration patterns:

```mermaid
graph TD
    subgraph "Configuration Parameters"
        config["CellFM Configuration"]
    end
    
    subgraph "Application-Specific Settings"
        cellAnnotation["Cell Annotation<br>- lora: 16-32<br>- nonz_len: 1000<br>- enc_layers: 8"]
        genePrediction["Gene Function Prediction<br>- mask_len: 0.2<br>- sim: 0.8<br>- label: specific to gene functions"]
        batchCorrection["Batch Effect Correction<br>- alpha: 16<br>- add_zero: False<br>- pad_zero: True"]
        perturbation["Gene Perturbation<br>- enc_dropout: 0.1<br>- temp: 0.01<br>- ttl_step: adjusted based on dataset"]
    end
    
    config --> cellAnnotation
    config --> genePrediction
    config --> batchCorrection
    config --> perturbation
```

Sources: [readme.md:75-95](), [__pycache__/config.cpython-39.pyc:2-24]()

## Summary

The CellFM Configuration System provides a flexible framework for customizing the model for different tasks. The configuration parameters control model architecture, training process, and data processing. Users can modify configurations through the Config classes or command-line arguments when training the model.

To apply CellFM to specific tasks:

1. Select appropriate configuration parameters based on the task requirements
2. Use command-line arguments to override default values
3. For fine-tuning, consider using LoRA with an appropriate rank to balance performance and computational efficiency

For task-specific tutorials on using these configurations, refer to the [Tutorials](#7) section.

---