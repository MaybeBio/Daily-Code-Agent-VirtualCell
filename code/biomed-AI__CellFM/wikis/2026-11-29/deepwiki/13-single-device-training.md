# Single-Device Training

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/model.png](figures/model.png)
- [readme.md](readme.md)

</details>



This page covers training CellFM models on a single computational device using the `train.py` script. Single-device training is suitable for smaller datasets, fine-tuning scenarios, or when distributed computing resources are not available. For large-scale distributed training across multiple devices, see [Distributed Training](#4.2). For information about LoRA fine-tuning parameters, see [LoRA Fine-tuning](#2.4).

## Training Script Overview

The primary entry point for single-device training is the `train.py` script, which provides a command-line interface for training or fine-tuning CellFM models. This script handles data loading, model initialization, training loop execution, and checkpoint management.

### Single-Device Training Workflow

```mermaid
flowchart TD
    A["Command Line Invocation<br/>python train.py"] --> B["Argument Parsing<br/>--data, --batch, --epoch, etc."]
    B --> C["Configuration Setup<br/>Config/Config_80M classes"]
    C --> D{"Load Pre-trained?<br/>--load_pretrain flag"}
    D -->|Yes| E["Load Pre-trained Weights<br/>from Hugging Face"]
    D -->|No| F["Initialize from Scratch<br/>Random initialization"]
    E --> G["Dataset Loading<br/>h5/h5ad format"]
    F --> G
    G --> H["Data Preprocessing<br/>SCrna, Prepare classes"]
    H --> I{"LoRA Training?<br/>--lora flag"}
    I -->|Yes| J["Enable LoRA Adapters<br/>Low-rank fine-tuning"]
    I -->|No| K["Full Parameter Training<br/>Standard fine-tuning"]
    J --> L["Training Loop<br/>Single device execution"]
    K --> L
    L --> M["Loss Computation<br/>Task-specific losses"]
    M --> N["Gradient Update<br/>Optimizer step"]
    N --> O{"Epoch Complete?"}
    O -->|No| L
    O -->|Yes| P["Save Checkpoint<br/>Model state dict"]
    P --> Q["Training Complete"]
```

Sources: [readme.md:49-63]()

## Command-Line Arguments

The `train.py` script accepts several command-line arguments that control training behavior:

| Argument | Required | Description | Example |
|----------|----------|-------------|---------|
| `--data` | Yes | Dataset name (must be in workspace/datasets) | `HumanPBMC` |
| `--batch` | Yes | Batch size for training | `4` |
| `--epoch` | Yes | Number of training epochs | `5` |
| `--load_pretrain` | Optional | Load pre-trained CellFM weights | Flag only |
| `--fp16` | Optional | Enable half-precision training | Flag only |
| `--lora` | Optional | LoRA rank for low-rank adaptation | `8` |
| `--workpath` | Optional | Absolute path to workspace directory | `/path/to/workspace` |

### Example Usage

```bash
# Basic fine-tuning with pre-trained weights
python train.py --data HumanPBMC --batch 4 --epoch 5 --load_pretrain

# LoRA fine-tuning with half-precision
python train.py --data HumanPBMC --batch 4 --epoch 5 --load_pretrain --fp16 --lora 8

# Training from scratch with custom workspace
python train.py --data MyDataset --batch 2 --epoch 10 --workpath /custom/path
```

Sources: [readme.md:49-63]()

### Training Configuration Flow

```mermaid
flowchart LR
    A["Command Arguments"] --> B["train.py Argument Parser"]
    B --> C["Configuration Object<br/>Config or Config_80M"]
    C --> D["Model Initialization<br/>CellFM architecture"]
    C --> E["Dataset Setup<br/>GeneratorDataset"]
    C --> F["Optimizer Configuration<br/>Learning rate, schedule"]
    
    G["--load_pretrain"] --> H["Pre-trained Weights<br/>Hugging Face Hub"]
    H --> D
    
    I["--lora RANK"] --> J["LoRA Configuration<br/>Low-rank adapters"]
    J --> D
    
    K["--fp16"] --> L["Mixed Precision<br/>FP16 training"]
    L --> D
    
    M["--workpath PATH"] --> N["Workspace Directory<br/>datasets/, checkpoints/"]
    N --> E
```

Sources: [readme.md:49-63]()

## Data Requirements

Single-device training requires properly preprocessed datasets in specific formats:

### Dataset Structure
- **Location**: `{workpath}/datasets/{dataset_name}/`
- **Formats**: `.h5` or `.h5ad` files
- **Preprocessing**: Must be processed using the data preprocessing pipeline

### Expected Files
- Expression data in AnnData format
- Gene metadata and mappings
- Cell type annotations (for supervised tasks)
- Batch information (if applicable)

The dataset name specified with `--data` must correspond to a directory containing these preprocessed files.

Sources: [readme.md:45-46](), [readme.md:56]()

## Training Process

### Model Loading and Initialization

When `--load_pretrain` is specified, the script downloads and loads pre-trained CellFM weights from the Hugging Face model repository. Without this flag, the model initializes with random weights for training from scratch.

### LoRA Fine-tuning

The `--lora` parameter enables Low-Rank Adaptation fine-tuning:
- Freezes the backbone model parameters
- Adds trainable low-rank adaptation matrices
- Significantly reduces memory requirements
- Maintains competitive performance for downstream tasks

### Memory Optimization

The `--fp16` flag enables half-precision training:
- Reduces memory usage by approximately 50%
- Maintains numerical stability through automatic loss scaling
- Recommended for large models or limited GPU memory

Sources: [readme.md:59-62]()

## Monitoring and Output

### Training Progress
- Loss values printed per training step
- Validation metrics (if validation set provided)
- Memory usage statistics
- Training throughput metrics

### Checkpoint Management
- Model state dictionaries saved after each epoch
- Optimizer states preserved for training resumption
- Best model checkpoints based on validation performance
- Compatible with Hugging Face model format for easy sharing

### Log Files
Training logs include:
- Configuration parameters used
- Dataset statistics and preprocessing details
- Training loss curves and validation metrics
- Hardware utilization information
- Error messages and debugging information

The single-device training approach provides a straightforward way to experiment with CellFM on smaller scales before scaling to distributed training environments.

Sources: [readme.md:49-63]()

---