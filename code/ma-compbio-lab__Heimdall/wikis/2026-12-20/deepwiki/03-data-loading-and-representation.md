# Data Loading and Representation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/cell_representations.py](Heimdall/cell_representations.py)
- [Heimdall/datasets.py](Heimdall/datasets.py)
- [Heimdall/models/_setup.py](Heimdall/models/_setup.py)
- [Heimdall/samplers.py](Heimdall/samplers.py)
- [Heimdall/task.py](Heimdall/task.py)
- [Heimdall/utils.py](Heimdall/utils.py)

</details>



The **Data Loading and Representation** subsystem is responsible for transforming raw single-cell data (typically in `.h5ad` format) into structured, tokenized, and batched inputs suitable for deep learning models. This process involves gene ID normalization, expression binning, multi-task label preparation, and high-performance sampling for distributed training.

The core orchestrator of this process is the `CellRepresentation` class [Heimdall/cell_representations.py:49-69](), which manages the lifecycle of data from initial loading to the creation of PyTorch `DataLoader` objects.

## System Overview

The data pipeline follows a structured sequence:
1.  **Initialization**: Loading `AnnData` and normalizing gene identifiers to Ensembl IDs.
2.  **Tokenization Setup**: Configuring the three-layer tokenization system (Fg, Fe, Fc).
3.  **Task & Label Preparation**: Computing labels for one or more biological tasks (e.g., cell type annotation, spatial interaction).
4.  **Dataset Construction**: Wrapping the processed data in specialized PyTorch `Dataset` classes.
5.  **Sampling & Loading**: Using distributed-aware samplers to feed the training loop.

### Data Flow and Code Entities

The following diagram illustrates how high-level data concepts map to specific classes and files within the Heimdall codebase.

**Data Loading to Training Loop Flow**
```mermaid
graph TD
    subgraph "Natural Language Space"
        A["Raw .h5ad File"]
        B["Gene Normalization"]
        C["Expression Binning"]
        D["Multi-Task Labels"]
        E["Training Batches"]
    end

    subgraph "Code Entity Space"
        A1["AnnData Object"]
        B1["convert_to_ensembl_ids()"]
        C1["Fe (Feature Expression)"]
        D1["Tasklist / Task"]
        E1["DataLoader / Sampler"]
        
        CR["CellRepresentation"]
    end

    A --> A1
    B --> B1
    C --> C1
    D --> D1
    E --> E1

    A1 -.-> CR
    B1 -.-> CR
    C1 -.-> CR
    D1 -.-> CR
    E1 -.-> CR

    style CR stroke-width:4px
```
**Sources:** [Heimdall/cell_representations.py:69-107](), [Heimdall/utils.py:212-218]()

## Key Components

### CellRepresentation
The `CellRepresentation` class acts as the central hub for data management. It handles the `AnnData` object [Heimdall/cell_representations.py:88](), manages special tokens like `pad` and `mask` [Heimdall/cell_representations.py:41-47](), and orchestrates the setup of tokenizers and labels. It supports a multi-level caching mechanism to avoid redundant preprocessing across experiments [Heimdall/cell_representations.py:136-149]().

For details, see [CellRepresentation: Data Loading and Preprocessing](#2.1).

### Datasets and Tasks
Heimdall uses a flexible task system defined in `Heimdall/task.py`.
*   **Tasks**: Represent a specific biological objective (e.g., `SingleInstanceTask` for cell-level classification or `PairedInstanceTask` for cell-cell interactions) [Heimdall/task.py:167-204]().
*   **Datasets**: PyTorch wrappers (`SingleInstanceDataset`, `PairedInstanceDataset`) that bridge the `CellRepresentation` and the training loop [Heimdall/datasets.py:102-143]().

For details, see [Datasets, Tasks, and Samplers](#2.2).

### Samplers and Distributed Training
To handle massive single-cell atlases, Heimdall implements specialized samplers. The `PartitionedDistributedSampler` [Heimdall/samplers.py:11-49]() allows for training on datasets that are too large to fit in memory by partitioning them and loading segments dynamically across multiple GPU ranks via the `accelerate` library [Heimdall/cell_representations.py:14]().

For details, see [Datasets, Tasks, and Samplers](#2.2).

## Relationship to Tokenization

The data representation layer provides the raw materials for the tokenization system:
1.  **Fg (Gene Identity)**: Uses the normalized Ensembl IDs and gene names from `CellRepresentation` [Heimdall/cell_representations.py:189-196]().
2.  **Fe (Expression)**: Operates on the count matrix stored in the `adata` object [Heimdall/cell_representations.py:88]().
3.  **Fc (Cell Orchestration)**: Combines Fg and Fe outputs into the final "cell sentence" [Heimdall/cell_representations.py:22-24]().

**Entity Association Diagram**
```mermaid
graph LR
    subgraph "Heimdall/cell_representations.py"
        CR["CellRepresentation"]
        TL["Tasklist"]
    end

    subgraph "Heimdall/datasets.py"
        SID["SingleInstanceDataset"]
        PID["PairedInstanceDataset"]
    end

    subgraph "Heimdall/samplers.py"
        PDS["PartitionedDistributedSampler"]
        PBS["PartitionedBatchSampler"]
    end

    CR --> SID
    CR --> PID
    TL --> SID
    TL --> PID
    SID --> PBS
    PID --> PBS
    PBS --> PDS
```
**Sources:** [Heimdall/cell_representations.py:100-106](), [Heimdall/datasets.py:25-51](), [Heimdall/samplers.py:11-154]()

## Configuration Integration
The entire data loading pipeline is configured via Hydra. Key configuration keys include:
*   `dataset.preprocess_args.data_path`: Path to the input file [Heimdall/cell_representations.py:50]().
*   `scfm.fg`, `scfm.fe`, `scfm.fc`: Configurations for the three tokenizer layers [Heimdall/cell_representations.py:58-67]().
*   `tasks`: Definitions of the prediction heads and loss functions [Heimdall/cell_representations.py:50]().

**Sources:** [Heimdall/cell_representations.py:50-67](), [Heimdall/models/_setup.py:16]()

---