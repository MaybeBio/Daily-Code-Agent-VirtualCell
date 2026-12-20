# CellRepresentation: Data Loading and Preprocessing

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.pre-commit-config.yaml](.pre-commit-config.yaml)
- [.yamllint.yml](.yamllint.yml)
- [Heimdall/cell_representations.py](Heimdall/cell_representations.py)
- [Heimdall/utils.py](Heimdall/utils.py)

</details>



The `CellRepresentation` system is the primary entry point for data handling in Heimdall. It manages the lifecycle of single-cell data, from loading raw `AnnData` objects to performing gene-level normalization, high-variable gene (HVG) selection, and multi-level caching. It orchestrates the interaction between the raw data and the three tokenization layers (`Fg`, `Fe`, `Fc`) while ensuring compatibility with distributed training via the `accelerate` library.

### Core Architecture and Implementation

The `CellRepresentation` class acts as a central coordinator. It is initialized with a configuration object and an `accelerate.Accelerator` instance to handle device placement and distributed synchronization [Heimdall/cell_representations.py:69-78](). 

The system uses a `SpecialTokenMixin` to manage global tokens like `pad` and `mask`, which are appended to the end of the gene vocabulary [Heimdall/cell_representations.py:41-46]().

#### Key Classes
- **`CellRepresentation`**: The standard handler for datasets that fit within single-node or standard distributed memory [Heimdall/cell_representations.py:49]().
- **`PartitionedCellRepresentation`**: A specialized subclass designed for extremely large datasets (e.g., scTab) that requires partitioning data across multiple ranks or files to avoid memory overflow [Heimdall/cell_representations.py:284]().

### Data Flow: From AnnData to Tokenizer

The data loading process follows a strict sequence to ensure consistency across distributed nodes:

1.  **AnnData Loading**: Loads `.h5ad` files and performs initial filtering.
2.  **Ensembl ID Normalization**: Converts various gene symbol formats to a standardized Ensembl ID space.
3.  **Tokenizer Setup**: Initializes `Fg` (Gene), `Fe` (Expression), and `Fc` (Cell) layers.
4.  **Label Setup**: Processes task-specific labels (e.g., cell types, disease states).
5.  **Loader Preparation**: Constructs PyTorch DataLoaders with specialized samplers.

#### Data Loading Flow Diagram
This diagram illustrates the transition from raw file storage into the internal `CellRepresentation` state.

```mermaid
graph TD
    subgraph "Natural Language Space"
        A["Raw .h5ad File"]
        B["Gene Normalization"]
        C["Feature Selection"]
        D["Distributed Sync"]
    end

    subgraph "Code Entity Space"
        A --> E["load_anndata()"]
        E --> F["convert_to_ensembl_ids()"]
        F --> G["setup_tokenizer()"]
        G --> H["Fg/Fe/Fc Instances"]
        D --> I["accelerator.wait_for_everyone()"]
    end

    E -- "Uses" --> J["ad.read_h5ad"]
    F -- "Calls" --> K["Heimdall.utils.convert_to_ensembl_ids"]
    I -- "Syncs" --> E
```
Sources: [Heimdall/cell_representations.py:152-160](), [Heimdall/cell_representations.py:197-217](), [Heimdall/utils.py:212-217]()

### Ensembl ID Normalization and HVG Selection

To ensure models can generalize across datasets, Heimdall normalizes gene identifiers to Ensembl IDs using `convert_to_ensembl_ids` [Heimdall/cell_representations.py:197-217](). This function utilizes a mapping dictionary and handles species-specific (e.g., "human") translations [Heimdall/cell_representations.py:212-215]().

High-variable gene selection is integrated into the preprocessing pipeline. The system can filter the `AnnData` object based on HVGs defined in the configuration, which significantly reduces the sequence length for the transformer backbone [Heimdall/cell_representations.py:189-192]().

### Multi-level Caching System

Heimdall implements a robust caching mechanism to skip expensive preprocessing steps (like quantile binning or gene embedding PCA) in subsequent runs.

| Cache Level | Description | Key Functions |
| :--- | :--- | :--- |
| **Tokenizer Cache** | Caches the state of `Fg`, `Fe`, and `Fc` after initialization. | `get_fully_qualified_cache_paths` [Heimdall/utils.py:155]() |
| **Label Cache** | Caches processed labels for specific tasks to avoid re-parsing metadata. | `setup_labels` [Heimdall/cell_representations.py:128]() |
| **Partition Cache** | For `PartitionedCellRepresentation`, caches specific data chunks. | `PartitionedCellRepresentation.setup` [Heimdall/cell_representations.py:314]() |

The cache path is determined by hashing the relevant configuration keys, ensuring that any change in parameters (e.g., changing the number of bins in `Fe`) invalidates the cache [Heimdall/utils.py:90-108]().

### Distributed Setup and Partitioning

For large-scale training, `CellRepresentation` integrates with `accelerate`. When `overwrite=True` is set in the config, the main process clears the cache while other processes wait, preventing race conditions [Heimdall/cell_representations.py:96-99]().

#### Partitioned Loading
The `PartitionedCellRepresentation` is used when the dataset is split into multiple files (partitions). It manages a list of `AnnData` objects and ensures that `raw_gene_names` match across all partitions [Heimdall/cell_representations.py:284-310]().

#### Distributed Coordination Diagram
This diagram maps the distributed training concepts to the implementation details in `cell_representations.py`.

```mermaid
graph LR
    subgraph "Distributed Logic"
        direction TB
        RANK0["Main Process (Rank 0)"]
        RANKN["Worker Processes (Rank N)"]
        SYNC["Barrier Synchronization"]
    end

    subgraph "Code Implementation"
        RANK0 --> CLEAN["clear_cache()"]
        CLEAN --> WAIT["accelerator.wait_for_everyone()"]
        RANKN --> WAIT
        WAIT --> LOAD["load_anndata()"]
        LOAD --> PART["PartitionedCellRepresentation"]
    end
```
Sources: [Heimdall/cell_representations.py:96-105](), [Heimdall/cell_representations.py:284-300]()

### Key Functions Reference

- **`load_anndata()`**: Loads the data path from config into `self.adata`. It handles both single file paths and directories for partitioned data [Heimdall/cell_representations.py:154]().
- **`setup_tokenizer(hash_vars)`**: Instantiates the `Fg`, `Fe`, and `Fc` objects. It checks for cached versions before performing full initialization [Heimdall/cell_representations.py:155]().
- **`prepare_dataset_loaders()`**: Initializes the `Dataset` objects and sets up the `PartitionedDistributedSampler` or `DefaultBatchSampler` depending on the environment [Heimdall/cell_representations.py:106]().
- **`check_states`**: A decorator used throughout the class to ensure methods are called in the correct order (e.g., ensuring `adata` is loaded before accessing `labels`) [Heimdall/utils.py:56-87]().

Sources: [Heimdall/cell_representations.py:49-107](), [Heimdall/cell_representations.py:284-320](), [Heimdall/utils.py:56-108](), [Heimdall/utils.py:155-181]()

---