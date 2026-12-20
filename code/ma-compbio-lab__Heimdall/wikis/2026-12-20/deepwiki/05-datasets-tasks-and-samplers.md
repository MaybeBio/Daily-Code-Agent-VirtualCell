# Datasets, Tasks, and Samplers

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/datasets.py](Heimdall/datasets.py)
- [Heimdall/models/_setup.py](Heimdall/models/_setup.py)
- [Heimdall/samplers.py](Heimdall/samplers.py)
- [Heimdall/task.py](Heimdall/task.py)

</details>



This page details the data abstraction layers in Heimdall that bridge raw single-cell representations to PyTorch-compatible training loops. It covers the hierarchy of `Dataset` classes, the `Task` system for multi-task learning, and specialized `Samplers` designed for large-scale distributed training across data partitions.

## Dataset Abstractions

Heimdall extends `torch.utils.data.Dataset` to handle the unique requirements of single-cell data, such as sparse expression matrices and cell-pair interactions. The base `Dataset` class [Heimdall/datasets.py:22-25]() manages the link between a `CellRepresentation` object and the training splits.

### Dataset Hierarchy and Data Flow

The system distinguishes between single-cell observations, paired-cell observations (e.g., spatial neighbors), and partitioned datasets for out-of-memory training.

| Class | Purpose | Key Method/Property |
| :--- | :--- | :--- |
| `SingleInstanceDataset` | Standard cell-level tasks (CTA, regression). | `get_shared_inputs` returns `Fc` layer outputs for one cell [Heimdall/datasets.py:136-140](). |
| `PairedInstanceDataset` | Spatial or interaction tasks (CCI, CCN). | Uses `adata.obsp["full_mask"]` to identify valid cell pairs [Heimdall/datasets.py:150-151](). |
| `PartitionedDataset` | Handles data larger than RAM by loading chunks. | Manages a `current_partition` index and updates the underlying `CellRepresentation` [Heimdall/datasets.py:343-348](). |

### The `__getitem__` Pipeline
The `Dataset.__getitem__` method [Heimdall/datasets.py:88-99]() implements a multi-task data fetcher:
1. It calls `get_shared_inputs(idx)` to retrieve the core tokenized data from the `Fc` layer.
2. It iterates through the `Tasklist` associated with the data.
3. For each subtask, it calls `subtask.get_inputs(idx, shared_inputs)` to append task-specific labels or features.

**Sources:** [Heimdall/datasets.py:22-152](), [Heimdall/datasets.py:343-348]()

---

## Task and Tasklist System

The `Task` system decouples the model architecture from specific biological objectives. Each `Task` object is responsible for label preprocessing, caching, and defining the output head configuration.

### Task Architecture: Natural Language to Code
The following diagram illustrates how biological tasks (like Cell Type Annotation) are mapped to code entities within the `Task` hierarchy.

```mermaid
graph TD
    subgraph "Natural Language Space"
        A["Cell Type Annotation"]
        B["Spatial Interaction"]
        C["Gene Masking"]
    end

    subgraph "Code Entity Space (Heimdall/task.py)"
        direction LR
        T["Task (ABC)"] --> SIT["SingleInstanceTask"]
        T --> PIT["PairedInstanceTask"]
        
        SIT --> |"label_col_name"| CTA["CellTypeTask"]
        PIT --> |"interaction_type"| CCI["InteractionTask"]
        T --> |"task_type='mlm'"| MLM["MaskedLanguageModelTask"]
    end

    A -.-> SIT
    B -.-> PIT
    C -.-> MLM
```
**Sources:** [Heimdall/task.py:23-44](), [Heimdall/task.py:167-168](), [Heimdall/task.py:204-205]()

### Key Components of a Task
- **Label Setup**: `setup_labels()` extracts data from `adata.obs` (for `SingleInstanceTask`) [Heimdall/task.py:168-184]() or `adata.obsp` (for `PairedInstanceTask`) [Heimdall/task.py:205-207]().
- **Caching**: Tasks utilize `get_cache_path` and `to_cache` to store processed labels as `.pkl` files, preventing redundant computation across runs [Heimdall/task.py:108-130]().
- **Multi-tasking**: The `Tasklist` (a collection of `Task` objects) allows the model to calculate multiple losses simultaneously.

**Sources:** [Heimdall/task.py:108-207]()

---

## Samplers and Distributed Training

For large-scale datasets that exceed GPU or System RAM, Heimdall employs a partitioned sampling strategy. This ensures that even when data is split across multiple files/partitions, the `DistributedDataParallel` (DDP) synchronization remains intact.

### Partitioned Loading Logic
The `PartitionedDistributedSampler` [Heimdall/samplers.py:11-15]() coordinates with `PartitionedBatchSampler` [Heimdall/samplers.py:154-155]() to iterate through data.

```mermaid
sequenceDiagram
    participant PBS as PartitionedBatchSampler
    participant PDS as PartitionedDistributedSampler
    participant PD as PartitionedDataset
    participant CR as PartitionedCellRepresentation

    PBS->>PDS: Request Batch
    PDS->>PD: Check current partition_idx
    Note over PD,CR: If partition exhausted
    PD->>CR: load_partition(next_idx)
    CR-->>PD: New AnnData chunk
    PDS->>PDS: generate_partition_indices()
    PDS-->>PBS: Yield Indices
    PBS-->>PBS: yield batch
```
**Sources:** [Heimdall/samplers.py:11-113](), [Heimdall/samplers.py:154-188]()

### Class Definitions

| Class | Functionality |
| :--- | :--- |
| `PartitionedDistributedSampler` | Extends `DistributedSampler` to handle partition-specific index generation. It tracks `partition_order` and ensures every rank sees a unique subset of the current partition [Heimdall/samplers.py:11-45](). |
| `PartitionIndexIterator` | A helper that manages the transition between partitions, raising `AllPartitionsExhausted` when the epoch is truly complete [Heimdall/samplers.py:116-132](). |
| `PartitionedBatchSampler` | A "virtualized" sampler that wraps the distributed sampler. It catches the end-of-partition signal and triggers the loading of the next data chunk in the `PartitionedDataset` [Heimdall/samplers.py:163-188](). |

**Sources:** [Heimdall/samplers.py:11-188]()

---

## Data Flow Summary

The interaction between these components during a training step follows this hierarchy:

1. **`HeimdallTrainer`** requests a batch from the **`DataLoader`**.
2. The **`PartitionedBatchSampler`** provides indices for the current partition.
3. The **`PartitionedDataset`** uses these indices to fetch data.
4. The **`CellRepresentation`** (via the `Fc` layer) provides the tokenized gene sequences.
5. The **`Task`** objects provide the corresponding labels for those specific cell indices.
6. The resulting dictionary is collated and passed to the **`HeimdallModel`**.

**Sources:** [Heimdall/datasets.py:88-99](), [Heimdall/samplers.py:163-188](), [Heimdall/models/_setup.py:16-21]()

---