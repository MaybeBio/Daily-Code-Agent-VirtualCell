# Dataset Loading and Data Splitting

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/configs.py](src/configs.py)
- [src/dataset.py](src/dataset.py)

</details>



This page documents the data infrastructure of MVCBench, specifically the logic for resolving file paths, loading heterogeneous biological data from HDF5 containers, and implementing specialized splitting strategies for drug-induced phenotype prediction. The system is designed to handle single-modality (Transcriptomic or Morphological) and multimodal (MVC) datasets interchangeably through a unified factory pattern.

## Data Configuration and Path Routing

The configuration system in `src/configs.py` serves as a central registry for dataset locations and molecular embedding files. It uses environment variables to anchor the data root and provides a routing function to resolve dataset names into absolute filesystem paths.

### Dataset and Embedding Registries
The `DATASET_FILES` dictionary maps logical dataset names (e.g., `LINCS`, `BBBC036_Gene`) to specific HDF5 files [src/configs.py:6-25](). Similarly, `EMBEDDING_FILES` maps molecular feature types (e.g., `ECFP4`, `UniMolV2`) to their respective precomputed pickle files [src/configs.py:28-41]().

### Path Resolution Logic
The `get_data_path()` function implements a hierarchical resolution strategy to find data files based on the task type (gene, image, or mvc) [src/configs.py:43-65]().

| Step | Logic | Code Reference |
| :--- | :--- | :--- |
| **1. Tahoe Special Case** | If name starts with `Tahoe_`, it routes to the `Tahoe-100M/Tahoe_mini` subdirectory. | [src/configs.py:49-51]() |
| **2. Direct Lookup** | Checks if the `dataset_name` exists directly in `DATASET_FILES`. | [src/configs.py:54-55]() |
| **3. Task-Based Suffix** | Appends `_Gene` or `_Image` based on `task_type` to find modality-specific versions of a dataset (e.g., `BBBC036` + `gene` -> `BBBC036_Gene`). | [src/configs.py:58-63]() |

**Sources:** [src/configs.py:4-65]()

## Dataset Classes

MVCBench implements two primary `torch.utils.data.Dataset` subclasses to handle different input/output signatures required by the models.

### BaseDataset
Used for single-modality tasks (Transcriptomic or Morphological). It stores control states, target states (perturbed), and molecular features [src/dataset.py:10-18]().
*   **Input:** `x_control`, `x_target`, `mol_features`, `mol_ids`.
*   **Return Format:** Returns a 6-element tuple `(Control, Target, Control_Duplicate, Target_Duplicate, Drug, ID)` to maintain compatibility with legacy interfaces [src/dataset.py:20-25]().

### MVCDataset
Used for the Multimodal Virtual Cell task where both CellProfiler (CP) and Gene Expression (GE) data are required simultaneously [src/dataset.py:30-37]().
*   **Input:** `x_ctrl_cp`, `x_tgt_cp`, `x_ctrl_ge`, `x_tgt_ge`, `mol_features`, `mol_ids`.
*   **Return Format:** Returns a dictionary with keys: `control_cp`, `target_cp`, `control_ge`, `target_ge`, `drug`, and `mol_id` [src/dataset.py:39-49]().

**Sources:** [src/dataset.py:10-52]()

## Data Loading and Splitting Flow

The `get_datasets()` function acts as the primary factory for preparing data for training. It orchestrates file loading, splitting, embedding retrieval, and centroid computation.

### System Architecture: Data Flow
The following diagram illustrates how raw HDF5 data and molecular embeddings are transformed into PyTorch Dataset objects.

"Data Loading and Splitting Flow"
```mermaid
graph TD
    subgraph "Natural Language Space"
        A["Dataset Name (e.g. LINCS)"]
        B["Molecule Feature (e.g. ECFP4)"]
        C["Split Strategy"]
    end

    subgraph "Code Entity Space: src/dataset.py"
        D["get_data_path()"]
        E["load_from_HDF()"]
        F["split_data() / split_data_cid()"]
        G["smi2emb (Pickle Load)"]
        H["build_ds()"]
        I["BaseDataset / MVCDataset"]
    end

    A --> D
    D --> E
    E --> F
    F -- "pair_tr, pair_va, pair_te" --> H
    B --> G
    G -- "Molecular Embeddings" --> H
    C --> F
    H --> I
```
**Sources:** [src/dataset.py:54-160](), [src/configs.py:43-65]()

### Splitting Strategies
MVCBench supports three distinct splitting strategies via `src.utils.split_data` and `split_data_cid` [src/dataset.py:70-74]():
1.  **random_split**: Standard random shuffle and split.
2.  **smiles_split**: Ensures that specific molecules (SMILES) are entirely contained within a single split (Train/Val/Test), testing generalization to unseen chemical structures.
3.  **cells_split**: Implemented via `split_data_cid`, this strategy splits data based on Cell IDs, ensuring certain cell lines are held out for testing biological generalization [src/dataset.py:71-72]().

### Centroid Computation
To support the "Systema" metrics (which measure the model's ability to predict the direction of change relative to a global mean), `get_datasets()` computes a `centroid` [src/dataset.py:99-122]().
*   **Logic:** The centroid is the mean of the `target` profiles in the **training set only** [src/dataset.py:100-101]().
*   **Multimodal:** For MVC tasks, separate centroids are computed for `cp` (images) and `ge` (genes) [src/dataset.py:104-107]().

**Sources:** [src/dataset.py:70-122]()

## Unified Dataset Factory (`get_datasets`)

The factory handles the complexity of key mapping across different dataset formats (e.g., some use `x1/x2`, others use `control/target`).

### Key Mapping Logic
The `build_ds` inner function resolves modality-specific keys from the raw HDF5 data [src/dataset.py:124-156]().

| Modality | Control Key Priority | Target Key Priority |
| :--- | :--- | :--- |
| **Gene/Image** | `control` → `x1` → `control_GE` | `target` → `x2` → `target_GE` |
| **MVC** | `control_CP`, `control_GE` | `target_CP`, `target_GE` |

### Code-to-Entity Mapping
This diagram shows how the factory function interacts with registries and utility functions to produce the final `meta` information and dataset objects.

"get_datasets() Entity Mapping"
```mermaid
graph LR
    subgraph "src/configs.py"
        REG1["DATASET_FILES"]
        REG2["EMBEDDING_FILES"]
    end

    subgraph "src/dataset.py"
        FUNC1["get_datasets()"]
        FUNC2["build_ds()"]
        CLASS1["BaseDataset"]
        CLASS2["MVCDataset"]
    end

    subgraph "src/utils.py"
        UTIL1["load_from_HDF()"]
        UTIL2["split_data()"]
    end

    FUNC1 --> REG1
    FUNC1 --> REG2
    FUNC1 --> UTIL1
    FUNC1 --> UTIL2
    FUNC1 --> FUNC2
    FUNC2 --> CLASS1
    FUNC2 --> CLASS2
    FUNC1 -- "Returns" --> META["meta (n_genes, mol_dim, centroid)"]
```
**Sources:** [src/dataset.py:54-179](), [src/configs.py:6-41](), [src/utils.py:7]()

---