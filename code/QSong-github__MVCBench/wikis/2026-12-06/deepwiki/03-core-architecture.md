# Core Architecture

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/configs.py](src/configs.py)
- [src/dataset.py](src/dataset.py)
- [src/metrics.py](src/metrics.py)
- [src/models.py](src/models.py)
- [src/trainer.py](src/trainer.py)
- [src/utils.py](src/utils.py)

</details>



The `src/` library provides a modular framework for predicting drug-induced cellular phenotypes. The architecture is designed to handle single-modality predictions (Transcriptomics or Morphology) and multimodal integration (Multimodal Virtual Cell). It follows a standard deep learning pipeline: configuration-driven data loading, modular neural network components, and a unified trainer with specialized biological metrics.

### System Data Flow

The following diagram illustrates how a raw dataset is transformed into predictions through the core components.

**Data to Prediction Pipeline**
```mermaid
graph TD
    subgraph "Data Space"
        HDF["HDF5 Files"]
        PICKLE["Embedding Pickles"]
    end

    subgraph "Code Entity Space: src/dataset.py"
        GP["get_data_path()"]
        LH["load_from_HDF()"]
        GD["get_datasets()"]
        DS["BaseDataset / MVCDataset"]
    end

    subgraph "Code Entity Space: src/models.py"
        VC["VCModel (Single)"]
        MVC["MVCModel (Multi)"]
    end

    subgraph "Code Entity Space: src/trainer.py"
        TR["Trainer class"]
        CL["_compute_loss()"]
    end

    HDF --> GP
    GP --> LH
    LH --> GD
    PICKLE --> GD
    GD --> DS
    DS --> TR
    TR --> CL
    CL --> VC
    CL --> MVC
```
**Sources:** [src/dataset.py:54-179](), [src/trainer.py:9-91](), [src/configs.py:43-65]()

---

### Neural Network Models (VCModel and MVCModel)
The architecture utilizes two primary model classes defined in `src/models.py`. Both inherit from `BaseModel`, which provides standardized Xavier weight initialization [src/models.py:5-9]().

*   **VCModel**: Designed for single-modality tasks. It uses an `encoder` to process the control state and a `drug_adapter` to process molecular features. The resulting latent vectors are concatenated and passed through a `decoder` to predict the perturbed state [src/models.py:10-51]().
*   **MVCModel**: Designed for multimodal tasks. It features dual encoders (`enc_cp` for images, `enc_ge` for genes) and a shared `fusion` layer that integrates both modalities with the drug embedding before decoding back into dual outputs [src/models.py:53-110]().

For details, see [Neural Network Models (VCModel and MVCModel)](#2.1).

**Sources:** [src/models.py:10-110]()

---

### Dataset Loading and Data Splitting
The data pipeline is centralized in `src/dataset.py` and managed by the `get_datasets()` factory function [src/dataset.py:54-179](). 

*   **Registries**: `src/configs.py` maintains `DATASET_FILES` and `EMBEDDING_FILES` to map logical names (e.g., "LINCS", "ECFP4") to physical disk paths [src/configs.py:6-41]().
*   **Splitting Strategies**: The system supports `random_split`, `smiles_split` (Chemical Focus), and `cells_split` (Biological Focus) via `split_data` and `split_data_cid` utilities [src/dataset.py:71-74]().
*   **Centroid Computation**: During loading, the system calculates a `centroid` (mean of the training target profiles), which is essential for calculating Systema metrics during evaluation [src/dataset.py:99-121]().

For details, see [Dataset Loading and Data Splitting](#2.2).

**Sources:** [src/dataset.py:54-179](), [src/configs.py:6-65]()

---

### Training Loop and Checkpointing (Trainer)
The `Trainer` class in `src/trainer.py` abstracts the training logic to support both single and multimodal tasks via a `task_type` dispatch mechanism [src/trainer.py:9-14]().

| Feature | Single Modality (`gene`/`image`) | Multimodal (`mvc`) |
| :--- | :--- | :--- |
| **Input** | Control Profile + Drug [src/trainer.py:81]() | Image(Ctrl) + Gene(Ctrl) + Drug [src/trainer.py:66]() |
| **Loss Function** | MSE Loss [src/trainer.py:82]() | Composite MSE (Image + Gene) [src/trainer.py:69]() |
| **Data Source** | `BaseDataset` (Tuple) [src/trainer.py:74]() | `MVCDataset` (Dict) [src/trainer.py:56]() |

For details, see [Training Loop and Checkpointing (Trainer)](#2.3).

**Sources:** [src/trainer.py:9-91]()

---

### Metrics and Evaluation Utilities
Evaluation is performed using both raw statistical measures and biology-specific "Systema" metrics.

**Metric Mapping: Natural Language to Code**
```mermaid
graph LR
    subgraph "Natural Language Space"
        PCC["Pearson Correlation"]
        RMSE["Root Mean Square Error"]
        SYS["Systema Metrics"]
        DPC["Delta from Centroid"]
    end

    subgraph "Code Entity Space: src/metrics.py"
        F1["get_pcc()"]
        F2["get_rmse()"]
        F3["compute_all_metrics()"]
    end

    subgraph "Code Entity Space: src/utils.py"
        U1["calculate_pcc_per_sample()"]
        U2["calculate_rmse_per_sample()"]
    end

    PCC --> F1
    PCC --> U1
    RMSE --> F2
    RMSE --> U2
    SYS --> F3
    DPC --> F3
```
**Sources:** [src/metrics.py:6-63](), [src/utils.py:39-110]()

*   **Raw Metrics**: Standard `get_pcc` and `get_rmse` functions operate on the raw predicted vs. true expression values [src/metrics.py:6-30]().
*   **Systema Metrics**: These metrics measure the "direction of change" by subtracting the training `centroid` from both the predicted and true values before calculating PCC/RMSE [src/metrics.py:52-61]().

For details, see [Metrics and Evaluation Utilities](#2.4).

**Sources:** [src/metrics.py:1-63](), [src/utils.py:39-110]()

---