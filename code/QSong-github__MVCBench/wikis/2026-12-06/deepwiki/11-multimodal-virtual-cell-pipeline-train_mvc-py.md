# Multimodal Virtual Cell Pipeline (train_mvc.py)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [train_mvc.py](train_mvc.py)

</details>



The `train_mvc.py` script implements the **Multimodal Virtual Cell (MVC)** task, which represents the highest level of complexity in the MVCBench framework. Unlike single-modality pipelines, this script handles paired datasets where both morphological (CellProfiler) and transcriptomic (Gene Expression) profiles are available for the same chemical perturbations. It utilizes the `MVCModel` to perform multi-view integration and prediction.

### Pipeline Overview and Data Flow

The MVC pipeline follows a structured sequence: loading paired data, initializing a dual-stream architecture, training with a composite loss function, and performing cross-modality evaluation.

**MVC Data Flow and Component Interaction**

```mermaid
graph TD
    subgraph "Input Space"
        A["SMILES/Mol Features"]
        B["Control CP (Image)"]
        C["Control GE (Gene)"]
    end

    subgraph "MVCModel (src/models.py)"
        D["Image Encoder"]
        E["Gene Encoder"]
        F["Drug Adapter"]
        G["Fusion Layer"]
        H["Image Decoder"]
        I["Gene Decoder"]
    end

    subgraph "Loss & Optimization (src/trainer.py)"
        J["MSE_CP"]
        K["MSE_GE"]
        L["Composite Loss (J + K)"]
    end

    A --> F
    B --> D
    C --> E
    D & E & F --> G
    G --> H & I
    H --> J
    I --> K
    J & K --> L
```
Sources: [train_mvc.py:101-112](), [src/models.py:75-122]()

### Implementation Details

#### 1. Dataset Initialization
The pipeline uses `get_datasets` with `task_type='mvc'` [train_mvc.py:89](). This specific task type ensures that the `MVCDataset` class (defined in `src/dataset.py`) returns a dictionary containing paired tensors: `control_cp`, `target_cp`, `control_ge`, and `target_ge` [train_mvc.py:148-152](). The metadata returned includes dimensions for both modalities (`n_images`, `n_genes`) and the molecular feature dimension (`mol_dim`) [train_mvc.py:96]().

#### 2. Model Architecture: MVCModel
The `MVCModel` is instantiated using the dimensions extracted from metadata [train_mvc.py:101-107]().
*   **Encoders**: Separate linear encoders for CellProfiler (CP) and Gene Expression (GE) features.
*   **Fusion**: A concatenation-based fusion layer that merges the latent representations of the drug, the control image, and the control gene expression [src/models.py:108-111]().
*   **Decoders**: Dual output heads that reconstruct the predicted `target_cp` and `target_ge` simultaneously [src/models.py:113-116]().

#### 3. Composite Loss and Training
The `Trainer` class is initialized with `task_type='mvc'` [train_mvc.py:112](). During the training loop (`trainer.train_epoch`), the loss is calculated as the sum of Mean Squared Errors (MSE) across both modalities:
$$\text{Loss} = \text{MSE}(\text{Pred}_{CP}, \text{True}_{CP}) + \text{MSE}(\text{Pred}_{GE}, \text{True}_{GE})$$
The script tracks the validation loss to save the `best_model.pt` [train_mvc.py:127-129]().

Sources: [train_mvc.py:89-112](), [src/models.py:75-122](), [src/trainer.py:11-13]()

### Metric Calculation and Reporting

The MVC pipeline employs a specialized helper function, `calculate_mvc_metrics`, to evaluate performance per modality for every sample in the test set [train_mvc.py:45-64]().

| Metric Category | Metrics Calculated | Description |
| :--- | :--- | :--- |
| **Basic Metrics** | `pearson`, `rmse` | Standard PCC and RMSE between predicted and ground truth profiles [train_mvc.py:52-53](). |
| **Systema Metrics** | `systema_pearson`, `systema_rmse` | Calculates PCC/RMSE on the **delta** (perturbation) relative to the dataset centroid [train_mvc.py:56-62](). |

The script generates two primary CSV outputs:
1.  **`mvc_test_metrics.csv`**: Contains per-sample metrics for both CP and GE modalities, allowing for fine-grained analysis of which chemicals perform better in which modality [train_mvc.py:202]().
2.  **`mvc_summary.csv`**: Provides the mean and standard deviation of all metrics across the entire test set [train_mvc.py:206]().

Sources: [train_mvc.py:45-64](), [train_mvc.py:181-206]()

### Profile Persistence

If `--predict_profile` is set to `True` (default), the script saves the raw predicted and ground-truth profiles into an HDF5 file named `predicted_profiles.h5` [train_mvc.py:41](). This file includes:
*   `x2_cp` / `pred_cp`: Ground truth and predicted morphological profiles.
*   `x2_ge` / `pred_ge`: Ground truth and predicted transcriptomic profiles.
*   `mol_id`: Identifiers for the molecules associated with each profile pair.

This allows for downstream analysis such as visualization of feature distributions or external connectivity scoring.

Sources: [train_mvc.py:40-41](), [train_mvc.py:211-218]()

### System Mapping: Code to Logic

The following diagram maps the logical MVC steps to the specific code entities in `train_mvc.py` and supporting modules.

```mermaid
graph LR
    subgraph "Execution Script (train_mvc.py)"
        Main["main()"]
        Args["parse_args()"]
        Calc["calculate_mvc_metrics()"]
    end

    subgraph "Core Library (src/)"
        DS["get_datasets(task_type='mvc')"]
        MOD["MVCModel"]
        TR["Trainer(task_type='mvc')"]
        MET["get_pcc() / get_rmse()"]
    end

    Args --> Main
    Main --> DS
    Main --> MOD
    Main --> TR
    TR --> Main
    Main --> Calc
    Calc --> MET
    Main --> CSV["CSV / HDF5 Output"]
```
Sources: [train_mvc.py:16-43](), [train_mvc.py:66-131](), [src/dataset.py:22-30](), [src/trainer.py:11-13]()

---