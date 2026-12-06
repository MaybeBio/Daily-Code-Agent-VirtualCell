# Transcriptomic Prediction Pipeline (train_gene.py)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [train_gene.py](train_gene.py)

</details>



The `train_gene.py` script is the primary entry point for the **Transcriptomic Prediction** task (Task 1 and Task 2) in MVCBench. It handles the end-to-end workflow of training a `VCModel` to predict post-perturbation gene expression profiles given a control state and a molecular representation.

## Pipeline Overview

The pipeline implements a supervised learning task where the model learns to map the tuple of `(Control Expression, Molecular Embedding)` to the `Perturbed Expression`. It supports various molecular features (e.g., ECFP4, KPGT) and gene encoder initializations (e.g., Default, scGPT).

### Data Flow and System Mapping

The following diagram maps the logical data flow to the specific code entities and files involved in the transcriptomic prediction process.

**Diagram: Gene Prediction Data Flow**
```mermaid
graph TD
    subgraph "Input Space"
        SMILES["SMILES String"]
        GE_Control["Control Gene Expression (x1)"]
    end

    subgraph "Code Entity Space (train_gene.py)"
        ARGS["parse_args()"]
        DS["get_datasets(task_type='gene')"]
        MODEL["VCModel"]
        TRAIN["Trainer.train_epoch()"]
        METRIC["calculate_metrics_per_sample()"]
    end

    subgraph "Storage & Config"
        CFG["src/configs.py: DATASET_FILES"]
        EMB["src/configs.py: EMBEDDING_FILES"]
        H5["HDF5 Profile Export"]
    end

    SMILES -->|Lookup| EMB
    GE_Control -->|Lookup| CFG
    EMB & CFG --> DS
    DS -->|DataLoader| TRAIN
    TRAIN -->|Update| MODEL
    MODEL -->|Predict| METRIC
    METRIC -->|Save| H5
    ARGS -->|Configure| MODEL
```
Sources: [train_gene.py:17-44](), [train_gene.py:103-107](), [train_gene.py:115-122](), [train_gene.py:127-127]()

## CLI Arguments and Configuration

The script uses `argparse` to configure the experiment. Key arguments include:

| Argument | Type | Default | Description |
| :--- | :--- | :--- | :--- |
| `--dataset_name` | str | "BBBC047" | Target dataset (LINCS, CIGS, Tahoe_P1, etc.) |
| `--molecule_feature` | str | "KPGT" | Molecular embedding type (ECFP4, UniMolV2, etc.) |
| `--split_data_type` | str | "smiles_split" | Splitting strategy: random, smiles, or cells |
| `--gene_encoder_type`| str | "Default" | Pre-trained encoder weights (e.g., scGPT) |
| `--n_latent` | int | 1024 | Latent dimension for the `VCModel` |
| `--predict_profile` | bool | True | If True, exports predicted profiles to HDF5 |

Sources: [train_gene.py:17-44]()

## Execution Logic

### 1. Initialization and Data Loading
The script initializes the environment using `setup_seed` [train_gene.py:82]() and determines the compute device [train_gene.py:83](). It calls `get_datasets` with `task_type='gene'` [train_gene.py:103](), which returns training, validation, and test `Dataset` objects along with a `meta` dictionary containing `input_dim` (number of genes) and `mol_dim` (molecular feature size).

### 2. Model and Trainer Instantiation
A `VCModel` is instantiated using the dimensions provided by the metadata [train_gene.py:115-122](). This model is then passed to a `Trainer` object, which abstracts the optimization logic [train_gene.py:127]().

### 3. Training Loop and Best-Model Reloading
The training loop iterates for `n_epochs`, calling `trainer.train_epoch()` and `trainer.evaluate()` [train_gene.py:138-140]().
*   **Checkpointing**: The model with the lowest validation loss is saved to `best_model.pt` [train_gene.py:145-147]().
*   **Reloading**: After training, the script reloads the best weights using `torch.load` to ensure evaluation is performed on the optimal state [train_gene.py:156-158]().

### 4. Evaluation and Metric Calculation
The evaluation phase computes standard and biological metrics for the test set:
*   **Base Metrics**: Pearson Correlation Coefficient (PCC) and Root Mean Square Error (RMSE) are calculated per sample [train_gene.py:61-62]().
*   **Systema Metrics**: If a centroid (mean control state) is provided via the dataset metadata, the script calculates `systema_pearson` and `systema_rmse`. These metrics evaluate the model's ability to predict the *direction* and *magnitude* of change relative to the baseline [train_gene.py:70-74]().

**Diagram: Metric Calculation Logic**
```mermaid
graph LR
    subgraph "Per-Sample Input"
        Y_TRUE["y_true (Actual)"]
        Y_PRED["y_pred (Predicted)"]
        CENT["Centroid (Control Mean)"]
    end

    subgraph "src/metrics.py"
        PCC["get_pcc()"]
        RMSE["get_rmse()"]
    end

    Y_TRUE & Y_PRED --> PCC
    Y_TRUE & Y_PRED --> RMSE
    
    Y_TRUE -->|Sub| D_TRUE["Delta True"]
    Y_PRED -->|Sub| D_PRED["Delta Pred"]
    CENT -->|Subtract from| D_TRUE & D_PRED
    
    D_TRUE & D_PRED -->|get_pcc| SYS_PCC["Systema PCC"]
    D_TRUE & D_PRED -->|get_rmse| SYS_RMSE["Systema RMSE"]
```
Sources: [train_gene.py:46-78](), [src/metrics.py:1-20]()

## Output Generation

The pipeline produces several outputs in the `save_dir` [train_gene.py:89]():

1.  **Best Model**: `best_model.pt` containing the state dict and architecture [train_gene.py:132]().
2.  **Detailed Metrics**: A CSV report containing per-sample PCC, RMSE, and Systema variants [train_gene.py:64-76]().
3.  **Profile Export (Optional)**: If `predict_profile` is enabled, the script uses `save_to_HDF` to store the raw predicted gene expression arrays (`all_pred`), actual values (`all_x2`), and control values (`all_x1`) for downstream analysis or visualization [train_gene.py:11](), [train_gene.py:42]().

Sources: [train_gene.py:88-91](), [train_gene.py:153-185]()

---