# Morphological Prediction Pipeline (train_image.py)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [train_image.py](train_image.py)

</details>



The `train_image.py` script implements the training and evaluation pipeline for predicting drug-induced morphological changes in cells. It treats morphological features (typically CellProfiler-derived) as a single-modality prediction task, similar to transcriptomics, but adapted for the specific dimensions and datasets of the imaging modality.

## Overview and Implementation

The pipeline reuses the core `VCModel` architecture [src/models.py:28-66]() and the `Trainer` class [src/trainer.py:7-133](). While the underlying neural network is agnostic to the feature type, the script handles the specific data keys and evaluation metrics associated with morphological profiling datasets like **cpg0016**, **BBBC047**, and **BBBC036** [train_image.py:18]().

### Data Flow and Model Adaptation
The pipeline uses the `get_datasets` factory function with `task_type='image'` [train_image.py:75](). This triggers logic in the dataset loader to look for morphological feature keys (e.g., `control_CP` and `target_CP`) rather than gene expression keys.

When initializing the `VCModel`, the script maps the image feature dimensions to the model's `n_genes` and `n_emd` parameters [train_image.py:84-90]().

| Parameter | Source in `train_image.py` | Role in `VCModel` |
| :--- | :--- | :--- |
| `n_genes` | `meta['input_dim']` | Sets the input/output dimension of the Encoder/Decoder. |
| `n_emd` | `meta['input_dim']` | Sets the embedding dimension for feature projection. |
| `molecule_feature_dim` | `meta['mol_dim']` | Sets the input size for the Drug Adapter. |

**Sources:** [train_image.py:73-90](), [src/models.py:28-40]()

## Pipeline Architecture

The following diagram illustrates the relationship between the `train_image.py` execution flow and the underlying class entities.

### Logic to Code Entity Mapping
```mermaid
graph TD
    subgraph "CLI & Setup"
        A["parse_args()"] --> B["setup_seed()"]
        B --> C["get_datasets(task_type='image')"]
    end

    subgraph "Model & Trainer Initialization"
        C --> D["VCModel(n_genes=image_dim)"]
        D --> E["Trainer(task_type='gene')"]
    end

    subgraph "Execution Loop"
        E --> F["trainer.train_epoch()"]
        F --> G["trainer.evaluate()"]
        G --> H["torch.save(best_model.pt)"]
    end

    subgraph "Evaluation & Persistence"
        H --> I["calculate_metrics_per_sample()"]
        I --> J["save_to_HDF()"]
        I --> K["pd.DataFrame.to_csv()"]
    end

    style D stroke-width:2px
    style E stroke-width:2px
```
**Sources:** [train_image.py:61-149](), [src/trainer.py:44-77]()

## Key Components

### 1. Image Encoder Convention
The pipeline uses the argument `--image_encoder_type='Default'` [train_image.py:20](). In the current implementation of MVCBench, this refers to the use of pre-calculated **CellProfiler** features. These features represent morphological measurements (shape, texture, intensity) extracted from microscopy images. Unlike the transcriptomic pipeline which may use various gene encoders (e.g., STATE), the morphological pipeline focuses on the "Default" handcrafted features as the target space.

### 2. Metric Calculation
The function `calculate_metrics_per_sample` [train_image.py:40-59]() computes the following for every sample in the test set:
*   **Pearson Correlation Coefficient (PCC):** Calculated via `get_pcc` [train_image.py:52]().
*   **Root Mean Square Error (RMSE):** Calculated via `get_rmse` [train_image.py:53]().
*   **Systema Metrics:** If a `centroid` is provided in the dataset metadata, the script calculates `systema_pearson` and `systema_rmse` [train_image.py:55-57](). These metrics represent the correlation and error of the *perturbation vector* (the delta between the treated state and the population centroid) rather than the absolute feature values.

### 3. Output Structure
The script generates a standardized output directory based on the dataset and molecule feature [train_image.py:67-69]().

```text
results/
└── <dataset_name>_<split_type>/
    └── <molecule_feature>_Default/
        ├── best_model.pt                      # Saved PyTorch model
        ├── test_restruction_result_all_samples.csv  # Per-sample PCC/RMSE
        └── test_prediction_profile.h5         # Predicted vs True profiles (if enabled)
```
**Sources:** [train_image.py:67-69](), [train_image.py:134-146]()

## Data Flow Diagram

The following diagram traces the data from the HDF5 storage through the model to the final evaluation files.

### Data Processing Flow
```mermaid
flowchart LR
    subgraph "Data Storage"
        HDF5[(".h5 Dataset")]
    end

    subgraph "Data Loading (src/dataset.py)"
        DS["get_datasets()"]
        DL["DataLoader"]
    end

    subgraph "Prediction (train_image.py)"
        VC["VCModel.forward(x1, drug)"]
        X1["Control Profile (x1)"]
        DRUG["Drug Embedding"]
        PRED["Predicted Target (x2_pred)"]
    end

    subgraph "Metrics & Output"
        MET["calculate_metrics_per_sample"]
        CSV["test_restruction_result.csv"]
        H5_OUT["test_prediction_profile.h5"]
    end

    HDF5 --> DS
    DS --> DL
    DL --> X1
    DL --> DRUG
    X1 --> VC
    DRUG --> VC
    VC --> PRED
    PRED --> MET
    MET --> CSV
    PRED --> H5_OUT
```
**Sources:** [train_image.py:75-146](), [src/dataset.py:115-150]()

## Usage Example

To train a morphological prediction model on the `cpg0016` dataset using `KPGT` molecular embeddings:

```bash
python train_image.py \
    --dataset_name cpg0016 \
    --molecule_feature KPGT \
    --image_encoder_type Default \
    --batch_size 1024 \
    --n_epochs 100 \
    --save_dir_root ./results
```

**Sources:** [train_image.py:14-38]()

---