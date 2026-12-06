# Training Pipelines

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [train_gene.py](train_gene.py)
- [train_image.py](train_image.py)
- [train_mvc.py](train_mvc.py)

</details>



The MVCBench framework provides three primary entry-point scripts for training and evaluating virtual cell models. These scripts correspond to the three core benchmark tasks: predicting transcriptomic responses, predicting morphological responses, and the joint multimodal prediction of both modalities.

Each pipeline follows a consistent execution flow:
1.  **Argument Parsing**: Configures dataset selection, molecular/gene features, and hyperparameters.
2.  **Dataset Initialization**: Uses `get_datasets()` to load and split HDF5 data based on the specified task type.
3.  **Model Instantiation**: Initializes either `VCModel` (single-modality) or `MVCModel` (multimodal).
4.  **Trainer Dispatch**: Uses the `Trainer` class to manage the training loop and best-model checkpointing.
5.  **Evaluation & Export**: Reloads the best model to generate per-sample metrics (PCC, RMSE, Systema) and saves predicted profiles to HDF5.

### Pipeline Mapping to Benchmark Tasks

The following diagram illustrates how the top-level scripts interface with the core library and the underlying data space.

**Pipeline-to-Code Mapping**
```mermaid
graph TD
    subgraph "CLI Entry Points"
        TG["train_gene.py"]
        TI["train_image.py"]
        TM["train_mvc.py"]
    end

    subgraph "Core Logic (src/)"
        GD["get_datasets()"]
        VCM["VCModel"]
        MVCM["MVCModel"]
        TR["Trainer"]
    end

    subgraph "Task Types"
        T1["task_type='gene'"]
        T2["task_type='image'"]
        T3["task_type='mvc'"]
    end

    TG -->|calls| GD
    TG -->|init| VCM
    TG -->|task_type='gene'| TR

    TI -->|calls| GD
    TI -->|init| VCM
    TI -->|task_type='gene'| TR

    TM -->|calls| GD
    TM -->|init| MVCM
    TM -->|task_type='mvc'| TR

    GD -.-> T1
    GD -.-> T2
    GD -.-> T3
```
Sources: [train_gene.py:102-127](), [train_image.py:75-93](), [train_mvc.py:89-112]()

---

### 3.1 Transcriptomic Prediction Pipeline (`train_gene.py`)

This pipeline focuses on Task 1 (Chemical Focus) and Task 2 (Biological Focus) by predicting post-perturbation gene expression profiles. It supports various gene encoders (e.g., `scGPT`, `Default`) and molecular features (e.g., `KPGT`, `ECFP4`).

*   **Key Logic**: Uses `VCModel` to map a control gene expression and a drug embedding to a predicted target expression.
*   **Metrics**: Calculates standard Pearson Correlation Coefficient (PCC) and RMSE, alongside **Systema** variants which measure the delta from the dataset centroid to account for high baseline similarity in gene expression data.
*   **Outputs**: Generates `test_restruction_result_all_samples.csv` for per-sample analysis and an HDF5 file containing the full predicted gene profiles.

For details, see [Transcriptomic Prediction Pipeline (train_gene.py)](#3.1).

Sources: [train_gene.py:17-44](), [train_gene.py:115-122](), [train_gene.py:46-78]()

---

### 3.2 Morphological Prediction Pipeline (`train_image.py`)

This pipeline evaluates the model's ability to predict morphological changes using CellProfiler features. While it reuses the `VCModel` architecture, it adapts the input dimensions to match image feature vectors.

*   **Data Handling**: The script sets `task_type='image'` when calling `get_datasets()`, which triggers the loading of image-specific keys (e.g., `control_CP`) from the HDF5 files.
*   **Feature Convention**: Typically uses `image_encoder_type='Default'`, representing pre-extracted CellProfiler features from datasets like `cpg0016` or `BBBC047`.
*   **Trainer Reuse**: Despite handling image data, it initializes the `Trainer` with `task_type='gene'` because the underlying mathematical objective (single-modality MSE) is identical to the gene prediction task.

For details, see [Morphological Prediction Pipeline (train_image.py)](#3.2).

Sources: [train_image.py:75-75](), [train_image.py:84-90](), [train_image.py:93-93]()

---

### 3.3 Multimodal Virtual Cell Pipeline (`train_mvc.py`)

The Multimodal Virtual Cell (MVC) pipeline represents the most complex task, requiring the simultaneous prediction of both transcriptomic and morphological responses from paired control inputs and a drug perturbation.

**MVC Data Flow and Entity Mapping**
```mermaid
graph LR
    subgraph "Input Space"
        C_CP["batch['control_cp']"]
        C_GE["batch['control_ge']"]
        DRUG["batch['drug']"]
    end

    subgraph "Model Entities (MVCModel)"
        ENC_CP["image_encoder"]
        ENC_GE["gene_encoder"]
        ADAPT["drug_adapter"]
        FUSE["fusion_layer"]
        DEC_CP["image_decoder"]
        DEC_GE["gene_decoder"]
    end

    subgraph "Output Space"
        P_CP["pred_cp"]
        P_GE["pred_ge"]
    end

    C_CP --> ENC_CP
    C_GE --> ENC_GE
    DRUG --> ADAPT
    ENC_CP & ENC_GE & ADAPT --> FUSE
    FUSE --> DEC_CP & DEC_GE
    DEC_CP --> P_CP
    DEC_GE --> P_GE
```
Sources: [train_mvc.py:146-156](), [src/models.py:101-140]() (inferred from MVCModel structure)

*   **Composite Loss**: The `Trainer` computes a joint loss, typically the sum of MSE for the image modality and MSE for the gene modality.
*   **Dual Metrics**: The script calculates separate PCC and RMSE scores for both `cp` (CellProfiler) and `ge` (Gene Expression) outputs, saving them into a unified results table.
*   **Persistence**: Saves two distinct sets of predicted profiles into the HDF5 output to allow for modality-specific downstream analysis.

For details, see [Multimodal Virtual Cell Pipeline (train_mvc.py)](#3.3).

Sources: [train_mvc.py:111-112](), [train_mvc.py:181-200](), [train_mvc.py:142-165]()

---