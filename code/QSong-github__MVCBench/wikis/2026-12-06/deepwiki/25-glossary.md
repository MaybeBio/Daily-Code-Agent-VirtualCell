# Glossary

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [docs/index.html](docs/index.html)
- [src/configs.py](src/configs.py)
- [src/dataset.py](src/dataset.py)
- [src/metrics.py](src/metrics.py)
- [src/models.py](src/models.py)
- [src/utils.py](src/utils.py)
- [train_gene.py](train_gene.py)
- [train_mvc.py](train_mvc.py)

</details>



This page provides definitions for codebase-specific terms, biological jargon, and domain concepts utilized within the MVCBench framework. It serves as a technical reference for understanding the implementation details and data flow of the benchmarking system.

## Core Domain Concepts

### Multimodal Virtual Cell (MVC)
A holistic predictive system designed to model how drug treatments reshape cellular phenotypes across both transcriptional (gene expression) and morphological (imaging) landscapes simultaneously.
*   **Implementation:** Handled by the `MVCModel` class, which uses dual encoders for image and gene data, a drug adapter, and dual decoders for simultaneous prediction.
*   **Data Flow:** `MVCDataset` provides paired `control_cp`, `target_cp`, `control_ge`, and `target_ge` profiles to the model.

### Phenotype Prediction
The task of predicting the state of a cell (the "target") after being treated with a specific drug, given its initial state (the "control") and the chemical representation of the drug.
*   **Formula:** $Target = f(Control, Drug)$
*   **Code Pointer:** `VCModel.forward(x, drug_feat)` [src/models.py:46-51]().

### Systema Metrics
A specialized evaluation protocol that measures the "delta" or shift in cellular state relative to a population-wide perturbed centroid, rather than raw expression values. This helps evaluate if the model correctly predicts the *direction* of the drug-induced change.
*   **Centroid:** The mean of all target profiles in the training set.
*   **Implementation:** Calculated in `compute_all_metrics` by subtracting the centroid from both ground truth and predictions before computing PCC and RMSE.
*   **Code Pointer:** [src/metrics.py:50-61](), [src/dataset.py:99-122]().

### Molecular Representations (Drug Encoders)
Numerical embeddings of chemical structures used as input to the models. MVCBench supports 12 methods including classical fingerprints (ECFP4) and deep learning-based encoders (KPGT, UniMolV2).
*   **Registry:** Defined in `EMBEDDING_FILES` within the configuration.
*   **Code Pointer:** [src/configs.py:28-41]().

### Gene Representations (scFMs)
Single-cell Foundation Models (scFMs) used to encode transcriptomic data. These are evaluated as "Gene Encoders" in the benchmark.
*   **Examples:** Geneformer, scGPT, UCE.
*   **Code Pointer:** Referenced in CLI arguments for `train_gene.py` [train_gene.py:27]().

---

## Technical Entities and Data Flow

The following diagram illustrates the relationship between the high-level benchmark tasks and the specific code entities that implement them.

### Task to Code Entity Mapping
```mermaid
graph TD
    subgraph "Natural Language Space"
        T1["Transcriptomic Prediction (Task 1 & 2)"]
        T2["Morphological Prediction"]
        T3["Multimodal Virtual Cell (Task 3)"]
    end

    subgraph "Code Entity Space"
        TG["train_gene.py"]
        TI["train_image.py"]
        TM["train_mvc.py"]
        
        VCM["VCModel (src/models.py)"]
        MVCM["MVCModel (src/models.py)"]
        
        BDS["BaseDataset (src/dataset.py)"]
        MVDS["MVCDataset (src/dataset.py)"]
    end

    T1 --> TG
    T2 --> TI
    T3 --> TM

    TG --> VCM
    TI --> VCM
    TM --> MVCM

    TG --> BDS
    TI --> BDS
    TM --> MVDS
```
**Sources:** [train_gene.py:10-15](), [train_mvc.py:9-14](), [src/models.py:10-112](), [src/dataset.py:10-53]().

---

## Data Structures and Abbreviations

| Term | Full Name / Description | Code Reference |
| :--- | :--- | :--- |
| **CP** | CellProfiler features (Morphological modality) | `control_cp`, `target_cp` in [src/dataset.py:43-46]() |
| **GE** | Gene Expression features (Transcriptomic modality) | `control_ge`, `target_ge` in [src/dataset.py:43-46]() |
| **PCC** | Pearson Correlation Coefficient | `get_pcc` in [src/metrics.py:6-24]() |
| **RMSE** | Root Mean Square Error | `get_rmse` in [src/metrics.py:26-30]() |
| **HDF5** | Hierarchical Data Format version 5 (Standard storage) | `load_from_HDF` in [src/utils.py:24-32]() |
| **SMILES** | Simplified Molecular Input Line Entry System | `canonical_smiles` key in [src/dataset.py:125]() |

---

## Model Architecture Details

The MVCBench architecture relies on a "Drug Adapter" to bridge chemical space with biological latent space.

### MVCModel Data Flow Diagram
```mermaid
graph LR
    subgraph "Inputs"
        IMG["Image (Control CP)"]
        GEN["Gene (Control GE)"]
        DRUG["Drug (Mol Feature)"]
    end

    subgraph "MVCModel (src/models.py)"
        ECP["enc_cp (Sequential)"]
        EGE["enc_ge (Sequential)"]
        DAD["drug_adapter (Sequential)"]
        FUS["fusion (Sequential)"]
        DCP["dec_cp (Linear)"]
        DGE["dec_ge (Linear)"]
    end

    IMG --> ECP
    GEN --> EGE
    DRUG --> DAD
    
    ECP --> FUS
    EGE --> FUS
    DAD --> FUS
    
    FUS --> DCP
    FUS --> DGE
    
    DCP --> P1["Pred Target CP"]
    DGE --> P2["Pred Target GE"]
```
**Sources:** [src/models.py:53-110](), [train_mvc.py:156]()

---

## Data Splitting Strategies

MVCBench implements three primary data splitting strategies to evaluate model generalization:

1.  **Random Split (`random_split`):** Standard random partitioning of samples.
2.  **SMILES Split (`smiles_split`):** Ensures that the same chemical structure (SMILES) does not appear in both training and test sets. This evaluates the model's ability to generalize to **unseen drugs**.
3.  **Cells Split (`cells_split`):** Ensures that specific cell lines are held out, evaluating generalization to **unseen biological contexts**.

**Implementation:** Handled by the `split_data` and `split_data_cid` functions in `src/utils.py` and invoked via `get_datasets` in `src/dataset.py`.
**Sources:** [src/utils.py:212-214](), [src/dataset.py:71-74]().