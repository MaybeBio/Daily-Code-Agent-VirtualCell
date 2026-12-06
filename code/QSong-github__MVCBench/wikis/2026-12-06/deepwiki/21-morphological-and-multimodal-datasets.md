# Morphological and Multimodal Datasets

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [scripts/run_image_batch.sh](scripts/run_image_batch.sh)
- [scripts/run_mvc_batch.sh](scripts/run_mvc_batch.sh)
- [src/configs.py](src/configs.py)
- [src/dataset.py](src/dataset.py)

</details>



This page provides a technical deep dive into the morphological (image-based) and multimodal (MVC) datasets supported by MVCBench. It details the file structures, the data loading pipeline in `src/dataset.py`, and how these datasets are mapped within the system configuration.

## Overview of Dataset Types

MVCBench distinguishes between single-modality morphological tasks and dual-modality Multimodal Virtual Cell (MVC) tasks.

1.  **Morphological Datasets**: Focus on CellProfiler (CP) features extracted from microscopy images. Key datasets include `cpg0016`, `BBBC047_Image`, and `BBBC036_Image`.
2.  **Multimodal (MVC) Datasets**: Contain paired transcriptomic (GE) and morphological (CP) profiles for the same chemical perturbations. These are stored in aggregated HDF5 files containing both `_CP` and `_GE` keys.

Sources: [src/configs.py:16-25](), [scripts/run_image_batch.sh:18-19]()

## Data Configuration and Routing

The system uses a centralized registry in `src/configs.py` to map dataset aliases to physical HDF5 file paths. The `get_data_path` function implements routing logic to resolve these paths based on the `task_type`.

### Dataset Registry Mapping
| Dataset Alias | File Path (Relative to `VCBENCH_DATA_ROOT`) | Modality |
| :--- | :--- | :--- |
| `BBBC036_Image` | `Image/BBBC036_data.h5` | Morphological |
| `BBBC047_Image` | `Image/BBBC047_data.h5` | Morphological |
| `cpg0016` | `Image/cpg0016_data.h5` | Morphological |
| `MVC_BBBC047` | `MVC/MVC_BBBC047/Aggregated_CP_GE.h5` | Multimodal |
| `MVC_BBBC036` | `MVC/MVC_BBBC036/Aggregated_CP_GE.h5` | Multimodal |

Sources: [src/configs.py:16-25](), [src/configs.py:43-65]()

### Path Resolution Logic
The `get_data_path` function handles cases where shell scripts might pass a generic name like "BBBC036" while the task requires a specific modality. It automatically appends `_Image` or `_Gene` based on the `task_type` argument.

Sources: [src/configs.py:58-63]()

## Morphological Datasets (Single Modality)

Morphological data in MVCBench consists of high-dimensional vectors representing cellular features (e.g., area, intensity, texture) extracted via CellProfiler.

### Implementation: BaseDataset
For image-only tasks, the system utilizes the `BaseDataset` class. This class treats morphological features as the primary input/target, similar to how gene expression is handled in transcriptomic tasks.

**Key Data Flow for Image Tasks:**
1.  **Loading**: `load_from_HDF` retrieves morphological arrays.
2.  **Splitting**: `split_data` partitions the data based on `smiles_split` (default for image benchmarks).
3.  **Embedding**: Molecular features are loaded from `Molecular_representations/BBBCData` or `Molecular_representations/cpg0016`.
4.  **Centroid**: A morphological centroid is calculated from the training targets to support Systema metric evaluation.

Sources: [src/dataset.py:10-28](), [src/dataset.py:79-82](), [src/dataset.py:109-121]()

## Multimodal (MVC) Datasets (Paired Modalities)

MVC datasets are designed for the `MVCModel`, which predicts both gene expression and morphological changes simultaneously from a drug input.

### HDF5 Key Structure
Multimodal files (e.g., `Aggregated_CP_GE.h5`) follow a strict key naming convention required by the `MVCDataset` class:
*   `control_CP`: Morphological features of untreated cells.
*   `target_CP`: Morphological features of drug-treated cells.
*   `control_GE`: Gene expression of untreated cells.
*   `target_GE`: Gene expression of drug-treated cells.
*   `canonical_smiles`: SMILES strings for drug identification.

Sources: [src/dataset.py:128-133](), [src/dataset.py:165-166]()

### Implementation: MVCDataset
The `MVCDataset` class manages the retrieval of paired samples. Unlike the `BaseDataset`, it returns a dictionary to accommodate the multiple input/output streams required for multimodal fusion.

Sources: [src/dataset.py:30-52]()

## System Architecture: Data to Model Pipeline

The following diagram illustrates how the `get_datasets` factory function bridges the raw HDF5 storage to the model-ready PyTorch Dataset objects.

### Data Flow Architecture
```mermaid
graph TD
    subgraph "Storage Layer"
        HDF_IMG["Image/BBBC047_data.h5"]
        HDF_MVC["MVC_BBBC047/Aggregated_CP_GE.h5"]
        EMB_PICKLE["ECFP4_emb2048.pickle"]
    end

    subgraph "Logic: src/dataset.py"
        GDS["get_datasets(args, task_type)"]
        LOAD_H["load_from_HDF()"]
        SPLIT["split_data()"]
        B_DS["BaseDataset (Image)"]
        M_DS["MVCDataset (Paired)"]
    end

    subgraph "Execution: train_mvc.py / train_image.py"
        TRAINER["Trainer Class"]
        MODEL["MVCModel / VCModel"]
    end

    HDF_IMG -->|"task_type='image'"| LOAD_H
    HDF_MVC -->|"task_type='mvc'"| LOAD_H
    LOAD_H --> SPLIT
    SPLIT --> GDS
    EMB_PICKLE --> GDS
    
    GDS -->|"if task_type=='image'"| B_DS
    GDS -->|"if task_type=='mvc'"| M_DS
    
    B_DS --> TRAINER
    M_DS --> TRAINER
    TRAINER --> MODEL
```
Sources: [src/dataset.py:54-179](), [src/configs.py:43-65]()

## Multimodal Entity Mapping

This diagram maps the logical concepts of "Multimodal Profiles" to the specific code entities and HDF5 keys used within the `MVCDataset` and `MVCModel`.

### Code Entity Association
```mermaid
graph LR
    subgraph "Biological Modality"
        GE["Transcriptomics (GE)"]
        CP["Morphology (CP)"]
        DRUG["Chemical (Drug)"]
    end

    subgraph "Code Entity (src/dataset.py)"
        MVCDS["class MVCDataset"]
        KEY_GE_C["control_GE"]
        KEY_GE_T["target_GE"]
        KEY_CP_C["control_CP"]
        KEY_CP_T["target_CP"]
        KEY_MOL["mol_features"]
    end

    subgraph "Model Input (src/models.py)"
        MVCMOD["class MVCModel"]
        F_GE["gene_encoder"]
        F_CP["image_encoder"]
        F_DRUG["drug_adapter"]
    end

    GE --- KEY_GE_C
    GE --- KEY_GE_T
    CP --- KEY_CP_C
    CP --- KEY_CP_T
    DRUG --- KEY_MOL

    KEY_GE_C --> F_GE
    KEY_CP_C --> F_CP
    KEY_MOL --> F_DRUG
    
    MVCDS -->|"__getitem__ returns dict"| MVCMOD
```
Sources: [src/dataset.py:30-49](), [src/dataset.py:128-133](), [src/configs.py:23-24]()

## Execution Workflows

### Batch Processing for Image Tasks
The script `scripts/run_image_batch.sh` iterates through morphological datasets using the `Default` image encoder (CellProfiler features).

*   **Datasets**: `BBBC047`, `BBBC036`, `cpg0016`.
*   **Split Strategy**: `smiles_split`.
*   **Encoder**: `Default`.

Sources: [scripts/run_image_batch.sh:19-30](), [scripts/run_image_batch.sh:45-53]()

### Batch Processing for MVC Tasks
The script `scripts/run_mvc_batch.sh` handles the multimodal training loop.

*   **Datasets**: `MVC_BBBC047`, `MVC_BBBC036`.
*   **Learning Rate**: `1e-3`.
*   **Split Strategy**: `smiles_split`.

Sources: [scripts/run_mvc_batch.sh:13-19](), [scripts/run_mvc_batch.sh:43-51]()

---