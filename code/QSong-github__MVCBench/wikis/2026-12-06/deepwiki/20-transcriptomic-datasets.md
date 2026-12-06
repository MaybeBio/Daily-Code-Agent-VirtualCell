# Transcriptomic Datasets

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [scripts/run_gene_batch.sh](scripts/run_gene_batch.sh)
- [src/configs.py](src/configs.py)
- [src/dataset.py](src/dataset.py)

</details>



This page details the transcriptomic (gene-expression) datasets used in MVCBench. These datasets form the backbone of Task 1 (Molecular Representation Benchmarking) and Task 2 (Gene Encoder Benchmarking). They encompass a wide variety of biological contexts, including large-scale perturbation screens (LINCS), specific cell-line studies (CIGS), and high-throughput plate-based assays (Tahoe-100M).

## Dataset Overview and Scale

The transcriptomic datasets are stored as HDF5 files and are accessed via the `get_data_path()` routing logic in `src/configs.py`. The repository distinguishes between "Basic" datasets used for general benchmarking and the massive "Tahoe" dataset used for testing scalability.

| Dataset Name | Biological Context | Number of Genes | Key Source File |
|:---|:---|:---|:---|
| **LINCS2020** | Broad drug perturbation screen (L1000) | 978 (Landmark) | `LINCS2020/processed_data.h5` |
| **LINCS965** | Filtered subset of LINCS2020 | 965 | `LINCS2020/lincs_data965.h5` |
| **CIGS** | Cancer-induced gene signatures | Variable | `CIGS/CIGS_2Cell_lines.h5` |
| **BBBC036_Gene** | CDRPBIO-BBBC036-Bray (Gene Modality) | ~1000 | `MVC/CDRPBIO-BBBC036-Bray/Processed_Paired_GE.h5` |
| **BBBC047_Gene** | CDRP-BBBC047-Bray (Gene Modality) | ~1000 | `MVC/CDRP-BBBC047-Bray/Processed_Paired_GE.h5` |
| **Tahoe-100M** | 14-plate large scale dataset | ~1000 | `Tahoe-100M/Tahoe_mini/P{1-14}/default.h5` |

Sources: `[src/configs.py:6-25]()`, `[scripts/run_gene_batch.sh:18-22]()`

## Data Format and HDF5 Structure

The system expects a standardized HDF5 format to ensure compatibility with the `load_from_HDF` utility and the `BaseDataset` class.

### HDF5 Internal Keys
The `get_datasets` factory function in `src/dataset.py` implements a priority-based key lookup to handle variations in naming conventions across different HDF5 sources:

*   **Control State (Input):** Looks for `control`, then `x1`, then `control_GE`. `[src/dataset.py:137-144]()`
*   **Target State (Ground Truth):** Looks for `target`, then `x2`, then `target_GE`. `[src/dataset.py:147-154]()`
*   **Identifiers:** Uses `canonical_smiles` to map samples to molecular embeddings. `[src/dataset.py:125-126]()`

### Data Flow: From HDF5 to Model Input
The following diagram illustrates how raw HDF5 data is transformed into tensors for the `VCModel`.

**Transcriptomic Data Loading Pipeline**
```mermaid
graph TD
    subgraph "Storage (HDF5)"
        H5["Dataset File (.h5)"]
        H5_C["'control' or 'x1'"]
        H5_T["'target' or 'x2'"]
        H5_S["'canonical_smiles'"]
    end

    subgraph "src/dataset.py (BaseDataset)"
        DS["BaseDataset Instance"]
        LD["load_from_HDF"]
        GET["__getitem__"]
    end

    subgraph "src/configs.py"
        EMB["EMBEDDING_FILES Map"]
        PKL["Pickle Embeddings"]
    end

    H5 --> LD
    LD --> DS
    H5_S --> PKL
    PKL --> DS
    
    DS -- "Index Access" --> GET
    GET -- "Tuple" --> OUT["(Control, Target, Drug_Emb, ID)"]
    OUT --> MODEL["VCModel (src/models.py)"]
```
Sources: `[src/dataset.py:10-28]()`, `[src/dataset.py:124-160]()`, `[src/configs.py:43-65]()`

## Specific Dataset Details

### LINCS (2020 and 965)
The Library of Integrated Network-Based Cellular Signatures (LINCS) L1000 dataset is the primary benchmark for drug-induced gene expression.
*   **LINCS2020:** The full processed version. `[src/configs.py:8]()`
*   **LINCS965:** A refined version focusing on 965 genes, often used for cross-dataset consistency. `[src/configs.py:9]()`

### BBBC Gene Modality
While BBBC036 and BBBC047 are famous for morphological (Image) data, MVCBench uses their transcriptomic counterparts (`Processed_Paired_GE.h5`) to facilitate multimodal benchmarking.
*   The `get_data_path` function automatically appends the `_Gene` suffix if the `task_type` is set to `'gene'`. `[src/configs.py:57-63]()`

### Tahoe-100M (The 14-Plate Dataset)
Tahoe is a massive dataset split into 14 plates (`P1` through `P14`).
*   **Implementation:** The `get_data_path` function contains a special logic branch for `Tahoe_` prefixes. `[src/configs.py:49-51]()`
*   **Pathing:** It resolves to `Tahoe-100M/Tahoe_mini/P{N}/default.h5`.
*   **Usage:** It is iterated over in `scripts/run_gene_batch.sh` to evaluate model performance across different experimental batches. `[scripts/run_gene_batch.sh:19-22]()`

## Implementation Logic

### Molecular Embedding Mapping
Transcriptomic datasets do not store raw molecular structures. Instead, the `get_datasets` function maps the `canonical_smiles` key found in the HDF5 to precomputed embeddings stored in `.pickle` or `.pkl` files.

*   **Subdirectory Routing:** Embeddings are categorized by dataset type (e.g., `Molecular_representations/BBBCData` or `Molecular_representations/Tahoe`). `[src/dataset.py:79-85]()`
*   **Fallback:** If a dataset-specific embedding is not found, the system defaults to a general directory. `[src/dataset.py:93-94]()`

### Centroid Computation
For the **Systema** metric (which measures how much a prediction deviates from the average perturbed state), the dataset loader computes a `centroid` during initialization.
*   **Logic:** The mean of all `target` profiles in the **training set** is calculated. `[src/dataset.py:120-121]()`
*   **Meta-info:** This centroid is passed in the `meta` dictionary to the trainer to facilitate metric calculation. `[src/dataset.py:176-177]()`

**Data Entity Association**
```mermaid
graph LR
    subgraph "Code Entity Space"
        CONFIG["src/configs.py: DATASET_FILES"]
        LOADER["src/dataset.py: get_datasets"]
        BASEDS["src/dataset.py: BaseDataset"]
        TRAINER["src/trainer.py: Trainer"]
    end

    subgraph "Natural Language / Data Space"
        DS_NAME["'LINCS' / 'Tahoe_P1'"]
        FEAT_NAME["'ECFP4' / 'UniMolV2'"]
        CENTROID["Perturbation Centroid"]
    end

    DS_NAME -- "Resolved by" --> CONFIG
    CONFIG -- "File Path" --> LOADER
    FEAT_NAME -- "Loads Pickle" --> LOADER
    LOADER -- "Instantiates" --> BASEDS
    BASEDS -- "Supplies Tensors" --> TRAINER
    LOADER -- "Calculates" --> CENTROID
    CENTROID -- "Stored in Meta" --> TRAINER
```

Sources: `[src/dataset.py:54-179]()`, `[src/configs.py:1-65]()`, `[scripts/run_gene_batch.sh:47-118]()`

---