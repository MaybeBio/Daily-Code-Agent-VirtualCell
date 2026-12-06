# Datasets and Data Organization

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [docs/index.html](docs/index.html)
- [src/configs.py](src/configs.py)
- [src/dataset.py](src/dataset.py)

</details>



This page provides a high-level reference for the datasets supported by MVCBench and the directory structure required for the benchmarking pipeline. MVCBench utilizes nearly 1.1 million drug-induced profiles across transcriptomic and morphological modalities to evaluate molecular and gene representations.

## Data Root and Environment Configuration

The MVCBench codebase relies on an environment variable `VCBENCH_DATA_ROOT` to locate all dataset files and precomputed embeddings [src/configs.py:4-4](). If this variable is not set, it defaults to the `./data` directory [src/configs.py:4-4]().

### Directory Hierarchy

The expected structure within `VCBENCH_DATA_ROOT` is organized by modality and source:

```mermaid
graph TD
    ROOT["VCBENCH_DATA_ROOT"]
    ROOT --> GENE["LINCS2020/ / CIGS/"]
    ROOT --> IMG["Image/"]
    ROOT --> MVC["MVC/"]
    ROOT --> TAHOE["Tahoe-100M/"]
    ROOT --> MOL["Molecular_representations/"]

    GENE --> G_H5["processed_data.h5"]
    IMG --> I_H5["BBBC036_data.h5 / cpg0016_data.h5"]
    MVC --> MVC_SUB["MVC_BBBC047/ / MVC_BBBC036/"]
    MVC_SUB --> MVC_H5["Aggregated_CP_GE.h5"]
    MOL --> MOL_SUB["BBBCData/ / cpg0016/ / LINCS/"]
    MOL_SUB --> EMB["*.pickle / *.pkl"]
```
**Sources:** [src/configs.py:4-41](), [src/dataset.py:79-90]()

## Dataset Mapping and Resolution

The `src/configs.py` file contains the `DATASET_FILES` registry, which maps human-readable dataset names to specific HDF5 file paths. The `get_data_path()` function handles the resolution logic, including special handling for the Tahoe-100M multi-plate dataset and task-specific suffixes [src/configs.py:6-65]().

### Supported Dataset Registry

| Dataset Name | Task Type | Source File | Description |
| :--- | :--- | :--- | :--- |
| `LINCS` | Gene | `LINCS2020/processed_data.h5` | L1000 Landmark genes |
| `LINCS965` | Gene | `LINCS2020/lincs_data965.h5` | Filtered LINCS subset |
| `CIGS` | Gene | `CIGS/CIGS_2Cell_lines.h5` | Multi-cell line gene expression |
| `BBBC036_Gene` | Gene | `MVC/CDRPBIO-BBBC036-Bray/Processed_Paired_GE.h5` | Transcriptomic part of BBBC036 |
| `BBBC036_Image`| Image | `Image/BBBC036_data.h5` | Morphological part of BBBC036 |
| `cpg0016` | Image | `Image/cpg0016_data.h5` | Large-scale imaging dataset |
| `MVC_BBBC047` | Multimodal | `MVC/MVC_BBBC047/Aggregated_CP_GE.h5` | Paired GE and CP features |

**Sources:** [src/configs.py:6-25](), [src/configs.py:43-65]()

## Data Formats and HDF5 Conventions

MVCBench uses HDF5 as the primary storage format for high-dimensional profiles. The `src/dataset.py` module implements logic to parse these files into PyTorch-compatible `Dataset` objects.

### Single-Modality Conventions
For gene and image tasks, the HDF5 files typically contain:
*   `control` or `x1`: The baseline state (unperturbed cell) [src/dataset.py:137-142]().
*   `target` or `x2`: The perturbed state (drug-treated cell) [src/dataset.py:147-152]().
*   `canonical_smiles`: SMILES strings used to map drug features [src/dataset.py:125-125]().

### Multimodal (MVC) Conventions
Multimodal datasets (prefixed with `MVC_`) contain paired features in a single file:
*   `control_GE` / `target_GE`: Transcriptomic profiles [src/dataset.py:131-131]().
*   `control_CP` / `target_CP`: Morphological (CellProfiler) profiles [src/dataset.py:130-130]().

## Transcriptomic Datasets

The transcriptomic datasets encompass large-scale perturbation screens. The `LINCS` and `CIGS` datasets provide the backbone for "Biological Focus" evaluation, while the `Tahoe-100M` dataset allows for plate-specific scaling tests.

For details on gene expression data keys (e.g., `sig`, `cid`) and biological context, see [Transcriptomic Datasets](#6.1).

**Sources:** [src/configs.py:7-14](), [src/configs.py:49-51]()

## Morphological and Multimodal Datasets

Morphological datasets utilize CellProfiler (CP) features extracted from high-content imaging. Multimodal datasets (MVC) represent the "Multimodal Virtual Cell" task, where the model must predict both transcriptomic and morphological responses simultaneously from a shared molecular representation.

For details on the `Aggregated_CP_GE.h5` format and CP feature dimensions, see [Morphological and Multimodal Datasets](#6.2).

**Sources:** [src/configs.py:16-24](), [src/dataset.py:30-52]()

## Molecular Representations

Precomputed molecular embeddings are stored as `.pickle` or `.pkl` files in the `Molecular_representations/` directory. The `EMBEDDING_FILES` dictionary in `configs.py` maps representation names (e.g., `UniMolV2`, `ECFP4`) to their respective filenames [src/configs.py:28-41]().

### Code-to-Data Mapping Logic

The following diagram illustrates how the `get_datasets` function in `src/dataset.py` bridges the natural language dataset names to the physical code entities and file paths.

```mermaid
graph LR
    subgraph "Natural Language Space"
        InputName["'LINCS965'"]
        InputFeat["'ECFP4'"]
    end

    subgraph "Code Entity Space (src/configs.py)"
        CFG_DATA["DATASET_FILES"]
        CFG_EMB["EMBEDDING_FILES"]
        PATH_FUNC["get_data_path()"]
    end

    subgraph "File System (VCBENCH_DATA_ROOT)"
        H5_FILE["LINCS2020/lincs_data965.h5"]
        PKL_FILE["Molecular_representations/LINCS/ECFP4_emb2048.pickle"]
    end

    InputName --> PATH_FUNC
    PATH_FUNC --> CFG_DATA
    CFG_DATA --> H5_FILE

    InputFeat --> CFG_EMB
    CFG_EMB --> PKL_FILE
```
**Sources:** [src/configs.py:6-41](), [src/dataset.py:54-98]()

## Dataset Splitting Strategies

The `get_datasets()` factory function supports multiple splitting strategies to ensure robust benchmarking:
*   `smiles_split`: Ensures the model generalizes to unseen chemical structures [src/dataset.py:74-74]().
*   `random_split`: Standard random partitioning [src/dataset.py:74-74]().
*   `cells_split`: Partitions data by cell line identifiers (`cid`) [src/dataset.py:71-72]().

**Sources:** [src/dataset.py:70-75]()

---