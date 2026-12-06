# Repository Structure and Quick Start

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [LICENSE](LICENSE)
- [README.md](README.md)
- [requirements.txt](requirements.txt)

</details>



This page provides a technical overview of the MVCBench codebase organization, environment configuration, and execution entry points. MVCBench is designed as a modular framework for evaluating molecular and gene representations in predicting drug-induced cellular phenotypes.

## Repository Layout

The repository is organized to separate core library logic from execution scripts and documentation.

| Directory | Description |
| :--- | :--- |
| `src/` | Core Python library containing model architectures, dataset loaders, trainers, and evaluation metrics. |
| `scripts/` | Shell scripts for automating large-scale batch benchmarking across different tasks. |
| `examples/` | Jupyter notebooks demonstrating pre-processing workflows, such as extracting molecular and gene embeddings. |
| `docs/` | Static website assets, including high-level documentation and benchmark result figures. |
| `data/` | (User-created) Default location for datasets and precomputed embeddings. |

### System Data Flow and Component Mapping

The following diagram illustrates how natural language tasks map to specific code entities and how data flows through the system components.

**MVCBench Component Interaction Diagram**
```mermaid
graph TD
    subgraph "Natural Language Space"
        Task1["Transcriptomic Prediction"]
        Task2["Morphological Prediction"]
        Task3["Multimodal Virtual Cell"]
    end

    subgraph "Code Entity Space (src/)"
        TG["train_gene.py"]
        TI["train_image.py"]
        TM["train_mvc.py"]
        
        DS["dataset.py: MVCDataset / BaseDataset"]
        MDL["models.py: VCModel / MVCModel"]
        TRN["trainer.py: Trainer"]
        MTR["metrics.py: compute_all_metrics"]
    end

    Task1 --> TG
    Task2 --> TI
    Task3 --> TM

    TG & TI & TM --> DS
    TG & TI --> MDL
    TM --> MDL
    
    TG & TI & TM --> TRN
    TRN --> MTR
    
    subgraph "Data Storage"
        ENV["VCBENCH_DATA_ROOT"]
        H5["HDF5 Profiles"]
        PKL["Pickle Embeddings"]
    end

    DS -.-> ENV
    ENV --> H5
    ENV --> PKL
```
Sources: `README.md` [1-32](), `src/dataset.py` [1-50](), `src/models.py` [1-40]()

---

## Environment Setup

### 1. Dependency Installation
MVCBench requires Python 3.11+ and specific versions of bioinformatics and deep learning libraries to ensure experimental reproducibility. Key dependencies include `torch`, `anndata`, `scanpy`, and `rdkit`.

```bash
pip install -r requirements.txt
```
Sources: `requirements.txt` [1-26]()

### 2. Data Root Configuration
The framework uses an environment variable `VCBENCH_DATA_ROOT` to locate datasets and molecular/gene representations. This allows the code to remain portable across different storage environments.

The system looks for data in the following priority:
1. The value of the `VCBENCH_DATA_ROOT` environment variable.
2. A local `./data` directory relative to the execution path.

**Example Setup:**
```bash
export VCBENCH_DATA_ROOT="/path/to/your/mvcbench_data"
```
Sources: `src/configs.py` [100-115]() (Note: Reference to path resolution logic)

---

## Core Execution Entry Points

MVCBench provides three main entry-point scripts in the root directory, each corresponding to a specific benchmark task.

### 1. Transcriptomic Prediction (`train_gene.py`)
Predicts gene expression changes (965-1000 Landmark genes) induced by drug perturbations.

*   **Model:** Uses `VCModel` with a `gene` decoder.
*   **Key Argument:** `--gene_encoder_type` (e.g., `Default`, `Geneformer`, `scGPT`).
*   **Usage:**
```bash
python train_gene.py --dataset LINCS2020 --molecule_feature ECFP4 --gene_encoder_type Default
```
Sources: `train_gene.py` [1-50]()

### 2. Morphological Prediction (`train_image.py`)
Predicts morphological feature changes (CellProfiler features) induced by drug perturbations.

*   **Model:** Uses `VCModel` with an `image` decoder.
*   **Key Argument:** `--image_encoder_type` (typically `Default` for precomputed CP features).
*   **Usage:**
```bash
python train_image.py --dataset cpg0016 --molecule_feature KPGT --image_encoder_type Default
```
Sources: `train_image.py` [1-50]()

### 3. Multimodal Virtual Cell (`train_mvc.py`)
Simultaneously predicts both transcriptomic and morphological responses using a joint latent space.

*   **Model:** Uses `MVCModel` (Dual encoders + Fusion layer + Dual decoders).
*   **Usage:**
```bash
python train_mvc.py --dataset MVC_BBBC047 --molecule_feature UniMolV2
```
Sources: `train_mvc.py` [1-50]()

---

## Automated Batch Benchmarking

The `scripts/` directory contains shell scripts to automate the evaluation of multiple representation combinations.

| Script | Purpose |
| :--- | :--- |
| `run_gene_batch.sh` | Sweeps through molecular features and gene encoders for transcriptomic tasks. |
| `run_image_batch.sh` | Evaluates molecular representations on morphological datasets (cpg0016, BBBC). |
| `run_mvc_batch.sh` | Executes the multimodal training pipeline across different feature sets. |

**Internal Logic Flow for Batch Scripts:**
```mermaid
graph LR
    subgraph "Execution Loop"
        SH["run_gene_batch.sh"] --> |"Loop Datasets"| D["LINCS, BBBC..."]
        D --> |"Loop Mol Features"| M["ECFP4, KPGT, UniMol..."]
        M --> |"Loop Gene Encoders"| G["Default, scGPT, UCE..."]
    end
    
    subgraph "Python Invocation"
        G --> PY["python train_gene.py"]
    end
    
    subgraph "Output Management"
        PY --> LOG["logs/dataset_mol_gene.log"]
        PY --> RES["results/dataset/"]
    end
```
Sources: `scripts/run_gene_batch.sh` [1-60](), `scripts/run_image_batch.sh` [1-40](), `scripts/run_mvc_batch.sh` [1-40]()

---