# MVCBench Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [docs/index.html](docs/index.html)
- [docs/static/images/Fig1.png](docs/static/images/Fig1.png)

</details>



**MVCBench** is a systematic benchmarking framework designed to evaluate how molecular and gene representation choices impact the prediction of drug-induced cellular phenotypes. By leveraging nearly **1.1 million drug-induced profiles** from transcriptomic and high-content imaging resources, it provides a rigorous environment for developing "Virtual Cell" models that can predict multi-view biological responses to chemical perturbations [`README.md:1-17`]().

The repository provides the necessary tools to train and evaluate models across three distinct tasks: transcriptomic response prediction, morphological phenotype prediction, and multimodal joint modeling.

### Scientific Goals and Benchmarking Philosophy

MVCBench is motivated by the need to understand the "performance asymmetry" between different biological modalities. The benchmark follows a progressive evaluation logic:
1.  **Chemical Focus:** Evaluating how different molecular encoders (e.g., ECFP4 vs. UniMolV2) capture structural information relevant to cellular changes.
2.  **Biological Focus:** Evaluating how gene representations (e.g., scGPT, Geneformer) act as biological priors for perturbation response.
3.  **Multimodal Virtual Cell:** Investigating how integrating transcriptomic and morphological signals improves overall predictive accuracy.

For a deep dive into the biological motivation and the 1.1M-profile dataset, see [Project Background and Scientific Goals](#1.1).

### Key Findings
*   **Modality Asymmetry:** Advanced 3D-aware molecular representations significantly improve morphological prediction but offer marginal gains for transcriptomic responses compared to classical fingerprints [`README.md:26-27`]().
*   **Task Specificity:** Task-specific gene representations often outperform general-purpose single-cell foundation models (scFMs) in perturbation-response tasks [`README.md:28-29`]().
*   **Multimodal Synergy:** Joint optimization across modalities consistently outperforms single-modality models by capturing orthogonal biological signals [`README.md:30-31`]().

### System Architecture and Code Entities

The following diagram illustrates how the natural language concepts of the benchmark map to specific classes and components within the `src/` directory.

**MVCBench Component Mapping**
```mermaid
graph TD
    subgraph "Natural Language Space"
        A["Transcriptomic Task"]
        B["Morphological Task"]
        C["Multimodal Task"]
        D["Molecular Reps"]
        E["Gene Reps"]
    end

    subgraph "Code Entity Space (src/)"
        A -->|executes| T1["train_gene.py"]
        B -->|executes| T2["train_image.py"]
        C -->|executes| T3["train_mvc.py"]
        
        T1 & T2 -->|instantiates| M1["VCModel (models.py)"]
        T3 -->|instantiates| M2["MVCModel (models.py)"]
        
        T1 & T2 & T3 -->|loads| DS["get_datasets (dataset.py)"]
        DS -->|references| CFG["DATASET_FILES (configs.py)"]
        
        M1 & M2 -->|initializes| BASE["BaseModel (models.py)"]
    end

    subgraph "Data Space"
        D -->|maps to| MR["Molecular_representations/"]
        E -->|maps to| GR["Gene_representations/"]
    end
```
Sources: [`README.md:16-31`](), [`src/models.py:12-25`](), [`src/dataset.py:166-180`](), [`src/configs.py:14-25`]().

### Repository Organization

The repository is structured to separate core logic from execution scripts and example workflows:

*   **`src/`**: The core library containing `models.py` (neural network architectures), `dataset.py` (HDF5 loading), `trainer.py` (training loops), and `metrics.py` (PCC, RMSE, and Systema metrics).
*   **`scripts/`**: Shell scripts for running large-scale batch experiments across different representation combinations.
*   **`examples/`**: Jupyter notebooks for pre-computing embeddings from raw SMILES or gene expression data.
*   **`docs/`**: Static assets and HTML for the project website.

The following diagram traces the data flow from raw inputs to evaluated metrics.

**Data Flow and Logic Execution**
```mermaid
graph LR
    subgraph "Input Processing"
        SMILES["SMILES Strings"] -->|Get_Molecular_Embedding.ipynb| MOL_EMB["Molecular Embeddings"]
        GE["Gene Expression"] -->|Get_STATE_Embedding.ipynb| GENE_EMB["Gene Embeddings"]
    end

    subgraph "Core Training Pipeline"
        MOL_EMB & GENE_EMB --> DS["BaseDataset (dataset.py)"]
        DS --> TRAIN["Trainer._compute_loss (trainer.py)"]
        TRAIN --> MODEL["VCModel / MVCModel (models.py)"]
    end

    subgraph "Evaluation"
        MODEL --> METRICS["compute_all_metrics (metrics.py)"]
        METRICS -->|Calculates| PCC["get_pcc"]
        METRICS -->|Calculates| SYS["Systema Metrics"]
    end
```
Sources: [`src/trainer.py:54-72`](), [`src/metrics.py:20-45`](), [`src/dataset.py:20-40`]().

### Quick Start and Setup
To begin using the benchmark, users must set the `VCBENCH_DATA_ROOT` environment variable and install dependencies from `requirements.txt`. Detailed setup instructions and repository layout can be found in [Repository Structure and Quick Start](#1.2).

---
**Child Pages:**
*   [Project Background and Scientific Goals](#1.1)
*   [Repository Structure and Quick Start](#1.2)

---