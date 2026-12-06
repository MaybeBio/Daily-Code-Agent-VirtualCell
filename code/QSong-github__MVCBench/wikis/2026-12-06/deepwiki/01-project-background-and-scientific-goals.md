# Project Background and Scientific Goals

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [README.md](README.md)
- [docs/index.html](docs/index.html)

</details>



The primary objective of **MVCBench** is to provide a systematic framework for evaluating how different representation methods impact the prediction of drug-induced cellular phenotypes. By leveraging a massive dataset of 1.1 million profiles, the project aims to bridge the gap between chemical space and biological response across multiple modalities, specifically transcriptomics (gene expression) and morphology (high-content imaging) [README.md:14-17]().

### Biological Motivation and Dataset

A "Virtual Cell" is a computational model capable of predicting how a cell will respond to a specific drug treatment. In MVCBench, this response is captured through two orthogonal modalities:
1.  **Transcriptomic Modality:** Measured via L1000 or RNA-seq, representing the gene expression state [README.md:124-126]().
2.  **Morphological Modality:** Measured via CellProfiler features from Cell Painting images, representing the structural state of the cell [README.md:124-126]().

The benchmark utilizes a large-scale collection of approximately **1.1 million drug-induced profiles** [README.md:16-17](). This includes:
*   **Transcriptomic Data:** 5 major datasets including LINCS2020 and the 100-million-profile Tahoe dataset [docs/index.html:143-145]().
*   **Morphological Data:** 3 datasets including BBBC047 and cpg0016 [docs/index.html:143-145]().
*   **Multimodal Paired Data:** Profiles where both gene expression and imaging features are available for the same drug-cell combination [docs/index.html:128-131]().

### Scientific Goals and Progressive Evaluation Logic

MVCBench implements a three-part progressive evaluation logic designed to isolate the contributions of different representation components [docs/index.html:143-146]().

#### 1. Chemical Focus (Task 1)
This stage evaluates **Molecular Representation Methods**. The goal is to determine how well chemical structure encoders (e.g., KPGT, UniMol, ECFP4) can predict biological outcomes when the biological starting state is held constant [README.md:26-27]().
*   **Implementation:** Uses `VCModel` with a fixed "Default" gene encoder [src/models.py:38-40]().
*   **Key Question:** Does a 3D-aware molecular encoder predict phenotypes better than a 2D fingerprint?

#### 2. Biological Focus (Task 2)
This stage evaluates **Gene Representation Methods** (Single-cell Foundation Models or scFMs). It investigates how the initial state representation of a cell affects the accuracy of predicted drug responses [README.md:28-29]().
*   **Implementation:** Uses `VCModel` with a fixed molecular encoder (typically ECFP4) while swapping gene encoders like Geneformer or scGPT [scripts/run_gene_batch.sh:31-35]().
*   **Key Question:** Do general-purpose foundation models outperform task-specific gene representations in perturbation tasks?

#### 3. Multimodal Virtual Cell (Task 3)
The final stage focuses on the holistic construction of a virtual cell that predicts both modalities simultaneously [README.md:30-31]().
*   **Implementation:** Uses the `MVCModel`, which features dual encoders, a fusion layer, and dual decoders [src/models.py:101-110]().
*   **Key Question:** Does joint optimization of transcriptomic and morphological signals lead to better predictive performance than single-modality models?

### System Mapping: From Scientific Goals to Code Entities

The following diagram maps the high-level benchmarking tasks to the specific Python classes and scripts responsible for their execution.

**Scientific Task to Code Mapping**
```mermaid
graph TD
    subgraph "Scientific_Goals"
        G1["Task 1: Chemical Focus"]
        G2["Task 2: Biological Focus"]
        G3["Task 3: Multimodal Virtual Cell"]
    end

    subgraph "Code_Entity_Space"
        M1["VCModel (Single Modality)"]
        M2["MVCModel (Dual Modality)"]
        S1["train_gene.py / train_image.py"]
        S2["train_mvc.py"]
    end

    G1 -->|uses| M1
    G2 -->|uses| M1
    G3 -->|uses| M2

    M1 -->|executed_by| S1
    M2 -->|executed_by| S2

    subgraph "Logic_Flow"
        S1 -->|imports| C1["BaseModel (src/models.py)"]
        S2 -->|imports| C2["MVCModel (src/models.py)"]
    end
```
**Sources:** [src/models.py:38-40](), [src/models.py:101-105](), [scripts/run_gene_batch.sh:25-35]()

### Data Flow and Model Interaction

The benchmarking logic relies on a standardized data flow where molecular and biological embeddings are fused to predict a "Target State."

**MVCBench Data Flow Architecture**
```mermaid
flowchart LR
    subgraph "Input_Representations"
        direction TB
        Mol["Molecule Embedding (e.g., KPGT)"]
        Gene["Gene Embedding (e.g., scGPT)"]
    end

    subgraph "Model_Logic"
        direction TB
        Adapter["DrugAdapter (src/models.py)"]
        Fusion["FusionLayer (src/models.py)"]
        Decoder["Decoder (src/models.py)"]
    end

    Mol --> Adapter
    Gene --> Fusion
    Adapter --> Fusion
    Fusion --> Decoder
    Decoder --> Output["Predicted Phenotype (Δ State)"]

    subgraph "Evaluation_Metrics"
        direction TB
        PCC["get_pcc (src/metrics.py)"]
        RMSE["get_rmse (src/metrics.py)"]
        CPS["Systema (src/metrics.py)"]
    end

    Output --> PCC
    Output --> RMSE
    Output --> CPS
```
**Sources:** [src/models.py:65-75](), [src/metrics.py:11-25](), [src/trainer.py:72-85]()

### Key Technical Components

| Component | Code Entity | Description |
| :--- | :--- | :--- |
| **Molecule Encoder** | `self.drug_adapter` | A `nn.Sequential` MLP that maps molecular embeddings to the latent space [src/models.py:53-57](). |
| **Gene Encoder** | `self.gene_encoder` | A linear layer or precomputed embedding map for the initial cell state [src/models.py:48-51](). |
| **Prediction Head** | `self.decoder` | An MLP that projects fused embeddings back to the feature space (e.g., 978 landmark genes) [src/models.py:59-63](). |
| **Loss Function** | `_compute_loss` | Standardized MSE loss calculation between predicted and actual drug-induced changes [src/trainer.py:72-85](). |

**Sources:** [src/models.py:38-75](), [src/trainer.py:72-85]()

---