# Benchmarking Tasks and Experiments

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/__about__.py](Heimdall/__about__.py)
- [README.md](README.md)
- [pyproject.toml](pyproject.toml)

</details>



Heimdall is designed to provide a standardized framework for evaluating single-cell foundation model tokenizers across a diverse array of biological challenges. By decoupling the data representation from the downstream task, Heimdall allows researchers to benchmark how different tokenization strategies—such as gene identity ($F_g$), expression ($F_e$), and cell-level orchestration ($F_c$)—impact performance on specific biological questions.

The benchmarking suite is divided into two primary categories: **Cell-Level Tasks**, which focus on the intrinsic properties and identities of individual cells, and **Spatial and Interaction Tasks**, which evaluate the model's ability to capture the relationship between cells in a tissue context.

### Task Mapping Overview

The following diagram illustrates how biological questions are mapped to specific code entities within the Heimdall task system.

**Figure 1: Biological Question to Code Entity Mapping**
```mermaid
graph TD
    subgraph "Biological Questions"
        BQ1["What cell type is this?"]
        BQ2["What is the disease risk?"]
        BQ3["How do these cells interact?"]
        BQ4["What genes are missing?"]
    end

    subgraph "Code Entities (HeimdallTask)"
        T1["CellTypeAnnotationTask"]
        T2["ScdrsTask"]
        T3["CciTask"]
        T4["MlmTask"]
    end

    subgraph "Execution Logic"
        E1["LinearCellPredHead"]
        E2["SymmetricConcatReducer"]
        E3["LinearSeqPredHead"]
    end

    BQ1 --> T1
    BQ2 --> T2
    BQ3 --> T3
    BQ4 --> T4

    T1 --> E1
    T2 --> E1
    T3 --> E2
    T4 --> E3
```
Sources: [Heimdall/config/tasks/cta.yaml:1-10](), [Heimdall/config/tasks/scdrs.yaml:1-10](), [Heimdall/config/tasks/cci.yaml:1-10](), [Heimdall/config/tasks/mlm.yaml:1-10]()

---

### Cell-Level Tasks

Cell-level tasks focus on the properties of a single cell in isolation. These are the most common benchmarks for single-cell foundation models and include:

*   **Cell Type Annotation (CTA):** Predicting the discrete cell type label from a curated ontology.
*   **Masked Language Modeling (MLM):** A self-supervised pretraining task where specific gene tokens are masked, and the model must predict the original gene identity or expression value.
*   **Polygenic Disease Risk (scDRS):** Predicting the disease risk score of a cell based on genome-wide association studies (GWAS) mapped to single-cell expression profiles.
*   **Subtype Classification:** Finer-grained classification within a specific lineage (e.g., T-cell subsets).

These tasks typically utilize the `SingleInstanceDataset` [Heimdall/dataset.py:10-50]() and the `LinearCellPredHead` [Heimdall/model.py:450-500]().

For detailed information on implementation, dataset splits (e.g., Pancreas, Zheng68k), and evaluation metrics (F1-score, Accuracy), see **[Cell-Level Tasks: CTA, Pretraining, and Disease Risk (#7.1)]**.

---

### Spatial and Cell-Cell Interaction Tasks

Beyond individual cell properties, Heimdall benchmarks the model's ability to represent the spatial and communicative context of cells. These tasks often involve pairs of cells or neighborhood aggregations:

*   **Cell-Cell Interaction (CCI):** Predicting whether two cells are likely interacting based on ligand-receptor pair expression or spatial proximity.
*   **Cell-Cell Neighbor (CCN):** Predicting if two cells are spatial neighbors in a tissue slice.
*   **Spatial Density & Proportion:** Estimating the local density of specific cell types in a spatial neighborhood.
*   **Reverse Perturbation Prediction:** Predicting the transcriptional response of a cell to a specific genetic or chemical perturbation.

**Figure 2: Paired Task Architecture**
```mermaid
graph LR
    subgraph "Data Loading"
        D1["PairedInstanceDataset"]
    end

    subgraph "Backbone"
        B1["CellSentenceModel"]
    end

    subgraph "Pair Processing"
        R1["SymmetricConcatReducer"]
        R2["AsymmetricConcatReducer"]
    end

    subgraph "Prediction"
        H1["LinearCellPredHead"]
    end

    D1 -- "Cell A, Cell B" --> B1
    B1 -- "Embeddings" --> R1
    B1 -- "Embeddings" --> R2
    R1 --> H1
    R2 --> H1
```
Sources: [Heimdall/dataset.py:55-100](), [Heimdall/model.py:600-650](), [Heimdall/config/tasks/cci.yaml:1-20]()

These tasks utilize the `PairedInstanceDataset` [Heimdall/dataset.py:55-100]() and specialized `Reducer` classes to combine embeddings from two distinct cells before passing them to a prediction head.

For details on MERFISH datasets, spatial neighbor labeling, and perturbation modeling, see **[Spatial and Cell-Cell Interaction Tasks (#7.2)]**.

---

### Experiment Configuration

Experiments in Heimdall are defined using the Hydra configuration system. An experiment YAML file typically composes a dataset, one or more tasks, a model architecture, and a tokenizer setup.

| Experiment Type | Config Path Example | Primary Metric |
| :--- | :--- | :--- |
| CTA (Pancreas) | `+experiments=cta_pancreas` | Macro F1 |
| MLM (Pretraining) | `+experiments=mlm_scTab` | Cross Entropy |
| CCI (Spatial) | `+experiments=cci_merfish` | AUROC |
| scDRS (Disease) | `+experiments=scdrs_joint` | Pearson Correlation |

Sources: [README.md:45-59](), [Heimdall/config/experiments/cta_pancreas.yaml:1-15]()

---