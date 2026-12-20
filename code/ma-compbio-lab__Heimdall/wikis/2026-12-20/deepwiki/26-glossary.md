# Glossary

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [Heimdall/__about__.py](Heimdall/__about__.py)
- [Heimdall/cell_representations.py](Heimdall/cell_representations.py)
- [Heimdall/datasets.py](Heimdall/datasets.py)
- [Heimdall/fc.py](Heimdall/fc.py)
- [Heimdall/fe.py](Heimdall/fe.py)
- [Heimdall/fg.py](Heimdall/fg.py)
- [Heimdall/models/_setup.py](Heimdall/models/_setup.py)
- [Heimdall/samplers.py](Heimdall/samplers.py)
- [Heimdall/task.py](Heimdall/task.py)
- [Heimdall/trainer.py](Heimdall/trainer.py)
- [Heimdall/utils.py](Heimdall/utils.py)
- [LICENSE](LICENSE)
- [README.md](README.md)
- [pyproject.toml](pyproject.toml)
- [requirements.txt](requirements.txt)
- [tests/test_model.py](tests/test_model.py)
- [train.py](train.py)

</details>



This glossary defines technical terms, biological concepts, and framework-specific jargon used within the Heimdall codebase. Heimdall is a modular framework for tokenizing single-cell data into representations suitable for foundation models.

## Core Abstractions

### CellRepresentation
The central data management class that orchestrates the loading of `AnnData` objects, coordinates the three tokenization layers (Fg, Fe, Fc), and manages dataset splits and PyTorch `DataLoader` instantiation [Heimdall/cell_representations.py:49-107](). It serves as the primary interface between raw data and the training loop.

### Fg (Feature Gene)
The **Gene Identity Tokenization** layer. It maps gene identifiers (typically Ensembl IDs) to integer indices or dense embeddings [Heimdall/fg.py:20-49]().
*   **IdentityFg**: Maps genes to unique integer IDs based on their presence in the dataset.
*   **PretrainedFg**: Loads fixed embeddings from external sources (e.g., Gene2Vec, ESM2) and applies optional PCA reduction [Heimdall/fg.py:147-199]().

### Fe (Feature Expression)
The **Expression Value Tokenization** layer. It transforms continuous or count-based expression values into a format compatible with the model (e.g., binned integers or float scalars) [Heimdall/fe.py:16-45]().
*   **ScBERTBinningFe**: Implements scBERT-style binning where values are floored and capped [Heimdall/fe.py:140-171]().
*   **BinningFe**: Implements scGPT-style quantile binning [Heimdall/fe.py:181-197]().

### Fc (Feature Cell)
The **Cell-Level Orchestration** layer. It combines the outputs of `Fg` and `Fe` and applies "Tailoring" (padding/truncating) and "Ordering" (sorting genes by expression or chromosome) [Heimdall/fc.py:18-53]().

### System Data Flow
The following diagram illustrates how raw data is transformed into model inputs through the `CellRepresentation` and the `F-layers`.

**Data Transformation Pipeline**
```mermaid
graph TD
    subgraph "Natural Language Space"
        A["Raw .h5ad File"]
        B["Gene Symbols (e.g., GAPDH)"]
        C["Expression Counts (e.g., 4.5)"]
    end

    subgraph "Code Entity Space (Heimdall/cell_representations.py)"
        D["CellRepresentation.adata"]
        E["Fg.__getitem__"]
        F["Fe.__getitem__"]
        G["Fc.__getitem__"]
    end

    subgraph "Model Input Space"
        H["identity_inputs (LongTensor)"]
        I["expression_inputs (FloatTensor)"]
        J["HeimdallTrainer"]
    end

    A --> D
    D --> B
    D --> C
    B --> E
    C --> F
    E --> G
    F --> G
    G --> H
    G --> I
    H --> J
    I --> J
```
Sources: [Heimdall/cell_representations.py:49-107](), [Heimdall/fg.py:72-96](), [Heimdall/fe.py:171-179](), [Heimdall/fc.py:54-104]()

---

## Technical Terms & Framework Jargon

| Term | Definition | Code Pointer |
| :--- | :--- | :--- |
| **AnnData** | The standard Python object for single-cell data, containing `.X` (counts), `.obs` (cell metadata), and `.var` (gene metadata). | [Heimdall/cell_representations.py:11]() |
| **CSR / CSC** | Compressed Sparse Row/Column formats. Heimdall optimizes data loading by converting dense matrices to CSR for efficient indexing. | [Heimdall/fe.py:55-72]() |
| **Ensembl ID** | A persistent gene identifier (e.g., ENSG...). Heimdall uses these to ensure cross-dataset gene mapping. | [Heimdall/cell_representations.py:197-218]() |
| **Flash Attention** | An optimized attention implementation. Heimdall requires `bf16` precision when this is enabled. | [Heimdall/trainer.py:164-171]() |
| **Hydra** | The configuration framework used to compose experiments from YAML files. | [train.py:6-14]() |
| **Interaction Type** | In paired-cell tasks (e.g., Cell-Cell Interaction), defines the relationship key stored in `adata.obsp`. | [Heimdall/datasets.py:164-179]() |
| **Mixed Precision** | Training with `fp16` or `bf16` to save memory and speed up computation, managed via the `accelerate` library. | [Heimdall/trainer.py:15-16]() |
| **Precomputation Context** | A mechanism to cache model embeddings to disk, avoiding redundant forward passes during specific evaluation tasks. | [Heimdall/trainer.py:209-222]() |
| **Tailor** | A strategy within `Fc` to handle sequence length, such as `ReorderTailor` or `WeightedResampleTailor`. | [Heimdall/fc.py:50-52]() |

---

## Model Components

### HeimdallTrainer
The primary training engine. It handles the `accelerate` setup, the training loop, gradient accumulation, and logging to Weights & Biases (W&B) [Heimdall/trainer.py:46-127]().

### Reducer
Classes used in `PairedInstanceDataset` tasks to combine embeddings from two cells (e.g., `SumReducer`, `MeanReducer`, `SymmetricConcatReducer`) before passing them to a prediction head [tests/test_model.py:196-204]().

### System Architecture
The relationship between the trainer, the model, and the task-specific heads.

**Trainer and Model Interaction**
```mermaid
graph LR
    subgraph "Training Orchestration"
        T["HeimdallTrainer"]
        L["Loss Functions (Heimdall/losses.py)"]
        M["Metrics (torchmetrics)"]
    end

    subgraph "Neural Network (Heimdall/models/)"
        HM["HeimdallModel"]
        ENC["Encoder Backbone (Transformer)"]
        HEAD["PredictionHead (LinearCellPredHead)"]
    end

    T -- "calls" --> HM
    HM -- "encodes" --> ENC
    ENC -- "latents" --> HEAD
    HEAD -- "logits" --> T
    T -- "computes" --> L
    T -- "updates" --> M
```
Sources: [Heimdall/trainer.py:46-127](), [Heimdall/models/_setup.py](), [tests/test_model.py:160-172]()

---

## Biological Concepts

*   **Gene Panel**: The subset of genes selected for training/inference, often defined by Highly Variable Genes (HVGs) or a specific model's vocabulary [Heimdall/fe.py:129-138]().
*   **Cell Type Annotation (CTA)**: A classification task where the model predicts the cell type label (stored in `adata.obs`) for an individual cell [Heimdall/trainer.py:178-183]().
*   **Cell-Cell Interaction (CCI)**: A task involving pairs of cells, often using spatial proximity or ligand-receptor metadata stored in `adata.obsp` [Heimdall/datasets.py:143-152]().
*   **Chromosome Awareness**: Incorporating genomic location (chromosome and start position) into the tokenization process, as seen in models like UCE [Heimdall/fc.py:111-148]().

Sources:
- `Heimdall/cell_representations.py`
- `Heimdall/fg.py`
- `Heimdall/fe.py`
- `Heimdall/fc.py`
- `Heimdall/trainer.py`
- `Heimdall/datasets.py`
- `Heimdall/utils.py`
- `train.py`
- `tests/test_model.py`