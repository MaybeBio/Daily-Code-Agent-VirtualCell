# Heimdall Overview

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/__about__.py](Heimdall/__about__.py)
- [Heimdall/cell_representations.py](Heimdall/cell_representations.py)
- [Heimdall/fc.py](Heimdall/fc.py)
- [Heimdall/fe.py](Heimdall/fe.py)
- [Heimdall/fg.py](Heimdall/fg.py)
- [Heimdall/utils.py](Heimdall/utils.py)
- [README.md](README.md)
- [docs/source/intro.md](docs/source/intro.md)
- [pyproject.toml](pyproject.toml)

</details>



Heimdall is a modular Python framework designed for implementing, evaluating, and benchmarking tokenization strategies in single-cell foundation models [README.md:5-11](). It provides a standardized pipeline to transform raw single-cell data (typically in `.h5ad` format) into structured embeddings suitable for deep learning architectures like Transformers [Heimdall/cell_representations.py:11-26]().

The core philosophy of Heimdall is the decomposition of cell tokenization into three distinct, interoperable layers: **Fg** (Gene Identity), **Fe** (Expression Value), and **Fc** (Cell-level Orchestration) [Heimdall/cell_representations.py:51]().

## Key Concepts

Heimdall abstracts the complexity of single-cell data processing into several high-level components:

*   **CellRepresentation**: The central orchestrator that manages `AnnData` loading, Ensembl ID mapping, and the initialization of the tokenization layers [Heimdall/cell_representations.py:49-107]().
*   **The Fg/Fe/Fc Pipeline**: A modular approach to tokenization where gene identities (Fg) and expression values (Fe) are processed independently before being combined and ordered at the cell level (Fc) [Heimdall/fc.py:54-104]().
*   **Task-Based Learning**: A system for defining multiple biological downstream tasks (e.g., cell type annotation, spatial interaction) that can be trained simultaneously or sequentially [Heimdall/cell_representations.py:135-149]().
*   **Hydra Configuration**: A hierarchical configuration system that allows users to swap models, datasets, and tokenizers without changing the underlying code [pyproject.toml:18]().

For a step-by-step guide on setting up the environment and running your first experiment, see [Getting Started: Installation and Quick-Start](#1.1).

## System Architecture

The following diagram illustrates how the natural language concepts of "Single-Cell Tokenization" map to specific code entities within the Heimdall repository.

### Conceptual to Code Mapping
The `CellRepresentation` class acts as the bridge between raw data and the model-ready tensors.

```mermaid
graph TD
    subgraph "Natural Language Space"
        A["Single-Cell Dataset"]
        B["Gene Identity"]
        C["Expression Levels"]
        D["Token Sequencing"]
    end

    subgraph "Code Entity Space"
        A1["CellRepresentation"]
        B1["Fg (Feature Gene)"]
        C1["Fe (Feature Expression)"]
        D1["Fc (Feature Cell)"]
    end

    A --> A1
    B --> B1
    C --> C1
    D --> D1

    A1 -- "contains" --> B1
    A1 -- "contains" --> C1
    A1 -- "contains" --> D1
    
    style A1 stroke-width:2px
    style B1 stroke-width:2px
    style C1 stroke-width:2px
    style D1 stroke-width:2px
```
**Sources:** [Heimdall/cell_representations.py:49-69](), [Heimdall/fg.py:20-39](), [Heimdall/fe.py:16-44](), [Heimdall/fc.py:18-52]()

## The Tokenization Pipeline

Heimdall's primary innovation is the structured flow of data through three layers of abstraction. This allows researchers to benchmark, for example, how different gene embeddings (Fg) affect performance while keeping the expression binning (Fe) constant.

1.  **Fg (Feature Gene)**: Maps gene identifiers (e.g., Ensembl IDs) to initial embeddings. It handles vocabulary management and special tokens like `<pad>` and `<mask>` [Heimdall/fg.py:72-96]().
2.  **Fe (Feature Expression)**: Converts continuous or count-based expression values into discrete tokens or normalized vectors, often using binning strategies [Heimdall/fe.py:140-181]().
3.  **Fc (Feature Cell)**: Orchestrates the outputs of Fg and Fe. It determines the sequence order (e.g., random, by expression, or by chromosome) and handles padding/truncation to a fixed `max_input_length` [Heimdall/fc.py:54-104]().

For a deep dive into the data flow and the mathematical implementation of these layers, see [Architecture Overview: The Tokenization Pipeline](#1.2).

### Data Flow Diagram
This diagram shows the relationship between the major classes and how they interact to produce model inputs.

```mermaid
graph LR
    subgraph "Data Source"
        AD["AnnData (.h5ad)"]
    end

    subgraph "Tokenization Subsystem"
        CR["CellRepresentation"]
        FG["Fg Class"]
        FE["Fe Class"]
        FC["Fc Class"]
    end

    subgraph "Model Entry"
        DS["Dataset/Dataloader"]
        HM["HeimdallModel"]
    end

    AD --> CR
    CR --> FG
    CR --> FE
    FG --> FC
    FE --> FC
    FC --> DS
    DS --> HM
```
**Sources:** [Heimdall/cell_representations.py:100-107](), [Heimdall/fc.py:67-75](), [Heimdall/utils.py:39-53]()

## Major Subsystems

| Subsystem | Key Classes / Files | Responsibility |
| :--- | :--- | :--- |
| **Data Loading** | `CellRepresentation`, `Dataset` | Loading `.h5ad`, managing Ensembl mappings, and caching preprocessed results [Heimdall/cell_representations.py:49](). |
| **Tokenizers** | `Fg`, `Fe`, `Fc` | Transforming raw counts and gene names into numerical tensors [Heimdall/fg.py:20](), [Heimdall/fe.py:16](), [Heimdall/fc.py:18](). |
| **Trainer** | `HeimdallTrainer` | Orchestrating the training loop, validation, and checkpointing using `accelerate` [Heimdall/cell_representations.py:14](). |
| **Config** | `Hydra`, `OmegaConf` | Managing experiment hyperparameters and component instantiation [Heimdall/utils.py:26](). |

Detailed documentation for each of these subsystems can be found in the child pages linked in the sidebar.

---