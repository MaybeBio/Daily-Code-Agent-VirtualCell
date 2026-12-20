# Tokenization: Fg, Fe, and Fc Layers

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/fc.py](Heimdall/fc.py)
- [Heimdall/fe.py](Heimdall/fe.py)
- [Heimdall/fg.py](Heimdall/fg.py)
- [tests/test_utils.py](tests/test_utils.py)

</details>



The Heimdall tokenization system decomposes single-cell data into three distinct layers of abstraction. This modularity allows the framework to support various foundation models (e.g., scGPT, Geneformer, UCE) by mixing and matching how gene identities, expression values, and cell-level structures are processed.

### The Three-Layer Decomposition

The pipeline transforms raw count data from a `CellRepresentation` into tensor inputs suitable for neural encoders.

1.  **Fg (Feature Gene)**: Handles the **identity** of genes. It maps gene names (e.g., Ensembl IDs) to either discrete vocabulary indices or continuous pretrained embeddings.
2.  **Fe (Feature Expression)**: Handles the **value** of gene expression. It transforms raw or normalized counts into tokens via binning or identity mappings.
3.  **Fc (Feature Cell)**: Orchestrates the **interaction** between Fg and Fe. it determines the sequence length, gene ordering (e.g., by expression or chromosome), and handles padding/masking.

### System Architecture Overview

The following diagram illustrates how these components interact within the `Fc` class to produce the final model inputs.

**Tokenization Data Flow**
```mermaid
graph TD
    subgraph "Code Entity Space"
        CR["CellRepresentation (data)"]
        FC["Fc (Orchestrator)"]
        FG["Fg (Gene Identity)"]
        FE["Fe (Expression Value)"]
        T["Tailor (Strategy)"]
        O["Order (Strategy)"]
    end

    CR -->|"cell_index"| FC
    FC -->|"cell_index"| FE
    FE -->|"raw_counts"| FE_Proc["Binning/Processing"]
    FE_Proc -->|"expression_inputs"| FC
    
    FC -->|"gene_names"| FG
    FG -->|"identity_mapping"| FG_Proc["Embedding/Vocab Index"]
    FG_Proc -->|"identity_inputs"| FC

    FC --> O
    O -->|"sorted_indices"| T
    T -->|"truncated/padded"| Final["identity_inputs, expression_inputs"]
```
Sources: [Heimdall/fc.py:18-104](), [Heimdall/fg.py:20-48](), [Heimdall/fe.py:16-45]()

---

### [Fg: Gene Identity Tokenization](#3.1)

The `Fg` layer is responsible for defining what a "gene" is to the model. It manages the vocabulary and provides the mapping from biological identifiers to the model's internal representation.

*   **Key Implementations**: Includes `IdentityFg` for standard vocabulary lookups and `PretrainedFg` for loading weights from external models like Gene2Vec or ESM2 [Heimdall/fg.py:147-168]().
*   **Dimensionality Management**: Supports `pca_reduction` to align high-dimensional pretrained embeddings with the model's hidden dimension [Heimdall/fg.py:197-205]().
*   **Special Tokens**: Reserves indices for `<PAD>` and `<MASK>` tokens based on the calculated `vocab_size` [Heimdall/fg.py:43-45]().

For details, see [Fg: Gene Identity Tokenization](#3.1).

Sources: [Heimdall/fg.py:20-70]()

---

### [Fe: Expression Value Tokenization](#3.2)

The `Fe` layer transforms numerical expression values into a format the encoder can ingest. This often involves discretization to treat expression as a "language."

*   **Binning Strategies**: Implements `ScBERTBinningFe` (fixed capping) [Heimdall/fe.py:140-153]() and `BinningFe` (scGPT-style quantile binning) [Heimdall/fe.py:181-200]().
*   **Zero Handling**: Optionally drops zero-expression genes to create sparse "sentences" of active genes [Heimdall/fe.py:63-67]().
*   **Data Access**: Efficiently retrieves values from `CellRepresentation` using CSR-optimized methods [Heimdall/fe.py:55-72]().

For details, see [Fe: Expression Value Tokenization](#3.2).

Sources: [Heimdall/fe.py:16-45](), [Heimdall/utils.py:1-20]()

---

### [Fc: Cell-Level Orchestration, Ordering, and Tailoring](#3.3)

The `Fc` class is the top-level coordinator. It ensures that the outputs from `Fg` and `Fe` are aligned and formatted into fixed-length or variable-length sequences.

*   **Ordering**: Determines the sequence of genes (e.g., `ExpressionOrder` for descending values or `ChromosomeOrder` for genomic position) [Heimdall/fc.py:51-52]().
*   **Tailoring**: Manages sequence length via `Tailor` strategies, handling truncation and padding to `max_input_length` [Heimdall/fc.py:89-94]().
*   **Genomic Awareness**: `ChromosomeAwareFc` provides additional metadata for models like UCE that require chromosome indices and gene start positions [Heimdall/fc.py:111-146]().

**Fc Component Mapping**
```mermaid
graph LR
    subgraph "Fc Orchestration [Heimdall/fc.py]"
        FC_GET["__getitem__"]
        ORDER["Order Strategy [self.order]"]
        TAILOR["Tailor Strategy [self.tailor]"]
        REDUCE["Reduce Strategy [self.reduce]"]
    end

    FC_GET --> ORDER
    ORDER --> TAILOR
    TAILOR --> REDUCE
    REDUCE --> OUT["Model Tensors"]
```

For details, see [Fc: Cell-Level Orchestration, Ordering, and Tailoring](#3.3).

Sources: [Heimdall/fc.py:18-53](), [Heimdall/fc.py:111-148]()

---