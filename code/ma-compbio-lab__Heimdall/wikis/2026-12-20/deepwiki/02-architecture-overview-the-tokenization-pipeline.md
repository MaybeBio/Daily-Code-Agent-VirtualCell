# Architecture Overview: The Tokenization Pipeline

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/cell_representations.py](Heimdall/cell_representations.py)
- [Heimdall/fc.py](Heimdall/fc.py)
- [Heimdall/fe.py](Heimdall/fe.py)
- [Heimdall/fg.py](Heimdall/fg.py)
- [Heimdall/utils.py](Heimdall/utils.py)
- [docs/source/_static/heimdall_framework.png](docs/source/_static/heimdall_framework.png)
- [tests/test_model.py](tests/test_model.py)
- [train.py](train.py)

</details>



The Heimdall tokenization pipeline is a three-layer abstraction designed to transform raw single-cell expression data into structured numerical inputs for transformer-based models. This modular architecture separates gene identity, expression values, and cell-level orchestration, allowing researchers to swap different biological priors (e.g., Gene2Vec vs. ESM2) and binning strategies without modifying the core model logic.

## The Three-Layer Decomposition (Fg, Fe, Fc)

Data flows through three distinct stages, referred to as the **F**eature layers:

1.  **Fg (Feature Gene)**: Maps gene identifiers (Ensembl IDs) to high-dimensional embeddings or vocabulary indices.
2.  **Fe (Feature Expression)**: Discretizes or transforms raw expression counts into numerical tokens.
3.  **Fc (Feature Cell)**: Orchestrates the combination of Fg and Fe outputs, handling sequence ordering, truncation, and padding.

### Data Flow Diagram

The following diagram illustrates the transformation of an `AnnData` object into the model-ready `inputs` dictionary.

```mermaid
graph TD
    subgraph "Raw Data Space"
        AD[".h5ad (AnnData)"]
    end

    subgraph "Code Entity Space: The Tokenizer Pipeline"
        CR["CellRepresentation"]
        FG["Fg (Gene Identity)"]
        FE["Fe (Expression)"]
        FC["Fc (Cell Orchestration)"]
    end

    AD -->|loaded by| CR
    CR -->|provides gene names| FG
    CR -->|provides counts| FE
    
    FG -->|identity_inputs| FC
    FE -->|expression_inputs| FC
    
    FC -->|Tailor/Order/Reduce| Batch["Model Inputs (Dict)"]
    
    subgraph "Output Space"
        Batch -->|"identity_inputs [B, L]"| M["HeimdallModel"]
        Batch -->|"expression_inputs [B, L]"| M
        Batch -->|"expression_padding [B, L]"| M
    end

    style CR stroke-width:2px
    style FG stroke-width:2px
    style FE stroke-width:2px
    style FC stroke-width:2px
```
**Sources:** [Heimdall/cell_representations.py:49-107](), [Heimdall/fc.py:18-53](), [Heimdall/fe.py:16-44](), [Heimdall/fg.py:20-49]()

---

## 1. Fg: Gene Identity Layer

The `Fg` class is an abstract base for mapping gene symbols to embeddings. It handles the alignment between the dataset's genes and a predefined gene vocabulary.

*   **Key Functionality**: It creates an `identity_embedding_index` in the `adata.var` table, marking genes that are "valid" (present in the vocabulary) [Heimdall/fg.py:52-70]().
*   **Special Tokens**: Manages `<pad>` and `<mask>` tokens, typically placed at the end of the vocabulary [Heimdall/fg.py:113-122]().
*   **Implementations**:
    *   `IdentityFg`: Maps genes to simple integer indices.
    *   `PretrainedFg`: Loads static embeddings (e.g., Gene2Vec, GenePT) and can perform PCA reduction to match the model's `d_model` [Heimdall/fg.py:147-198]().

**Sources:** [Heimdall/fg.py:20-49](), [Heimdall/fg.py:147-168]()

---

## 2. Fe: Expression Value Layer

The `Fe` class transforms continuous expression values into discrete tokens or normalized floats.

*   **Key Functionality**: It retrieves raw values from the `AnnData` CSR matrix using `_get_inputs_from_csr` [Heimdall/fe.py:55-72]().
*   **Binning Strategies**:
    *   `ScBERTBinningFe`: Implements scBERT-style binning where values are floored and capped [Heimdall/fe.py:140-178]().
    *   `BinningFe`: Implements scGPT-style quantile binning [Heimdall/fe.py:181-196]().
    *   `ZeroFe`: Returns zeros, used for gene-identity-only models like Geneformer.

**Sources:** [Heimdall/fe.py:16-44](), [Heimdall/fe.py:140-154]()

---

## 3. Fc: Cell-Level Orchestration

The `Fc` class acts as the "Glue" layer. It calls both `Fg` and `Fe` and then applies structural transformations to form a "cell sentence."

### Internal Logic of `Fc.__getitem__`
1.  **Retrieval**: Calls `self.fe[cell_index]` to get expression and gene indices [Heimdall/fc.py:67]().
2.  **Mapping**: Converts indices to Ensembl names and then to Fg indices [Heimdall/fc.py:69-70]().
3.  **Ordering**: Applies an `Order` strategy (e.g., `ExpressionOrder` to sort by highest expression, or `ChromosomeOrder`) [Heimdall/fc.py:87]().
4.  **Tailoring**: Applies a `Tailor` strategy to truncate or pad the sequence to `max_input_length` [Heimdall/fc.py:90-94]().

```mermaid
graph LR
    subgraph "Fc Orchestration"
        direction TB
        Step1["Get Indices (Fe)"]
        Step2["Get Identity (Fg)"]
        Step3["Apply Order Strategy"]
        Step4["Apply Tailor (Trunc/Pad)"]
        Step1 --> Step2 --> Step3 --> Step4
    end

    subgraph "Strategies"
        Order["RandomOrder<br/>ExpressionOrder<br/>ChromosomeOrder"]
        Tailor["ReorderTailor<br/>WeightedResampleTailor"]
    end

    Step3 -.-> Order
    Step4 -.-> Tailor
```
**Sources:** [Heimdall/fc.py:54-104](), [Heimdall/fc.py:18-53]()

---

## Integration with Data Loading

The `CellRepresentation` class initializes these layers based on the Hydra configuration. During the training loop, the `Dataset` object calls the `Fc` layer for every sample.

*   **Initialization**: `CellRepresentation.setup_tokenizer` instantiates `Fg`, `Fe`, and `Fc` using `instantiate_from_config` [Heimdall/cell_representations.py:155]().
*   **Collation**: The outputs from `Fc` (identity_inputs, expression_inputs, expression_padding) are aggregated into batches by the `get_collation_closure` utility [Heimdall/utils.py:34]().
*   **Input Keys**: The pipeline ensures the model receives a dictionary containing `INPUT_KEYS` defined in `Heimdall/utils.py`: `identity_inputs`, `expression_inputs`, `expression_padding`, and `masks` [Heimdall/utils.py:44-48]().

**Sources:** [Heimdall/cell_representations.py:49-107](), [Heimdall/utils.py:39-53](), [Heimdall/fc.py:98-102]()

---