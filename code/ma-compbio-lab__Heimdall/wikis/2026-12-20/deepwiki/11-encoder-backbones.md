# Encoder Backbones

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/embedding.py](Heimdall/embedding.py)
- [Heimdall/models/__init__.py](Heimdall/models/__init__.py)
- [Heimdall/models/_head.py](Heimdall/models/_head.py)
- [Heimdall/models/_models.py](Heimdall/models/_models.py)
- [Heimdall/models/_reducers.py](Heimdall/models/_reducers.py)
- [sweeps/base_sweep.yaml](sweeps/base_sweep.yaml)

</details>



The Encoder Backbone is the central component of the `HeimdallModel` [Heimdall/models/_models.py:15-51](). It is responsible for transforming tokenized cell data—provided by the `Fg`, `Fe`, and `Fc` layers—into a dense vector representation. This page details the base abstraction `CellSentenceModel` and its concrete implementations, ranging from simple averaging to complex Transformers.

## CellSentenceModel Base Class

`CellSentenceModel` serves as the abstract base class for all sequence-based cell encoders [Heimdall/models/_models.py:128-189](). It manages the wiring between the tokenization layers and the neural architecture, specifically handling:

*   **Embedding Layer Initialization**: It instantiates `gene_embeddings` and `expression_embeddings` by looking up parameters from the `Fg` and `Fe` configurations [Heimdall/models/_models.py:156-168]().
*   **Positional Encodings**: Supports three modes: `None`, `BERT` (learnable embeddings), and `sincos` (fixed sinusoidal encodings) [Heimdall/models/_models.py:171-180]().
*   **CLS Token**: Initializes a learnable `[CLS]` token parameter [Heimdall/models/_models.py:185]().
*   **Input Embedding Logic**: The `embed_inputs` method (partially shown in [Heimdall/models/_models.py:190-193]()) combines gene identity and expression values into a single sequence of vectors.

### Data Flow: From Tokens to Embeddings

The following diagram illustrates how `CellSentenceModel` orchestrates the conversion of input tokens into a unified sequence for the encoder.

**Figure 1: Embedding Layer Wiring**
```mermaid
graph TD
    subgraph "Input Space"
        ID["identity_inputs (Fg)"]
        EX["expression_inputs (Fe)"]
    end

    subgraph "CellSentenceModel [Heimdall/models/_models.py:128]"
        GE["gene_embeddings (nn.Embedding)"]
        EE["expression_embeddings (nn.Module)"]
        PE["position_embeddings (PositionalEncoding)"]
        CLS["cls_token (nn.Parameter)"]
        
        ID --> GE
        EX --> EE
        
        GE --> COMB["Combine (Sum/Concat)"]
        EE --> COMB
        
        CLS --> SEQ["Sequence: [CLS, Gene_1, ..., Gene_N]"]
        COMB --> SEQ
        PE -.->|Add| SEQ
    end

    SEQ --> BACKBONE["Encoder Backbone (Transformer/Average/etc)"]
```
**Sources:** [Heimdall/models/_models.py:156-193](), [Heimdall/embedding.py:9-33]()

---

## Concrete Implementations

### 1. Transformer
The `Transformer` class is the primary backbone for learning complex gene-gene interactions [Heimdall/models/_models.py:15](). It utilizes a standard `TransformerEncoder` stack.

*   **Flash Attention**: Supports optimized attention mechanisms if configured.
*   **Pooling**: Typically uses the `[CLS]` token representation for cell-level tasks [Heimdall/models/_head.py:48-49]().
*   **Output**: Returns a `TransformerOutput` dataclass containing logits, sequence embeddings, and the CLS embedding [Heimdall/models/_head.py:10-16]().

### 2. Average and ExpressionWeightedSum
These are non-attentive backbones used for baselines or computationally efficient representations.

*   **Average**: Computes the simple mean of all gene embeddings in the cell sentence [Heimdall/models/_models.py:11]().
*   **ExpressionWeightedSum**: Computes a weighted sum of gene embeddings, where the weights are derived from the gene's expression values [Heimdall/models/_models.py:13]().

### 3. ExpressionOnly
A specialized "null" backbone that bypasses the embedding process entirely [Heimdall/models/_models.py:104-127](). It simply extracts the raw `expression_inputs` and passes them directly to the prediction heads. This is used for standard logistic regression or MLP baselines on raw counts.

---

## Positional Encoding Options

Heimdall provides flexible positional encoding via the `PositionalEncoding` class [Heimdall/embedding.py:9-33]().

| Strategy | Implementation | Description |
| :--- | :--- | :--- |
| `BERT` | `nn.Embedding` | Learnable weights for each position up to `max_input_length`. |
| `sincos` | `PositionalEncoding` | Fixed sinusoidal encodings using sine and cosine functions of different frequencies. |
| `None` | `None` | No positional information is added (permutation invariant). |

**Sources:** [Heimdall/embedding.py:9-33](), [Heimdall/models/_models.py:171-180]()

---

## Prediction Heads and Reducers

Once the backbone produces a cell embedding, it is processed by a **Head** for the specific subtask. If the task involves pairs of cells (e.g., spatial interactions), a **Reducer** is used first.

**Figure 2: Model Architecture and Prediction Flow**
```mermaid
graph LR
    subgraph "Encoder Space [Heimdall/models/_models.py]"
        ENC["encoder (CellSentenceModel)"]
    end

    subgraph "Pair Processing [Heimdall/models/_reducers.py]"
        RED["Reducer (Sum/Mean/Concat)"]
    end

    subgraph "Task Heads [Heimdall/models/_head.py]"
        H1["LinearCellPredHead"]
        H2["LinearSeqPredHead"]
        H3["NonnegativeFactorizationPredHead"]
    end

    ENC -->|Single Cell| H1
    ENC -->|Cell Pair| RED
    RED --> H1
    ENC -->|Gene Level| H2
```

### Key Components:
*   **Reducers**: Classes like `SumReducer`, `MeanReducer`, and `SymmetricConcatReducer` combine embeddings from multiple cells [Heimdall/models/_reducers.py:23-54]().
*   **Heads**:
    *   `LinearCellPredHead`: Uses the `[CLS]` token for cell-level classification/regression [Heimdall/models/_head.py:90]().
    *   `LinearSeqPredHead`: Uses the full sequence of gene embeddings for gene-level tasks like Masked Language Modeling (MLM) [Heimdall/models/_head.py:102]().
    *   `NonnegativeFactorizationPredHead`: Implements a constrained NMF layer to produce interpretable meta-features [Heimdall/models/_head.py:131]().

**Sources:** [Heimdall/models/_models.py:39-50](), [Heimdall/models/_head.py:46-133](), [Heimdall/models/_reducers.py:7-54]()

---