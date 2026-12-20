# Prediction Heads and Pair Reducers

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/losses.py](Heimdall/losses.py)
- [Heimdall/trainer.py](Heimdall/trainer.py)
- [tests/test_model.py](tests/test_model.py)
- [train.py](train.py)

</details>



This page details the components responsible for transforming internal model representations into task-specific outputs. This includes **Prediction Heads**, which handle single-cell or sequence-level tasks, and **Pair Reducers**, which aggregate representations from two cells for paired tasks (e.g., cell-cell interaction).

## TransformerOutput Dataclass

The `TransformerOutput` dataclass is the standard container for data flowing out of the encoder backbones and through the prediction heads. It ensures a consistent interface across different model architectures.

| Field | Type | Description |
| :--- | :--- | :--- |
| `cell_embeddings` | `torch.Tensor` | Global cell-level representations (e.g., CLS token or pooled embeddings). |
| `gene_embeddings` | `Optional[torch.Tensor]` | Token-level embeddings for each gene in the input sequence. |
| `logits` | `Dict[str, torch.Tensor]` | Task-specific output tensors keyed by task name. |

**Sources:** `Heimdall/models.py:28-32`

---

## Prediction Heads

Prediction heads are modules that take `TransformerOutput` and produce final predictions. They are instantiated dynamically based on the task configuration.

### LinearCellPredHead
Used for cell-level classification or regression tasks. It applies a linear transformation to the `cell_embeddings`.
* **Implementation:** `Heimdall/models.py:348-356`
* **Input:** `cell_embeddings` of shape `(batch, d_model)`.
* **Output:** Logits of shape `(batch, num_labels)`.

### LinearSeqPredHead
Used for gene-level tasks, such as Masked Language Modeling (MLM). It operates on the `gene_embeddings`.
* **Implementation:** `Heimdall/models.py:359-368`
* **Input:** `gene_embeddings` of shape `(batch, seq_len, d_model)`.
* **Output:** Logits of shape `(batch, seq_len, num_labels)`.

### NonnegativeFactorizationPredHead
A specialized head for tasks requiring non-negative outputs, often used in specific biological factorization contexts. It applies a linear layer followed by a `Softplus` activation.
* **Implementation:** `Heimdall/models.py:371-381`

### ExpressionOnlyCellPredHead
Used when the model architecture is `expression_only`. Instead of using embeddings from a transformer, it acts directly on the raw expression vector.
* **Implementation:** `Heimdall/models.py:384-394`

### Prediction Head Data Flow
The following diagram illustrates how the `HeimdallModel` routes data through these heads.

**Prediction Head Routing Logic**
```mermaid
graph TD
    subgraph "HeimdallModel Forward"
        A["Input Dict"] --> B["Encoder Backbone"]
        B --> C["TransformerOutput"]
        C --> D{"Task Type?"}
        
        D -- "Cell Task" --> E["LinearCellPredHead"]
        D -- "Seq/MLM Task" --> F["LinearSeqPredHead"]
        D -- "Non-negative" --> G["NonnegativeFactorizationPredHead"]
        
        E --> H["Logits Dict"]
        F --> H
        G --> H
    end
```
**Sources:** `Heimdall/models.py:348-394`, `Heimdall/models.py:465-475`

---

## Pair Reducers

For tasks involving pairs of cells (e.g., spatial neighbors or ligand-receptor interactions), the model must combine two distinct cell embeddings into a single representation before prediction. This is handled by `Reducer` classes.

### Reducer Implementations

| Class | Logic | Use Case |
| :--- | :--- | :--- |
| `SumReducer` | `emb1 + emb2` | Symmetric tasks where order doesn't matter. |
| `MeanReducer` | `(emb1 + emb2) / 2` | Symmetric tasks, normalized. |
| `SymmetricConcatReducer` | `concat([emb1+emb2, abs(emb1-emb2)])` | Captures both similarity and difference symmetrically. |
| `AsymmetricConcatReducer` | `concat([emb1, emb2])` | Directional tasks (e.g., Sender $\rightarrow$ Receiver). |

**Sources:** `Heimdall/models.py:314-345`

### Paired Task Architecture
This diagram shows how `PairedInstanceDataset` provides data that the `HeimdallModel` processes through the encoder and a `Reducer`.

**Paired Task Data Flow**
```mermaid
graph LR
    subgraph "Data Space"
        P["PairedInstanceDataset"] --> C1["Cell 1 Tokens"]
        P --> C2["Cell 2 Tokens"]
    end

    subgraph "Model Space"
        C1 --> ENC["Encoder Backbone"]
        C2 --> ENC
        ENC --> E1["Embedding 1"]
        ENC --> E2["Embedding 2"]
        
        E1 --> RED["Reducer (e.g., SymmetricConcatReducer)"]
        E2 --> RED
        
        RED --> HEAD["LinearCellPredHead"]
        HEAD --> OUT["Paired Prediction"]
    end
```
**Sources:** `Heimdall/models.py:450-463`, `Heimdall/datasets.py:123-150`

---

## Integration in HeimdallModel

The `HeimdallModel` orchestrates the flow from tokens to predictions. It detects if a task is "paired" by checking the `reducer_config` in the task definition.

1. **Embedding Generation:** The model passes inputs through the `encoder` (e.g., a `Transformer`).
2. **Representation Selection:**
   * If **Single Task**: Uses `cell_embeddings` directly.
   * If **Paired Task**: Splits the batch into two halves (Cell A and Cell B), passes them through the `Reducer`, and uses the result as the new "cell embedding".
3. **Head Execution:** The resulting embedding is passed to the task-specific head defined in `self.prediction_heads`.

**Sources:** `Heimdall/models.py:450-475`, `Heimdall/trainer.py:172-197`

### Code Entity Mapping

| System Concept | Code Entity | File Reference |
| :--- | :--- | :--- |
| **Output Container** | `TransformerOutput` | `Heimdall/models.py:28` |
| **Paired Logic** | `HeimdallModel.forward_paired` | `Heimdall/models.py:450` |
| **Head Registry** | `HeimdallModel.prediction_heads` | `Heimdall/models.py:421` |
| **Loss Application** | `HeimdallTrainer.instantiate_loss_functions_from_config` | `Heimdall/trainer.py:315` |

**Sources:** `Heimdall/models.py:28-475`, `Heimdall/trainer.py:315-330`

---