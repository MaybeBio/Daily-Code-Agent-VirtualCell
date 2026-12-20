# Fe: Expression Value Tokenization

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/fc.py](Heimdall/fc.py)
- [Heimdall/fe.py](Heimdall/fe.py)
- [Heimdall/fg.py](Heimdall/fg.py)
- [tests/test_config.py](tests/test_config.py)

</details>



The **Fe (Feature Expression)** layer is the second component of the Heimdall tokenization pipeline. Its primary responsibility is to transform continuous or discrete gene expression values into a format suitable for neural network input [Heimdall/fe.py:16-24](). While the **Fg** layer handles "which gene" (identity), the **Fe** layer handles "how much" (magnitude).

## Architecture and Abstraction

All expression tokenizers inherit from the `Fe` base class [Heimdall/fe.py:16](). This abstraction manages the underlying single-cell data (via `CellRepresentation`), vocabulary sizes, and special tokens like `<PAD>` and `<MASK>` [Heimdall/fe.py:26-44]().

### Data Flow: CSR to Tokens

The Fe layer interacts directly with the `CellRepresentation` to extract expression data. By default, it utilizes Compressed Sparse Row (CSR) formats to efficiently retrieve non-zero expression values for a specific cell [Heimdall/fe.py:55-72]().

1.  **Extraction**: `_get_inputs_from_csr` fetches gene indices and raw expression values [Heimdall/fe.py:63-67]().
2.  **Filtering**: Values are filtered against a `gene_panel_idx` to ensure only relevant genes are processed [Heimdall/fe.py:68-70]().
3.  **Transformation**: Concrete implementations (e.g., `BinningFe`) transform these raw values into discrete token IDs or normalized floats [Heimdall/fe.py:171-178]().

### System Mapping: Fe Layer Entities

The following diagram bridges the conceptual "Expression Space" to the specific classes and methods implemented in `Heimdall/fe.py`.

**Fe Entity Relationship Diagram**
```mermaid
graph TD
    subgraph "Logic Space"
        A["Raw Expression Value"] --> B["Tokenization Strategy"]
        B --> C["Expression Token ID / Value"]
    end

    subgraph "Code Entity Space (Heimdall/fe.py)"
        Fe_Base["class Fe (ABC)"]
        Fe_Base -->|defines| get_item["__getitem__(cell_index)"]
        Fe_Base -->|uses| csr_util["_get_inputs_from_csr()"]
        
        ScBERT["class ScBERTBinningFe"] -- "inherits" --> Fe_Base
        ScGPT["class BinningFe"] -- "inherits" --> Fe_Base
        Ident["class IdentityFe"] -- "inherits" --> Fe_Base
        
        ScBERT -->|impl| bin_func["binning(row, n_bins)"]
    end

    csr_util -.->|calls| Utils["Heimdall.utils._get_inputs_from_csr"]
```
Sources: [Heimdall/fe.py:16-140](), [Heimdall/fe.py:181-196](), [Heimdall/utils.py:10]()

---

## Concrete Implementations

### 1. ScBERTBinningFe (scBERT-style)
This implementation follows the binning strategy used in scBERT. It caps expression values and converts them into long indices [Heimdall/fe.py:140-142]().
*   **Strategy**: Values are floored and clipped to a range `[0, num_bins]` [Heimdall/fe.py:165-166]().
*   **Special Handling**: Zeros are retained as 0, and NaNs are preserved during the transformation [Heimdall/fe.py:157-167]().
*   **Vocabulary**: The total `vocab_size` is calculated as `num_bins + 3` (to account for the bins plus `<PAD>` and `<MASK>` tokens) [Heimdall/fe.py:151]().

### 2. BinningFe (scGPT-style)
A quantile-based binning strategy adapted from scGPT [Heimdall/fe.py:181-196](). Unlike fixed-width binning, this approach often uses data distribution to determine bin boundaries, ensuring more uniform token distribution across the vocabulary.

### 3. IdentityFe
Returns the raw expression values without discretization. This is typically used for models that consume continuous values directly through a linear projection layer rather than an embedding lookup table.

### 4. ZeroFe
A specialized layer that returns zeros for all expression values. This is primarily used for testing or for "Gene Identity Only" ablation studies where expression magnitude should be ignored by the model.

---

## Integration with Fc (Cell Orchestration)

The `Fe` layer is a dependency of the `Fc` (Feature Cell) layer [Heimdall/fc.py:43](). The `Fc` layer calls `Fe.__getitem__` to retrieve the initial binned values before applying ordering and tailoring (padding/truncating) [Heimdall/fc.py:67]().

**Tokenization Data Flow**
```mermaid
sequenceDiagram
    participant Fc as Fc (Cell Orchestrator)
    participant Fe as Fe (Expression Tokenizer)
    participant CR as CellRepresentation
    
    Fc->>Fe: __getitem__(cell_index)
    Fe->>CR: _get_inputs_from_csr(cell_index)
    CR-->>Fe: (gene_indices, raw_values)
    Fe->>Fe: apply binning/transformation
    Fe-->>Fc: (identity_indices, expression_tokens)
    Fc->>Fc: apply tailoring & ordering
```
Sources: [Heimdall/fc.py:54-104](), [Heimdall/fe.py:55-72]()

---

## Configuration and Embedding Parameters

Fe implementations use a `DictConfig` for `embedding_parameters` [Heimdall/fe.py:38](). This configuration allows the system to dynamically wire expression embeddings into the model.

*   **Placeholder Resolution**: During `prepare_embedding_parameters`, placeholders like `"vocab_size"` or `"expression_embeddings"` in the YAML config are replaced with actual calculated values or tensors [Heimdall/fe.py:109-122]().
*   **Special Vectors**: When generating expression embeddings, the system automatically appends zero vectors for `<PAD>` and `<MASK>` tokens to the end of the embedding matrix [Heimdall/fe.py:117-119]().

### Key Functions
| Function | Description |
| :--- | :--- |
| `preprocess_embeddings` | Prepares the expression embedding state (e.g., calculating bin thresholds) [Heimdall/fe.py:75-87](). |
| `_get_inputs_from_csr` | Retrieves raw data from the sparse matrix while filtering for the gene panel [Heimdall/fe.py:55-72](). |
| `load_from_cache` | Allows loading pre-calculated expression embeddings from disk to skip preprocessing [Heimdall/fe.py:101-107](). |

Sources: [Heimdall/fe.py:16-140](), [Heimdall/fc.py:18-104](), [tests/test_config.py:5-14]()

---