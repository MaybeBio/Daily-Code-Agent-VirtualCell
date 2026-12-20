# Fc: Cell-Level Orchestration, Ordering, and Tailoring

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/fc.py](Heimdall/fc.py)
- [Heimdall/fe.py](Heimdall/fe.py)
- [Heimdall/fg.py](Heimdall/fg.py)
- [tests/test_utils.py](tests/test_utils.py)

</details>



The **Fc (Feature Cell)** layer is the final stage of the Heimdall tokenization pipeline. Its primary responsibility is to orchestrate the outputs from the **Fg (Feature Gene)** and **Fe (Feature Expression)** layers into a coherent "cell sentence" suitable for transformer-based models [Heimdall/fc.py:18-27](). It manages how genes are ordered, how many genes are included (tailoring), and how features are reduced or aggregated [Heimdall/fc.py:50-52]().

## Architecture and Data Flow

The `Fc` class acts as a coordinator. When a cell is requested via `__getitem__`, it performs the following steps:
1.  **Extraction**: Retrieves raw gene indices and expression values from the `Fe` instance [Heimdall/fc.py:67]().
2.  **Identity Mapping**: Converts local dataset gene indices into global `Fg` identity tokens [Heimdall/fc.py:69-70]().
3.  **Ordering**: Applies an `Order` strategy to determine the sequence of tokens [Heimdall/fc.py:87]().
4.  **Tailoring**: Pads or truncates the sequence to the required `max_input_length` [Heimdall/fc.py:90-94]().

### System Component Mapping
The following diagram bridges the conceptual orchestration to the specific code entities implementing the logic.

**Fc Orchestration Logic**
```mermaid
graph TD
    subgraph "Natural Language Space"
        A["Cell Tokenization Request"]
        B["Gene Ordering"]
        C["Sequence Length Control"]
        D["Output Package"]
    end

    subgraph "Code Entity Space (Heimdall/fc.py)"
        A1["Fc.__getitem__(cell_index)"]
        B1["self.order(identity, expression)"]
        C1["self.tailor(identity, expression, order)"]
        D1["outputs dict"]
    end

    A --> A1
    B --> B1
    C --> C1
    D --> D1

    A1 --> B1
    B1 --> C1
    C1 --> D1
```
Sources: [Heimdall/fc.py:54-104]()

## Ordering Strategies

The `Order` strategy determines the position of gene tokens within the input sequence. This is critical for models that rely on specific sequences (like scGPT) or those that are permutation-invariant.

| Strategy | Class | Description |
| :--- | :--- | :--- |
| **Expression Order** | `ExpressionOrder` | Orders genes by their expression magnitude (usually descending). |
| **Random Order** | `RandomOrder` | Randomizes gene sequence, often used for data augmentation. |
| **Chromosome Order** | `ChromosomeOrder` | Orders genes based on their genomic coordinates (requires `ChromosomeAwareFc`). |

Sources: [Heimdall/fc.py:51](), [Heimdall/fc.py:87]()

## Tailor Strategies

Tailoring handles the constraints of model context windows (e.g., a 1200-token limit).

*   **ReorderTailor**: The standard implementation that takes the sorted/shuffled indices from the `Order` step and truncates or pads the sequence to `max_input_length` [Heimdall/fc.py:90-94]().
*   **ChromosomeTailor**: Specifically designed for UCE-style models where genes are grouped by chromosome before truncation.
*   **WeightedResampleTailor**: Used to prioritize specific genes (like HVGs) or to sample genes based on expression probability.

Sources: [Heimdall/fc.py:50](), [Heimdall/fc.py:197-198]()

## Reduce Strategies

Reduce strategies define how gene-level features are collapsed into cell-level representations if the backbone requires it.

*   **IdentityReduce**: Passes the sequence through as-is (standard for Transformers).
*   **SumReduce**: Aggregates embeddings into a single vector.
*   **ChromosomeReduce**: Aggregates genes within the same chromosome into a single "chromosome token" (used in UCE).

Sources: [Heimdall/fc.py:52]()

## ChromosomeAwareFc

The `ChromosomeAwareFc` class is a specialized implementation designed for models like **UCE (Universal Cell Embeddings)** that require genomic location metadata [Heimdall/fc.py:111-118]().

### Implementation Details
*   **Metadata Loading**: It loads a CSV containing gene symbols, species, and chromosome start positions [Heimdall/fc.py:129-135]().
*   **Coordinate Mapping**: It maps the genes in the current `AnnData` object to their genomic coordinates [Heimdall/fc.py:150-160]().
*   **Categorization**: It converts chromosome names into categorical codes for use as positional or structural embeddings [Heimdall/fc.py:162-169]().

**Chromosome Mapping Data Flow**
```mermaid
graph LR
    subgraph "Input Data"
        AD["adata.var['gene_symbol']"]
        CSV["gene_metadata.csv"]
    end

    subgraph "ChromosomeAwareFc (Heimdall/fc.py)"
        EP["extract_gene_positions()"]
        SC["spec_chrom mapping"]
        UP["unique_chromosomes"]
    end

    AD --> EP
    CSV --> EP
    EP --> SC
    SC --> UP
```
Sources: [Heimdall/fc.py:129-170]()

## Integration with Fg and Fe

The `Fc` layer effectively merges the identity and value streams. It ensures that the number of tokens produced by the `Fe` layer (expression) matches the tokens produced by the `Fg` layer (identity) [Heimdall/fc.py:72-75]().

1.  **Fe Extraction**: `identity_indices, expression_inputs = self.fe[cell_index]` [Heimdall/fc.py:67]().
2.  **Fg Mapping**: `identity_inputs = self.fg[gene_list]` [Heimdall/fc.py:70]().
3.  **Masking**: `Fc` filters out `NaN` expression values before passing the sequence to the model [Heimdall/fc.py:80-84]().

Sources: [Heimdall/fc.py:67-85](), [Heimdall/fe.py:90-99](), [Heimdall/fg.py:72-83]()

---