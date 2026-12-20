# Fg: Gene Identity Tokenization

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [Heimdall/fc.py](Heimdall/fc.py)
- [Heimdall/fe.py](Heimdall/fe.py)
- [Heimdall/fg.py](Heimdall/fg.py)

</details>



The **Fg (Feature Gene)** layer is the first stage of the Heimdall tokenization pipeline. Its primary responsibility is to map gene identifiers (e.g., Ensembl IDs or Gene Symbols) into a numerical or vector-based representation [Heimdall/fg.py:20-26](). This layer handles vocabulary management, special tokens for padding and masking, and the integration of pretrained biological embeddings from external models like ESM2 or Gene2Vec.

## Architecture and Class Hierarchy

The Fg system is built on an abstract base class `Fg` which defines the interface for all gene tokenization strategies.

### Core Logic Flow
1.  **Initialization**: The `Fg` instance is initialized with a `CellRepresentation` object and configuration parameters [Heimdall/fg.py:28-49]().
2.  **Preprocessing**: The `preprocess_embeddings()` method is called to map the genes present in the dataset's `.var` table to the Fg's vocabulary [Heimdall/fg.py:50-70]().
3.  **Token Retrieval**: During training, the `Fc` layer calls the `__getitem__` method with a list of gene names to retrieve their corresponding indices or embeddings [Heimdall/fg.py:72-96]().

### Natural Language Space to Code Entity Space

The following diagram illustrates how biological concepts and external data sources map to specific classes within the `Heimdall/fg.py` module.

**Fg Implementation Mapping**
```mermaid
graph TD
    subgraph "Biological / External Space"
        A["Gene Symbols/IDs"]
        B["Pretrained Vectors (Word2Vec)"]
        C["LLM Embeddings (Protein)"]
        D["DNA Sequence Models"]
    end

    subgraph "Code Entity Space (Heimdall/fg.py)"
        E["Fg (Abstract Base)"]
        F["IdentityFg"]
        G["PretrainedFg (Abstract)"]
        H["Gene2VecFg"]
        I["ESM2Fg"]
        J["HyenaDNAFg"]
        K["GenePTFg"]
    end

    A --> F
    B --> H
    C --> I
    D --> J
    A --> K
    
    E -- "Inherited by" --> F
    E -- "Inherited by" --> G
    G -- "Specialized by" --> H
    G -- "Specialized by" --> I
    G -- "Specialized by" --> J
    G -- "Specialized by" --> K

    style E stroke-dasharray: 5 5
    style G stroke-dasharray: 5 5
```
Sources: [Heimdall/fg.py:20-49](), [Heimdall/fg.py:147-166](), [Heimdall/fg.py:240-241](), [Heimdall/fg.py:273-274](), [Heimdall/fg.py:315-316](), [Heimdall/fg.py:348-349]().

## Vocabulary and Special Tokens

The Fg layer manages a vocabulary of size `vocab_size`. It reserves the last two slots for special tokens:
*   **`<PAD>`**: Used to fill sequences to a fixed length. The index is typically `vocab_size - 2` [Heimdall/fg.py:44]().
*   **`<MASK>`**: Used for Masked Language Modeling (MLM) tasks. The index is typically `vocab_size - 1` [Heimdall/fg.py:45]().

When embeddings are preprocessed, these tokens are appended as zero-vectors to the embedding matrix in `prepare_embedding_parameters()` [Heimdall/fg.py:108-125]().

## Pretrained Embeddings and PCA Reduction

For classes inheriting from `PretrainedFg`, embeddings are loaded from disk via `load_embeddings()` [Heimdall/fg.py:169-176](). If the loaded embeddings have a higher dimensionality than the model's `d_embedding`, Heimdall can perform PCA reduction.

### Embedding Data Flow
The diagram below shows the transformation of raw pretrained files into the final tensor used by the model.

**Embedding Preprocessing Pipeline**
```mermaid
sequenceDiagram
    participant P as PretrainedFg
    participant U as utils.pca_reduction
    participant A as AnnData.var
    participant T as torch.Embedding

    P->>P: load_embeddings()
    Note over P: Returns Dict[gene, ndarray]
    alt dim > d_embedding and do_pca_reduction
        P->>U: pca_reduction(embedding_map)
        U-->>P: reduced_embeddings
    end
    P->>A: Store identity_embedding_index
    P->>A: Store identity_valid_mask
    P->>P: prepare_embedding_parameters()
    Note over P: Concat <PAD> and <MASK> vectors
    P->>T: Load into weights
```
Sources: [Heimdall/fg.py:179-220](), [Heimdall/fg.py:108-125](), [Heimdall/utils.py:14-14]().

## Concrete Fg Implementations

### IdentityFg
The simplest implementation. It assigns a unique integer ID to every gene in the dataset's vocabulary. It does not use external embeddings and relies on the model's internal embedding layer to learn gene representations from scratch [Heimdall/fg.py:240-264]().

### Gene2VecFg
Loads 200-dimensional embeddings from a specific `gene2vec` file. These embeddings represent gene-gene relationships learned from co-expression patterns [Heimdall/fg.py:273-290]().

### GenePTFg
Uses embeddings generated from NCBI gene summaries using Large Language Models (GPT). It supports two variants: `text` (descriptions) and `protein` (amino acid sequences) [Heimdall/fg.py:348-369]().

### ESM2Fg
Integrates protein-level embeddings from the ESM2 model. It requires a mapping file that links Ensembl gene IDs to ESM2-generated vectors [Heimdall/fg.py:315-330]().

### HyenaDNAFg
Uses embeddings derived from the HyenaDNA model, which processes long-range genomic DNA sequences [Heimdall/fg.py:387-402]().

## Integration with Fc Layer

The `Fc` (Feature Cell) layer acts as the orchestrator. When `Fc.__getitem__` is called:
1.  It first gets raw indices and expression values from the `Fe` layer [Heimdall/fc.py:67]().
2.  It converts the gene indices back to Ensembl names using `self.data.gene_names` [Heimdall/fc.py:69]().
3.  It passes these names to `self.fg[gene_list]` to get the Fg-specific tokens [Heimdall/fc.py:70]().

**Identity Mapping in Fc**
| Variable | Source | Purpose |
| :--- | :--- | :--- |
| `identity_indices` | `Fe[cell_index]` | Raw indices of genes in the `AnnData` object. |
| `gene_list` | `data.gene_names` | Human-readable Ensembl IDs. |
| `identity_inputs` | `Fg[gene_list]` | Final tokens (indices) used to index the model's embedding layer. |

Sources: [Heimdall/fc.py:63-71]().

## Configuration
Fg layers are configured via Hydra. Key parameters include:
*   `d_embedding`: The dimension the model expects.
*   `vocab_size`: Total genes + special tokens.
*   `do_pca_reduction`: Boolean to enable/disable PCA for high-dim pretrained embeddings [Heimdall/fg.py:38-48]().

Sources: [Heimdall/fg.py:28-49]().

---