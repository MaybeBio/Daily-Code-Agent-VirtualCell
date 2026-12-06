# Gene Embedding Extraction (Get_STATE_Embedding.ipynb and LINCS example data)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [examples/Get_STATE_Embedding.ipynb](examples/Get_STATE_Embedding.ipynb)
- [examples/LINCS_test500pairs.h5ad](examples/LINCS_test500pairs.h5ad)

</details>



This page documents the workflow for extracting high-dimensional gene embeddings using the **STATE** (Single-cell Transcriptomic Analysis with Tokenized Entities) model. This process transforms raw gene expression data into a latent representation suitable for downstream predictive tasks in MVCBench.

## Overview of the Extraction Workflow

The extraction process relies on the `Inference` class from the STATE model library to process `AnnData` objects. The workflow is encapsulated in a Jupyter notebook that handles environment patching for model compatibility, configuration loading, and the execution of the embedding pipeline.

### Key Components
*   **STATE Model**: A foundational model for single-cell transcriptomics (e.g., SE-600M).
*   **AnnData (h5ad)**: The standard data format for input (expression matrices) and output (expression + embeddings).
*   **Inference Engine**: The `src.state.emb.inference.Inference` class used to map gene symbols to pretrained embeddings and encode cell states.

## Implementation Details

### Environment Setup and Compatibility Patches
The notebook `examples/Get_STATE_Embedding.ipynb` implements several critical patches to ensure compatibility with `torch` serialization and `Lightning` fabric when loading large pretrained models.

*   **Torch Load Patch**: Forces `weights_only=False` to allow loading complex model architectures [examples/Get_STATE_Embedding.ipynb:37-43]().
*   **Safe Globals**: Adds `DictConfig` from `omegaconf` to `torch.serialization` safe globals to prevent loading errors [examples/Get_STATE_Embedding.ipynb:62-66]().
*   **Lightning Patch**: Overrides `cloud_io._load` to ensure consistent `weights_only` behavior across the Lightning framework [examples/Get_STATE_Embedding.ipynb:87-91]().

### Configuration and Model Loading
The system dynamically identifies configuration files and protein/gene embedding files within a specified model folder.

| Parameter | Description | Source |
| :--- | :--- | :--- |
| `model_folder` | Path containing `config.yaml` and `.ckpt` files | [examples/Get_STATE_Embedding.ipynb:153]() |
| `checkpoint` | The specific STATE model checkpoint (e.g., `se600m_epoch15.ckpt`) | [examples/Get_STATE_Embedding.ipynb:154]() |
| `embedding_candidates` | List of filenames searched for protein/gene embeddings (e.g., `protein_embeddings.pt`) | [examples/Get_STATE_Embedding.ipynb:210-214]() |

### The Extraction Logic
The core logic utilizes `inferer.encode_adata` to process the input `.h5ad` file. This function performs the following:
1.  Loads the AnnData object.
2.  Maps the `gene_name` column to the model's internal vocabulary.
3.  Computes the latent representation for each cell/perturbation.
4.  Stores the result in `adata.obsm['X_emb']`.

## Data Flow: From Expression to Embedding

The following diagram illustrates how the system bridges the high-level notebook logic with the underlying STATE inference code.

**STATE Embedding Data Flow**
```mermaid
graph TD
    subgraph "Natural Language / User Space"
        A["User Input: LINCS_test500pairs.h5ad"]
        B["Model Path: ./modelfile"]
    end

    subgraph "Code Entity Space (examples/Get_STATE_Embedding.ipynb)"
        C["load_config_from_model_folder()"]
        D["Inference Class (src.state.emb.inference)"]
        E["inferer.encode_adata()"]
    end

    subgraph "Output Space"
        F["adata.obsm['X_emb']"]
        G["LINCS_test500pairs_wEmmbedding.h5ad"]
    end

    A --> E
    B --> C
    C --> D
    D --> E
    E --> F
    F --> G
```
**Sources:** [examples/Get_STATE_Embedding.ipynb:119-121](), [examples/Get_STATE_Embedding.ipynb:151-160](), [examples/Get_STATE_Embedding.ipynb:189-238]().

## Example Data: LINCS_test500pairs.h5ad

The repository provides a sample dataset, `examples/LINCS_test500pairs.h5ad`, to test the pipeline. This file is a structured HDF5-based AnnData object containing:

*   **X**: Raw or normalized gene expression values.
*   **obs**: Metadata including `canonical_smiles`, `sig` (signature ID), and `cell_type` [examples/LINCS_test500pairs.h5ad:3-4]().
*   **var**: Gene metadata, specifically the `gene_name` column used for model alignment.

### Pipeline Execution Example
The notebook executes the following sequence to generate the benchmark-ready file:

```python
# Initialization
conf, embedding_file = load_config_from_model_folder(model_folder)
inferer = Inference(checkpoint, conf)

# Processing
# input_file = "LINCS_test500pairs.h5ad"
inferer.encode_adata(
    input_file, 
    output_file, 
    gene_column="gene_name", 
    embed_key="X_emb"
)
```

**System Integration Diagram**
```mermaid
graph LR
    subgraph "Input Processing"
        H5AD["LINCS_test500pairs.h5ad"]
        GENES["gene_name column"]
    end

    subgraph "STATE Model (SE-600M)"
        CKPT["se600m_epoch15.ckpt"]
        PROT_EMB["protein_embeddings.pt"]
    end

    subgraph "MVCBench Pipeline"
        TRAIN["train_gene.py"]
        CONFIG["src/configs.py"]
    end

    H5AD --> GENES
    GENES & CKPT & PROT_EMB --> |"inferer.encode_adata"| OUT["Processed .h5ad"]
    OUT --> |"Used as EMBEDDING_FILES"| CONFIG
    CONFIG --> TRAIN
```
**Sources:** [examples/Get_STATE_Embedding.ipynb:153-159](), [examples/Get_STATE_Embedding.ipynb:210-214](), [examples/LINCS_test500pairs.h5ad:3-4]().

## Result Storage
The final embeddings are stored as a multidimensional array in the `obsm` (observation metadata) slot of the AnnData object. This allows `train_gene.py` to load both the target expression and the input STATE features from a single unified file.

**Sources:**
* `examples/Get_STATE_Embedding.ipynb`
* `examples/LINCS_test500pairs.h5ad`

---