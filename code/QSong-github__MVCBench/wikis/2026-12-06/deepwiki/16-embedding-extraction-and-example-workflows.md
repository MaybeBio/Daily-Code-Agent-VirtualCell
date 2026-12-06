# Embedding Extraction and Example Workflows

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [examples/Get_Molecular_Embedding.ipynb](examples/Get_Molecular_Embedding.ipynb)
- [examples/Get_STATE_Embedding.ipynb](examples/Get_STATE_Embedding.ipynb)
- [examples/LINCS_test500pairs.h5ad](examples/LINCS_test500pairs.h5ad)

</details>



This section provides a high-level overview of the pre-processing workflows required to generate molecular and gene embeddings before running the MVCBench training pipelines. The `examples/` directory contains Jupyter notebooks that demonstrate how to transform raw chemical SMILES and transcriptomic data into the vector representations expected by the benchmark.

### Overview of Pre-processing Requirements

MVCBench is designed to be flexible regarding the input representations used for drugs (molecules) and biological states (genes). Before initiating training via `train_gene.py`, `train_image.py`, or `train_mvc.py`, users must precompute these embeddings and store them in the directory structure defined in `src/configs.py`.

The following diagram illustrates the workflow from raw data to the "Code Entity Space" where embeddings are consumed by the model adapters.

**Embedding Extraction Workflow**
```mermaid
graph TD
    subgraph "Natural Language & Chemical Space"
        SMILES["SMILES Strings (e.g., CIGS_Smiles_list.csv)"]
        GE_Data["Gene Expression (AnnData .h5ad)"]
    end

    subgraph "Example Workflows (examples/)"
        MolNB["Get_Molecular_Embedding.ipynb"]
        GeneNB["Get_STATE_Embedding.ipynb"]
    end

    subgraph "Code Entity Space (src/)"
        Configs["configs.py (EMBEDDING_FILES)"]
        Adapter["DrugAdapter / GeneAdapter (models.py)"]
    end

    SMILES --> MolNB
    GE_Data --> GeneNB

    MolNB -- "pickle.dump()" --> MolPickle["Molecular_representations/*.pickle"]
    GeneNB -- "adata.write()" --> GeneH5AD["*.h5ad with X_emb"]

    MolPickle --> Configs
    GeneH5AD --> Configs
    Configs --> Adapter
```
Sources: [examples/Get_Molecular_Embedding.ipynb:20-23](), [examples/Get_STATE_Embedding.ipynb:153-156](), [examples/Get_STATE_Embedding.ipynb:119-119]()

---

### Molecular Embedding Extraction

The notebook `Get_Molecular_Embedding.ipynb` serves as the primary utility for converting chemical SMILES into fixed-length vectors. It supports several representation methods:

*   **ECFP4 Fingerprints**: Traditional circular fingerprints generated using `rdkit` [examples/Get_Molecular_Embedding.ipynb:92-122]().
*   **UniMol (v1/v2)**: 3D molecular representations that utilize the `UniMolRepr` class to extract `cls_repr` tokens [examples/Get_Molecular_Embedding.ipynb:158-217]().
*   **Other Methods**: The notebook provides a template for integrating KPGT and other molecular encoders.

Results are typically saved as a dictionary mapping SMILES to `numpy` arrays in a `.pickle` file [examples/Get_Molecular_Embedding.ipynb:136-138]().

For details, see [Molecular Embedding Extraction (Get_Molecular_Embedding.ipynb)](#5.1).

---

### Gene Embedding Extraction

Biological state embeddings (specifically for transcriptomics) are generated using foundation models like STATE. The notebook `Get_STATE_Embedding.ipynb` demonstrates this process:

1.  **Model Loading**: It initializes the `Inference` class from the STATE library [examples/Get_STATE_Embedding.ipynb:119-119]().
2.  **Inference**: It uses `inferer.encode_adata` to process `AnnData` objects (e.g., `LINCS_test500pairs.h5ad`) [examples/Get_STATE_Embedding.ipynb:254-254]().
3.  **Storage**: The resulting embeddings are stored within the `.h5ad` file under the `X_emb` key [examples/Get_STATE_Embedding.ipynb:158-158]().

For details, see [Gene Embedding Extraction (Get_STATE_Embedding.ipynb and LINCS example data)](#5.2).

---

### Integration with Training Pipelines

Once embeddings are generated, they are registered in `src/configs.py`. The `EMBEDDING_FILES` dictionary maps short names (like `'ECFP4'` or `'UniMolV2'`) to the file paths on disk. During training, the `BaseDataset` class uses these paths to load features into the model's `DrugAdapter` or `GeneAdapter`.

**Data Flow to Model**
```mermaid
graph LR
    subgraph "Storage"
        P["Pickle/H5AD Files"]
    end

    subgraph "src/dataset.py"
        DS["BaseDataset Class"]
        LD["_load_molecule_embeddings()"]
    end

    subgraph "src/models.py"
        VC["VCModel"]
        DA["DrugAdapter"]
    end

    P --> LD
    LD --> DS
    DS -- "features" --> VC
    VC --> DA
```
Sources: [examples/Get_Molecular_Embedding.ipynb:137-138](), [examples/Get_STATE_Embedding.ipynb:156-156]()

| Workflow | Input Format | Output Format | Primary Tool |
| :--- | :--- | :--- | :--- |
| **Molecular** | `.csv` (SMILES) | `.pickle` (Dict) | `rdkit`, `unimol_tools` |
| **Gene** | `.h5ad` (Raw Counts) | `.h5ad` (with `X_emb`) | `state.emb.inference` |

Sources: [examples/Get_Molecular_Embedding.ipynb:22-23](), [examples/Get_Molecular_Embedding.ipynb:137-138](), [examples/Get_STATE_Embedding.ipynb:155-158]()

---