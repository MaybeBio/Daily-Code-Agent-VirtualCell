# Molecular Embedding Extraction (Get_Molecular_Embedding.ipynb)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [examples/Get_Molecular_Embedding.ipynb](examples/Get_Molecular_Embedding.ipynb)

</details>



The `Get_Molecular_Embedding.ipynb` notebook provides a standardized workflow for converting raw SMILES (Simplified Molecular Input Line Entry System) strings into high-dimensional numerical vectors (embeddings). These precomputed embeddings are required by the MVCBench training pipelines to represent drug molecules during phenotypic prediction tasks.

## Purpose and Scope

The notebook automates the extraction of molecular representations from multiple state-of-the-art methods, including traditional fingerprints and deep learning-based encoders. The resulting embeddings are stored as Python dictionaries in `.pickle` files, where keys are SMILES strings and values are `numpy` arrays. This format is explicitly expected by the `EMBEDDING_FILES` registry in `src/configs.py`.

## Data Flow and Workflow

The notebook follows a linear execution path: loading SMILES, deduplication, feature extraction, and serialization.

### 1. Data Initialization
The workflow begins by reading a list of SMILES strings from a CSV file (e.g., `CIGS/CIGS_Smiles_list.csv`). It performs a uniqueness check using a set conversion to ensure each molecule is only processed once [examples/Get_Molecular_Embedding.ipynb:22-59]().

### 2. Feature Extraction Implementation
The notebook implements specific functions for different representation types:

| Representation | Method/Library | Output Dimension | Description |
| :--- | :--- | :--- | :--- |
| **ECFP4** | RDKit (`AllChem.GetMorganFingerprintAsBitVect`) | 2048 | Circular topological fingerprints [examples/Get_Molecular_Embedding.ipynb:115-116](). |
| **UniMolV2** | `unimol_tools` (`UniMolRepr`) | 512 | 3D molecular representations using a Transformer-based architecture [examples/Get_Molecular_Embedding.ipynb:190-217](). |
| **KPGT** | Knowledge-guided Pre-training of Graph Transformer | Variable | Graph-based molecular representations. |

### 3. Storage and Integration
The extracted features are saved into the `Molecular_representations/` directory structure. For example, ECFP4 embeddings for the CIGS dataset are saved as `ECFP4_emb2048.pickle` [examples/Get_Molecular_Embedding.ipynb:137-138](). These files are subsequently mapped in the project configuration to allow the `BaseDataset` to retrieve drug features by SMILES key.

**Sources:**
- [examples/Get_Molecular_Embedding.ipynb:15-140]()
- [examples/Get_Molecular_Embedding.ipynb:172-232]()

---

## Technical Diagrams

### Embedding Generation Pipeline
The following diagram illustrates the transition from raw SMILES data to the serialized embedding dictionaries used by the training scripts.

```mermaid
graph TD
    subgraph "Data Input"
        A["CSV File (e.g. CIGS_Smiles_list.csv)"] --> B["smiles_list (Python List)"]
    end

    subgraph "Extraction Logic"
        B --> C{"Deduplication"}
        C --> D["smiles_to_ecfp4()"]
        C --> E["get_unimol_embeddings()"]
        
        D --> F["rdkit.Chem.MolFromSmiles"]
        F --> G["AllChem.GetMorganFingerprintAsBitVect"]
        
        E --> H["UniMolRepr.get_repr"]
    end

    subgraph "Output Storage"
        G --> I["ecfp4_features_dict (Dict)"]
        H --> J["embeddings_dict (Dict)"]
        
        I --> K["ECFP4_emb2048.pickle"]
        J --> L["UniMol_emb512.pkl"]
    end

    K --> M["src/configs.py: EMBEDDING_FILES"]
    L --> M
```
**Sources:**
- [examples/Get_Molecular_Embedding.ipynb:22-23]()
- [examples/Get_Molecular_Embedding.ipynb:97-122]()
- [examples/Get_Molecular_Embedding.ipynb:172-217]()

### System Integration: Natural Language to Code Entity Space
This diagram maps the high-level concept of "Molecular Representation" to the specific code entities and storage paths defined in the MVCBench architecture.

```mermaid
graph LR
    subgraph "Natural Language Space"
        N1["Molecular SMILES"]
        N2["Molecular Embedding"]
        N3["Dataset Config"]
    end

    subgraph "Code Entity Space"
        C1["smiles_list"]
        C2["pickle.dump()"]
        C3["EMBEDDING_FILES"]
        C4["BaseDataset.__getitem__"]
    end

    subgraph "File System"
        F1["CIGS_Smiles_list.csv"]
        F2["Molecular_representations/*.pickle"]
    end

    N1 --- C1
    C1 --- F1
    N2 --- C2
    C2 --- F2
    F2 --- C3
    C3 --- C4
    N3 --- C3
```
**Sources:**
- [examples/Get_Molecular_Embedding.ipynb:22-23]()
- [examples/Get_Molecular_Embedding.ipynb:137-138]()

---

## Key Functions

### `smiles_to_ecfp4`
This function iterates through the `smiles_list` and uses RDKit to generate Morgan fingerprints.
- **Input**: `smiles_list` (List of strings), `radius` (default 2 for ECFP4), `n_bits` (default 2048) [examples/Get_Molecular_Embedding.ipynb:97-104]().
- **Error Handling**: If a SMILES string cannot be parsed by `Chem.MolFromSmiles`, it returns a zero-vector of length `n_bits` to maintain dataset alignment [examples/Get_Molecular_Embedding.ipynb:112-120]().

### `get_unimol_embeddings`
This function interfaces with the `unimol_tools` library to extract deep learning representations.
- **Batching**: Implements batch processing via `total_batches` to optimize GPU/CPU utilization [examples/Get_Molecular_Embedding.ipynb:202-209]().
- **Representation**: Extracts the `cls_repr` (CLS token) from the model output as the global molecular embedding [examples/Get_Molecular_Embedding.ipynb:213-217]().
- **Suppression**: Includes a `suppress_stdout_stderr` context manager to manage verbose output from underlying deep learning frameworks [examples/Get_Molecular_Embedding.ipynb:161-170]().

**Sources:**
- [examples/Get_Molecular_Embedding.ipynb:97-128]()
- [examples/Get_Molecular_Embedding.ipynb:172-232]()

---