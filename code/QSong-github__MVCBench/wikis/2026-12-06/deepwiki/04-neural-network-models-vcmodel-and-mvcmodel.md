# Neural Network Models (VCModel and MVCModel)

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [src/models.py](src/models.py)

</details>



This page provides a technical deep dive into the neural network architectures implemented in `src/models.py`. These models are designed to predict cellular phenotypic responses (transcriptomic or morphological) following drug perturbation by integrating baseline cellular states with molecular representations.

## Overview of Model Hierarchy

The codebase utilizes a modular inheritance structure to ensure consistent weight initialization across different architectures.

| Class | Purpose | Modality |
| :--- | :--- | :--- |
| `BaseModel` | Mixin for weight initialization logic. | N/A |
| `VCModel` | Single-modality Virtual Cell model. | Transcriptomic **OR** Morphological |
| `MVCModel` | Multimodal Virtual Cell model. | Transcriptomic **AND** Morphological |

### Weight Initialization (`BaseModel`)
The `BaseModel` class [src/models.py:5-9]() serves as the parent for all predictive models. it implements a `_init_weights` method that applies **Xavier Uniform** initialization [src/models.py:8-8]() to all `nn.Linear` layers within the network. This initialization is triggered during instantiation via `self.apply(self._init_weights)` [src/models.py:44-44](), [src/models.py:95-95]().

**Sources:**
- [src/models.py:5-9]()
- [src/models.py:44-44]()
- [src/models.py:95-95]()

---

## VCModel: Single-Modality Prediction

The `VCModel` (Virtual Cell Model) [src/models.py:10-51]() is the primary architecture for Task 1 (Chemical Focus) and Task 2 (Biological Focus). It follows an encoder-adapter-decoder pattern to fuse biological context with chemical information.

### Architecture Components
1.  **Encoder**: A `nn.Sequential` block [src/models.py:17-24]() that processes the baseline cellular state (e.g., control gene expression or control CellProfiler features). It utilizes Linear layers, BatchNorm, ReLU activation, and Dropout.
2.  **Drug Embedding Adapter**: A dedicated MLP [src/models.py:27-32]() that projects high-dimensional molecular features (e.g., ECFP4, UniMol) into a 512-dimensional latent space.
3.  **Decoder**: A final MLP [src/models.py:36-42]() that takes the concatenated vector of the biological latent and drug latent (total 1024 dimensions) [src/models.py:35-37]() and predicts the perturbed state.

### VCModel Data Flow
The following diagram illustrates the flow from input features to the predicted phenotype.

**Diagram: VCModel Forward Pass Logic**
```mermaid
graph TD
    subgraph "Input Space"
        X["baseline_state (x)"]
        D["molecule_features (drug_feat)"]
    end

    subgraph "src/models.py: VCModel"
        ENC["encoder (nn.Sequential)"]
        ADP["drug_adapter (nn.Sequential)"]
        CAT["torch.cat (dim=1)"]
        DEC["decoder (nn.Sequential)"]
    end

    X --> ENC
    D --> ADP
    ENC -->|"z (512)"| CAT
    ADP -->|"d (512)"| CAT
    CAT -->|"z_combined (1024)"| DEC
    DEC -->|"Output (n_genes/n_images)"| P["Predicted Phenotype"]
```

**Sources:**
- [src/models.py:10-42]()
- [src/models.py:46-51]()

---

## MVCModel: Multimodal Virtual Cell

The `MVCModel` [src/models.py:53-110]() is designed for Task 3, where the goal is to predict both transcriptomic (GE) and morphological (CP) responses simultaneously. It employs a "Late Latent Fusion" strategy.

### Architecture Components
*   **Dual Encoders**: Separate pathways for image features (`enc_cp`) [src/models.py:59-64]() and gene expression features (`enc_ge`) [src/models.py:67-72](). Both output 512-dimensional vectors.
*   **Drug Adapter**: Identical to the `VCModel` adapter, projecting molecular features to 512 dimensions [src/models.py:75-80]().
*   **Fusion Layer**: A bottleneck layer [src/models.py:84-89]() that accepts the concatenated tri-modal input (512 CP + 512 GE + 512 Drug = 1536 dimensions) [src/models.py:83-85]() and compresses it into a shared `n_latent` space (default 1024).
*   **Dual Decoders**: Two independent linear heads (`dec_cp`, `dec_ge`) [src/models.py:92-93]() that branch out from the shared fusion latent to reconstruct the specific modalities.

### MVCModel Data Flow
The `forward` method [src/models.py:97-110]() manages the parallel processing of modalities before merging them for the joint prediction.

**Diagram: MVCModel Late Latent Fusion**
```mermaid
graph TD
    subgraph "Input Space"
        CP_IN["x_cp (CellProfiler)"]
        GE_IN["x_ge (Gene Expression)"]
        DRUG_IN["drug_feat (Molecular)"]
    end

    subgraph "src/models.py: MVCModel"
        ENC_CP["enc_cp (nn.Sequential)"]
        ENC_GE["enc_ge (nn.Sequential)"]
        ADP["drug_adapter (nn.Sequential)"]
        FUSE["fusion (nn.Sequential)"]
        DEC_CP["dec_cp (nn.Linear)"]
        DEC_GE["dec_ge (nn.Linear)"]
    end

    CP_IN --> ENC_CP
    GE_IN --> ENC_GE
    DRUG_IN --> ADP

    ENC_CP -->|"z_cp (512)"| FUSE
    ENC_GE -->|"z_ge (512)"| FUSE
    ADP -->|"z_drug (512)"| FUSE

    FUSE -->|"latent (n_latent)"| DEC_CP
    FUSE -->|"latent (n_latent)"| DEC_GE

    DEC_CP --> P_CP["pred_cp"]
    DEC_GE --> P_GE["pred_ge"]
```

**Sources:**
- [src/models.py:53-95]()
- [src/models.py:97-110]()

---

## Implementation Details

### Latent Dimensions and Hyperparameters
The models use fixed intermediate dimensions for the adapters and encoders to maintain consistency across different molecule feature types (e.g., ECFP4 vs. UniMol).

| Parameter | Default Value | Description |
| :--- | :--- | :--- |
| `n_latent` | 1024 | The size of the joint representation before final decoding [src/models.py:11, 55](). |
| `n_en_hidden` | [512] | Hidden layer sizes for the biological encoders [src/models.py:11](). |
| `dropout` | 0.2 | Dropout rate applied after activation functions [src/models.py:12, 55](). |
| `LeakyReLU` | 0.1 | Negative slope used in the decoder/fusion blocks [src/models.py:39, 87](). |

### Forward Pass Signatures
*   **VCModel**: `forward(x, drug_feat)` returns a single Tensor of shape `(batch, n_output_features)` [src/models.py:46-51]().
*   **MVCModel**: `forward(x_cp, x_ge, drug_feat)` returns a tuple of Tensors `(pred_cp, pred_ge)` [src/models.py:97-110]().

**Sources:**
- [src/models.py:11-12]()
- [src/models.py:39-39]()
- [src/models.py:55-55]()
- [src/models.py:87-87]()

---