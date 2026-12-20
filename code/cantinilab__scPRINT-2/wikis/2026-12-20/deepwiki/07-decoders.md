# Decoders

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [.gitignore](.gitignore)
- [scprint2/model/encoders.py](scprint2/model/encoders.py)
- [scprint2/model/loss.py](scprint2/model/loss.py)
- [scprint2/model/model.py](scprint2/model/model.py)
- [scprint2/model/utils.py](scprint2/model/utils.py)
- [scprint2/tasks/cell_emb.py](scprint2/tasks/cell_emb.py)
- [scprint2/tasks/denoise.py](scprint2/tasks/denoise.py)
- [scprint2/tasks/finetune.py](scprint2/tasks/finetune.py)
- [scprint2/tasks/generate.py](scprint2/tasks/generate.py)
- [scprint2/tasks/grn.py](scprint2/tasks/grn.py)
- [scprint2/tasks/impute.py](scprint2/tasks/impute.py)
- [scprint2/tokenizers/protein_embedder.py](scprint2/tokenizers/protein_embedder.py)
- [scprint2/utils/utils.py](scprint2/utils/utils.py)

</details>



## Purpose and Scope

This page documents the decoder modules in the scPRINT-2 model architecture. Decoders transform the transformer's hidden representations into task-specific outputs such as gene expression predictions, cell type classifications, and compressed embeddings. For information about how input data is encoded before entering the transformer, see [Encoders](#3.2). For details on the loss functions that train these decoders, see [Loss Functions](#3.4).

The decoder layer sits at the output end of the scPRINT-2 pipeline, converting the d_model-dimensional embeddings from the transformer into biologically meaningful predictions.

---

## Decoder Architecture Overview

```mermaid
graph TB
    subgraph "Transformer Output"
        GeneEmb["Gene Embeddings<br/>[batch, seq_len, d_model]"]
        CellEmb["Cell Embeddings<br/>[batch, n_classes+1, d_model]"]
    end
    
    subgraph "Expression Decoders"
        ExprDec["ExprDecoder"]
        SpliceDec["splicing_head<br/>(optional ExprDecoder)"]
        MVCDec["MVCDecoder<br/>(optional)"]
        
        ExprDec --> ExprOut["μ, θ, π<br/>(ZINB parameters)"]
        SpliceDec --> SpliceOut["spliced/unspliced<br/>μ, θ, π"]
        MVCDec --> MVCOut["Batch-corrected<br/>expression"]
    end
    
    subgraph "Classification Decoders"
        ClsDecoders["cls_decoders<br/>ModuleDict"]
        AdvDecoders["Adversarial Decoders<br/>(optional)"]
        
        ClsDecoders --> ClsOut["Cell type<br/>Tissue<br/>Disease<br/>etc."]
        AdvDecoders --> AdvOut["Batch labels<br/>for correction"]
    end
    
    subgraph "Compression Decoders"
        Compressor["compressor<br/>ModuleDict"]
        VAE["VAEDecoder<br/>(dim >= 8)"]
        FSQ["FSQ<br/>(dim < 8)"]
        
        Compressor --> VAE
        Compressor --> FSQ
        VAE --> CompOut["Compressed<br/>embeddings + KL"]
        FSQ --> CompOut
    end
    
    GeneEmb --> ExprDec
    GeneEmb --> SpliceDec
    CellEmb --> MVCDec
    CellEmb --> ClsDecoders
    CellEmb --> AdvDecoders
    CellEmb --> Compressor
    
    style ExprOut fill:#f9f9f9
    style ClsOut fill:#f9f9f9
    style MVCOut fill:#f9f9f9
    style CompOut fill:#f9f9f9
```

**Decoder Types and Their Purposes**

| Decoder Type | Input Dimension | Output | Primary Use |
|-------------|-----------------|--------|-------------|
| `ExprDecoder` | `d_model` | μ, θ, π (ZINB) | Gene expression reconstruction |
| `ClsDecoder` | `d_model` or `compressed_dim` | Logits per class | Multi-class classification |
| `MVCDecoder` | `d_model` | μ, θ, π (ZINB) | Multi-view coding / batch correction |
| `VAEDecoder` | `d_model` | Latent vector + KL | Embedding compression (dim ≥ 8) |
| `FSQ` | `d_model` | Quantized vector | Finite scalar quantization (dim < 8) |

**Sources:** [scprint2/model/model.py:538-628]()

---

## Expression Decoder

### ExprDecoder Architecture

The primary expression decoder reconstructs gene expression values using a Zero-Inflated Negative Binomial (ZINB) distribution. This decoder takes gene embeddings from the transformer and predicts three parameters per gene:

- **μ (mu)**: Mean expression level
- **θ (theta)**: Dispersion parameter (inverse of variance)
- **π (pi)**: Zero-inflation probability (dropout logits)

```mermaid
graph LR
    Input["Gene Embedding<br/>[batch, genes, d_model]"]
    
    subgraph ExprDecoder
        Layer1["Linear(d_model, d_model/2)"]
        Norm1["LayerNorm"]
        Act1["ReLU"]
        Drop1["Dropout"]
        
        MuHead["μ Head<br/>Linear → Softplus"]
        ThetaHead["θ Head<br/>Linear → Softplus"]
        PiHead["π Head<br/>Linear"]
        
        Layer1 --> Norm1
        Norm1 --> Act1
        Act1 --> Drop1
        Drop1 --> MuHead
        Drop1 --> ThetaHead
        Drop1 --> PiHead
    end
    
    Input --> Layer1
    
    MuHead --> MuOut["μ<br/>[batch, genes]<br/>Mean expression"]
    ThetaHead --> ThetaOut["θ<br/>[batch, genes]<br/>Dispersion"]
    PiHead --> PiOut["π<br/>[batch, genes]<br/>Dropout logits"]
    
    Depth["Sequencing Depth<br/>[batch]"] --> MuHead
```

**Key Parameters:**
- `zinb=True`: Enables ZINB distribution (default)
- `zinb=False`: Uses MSE loss instead of ZINB
- `use_depth=True`: Incorporates sequencing depth into predictions

**Sources:** [scprint2/model/model.py:549-561]()

### Binned Expression Decoder

For discrete expression bins (`expr_emb_style="binned"`), the model uses a classification-based decoder:

```python
self.expr_decoder = decoders.ClsDecoder(
    d_model,
    n_input_bins,
    layers=[d_model // 2, d_model // 4],
    dropout=dropout,
)
```

This variant treats expression reconstruction as a classification problem, predicting which expression bin each gene falls into rather than continuous ZINB parameters.

**Sources:** [scprint2/model/model.py:543-548]()

### Splicing Head

An optional secondary expression decoder for spliced/unspliced expression prediction:

```python
if splicing_head:
    self.splicing_head = decoders.ExprDecoder(
        d_model,
        dropout=dropout,
        zinb=zinb,
        use_depth=True,
    )
```

This decoder shares the same architecture as the main `ExprDecoder` but predicts separate ZINB parameters for spliced RNA counts.

**Sources:** [scprint2/model/model.py:555-561]()

---

## Classification Decoders

### Multi-Class Prediction

The model maintains a dictionary of classification decoders, one for each cell annotation type:

```mermaid
graph TB
    CellEmb["Cell Embeddings<br/>[batch, d_model or d_model_cell]"]
    
    subgraph "cls_decoders ModuleDict"
        CT["cell_type_ontology_term_id<br/>ClsDecoder"]
        Tissue["tissue_ontology_term_id<br/>ClsDecoder"]
        Disease["disease_ontology_term_id<br/>ClsDecoder"]
        Age["age_group<br/>ClsDecoder"]
        Assay["assay_ontology_term_id<br/>ClsDecoder"]
        Ethnicity["ethnicity_ontology_term_id<br/>ClsDecoder"]
        Sex["sex_ontology_term_id<br/>ClsDecoder"]
        Organism["organism_ontology_term_id<br/>ClsDecoder"]
        Culture["cell_culture<br/>ClsDecoder"]
    end
    
    CellEmb --> CT
    CellEmb --> Tissue
    CellEmb --> Disease
    CellEmb --> Age
    CellEmb --> Assay
    CellEmb --> Ethnicity
    CellEmb --> Sex
    CellEmb --> Organism
    CellEmb --> Culture
    
    CT --> CTOut["Logits<br/>[batch, n_cell_types]"]
    Tissue --> TissueOut["Logits<br/>[batch, n_tissues]"]
    Disease --> DiseaseOut["Logits<br/>[batch, n_diseases]"]
```

**ClsDecoder Architecture:**

Each classification decoder is a multi-layer perceptron:

```python
self.cls_decoders[clss] = decoders.ClsDecoder(
    dim,                    # input dimension (d_model or compressed)
    n_cls,                  # number of classes
    layers=layers_cls,      # [256, 128] by default
    dropout=dropout,
)
```

The decoder uses:
1. Input dimension: `d_model_cell` (if using cell-specific blocks) or `d_model`
2. Optional compression: If `compress_class_dim` is specified, input is first compressed
3. Hidden layers: Configurable via `layers_cls` parameter (default `[256, 128]`)
4. Output: Raw logits for each class

**Sources:** [scprint2/model/model.py:563-574]()

### Hierarchical Classification

The classification decoders support hierarchical ontologies (e.g., cell type taxonomies). When `labels_hierarchy` is provided:

- Parent classes beyond the leaf classes are encoded
- Loss function handles partial labels (knowing only parent, not leaf)
- Training computes gradients only for known hierarchical relationships

**Matrix Structure:**
```python
self.mat_labels_hierarchy[k] = tens.to(bool)
# Shape: (n_parents, n_leaf_classes)
# True where parent contains the leaf class
```

This matrix maps hierarchical relationships used by the hierarchical classification loss function.

**Sources:** [scprint2/model/model.py:347-351](), [scprint2/model/loss.py:244-331]()

### Adversarial Decoders

For batch effect correction, adversarial decoders predict batch-related information that should be removed from embeddings:

```python
if "cell_type_ontology_term_id" in classes and self.do_adv_cls:
    # Adversarial assay decoder
    self.adv_assay_decoder = decoders.ClsDecoder(
        dim,
        len(set(self.assay_relab.values())),
        layers=layers_cls,
        dropout=dropout,
    )
    # Adversarial organism decoder
    self.adv_organism_decoder = decoders.ClsDecoder(
        dim,
        len(self.organisms),
        layers=layers_cls,
        dropout=dropout,
    )
```

These decoders are trained adversarially: the model learns to create cell type embeddings that cannot be used to predict batch-related features like assay type or organism.

**Sources:** [scprint2/model/model.py:575-598]()

---

## Multi-View Coding Decoder

The MVC decoder enables multi-view coding for robust representation learning. It reconstructs expression from cell embeddings using one of three architectural styles:

```mermaid
graph LR
    CellEmb["Cell Embedding<br/>[batch, d_model]"]
    GeneEmb["Gene Embeddings<br/>[n_genes, d_model]"]
    
    subgraph "MVCDecoder Styles"
        IP["inner product<br/>cell @ gene.T"]
        CQ["concat query<br/>concat + MLP"]
        SQ["sum query<br/>add + MLP"]
    end
    
    CellEmb --> IP
    GeneEmb --> IP
    
    CellEmb --> CQ
    GeneEmb --> CQ
    
    CellEmb --> SQ
    GeneEmb --> SQ
    
    IP --> Out["μ, θ, π<br/>[batch, n_genes]"]
    CQ --> Out
    SQ --> Out
```

**Architectural Styles:**

| Style | Description | Use Case |
|-------|-------------|----------|
| `"inner product"` | Dot product between cell and gene embeddings | Fast, parameter-efficient |
| `"concat query"` | Concatenate embeddings, then MLP | More expressive |
| `"sum query"` | Add embeddings, then MLP | Symmetric combination |

**Configuration:**
```python
self.mvc_decoder = decoders.MVCDecoder(
    d_model, 
    arch_style=mvc_decoder,  # one of the three styles
    zinb=zinb, 
    use_depth=True
)
```

**Note:** MVC decoder is incompatible with `cell_specific_blocks=True`.

**Sources:** [scprint2/model/model.py:600-609]()

---

## Compression Decoders

When `compress_class_dim` is specified, the model compresses class-specific embeddings before classification. This reduces dimensionality while preserving relevant information.

```mermaid
graph TB
    Input["Cell Embedding<br/>[batch, d_model or d_model_cell]"]
    
    Decision{"Compressed<br/>dimension"}
    
    Input --> Decision
    
    Decision -->|"dim >= 8"| VAE["VAEDecoder"]
    Decision -->|"dim < 8"| FSQ["FSQ<br/>(Finite Scalar Quantization)"]
    
    VAE --> VAEOut["Latent vector<br/>[batch, dim]<br/>+ KL divergence"]
    FSQ --> FSQOut["Quantized vector<br/>[batch, dim]"]
    
    VAEOut --> Cls["ClsDecoder"]
    FSQOut --> Cls
    
    Cls --> Final["Class predictions"]
```

### VAEDecoder

For compressed dimensions ≥ 8, a Variational Autoencoder (VAE) compressor is used:

```python
self.compressor[k] = decoders.VAEDecoder(
    dim,
    layers=[128, v],  # v is the compressed dimension
    dropout=dropout,
    return_latent=True,
)
```

**Outputs:**
- Latent mean: `μ` for the compressed representation
- Latent log-variance: `log_var` for uncertainty
- KL divergence: Used in the loss function for regularization

The VAE loss encourages smooth, continuous latent spaces:
```python
kl_loss = -0.5 * torch.sum(1 + log_var - mu.pow(2) - log_var.exp())
```

**Sources:** [scprint2/model/model.py:616-623]()

### Finite Scalar Quantization (FSQ)

For very small compressed dimensions (< 8), FSQ provides discrete quantization:

```python
self.compressor[k] = fsq.FSQ(levels=[2] * v, dim=dim)
```

FSQ quantizes each dimension to a fixed number of levels (default: 2 levels, i.e., binary). This creates discrete, interpretable embeddings without the training instability of VQ-VAE.

**Example:** For `v=3`, creates embeddings like `[0,1,1]`, `[1,0,1]`, etc.

**Sources:** [scprint2/model/model.py:625-626]()

---

## Decoder Initialization

All decoder weights are initialized following the transformer initialization scheme:

```python
self.apply(
    partial(
        utils._init_weights,
        n_layer=nlayers,
    )
)
```

Classification decoder biases are initialized to `-0.13` to account for class imbalance:

```python
for i, dec in self.cls_decoders.items():
    torch.nn.init.constant_(dec.out_layer.bias, -0.13)
```

Expression encoder weights use custom initialization:

```python
self.expr_encoder._init_weights()
```

**Sources:** [scprint2/model/model.py:630-638]()

---

## Decoder Output Flow

```mermaid
graph TB
    subgraph "Forward Pass"
        Transform["Transformer<br/>Forward"]
        Transform --> GeneRep["Gene Representations<br/>[batch, genes, d_model]"]
        Transform --> CellRep["Cell Representations<br/>[batch, n_cls+1, d_model_cell]"]
    end
    
    subgraph "Expression Outputs"
        GeneRep --> ExprDec["ExprDecoder"]
        ExprDec --> ZINB["μ, θ, π"]
        ZINB --> ZINBLoss["ZINB Loss"]
    end
    
    subgraph "Classification Outputs"
        CellRep --> Compress["Compressor<br/>(optional)"]
        Compress --> ClsDec["ClsDecoder"]
        ClsDec --> Logits["Class Logits"]
        Logits --> ClsLoss["Hierarchical<br/>Classification Loss"]
        Compress --> KL["KL Divergence<br/>(VAE only)"]
    end
    
    subgraph "MVC Outputs"
        CellRep --> MVCDec["MVCDecoder"]
        MVCDec --> MVCExpr["Batch-corrected<br/>μ, θ, π"]
        MVCExpr --> MVCLoss["MVC Loss"]
    end
    
    ZINBLoss --> Total["Total Loss"]
    ClsLoss --> Total
    KL --> Total
    MVCLoss --> Total
```

**Output Dictionary Structure:**

During prediction, the model returns outputs based on the task:

```python
output = {
    "mean": mu,              # [batch, genes] - predicted mean expression
    "disp": theta,           # [batch, genes] - dispersion parameter
    "zero_logits": pi,       # [batch, genes] - zero inflation logits
    "cell_emb": embeddings,  # [batch, compressed_dim] - per-class embeddings
    "pred": predictions,     # [batch, n_classes] - class predictions
}
```

**Sources:** [scprint2/model/model.py:538-638](), [scprint2/model/utils.py:28-283]()

---

## Decoder Configuration

**Key Model Parameters:**

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `zinb` | bool | True | Use ZINB vs MSE for expression |
| `mvc_decoder` | str | None | MVC architecture style |
| `layers_cls` | list[int] | [256, 128] | Hidden layer sizes for classification |
| `compress_class_dim` | dict | None | Compressed dimensions per class |
| `splicing_head` | bool | False | Add spliced expression decoder |
| `do_adv_cls` | bool | False | Use adversarial batch correction |

**Example Configuration:**

```python
model = scPRINT2(
    genes=gene_list,
    organisms=["NCBITaxon:9606"],
    d_model=512,
    zinb=True,
    mvc_decoder="inner product",
    layers_cls=[512, 256],
    compress_class_dim={
        "cell_type_ontology_term_id": 32,
        "tissue_ontology_term_id": 16,
    },
    classes={
        "cell_type_ontology_term_id": 500,
        "tissue_ontology_term_id": 100,
    },
)
```

**Sources:** [scprint2/model/model.py:37-262]()

---