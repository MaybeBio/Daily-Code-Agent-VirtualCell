# Model Components

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [__pycache__/model.cpython-39.pyc](__pycache__/model.cpython-39.pyc)
- [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb](tutorials/CellAnnotation/CellAnnotation_finetune.ipynb)
- [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb](tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb)
- [tutorials/IdentifyingCelltypelncRNAs.ipynb](tutorials/IdentifyingCelltypelncRNAs.ipynb)
- [tutorials/MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb)

</details>



This page details the main components of the CellFM model architecture, including the backbone network, attention and retention mechanisms, classification heads, and their interactions. CellFM is a foundation model for single-cell transcriptomics that processes gene expression data and extracts meaningful representations for downstream tasks.

For information about the configuration system, see [Configuration System](#2.2).
For more details about the attention and retention mechanisms, see [Attention and Retention Mechanisms](#2.3).
For LoRA fine-tuning, see [LoRA Fine-tuning](#2.4).

## Core Architecture Overview

The CellFM model consists of two main classes: `Backbone` for feature extraction and `Net` for task-specific prediction. The architecture is designed for processing sparse single-cell gene expression data:

```mermaid
graph TB
    subgraph "CellFM Core Classes"
        Input["expr, gene, zero_idx"] --> BackboneClass["Backbone"]
        BackboneClass --> |"cls_token, expr_emb"| NetClass["Net"]
        NetClass --> |"labelpred1, labelpred2"| Output["Predictions"]
        
        subgraph BackboneClass["Backbone Class"]
            GeneEmb["gene_emb Parameter"]
            ClsToken["cls_token Parameter"]
            ValueEnc["value_enc: ValueEncoder"]
            EncoderLayers["encoder: nn.CellList[RetentionLayer]"]
        end
        
        subgraph NetClass["Net Class"]
            Extractor["extractor: Backbone"]
            ClusterEmb["cluster_emb Parameter"]
            QueryLayer["query_layer: CrossRetentionLayer"]
            Classifier["classifier: nn.Dense"]
        end
    end
```

The processing flow involves:
1. `Backbone.construct()` - Gene embedding and retention-based feature extraction
2. `Net.construct()` - Cross-retention query and dual classification paths
3. Task-specific loss computation (NLL, MSE, BCE)

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:83-200]()

## Backbone Network

The `Backbone` class implements the core feature extraction network. It consists of embedding layers, value encoding, and stacked retention layers with specific MindSpore operations:

```mermaid
classDiagram
    class Backbone {
        +gene_emb: ms.Parameter
        +cls_token: ms.Parameter
        +value_enc: ValueEncoder
        +encoder: nn.CellList[RetentionLayer]
        +gather: P.Gather
        +posa: P.Add
        +cat1: P.Concat
        +maskmul: P.Mul
        +construct(expr, gene, zero_idx)
    }
    
    class ValueEncoder {
        +ffn: FFN
        +norm: SRMSNorm
        +mul1: P.Mul
        +mul2: P.Mul
        +construct(x)
    }
    
    class RetentionLayer {
        +enc_dims: int
        +enc_num_heads: int
        +lora: bool
        +recompute: bool
        +construct(x, v_pos, attn_mask)
    }
```

The `Backbone.construct()` method implements the forward pass:

1. **Gene Embedding**: `gene_emb = self.gather(self.gene_emb, gene, 0)` maps gene indices to embeddings
2. **Value Encoding**: `expr_emb, unmask = self.value_enc(expr)` processes expression values
3. **Length Scaling**: `len_scale = self.detach(self.rsqrt(self.sum(zero_idx,-1)-1))` for normalization
4. **Feature Combination**: `expr_emb = self.posa(gene_emb, expr_emb)` combines gene and value embeddings
5. **CLS Token Addition**: `expr_emb = self.cat1((cls_token, expr_emb))` prepends classification token
6. **Retention Processing**: Multiple `RetentionLayer` applications with attention masking

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:83-135]()

## Data Processing Pipeline

The data preprocessing is handled by the `Prepare` class and `SCrna` dataset class, which transform raw single-cell data into model-ready tensors:

### Data Processing Flow
```mermaid
flowchart TD
    RawData["SCrna.__getitem__()"] --> PrepSeperate["prep.seperate()"]
    PrepSeperate --> |"data, nonz, zero"| PrepSample["prep.sample()"]
    PrepSample --> |"data, nonz, cuted, z_sample, seq_len"| PrepCompress1["prep.compress() #1"]
    PrepCompress1 --> |"data, nonz_data, nonz"| PrepCompress2["prep.compress() #2"]
    PrepCompress2 --> |"gene, nonz_gene, nonz"| PrepAttnMask["prep.attn_mask()"]
    PrepAttnMask --> |"zero_idx"| PrepPadZero["prep.pad_zero()"]
    PrepPadZero --> |"nonz_data, nonz_gene, zero_idx, label"| BackboneInput["Backbone.construct()"]
```

### Dataset Processing Classes

| Class/Method | Function | Output |
|--------------|----------|---------|
| `SCrna.__init__()` | Loads h5ad data, normalizes with `sc.pp.normalize_total()` and `sc.pp.log1p()` | Preprocessed AnnData |
| `SCrna.__getitem__()` | Returns single cell data | `(data, gene, label)` |
| `Prepare.seperate()` | Separates non-zero from zero values | `(data, nonz, zero)` |
| `Prepare.sample()` | Samples data points for sequence length | `(data, nonz, cuted, z_sample, seq_len)` |
| `Prepare.compress()` | Compresses by removing zeros | `(compressed_data, nonz_indices)` |
| `Prepare.attn_mask()` | Creates attention masks | `zero_idx` tensor |
| `Prepare.pad_zero()` | Pads tensors to uniform size | Padded tensors |

The `build_dataset()` function chains these operations using MindSpore's `GeneratorDataset.map()` to create efficient data loaders.

Sources: [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:192-294](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:192-294]()

## Gene Embedding and Representation

The gene embedding layer maps gene IDs to dense vector representations. This is a critical component of the model as it allows CellFM to understand relationships between different genes.

```mermaid
graph TD
    subgraph "Gene Embedding System"
        GeneID["Gene ID<br>(HGNC Symbols)"] --> GeneEmb["Gene Embedding Table<br>(gene_emb)"]
        GeneEmb --> EmbVector["Embedding Vector<br>(d=1536)"]
        EmbVector --> ValueEmb["Value-Encoded<br>Expression"]
        ValueEmb --> RetentionInput["Input to<br>Retention Layers"]
    end
```

The embedding table is initialized and managed as follows:
- Created as a parameter in the Backbone class: `self.gene_emb = ms.Parameter(initializer(XavierNormal(0.5), [n_genes+1+(-n_genes-1)%8, cfg.enc_dims]))`
- The first row (index 0) is reserved for padding: `self.gene_emb[0,:] = 0`
- Gene IDs are mapped to indices using a dictionary created from a gene_info file

The embedding vectors capture semantic relationships between genes, enabling the model to generalize across similar genes even if they weren't seen together during training.

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:85-96](), [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:202-218]()

## Retention and Attention Mechanisms

CellFM uses a specialized attention mechanism called Multi-Head Retention (MHRetention) instead of traditional self-attention. This mechanism is implemented in the `RetentionLayer` class and is particularly well-suited for sparse gene expression data.

```mermaid
graph TD
    Input["Input Features"] --> QProj["Q Projection"]
    Input --> KProj["K Projection"]
    Input --> VProj["V Projection"]
    Input --> UProj["U Projection"]
    
    QProj --> |"Q"| RetComp["Retention<br>Computation"]
    KProj --> |"K"| RetComp
    VProj --> |"V"| RetComp
    UProj --> |"U"| RetComp
    
    RetComp --> Output["Output Features"]
    
    subgraph "MHRetention"
        QProj
        KProj
        VProj
        UProj
        RetComp
    end
```

The retention mechanism includes:
- Multi-head attention projections (Q, K, V, U)
- Gated retention computation
- Feed-forward network for feature transformation

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:99-103](), [tutorials/IdentifyingCelltypelncRNAs.ipynb:560-582]()

## Net Class and Classification Components

The `Net` class implements the task-specific prediction layer using dual classification paths and cross-retention queries:

### Net Architecture
```mermaid
graph TB
    ExtractorBackbone["extractor: Backbone"] --> |"emb"| SliceOp["self.slice(emb)"]
    SliceOp --> |"cls_token, expr_emb"| ClsToken["cls_token"]
    SliceOp --> ExprEmb["expr_emb"]
    
    ClusterEmbParam["cluster_emb: ms.Parameter"] --> CatOp["self.cat1()"]
    ClsToken --> CatOp
    CatOp --> |"clst_emb"| QueryLayers["query_layer: nn.CellList[CrossRetentionLayer]"]
    
    ExprEmb --> |"y="| QueryLayers
    QueryLayers --> |"clst_emb"| SliceClst["self.slice(clst_emb)"]
    SliceClst --> ClsOut["cls_token"]
    SliceClst --> ClusterOut["cluster"]
    
    ClusterOut --> |"self.classifier()"| LabelPred1["labelpred1"]
    ClsOut --> |"self.mm()"| LabelPred2["labelpred2"]
```

### Dual Classification Mechanism

The `Net.forward()` method implements two parallel classification paths:

1. **Cluster-based Classification**: `labelpred1 = self.classifier(cluster).reshape(b, -1)`
2. **Dot-product Classification**: `labelpred2 = self.mm(cls_token, self.cluster_emb.astype(cls_token.dtype))`

### Loss Functions

The `Net.construct()` method applies multiple loss functions:
- `self.nll_loss()` for both classification paths
- `self.logger()` for metric tracking with keys `'gw_celoss'` and `'cw_celoss'`

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:135-200]()

## LoRA Fine-tuning Support

CellFM supports Low-Rank Adaptation (LoRA) for efficient fine-tuning. LoRA adds small, trainable matrices to key layers while keeping the pre-trained weights frozen.

```mermaid
graph TD
    Backbone["Pre-trained Backbone"] --> |"Frozen"| Features["Feature Extraction"]
    
    Features --> |"Without LoRA"| FullFT["Full Fine-tuning<br>(All Parameters)"]
    Features --> |"With LoRA"| LoRAFT["LoRA Fine-tuning<br>(Low-Rank Adaptation)"]
    
    LoRAFT --> LoRAMatrices["Low-Rank Matrices<br>(A, B)"]
    LoRAMatrices --> TrainableParams["Trainable Parameters<br>(~0.1-1% of Full Model)"]
```

LoRA is implemented in the model by:
1. Adding low-rank matrices to projection layers in retention mechanisms
2. Freezing the pre-trained parameters
3. Only training the low-rank matrices during fine-tuning

The `freeze_module` function is used to selectively train only LoRA parameters:

```python
def freeze_module(module, filter_tag=[None]):
    for param in module.trainable_params():
        x = False
        for tag in filter_tag:
            if tag and tag in param.name:
                x = True
                break
        param.requires_grad = x
```

When using LoRA for fine-tuning:
```python
if cfg.lora > 0:
    freeze_module(model.extractor, ["lora"])
```

This configuration allows for efficient fine-tuning with minimal memory requirements, particularly useful for adapting CellFM to specific cell types or tasks.

Sources: [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:130-138](), [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb:130-138, 474-475]()

## Data Flow in CellFM

The complete data flow through the CellFM model can be visualized as follows:

```mermaid
flowchart TB
    subgraph "Input Processing"
        Input["Gene Expression<br>Vector"] --> GeneIDs["Gene ID<br>Mapping"]
        Input --> ExprValues["Expression<br>Values"]
        
        GeneIDs --> GeneEmb["Gene<br>Embeddings"]
        ExprValues --> ValEnc["Value<br>Encoding"]
        
        GeneEmb --> Combined["Combined<br>Feature Vector"]
        ValEnc --> Combined
    end
    
    subgraph "Feature Extraction"
        Combined --> RetLayers["Retention<br>Layers"]
        RetLayers --> Features["Extracted<br>Features"]
    end
    
    subgraph "Classification"
        Features --> CLSToken["CLS Token<br>Extraction"]
        Features --> CrossRet["Cross-Retention<br>Query"]
        
        CrossRet --> ClusterEmb["Cluster<br>Embeddings"]
        
        CLSToken --> DotProd["Dot Product<br>Classification"]
        ClusterEmb --> LinProj["Linear Projection<br>Classification"]
        
        DotProd --> Combine["Combine<br>Predictions"]
        LinProj --> Combine
        
        Combine --> Output["Final<br>Prediction"]
    end
```

This diagram illustrates how data flows through the complete CellFM model, from input gene expression data to final predictions for various downstream tasks.

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:149-196](), [tutorials/MulticlassGeneFunction.ipynb:73-121]()

## Component Interactions in Applications

Different applications of CellFM (cell annotation, gene function prediction, etc.) use the same core components but with task-specific configurations:

| Application | Model Components Used | Specific Configuration |
|-------------|----------------------|------------------------|
| Cell Annotation | Backbone, Cross-Retention, Classification Head | Uses CLS token for cell type prediction |
| Gene Function Prediction | Backbone (as feature extractor), MLP classification | Extracts gene embeddings for prediction |
| Batch Integration | Backbone, Value Encoder/Decoder | Uses encoding-decoding for batch correction |
| Gene Perturbation | Backbone, Cross-Attention | Predicts gene expression changes |
| lncRNA Identification | Backbone, Attention Analysis | Uses attention weights for non-coding RNA analysis |

Each application leverages the pre-trained components of CellFM in different ways, demonstrating the model's versatility as a foundation model for single-cell transcriptomics.

Sources: [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb:414-415](), [tutorials/MulticlassGeneFunction.ipynb:73-121](), [tutorials/IdentifyingCelltypelncRNAs.ipynb:530-705]()

---