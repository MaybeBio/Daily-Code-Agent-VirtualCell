# Cell-type lncRNA Identification

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb](tutorials/CellAnnotation/CellAnnotation_finetune.ipynb)
- [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb](tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb)
- [tutorials/IdentifyingCelltypelncRNAs.ipynb](tutorials/IdentifyingCelltypelncRNAs.ipynb)
- [tutorials/MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb)

</details>



## Purpose and Scope

This document explains how to use CellFM to identify cell-type-specific long non-coding RNAs (lncRNAs) by leveraging the model's attention mechanisms. lncRNAs are non-protein-coding RNA transcripts that play important regulatory roles in cell biology. Identifying cell-type-specific lncRNAs can provide insights into cell identity and function.

CellFM's foundation model architecture allows it to learn complex patterns in gene expression data, making it particularly well-suited for identifying genes (including lncRNAs) that are important for specific cell types.

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:6-9]()

## Workflow Overview

The identification of cell-type-specific lncRNAs with CellFM follows this general workflow:

```mermaid
flowchart TD
    A["Preprocessed scRNA-seq Data"] --> B["Load Pre-trained CellFM Model"]
    B --> C["Extract Attention Weights"]
    C --> D["Rank Genes by Attention Score"]
    D --> E["Filter for Non-coding RNAs"]
    E --> F["Identify Cell-type-specific lncRNAs"]
    
    subgraph "Model Components"
        B1["CellFM Model"] --> B2["Backbone Model"]
        B2 --> B3["Attention/Retention Mechanisms"]
        B1 --> B4["Classification Layer"]
    end
    
    subgraph "Data Processing"
        A1["Single-cell Data"] --> A2["Gene Expression Matrix"]
        A2 --> A3["Gene Mapping"]
        A3 --> A4["Preprocessed Input"]
    end
    
    C -.-> B3
```

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:10-60](), [tutorials/IdentifyingCelltypelncRNAs.ipynb:517-604]()

## Data Preparation and Setup

### Dataset Requirements

For cell-type lncRNA identification, you need:

1. A preprocessed single-cell RNA-seq dataset in h5ad or h5 format
2. Cell type annotations for each cell
3. Gene information including classification as protein-coding or non-coding

### Environment Configuration

First, set up the necessary imports and configure the CellFM environment:

```python
import os
import numpy as np
import pandas as pd
import scanpy as sc
import mindspore as ms
from tqdm import tqdm
from collections import defaultdict

# Import CellFM modules
from config import Config
from model import *
from metrics import *
from utils import Wrapper
from data_process import Prepare
```

### Loading a Dataset

The example below shows how to load an annotated PBMC (Peripheral Blood Mononuclear Cell) dataset:

```python
# Set device configuration
ms.set_context(
    device_target='GPU', 
    mode=ms.GRAPH_MODE,
    device_id=0,
)

# Configure CellFM parameters
cfg = Config()
cfg.nonz_len = 2048
cfg.enc_dims = 1536
cfg.enc_nlayers = 2
cfg.enc_num_heads = 48
cfg.num_cls = trainset.cls
cfg.pad_zero = True

# Load dataset and create data loaders
adata, batch = read_h5ad("path/to/PBMC.h5ad", fold=1)
trainset = SCrna(adata, batch, mode='train')
testset = SCrna(adata, batch, mode='test')

# Create data preparation object and test loader
prep = Prepare(cfg.nonz_len, pad=1, mask_ratio=0, random=False)
test_loader = build_dataset(testset, prep, 1, drop=True, shuffle=False)
```

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:315-394]()

## Model Loading and Attention Extraction

### Loading a Pre-trained Model

A pre-trained CellFM model is loaded to extract attention patterns:

```python
# Create model architecture
backbone = Backbone(len(trainset.geneset), cfg)
model = Net(backbone, cfg)

# Load pre-trained weights
model_path = "checkpoint/PBMC-1-30_1055.ckpt"
ms.load_param_into_net(model, ms.load_checkpoint(model_path))
```

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:403-509]()

### Extracting Attention Weights

The key insight of this approach is using the cross-attention mechanism of CellFM to identify which genes the model attends to when classifying cell types:

```mermaid
graph TD
    subgraph "Attention Extraction Process"
        A["Input Gene Expression Data"] --> B["CellFM Forward Pass"]
        B --> C["Access Last Attention Layer"]
        C --> D["Extract Query-Key Attention Scores"]
        D --> E["Calculate Gene Importance per Cell-type"]
    end
    
    subgraph "CellFM Architecture"
        M1["Gene Embedding"] --> M2["Value Encoder"]
        M2 --> M3["Retention Layers"]
        M3 --> M4["Cross-Retention Query Layer"]
        M4 -.-> C
    end
```

The attention weights are extracted using the following steps:

1. Process each cell through the model
2. Access the attention scores from the cross-retention layer
3. Average attention scores by cell type
4. Rank genes based on their attention scores

```python
# Initialize dictionaries to store attention scores
attention_map = {}
for i in range(cfg.num_cls):
    attention_map[i] = defaultdict(list)

# Process data through model and extract attention
for idx, data in tqdm(enumerate(test_loader), total=len(test_loader)):
    nonz_data, nonz_gene, zero_idx, label = data
    
    # Forward pass through model up to the attention layer
    emb = model.extractor(nonz_data, nonz_gene, zero_idx)
    cls_token, expr_emb = emb[:,0], emb[:,1:]
    
    # Extract attention scores
    attn_mask = model.slice(zero_idx, (0,1), (-1,-1))
    clst_emb = model.cat1((cls_token.reshape(-1,1,d), 
                           model.tile(model.cluster_emb.astype(cls_token.dtype).reshape(1,-1,d), (b,1,1))))
    
    # Access attention scores from the cross-attention layer
    attn2 = model.query_layer[-1].attn2
    q, k, v, u = attn2.qkvu_compute(clst_emb, expr_emb)
    
    # Process attention scores
    Q = attn2.kernelQ(Q)
    K = attn2.kernelK(K)
    attn_scores = Q @ K.permute(0,1,3,2)
    
    # Store scores by cell type
    cell_type = label.asnumpy()[0]
    gene_names = nonz_gene.asnumpy()[0]
    for idx, gene_idx in enumerate(gene_names):
        attention_map[cell_type][gene_idx].append(attn_scores[idx])
```

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:517-607]()

## Identifying Cell-type-specific lncRNAs

### Processing Attention Scores

The attention scores are averaged and sorted for each cell type:

```python
# Average attention scores for each gene in each cell type
for i in range(cfg.num_cls):
    for k in attention_map[i]:
        attention_map[i][k] = sum(attention_map[i][k]) / len(attention_map[i][k])

# Sort genes by attention score for each cell type
for i in range(cfg.num_cls):
    attention_map[i] = sorted(attention_map[i].items(), key=lambda x:x[1], reverse=True)
```

### Filtering for lncRNAs

After ranking genes based on attention scores, non-coding genes are identified using a reference gene information file:

```python
# Load gene information
df = pd.read_csv('../csv/expand_gene_info.csv', index_col=0, header=0)
geneset = {i+1:j for i,j in enumerate(df.index)}
feature = dict(zip(df.index, df['feature']))
id2label = adata.obs['cell_type'].cat.categories.values

# Extract top cell-type-specific lncRNAs
topk = 100
for i in range(cfg.num_cls):
    print(id2label[i])
    # Get top k genes for this cell type
    topk_gene = [gene[0] for gene in attention_map[i][:topk]]
    topk_gene = [geneset[gene] for gene in topk_gene]
    
    # Separate protein-coding from non-coding genes
    non_encoded_gene, encoded_gene = [], []
    for gene in topk_gene:
        if feature[gene] != 'protein coding':
            non_encoded_gene.append(gene)
        else:
            encoded_gene.append(gene)
            
    print('encoded gene:', encoded_gene)
    print('non encoded gene:', non_encoded_gene)
```

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:623-705]()

## Example Results

When applied to a PBMC dataset with 7 cell types, CellFM can identify cell-type-specific lncRNAs such as:

| Cell Type | Top lncRNAs |
|-----------|-------------|
| CD4T | MIR29A, IQCH-AS1, CD27-AS1, ENTPD1-AS1, ZNF337-AS1 |
| CD14+Mono | MIR29A, LINC01004, HOTAIRM1 |
| B | ZNF674-AS1, ZBTB20-AS1, ZNF337-AS1, MIR29A, ENTPD1-AS1 |
| CD8T | ENTPD1-AS1, HOTAIRM1, ZNF674-AS1 |
| NK | ZBTB20-AS1, HOTAIRM1 |
| FCGR3A+Mono | MIR29A, ZNF337-AS1, LINC01004, ENTPD1-AS1 |
| Dendritic | MIR29A, ENTPD1-AS1 |

This analysis reveals several interesting patterns:
- Some lncRNAs like MIR29A and ENTPD1-AS1 appear across multiple cell types
- Others like HOTAIRM1 are more specific to certain cell types (monocytes, CD8T, NK)
- The pattern of lncRNA specificity follows expected cell lineage relationships

Sources: [tutorials/IdentifyingCelltypelncRNAs.ipynb:689-705]()

## Best Practices and Considerations

When identifying cell-type-specific lncRNAs using CellFM, consider the following:

1. **Data Quality**: Use high-quality scRNA-seq data with clear cell type annotations.

2. **Model Selection**: Use a well-trained CellFM model that has been exposed to diverse cell types.

3. **Attention Threshold**: Consider both the absolute value and relative ranking of attention scores.

4. **Biological Validation**: Validate findings with experimental methods or by consulting literature.

5. **Visualization**: Consider visualizing the distribution of attention scores to identify meaningful thresholds.

6. **Gene Reference**: Use a comprehensive and up-to-date gene annotation database to correctly classify coding vs. non-coding genes.

7. **Cell Type Granularity**: Be aware that the specificity of identified lncRNAs depends on the granularity of cell type definitions in your dataset.

Sources: [readme.md:93-95](), [tutorials/IdentifyingCelltypelncRNAs.ipynb:6-9]()

## Integration with Other CellFM Features

Cell-type lncRNA identification can be integrated with other CellFM functionalities:

```mermaid
graph TD
    A["CellFM Pre-trained Model"] --> B["Cell-type lncRNA Identification"]
    A --> C["Cell Type Annotation"]
    A --> D["Gene Function Prediction"]
    A --> E["Batch Effect Correction"]
    A --> F["Gene Perturbation"]
    
    B -.-> G["Biological Insights"]
    C -.-> G
    D -.-> G
    F -.-> G
    
    B <-.-> C["Cell Type Annotation"]
    B <-.-> D["Gene Function Prediction"]
```

The identified cell-type-specific lncRNAs can inform other analyses:

1. **Cell Type Annotation**: Identified lncRNAs can serve as cell type markers
2. **Gene Function Prediction**: Co-expression patterns with protein-coding genes can suggest functional roles
3. **Gene Perturbation**: Candidate lncRNAs can be prioritized for perturbation experiments

Sources: [readme.md:71-95]()

## Summary

CellFM provides a powerful approach for identifying cell-type-specific lncRNAs through its attention mechanisms. By leveraging the model's ability to learn important patterns in gene expression data, it can identify non-coding genes that may play important regulatory roles in specific cell types. This approach complements traditional differential expression analysis and provides a unique perspective on the functional importance of lncRNAs in cellular identity and function.