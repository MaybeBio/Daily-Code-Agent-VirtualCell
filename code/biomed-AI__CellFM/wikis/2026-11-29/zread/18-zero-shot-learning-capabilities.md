

CellFM's zero-shot learning capabilities represent a breakthrough in single-cell analysis, enabling the model to perform cell type annotation on completely unseen cell types without any task-specific training. This capability leverages the model's pre-trained knowledge of gene-gene relationships and cellular biology to generalize to novel biological contexts.

## Core Architecture for Zero-shot Learning

The zero-shot learning framework in CellFM is built upon a two-stage architecture that separates feature extraction from task-specific adaptation. The core model remains frozen during zero-shot applications, preserving its pre-trained biological knowledge while allowing lightweight adaptation layers to learn the specific classification task.

### Model Components

The zero-shot implementation utilizes a specialized `Backbone` class that inherits the core CellFM architecture but is optimized for annotation tasks [tutorials/CellAnnotation/annotation_model.py#L6-L45]:

```python
class Backbone(nn.Cell):
    def __init__(self, n_genes, cfg, **kwargs):
        super().__init__()
        self.depth = cfg.enc_nlayers
        self.if_cls = cfg.label
        self.n_genes = n_genes
        # Gene embeddings and CLS token
        self.gene_emb = ms.Parameter(
            initializer(XavierNormal(0.5), [n_genes+1+(-n_genes-1)%8, cfg.enc_dims])
        )
        self.cls_token = ms.Parameter(initializer(XavierNormal(0.5), [1,1,cfg.enc_dims]))
```

The backbone incorporates the same retention mechanism and gene embedding strategy as the core CellFM model, ensuring consistent feature representation across different tasks.

### Task-Specific Adaptation Layer

The zero-shot capability is achieved through a lightweight adaptation network that sits on top of the frozen backbone [tutorials/CellAnnotation/annotation_model.py#L47-L95]:

```python
class Net(nn.Cell):
    def __init__(self, backbone, cfg, **kwargs):
        super().__init__()
        self.num_class = cfg.num_cls
        self.extractor = backbone
        # Learnable cluster embeddings for each cell type
        self.cluster_emb = ms.Parameter(
            initializer(XavierNormal(0.5), [cfg.num_cls, cfg.enc_dims])
        )
        # Cross-retention layers for cell-cluster interaction
        self.query_layer = nn.CellList([
            CrossRetentionLayer(cfg.enc_dims, cfg.enc_num_heads, cfg.enc_dropout, False)
            for i in range(2)
        ])
```

This architecture enables the model to learn task-specific representations while leveraging the frozen backbone's biological knowledge.

## Zero-shot Training Pipeline

The training process for zero-shot learning follows a carefully designed pipeline that maximizes the model's ability to generalize to unseen cell types.

### Parameter Freezing Strategy

A critical aspect of zero-shot learning is the selective freezing of backbone parameters to preserve pre-trained knowledge [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb#L43-L51]:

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

This function is applied to the backbone extractor during training [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb#L205]:

```python
freeze_module(model.extractor)
```

### Dual-Path Classification Mechanism

The zero-shot model employs a sophisticated dual-path classification approach that combines both learnable and fixed representations:

1. **Learnable Path**: Uses cross-retention mechanisms to interact cell embeddings with learnable cluster embeddings
2. **Fixed Path**: Directly computes similarity between cell representations and cluster prototypes

This dual approach enhances robustness and improves generalization to novel cell types [tutorials/CellAnnotation/annotation_model.py#L71-L85]:

```python
def forward(self, expr, gene, zero_idx):
    emb = self.extractor(expr, gene, zero_idx)
    cls_token, expr_emb = emb[:,:1], emb[:,1:]
    b, l, d = expr_emb.shape
    
    # Combine CLS token with cluster embeddings
    clst_emb = self.cat1((
        cls_token.reshape(-1,1,d),
        self.tile(self.cluster_emb.astype(cls_token.dtype), (b,1,1))
    ))
    
    # Apply cross-retention layers
    for query in self.query_layer:
        clst_emb = query(clst_emb, y=expr_emb, attn_mask=attn_mask.reshape(b,1,-1,1))
    
    cls_token, cluster = clst_emb[:,0], clst_emb[:,1:]
    labelpred1 = self.classifier(cluster).reshape(b,-1)
    labelpred2 = self.mm(cls_token, self.cluster_emb.astype(cls_token.dtype))
    return labelpred1, labelpred2
```

## Implementation Workflow

The zero-shot learning implementation follows a systematic workflow that can be visualized as follows:

```mermaid
flowchart TD
    A[Load Pre-trained CellFM Checkpoint] --> B[Initialize Backbone]
    B --> C[Load Pre-trained Weights]
    C --> D[Create Zero-shot Model]
    D --> E[Freeze Backbone Parameters]
    E --> F[Prepare Dataset]
    F --> G[Train Adaptation Layer Only]
    G --> H[Evaluate on Test Data]
    
    subgraph "Key Components"
        I[Gene Embeddings] --> J[Retention Layers]
        J --> K[CLS Token]
        K --> L[Cross-Retention]
        L --> M[Dual Classification]
    end
```

### Data Preparation

The zero-shot training requires careful data preparation to ensure the model can generalize effectively [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb#L54-L95]:

```python
class SCrna():
    def __init__(self, adata, mode='train', prep=True):
        self.cls = len(adata.obs['cell_type'].unique())
        if mode == "train":
            adata = adata[adata.obs.train == 0]
        elif mode == 'val':
            adata = adata[adata.obs.train == 1]
        else:
            adata = adata[adata.obs.train == 2]
        
        # Load gene information and create gene mapping
        self.gene_info = pd.read_csv(f'../../csv/expand_gene_info.csv', index_col=0, header=0)
        self.geneset = {j:i+1 for i,j in enumerate(self.gene_info.index)}
```

The data preprocessing includes gene filtering, normalization, and proper handling of sparse expression matrices to maintain compatibility with the pre-trained model.

### Training Configuration

The training process for zero-shot learning uses specific hyperparameters optimized for rapid convergence of the adaptation layer [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb#L206-L220]:

```python
optimizer = nn.Adam(model.trainable_params(), 1e-4, weight_decay=1e-5)
update_cell = nn.DynamicLossScaleUpdateCell(1, 2, 1000)
wrapper = Wrapper(model, optimizer)
trainer = Model(
    wrapper,
    eval_network=model,
    amp_level='O0',
    metrics={
        'accuracy': annote_metric(trainset.cls, key='accuracy'),
    },
    eval_indexes=[0,1,2]
)
```

## Performance Characteristics

The zero-shot learning capability demonstrates remarkable efficiency and effectiveness:

- **Training Speed**: Converges rapidly within 20-25 epochs due to the limited number of trainable parameters
- **Memory Efficiency**: Only the adaptation layer parameters require gradients, significantly reducing memory requirements
- **Generalization**: Maintains high accuracy on completely unseen cell types through leveraging pre-trained biological knowledge

### Training Progress

The training log shows rapid convergence with loss values decreasing from ~2.5 to <0.001 within the first few epochs [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb#L400-L600]. This indicates effective utilization of the pre-trained representations for the new task.

## Key Advantages

CellFM's zero-shot learning capabilities offer several significant advantages for single-cell analysis:

1. **Rapid Adaptation**: New cell type annotation tasks can be solved with minimal training time
2. **Knowledge Transfer**: Pre-trained biological knowledge is effectively transferred to novel contexts
3. **Parameter Efficiency**: Only a small fraction of parameters require training, reducing computational costs
4. **Robust Generalization**: The dual-path classification mechanism ensures reliable performance on unseen cell types

> [!TIP]
> The success of zero-shot learning in CellFM hinges on the quality of the pre-trained gene embeddings and the retention mechanism's ability to capture meaningful biological relationships during the initial training phase.

> [!TIP]
> The dual-path classification strategy, combining both learnable and fixed similarity computations, provides robustness against domain shift and improves generalization to truly novel cell types.

## Integration with CellFM Ecosystem

The zero-shot learning capabilities seamlessly integrate with the broader CellFM ecosystem, sharing the same underlying architecture and gene embeddings. This consistency ensures that zero-shot models can benefit from continuous improvements in the core pre-trained models.

For developers looking to extend zero-shot capabilities to other tasks, the modular design allows for easy adaptation while maintaining the core principles of frozen backbone training and lightweight task-specific adaptation.

The zero-shot learning framework represents a significant advancement in making sophisticated single-cell analysis accessible to researchers without requiring extensive computational resources or task-specific training data.