

Batch effect correction is a critical preprocessing step in single-cell RNA sequencing analysis that removes technical variations between different batches while preserving biological signals. CellFM provides a sophisticated approach to batch integration through fine-tuning the foundation model on multi-batch datasets.

## Architecture Overview

The batch effect correction pipeline in CellFM leverages the foundation model's representation learning capabilities, enhanced with specialized integration techniques. The architecture consists of several key components working in concert to achieve effective batch removal while maintaining cell type fidelity.

```mermaid
flowchart TD
    A[Input Multi-batch Data] --> B[Data Preprocessing]
    B --> C[Gene Expression Normalization]
    C --> D[CellFM Foundation Model]
    D --> E[Batch Integration Fine-tuning]
    E --> F[ECS Loss Optimization]
    F --> G[Integrated Embeddings]
    G --> H[Downstream Analysis]
    
    subgraph "Fine-tuning Components"
        E --> I[Cluster Embeddings]
        E --> J[Attention Mechanisms]
        E --> K[Reconstruction Loss]
    end
    
    subgraph "Evaluation Metrics"
        G --> L[SCIB Metrics]
        G --> M[Batch Mixing]
        G --> N[Biological Conservation]
    end
```

## Core Implementation

### Data Processing Pipeline

The batch integration process begins with sophisticated data handling that ensures compatibility across different experimental batches:

```python
class TestSCrna():
    def __init__(self, adata, prep=True):
        # Load gene information from expanded gene database
        self.gene_info = pd.read_csv(f'../../csv/expand_gene_info.csv', index_col=0, header=0)
        self.geneset = {j:i+1 for i,j in enumerate(self.gene_info.index)}
        
        # Batch encoding
        adata.obs['batch'] = adata.obs['batch'].astype('category')
        bi = adata.obs['batch'].cat.codes.values
        adata.obs['bi'] = bi
        
        # Cell type labeling
        adata.obs['cell_type'] = adata.obs['cell_type'].astype('category')
        label = adata.obs['cell_type'].cat.codes.values
        adata.obs['label'] = label
```

The preprocessing pipeline handles gene matching across batches, ensuring consistent feature spaces, and encodes both batch and cell type information for downstream integration tasks.

### Fine-tuning Model Architecture

The integration model extends CellFM's foundation architecture with specialized components for batch correction:

```python
class FinetuneModel(nn.Cell):
    def __init__(self, n_genes, cfg, **kwargs):
        # Enhanced cluster embeddings for batch integration
        if cfg.label:
            self.cluster_emb = ms.Parameter(
                initializer(XavierNormal(0.5), [cfg.num_cls, cfg.enc_dims])
            )
            self.query = RetentionLayer(
                cfg.enc_dims, cfg.enc_num_heads, 0.5, 0, 0, False
            )
            self.classifier = nn.Dense(cfg.enc_dims, 1, has_bias=False)
```

The model incorporates **explicit cluster embeddings** that learn batch-invariant representations of cell types, enabling the model to distinguish biological variation from technical batch effects.

### Enhanced Contrastive Similarity (ECS) Loss

A key innovation in CellFM's batch integration is the ECS loss, which optimizes embedding similarity to improve batch mixing:

```python
if self.ecs:
    # Normalize cell embeddings for batch integration
    cell_emb_normed = self.norm1(cw_pred)
    
    # Compute cosine similarity matrix
    cos_sim = self.mm(cell_emb_normed, cell_emb_normed)
    
    # Mask diagonal elements (self-similarity)
    batch_size = cos_sim.shape[0]
    eye_mask = self.eye(batch_size, batch_size, ms.float32)
    cos_sim = cos_sim * (1 - eye_mask)
    
    # Optimize positive similarities only
    cos_sim = self.relu(cos_sim)
```

The ECS mechanism encourages cells of the same type across different batches to have similar embeddings while maintaining distinctiveness between different cell types.

## Training Configuration

### Key Parameters for Batch Integration

| Parameter | Default | Description | Impact on Integration |
|-----------|---------|-------------|----------------------|
| `ecs_threshold` | 0.8 | ECS loss activation threshold | Controls strength of batch mixing |
| `enc_dims` | 1536 | Encoder dimensionality | Higher dimensions capture more complex patterns |
| `enc_nlayers` | 40 | Number of encoder layers | Deeper networks learn better representations |
| `dropout` | 0.1 | Dropout rate | Prevents overfitting to batch-specific patterns |
| `label` | False | Enable cell type classification | When true, improves biological preservation |

### Loss Function Composition

The total loss for batch integration combines multiple objectives:

```python
# Reconstruction losses preserve expression information
loss1 = self.reconstruct1(gw_pred, raw_nzdata, mask)
loss2 = self.reconstruct2(cw_pred, raw_nzdata, mask)

# Classification losses maintain biological fidelity
if self.if_cls:
    loss5 = self.nll_loss(logits1, label, self.weight.astype(ms.float32))[0]
    loss6 = self.nll_loss(logits2, label, self.weight.astype(ms.float32))[0]

# ECS loss enhances batch mixing
loss = loss1 + loss2 + loss5 + loss6 + ecs_loss
```

> [!TIP]
> The multi-objective loss function is carefully balanced to ensure batch effect removal without compromising biological signal preservation. The reconstruction losses maintain expression fidelity, while classification losses preserve cell type distinctions.

## Evaluation and Metrics

### SCIB Integration Metrics

CellFM utilizes the comprehensive SCIB (Single-cell Integration Benchmark) metrics suite for quantitative evaluation:

```python
def eval_scib_metrics(adata, batch_key="str_batch", label_key="celltype", embed_key="X"):
    import scib
    
    results = scib.metrics.metrics(
        adata, adata_int=adata,
        batch_key=batch_key, label_key=label_key, embed=embed_key,
        silhouette_=True, graph_conn_=True, pcr_=True,
        nmi_=True, ari_=True
    )
    
    # Calculate biological conservation score
    result_dict["avg_bio"] = np.mean([
        result_dict["NMI_cluster/label"],
        result_dict["ARI_cluster/label"], 
        result_dict["ASW_label"]
    ])
```

The evaluation framework provides both **batch mixing metrics** (how well batches are integrated) and **biological conservation metrics** (how well biological signals are preserved).

## Practical Implementation

### Data Requirements

For effective batch integration, ensure your dataset meets these criteria:

1. **Consistent Gene Annotation**: Use the expanded gene database (`expand_gene_info.csv`) for gene mapping
2. **Batch Metadata**: Include batch information in `adata.obs['batch']`
3. **Cell Type Labels**: Provide cell type annotations in `adata.obs['cell_type']`
4. **Quality Control**: Apply gene and cell filtering (200-2048 genes per cell)

### Integration Workflow

```mermaid
flowchart LR
    A[Load Multi-batch Data] --> B[Preprocess & Filter]
    B --> C[Initialize Integration Model]
    C --> D[Configure ECS Parameters]
    D --> E[Fine-tune on Dataset]
    E --> F[Generate Integrated Embeddings]
    F --> G[Evaluate with SCIB Metrics]
    G --> H[Visualize Integration Results]
```

### Performance Optimization

> [!TIP]
> For large-scale integration tasks, consider enabling `recompute=True` to reduce memory usage during training, and adjust `ecs_threshold` based on your dataset's complexity. Higher thresholds work better for datasets with strong biological signals.

## Next Steps

After successful batch integration, you can proceed with downstream analyses:

- [Cell Type Annotation](11-cell-type-annotation) for automated cell labeling
- [Gene Function Prediction](12-gene-function-prediction) using integrated data
- [Perturbation Response Analysis](14-perturbation-response-analysis) with batch-corrected inputs

The integrated embeddings from CellFM provide a robust foundation for various single-cell analyses, free from technical batch artifacts while preserving the underlying biological complexity.