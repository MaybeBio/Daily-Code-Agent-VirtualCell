

Gene Function Prediction in CellFM leverages the powerful gene embeddings learned during pre-training to predict various functional annotations for genes, including Gene Ontology (GO) terms and other biological annotations. This capability enables researchers to systematically annotate genes with their predicted functions based on learned representations from single-cell expression data.

## Architecture Overview

The gene function prediction framework builds upon CellFM's pre-trained gene embeddings and applies specialized classification heads for different prediction tasks. The system supports both binary classification (single function prediction) and multi-label classification (multiple functions per gene).

```mermaid
graph TD
    A[Pre-trained Gene Embeddings] --> B[Function Prediction Models]
    B --> C[Binary Classification]
    B --> D[Multi-label Classification]
    C --> E[MLP Head]
    D --> F[MLP_GO Head]
    E --> G[Function Prediction]
    F --> G
    H[Gene Annotations] --> I[Training Data]
    I --> B
```

## Model Components

### Binary Classification Model

The binary classification approach uses a multi-layer perceptron (MLP) that takes gene embeddings as input and predicts whether a gene belongs to a specific functional category [BinaryclassGeneFunction.ipynb](tutorials/BinaryclassGeneFunction.ipynb#L43-L86):

```python
class MLP(nn.Cell):
    def __init__(self, gene_emb, cfg, shard=None):
        super().__init__()
        self.depth = cfg.enc_nlayers
        self.gene_emb = ms.Parameter(ms.Tensor(gene_emb))
        emb_dims = gene_emb.shape[-1]
        self.gene_emb.requires_grad = False
        self.mlp = nn.SequentialCell(
            nn.Dense(emb_dims, emb_dims//2, has_bias=False),
            nn.Dropout(p=0.15),
            nn.SiLU(),
            nn.Dense(emb_dims//2, emb_dims//4, has_bias=False),
            nn.Dropout(p=0.15),
            nn.SiLU(),
            nn.Dense(emb_dims//4, 2, has_bias=False),
        )
```

### Multi-label Classification Model

For predicting multiple GO terms simultaneously, the MLP_GO model employs a more sophisticated architecture with layer normalization and deeper networks [MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb#L25-L73):

```python
class MLP_GO(nn.Module):
    def __init__(self, gene_emb, label_size, hidden_dim=1028, num_emb_layers=2, dropout=0.2):
        super(MLP_GO, self).__init__()
        
        self.gene_emb = gene_emb
        feature_dim = gene_emb.shape[-1]
        
        # Embedding layers
        self.input_block = nn.Sequential(
            nn.LayerNorm(feature_dim, eps=1e-6),
            nn.Linear(feature_dim, hidden_dim),
            nn.SiLU()
        )
        
        # Output layer
        self.output_block = nn.Sequential(
            nn.Linear(hidden_dim, 512),
            nn.Dropout(p=0.2),
            nn.SiLU(),
            nn.Linear(512, 256),
            nn.Dropout(p=0.2),
            nn.SiLU(),
            nn.Linear(256, self.label_size)
        )
```

## Data Preparation

### Gene Embedding Loading

Gene embeddings are loaded from pre-trained CellFM models and stored as frozen parameters [BinaryclassGeneFunction.ipynb](tutorials/BinaryclassGeneFunction.ipynb#L200-L207):

```python
gene_index = pd.read_csv(f'../../csv/gene_info.csv', index_col=0, header=0).index
gene_emb = ms.load_checkpoint("../checkpoint/base_weight.ckpt")['gene_emb'].value()
```

### Dataset Structure

The training data includes gene annotations from various sources, organized with cross-validation splits for robust evaluation [BinaryclassGeneFunction.ipynb](tutorials/BinaryclassGeneFunction.ipynb#L135-L185):

```python
class SCrna():
    def __init__(self, path, data, fold, mode, gene_index):
        self.mode = mode
        adata = sc.read_h5ad(f'{path}/t123.h5ad')
        common_gene = np.intersect1d(list(adata.var_names), list(gene_index))
        self.adata = adata[:, common_gene].copy()
        gene = self.adata.var[self.adata.var[f'train_{data}'] > -1]
        idx = gene[f'train_{data}'] == fold
        self.geneset = {j: i+1 for i, j in enumerate(gene_index)}
```

## Training Process

### Binary Classification Training

The binary classification task uses negative log-likelihood loss with careful data splitting for cross-validation [BinaryclassGeneFunction.ipynb](tutorials/BinaryclassGeneFunction.ipynb#L43-L86):

```python
def construct(self, gene_id, label):
    gene_emb = self.gather(self.gene_emb, gene_id, 0).astype(ms.float32)
    func_pred = self.mlp(gene_emb)
    loss = self.nll_loss(self.logsoftmax(func_pred), label)
    if self.training:
        return loss
    else:
        return loss, func_pred, label
```

### Multi-label Classification Training

Multi-label classification employs weighted binary cross-entropy loss to handle class imbalance [MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb#L400-L450):

```python
loss = criterion(outputs, batch_labels.float())
loss = (loss*batch_labels).sum()/batch_labels.sum() + (loss*(1-batch_labels)).sum()/(1-batch_labels).sum()
```

## Evaluation Metrics

### Binary Classification Metrics

For binary tasks, the system uses accuracy, F1-score, and other standard metrics [metrics.py](metrics.py#L14-L29):

```python
class BinaryACC(ms.train.Metric):
    def __init__(self, threshold=0.5):
        super(BinaryACC, self).__init__()
        self.threshold = threshold
        self.correct_num = 0
        self.total_num = 0
```

### Multi-label Classification Metrics

Multi-label evaluation uses Area Under Precision-Recall Curve (AUPR) and F-max score [MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb#L470-L490):

```python
precision, recall, _ = precision_recall_curve(y_true, y_scores)
aupr = auc(recall, precision)

best_f1 = 0
thresholds = np.arange(0.0, 1.0, interval)
for threshold in thresholds:
    predictions = (y_scores >= threshold).astype(int)
    f1 = f1_score(y_true, predictions, average='macro')
    best_f1 = max(best_f1, f1)
```

## Configuration and Hyperparameters

### Training Configuration

Key hyperparameters for gene function prediction include:

| Parameter | Binary Classification | Multi-label Classification | Description |
|-----------|----------------------|---------------------------|-------------|
| Learning Rate | 1e-4 | 1e-4 | Optimizer learning rate |
| Batch Size | 4 | 1024 | Training batch size |
| Epochs | 30 | 5 | Number of training epochs |
| Dropout | 0.15 | 0.2 | Dropout rate for regularization |
| Hidden Dim | emb_dims//2 | 1028 | Hidden layer dimensions |

### Model Configuration

The configuration system allows flexible setup for different prediction tasks [BinaryclassGeneFunction.ipynb](tutorials/BinaryclassGeneFunction.ipynb#L180-L210):

```python
class config:
    def __init__(self, args):
        self.id = args['id']
        self.epoch = args['epoch']
        self.batch = args['batch']
        self.fold = args['fold']
        self.fp16 = args['fp16']
        self.data = args['data']
        self.datapath = args['datapath']
        self.readpath = args['readpath']
        self.savepath = args['savepath']
        self.lr = args['lr']
```

## Performance Results

### Binary Classification Performance

Typical binary classification results show strong performance with accuracy around 77.6% and weighted F1-score of 71.9% [BinaryclassGeneFunction.ipynb](tutorials/BinaryclassGeneFunction.ipynb#L83-L84):

```
{'accuracy': 0.7764705882352941, 'macro f1': 0.5817145817145817, 
 'weighted f1': 0.719386931151637, 'macro recall': 0.5829725829725829, 
 'macro precision': 0.7875000000000001}
```

### Multi-label Classification Performance

Multi-label GO term prediction achieves AUPR of 0.7663 and F-max score of 0.8215 on test data [MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb#L540-L545):

```
best epoch: 4, best valid loss: 0.8872, Test Loss: 0.4436, 
Test AUPR: 0.7663, Test Fmax: 0.8215
```

## Implementation Workflow

```mermaid
flowchart TD
    A[Load Pre-trained Embeddings] --> B[Prepare Gene Annotations]
    B --> C[Configure Model Parameters]
    C --> D[Initialize Classification Model]
    D --> E[Setup Training Data]
    E --> F[Train Model]
    F --> G[Evaluate Performance]
    G --> H[Save Best Model]
    H --> I[Predict Gene Functions]
```

> [!TIP]
> The gene function prediction models use frozen pre-trained embeddings, ensuring that the learned biological knowledge from CellFM is preserved while allowing task-specific adaptation through the classification heads.

> [!TIP]
> For multi-label classification, the weighted loss function helps address the severe class imbalance typical in GO term annotation, where some functions are rare while others are common.

## Next Steps

To explore gene function prediction further, you can:

1. **Try the tutorials**: Work through [BinaryclassGeneFunction.ipynb](tutorials/BinaryclassGeneFunction.ipynb) and [MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb) for hands-on experience
2. **Understand the core model**: Review [CellFM Core Model Design](5-cellfm-core-model-design) to understand how the gene embeddings are generated
3. **Explore other applications**: Check [Cell Type Annotation](11-cell-type-annotation) for related functional analysis capabilities
4. **Examine training details**: See [Training Configuration and Hyperparameters](8-training-configuration-and-hyperparameters) for optimization strategies