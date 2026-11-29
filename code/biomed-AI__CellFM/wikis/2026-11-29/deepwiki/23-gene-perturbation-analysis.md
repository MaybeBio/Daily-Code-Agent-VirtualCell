# Gene Perturbation

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [config.py](config.py)
- [figures/model.png](figures/model.png)
- [metrics.py](metrics.py)
- [readme.md](readme.md)
- [tutorials/Perturbation/GenePerturbation.ipynb](tutorials/Perturbation/GenePerturbation.ipynb)

</details>



## Purpose and Scope

This page describes how to use CellFM for gene perturbation analysis. Gene perturbation involves predicting cellular responses to gene modifications, allowing researchers to understand gene function and regulatory networks without performing extensive wet-lab experiments. CellFM provides specialized components for accurate gene perturbation predictions based on single-cell transcriptomic data.

For other applications of CellFM, see:
- [Cell Type Annotation](#6.1)
- [Gene Function Prediction](#6.2)
- [Batch Effect Correction](#6.3)
- [Cell-type lncRNA Identification](#6.5)

Sources: [readme.md:89-91](), [tutorials/Perturbation/GenePerturbation.ipynb]()

## Gene Perturbation Overview

Gene perturbation analysis predicts how cellular gene expression changes when specific genes are modified (knocked out, overexpressed, or inhibited). CellFM's foundation model can be trained to predict these expression changes, particularly for evaluating differential expression of genes following perturbation.

The perturbation workflow in CellFM leverages the GEARS framework for implementation, combined with CellFM's powerful representation capabilities. This enables researchers to predict cellular responses to genetic alterations that may not have been observed in the training data.

```mermaid
flowchart TD
    subgraph "Gene Perturbation Pipeline"
        Input["Input Cell Expression Data"] --> |"Pre-processing"| ProcessedData["Processed Cell Expression"]
        ProcessedData --> |"CellFM Embedding"| CellEmbed["Cell Representation"]
        GeneInput["Target Gene(s) for Perturbation"] --> |"Selection"| PertGenes["Perturbation Target(s)"]
        
        CellEmbed --> PertModel["Perturbation Model (GEARS)"]
        PertGenes --> PertModel
        
        PertModel --> |"Predict"| PredExpr["Predicted Expression after Perturbation"]
        PredExpr --> |"Evaluate"| Metrics["Performance Metrics"]
    end
```

Sources: [tutorials/Perturbation/GenePerturbation.ipynb:18-22](), [tutorials/Perturbation/GenePerturbation.ipynb:107-112]()

## Core Components

The gene perturbation functionality in CellFM consists of several key components that work together to enable accurate prediction of gene expression changes after perturbation.

```mermaid
graph TD
    subgraph "Gene Perturbation Components"
        PertData["PertData\n(from gears)"]
        GEARS["GEARS\n(from gears)"]
        PerturbMetric["perturb_metric\n(metrics.py:93-160)"]
        
        PertData --> |"data loading"| GEARS
        GEARS --> |"pred, target, pert_id"| PerturbMetric
        PerturbMetric --> |"eval() method"| Results["MSE, PCC1-3, R2, de_* metrics"]
    end
    
    subgraph "Data Pipeline"
        DataDir["data_dir"] --> PertDataLoad["PertData.load()"]
        PertDataLoad --> PrepSplit["prepare_split(split, seed, train_gene_set_size)"]
        PrepSplit --> GetLoader["get_dataloader(batch_size, test_batch_size)"]
        GetLoader --> GEARSModel["GEARS(pert_data, device)"]
    end
    
    subgraph "Metric Calculation"
        UpdateMethod["perturb_metric.update(source, pred, target, pert_id)"] --> Storage["self.x, self.y, self.z dicts"]
        Storage --> EvalMethod["perturb_metric.eval()"]
        EvalMethod --> CtrlMean["self.ctrl.mean(0)"]
        EvalMethod --> DEIdx["self.de_idx[pert]"]
        EvalMethod --> FinalResult["return res[self.key]"]
    end
```

Sources: [metrics.py:93-160](), [tutorials/Perturbation/GenePerturbation.ipynb:107-112]()

### PertData Class

The `PertData` class from the GEARS framework handles data loading and preprocessing for perturbation analysis. Key methods include:

- `PertData(data_dir)` - Initialize with data directory
- `load(data_path)` - Load perturbation dataset from specified path
- `prepare_split(split, seed, train_gene_set_size)` - Create train/test splits
- `get_dataloader(batch_size, test_batch_size)` - Generate data loaders for training

The class processes datasets like 'norman-1000' and supports different split strategies including 'simulation' splits.

Sources: [tutorials/Perturbation/GenePerturbation.ipynb:108-111]()

### GEARS Model Integration

CellFM integrates with the GEARS (Gene Expression with Attention and Representation at Scale) framework for perturbation prediction. The `GEARS` class:

- Initializes with `GEARS(pert_data, device=device)`
- Leverages CellFM embeddings for cell representation
- Predicts expression changes for single and combinatorial perturbations
- Supports perturbation combinations like "CEBPB+CEBPA" or single perturbations like "CEBPB+ctrl"

The model training uses parameters like `epochs=15`, `batch_size=10`, `accumulation_steps=5`, and evaluates on various perturbation types.

Sources: [tutorials/Perturbation/GenePerturbation.ipynb:112](), [tutorials/Perturbation/GenePerturbation.ipynb:42-47]()

### perturb_metric Class

The `perturb_metric` class in [metrics.py:93-160]() extends `ms.train.Metric` and implements specialized evaluation metrics for gene perturbation models. The class is initialized with:

```python
perturb_metric(ctrl, de_idx, pert_map, key=None)
```

Key components:
- `self.ctrl` - Control cell mean expression (computed as `ctrl.mean(0)`)
- `self.de_idx` - Dictionary mapping perturbations to differentially expressed gene indices
- `self.pert_map` - Mapping between perturbation IDs and perturbation names
- `self.key` - Metric to return (defaults to 'de_PCC2')

```mermaid
flowchart TD
    subgraph "perturb_metric Implementation"
        InitMethod["__init__(ctrl, de_idx, pert_map, key)"]
        InitMethod --> CtrlCalc["self.ctrl = ctrl.mean(0)"]
        InitMethod --> Storage["self.x={}, self.y={}, self.z={}"]
        
        UpdateCall["update(source, pred, target, pert_id)"] --> PertLookup["pert = self.pert_map[(u,v)]"]
        PertLookup --> StoreArrays["self.x[pert] += [pred[i]]<br/>self.y[pert] += [target[i]]<br/>self.z[pert] += [source[i]]"]
        
        EvalCall["eval()"] --> IterPerts["for i in self.x:"]
        IterPerts --> StackMean["pred = np.stack(self.x[i],0).mean(0)"]
        StackMean --> CalcDE["de_idx = self.de_idx[i]<br/>de_pred = pred[de_idx]"]
        CalcDE --> CalcMetrics["MSE, PCC1-3, R2<br/>de_MSE, de_PCC1-3, de_R2"]
        CalcMetrics --> ReturnKey["return res[self.key]"]
    end
```

The class calculates comprehensive metrics including MSE, three types of Pearson correlation coefficients (PCC1-3), R2 scores, and differential expression-specific versions of all metrics.

Sources: [metrics.py:93-160]()

## Using CellFM for Gene Perturbation

### Setup and Configuration

To use CellFM for gene perturbation analysis, you need to set up the environment and configuration parameters. The configuration is defined in the notebook:

| Parameter | Value | Description |
|-----------|-------|-------------|
| `data_dir` | `'../../dataset/'` | Directory containing perturbation datasets |
| `data_name` | `'norman-1000'` | Specific dataset name (Norman et al. dataset) |
| `split` | `'simulation'` | Split strategy for train/test |
| `epochs` | `15` | Number of training epochs |
| `batch_size` | `10` | Training batch size |
| `accumulation_steps` | `5` | Gradient accumulation steps |
| `test_batch_size` | `32` | Test batch size |
| `hidden_size` | `512` | Hidden layer size |
| `train_gene_set_size` | `0.75` | Fraction of genes for training |
| `device` | `'cuda:2'` | GPU device for training |
| `seed` | `3` | Random seed for reproducibility |

These parameters control the data loading, model architecture, and training process for gene perturbation prediction.

Sources: [tutorials/Perturbation/GenePerturbation.ipynb:36-51]()

### Data Loading and Preparation

CellFM uses the PertData class to load and prepare perturbation datasets:

```python
pert_data = PertData(data_dir)
pert_data.load(data_path = pjoin(data_dir, data_name))
pert_data.prepare_split(split=split, seed=seed, train_gene_set_size=train_gene_set_size)
pert_data.get_dataloader(batch_size=batch_size, test_batch_size=test_batch_size)
gears_model = GEARS(pert_data, device=device)
```

Sources: [tutorials/Perturbation/GenePerturbation.ipynb:108-112]()

### Training and Evaluation

Training a gene perturbation model with CellFM follows these steps:

1. Initialize the GEARS model with perturbation data
2. Train the model for the specified number of epochs
3. Evaluate performance using perturbation-specific metrics from `perturb_metric`

The training process tracks performance across different perturbation types. Example perturbations from the validation results include:

**Single Gene Perturbations:**
- "AHR+ctrl", "ARID1A+ctrl", "CDKN1A+ctrl"

**Combinatorial Perturbations:** 
- "CEBPB+CEBPA", "DUSP9+IGDCC3", "FOSB+CEBPB"

The evaluation reports multiple metrics per perturbation:
- PCC: Overall correlation
- MSE: Mean squared error
- PCC_DE: Correlation for differentially expressed genes
- MSE_DE: MSE for differentially expressed genes

Training output shows validation results like:
```
Validation PCC: 0.4334 MSE: 0.0201 PCC_DE: 0.6446 MSE_DE: 0.2061
```

The model tracks the best performing epoch based on `mse_de` (MSE for differentially expressed genes), which is often the most biologically relevant metric.

Sources: [tutorials/Perturbation/GenePerturbation.ipynb:144-775]()

## Perturbation Metrics Implementation

The `perturb_metric` class in [metrics.py:93-160]() extends `ms.train.Metric` and implements comprehensive evaluation metrics for gene perturbation models.

### Metric Calculation Details

| Metric | Description | Implementation (from metrics.py) |
|--------|-------------|-----------------------------------|
| MSE | Mean squared error between predicted and target | `L2=(pred-target)**2; mse.append(L2.mean())` [metrics.py:140]() |
| PCC1 | Direct correlation between predicted and target | `pcc1.append(sp.stats.pearsonr(pred,target)[0])` [metrics.py:142]() |
| PCC2 | Correlation of changes from source cell | `pcc2.append(sp.stats.pearsonr(pred-source,target-source)[0])` [metrics.py:143]() |
| PCC3 | Correlation of changes from control state | `pcc3.append(sp.stats.pearsonr(pred-self.ctrl,target-self.ctrl)[0])` [metrics.py:144]() |
| R2 | Coefficient of determination | `r2.append(1-L2.sum()/((target-target.mean())**2).sum())` [metrics.py:148]() |
| de_MSE | MSE for differentially expressed genes only | `de_mse.append(L2[de_idx].mean())` [metrics.py:141]() |
| de_PCC1/2/3 | PCC metrics computed on DE genes subset | `de_pcc1.append(sp.stats.pearsonr(de_pred,de_target)[0])` [metrics.py:145-147]() |
| de_R2 | R2 score for differentially expressed genes | `de_r2.append(1-L2[de_idx].sum()/((de_target-de_target.mean())**2).sum())` [metrics.py:149]() |

### Data Storage Structure

The class maintains three dictionaries [metrics.py:102-104]():
- `self.x[pert]` - Predicted expression arrays for each perturbation
- `self.y[pert]` - Target expression arrays for each perturbation  
- `self.z[pert]` - Source expression arrays for each perturbation

### Key Methods

- `clear()` [metrics.py:101]() - Reset storage dictionaries
- `update(source, pred, target, pert_id)` [metrics.py:105]() - Store prediction data for evaluation
- `eval()` [metrics.py:116]() - Calculate and return the specified metric (defaults to 'de_PCC2')

The evaluation process skips 'ctrl' perturbations [metrics.py:129-130]() and focuses on actual gene perturbations, making it suitable for biological interpretation.

Sources: [metrics.py:93-160]()

## Workflow Example

A complete gene perturbation workflow with CellFM follows these steps:

```mermaid
sequenceDiagram
    participant User
    participant PertData
    participant GEARS
    participant CellFM
    participant Metrics
    
    User->>PertData: Initialize with data directory
    User->>PertData: Load perturbation dataset
    User->>PertData: Prepare train/test split
    User->>PertData: Create data loaders
    User->>GEARS: Initialize with PertData
    
    loop Training Epochs
        GEARS->>CellFM: Generate cell embeddings
        GEARS->>GEARS: Train on batch
        GEARS->>Metrics: Evaluate perturbation predictions
        Metrics->>User: Report MSE, PCC, R2 scores
    end
    
    User->>GEARS: Apply to new perturbations
    GEARS->>User: Return predicted expression profiles
```

Sources: [tutorials/Perturbation/GenePerturbation.ipynb:108-775]()

## Best Practices and Recommendations

For optimal gene perturbation analysis with CellFM:

1. **Dataset Selection**: Use datasets with well-characterized perturbations and control samples
2. **Preprocessing**: Ensure proper normalization of gene expression data
3. **Evaluation**: Focus on DE-specific metrics (de_PCC, de_MSE) for biological relevance
4. **Training Parameters**:
   - Adjust batch size and epochs based on dataset size
   - Use accumulation steps for larger models
   - Monitor validation metrics to prevent overfitting

5. **Perturbation Types**: The model works with:
   - Single gene perturbations
   - Combinatorial perturbations
   - Various perturbation mechanisms (knockout, overexpression)

Sources: [tutorials/Perturbation/GenePerturbation.ipynb:36-51](), [tutorials/Perturbation/GenePerturbation.ipynb:134-775]()

## Conclusion

CellFM provides a robust framework for gene perturbation analysis, allowing researchers to predict cellular responses to genetic alterations. By leveraging the foundation model's representation capabilities and specialized perturbation metrics, CellFM delivers accurate predictions that can guide experimental design and enhance our understanding of gene function and regulatory networks.

For specific implementation details, refer to the [Gene Perturbation notebook](tutorials/Perturbation/GenePerturbation.ipynb) in the tutorials directory.

Sources: [readme.md:89-91](), [tutorials/Perturbation/GenePerturbation.ipynb]()

---