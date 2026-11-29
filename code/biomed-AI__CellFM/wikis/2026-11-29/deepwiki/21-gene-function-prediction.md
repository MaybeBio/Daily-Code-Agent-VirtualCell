# Gene Function Prediction

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [tutorials/CellAnnotation/CellAnnotation_finetune.ipynb](tutorials/CellAnnotation/CellAnnotation_finetune.ipynb)
- [tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb](tutorials/CellAnnotation/CellAnnotation_zeroshot.ipynb)
- [tutorials/IdentifyingCelltypelncRNAs.ipynb](tutorials/IdentifyingCelltypelncRNAs.ipynb)
- [tutorials/MulticlassGeneFunction.ipynb](tutorials/MulticlassGeneFunction.ipynb)
- [tutorials/process.ipynb](tutorials/process.ipynb)

</details>



This document describes how to use CellFM for gene function prediction tasks. Gene function prediction involves determining the functional roles of genes based on their expression patterns across diverse cellular contexts. CellFM leverages its foundation model pre-trained on large-scale scRNA-seq data to perform these predictions with high accuracy.

CellFM supports two approaches for gene function prediction:
1. Binary Classification: Predicting whether a gene belongs to a specific functional category
2. Multi-class Classification: Classifying genes into multiple functional categories simultaneously

For information about other applications such as cell type annotation, see [Cell Type Annotation](#6.1), or for batch effect correction, see [Batch Effect Correction](#6.3).

## Overview of Gene Function Prediction

```mermaid
flowchart TD
    subgraph "Data Preparation"
        Raw["Raw Gene Function Data<br>(h5ad files)"] --> Process["Data Preprocessing<br>(map_gene, train_split)"]
        Process --> Prepared["Prepared Datasets<br>(Cross-validation folds)"]
    end
    
    subgraph "Model Training/Fine-tuning"
        Prepared --> Binary["Binary Classification"]
        Prepared --> Multi["Multi-class Classification"]
        
        PreModel["Pre-trained CellFM Model"] --> Binary
        PreModel --> Multi
        
        Binary --> BModel["Fine-tuned Binary Classifier"]
        Multi --> MModel["Fine-tuned Multi-class Classifier"]
    end
    
    subgraph "Inference & Evaluation"
        BModel --> BPred["Binary Predictions"]
        MModel --> MPred["Multi-class Predictions"]
        
        BPred --> Eval["Evaluation<br>(Binary Accuracy, F1 Score)"]
        MPred --> Eval
    end
```

Sources: [readme.md:80-83](), [tutorials/process.ipynb:353-366]()

## Approaches

### Binary Classification

Binary classification for gene function prediction determines whether a gene belongs to a specific functional category (1) or not (0). This approach is suitable when:
- You have a specific gene function category of interest
- You need to identify genes associated with a particular pathway or process
- You want to build function-specific predictive models

### Multi-class Classification

Multi-class classification predicts the functional categories of genes from multiple possible classes simultaneously. This approach is beneficial when:
- You need to predict genes' involvement in multiple pathways
- You want to perform functional annotation across many categories at once
- You aim to discover new functional associations for genes

## Technical Implementation

```mermaid
graph TD
    subgraph "Gene Function Prediction Pipeline"
        DataPrep["Data Preparation<br>(process.ipynb)"] -->|"Processes datasets"| SCrna["SCrna Class<br>(data_process.py)"]
        SCrna -->|"Creates datasets"| DataObj["MindSpore Dataset"]
        
        DataObj --> Model["CellFM Model"]
        Model -->|"Binary Classification"| BCModel["CellFM with Binary Head"]
        Model -->|"Multi-class Classification"| MCModel["CellFM with Multi-class Head"]
        
        BCModel --> Train["train.py<br>(with binary loss)"]
        MCModel --> Train
        
        Train -->|"Evaluates"| Metrics["BinaryACC, F1Score<br>(metrics.py)"]
        Train -->|"Saves"| Checkpoint["Model Checkpoint"]
    end
```

Sources: [readme.md:80-83]()

## Data Preparation

The data preparation process for gene function prediction involves several key steps:

```mermaid
flowchart LR
    subgraph "Gene Function Data Preparation"
        Raw["Raw Datasets<br>(T1.h5ad, T2.h5ad, T3.h5ad)"] --> Filter["Filter Cells & Genes"]
        Filter --> MapGene["Map Gene Names<br>(map_gene function)"]
        MapGene --> Split["Create CV Splits<br>(5-fold cross-validation)"]
        Split --> Store["Store Processed Data"]
    end
```

Sources: [tutorials/process.ipynb:353-397]()

### Data Processing Steps

1. **Loading data**: Gene function datasets are loaded from h5ad files containing gene expression data and function labels

   ```python
   adatas = [sc.read_h5ad(f'../datasets/genefunction//T{i}.h5ad') for i in range(1,4)]
   for a in adatas:
       a.X = csr(a.X)
   ```

2. **Gene mapping**: Standardizing gene identifiers using the `map_gene` function to ensure consistency across datasets

   ```python
   diff = map_gene(adata, geneset, map_dict, key=None)
   adata.var_names = adata.var['new_name']
   ```

3. **Creating cross-validation folds**: Data is split into 5 folds for robust model evaluation

   ```python
   folds = 5
   for i in range(3):
       np.random.seed(0)
       adata.var[f'train_t{i+1}'] = -1
       for j in [0,1]:
           idx = adata.var[f't{i+1}'] == j
           # Split into folds
           # Code to create the cross-validation splits
   ```

Sources: [tutorials/process.ipynb:353-397]()

## Training Workflow

```mermaid
flowchart TD
    subgraph "Gene Function Prediction Workflow"
        Load["Load Preprocessed Data<br>(h5ad format)"] --> Config["Configure CellFM Model<br>(config.py)"]
        Config --> LoRA["Apply LoRA for Efficient Fine-tuning<br>(optional)"]
        LoRA --> Tune["Fine-tune CellFM<br>(train.py)"]
        Tune --> Eval["Evaluate Model<br>(metrics.py)"]
        Eval --> Predict["Apply Model for Predictions<br>(inference)"]
    end
```

Sources: [readme.md:42-63]()

### Step-by-Step Process

1. **Data Loading**: Load preprocessed gene function datasets in h5ad format
   
2. **Model Configuration**: Configure CellFM for gene function prediction using parameters in `config.py`

3. **Fine-tuning**: Fine-tune the CellFM model on gene function data
   ```shell
   # Example command for fine-tuning
   python train.py --data genefunction --batch 4 --epoch 5 --load_pretrain --lora 8
   ```
   
   Key parameters:
   - `--data`: Dataset name
   - `--batch`: Batch size
   - `--epoch`: Number of training epochs
   - `--load_pretrain`: Load pretrained CellFM weights
   - `--lora`: Use Low-Rank Adaptation with specified rank (efficient fine-tuning)

4. **Evaluation**: Evaluate using metrics from `metrics.py`
   - Binary Accuracy (BinaryACC)
   - F1 Score (F1)

5. **Prediction**: Apply the fine-tuned model to predict functions for new genes

Sources: [readme.md:42-63]()

## Usage Examples

### Binary Classification

To use CellFM for binary gene function prediction:

1. **Prepare your data**:
   ```python
   # Load and preprocess data as shown in process.ipynb
   adata = sc.read_h5ad('your_gene_function_data.h5ad')
   diff = map_gene(adata, geneset, map_dict)
   ```

2. **Fine-tune the model**:
   ```shell
   # Using train.py
   python train.py --data your_gene_function_data --batch 4 --epoch 5 --load_pretrain --lora 8
   ```

3. **Make predictions**:
   The detailed implementation is available in the BinaryclassGeneFunction.ipynb tutorial.

### Multi-class Classification

To use CellFM for multi-class gene function prediction:

1. **Prepare your data**: Similar to binary classification but with multi-class labels

2. **Fine-tune the model**:
   ```shell
   # Using train.py with multi-class configuration
   python train.py --data your_multiclass_gene_data --batch 4 --epoch 5 --load_pretrain --lora 8
   ```

3. **Make predictions**:
   The detailed implementation is available in the MulticlassGeneFunction.ipynb tutorial.

For detailed examples, refer to the tutorial notebooks:
- BinaryclassGeneFunction.ipynb
- MulticlassGeneFunction.ipynb

Sources: [readme.md:80-83]()

## Evaluation Metrics

CellFM uses the following metrics for evaluating gene function prediction:

| Metric | Description | Usage |
|--------|-------------|-------|
| Binary Accuracy | Measures proportion of correct binary predictions | Used for binary classification |
| F1 Score | Harmonic mean of precision and recall | Useful for imbalanced datasets |
| Multi-class Accuracy | Accuracy across multiple function classes | Used for multi-class classification |
| Confusion Matrix | Visualizes prediction errors across classes | Useful for analyzing model performance |

These metrics are implemented in the `metrics.py` module and are automatically calculated during model evaluation.

## Related Documentation

- [Cell Type Annotation](#6.1): Using CellFM for cell type annotation
- [Batch Effect Correction](#6.3): Using CellFM for batch effect correction
- [Gene Perturbation](#6.4): Using CellFM for gene perturbation analysis
- [Cell-type lncRNA Identification](#6.5): Using CellFM to identify cell-type-specific lncRNAs
- [Tutorials](#7): General tutorials for using CellFM

---