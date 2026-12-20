# Gene Regulatory Network Inference

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [figures/volcano_plot_volcano.html](figures/volcano_plot_volcano.html)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/colabfold_with_precomputed_humanmsa.ipynb](notebooks/scPRINT-2-repro-notebooks/colabfold_with_precomputed_humanmsa.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)

</details>



This page documents the Gene Regulatory Network (GRN) inference capabilities in scPRINT-2, which leverage transformer attention patterns to predict regulatory relationships between genes. For information about other task-specific applications, see [Task System](#5). For embedding generation, see [Cell Embedding and Classification](#5.2).

## Purpose and Scope

The GRN inference system extracts regulatory network information from the scPRINT-2 transformer model by analyzing attention weights between gene tokens. This approach treats attention patterns as proxies for gene-gene regulatory relationships, which are then filtered and validated against experimental ground truth networks including ChIP-seq data, perturbation experiments, and protein-protein interaction databases.

**Key capabilities:**
- Extract attention matrices from specified transformer layers
- Apply preprocessing methods (softmax, sinkhorn normalization)
- Aggregate attention across multiple heads
- Filter predicted edges using thresholds, top-k selection, TMFG, or known networks
- Benchmark predictions against multiple ground truth sources
- Support for transcription factor → target gene directionality

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1-58]()

---

## System Architecture

```mermaid
graph TB
    subgraph "Input Data"
        AnnData["AnnData Object<br/>Expression Matrix"]
        Model["scPRINT2 Model<br/>Pretrained Transformer"]
    end
    
    subgraph "GNInfer Task"
        TaskInit["GNInfer()<br/>scprint2.tasks.GNInfer"]
        LayerSpec["layer=[0,1]<br/>Attention Layer Selection"]
        Inference["__call__()<br/>Forward Pass + Attention Extraction"]
    end
    
    subgraph "Attention Processing"
        Extract["extract_attention()<br/>Raw Attention Weights"]
        Preprocess["preprocess='softmax'<br/>or 'sinkhorn'"]
        HeadAgg["head_agg='mean_full'<br/>Aggregate Across Heads"]
    end
    
    subgraph "Network Filtration"
        Threshold["thresh=<br/>Edge Weight Threshold"]
        TopK["top-k=<br/>Top K Edges Per Gene"]
        TMFG["tmfg=<br/>Triangulated Maximally<br/>Filtered Graph"]
        KnownMask["known_grn_mask=<br/>Prior Network Filtering"]
    end
    
    subgraph "Output and Validation"
        GRNMatrix[".varp['GRN']<br/>Gene x Gene Matrix<br/>TF → Target"]
        BenGRN["BenGRN Benchmarking<br/>vs ChIP-seq, Perturbation"]
        Metrics["AUROC, AUPRC<br/>Precision, Recall"]
    end
    
    AnnData --> TaskInit
    Model --> TaskInit
    TaskInit --> LayerSpec
    LayerSpec --> Inference
    Inference --> Extract
    Extract --> Preprocess
    Preprocess --> HeadAgg
    HeadAgg --> Threshold
    HeadAgg --> TopK
    HeadAgg --> TMFG
    HeadAgg --> KnownMask
    Threshold --> GRNMatrix
    TopK --> GRNMatrix
    TMFG --> GRNMatrix
    KnownMask --> GRNMatrix
    GRNMatrix --> BenGRN
    BenGRN --> Metrics
```

**Diagram: GRN Inference Pipeline Architecture**

This diagram shows the complete flow from input data through attention extraction, processing, filtration, and validation. The `GNInfer` task orchestrates all steps and stores the final network in the AnnData `.varp` layer.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:18-56]()

---

## The GNInfer Task

The `GNInfer` task is the primary interface for extracting gene regulatory networks from scPRINT-2 models. It operates by capturing attention weights between gene tokens during a forward pass and processing them into directed regulatory edges.

### Task Initialization

```mermaid
graph LR
    Input["Input Parameters"]
    
    Input --> Layer["layer: list[int]<br/>Transformer layers<br/>to extract from"]
    Input --> Preprocess["preprocess: str<br/>'softmax', 'sinkhorn',<br/>or None"]
    Input --> HeadAgg["head_agg: str<br/>'mean', 'max',<br/>'mean_full'"]
    Input --> Filter["Filtration params:<br/>thresh, top_k,<br/>tmfg, known_grn"]
    
    Layer --> GNInfer["GNInfer Task Instance"]
    Preprocess --> GNInfer
    HeadAgg --> GNInfer
    Filter --> GNInfer
```

**Diagram: GNInfer Task Parameters**

The task accepts multiple configuration parameters that control how attention is extracted and processed into networks.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:32-34]()

---

## Attention Extraction and Processing

### Layer Selection

The `layer` parameter specifies which transformer layers to extract attention from. Typically `layer=[0,1]` is used to capture early-layer attention patterns that may represent more direct regulatory relationships.

```mermaid
graph TB
    subgraph "Transformer Stack"
        L0["Layer 0<br/>Direct Relationships"]
        L1["Layer 1<br/>Indirect Relationships"]
        Ln["Layer n<br/>High-Level Features"]
    end
    
    subgraph "Attention Heads"
        H1["Head 1"]
        H2["Head 2"]
        Hm["Head m"]
    end
    
    subgraph "Extraction"
        AttentionMatrix["Attention Matrix<br/>[genes x genes x heads]"]
    end
    
    L0 --> H1
    L0 --> H2
    L0 --> Hm
    L1 --> H1
    L1 --> H2
    L1 --> Hm
    
    H1 --> AttentionMatrix
    H2 --> AttentionMatrix
    Hm --> AttentionMatrix
```

**Diagram: Attention Extraction from Multiple Layers and Heads**

Each transformer layer contains multiple attention heads. The extraction process captures all head-wise attention weights for the specified layers.

### Preprocessing Methods

| Method | Description | Use Case |
|--------|-------------|----------|
| `softmax` | Row-wise softmax normalization | Standard attention normalization |
| `sinkhorn` | Sinkhorn-Knopp algorithm | Doubly stochastic matrix for balanced attention |
| `None` | Raw attention weights | Direct attention values without normalization |

**Table: Attention Preprocessing Options**

The preprocessing step normalizes attention weights to make them more interpretable as edge strengths. Sinkhorn normalization ensures both row and column sums equal 1, which can help balance source and target gene contributions.

### Head Aggregation Strategies

| Strategy | Description | Output |
|----------|-------------|--------|
| `mean` | Average across heads within each layer | One matrix per layer |
| `max` | Maximum value across heads | One matrix per layer |
| `mean_full` | Average across all heads and layers | Single consolidated matrix |

**Table: Head Aggregation Methods**

The `mean_full` strategy is commonly used to create a single gene regulatory network by averaging across all attention heads and specified layers.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1-58]()

---

## Network Filtration Methods

After extracting and processing attention weights, filtration methods reduce the dense attention matrix to a sparse, interpretable gene regulatory network.

### Filtration Options

```mermaid
graph TB
    DenseAttention["Dense Attention Matrix<br/>[genes x genes]<br/>All possible edges"]
    
    DenseAttention --> Thresh["Threshold Filtration<br/>Keep edges > threshold"]
    DenseAttention --> TopK["Top-K Filtration<br/>Top k edges per gene"]
    DenseAttention --> TMFG["TMFG Filtration<br/>Triangulated Maximally<br/>Filtered Graph"]
    DenseAttention --> Known["Known GRN Masking<br/>Filter by prior network"]
    
    Thresh --> SparseGRN["Sparse GRN<br/>.varp['GRN']"]
    TopK --> SparseGRN
    TMFG --> SparseGRN
    Known --> SparseGRN
```

**Diagram: Network Filtration Pipeline**

Multiple filtration strategies can reduce the dense attention matrix to biologically meaningful sparse networks.

### Threshold Filtration

Sets a minimum edge weight threshold. Only edges with attention weights above this value are retained:

- **Parameter:** `thresh` (float)
- **Effect:** Removes weak regulatory relationships
- **Trade-off:** Higher threshold → sparser network, lower recall

### Top-K Filtration

Retains only the top k strongest edges for each gene:

- **Parameter:** `top_k` (int)
- **Effect:** Each gene has at most k regulators
- **Trade-off:** Ensures even sparsity across genes

### TMFG Filtration

Triangulated Maximally Filtered Graph creates a planar graph that preserves the strongest correlations while maintaining topological structure:

- **Parameter:** `tmfg` (bool)
- **Method:** Information theory-based edge selection
- **Advantage:** Preserves hierarchical network structure

### Known GRN Masking

Filters predicted edges to only include those present in a known regulatory network:

- **Parameter:** `known_grn_mask` (matrix or network)
- **Effect:** Validates predictions against prior knowledge
- **Use case:** Focusing on established TF-target relationships

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1-58]()

---

## Ground Truth Networks and Benchmarking

### Available Ground Truth Sources

The notebook demonstrates validation against multiple ground truth network sources:

```mermaid
graph TB
    subgraph "ChIP-seq Derived"
        Omnipath["OmniPath<br/>273,556 edges<br/>Curated TF-target"]
        Collectri["CollecTRI<br/>41,595 edges<br/>TF regulatory interactions"]
    end
    
    subgraph "Perturbation Derived"
        GWPS["GWPS<br/>1,115,036 edges<br/>Genetic perturbation"]
    end
    
    subgraph "Protein Interactions"
        HumanInter["Human Interactome<br/>RF2-PPI<br/>765,411 edges<br/>Protein interactions > 0.4"]
        CellMap["CellMap U2OS<br/>36,842 edges<br/>AP-MS network"]
    end
    
    Omnipath --> Benchmark["BenGRN<br/>Benchmarking Framework"]
    Collectri --> Benchmark
    GWPS --> Benchmark
    HumanInter --> Comparison["Network Comparison"]
    CellMap --> Comparison
```

**Diagram: Ground Truth Network Sources**

Multiple experimental network sources provide validation targets with different levels of evidence and edge counts.

### Loading Ground Truth Networks

The notebook shows how to access different ground truth sources:

```python
# ChIP-seq derived networks
omni = get_GT_db("omnipath")      # 273,556 edges
collectri = get_GT_db("collectri")  # 41,595 edges

# Perturbation data
gwps = get_perturb_gt()  # 1,115,036 edges

# Human protein interactome (optional)
# Downloaded from RF2-PPI database
# Filtered at interaction probability > 0.4
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1029-1052]()

### Ground Truth Statistics

| Network | Edges | Type | Source |
|---------|-------|------|--------|
| GWPS | 1,115,036 | Perturbation | Genetic screens |
| OmniPath | 273,556 | ChIP-seq | Curated databases |
| RF2-PPI (>0.4) | 765,411 | Protein structure | AlphaFold predictions |
| CollecTRI | 41,595 | ChIP-seq | TF regulation |
| CellMap U2OS | 36,842 | AP-MS | Protein complex |

**Table: Ground Truth Network Statistics**

The networks vary significantly in size and evidence type, providing complementary validation perspectives.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1103-1108]()

### BenGRN Benchmarking Framework

The `BenGRN` package provides standardized benchmarking of predicted networks against ground truth:

```mermaid
graph LR
    PredictedGRN["Predicted GRN<br/>.varp['GRN']"]
    GroundTruth["Ground Truth<br/>ChIP-seq/Perturbation"]
    
    PredictedGRN --> BenGRN["BenGRN.evaluate()"]
    GroundTruth --> BenGRN
    
    BenGRN --> AUROC["AUROC<br/>Area Under ROC"]
    BenGRN --> AUPRC["AUPRC<br/>Area Under Precision-Recall"]
    BenGRN --> Precision["Precision<br/>at Top-K"]
    BenGRN --> Recall["Recall<br/>at Top-K"]
```

**Diagram: BenGRN Evaluation Pipeline**

BenGRN computes multiple metrics to assess prediction quality against experimental ground truth.

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:21-36]()

---

## Usage Examples

### Basic GRN Inference

```python
from scprint2 import scPRINT2
from scprint2.tasks import GNInfer
from scdataloader import Preprocessor
import scanpy as sc

# Load and preprocess data
adata = sc.read("data.h5ad")
preprocessor = Preprocessor()
adata = preprocessor(adata)

# Load pretrained model
model = scPRINT2.load_from_checkpoint("model.ckpt")

# Initialize GRN inference task
gninfer = GNInfer(
    model=model,
    layer=[0, 1],              # Extract from first two layers
    preprocess="softmax",       # Softmax normalization
    head_agg="mean_full",       # Average all heads/layers
    thresh=0.01                 # Threshold weak edges
)

# Perform inference
adata_with_grn = gninfer(adata)

# Access predicted network
grn_matrix = adata_with_grn.varp["GRN"]
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:18-34]()

### Advanced Filtration Options

```python
# Top-K filtration: Keep top 50 regulators per gene
gninfer_topk = GNInfer(
    model=model,
    layer=[0, 1],
    preprocess="sinkhorn",      # Sinkhorn normalization
    head_agg="mean_full",
    top_k=50
)

# TMFG filtration: Information-theoretic filtering
gninfer_tmfg = GNInfer(
    model=model,
    layer=[0, 1],
    preprocess="softmax",
    head_agg="mean_full",
    tmfg=True
)

# Known GRN masking: Validate against prior network
gninfer_masked = GNInfer(
    model=model,
    layer=[0, 1],
    preprocess="softmax",
    head_agg="mean_full",
    known_grn_mask=known_network_matrix
)
```

### Benchmarking Against Ground Truth

```python
from bengrn import BenGRN, get_GT_db

# Load ground truth network
gt_network = get_GT_db("collectri")

# Initialize benchmarker
benchmarker = BenGRN()

# Evaluate predicted network
metrics = benchmarker.evaluate(
    predicted_grn=adata_with_grn.varp["GRN"],
    ground_truth=gt_network,
    metrics=["auroc", "auprc", "precision_top_k"]
)

print(f"AUROC: {metrics['auroc']:.3f}")
print(f"AUPRC: {metrics['auprc']:.3f}")
print(f"Precision@100: {metrics['precision_top_k']:.3f}")
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:21-42]()

---

## Output Format

### Network Storage

The predicted gene regulatory network is stored in the AnnData object's `.varp` layer:

```python
# Access the GRN matrix
grn = adata.varp["GRN"]  # Shape: [n_genes, n_genes]

# Matrix format: TF (rows) → Target (columns)
# grn[i, j] = regulatory strength from gene i to gene j
```

### Matrix Properties

| Property | Description | Values |
|----------|-------------|--------|
| Shape | `[n_genes, n_genes]` | Square matrix |
| Direction | `TF → Target` | Row = regulator, Column = target |
| Sparsity | Depends on filtration | Typically 0.1-5% non-zero |
| Values | Edge weights | Normalized attention scores |
| Symmetry | Generally asymmetric | Directed edges |

**Table: GRN Matrix Properties**

### Edge Interpretation

- **Value range:** 0 to 1 (after normalization)
- **High values:** Strong predicted regulatory relationship
- **Directionality:** `grn[TF_idx, target_idx]` represents TF regulating target
- **Biological meaning:** Attention-derived co-expression patterns that may indicate regulatory relationships

### Extracting Edge List

```python
import pandas as pd
import numpy as np

# Convert sparse matrix to edge list
grn_sparse = adata.varp["GRN"]
rows, cols = grn_sparse.nonzero()
weights = grn_sparse[rows, cols].A1  # Convert to 1D array

# Create edge list dataframe
edge_list = pd.DataFrame({
    'TF': adata.var_names[rows],
    'Target': adata.var_names[cols],
    'Weight': weights
})

# Sort by weight
edge_list = edge_list.sort_values('Weight', ascending=False)

# Top 10 predicted edges
print(edge_list.head(10))
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1-58]()

---

## Implementation Notes

### Computational Considerations

- **Memory:** Attention matrices scale as O(n_genes²), requiring substantial memory for large gene sets
- **Speed:** Attention extraction is performed during a single forward pass
- **GPU usage:** Model inference occurs on GPU; attention processing on CPU
- **Sparsity:** Filtration methods significantly reduce memory requirements for final output

### Biological Interpretation

The attention-based GRN inference makes several assumptions:

1. **Attention as regulation:** High attention weights between genes indicate potential regulatory relationships
2. **Layer choice matters:** Early layers may capture direct relationships; later layers capture indirect ones
3. **Context-dependent:** Predicted networks reflect the training data distribution
4. **Validation required:** Attention patterns should be validated against experimental ground truth

### Limitations

- **Correlation vs causation:** Attention indicates co-expression, not necessarily direct regulation
- **Missing TF-target specificity:** Not all high-attention pairs are true regulatory relationships
- **Training data bias:** Networks reflect patterns learned from training data
- **Directionality:** While mathematically directed, biological directionality requires additional validation

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1-58]()

---

## Related Tasks

- For cell-level embeddings and classification, see [Cell Embedding and Classification](#5.2)
- For expression denoising, see [Denoising](#5.1)
- For cross-species analysis using embeddings, see [Cross-Species Analysis](#5.7)
- For the core transformer architecture, see [Transformer Architecture](#3.1)

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1-58]()

---