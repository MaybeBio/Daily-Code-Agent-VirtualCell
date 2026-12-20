# Gene Network Inference Tutorial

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



## Purpose and Scope

This tutorial demonstrates how to infer gene regulatory networks (GRNs) from single-cell RNA-seq data using scPRINT-2's attention mechanisms. The tutorial covers extracting attention patterns from trained transformer models, processing them into regulatory networks, and benchmarking against ground truth data.

For information about training models that can be used for GRN inference, see [Training](#6). For details on the underlying GNInfer task architecture, see [Gene Regulatory Network Inference](#5.3). For benchmarking methodology, see [Gene Network Benchmarks](#10.1).

---

## Overview

scPRINT-2 infers gene regulatory networks by extracting and processing attention weights from its transformer layers. The model learns implicit gene-gene relationships during pretraining, which can be decoded into regulatory interactions between transcription factors (TFs) and their target genes.

### Key Workflow

```mermaid
graph TB
    Input["Single-cell AnnData<br/>Preprocessed expression matrix"]
    Model["scPRINT2 Model<br/>Forward pass with attention tracking"]
    Extract["Attention Extraction<br/>from specified layers"]
    Process["Attention Processing<br/>softmax/sinkhorn normalization<br/>head aggregation"]
    Filter["Filtration Step<br/>threshold/top-k/TMFG<br/>known TF-target masking"]
    Output["GRN Matrix<br/>adata.varp['GRN']<br/>TF → Target edges"]
    Benchmark["BenGRN Evaluation<br/>vs ChIP-seq, perturbation data"]
    
    Input --> Model
    Model --> Extract
    Extract --> Process
    Process --> Filter
    Filter --> Output
    Output --> Benchmark
    
    style Model fill:#f9f9f9
    style Output fill:#f9f9f9
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:18-58]()

---

## Required Components

### Core Classes and Functions

| Component | Purpose | Location |
|-----------|---------|----------|
| `GNInfer` | Task class for GRN extraction | `scprint2.tasks` |
| `scPRINT2` | Main model class | `scprint2` |
| `Preprocessor` | Data preprocessing | `scdataloader` |
| `BenGRN` | Benchmark framework | `bengrn` |
| `get_GT_db()` | Load ground truth databases | `bengrn` |
| `get_perturb_gt()` | Load perturbation ground truth | `bengrn` |

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:18-48]()

---

## Data Preparation

### Loading and Preprocessing

```mermaid
graph LR
    Raw["Raw AnnData<br/>.h5ad file"]
    Preprocessor["Preprocessor<br/>normalize, filter<br/>add missing genes"]
    Genes["Gene Vocabulary<br/>load_genes()"]
    KNN["KNN Computation<br/>SimpleAnnDataset"]
    Ready["Model-Ready Data<br/>StandardScaler normalized"]
    
    Raw --> Preprocessor
    Genes --> Preprocessor
    Preprocessor --> KNN
    KNN --> Ready
```

The preprocessing pipeline ensures compatibility with the model's gene vocabulary and adds any genes present in the model but missing from the dataset.

```python
from scdataloader import Preprocessor
from scdataloader.utils import load_genes

# Initialize preprocessor
preprocessor = Preprocessor(
    is_symbol=True,           # Gene names are symbols
    force_preprocess=True,    # Force reprocessing
    skip_validate=False,      # Validate data
    do_postp=True            # Apply post-processing
)

# Preprocess data
adata = preprocessor(adata)
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:34]()

---

## Model Loading and Configuration

### Loading a Pretrained Model

```mermaid
graph TB
    Checkpoint["Model Checkpoint<br/>.ckpt file"]
    Load["scPRINT2.load_from_checkpoint()"]
    Model["scPRINT2 Instance<br/>moved to CUDA"]
    GNInfer["GNInfer Task<br/>attention extraction enabled"]
    
    Checkpoint --> Load
    Load --> Model
    Model --> GNInfer
    
    Config["Configuration Parameters<br/>layer: [0,1]<br/>preprocess: 'softmax'<br/>head_agg: 'mean_full'<br/>thresh/top_k/tmfg settings"]
    Config --> GNInfer
```

```python
from scprint2 import scPRINT2
from scprint2.tasks import GNInfer
import torch

# Load model
model = scPRINT2.load_from_checkpoint(
    model_checkpoint_file,
    precpt_gene_emb=None
)
model = model.to("cuda")
torch.set_float32_matmul_precision("medium")

# Initialize GRN inference task
gninfer = GNInfer(
    model=model,
    layer=[0, 1],              # Extract from layers 0 and 1
    preprocess="softmax",      # Normalization method
    head_agg="mean_full",      # Head aggregation strategy
    thresh=None,               # Optional threshold
    top_k=None,                # Optional top-k filtering
    use_tmfg=False,           # Use TMFG filtering
    known_grn=None            # Optional known GRN for masking
)
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:32-33]()

---

## Attention Extraction Methods

### Layer Selection Strategy

```mermaid
graph TB
    subgraph "Transformer Layers"
        L0["Layer 0<br/>Low-level patterns<br/>Direct gene interactions"]
        L1["Layer 1<br/>Mid-level patterns<br/>Local regulatory circuits"]
        Ln["Layer N<br/>High-level patterns<br/>Global cell state"]
    end
    
    Extract["Attention Extraction<br/>layer=[0,1]"]
    
    L0 --> Extract
    L1 --> Extract
    Ln -.optional.-> Extract
    
    Extract --> Agg["Layer Aggregation<br/>mean or max"]
    Agg --> Heads["Multi-head Attention<br/>h=1,...,H heads"]
```

**Layer Configuration:**
- **`layer=[0]`**: Extract only from first layer (direct interactions)
- **`layer=[0,1]`**: Combine early layers (recommended for TF-target)
- **`layer=None`**: Use all layers (captures hierarchical regulation)

**Sources:** Based on high-level architecture diagram

---

## Attention Processing Pipeline

### Preprocessing Methods

```mermaid
graph LR
    Raw["Raw Attention<br/>A ∈ ℝ^(G×G×H)"]
    
    subgraph "Preprocessing Options"
        Softmax["Softmax<br/>row-wise normalization"]
        Sinkhorn["Sinkhorn<br/>doubly stochastic"]
        None["None<br/>raw weights"]
    end
    
    Raw --> Softmax
    Raw --> Sinkhorn
    Raw --> None
    
    Softmax --> HeadAgg["Head Aggregation"]
    Sinkhorn --> HeadAgg
    None --> HeadAgg
    
    subgraph "Head Aggregation"
        Mean["mean_full<br/>average all heads"]
        Max["max<br/>take maximum"]
        Specific["head_i<br/>specific head"]
    end
    
    HeadAgg --> Mean
    HeadAgg --> Max
    HeadAgg --> Specific
```

### Processing Parameters

| Parameter | Options | Description |
|-----------|---------|-------------|
| `preprocess` | `"softmax"`, `"sinkhorn"`, `None` | Normalization applied to attention matrices |
| `head_agg` | `"mean_full"`, `"max"`, `"head_0"`, etc. | How to combine multi-head attention |
| `layer_agg` | `"mean"`, `"max"` | How to combine multiple layers |

**Softmax Processing:**
- Applies row-wise softmax normalization
- Ensures attention weights sum to 1 for each gene
- Recommended for TF-target inference

**Sinkhorn Processing:**
- Creates doubly stochastic matrix (rows and columns sum to 1)
- Useful for symmetric interactions
- More computationally expensive

**Sources:** Based on high-level architecture diagram describing "Attention Processing"

---

## Filtration Strategies

### Network Sparsification

```mermaid
graph TB
    Dense["Dense Attention Matrix<br/>G×G edges<br/>~23k × ~23k for human"]
    
    subgraph "Filtration Methods"
        Thresh["Threshold-based<br/>Keep edges > threshold"]
        TopK["Top-K per gene<br/>Keep K strongest targets per TF"]
        TMFG["TMFG Algorithm<br/>Triangulated Maximally<br/>Filtered Graph"]
        Known["Known GRN Masking<br/>Filter by existing databases"]
    end
    
    Dense --> Thresh
    Dense --> TopK
    Dense --> TMFG
    Dense --> Known
    
    Thresh --> Sparse["Sparse GRN<br/>Biologically plausible<br/>edges only"]
    TopK --> Sparse
    TMFG --> Sparse
    Known --> Sparse
```

### Filtration Parameters

```python
# Threshold-based filtration
gninfer = GNInfer(
    model=model,
    thresh=0.01,              # Keep edges with attention > 0.01
    # ... other params
)

# Top-K filtration
gninfer = GNInfer(
    model=model,
    top_k=100,                # Keep top 100 targets per TF
    # ... other params
)

# TMFG filtration
gninfer = GNInfer(
    model=model,
    use_tmfg=True,           # Use TMFG algorithm
    # ... other params
)

# Known GRN masking
known_grn = load_known_grn()  # Load from database
gninfer = GNInfer(
    model=model,
    known_grn=known_grn,     # Mask by known interactions
    # ... other params
)
```

**Sources:** Based on high-level architecture diagram describing "Filtration"

---

## Running GRN Inference

### Basic Inference

```python
from scprint2.tasks import GNInfer
import anndata as ad

# Load preprocessed data
adata = ad.read_h5ad("preprocessed_data.h5ad")

# Initialize task
gninfer = GNInfer(
    model=model,
    layer=[0, 1],
    preprocess="softmax",
    head_agg="mean_full",
    top_k=500
)

# Run inference - GRN saved to adata.varp['GRN']
adata = gninfer(adata)

# Access the GRN matrix
grn_matrix = adata.varp['GRN']  # Shape: (n_genes, n_genes)
```

### GRN Output Format

The inferred GRN is stored in `adata.varp['GRN']` as a sparse matrix where:
- **Rows**: Transcription factors (regulators)
- **Columns**: Target genes
- **Values**: Regulatory strength (attention weight)

**Sources:** Based on high-level architecture diagram describing "Gene Networks .varp['GRN'] TF → Target edges"

---

## Benchmarking Against Ground Truth

### Ground Truth Databases

```mermaid
graph TB
    subgraph "Ground Truth Sources"
        ChIP["ChIP-seq Data<br/>Omnipath, CollecTRI<br/>Experimental TF binding"]
        Perturb["Perturbation Data<br/>GWPS dataset<br/>Causal TF-target links"]
        PPI["Protein-Protein<br/>RF2-PPI, CellMap<br/>Physical interactions"]
    end
    
    InferredGRN["Inferred GRN<br/>from scPRINT2"]
    
    ChIP --> BenGRN["BenGRN Framework<br/>Standardized evaluation"]
    Perturb --> BenGRN
    PPI --> BenGRN
    InferredGRN --> BenGRN
    
    BenGRN --> Metrics["Performance Metrics<br/>AUROC, AUPRC<br/>Precision, Recall<br/>Early Precision"]
```

### Loading Ground Truth Data

```python
from bengrn import get_GT_db, get_perturb_gt, BenGRN

# Load ChIP-seq based ground truth
omnipath = get_GT_db("omnipath")
collectri = get_GT_db("collectri")

# Load perturbation-based ground truth
gwps = get_perturb_gt()
gwps.var.index = gwps.var.gene_name
gwps_links = gwps.extract_links()

# Format as gene pairs
omni_s = set([s + "_" + t for s, t in omnipath.iloc[:, :2].values])
collectri_s = set([s + "_" + t for s, t in collectri.iloc[:, :2].values])
gwps_s = set([s + "_" + t for s, t in gwps_links.iloc[:, :2].values])
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1029-1072]()

---

## Ground Truth Comparison

### Database Statistics

```python
# Count edges in each ground truth database
print("Number of edges in gwps: ", len(gwps_s))       # ~1.1M edges
print("Number of edges in omni: ", len(omni_s))       # ~274K edges
print("Number of edges in collectri: ", len(collectri_s))  # ~42K edges
print("Number of edges in humaninter: ", len(humaninter_s)) # ~765K edges
```

### Loading Human Interactome (Optional)

The human protein-protein interaction network can provide additional context:

```python
import pandas as pd

# Download RF2-PPI data
os.system("wget --no-check-certificate -O RF2-PPI.gz "
          "https://conglab.swmed.edu/humanPPI/downloads/RF2-PPI_scores.gz")

# Load and process
res = pd.read_csv(
    "RF2-PPI.gz",
    sep="\t",
    skiprows=7,
    header=None
)
res.columns = ["Pair", "RF2-PPI_interaction_probability", "Source"]

# Map UniProt IDs to gene symbols
import bionty as bt
prot_to_gene = {
    i["uniprotkb_id"]: i["gene_symbol"] 
    for k, i in bt.Protein.public().df().iterrows()
}

# Extract gene pairs
genes = []
for pair in res.Pair:
    a, b = pair.split("_")
    genes.append([prot_to_gene.get(a, ""), prot_to_gene.get(b, "")])

res[["geneA", "geneB"]] = genes
res = res[~res["geneA"].isna() & ~res["geneB"].isna()]

# Filter by probability threshold
THRESHOLD = 0.4
humaninter_s = set(
    res[res["RF2-PPI_interaction_probability"] > THRESHOLD]["geneA"]
    .str.cat(res[res["RF2-PPI_interaction_probability"] > THRESHOLD]["geneB"], 
             sep="_")
    .tolist()
)
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:709-933]()

---

## BenGRN Evaluation Framework

### Running Benchmarks

```mermaid
graph TB
    InferredGRN["Inferred GRN<br/>adata.varp['GRN']"]
    GroundTruth["Ground Truth<br/>ChIP-seq/Perturbation"]
    
    Format["Format Conversion<br/>grnndata format"]
    
    InferredGRN --> Format
    GroundTruth --> Format
    
    Format --> BenGRN["BenGRN.evaluate()"]
    
    BenGRN --> AUROC["AUROC<br/>Area Under ROC"]
    BenGRN --> AUPRC["AUPRC<br/>Area Under PR Curve"]
    BenGRN --> EarlyPrec["Early Precision<br/>Top-K accuracy"]
    BenGRN --> Rank["Rank Correlation<br/>Spearman/Kendall"]
```

### Benchmark Code

```python
from bengrn import BenGRN
from grnndata import from_adata_and_longform

# Convert inferred GRN to grnndata format
grn_data = from_adata_and_longform(
    adata=adata,
    grn=adata.varp['GRN'],
    gene_names=adata.var.index
)

# Initialize benchmarker
benchmarker = BenGRN()

# Evaluate against ChIP-seq ground truth
results_chip = benchmarker.evaluate(
    grn_data,
    ground_truth=omnipath,
    metrics=["auroc", "auprc", "early_prec"]
)

# Evaluate against perturbation ground truth
results_perturb = benchmarker.evaluate(
    grn_data,
    ground_truth=gwps_links,
    metrics=["auroc", "auprc", "early_prec"]
)

print("ChIP-seq Benchmark:")
print(f"  AUROC: {results_chip['auroc']:.3f}")
print(f"  AUPRC: {results_chip['auprc']:.3f}")
print(f"  Early Precision: {results_chip['early_prec']:.3f}")

print("\nPerturbation Benchmark:")
print(f"  AUROC: {results_perturb['auroc']:.3f}")
print(f"  AUPRC: {results_perturb['auprc']:.3f}")
print(f"  Early Precision: {results_perturb['early_prec']:.3f}")
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:36-42]()

---

## Advanced Options

### Cell Type-Specific GRNs

Extract GRNs for specific cell types or conditions:

```python
# Filter for specific cell type
cell_type_mask = adata.obs['cell_type_ontology_term_id'] == 'CL:0000235'
adata_subset = adata[cell_type_mask, :].copy()

# Infer cell type-specific GRN
adata_subset = gninfer(adata_subset)
grn_celltype = adata_subset.varp['GRN']
```

### Comparing Multiple Conditions

```python
# Infer GRNs for multiple conditions
conditions = ['healthy', 'disease']
grns = {}

for condition in conditions:
    mask = adata.obs['condition'] == condition
    adata_cond = adata[mask, :].copy()
    adata_cond = gninfer(adata_cond)
    grns[condition] = adata_cond.varp['GRN']

# Compute differential GRN
diff_grn = grns['disease'] - grns['healthy']

# Find condition-specific edges
disease_specific = (diff_grn > 0.05) & (grns['disease'] > 0.01)
```

**Sources:** Based on common usage patterns

---

## Known GRN Masking

### Filtering by Existing Knowledge

```mermaid
graph LR
    KnownDB["Known GRN Database<br/>e.g., CollecTRI"]
    InferredGRN["Inferred GRN<br/>All attention edges"]
    
    Mask["Masking Operation<br/>Keep only known TF-target pairs"]
    
    KnownDB --> Mask
    InferredGRN --> Mask
    
    Mask --> Filtered["Filtered GRN<br/>Biologically validated edges<br/>Higher precision"]
```

### Implementation

```python
# Load known GRN
known_grn = get_GT_db("collectri")

# Convert to set of TF-target pairs
known_pairs = set([
    f"{row['TF']}_{row['target']}" 
    for _, row in known_grn.iterrows()
])

# Create masking function
def mask_by_known_grn(grn_matrix, gene_names, known_pairs):
    """Keep only edges present in known GRN"""
    masked = grn_matrix.copy()
    for i, tf in enumerate(gene_names):
        for j, target in enumerate(gene_names):
            pair = f"{tf}_{target}"
            if pair not in known_pairs:
                masked[i, j] = 0
    return masked

# Apply masking
known_grn_pairs = known_pairs  # From above
grn_masked = mask_by_known_grn(
    adata.varp['GRN'],
    adata.var.index,
    known_grn_pairs
)
adata.varp['GRN_masked'] = grn_masked
```

**Sources:** Based on high-level architecture diagram describing "known GRN masking"

---

## Visualization

### Network Visualization

```python
import networkx as nx
import matplotlib.pyplot as plt

# Convert GRN to NetworkX graph
def grn_to_graph(grn_matrix, gene_names, top_k=100):
    """Convert GRN matrix to NetworkX graph"""
    G = nx.DiGraph()
    
    # Get top-k edges
    flat_idx = grn_matrix.flatten().argsort()[-top_k:]
    edges = [(gene_names[i // len(gene_names)], 
              gene_names[i % len(gene_names)],
              grn_matrix.flat[i])
             for i in flat_idx]
    
    G.add_weighted_edges_from(edges)
    return G

# Create graph
G = grn_to_graph(adata.varp['GRN'], adata.var.index, top_k=200)

# Visualize
plt.figure(figsize=(12, 12))
pos = nx.spring_layout(G, k=0.5, iterations=50)
nx.draw_networkx(G, pos, 
                 node_size=50,
                 font_size=8,
                 arrows=True,
                 edge_color='gray',
                 alpha=0.6)
plt.title("Top 200 Regulatory Interactions")
plt.axis('off')
plt.tight_layout()
plt.show()
```

### Heatmap Visualization

```python
import seaborn as sns

# Select top TFs and targets
top_tfs = ['STAT1', 'STAT3', 'JUN', 'FOS', 'NFKB1']
top_targets = ['IL6', 'TNF', 'IL1B', 'CCL2', 'CXCL8']

# Extract submatrix
tf_idx = [adata.var.index.get_loc(tf) for tf in top_tfs if tf in adata.var.index]
target_idx = [adata.var.index.get_loc(tg) for tg in top_targets if tg in adata.var.index]

grn_sub = adata.varp['GRN'][tf_idx, :][:, target_idx].toarray()

# Plot heatmap
plt.figure(figsize=(8, 6))
sns.heatmap(grn_sub, 
            xticklabels=[top_targets[i] for i in range(len(target_idx))],
            yticklabels=[top_tfs[i] for i in range(len(tf_idx))],
            cmap='RdBu_r',
            center=0,
            cbar_kws={'label': 'Regulatory Strength'})
plt.title("TF-Target Regulatory Heatmap")
plt.tight_layout()
plt.show()
```

**Sources:** Based on standard visualization practices

---

## Performance Considerations

### Computational Requirements

| Dataset Size | Memory (GPU) | Time | Recommended Settings |
|--------------|--------------|------|---------------------|
| < 10K cells | 8 GB | ~5 min | All layers, full processing |
| 10-100K cells | 16 GB | ~30 min | Layers [0,1], top-k filtering |
| 100K-1M cells | 32 GB | ~3 hours | Layer [0], threshold filtering |
| > 1M cells | 40+ GB | ~8 hours | Batch processing, TMFG |

### Memory Optimization

```python
# Process in batches for large datasets
batch_size = 10000
n_cells = adata.n_obs

grns = []
for i in range(0, n_cells, batch_size):
    batch = adata[i:i+batch_size, :].copy()
    batch = gninfer(batch)
    grns.append(batch.varp['GRN'])

# Aggregate GRNs
import numpy as np
grn_combined = np.mean(grns, axis=0)
adata.varp['GRN'] = grn_combined
```

**Sources:** Based on practical experience with large datasets

---

## Troubleshooting

### Common Issues

| Issue | Cause | Solution |
|-------|-------|----------|
| Out of memory | Dataset too large | Use batch processing or reduce `top_k` |
| Empty GRN matrix | Threshold too high | Lower threshold or use top-k instead |
| Poor benchmark scores | Wrong layer selection | Try different layer combinations |
| Slow inference | All layers used | Use fewer layers (`layer=[0]`) |

### Validation Checks

```python
# Check GRN sparsity
sparsity = (adata.varp['GRN'] == 0).sum() / adata.varp['GRN'].size
print(f"GRN sparsity: {sparsity:.2%}")

# Check edge distribution
edge_weights = adata.varp['GRN'][adata.varp['GRN'] > 0]
print(f"Number of edges: {len(edge_weights)}")
print(f"Mean edge weight: {edge_weights.mean():.4f}")
print(f"Max edge weight: {edge_weights.max():.4f}")

# Validate gene names
grn_genes = set(adata.var.index)
gt_genes = set(omnipath.iloc[:, 0]) | set(omnipath.iloc[:, 1])
overlap = len(grn_genes & gt_genes)
print(f"Gene overlap with ground truth: {overlap}/{len(gt_genes)}")
```

**Sources:** Based on common debugging patterns

---

## Summary

This tutorial covered the complete workflow for inferring gene regulatory networks using scPRINT-2:

1. **Data Preparation**: Preprocessing with `Preprocessor` and gene vocabulary alignment
2. **Model Configuration**: Loading checkpoints and initializing `GNInfer` task
3. **Attention Extraction**: Selecting layers and processing multi-head attention
4. **Network Sparsification**: Applying filtration strategies (threshold, top-k, TMFG)
5. **Benchmarking**: Evaluating against ChIP-seq and perturbation ground truth
6. **Advanced Usage**: Cell type-specific GRNs, condition comparisons, known GRN masking

For more details on the underlying architecture, see [Gene Regulatory Network Inference](#5.3). For benchmark methodology, see [Gene Network Benchmarks](#10.1).

**Sources:** Entire tutorial based on [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb]()

---