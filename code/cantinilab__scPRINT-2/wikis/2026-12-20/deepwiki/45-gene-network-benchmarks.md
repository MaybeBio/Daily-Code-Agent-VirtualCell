# Gene Network Benchmarks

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

This page documents the benchmarking framework for evaluating gene regulatory networks (GRNs) inferred by scPRINT-2 models. The benchmarking compares predicted gene-gene regulatory relationships against experimentally validated ground truth databases including ChIP-seq, perturbation screens, and protein-protein interaction networks. For information about the GNInfer task that generates these networks, see [Gene Regulatory Network Inference](#5.3). For integration quality metrics, see [Batch Correction Metrics](#10.3).

## BenGRN Benchmarking Framework

scPRINT-2 uses the BenGRN (Benchmarking Gene Regulatory Networks) framework to evaluate predicted gene networks against multiple experimental ground truth sources. The framework supports various types of validation data and provides standardized metrics for comparison.

### Ground Truth Databases

| Database | Type | Description | Size (edges) | Source |
|----------|------|-------------|--------------|--------|
| GWPS | Perturbation | Genome-wide perturbation screens | 1,115,036 | `get_perturb_gt()` |
| OmniPath | Literature | Curated transcription factor-target interactions | 273,556 | `get_GT_db("omnipath")` |
| CollecTRI | Literature | TF regulatory interactions | 41,595 | `get_GT_db("collectri")` |
| RF2-PPI | Structure | Human protein-protein interactions (AlphaFold2) | 765,411 | Downloaded via wget |
| CellMap | Experimental | U2OS cell line AP-MS network | 36,842 | NDEx API |

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:19-51]()

### Loading Ground Truth Data

```python
# Perturbation data
gwps = get_perturb_gt()
gwps.var.index = gwps.var.gene_name
gwps = gwps.extract_links()

# Literature-curated databases
omni = get_GT_db("omnipath")
collectri = get_GT_db("collectri")

# Convert to edge sets for comparison
gwps_s = set([s + "_" + t for s, t in gwps.iloc[:, :2].values])
omni_s = set([s + "_" + t for s, t in omni.iloc[:, :2].values])
collectri_s = set([s + "_" + t for s, t in collectri.iloc[:, :2].values])
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1029-1073]()

## GRN Inference Pipeline

### Architecture Overview

```mermaid
graph TB
    subgraph "Model Inference"
        Model["scPRINT2 Model"]
        Attention["Attention Matrices<br/>from specified layers"]
    end
    
    subgraph "GNInfer Task"
        GNInfer["GNInfer<br/>scprint2.tasks.GNInfer"]
        Extract["extract_grn_attn()<br/>Extract attention patterns"]
        Preprocess["Preprocessing<br/>softmax/sinkhorn"]
        Aggregate["head_agg: mean_full<br/>Aggregate across heads"]
    end
    
    subgraph "Filtration Methods"
        Threshold["thresh: confidence cutoff"]
        TopK["top-k: select top edges"]
        TMFG["tmfg: network topology"]
        KnownGRN["known_grn: mask by<br/>validated interactions"]
    end
    
    subgraph "Output"
        VarP["adata.varp['GRN']<br/>Gene-gene matrix"]
        Benchmarks["BenGRN Evaluation"]
    end
    
    Model --> Attention
    Attention --> GNInfer
    GNInfer --> Extract
    Extract --> Preprocess
    Preprocess --> Aggregate
    Aggregate --> Threshold
    Aggregate --> TopK
    Aggregate --> TMFG
    Aggregate --> KnownGRN
    Threshold --> VarP
    TopK --> VarP
    TMFG --> VarP
    KnownGRN --> VarP
    VarP --> Benchmarks
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:32-34]()

### Attention Extraction Parameters

The `GNInfer` task extracts attention weights from specified transformer layers and processes them to create gene regulatory networks:

| Parameter | Options | Description |
|-----------|---------|-------------|
| `layer` | `[0,1]` or specific layer | Which transformer layers to extract attention from |
| `preprocess` | `softmax`, `sinkhorn` | Normalization method for attention weights |
| `head_agg` | `mean_full` | How to aggregate attention across multiple heads |
| `thresh` | Float value | Confidence threshold for filtering edges |
| `top-k` | Integer | Select top k edges per gene |
| `tmfg` | Boolean | Apply Triangulated Maximally Filtered Graph |
| `known_grn` | Boolean | Filter using known TF-target relationships |

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:32-34]()

## Benchmarking Workflow

### Complete Evaluation Pipeline

```mermaid
graph LR
    subgraph "Data Preparation"
        AnnData["AnnData object<br/>preprocessed data"]
        Preprocessor["Preprocessor<br/>scdataloader.Preprocessor"]
    end
    
    subgraph "Model Loading"
        Checkpoint["Model checkpoint<br/>.ckpt file"]
        scPRINT2Load["scPRINT2.load_from_checkpoint()"]
        Model["scPRINT2 model<br/>on cuda"]
    end
    
    subgraph "GRN Inference"
        GNInferTask["GNInfer task"]
        Predict["predict() method"]
        ExtractGRN["extract_grn_attn()"]
        FilterGRN["Filtration methods"]
    end
    
    subgraph "Ground Truth"
        GroundTruth["Multiple GT sources<br/>GWPS, OmniPath,<br/>CollecTRI, RF2-PPI"]
        EdgeSets["Edge sets for comparison"]
    end
    
    subgraph "Evaluation"
        BenGRNEval["BenGRN benchmarking"]
        Metrics["AUROC, AUPRC<br/>Precision, Recall"]
    end
    
    AnnData --> Preprocessor
    Preprocessor --> GNInferTask
    Checkpoint --> scPRINT2Load
    scPRINT2Load --> Model
    Model --> GNInferTask
    GNInferTask --> Predict
    Predict --> ExtractGRN
    ExtractGRN --> FilterGRN
    FilterGRN --> BenGRNEval
    GroundTruth --> EdgeSets
    EdgeSets --> BenGRNEval
    BenGRNEval --> Metrics
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1-58]()

### Example Usage

```python
from scprint2 import scPRINT2
from scprint2.tasks import GNInfer
from bengrn import BenGRN, get_GT_db, get_perturb_gt

# Load model
model = scPRINT2.load_from_checkpoint(checkpoint_path)
model = model.to("cuda")

# Initialize GNInfer task
gn_infer = GNInfer(
    model=model,
    layer=[0, 1],  # Extract from layers 0 and 1
    preprocess="softmax",
    head_agg="mean_full"
)

# Predict gene networks
adata = gn_infer.predict(adata)

# Access predicted GRN in adata.varp['GRN']
grn_matrix = adata.varp['GRN']

# Load ground truth
gwps = get_perturb_gt()
omni = get_GT_db("omnipath")

# Benchmark using BenGRN
benchmarker = BenGRN(
    predicted_grn=grn_matrix,
    ground_truth_sources=[gwps, omni]
)
metrics = benchmarker.evaluate()
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:32-34]()

## Evaluation Metrics

### Metric Definitions

The benchmarking framework computes several standard metrics for evaluating the quality of predicted gene regulatory networks:

| Metric | Description | Interpretation |
|--------|-------------|----------------|
| **AUROC** | Area Under Receiver Operating Characteristic | Overall discriminative ability (0-1, higher is better) |
| **AUPRC** | Area Under Precision-Recall Curve | Performance on imbalanced data (0-1, higher is better) |
| **Precision** | TP / (TP + FP) | Fraction of predicted edges that are true (0-1) |
| **Recall** | TP / (TP + FN) | Fraction of true edges that are predicted (0-1) |
| **F1 Score** | Harmonic mean of precision and recall | Balanced metric (0-1) |

Where TP = True Positives, FP = False Positives, FN = False Negatives

### Edge Set Comparison

The framework converts both predicted and ground truth networks to edge sets for comparison:

```python
# Convert predicted GRN to edge set
predicted_edges = set()
for i, gene_i in enumerate(adata.var_names):
    for j, gene_j in enumerate(adata.var_names):
        if adata.varp['GRN'][i, j] > threshold:
            predicted_edges.add(f"{gene_i}_{gene_j}")

# Ground truth edge set
gt_edges = set([f"{s}_{t}" for s, t in ground_truth.iloc[:, :2].values])

# Compute metrics
tp = len(predicted_edges & gt_edges)
fp = len(predicted_edges - gt_edges)
fn = len(gt_edges - predicted_edges)

precision = tp / (tp + fp)
recall = tp / (tp + fn)
f1 = 2 * precision * recall / (precision + recall)
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1070-1073]()

## Alternative Ground Truth Sources

### Human Interactome Network

The RF2-PPI database provides structure-based protein-protein interaction predictions using AlphaFold2:

```python
# Download RF2-PPI database
!wget --no-check-certificate -O $LOC/RF2-PPI.gz \
    https://conglab.swmed.edu/humanPPI/downloads/RF2-PPI_scores.gz

# Load and process
res = pd.read_csv(
    LOC + "/RF2-PPI.gz",
    sep="\t",
    skiprows=7,
    header=None
)
res.columns = ["Pair", "RF2-PPI_interaction_probability", "Source"]

# Map protein IDs to gene symbols
import bionty as bt
prot_to_gene = {
    i["uniprotkb_id"]: i["gene_symbol"] 
    for k, i in bt.Protein.public().df().iterrows()
}

# Filter by confidence threshold
THRESHOLD = 0.4
humaninter_s = set(
    res[res["RF2-PPI_interaction_probability"] > THRESHOLD]["geneA"]
    .str.cat(res[res["RF2-PPI_interaction_probability"] > THRESHOLD]["geneB"], 
             sep="_")
    .tolist()
)
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:709-933]()

### CellMap Network

The CellMap project provides experimental AP-MS (Affinity Purification Mass Spectrometry) networks for U2OS cells:

```python
import ndex2
from ndex2.cx2 import RawCX2NetworkFactory, CX2NetworkPandasDataFrameFactory

# Download from NDEx database
client = ndex2.client.Ndex2()
factory = RawCX2NetworkFactory()

client_resp = client.get_network_as_cx2_stream(
    "95bc75d5-d1d1-11ee-8a40-005056ae23aa"
)

net_cx = factory.get_cx2network(json.loads(client_resp.content))

# Convert to DataFrame
factory = CX2NetworkPandasDataFrameFactory()
cellmap = factory.get_dataframe(net_cx)

# Create edge set
cellmap_s = set([s + "_" + t for s, t in cellmap.iloc[:, [2, 4]].values])
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:961-1003]()

## Filtering Strategies

### Preprocessing Methods

**Softmax Normalization:**
Applies softmax function to attention weights to convert them to probability distributions. This ensures all attention weights are positive and sum to 1 across target genes.

**Sinkhorn Normalization:**
Applies Sinkhorn-Knopp algorithm for doubly stochastic normalization. This balances attention both row-wise and column-wise, providing a more symmetric view of gene-gene relationships.

### Filtration Methods

**Threshold-based Filtering:**
```python
# Keep edges above confidence threshold
filtered_grn = grn_matrix.copy()
filtered_grn[filtered_grn < threshold] = 0
```

**Top-k Selection:**
```python
# Keep top k edges per gene
for i in range(grn_matrix.shape[0]):
    row = grn_matrix[i, :]
    threshold_val = np.partition(row, -k)[-k]
    row[row < threshold_val] = 0
```

**TMFG (Triangulated Maximally Filtered Graph):**
Applies network topology constraints to extract a sparse, meaningful subgraph that preserves the most important regulatory relationships while maintaining network connectivity.

**Known GRN Masking:**
```python
# Filter to only include edges present in known TF-target databases
known_tf_targets = load_known_grn_database()
masked_grn = grn_matrix * known_tf_targets_mask
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:32-34]()

## Database Size Comparison

```mermaid
graph LR
    subgraph "Ground Truth Database Sizes"
        GWPS["GWPS<br/>1,115,036 edges"]
        OmniPath["OmniPath<br/>273,556 edges"]
        RF2["RF2-PPI<br/>765,411 edges"]
        CollecTRI["CollecTRI<br/>41,595 edges"]
        CellMap["CellMap<br/>36,842 edges"]
    end
    
    GWPS -.largest.-> OmniPath
    OmniPath -.-> RF2
    RF2 -.-> CollecTRI
    CollecTRI -.smallest.-> CellMap
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:1103-1108]()

## Integration with Other Tasks

The gene network benchmarking framework integrates with other scPRINT-2 evaluation tasks:

- **Cell Embedding Quality:** Networks can be evaluated based on how well they cluster cells of similar types. See [Embedding Quality Metrics](#10.2).
- **Batch Correction:** Network predictions should be consistent across batches. See [Batch Correction Metrics](#10.3).
- **Visualization:** Results can be visualized using tools documented in [Results Visualization](#10.4).

The benchmarking notebooks provide comprehensive examples for comparing scPRINT-2 against baseline methods like GENIE3, which can be computed using:

```python
from bengrn import compute_genie3

# Compute GENIE3 baseline
genie3_grn = compute_genie3(adata)

# Compare against scPRINT-2
benchmarker.compare_methods({
    'scPRINT2': adata.varp['GRN'],
    'GENIE3': genie3_grn
})
```

**Sources:** [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb:41-42]()

---