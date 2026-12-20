# Cross-Species Analysis Tutorial

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op ft.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op v1.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb](notebooks/scPRINT-2-repro-notebooks/batch_corr_op.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb](notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb](notebooks/scPRINT-2-repro-notebooks/denoising_V2.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb](notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb](notebooks/scPRINT-2-repro-notebooks/gene_networks.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb](notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb](notebooks/scPRINT-2-repro-notebooks/large_dataset_analysis.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb](notebooks/scPRINT-2-repro-notebooks/output_embeddings.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb](notebooks/scPRINT-2-repro-notebooks/smart_seq_class.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb](notebooks/scPRINT-2-repro-notebooks/unknown_species_classification.ipynb)
- [notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb](notebooks/scPRINT-2-repro-notebooks/xenium_imputation.ipynb)

</details>



## Purpose and Scope

This tutorial demonstrates how to perform cross-species single-cell analysis using scPRINT-2. The model's ability to learn from protein sequence-based gene embeddings enables meaningful comparisons across different organisms, even those not seen during pretraining. This page covers two main approaches: (1) adding new organisms with their native gene embeddings, and (2) translating gene names to a reference organism. For general embedding and classification workflows, see [Embedding and Classification Tutorial](#9.2). For fine-tuning strategies including batch correction, see [Fine-tuning and Batch Correction](#5.5).

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:1-85]()

## Cross-Species Analysis Workflow

```mermaid
graph TB
    subgraph Input["Data Acquisition"]
        BenchData["Benchmark Datasets<br/>figshare download<br/>task3_cat.h5ad, task3_tiger.h5ad"]
        RawData["Raw AnnData<br/>Different species<br/>Different gene names"]
    end
    
    subgraph Preparation["Species Integration"]
        Choice{"Integration<br/>Strategy"}
        
        AddOrg["Approach 1:<br/>model.add_organism()<br/>Native embeddings"]
        Translate["Approach 2:<br/>revert_to_raw()<br/>Gene translation"]
        
        AddOrg --> GeneEmb["Gene Embeddings<br/>ESM2/ESM3 based<br/>catus_emb.parquet<br/>tigris_emb.parquet"]
        AddOrg --> GeneLoc["Gene Locations<br/>felis_catus.parquet<br/>panthera_tigris_altaica.parquet"]
        
        Translate --> CommonGenes["Common Gene Space<br/>organism_ontology_term_id<br/>NCBITaxon:10090"]
    end
    
    subgraph Processing["Preprocessing"]
        Preproc["Preprocessor<br/>is_symbol=True<br/>force_preprocess=True"]
        Preproc --> Norm["Normalization<br/>QC filtering<br/>Gene vocabulary alignment"]
    end
    
    subgraph Inference["Embedding Generation"]
        Embed["Embedder Task<br/>batch_size, max_len<br/>doclass=True"]
        Embed --> CellEmb["Cell Embeddings<br/>.obsm['scprint_emb_*']<br/>256-64-32-8 dims"]
        Embed --> Class["Classifications<br/>cell_type predictions<br/>Top-3 confidence"]
    end
    
    subgraph Analysis["Downstream Analysis"]
        OptTrans["Optimal Transport<br/>POT library<br/>Species alignment"]
        Benchmarks["scib_metrics<br/>ASW, kBET<br/>Bio-conservation"]
        UMAP["Visualization<br/>Cross-species UMAP<br/>Leiden clustering"]
    end
    
    BenchData --> Choice
    RawData --> Choice
    Choice --> AddOrg
    Choice --> Translate
    
    GeneEmb --> Preproc
    GeneLoc --> Preproc
    CommonGenes --> Preproc
    
    Norm --> Embed
    
    CellEmb --> OptTrans
    CellEmb --> UMAP
    CellEmb --> Benchmarks
```

**Workflow Overview**: Cross-species analysis supports two main strategies for integrating data from different organisms into a common embedding space for comparative analysis.

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:85-456](), [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb:1-61]()

## Data Preparation

### Downloading Benchmark Datasets

Cross-species benchmark datasets are available from figshare containing paired samples from different organisms:

```python
# Download benchmark datasets (cat and tiger example)
import subprocess
url = "https://figshare.com/ndownloader/files/50608386?private_link=6187811b6c3fae02a4d3"
subprocess.run(f"wget -O benchmark_datasets.tar.gz {url}", shell=True)
subprocess.run("tar -xzvf benchmark_datasets.tar.gz", shell=True)
```

The datasets include pre-normalized, log-transformed expression data with cell type annotations. Key files include:
- `task3_cat.h5ad` - Felis catus (cat) lung tissue
- `task3_tiger.h5ad` - Panthera tigris altaica (tiger) lung tissue  
- Various other organism pairs for benchmarking

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:88-225]()

### Data Structure Requirements

| Field | Description | Example |
|-------|-------------|---------|
| `adata.X` | Expression matrix | Sparse or dense, raw or normalized |
| `adata.var.index` | Gene identifiers | Ensembl IDs or gene symbols |
| `adata.obs['organism_ontology_term_id']` | Species identifier | `NCBITaxon:9685` (cat), `NCBITaxon:74533` (tiger) |
| `adata.obs['cell_type']` | Cell type labels | For validation and benchmarking |

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:312-456]()

## Approach 1: Native Species Embeddings

### Adding New Organisms with `add_organism`

The `add_organism` method extends the model to handle new species by providing species-specific gene embeddings and location information:

```mermaid
graph LR
    subgraph Input["New Species Data"]
        GeneEmb["Gene Embeddings<br/>pd.DataFrame<br/>catus_emb.parquet<br/>ESM2/ESM3 derived"]
        GeneLoc["Gene Locations<br/>pd.DataFrame<br/>felis_catus.parquet<br/>Positional info"]
        OrgID["Organism ID<br/>NCBITaxon:9685"]
    end
    
    subgraph Method["model.add_organism()"]
        UpdateVocab["Update Gene Vocabulary<br/>model.gene_pos<br/>model.genes"]
        UpdateEmb["Update Embeddings<br/>model.gene_emb_style<br/>Concat new genes"]
        UpdateLoc["Update Locations<br/>Positional encoding<br/>Transformer input"]
    end
    
    subgraph Output["Extended Model"]
        MultiOrg["Multi-Organism Model<br/>Original + New species<br/>Shared embedding space"]
    end
    
    GeneEmb --> Method
    GeneLoc --> Method
    OrgID --> Method
    
    Method --> UpdateVocab
    Method --> UpdateEmb
    Method --> UpdateLoc
    
    UpdateVocab --> MultiOrg
    UpdateEmb --> MultiOrg
    UpdateLoc --> MultiOrg
```

**Adding New Organisms**: The `add_organism` method dynamically extends the model's gene vocabulary with species-specific embeddings derived from protein sequences.

Example usage:

```python
# Load gene embeddings and locations for new species
cat_emb = pd.read_parquet("gene_embs/catus_emb.parquet")
cat_loc = pd.read_parquet("gene_locs/felis_catus.parquet")

# Add cat as a new organism
model.add_organism(
    organism_id="NCBITaxon:9685",
    emb=cat_emb,
    genes=cat_loc,
    locs=cat_loc
)

# Add tiger
tiger_emb = pd.read_parquet("gene_embs/tigris_emb.parquet")
tiger_loc = pd.read_parquet("gene_locs/panthera_tigris_altaica.parquet")

model.add_organism(
    organism_id="NCBITaxon:74533",
    emb=tiger_emb,
    genes=tiger_loc,
    locs=tiger_loc
)
```

After adding organisms, set the correct organism identifiers in your data:

```python
cat_adata.obs['organism_ontology_term_id'] = "NCBITaxon:9685"
tiger_adata.obs['organism_ontology_term_id'] = "NCBITaxon:74533"
```

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:236-308]()

### Preprocessing for Native Embeddings

When using native embeddings, preprocessing must handle gene symbols and ensure proper vocabulary alignment:

```python
preprocessor = Preprocessor(
    is_symbol=True,           # Input uses gene symbols
    force_preprocess=True,    # Force reprocessing
    skip_validate=True,       # Skip standard validation
    do_postp=False           # No post-processing needed
)

cat_adata = preprocessor(cat_adata)
tiger_adata = preprocessor(tiger_adata)
```

The `Preprocessor` will:
1. Convert gene symbols to Ensembl IDs using organism-specific mappings
2. Filter genes not in the model's vocabulary
3. Add missing genes from the ontology with zero expression
4. Perform QC filtering and normalization

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:342-362]()

## Approach 2: Gene Name Translation

### Translating to Reference Organism

An alternative approach maps genes from multiple species to a single reference organism's gene space:

```python
import scipy.sparse

# Concatenate data from multiple species
combined = sc.concat([
    sc.read("normalize_log/task3_cat.h5ad"),
    sc.read("normalize_log/task3_tiger.h5ad")
])

# Revert to raw counts if data is log-normalized
def revert_to_raw(adata):
    res = adata.X
    if scipy.sparse.issparse(res):
        res = res.toarray()
    res = np.exp(res) - 1  # Reverse log(x+1)
    res = res * adata.obs['n_counts'].values[:, None]
    return scipy.sparse.csr_matrix(res.astype(int))

combined.X = revert_to_raw(combined)

# Map all data to mouse gene space
combined.obs['organism_ontology_term_id'] = "NCBITaxon:10090"
```

This approach:
- Uses one-to-one orthologs to map genes across species
- Simpler than maintaining separate gene embeddings
- May lose species-specific genes without orthologs
- Works well when species are evolutionarily close

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:444-467](), [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:85-131]()

### Preprocessing Translated Data

```python
preprocessor = Preprocessor(
    is_symbol=True,
    force_preprocess=True,
    skip_validate=True,
    do_postp=False
)

combined = preprocessor(combined)
```

The preprocessing pipeline:
1. Removes genes not in target organism's ontology
2. Removes duplicate gene entries
3. Adds missing genes from ontology
4. Performs QC: outlier detection, filtering
5. Normalizes expression values
6. Computes PCA for downstream tasks

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:469-489]()

## Generating Cross-Species Embeddings

### Embedder Task Configuration

```mermaid
graph TB
    subgraph Config["Embedder Configuration"]
        Params["Task Parameters<br/>batch_size=20<br/>max_len=2000<br/>max_cells=50000"]
        Features["Feature Selection<br/>pred_embedding=['scprint']<br/>doclass=True<br/>batch_size"]
    end
    
    subgraph Execution["Embedding Process"]
        DataLoader["SimpleAnnDataset<br/>Collator<br/>DataLoader"]
        Forward["Model Forward Pass<br/>Transformer layers<br/>Pooling operations"]
        Pooling["Embedding Extraction<br/>cls_attn_pool<br/>Multiple scales"]
    end
    
    subgraph Output["Embedding Outputs"]
        Multi["Multi-scale Embeddings<br/>.obsm['scprint_emb_256']<br/>.obsm['scprint_emb_64']<br/>.obsm['scprint_emb_32']"]
        Class["Classifications<br/>cell_type_ontology_term_id<br/>organism_ontology_term_id<br/>Top-3 predictions"]
    end
    
    Params --> DataLoader
    Features --> DataLoader
    
    DataLoader --> Forward
    Forward --> Pooling
    
    Pooling --> Multi
    Forward --> Class
```

**Embedding Generation**: The `Embedder` task processes cross-species data through the transformer model to generate unified embeddings and multi-label predictions.

Example embedding generation:

```python
from scprint2.tasks import Embedder

embedder = Embedder(
    batch_size=20,
    max_len=2000,              # Number of genes
    max_cells=50_000,          # Maximum cells to process
    doclass=True,              # Enable classification
    pred_embedding=["scprint"] # Embedding layers to extract
)

# Generate embeddings and predictions
embedder(model, combined_adata)
```

The output `AnnData` contains:
- `.obsm['scprint_emb_256']` - Full resolution embedding (256 dims)
- `.obsm['scprint_emb_64']` - Medium resolution (64 dims)
- `.obsm['scprint_emb_32']` - Low resolution (32 dims)
- `.obs['pred_cell_type_ontology_term_id']` - Predicted cell types with scores

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:490-686]()

### Evaluating Embedding Quality

Use `scib_metrics` to assess cross-species integration quality:

```python
from scib_metrics.benchmark import Benchmarker, BioConservation, BatchCorrection

bm = Benchmarker(
    combined_adata,
    batch_key="organism_ontology_term_id",  # Species as batch
    label_key="cell_type",                   # Cell type labels
    embedding_obsm_keys=["scprint_emb_64"],
    bio_conservation_metrics=BioConservation(nmi_ari_cluster_labels_kmeans=True),
    batch_correction_metrics=BatchCorrection(
        silhouette_batch=True,
        ilisi_knn=True,
        kbet_per_label=True
    )
)

results = bm.benchmark()
```

Key metrics:
- **ASW (Average Silhouette Width)**: Cell type separability
- **iLISI**: Integration quality (higher = better mixing)
- **kBET**: Batch effect removal
- **NMI/ARI**: Clustering agreement with known labels

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:687-890]()

## Fine-Tuning for Cross-Species Alignment

### MMD Loss for Batch Correction

Fine-tuning with Maximum Mean Discrepancy (MMD) loss explicitly encourages species embeddings to align:

```mermaid
graph TB
    subgraph Data["Training Data"]
        Concat["Concatenated AnnData<br/>Multiple species<br/>Shared gene space"]
        Split["Train/Val Split<br/>stratified by species"]
    end
    
    subgraph Task["FinetuneBatchClass"]
        Config["Configuration<br/>mode='xpressor'<br/>predict_depth_mult=1<br/>lr=1e-4"]
        Loss["Loss Components<br/>ZINB expression loss<br/>MMD embedding loss<br/>Classification loss"]
    end
    
    subgraph Training["Training Loop"]
        DataMod["DataModule<br/>SimpleAnnDataset<br/>Collator<br/>batch_size=16"]
        Trainer["PyTorch Lightning<br/>Trainer<br/>max_epochs=50<br/>gradient_clip_val=1.0"]
        Callbacks["Callbacks<br/>ModelCheckpoint<br/>EarlyStopping<br/>LearningRateMonitor"]
    end
    
    subgraph Output["Fine-Tuned Model"]
        Aligned["Aligned Embeddings<br/>Reduced batch effects<br/>Preserved biology"]
        Metrics["Validation Metrics<br/>MMD loss tracking<br/>Classification accuracy"]
    end
    
    Concat --> Split
    Split --> DataMod
    
    Config --> Task
    Loss --> Task
    
    DataMod --> Trainer
    Task --> Trainer
    Callbacks --> Trainer
    
    Trainer --> Aligned
    Trainer --> Metrics
```

**Fine-Tuning Architecture**: The `FinetuneBatchClass` task combines expression reconstruction with MMD-based batch correction to align cross-species embeddings.

Example fine-tuning workflow:

```python
from scprint2.tasks import FinetuneBatchClass
from lightning.pytorch import Trainer
from lightning.pytorch.callbacks import ModelCheckpoint, EarlyStopping
from scdataloader import DataModule

# Configure fine-tuning task
finetune = FinetuneBatchClass(
    mode="xpressor",              # Use xpressor embeddings
    predict_depth_mult=1,         # No depth scaling
    lr=1e-4,                      # Learning rate
    batch_keys=["organism_ontology_term_id"]  # Batch correction key
)

# Prepare data module
datamodule = DataModule(
    combined_adata,
    batch_size=16,
    num_workers=4,
    max_len=2000
)

# Setup trainer
trainer = Trainer(
    max_epochs=50,
    gradient_clip_val=1.0,
    callbacks=[
        ModelCheckpoint(monitor="val/loss", mode="min"),
        EarlyStopping(monitor="val/loss", patience=5)
    ],
    accelerator="gpu",
    devices=1
)

# Fine-tune model
trainer.fit(model, datamodule=datamodule)
```

The fine-tuning process:
1. Freezes early transformer layers
2. Updates embeddings with MMD loss to minimize species differences
3. Maintains expression reconstruction accuracy
4. Preserves cell type distinctions

Sources: [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb:27-61](), [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb:143-456]()

### Evaluating Fine-Tuned Embeddings

After fine-tuning, regenerate embeddings and compare metrics:

```python
# Generate embeddings from fine-tuned model
embedder = Embedder(
    batch_size=20,
    max_len=2000,
    doclass=True,
    pred_embedding=["scprint"]
)

finetuned_adata = embedder(model, combined_adata)

# Compare with pre-fine-tuning results
bm_before = Benchmarker(
    combined_adata,
    batch_key="organism_ontology_term_id",
    label_key="cell_type",
    embedding_obsm_keys=["scprint_emb_64"]
)

bm_after = Benchmarker(
    finetuned_adata,
    batch_key="organism_ontology_term_id",
    label_key="cell_type",
    embedding_obsm_keys=["scprint_emb_64"]
)

results_before = bm_before.benchmark()
results_after = bm_after.benchmark()
```

Expected improvements:
- Higher iLISI (better species mixing)
- Lower silhouette_batch (reduced batch effects)
- Maintained or improved ASW_label (cell type separation)
- Higher kBET acceptance rate

Sources: [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb:456-890]()

## Visualization and Analysis

### UMAP Projection

Visualize cross-species embeddings in reduced dimensional space:

```python
import scanpy as sc

# Compute neighbors and UMAP on scPRINT embeddings
sc.pp.neighbors(combined_adata, use_rep="scprint_emb_64")
sc.tl.umap(combined_adata)
sc.tl.leiden(combined_adata)

# Visualize by species and cell type
sc.pl.umap(
    combined_adata,
    color=["organism_ontology_term_id", "cell_type", "leiden"],
    ncols=3
)
```

Look for:
- Overlapping clusters between species
- Cell types grouping across species
- Minimal species-specific clustering

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:890-1100]()

### Optimal Transport Alignment

Use optimal transport to explicitly align distributions between species:

```python
import ot

# Extract embeddings for each species
cat_emb = combined_adata[combined_adata.obs['organism_ontology_term_id'] == 'NCBITaxon:9685'].obsm['scprint_emb_64']
tiger_emb = combined_adata[combined_adata.obs['organism_ontology_term_id'] == 'NCBITaxon:74533'].obsm['scprint_emb_64']

# Compute cost matrix
cost_matrix = ot.dist(cat_emb, tiger_emb, metric='euclidean')

# Solve optimal transport
n_cat = len(cat_emb)
n_tiger = len(tiger_emb)
a = np.ones(n_cat) / n_cat
b = np.ones(n_tiger) / n_tiger

transport_plan = ot.emd(a, b, cost_matrix)

# Identify matched cell pairs
matched_pairs = transport_plan > (1.0 / max(n_cat, n_tiger) * 0.5)
```

This approach enables:
- Finding corresponding cell types across species
- Quantifying alignment quality
- Identifying species-specific cell populations

Sources: [notebooks/scPRINT-2-repro-notebooks/generative_modelling.ipynb:180-450]()

### Classification Performance

Evaluate zero-shot cell type prediction accuracy across species:

```python
from scprint2.tasks.cell_emb import compute_classification, display_confusion_matrix

# Compute classification accuracy
accuracy = compute_classification(
    combined_adata,
    label_key="cell_type",
    pred_key="pred_cell_type_ontology_term_id",
    organism_key="organism_ontology_term_id"
)

# Display confusion matrix per species
for org_id in combined_adata.obs['organism_ontology_term_id'].unique():
    species_data = combined_adata[combined_adata.obs['organism_ontology_term_id'] == org_id]
    display_confusion_matrix(
        species_data,
        label_key="cell_type",
        pred_key="pred_cell_type_ontology_term_id",
        title=f"Species: {org_id}"
    )
```

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:54-64](), [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:1100-1400]()

## Key Parameters and Considerations

### Model Configuration

| Parameter | Description | Typical Values |
|-----------|-------------|----------------|
| `batch_size` | Cells per batch | 16-32 for training, 20-50 for inference |
| `max_len` | Maximum genes | 1000-5000 depending on data |
| `pred_embedding` | Embedding layers to extract | `["scprint"]` for all layers |
| `mode` | Fine-tuning mode | `"xpressor"` or `"full"` |
| `lr` | Learning rate | 1e-4 to 1e-3 |

### Data Requirements

For successful cross-species analysis:
- **Sufficient overlap**: At least 10,000 orthologous genes recommended
- **Comparable depth**: Similar sequencing depths or proper normalization
- **Quality filtering**: Remove low-quality cells before integration
- **Organism IDs**: Correct NCBI Taxon IDs in `organism_ontology_term_id`

### Performance Considerations

- **Memory**: Cross-species datasets can be large; consider subsampling
- **Compute**: Fine-tuning requires GPU; embedding generation can use CPU
- **Preprocessing**: Most time-consuming step; cache preprocessed data

Sources: [notebooks/scPRINT-2-repro-notebooks/cross-species-embbedding.ipynb:490-890](), [notebooks/scPRINT-2-repro-notebooks/fine_tuning_cross_species_emb_mmd.ipynb:83-456]()

---